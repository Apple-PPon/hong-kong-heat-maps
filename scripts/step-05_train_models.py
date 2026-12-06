# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.3", "pandas==3.0.5", "pyarrow==26.0.0", "scikit-learn==1.9.0", "scipy==1.18.1", "joblib==1.6.0", "threadpoolctl==3.6.0"]
# ///
"""Select and fit LST reconstruction models on grouped development dates, then predict held-out features."""

import argparse
import hashlib
import itertools
import json
import platform
from pathlib import Path
from tempfile import TemporaryDirectory

import joblib
import numpy as np
import pandas as pd
import pyarrow
import scipy
import sklearn
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits


ROOT = Path(__file__).resolve().parents[1]
KEY = ["date", "gap_id", "row", "col"]
MODELS = ["idw", "ridge", "rf_full", "rf_no_idw"]


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def verified_table(run, name, manifest, **kwargs):
    path = run / name
    if digest(path) != manifest["output_sha256"][name]:
        raise ValueError(f"Upstream artifact checksum mismatch: {path}")
    return pd.read_parquet(path, **kwargs)


def load_inputs(root, cfg):
    run = root / "data/processed/features" / cfg["step04_run"]
    manifest = json.loads((run / "processing.json").read_bytes())
    identity = {k: v for k, v in manifest.items() if k not in ("checks", "output_sha256")}
    if hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:16] != cfg["step04_run"]:
        raise ValueError("Step-04 run fingerprint mismatch")
    design = root / "output/runs/step-03" / manifest["config"]["step03_run"]
    if digest(design / "design.json") != manifest["step03_design_sha256"]:
        raise ValueError("Step-03 design fingerprint mismatch")
    hashes = json.loads((design / "design.json").read_bytes())["output_sha256"]
    for name in ("date_splits.csv", "gap_catalog.csv"):
        if digest(design / name) != hashes[name]:
            raise ValueError(f"Changed frozen design: {name}")
    splits = pd.read_csv(design / "date_splits.csv").set_index("date")
    catalog = pd.read_csv(design / "gap_catalog.csv").set_index("gap_id")
    if not splits.index.is_unique or not catalog.index.is_unique:
        raise ValueError("Duplicate date or gap in the frozen design")
    return run, manifest, splits, catalog


def check_partition(frame, split, splits, catalog):
    expected = catalog.loc[catalog.split == split]
    if frame.index.has_duplicates or list(frame.index.names) != KEY:
        raise ValueError(f"Duplicate or malformed target key in {split}")
    gaps = frame.index.get_level_values("gap_id")
    dates = frame.index.get_level_values("date")
    counts = frame.groupby(level="gap_id").size()
    if (set(counts.index) != set(expected.index)
            or not np.array_equal(counts, expected.loc[counts.index, "valid_targets"])
            or not np.array_equal(dates, expected.loc[gaps, "date"])
            or not np.array_equal(frame.size_m, expected.loc[gaps, "size_m"])
            or not np.array_equal(frame.development_fold, splits.loc[dates, "development_fold"], equal_nan=True)
            or not (splits.loc[dates, "split"] == split).all()):
        raise ValueError(f"{split} rows differ from the frozen gaps or date groups")


def check_features(frame, cols):
    supported = frame.neighbor_count.to_numpy() > 0
    finite = np.isfinite(frame[[c for c in cols if c != "neighbor_count"]].to_numpy())
    if not np.all(finite == supported[:, None]):
        raise ValueError("Predictor availability disagrees with step-04 neighbor counts")
    return supported


def score(candidate, stage, model, params, target, pred, common, by_date, details):
    """For each date, distinguish all targets, prediction support and the paired scoring set."""
    y = target.y_lst_c.to_numpy()
    rows = []
    for day, idx in by_date.items():
        finite = np.isfinite(pred[idx])
        selected = idx[finite & common[idx]]
        if not len(selected):
            raise ValueError(f"No shared validation targets for {candidate} on {day}")
        rows.append(dict(stage=stage, model=model, candidate=candidate, date=day,
                         fold=int(target.development_fold.iloc[idx[0]]), targets=len(idx),
                         predicted=int(finite.sum()), scored=len(selected), coverage=float(finite.mean()),
                         mae_c=float(np.abs(pred[selected]-y[selected]).mean())))
    details.extend(rows)
    return dict(stage=stage, model=model, candidate=candidate, settings=json.dumps(params, sort_keys=True),
                validation_dates=len(rows), targets=sum(r["targets"] for r in rows),
                predicted=sum(r["predicted"] for r in rows), scored=sum(r["scored"] for r in rows),
                date_mean_mae_c=float(np.mean([r["mae_c"] for r in rows])),
                date_mean_coverage=float(np.mean([r["coverage"] for r in rows])))


def choose_neighborhood(target, features, by_date, manifest, cfg, details, summary):
    radii, powers = manifest["config"]["radii_m"], manifest["config"]["idw_powers"]
    common = np.logical_and.reduce([features[r].neighbor_count.to_numpy() > 0 for r in radii])
    best_by_radius = []
    for radius in radii:
        trials = []
        for power in powers:
            pred = features[radius][f"idw_p{power}_c"].to_numpy()
            params = dict(radius_m=radius, idw_power=power)
            row = score(f"r{radius}_p{power}", "neighborhood", "idw", params, target, pred,
                        common, by_date, details)
            summary.append(row)
            trials.append((row["date_mean_mae_c"], power, row["date_mean_coverage"], radius))
        best_by_radius.append(min(trials))
    cutoff = min(v[0] for v in best_by_radius) + cfg["neighborhood_mae_tolerance_c"]
    eligible = [v for v in best_by_radius if v[0] <= cutoff]
    _, power, _, radius = min(eligible, key=lambda v: (-v[2], v[0], v[3], v[1]))
    return radius, power


def model_grid(model, cfg):
    if model == "ridge":
        # In an exact tie prefer stronger regularization.
        return [dict(alpha=a) for a in sorted(cfg["ridge_alpha"], reverse=True)]
    return [dict(max_depth=d, min_samples_leaf=n) for d, n in itertools.product(
        sorted(cfg["forest_depth"]), sorted(cfg["forest_min_leaf"], reverse=True))]


def fit(model, params, X, y, cfg):
    if model == "ridge":
        estimator = make_pipeline(StandardScaler(), Ridge(**params, solver="svd"))
    else:
        estimator = RandomForestRegressor(**params, n_estimators=cfg["forest_trees"], max_features=1.0,
                                         bootstrap=True, random_state=cfg["seed"], n_jobs=cfg["fit_jobs"])
    estimator.fit(X, y)
    if model != "ridge":
        # Evaluate trees in a fixed order for reproducible floating-point sums.
        estimator.n_jobs = 1
    return estimator


def select_models(stage, cfg, manifest, target, features, radius, power, by_date, details, summary):
    frame = features[radius]
    cols = manifest["predictor_columns_by_power"][str(power)]
    supported = check_features(frame, cols)
    y = target.y_lst_c.to_numpy()
    folds = target.development_fold.to_numpy(dtype=int)
    dates = target.index.get_level_values("date").to_numpy()
    fold_rows, folds_idx = [], []
    for fold in sorted(set(folds)):
        tr = np.flatnonzero(supported & (folds != fold))
        va = np.flatnonzero(supported & (folds == fold))
        train_days, val_days = sorted(set(dates[tr])), sorted(set(dates[va]))
        if not len(tr) or not len(va) or set(train_days) & set(val_days):
            raise ValueError(f"Invalid date fold {fold}")
        folds_idx.append((tr, va))
        fold_rows.append(dict(fold=int(fold), training_dates="|".join(train_days), validation_dates="|".join(val_days),
                              training_pixels_used=len(tr), validation_pixels_supported=len(va)))
    pd.DataFrame(fold_rows).to_csv(stage / "folds.csv", index=False)
    settings = {"idw": dict(radius_m=radius, power=power)}
    oof = target.copy()
    oof["neighbor_count"] = frame.neighbor_count
    baseline = frame[f"idw_p{power}_c"].to_numpy()
    oof["pred_idw_c"] = baseline
    summary.append(score("idw_fixed", "model", "idw", settings["idw"], target, baseline, supported, by_date, details))
    model_columns = {"ridge": cols, "rf_full": cols, "rf_no_idw": cols[:-1]}
    if cols[-1] != f"idw_p{power}_c":
        raise ValueError("IDW feature is misplaced in the upstream model schema")
    for model, columns in model_columns.items():
        X = frame[columns]
        best_mae = np.inf
        for params in model_grid(model, cfg):
            candidate = model + "_" + "_".join(str(v) for v in params.values())
            pred = np.full(len(target), np.nan)
            for tr, va in folds_idx:
                estimator = fit(model, params, X.iloc[tr], y[tr], cfg)
                pred[va] = estimator.predict(X.iloc[va])
            if not np.array_equal(np.isfinite(pred), supported):
                raise ValueError(f"Unexpected OOF support for {candidate}")
            row = score(candidate, "model", model, params, target, pred, supported, by_date, details)
            summary.append(row)
            print(f"{candidate}  development MAE {row['date_mean_mae_c']:.5f} C", flush=True)
            if row["date_mean_mae_c"] < best_mae:
                best_mae = row["date_mean_mae_c"]
                settings[model] = params
                oof[f"pred_{model}_c"] = pred
    selection = dict(shared_radius_m=radius, idw_power=power, model_parameters=settings, input_columns=model_columns,
                     forest_trees=cfg["forest_trees"], seed=cfg["seed"], fit_weight="one per supported training pixel",
                     scoring="MAE computed within each held-out development date, then averaged with equal date weights.",
                     neighborhood_rule="For each radius minimize IDW date-mean MAE over powers on common support "
                                       "across radii. Among per-radius winners within tolerance of best MAE, "
                                       "prefer higher date-mean coverage, lower MAE, then smaller radius.",
                     neighborhood_tolerance_c=cfg["neighborhood_mae_tolerance_c"])
    write_json(stage / "selection.json", selection)
    for row in summary:
        params = json.loads(row["settings"])
        if row["stage"] == "neighborhood":
            row["selected"] = params == dict(radius_m=radius, idw_power=power)
        else:
            row["selected"] = params == settings[row["model"]]
    pd.DataFrame(summary).to_csv(stage / "cv_summary.csv", index=False)
    pd.DataFrame(details).to_csv(stage / "cv_by_date.csv", index=False)
    oof.reset_index().to_parquet(stage / "development_oof_predictions.parquet", index=False)
    return selection


def train_and_predict(root, stage, cfg):
    run, manifest, splits, catalog = load_inputs(root, cfg)
    target = verified_table(run, "development/targets.parquet", manifest).set_index(KEY).sort_index()
    check_partition(target, "development", splits, catalog)
    if not np.isfinite(target.y_lst_c).all():
        raise ValueError("Missing development label")
    dev = verified_table(run, "development/features.parquet", manifest)
    features = {}
    for radius, group in dev.groupby("radius_m"):
        part = group.set_index(KEY).sort_index()
        if not part.index.equals(target.index):
            raise ValueError(f"Development features do not match labels at radius {radius}")
        check_partition(part, "development", splits, catalog)
        all_cols = list(dict.fromkeys(c for cols in manifest["predictor_columns_by_power"].values() for c in cols))
        check_features(part, all_cols)
        features[int(radius)] = part
    if set(features) != set(manifest["config"]["radii_m"]):
        raise ValueError("Missing neighborhood setting")
    by_date = target.groupby(level="date").indices
    details, summary = [], []
    radius, power = choose_neighborhood(target, features, by_date, manifest, cfg, details, summary)
    print(f"Development neighborhood: {radius} m, p={power}", flush=True)
    selected = select_models(stage, cfg, manifest, target, features, radius, power, by_date, details, summary)
    frame = features[radius]
    ok = frame.neighbor_count > 0
    models = {}
    folder = stage / "models"
    folder.mkdir()
    for model, cols in selected["input_columns"].items():
        fitted = fit(model, selected["model_parameters"][model], frame.loc[ok, cols], target.loc[ok, "y_lst_c"], cfg)
        joblib.dump(fitted, folder / f"{model}.joblib", compress=3)
        models[model] = fitted

    # The first read of any held-out feature rows is after selection AND final refitting.
    # Test labels and error metrics are used by step 06.
    test = verified_table(run, "test/features.parquet", manifest, filters=[("radius_m", "=", radius)])
    test = test.set_index(KEY).sort_index()
    check_partition(test, "test", splits, catalog)
    ok = check_features(test, selected["input_columns"]["ridge"])
    predictions = test[["size_m", "radius_m", "neighbor_count"]].copy()
    predictions["pred_idw_c"] = test[f"idw_p{power}_c"]
    for model, fitted in models.items():
        col = f"pred_{model}_c"
        predictions[col] = np.nan
        if np.any(ok):
            predictions.loc[ok, col] = fitted.predict(test.loc[ok, selected["input_columns"][model]])
    for model in MODELS:
        if not np.array_equal(np.isfinite(predictions[f"pred_{model}_c"]), ok):
            raise ValueError(f"Unexpected prediction coverage for {model}")
    predictions.reset_index().to_parquet(stage / "test_predictions.parquet", index=False)
    return dict(development_dates=len(by_date), development_targets=len(target), refit_rows=int((frame.neighbor_count > 0).sum()),
                test_dates=int(test.index.get_level_values("date").nunique()), test_targets=len(test),
                test_predicted_per_model=int(ok.sum()), date_folds=int(target.development_fold.nunique()))


def main(root):
    cfg = json.loads((root / "config/step-05_training.json").read_bytes())
    upstream = root / "data/processed/features" / cfg["step04_run"] / "processing.json"
    identity = dict(config=cfg, step04_manifest_sha256=digest(upstream), script_sha256=digest(Path(__file__)),
                    python=platform.python_version(), sklearn=sklearn.__version__, numpy=np.__version__, pandas=pd.__version__,
                    scipy=scipy.__version__, pyarrow=pyarrow.__version__, joblib=joblib.__version__)
    base = root / "output/runs/step-05"
    base.mkdir(parents=True, exist_ok=True)
    run = base / hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:16]
    with TemporaryDirectory(dir=base, prefix=".build-") as tmp, threadpool_limits(limits=1):
        stage = Path(tmp) / "artifacts"
        stage.mkdir()
        checks = train_and_predict(root, stage, cfg)
        hashes = {p.relative_to(stage).as_posix(): digest(p) for p in sorted(stage.rglob("*")) if p.is_file()}
        write_json(stage / "run.json", dict(**identity, checks=checks, output_sha256=hashes))
        try:
            stage.rename(run)
        except OSError:
            if not run.is_dir():
                raise
            for artifact in sorted(stage.rglob("*")):
                dest = run / artifact.relative_to(stage)
                if artifact.is_dir():
                    dest.mkdir(exist_ok=True)
                elif not dest.exists() or digest(artifact) != digest(dest):
                    artifact.replace(dest)
    print(f"Finished {checks}. {run}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    main(parser.parse_args().root.resolve())
