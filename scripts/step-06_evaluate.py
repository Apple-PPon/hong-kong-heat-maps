# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.4", "pandas==3.1.0", "pyarrow==26.0.0", "matplotlib==3.11.1", "rasterio==1.5.2"]
# ///
"""Evaluate the frozen step-05 test predictions with dates weighted equally."""

import argparse
import hashlib
import json
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np
import pandas as pd
import pyarrow
import rasterio


figures = import_module("step-06_figures")
MODELS = tuple(figures.NAMES)
KEY = ["date", "gap_id", "row", "col"]
METRICS = ["mae_c", "rmse_c", "mbe_c"]
ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def verify(path, expected):
    if digest(path) != expected:
        raise ValueError(f"Checksum mismatch: {path}")
    return path


def upstream(root, cfg):
    run = root / "output/runs/step-05" / cfg["step05_run"]
    model = json.loads((run / "run.json").read_bytes())
    identity = {k:v for k,v in model.items() if k not in ("checks", "output_sha256")}
    if hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:16] != run.name:
        raise ValueError("Unexpected step-05 run identity")
    selected = json.loads(verify(run / "selection.json", model["output_sha256"]["selection.json"]).read_bytes())
    features = root / "data/processed/features" / model["config"]["step04_run"]
    manifest = json.loads(verify(features / "processing.json", model["step04_manifest_sha256"]).read_bytes())
    design_dir = root / "output/runs/step-03" / manifest["config"]["step03_run"]
    design = json.loads(verify(design_dir / "design.json", manifest["step03_design_sha256"]).read_bytes())
    splits = pd.read_csv(verify(design_dir / "date_splits.csv", design["output_sha256"]["date_splits.csv"]))
    catalog = pd.read_csv(verify(design_dir / "gap_catalog.csv", design["output_sha256"]["gap_catalog.csv"]))
    gaps = catalog[catalog.split == "test"].set_index("gap_id")
    days = sorted(splits.loc[splits.split == "test", "date"])
    if not gaps.index.is_unique or set(gaps.date) != set(days) or set(days) != set(design["config"]["frozen_test_dates"]):
        raise ValueError("Inconsistent held-out dates or gaps")
    for day, group in gaps.groupby("date"):
        folder, = group.raster_dir.unique()
        verify(root / folder / "lst_c.tif", manifest["daily_lst_sha256"][day])
    predictions = verify(run / "test_predictions.parquet", model["output_sha256"]["test_predictions.parquet"])
    targets = verify(features / "test/targets.parquet", manifest["output_sha256"]["test/targets.parquet"])
    return gaps, days, selected, predictions, targets


def combine(predictions, targets, gaps, selected, edges):
    pred, truth = (pd.read_parquet(path).set_index(KEY).sort_index() for path in (predictions, targets))
    if (not pred.index.is_unique or not truth.index.is_unique or not pred.index.equals(truth.index)
            or not pred.size_m.equals(truth.size_m) or not truth.development_fold.isna().all()
            or not (pred.radius_m == selected["shared_radius_m"]).all()):
        raise ValueError("Test keys, gap size, split or selected radius mismatch")
    frame = truth.drop(columns="development_fold").join(pred.drop(columns="size_m")).reset_index()
    count = frame.groupby("gap_id").size().sort_index()
    expected = gaps.loc[frame.gap_id]
    if (set(count.index) != set(gaps.index) or not np.array_equal(count, gaps.loc[count.index, "valid_targets"])
            or not np.array_equal(frame.date, expected.date) or not np.array_equal(frame.size_m, expected.size_m)
            or not np.isfinite(frame.y_lst_c).all() or np.isinf(frame.nearest_visible_m).any()
            or (frame.nearest_visible_m.dropna() <= 0).any()):
        raise ValueError("Test target counts, reference values or geometry differ from the design")
    for col, start in (("row", "row_start"), ("col", "col_start")):
        offset = frame[col].to_numpy() - expected[start].to_numpy()
        if not ((offset >= 0) & (offset < expected.size_cells.to_numpy())).all():
            raise ValueError("Target outside its recorded gap")
    for model in MODELS:
        prediction = frame[f"pred_{model}_c"]
        if np.isinf(prediction).any():
            raise ValueError(f"Infinite predictions for {model}")
        frame[f"error_{model}_c"] = prediction - frame.y_lst_c
    frame["common_predicted"] = frame[[f"pred_{m}_c" for m in MODELS]].notna().all(axis=1)
    frame["water_group"] = np.where(expected.flagged_water_cells.to_numpy() > 0, "flagged_water", "no_flagged_water")
    labels = [f"≤{edges[0]}", *[f"{lo}–{hi}" for lo,hi in zip(edges, edges[1:])], f">{edges[-1]}"]
    frame["distance_group"] = pd.cut(frame.nearest_visible_m, [-np.inf, *edges, np.inf],
                                      labels=labels, right=True).astype("string").fillna("No visible land")
    return frame, labels + ["No visible land"]


def daily_metrics(group):
    common = group.common_predicted
    rows = []
    for model in MODELS:
        all_errors = group[f"error_{model}_c"]
        errors = all_errors[common].to_numpy()
        rows.append(dict(model=model, targets=len(group), gaps=int(group.gap_id.nunique()), predicted=int(all_errors.count()),
                         common_pixels=len(errors), coverage=all_errors.count()/len(group) if len(group) else np.nan,
                         mae_c=float(np.abs(errors).mean()) if len(errors) else np.nan,
                         rmse_c=float(np.sqrt(np.mean(errors**2))) if len(errors) else np.nan,
                         mbe_c=float(errors.mean()) if len(errors) else np.nan))
    return rows


def aggregate(daily, keys):
    rows = []
    for key, part in daily.groupby(keys, sort=False, dropna=False):
        values = key if isinstance(key, tuple) else (key,)
        rows.append(dict(zip(keys, values), dates_with_targets=int((part.targets > 0).sum()),
                         dates_scored=int((part.common_pixels > 0).sum()),
                         **{c:int(part[c].sum()) for c in ("targets", "gaps", "predicted", "common_pixels")},
                         **{c:part[c].mean() for c in ["coverage", *METRICS]}))
    return pd.DataFrame(rows)


def evaluate(frame, days, sizes, bins):
    daily, strata = [], []
    for day in days:
        part = frame[frame.date == day]
        daily.extend(dict(date=day, **row) for row in daily_metrics(part))
        for size in sizes:
            patch = part[part.size_m == size]
            groups = [("size", "all", patch)]
            groups.extend(("distance", label, patch[patch.distance_group == label]) for label in bins)
            groups.extend(("water", label, patch[patch.water_group == label]) for label in ["flagged_water","no_flagged_water"])
            for axis, label, group in groups:
                strata.extend(dict(date=day, size_m=size, stratification=axis, group=label, **r) for r in daily_metrics(group))
    daily, strata = pd.DataFrame(daily), pd.DataFrame(strata)
    return daily, aggregate(daily, ["model"]), strata, aggregate(strata, ["stratification","size_m","group","model"])


def comparisons(daily):
    rows = []
    pairs = [("ridge","idw"), ("rf_full","idw"), ("rf_no_idw","idw"), ("rf_full","ridge"), ("rf_full","rf_no_idw")]
    for day, group in daily.groupby("date"):
        lookup = group.set_index("model")
        for model, reference in pairs:
            a, b = lookup.loc[model], lookup.loc[reference]
            rows.append(dict(date=day, model=model, reference=reference, common_pixels=int(a.common_pixels),
                             model_mae_c=a.mae_c, reference_mae_c=b.mae_c,
                             **{f"delta_{key}":a[key]-b[key] for key in METRICS}))
    daily = pd.DataFrame(rows)
    summary = []
    for (model, reference), group in daily.groupby(["model","reference"], sort=False):
        delta = group.delta_mae_c.dropna()
        summary.append(dict(model=model, reference=reference, dates_scored=len(delta), common_pixels=int(group.common_pixels.sum()),
                            dates_lower_mae=int((delta<0).sum()), dates_equal_mae=int((delta==0).sum()),
                            dates_higher_mae=int((delta>0).sum()),
                            **{c:group[c].mean() for c in ["model_mae_c","reference_mae_c",*[f"delta_{m}" for m in METRICS]]}))
    return daily, pd.DataFrame(summary)


def main(root):
    cfg = json.loads((root / "config/step-06_evaluation.json").read_bytes())
    edges = cfg["distance_upper_bounds_m"]
    if not edges or edges != sorted(set(edges)) or edges[0] <= 0:
        raise ValueError("Distance limits must be positive and increasing")
    gaps, days, selected, pred_path, truth_path = upstream(root, cfg)
    cases = figures.choose_cases(root, gaps, cfg)
    frame, bins = combine(pred_path, truth_path, gaps, selected, edges)
    sizes = sorted(gaps.size_m.unique())
    daily, headline, daily_strata, strata = evaluate(frame, days, sizes, bins)
    paired, paired_mean = comparisons(daily)
    ablation = paired[(paired.model=="rf_full") & (paired.reference=="rf_no_idw")].copy()
    ablation_mean = paired_mean[(paired_mean.model=="rf_full") & (paired_mean.reference=="rf_no_idw")]
    ablation = pd.concat([ablation, ablation_mean.assign(date="date_mean")[ablation.columns]], ignore_index=True)
    metadata = dict(config=cfg, script_sha256=digest(Path(__file__)), plot_script_sha256=digest(Path(figures.__file__)),
                    test_predictions_sha256=digest(pred_path), test_targets_sha256=digest(truth_path),
                    step05_manifest_sha256=digest(pred_path.parent/"run.json"),
                    numpy=np.__version__, pandas=pd.__version__, pyarrow=pyarrow.__version__,
                    matplotlib=matplotlib.__version__, rasterio=rasterio.__version__)
    run_id = hashlib.sha256(json.dumps(metadata,sort_keys=True).encode()).hexdigest()[:16]
    base = root / "output/runs/step-06"
    base.mkdir(parents=True, exist_ok=True)
    run = base / run_id
    with TemporaryDirectory(dir=base, prefix=".build-") as tmp:
        stage = Path(tmp) / "artifacts"
        tables, plots = stage / "tables", stage / "figures"
        tables.mkdir(parents=True)
        plots.mkdir()
        for name, table in dict(model_summary=headline, per_date=daily, paired_by_date=paired,
                                paired_summary=paired_mean, ablation=ablation, stratified_by_date=daily_strata,
                                stratified_summary=strata, cases=cases).items():
            table.to_csv(tables / f"{name}.csv", index=False, encoding="utf-8-sig")
        frame.to_parquet(stage / "scored_pixels.parquet", index=False)
        distance = strata[strata.stratification == "distance"]
        plotted = bins if (frame.distance_group == bins[-1]).any() else bins[:-1]
        figures.distance_plot(distance, plotted, plots / "distance_and_coverage.png")
        figures.paired_plot(paired, plots / "paired_date_mae.png")
        figures.case_maps(root, gaps, cases, frame, cfg, plots)
        metadata.update(test_dates=days, test_gaps=len(gaps), test_targets=len(frame),
                        common_predicted=int(frame.common_predicted.sum()), frozen_settings=selected,
                        metrics="Errors on the all-model prediction intersection, within date then date-equal. "
                                "RMSE is averaged after taking the square root within each date. MBE = prediction minus reference. "
                                "Coverage is model-specific predicted/all scorable targets within date, then date-equal. "
                                "Empty date strata have null metrics. Counts are sums of date counts; gaps can span distance bins.",
                        stratification="Distance in metres to nearest same-date visible land after hiding the square, uncapped; "
                                       "intervals are right-closed. Water flag means at least one step-02 water-flagged cell in the gap.",
                        cases="Choose closest to configured context-SD quantile for a mostly observed 300 m square without "
                              "flagged water, then closest to configured water-fraction quantile among water-positive 600 m "
                              "squares on other days. Both require sufficient visible outer ring; ties by gap ID. No errors used.",
                        scope="Recovery of quality-screened clear-sky Landsat LST under artificial gaps, June–August 2020–2022.")
        metadata["output_sha256"] = {p.relative_to(stage).as_posix():digest(p)
                                     for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "evaluation.json").write_text(json.dumps(metadata, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        try:
            stage.rename(run)
        except OSError:
            if not run.is_dir():
                raise
            for p in sorted(stage.rglob("*")):
                dest = run / p.relative_to(stage)
                if p.is_dir():
                    dest.mkdir(exist_ok=True)
                elif not dest.exists() or digest(p)!=digest(dest):
                    p.replace(dest)
    print(headline.to_string(index=False))
    print(run)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    main(parser.parse_args().root.resolve())
