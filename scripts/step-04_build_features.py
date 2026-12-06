# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.4", "pyarrow==26.0.0", "rasterio==1.5.2"]
# ///
"""Build same-date, whole-gap-masked LST predictors for the frozen step-03 benchmark."""

import argparse
import csv
import hashlib
import json
import math
import shutil
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import rasterio


ROOT = Path(__file__).resolve().parents[1]
KEY = ["date", "gap_id", "row", "col"]
BASE_FEATURES = ["mean_lst_c", "std_lst_c", "nearest_m", "farthest_m", "neighbor_count"]


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def load_design(root, run_id):
    run = root / "output/runs/step-03" / run_id
    if digest(run / "design.json")[:16] != run_id:
        raise ValueError("Step-03 design fingerprint mismatch")
    design = json.loads((run / "design.json").read_bytes())
    for name, expected in design["output_sha256"].items():
        if digest(run / name) != expected:
            raise ValueError(f"Step-03 artifact changed: {name}")
    dates = {row["date"]: row for row in read_csv(run / "date_splits.csv")}
    groups = defaultdict(list)
    seen = set()
    for gap in read_csv(run / "gap_catalog.csv"):
        item = dates[gap["date"]]
        if (gap["gap_id"] in seen or item["split"] not in ("development", "test")
                or any(item[k] != gap[k] for k in ("split", "development_fold", "raster_dir"))):
            raise ValueError(f"Inconsistent gap or split: {gap['gap_id']}")
        seen.add(gap["gap_id"])
        groups[gap["date"]].append(gap)
    return design, groups


def load_day(folder, day, design):
    arrays = {}
    for name in ("valid_land.tif", "quality.tif", "lst_c.tif"):
        path = folder / name
        if name in design["input_mask_sha256"][day] and digest(path) != design["input_mask_sha256"][day][name]:
            raise ValueError(f"Step-03 mask has changed: {path}")
        with rasterio.open(path) as ds:
            if (ds.tags().get("date") != day or ds.tags().get("run") != design["step02_run"]
                    or ds.crs.to_string() != design["grid_crs"] or list(ds.shape) != design["shape"]
                    or list(ds.transform)[:6] != design["affine"]):
                raise ValueError(f"Inconsistent date or grid: {path}")
            arrays[name] = ds.read(1, masked=True).filled(np.nan) if name == "lst_c.tif" else ds.read(1)
    lst = arrays["lst_c.tif"]
    valid = np.isfinite(lst)
    target = arrays["valid_land.tif"] == 1
    if not np.array_equal(valid, arrays["quality.tif"] == 10) or np.any(target & ~valid):
        raise ValueError(f"LST and quality masks disagree on {day}")
    return lst, target


def search_offsets(cell, max_radius):
    halo = math.ceil(max_radius / cell)
    axis = np.arange(-halo, halo + 1, dtype="int32")
    dr, dc = np.meshgrid(axis, axis, indexing="ij")
    d2 = dr*dr + dc*dc
    chosen = (d2 > 0) & (d2*cell**2 <= max_radius**2)
    dr, dc, d2 = dr[chosen], dc[chosen], d2[chosen]
    # Relative row/column ties are identical to global row/column ties for each target.
    order = np.lexsort((dc, dr, d2))
    return halo, dr[order], dc[order], np.sqrt(d2[order].astype("float64")) * cell


def ranked_neighbors(tile, rows, cols, r0, c0, side, k, offsets):
    """rows/cols are local to the square; tile has a halo on each side, padded with NaN."""
    halo, dr, dc, distance = offsets
    visible = tile.copy()
    visible[halo:halo+side, halo:halo+side] = np.nan
    width = visible.shape[1]
    strides = dr*width + dc
    flat = visible.ravel()
    shape = (len(rows), k)
    nr = np.full(shape, -1, dtype="int32")
    nc = np.full_like(nr, -1)
    distances = np.full(shape, np.nan)
    values = np.full(shape, np.nan)
    for i, (r, c) in enumerate(zip(rows, cols)):
        samples = flat[(r+halo)*width + c+halo + strides]
        ix = np.flatnonzero(np.isfinite(samples))[:k]
        sl = slice(len(ix))
        nr[i, sl], nc[i, sl] = r0+r+dr[ix], c0+c+dc[ix]
        distances[i, sl], values[i, sl] = distance[ix], samples[ix]
    return nr, nc, distances, values


def make_features(distances, values, radius, powers):
    eligible = distances <= radius
    count = eligible.sum(axis=1)
    denominator = np.where(count > 0, count, np.nan)
    v = np.where(eligible, values, 0)
    mean = v.sum(axis=1) / denominator
    squared = np.where(eligible, (v-mean[:, None])**2, 0)
    last = np.maximum(count-1, 0)
    features = dict(mean_lst_c=mean, std_lst_c=np.sqrt(squared.sum(axis=1)/denominator),
                    nearest_m=np.where(count, distances[:, 0], np.nan),
                    farthest_m=np.where(count, distances[np.arange(len(last)), last], np.nan),
                    neighbor_count=count.astype("int8"))
    for p in powers:
        weights = np.zeros_like(distances)
        np.power(distances, -float(p), out=weights, where=eligible)
        features[f"idw_p{p}_c"] = (weights*v).sum(axis=1) / np.where(count, weights.sum(axis=1), np.nan)
    return features


def diagnostic_nearest(distances, rows, cols, visible_positions, r0, c0, side, cell):
    # Diagnostic distance is uncapped. This preserves distance bins for non-predicted targets.
    nearest = distances[:, 0].copy()
    missing = np.flatnonzero(~np.isfinite(nearest))
    if missing.size:
        vr, vc = visible_positions
        outside = (vr < r0) | (vr >= r0+side) | (vc < c0) | (vc >= c0+side)
        vr, vc = vr[outside], vc[outside]
        if vr.size:
            for i in missing:
                nearest[i] = np.sqrt(np.min((vr-rows[i])**2 + (vc-cols[i])**2))*cell
    return nearest


def write_table(writer, columns):
    # Preserve null-capable float columns even for an entirely unsupported group.
    arrays = {name: pa.array(value, from_pandas=True) for name, value in columns.items()}
    writer.write_table(pa.table(arrays, schema=writer.schema))


def schemas(powers):
    key = [(k, pa.string() if k in ("date", "gap_id") else pa.int32()) for k in KEY]
    meta = [("size_m", pa.int16()), ("development_fold", pa.int8())]
    features = [(k, pa.int8() if k == "neighbor_count" else pa.float64())
                for k in BASE_FEATURES + [f"idw_p{p}_c" for p in powers]]
    return {
        "targets": pa.schema(key + meta + [("y_lst_c", pa.float64()), ("nearest_visible_m", pa.float64())]),
        "features": pa.schema(key + meta + [("radius_m", pa.int16())] + features),
        "neighbors": pa.schema(key + [("rank", pa.int8()), ("neighbor_row", pa.int32()),
            ("neighbor_col", pa.int32()), ("distance_m", pa.float64()), ("lst_c", pa.float64())]),
    }


def column_keys(gap, rows, cols):
    return dict(date=[gap["date"]]*len(rows), gap_id=[gap["gap_id"]]*len(rows), row=rows, col=cols)


def process_gap(gap, target, padded, image, positions, cfg, offsets, cell, writers, coverage):
    r0, c0, n = (int(gap[k]) for k in ("row_start", "col_start", "size_cells"))
    if not (0 <= r0 <= image.shape[0]-n and 0 <= c0 <= image.shape[1]-n and n*cell == int(gap["size_m"])):
        raise ValueError(f"Invalid footprint: {gap['gap_id']}")
    r, c = np.nonzero(target[r0:r0+n, c0:c0+n])
    if len(r) != int(gap["valid_targets"]) or not len(r):
        raise ValueError(f"Target count mismatch: {gap['gap_id']}")
    rows, cols = (r+r0).astype("int32"), (c+c0).astype("int32")
    y = image[rows, cols].astype("float64")
    h = offsets[0]
    tile = padded[r0:r0+n+2*h, c0:c0+n+2*h]
    args = (r, c, r0, c0, n, cfg["max_neighbors"], offsets)
    ranked = ranked_neighbors(tile, *args)
    nr, nc, distances, values = ranked
    row, rank0 = np.nonzero(np.isfinite(distances))
    vr, vc = nr[row, rank0], nc[row, rank0]
    if (np.any((vr >= r0) & (vr < r0+n) & (vc >= c0) & (vc < c0+n))
            or not np.array_equal(values[row, rank0], image[vr, vc])):
        raise ValueError(f"Hidden or inconsistent neighbor: {gap['gap_id']}")

    # Re-enter the same search with altered hidden temperatures (including non-HK context).
    changed = tile.astype("float64")
    changed[h:h+n, h:h+n] += 10
    altered = ranked_neighbors(changed, *args)
    if (not np.array_equal(changed[h+r, h+c], y+10, equal_nan=True)
            or not all(np.array_equal(a, b, equal_nan=True) for a, b in zip(ranked, altered))):
        raise ValueError(f"Hidden-value perturbation failed: {gap['gap_id']}")
    nearest = diagnostic_nearest(distances, rows, cols, positions, r0, c0, n, cell)
    key = column_keys(gap, rows, cols)
    fold = int(gap["development_fold"]) if gap["development_fold"] else None
    meta = dict(size_m=np.full(len(r), int(gap["size_m"]), dtype="int16"), development_fold=[fold]*len(r))
    write_table(writers["targets"], dict(**key, **meta, y_lst_c=y, nearest_visible_m=nearest))
    write_table(writers["neighbors"], dict(**column_keys(gap, rows[row], cols[row]),
                rank=(rank0+1).astype("int8"), neighbor_row=vr, neighbor_col=vc,
                distance_m=distances[row, rank0], lst_c=values[row, rank0]))
    for radius in cfg["radii_m"]:
        features = make_features(distances, values, radius, cfg["idw_powers"])
        again = make_features(altered[2], altered[3], radius, cfg["idw_powers"])
        if not all(np.array_equal(v, again[k], equal_nan=True) for k, v in features.items()):
            raise ValueError(f"Predictors changed under perturbation: {gap['gap_id']}")
        write_table(writers["features"], dict(**key, **meta, radius_m=np.full(len(r), radius, dtype="int16"),
                                               **features))
        count = features["neighbor_count"]
        entry = coverage[(gap["split"], gap["date"], int(gap["size_m"]), radius)]
        entry.update(gaps=1, targets=len(r), predicted_support=int((count > 0).sum()),
                     no_neighbors=int((count == 0).sum()), full_k=int((count == cfg["max_neighbors"]).sum()))


def main(root):
    cfg = json.loads((root / "config/step-04_features.json").read_bytes())
    design, days = load_design(root, cfg["step03_run"])
    radii, powers, k = cfg["radii_m"], cfg["idw_powers"], cfg["max_neighbors"]
    if (not radii or not powers or not 1 <= k <= 127 or len(set(radii)) != len(radii)
            or len(set(powers)) != len(powers) or any(type(x) is not int or x <= 0 for x in [*radii, *powers])):
        raise ValueError("Expected positive, distinct radius and exponent candidates")
    cell, shear_x, _, shear_y, step_y, _ = design["affine"]
    if cell != -step_y or cell <= 0 or shear_x or shear_y or design["grid_crs"] != "EPSG:2326":
        raise ValueError("Expected the square, north-up Hong Kong metric grid")
    offsets = search_offsets(cell, max(radii))
    lst_hash = {day: digest(root / gaps[0]["raster_dir"] / "lst_c.tif") for day, gaps in sorted(days.items())}
    record = dict(config=cfg, step02_run=design["step02_run"], script_sha256=digest(Path(__file__)),
                  step03_design_sha256=digest(root / "output/runs/step-03" / cfg["step03_run"] / "design.json"),
                  daily_lst_sha256=lst_hash, numpy=np.__version__, pyarrow=pa.__version__, rasterio=rasterio.__version__,
                  target_key=KEY, feature_key=KEY+["radius_m"], cell_m=cell,
                  predictor_columns_by_power={p: BASE_FEATURES + [f"idw_p{p}_c"] for p in powers},
                  neighborhood="Same-date finite LST on working grid, including valid context outside HK. "
                               "Hide the entire square for each independent reconstruction. Rank by squared "
                               "centre distance, then ascending grid row and column. Radius is inclusive.",
                  missing="Zero neighbors: retain target, count=0, other predictors null. Population SD "
                          "uses ddof=0; one neighbor yields SD zero. Distances in metres, temperatures in Celsius.",
                  distance_diagnostic="targets.nearest_visible_m includes observations beyond the largest "
                                      "search radius. Null if no same-date visible land remains anywhere on the grid.")
    run_id = hashlib.sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()[:16]
    base = root / "data/processed/features"
    base.mkdir(parents=True, exist_ok=True)
    run = base / run_id
    coverage = defaultdict(Counter)
    with TemporaryDirectory(dir=base, prefix=".build-") as tmp:
        staged = Path(tmp) / "artifacts"
        staged.mkdir()
        with ExitStack() as stack:
            writers = {}
            for split in ("development", "test"):
                folder = staged / split
                folder.mkdir()
                writers[split] = {name: stack.enter_context(pq.ParquetWriter(
                    folder / f"{name}.parquet", schema, compression="zstd"))
                    for name, schema in schemas(powers).items()}
            for day, gaps in sorted(days.items()):
                image, target = load_day(root / gaps[0]["raster_dir"], day, design)
                positions = np.nonzero(np.isfinite(image))
                padded = np.pad(image, offsets[0], constant_values=np.nan)
                for gap in gaps:
                    process_gap(gap, target, padded, image, positions, cfg, offsets, cell, writers[gap["split"]], coverage)
        summary = staged / "feature_coverage.csv"
        with summary.open("w", encoding="utf-8-sig", newline="") as file:
            fields = ["run", "split", "date", "size_m", "radius_m", "gaps", "targets", "predicted_support",
                      "no_neighbors", "full_k", "support_fraction"]
            writer = csv.DictWriter(file, fieldnames=fields)
            writer.writeheader()
            for (split, day, size, radius), counts in sorted(coverage.items()):
                writer.writerow(dict(run=run_id, split=split, date=day, size_m=size, radius_m=radius, **counts,
                                     support_fraction=counts["predicted_support"]/counts["targets"]))
        record["checks"] = dict(perturbation_c=10, gaps_checked=sum(map(len, days.values())),
                                targets_checked=sum(int(g["valid_targets"]) for group in days.values() for g in group),
                                neighbor_identity_and_all_feature_values_unchanged=True)
        record["output_sha256"] = {p.relative_to(staged).as_posix(): digest(p)
                                   for p in sorted(staged.rglob("*")) if p.is_file()}
        (staged / "processing.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        try:
            staged.rename(run)
        except OSError:
            if not run.is_dir():
                raise
            for artifact in sorted(staged.rglob("*")):
                dest = run / artifact.relative_to(staged)
                if artifact.is_dir():
                    dest.mkdir(exist_ok=True)
                elif not dest.exists() or digest(artifact) != digest(dest):
                    artifact.replace(dest)
    checks = root / "output/checks"
    with TemporaryDirectory(dir=checks) as tmp:
        latest = checks / "feature_coverage.csv"
        copy = Path(tmp) / latest.name
        shutil.copyfile(run / latest.name, copy)
        if not latest.exists() or digest(latest) != digest(copy):
            copy.replace(latest)
    print(f"{record['checks']['targets_checked']} targets from {record['checks']['gaps_checked']} gaps. {run}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    main(parser.parse_args().root.resolve())
