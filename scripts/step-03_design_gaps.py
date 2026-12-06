# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.4", "rasterio==1.5.2"]
# ///
"""Freeze date splits and sample non-overlapping square gaps using step-02 masks."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import rasterio


ROOT = Path(__file__).resolve().parents[1]
GAP_COLUMNS = (
    "gap_id date split development_fold size_m size_cells row_start col_start "
    "x_west_m y_north_m valid_targets valid_fraction flagged_water_cells raster_dir"
).split()


def sha256(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def write_csv(path, rows, columns=None):
    with path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=columns or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def split_dates(daily, cfg):
    test = set(cfg["frozen_test_dates"])
    eligible = {r["date"] for r in daily if r["gap_screening_status"] == "candidate"}
    pilot = cfg["reserved_development_date"]
    if not test <= eligible or pilot not in eligible - test:
        raise ValueError("Step-02 eligibility no longer supports the frozen test dates or development pilot")
    # Balance folds by date count and spread each fold through the three summers.
    folds = {day: 1 + i % cfg["development_folds"] for i, day in enumerate(sorted(eligible - test))}
    splits = []
    for r in daily:
        day = r["date"]
        split = "excluded"
        if day in folds:
            split = "development"
        elif day in test:
            split = "test"
        splits.append(dict(date=day, split=split, development_fold=folds.get(day, ""),
                           step02_status=r["gap_screening_status"], raster_dir=r["raster_dir"]))
    return splits


def window_counts(mask, sizes):
    # A summed-area table gives counts for every fully in-grid square, including edge origins.
    integral = np.zeros((mask.shape[0] + 1, mask.shape[1] + 1), dtype="int32")
    integral[1:, 1:] = np.cumsum(mask, axis=0, dtype="int32")
    np.cumsum(integral, axis=1, out=integral)
    for n in sizes:
        yield (integral[n:, n:] - integral[:-n, n:] - integral[n:, :-n] + integral[:-n, :-n])


def candidate_pools(valid, water, sizes, min_percent, seed, day):
    pools = {}
    date_number = int(day.replace("-", ""))
    for n, target_counts, water_counts in zip(sizes, window_counts(valid, sizes),
                                               window_counts(water, sizes), strict=True):
        origins = np.flatnonzero(target_counts >= math.ceil(n*n*min_percent/100))
        # Shuffle once at the lowest design threshold. Higher thresholds filter the same ranking.
        rng = np.random.Generator(np.random.PCG64([seed, date_number, n]))
        rng.shuffle(origins)
        rows, cols = np.unravel_index(origins, target_counts.shape)
        pools[n] = (rows, cols, target_counts[rows, cols], water_counts[rows, cols])
    return pools


def sample_date(pools, percent, shape, quota):
    occupied = np.zeros(shape, dtype=bool)
    queues, records, totals = {}, {}, {}
    for n, (_, _, target, water) in pools.items():
        eligible = target >= math.ceil(n*n*percent/100)
        queues[n] = iter(np.flatnonzero(eligible))
        records[n] = []
        totals[n] = (int(eligible.sum()), int((eligible & (water > 0)).sum()))

    # Give the larger size the first turn; alternate until each queue is full or exhausted.
    active = sorted(queues, reverse=True)
    while active:
        for n in active.copy():
            rows, cols, target, water = pools[n]
            for idx in queues[n]:
                r, c = int(rows[idx]), int(cols[idx])
                square = occupied[r:r+n, c:c+n]
                if square.any():
                    continue
                square[:] = True
                records[n].append((r, c, int(target[idx]), int(water[idx])))
                if len(records[n]) == quota:
                    active.remove(n)
                break
            else:
                active.remove(n)
    return records, totals


def design_date(root, date_info, grid, cfg, thresholds):
    folder = root / date_info["raster_dir"]
    with (rasterio.open(folder / "valid_land.tif") as target,
          rasterio.open(folder / "quality.tif") as quality):
        for ds in (target, quality):
            if (ds.tags().get("date") != date_info["date"] or ds.tags().get("run") != folder.parent.name
                    or ds.crs.to_string() != grid["crs"] or ds.shape != (grid["height"], grid["width"])
                    or list(ds.transform)[:6] != grid["affine"]):
                raise ValueError(f"Inconsistent step-02 date or grid: {ds.name}")
        mask = target.read(1)
        status = quality.read(1)
        counts = (mask == 1)
        valid_code = int(next(k for k, v in grid["status_codes"].items() if v == "valid_land"))
        water_code = int(next(k for k, v in grid["status_codes"].items() if v == "water"))
        if (np.any(mask > 1) or np.any(counts & (status != valid_code))
                or int(counts.sum()) != int(date_info["hk_valid_targets"])):
            raise ValueError(f"Invalid target mask: {folder}")
        cell = target.transform.a
        sizes = [round(m / cell) for m in cfg["sizes_m"]]
        if (not all(m == n*cell and 0 < n <= min(mask.shape) for m, n in zip(cfg["sizes_m"], sizes))
                or target.transform.e != -cell or target.transform.b != 0 or target.transform.d != 0):
            raise ValueError("Gap sizes require a square north-up metric grid")
        pools = candidate_pools(counts, status == water_code, sizes, min(cfg["candidate_valid_percent"]),
                                cfg["seed"], date_info["date"])
    return {p: sample_date(pools, p, mask.shape, cfg["max_gaps_per_date_per_size"]) for p in thresholds}


def calibrate(dev, cfg):
    levels = sorted(cfg["candidate_valid_percent"])
    baseline = levels[0]
    rows = []
    for p in levels:
        supported = sum(all(len(gaps) >= cfg["calibration_min_gaps_each_size"]
                            for gaps in options[p][0].values()) for options in dev.values())
        passed = supported >= math.ceil(len(dev) * cfg["calibration_min_share_of_dev_dates"])
        result = dict(min_valid_percent=p, dev_dates=len(dev), dates_with_min_gaps_both_sizes=supported)
        for m in cfg["sizes_m"]:
            n = m // 30
            retention = []
            for options in dev.values():
                original = options[baseline][1][n][1]
                if original:
                    retention.append(options[p][1][n][1] / original)
            median = float(np.median(retention)) if retention else None
            result[f"water_reference_dates_{m}m"] = len(retention)
            result[f"median_water_origin_retention_{m}m"] = median
            result[f"sampled_gaps_{m}m"] = sum(len(opts[p][0][n]) for opts in dev.values())
            if median is not None and median < cfg["calibration_min_water_origin_retention"]:
                passed = False
        rows.append(dict(result, meets_criteria=passed))
    feasible = [r["min_valid_percent"] for r in rows if r["meets_criteria"]]
    selected = max(feasible, default=baseline)
    for row in rows:
        row["selected"] = row["min_valid_percent"] == selected
    return selected, rows


def main(root):
    cfg = json.loads((root / "config/step-03_gaps.json").read_bytes())
    levels = sorted(cfg["candidate_valid_percent"])
    if (not levels or not all(isinstance(p, int) and 0 < p <= 100 for p in levels)
            or not cfg["sizes_m"] or len(set(cfg["sizes_m"])) != len(cfg["sizes_m"])
            or not 1 <= cfg["calibration_min_gaps_each_size"] <= cfg["max_gaps_per_date_per_size"]
            or not 0 < cfg["calibration_min_share_of_dev_dates"] <= 1
            or not 0 <= cfg["calibration_min_water_origin_retention"] <= 1
            or cfg["development_folds"] < 2):
        raise ValueError("Invalid step-03 configuration")
    daily_path = root / "output/checks/daily_quality.csv"
    with daily_path.open(encoding="utf-8-sig", newline="") as file:
        daily = sorted(csv.DictReader(file), key=lambda r: r["date"])
    by_date = {r["date"]: r for r in daily}
    run_dirs = {(root / r["raster_dir"]).parent for r in daily}
    if len(by_date) != len(daily) or len(run_dirs) != 1:
        raise ValueError("Expected unique dates from one step-02 run")
    upstream = run_dirs.pop()
    grid = json.loads((upstream / "processing.json").read_bytes())
    if grid["affine"][0] != 30 or grid["crs"] != "EPSG:2326":
        raise ValueError("Expected the proposal's 30 m Hong Kong grid")
    splits = split_dates(daily, cfg)
    dev = {s["date"]: design_date(root, by_date[s["date"]], grid, cfg, levels)
           for s in splits if s["split"] == "development"}
    selected, calibration = calibrate(dev, cfg)
    results = {day: options[selected] for day, options in dev.items()}
    # Test masks are opened only after the common threshold and quota have been fixed.
    for s in splits:
        if s["split"] == "test":
            results[s["date"]] = design_date(root, by_date[s["date"]], grid, cfg, [selected])[selected]

    catalog, summary = [], []
    for s in splits:
        day = s["date"]
        for m in cfg["sizes_m"]:
            n = m // 30
            quota = cfg["max_gaps_per_date_per_size"] if day in results else 0
            picked = results[day][0][n] if day in results else []
            available, watery = results[day][1][n] if day in results else ("", "")
            for r, c, count, water in picked:
                catalog.append(dict(date=day, split=s["split"], development_fold=s["development_fold"],
                                    raster_dir=s["raster_dir"], gap_id=f"{day}_{m}m_r{r}_c{c}", size_m=m, size_cells=n,
                                    row_start=r, col_start=c, x_west_m=grid["affine"][2]+30*c,
                                    y_north_m=grid["affine"][5]-30*r, valid_targets=count,
                                    valid_fraction=count/(n*n), flagged_water_cells=water))
            summary.append(dict(s, size_m=m, eligible_origins=available, origins_with_flagged_water=watery,
                                requested=quota, drawn=len(picked), shortfall=quota-len(picked),
                                valid_targets=sum(g[2] for g in picked),
                                gaps_with_flagged_water=sum(g[3] > 0 for g in picked)))

    design = dict(
        config=cfg, selected_valid_percent=selected, step02_run=upstream.name, grid_crs=grid["crs"],
        affine=grid["affine"], shape=[grid["height"], grid["width"]], numpy=np.__version__,
        rasterio=rasterio.__version__, daily_index_sha256=sha256(daily_path), script_sha256=sha256(Path(__file__)),
        input_mask_sha256={
            day: {name: sha256(root / by_date[day]["raster_dir"] / name)
                  for name in ("valid_land.tif", "quality.tif")}
            for day in sorted(results)
        },
        calibration_rule="Highest threshold with adequate development dates and median retention of "
                         "eligible water-containing origins at each size, relative to the lowest threshold. "
                         "Fallback to lowest threshold if none qualify. Dates with zero baseline water "
                         "origins are omitted from the water retention median.",
        water_definition="Step-02 first-band water reason in a square; observed water flags give partial "
                         "coastal evidence. Clouds and earlier QA failures can hide water.",
        sampling="PCG64 seeded with [seed, YYYYMMDD, side in cells]. Randomize all top-left origins "
                 "eligible at lowest threshold per size; alternate large and small greedy draws. "
                 "All sampled square footprints are disjoint within each date, including mixed sizes.",
        reconstruction="Zero-based row_start, col_start; exclusive ends start + size_cells. Hide the "
                       "entire square, including outside-HK context within it. For each gap start from "
                       "the original day. Targets are cells of valid_land.tif == 1 inside the square.",
        valid_fraction="HK valid target cells divided by all cells in the square. Sampling uses only "
                       "validity and water masks; no temperature, neighbor availability or model scores.",
    )
    base = root / "output/runs/step-03"
    base.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=base, prefix=".build-") as tmp:
        stage = Path(tmp) / "artifacts"
        stage.mkdir()
        write_csv(stage / "date_splits.csv", splits)
        write_csv(stage / "gap_catalog.csv", catalog, GAP_COLUMNS)
        write_csv(stage / "daily_gap_summary.csv", summary)
        write_csv(stage / "development_calibration.csv", calibration)
        design["output_sha256"] = {p.name: sha256(p) for p in sorted(stage.glob("*.csv"))}
        design_file = stage / "design.json"
        design_file.write_text(json.dumps(design, indent=2) + "\n", encoding="utf-8")
        run = base / sha256(design_file)[:16]
        try:
            stage.rename(run)
        except OSError:
            if not run.is_dir():
                raise
            for artifact in stage.iterdir():
                dest = run / artifact.name
                if not dest.exists() or sha256(dest) != sha256(artifact):
                    artifact.replace(dest)
    print(f"Minimum valid fraction {selected}%. {len(catalog)} gaps. {run}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    main(parser.parse_args().root.resolve())
