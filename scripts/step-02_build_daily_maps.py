# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.4", "rasterio==1.5.2", "matplotlib==3.11.1", "pyproj==3.8.0"]
# ///
"""Build quality-screened daily Landsat LST maps from the step-01 audit."""

import argparse
import csv
import hashlib
import json
import math
import shutil
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyproj
import rasterio
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from rasterio.features import bounds, geometry_mask
from rasterio.transform import from_origin
from rasterio.warp import transform_geom


ROOT = Path(__file__).resolve().parents[1]
NODATA = -9999.0
# First failing check within a scene. For rejected overlaps, report the
# candidate that progressed furthest through these checks.
STATUS = (
    "no_observation_or_fill", "missing_temperature", "cloud_cirrus_or_dilated_cloud",
    "cloud_shadow", "snow", "water", "saturation_or_occlusion", "unknown_uncertainty",
    "high_uncertainty", "near_cloud_or_unknown_distance", "valid_land",
)
VALID = len(STATUS) - 1


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def inputs(root):
    checks = root / "output/checks"
    summary = json.loads((checks / "audit_summary.json").read_bytes())
    if summary["failed"] or summary["coverage"]["status"] != "pass":
        raise ValueError("Step 01 has unresolved audit issues")
    path = checks / "scene_audit.csv"
    with path.open(encoding="utf-8-sig", newline="") as file:
        rows = list(csv.DictReader(file))
    dates = defaultdict(list)
    if not rows or len({r["scene_id"] for r in rows}) != len(rows) or len(rows) != summary["passed"]:
        raise ValueError("Scene audit contains missing or duplicate entries")
    for row in sorted(rows, key=lambda r: r["scene_id"]):
        if row["status"] != "pass" or row["pair_grid_match"] != "True":
            raise ValueError(f"Unverified input: {row['scene_id']}")
        for role in ("main", "cloud"):
            if digest(root / row[f"{role}_path"]) != row[f"{role}_sha256"]:
                raise ValueError(f"Changed input since step 01: {row[f'{role}_path']}")
        dates[row["date"]].append(row)
    if len(dates) != summary["candidate_dates"]:
        raise ValueError("Candidate date count disagrees with step 01")
    return dates


def common_grid(boundary, cfg):
    crs = cfg["grid_crs"]
    polygon = transform_geom("EPSG:4326", crs, boundary)
    west, south, east, north = bounds(polygon)
    cell, pad = cfg["resolution_m"], cfg["border_context_m"]
    left = math.floor((west - pad) / cell) * cell
    top = math.ceil((north + pad) / cell) * cell
    width = math.ceil((east + pad - left) / cell)
    height = math.ceil((top - south + pad) / cell)
    affine = from_origin(left, top, cell, cell)
    grid = dict(crs=crs, width=width, height=height, transform=affine)
    inside = geometry_mask([polygon], out_shape=(height, width), transform=affine, invert=True)
    return grid, inside


@lru_cache(maxsize=2)
def nearest_cells(src_crs, src_affine, src_width, src_height, dst_crs, dst_affine, width, height):
    """Native pixel containing each target cell centre, or -1 beyond the export."""
    to_source = pyproj.Transformer.from_crs(dst_crs, src_crs, always_xy=True)
    xs = dst_affine.c + (np.arange(width) + 0.5) * dst_affine.a
    lookup = np.empty((height, width), dtype="int32")
    for start in range(0, height, 128):
        stop = min(start + 128, height)
        ys = dst_affine.f + (np.arange(start, stop) + 0.5) * dst_affine.e
        x, y = to_source.transform(*np.meshgrid(xs, ys))
        cols = np.floor((x - src_affine.c) / src_affine.a).astype("int32")
        rows = np.floor((y - src_affine.f) / src_affine.e).astype("int32")
        within = (rows >= 0) & (rows < src_height) & (cols >= 0) & (cols < src_width)
        lookup[start:stop] = np.where(within, rows * src_width + cols, -1)
    return lookup


def aligned_bands(root, row, grid):
    # Sharing one lookup enforces exactly the same nearest source pixel for all five bands.
    with rasterio.open(root / row["main_path"]) as main, rasterio.open(root / row["cloud_path"]) as cloud:
        lookup = nearest_cells(main.crs.to_string(), main.transform, main.width, main.height,
                               grid["crs"], grid["transform"], grid["width"], grid["height"])
        raw = np.empty((5, *lookup.shape), dtype="uint16")
        for band in main.indexes:
            raw[band - 1] = main.read(band).ravel()[lookup]
        raw[4] = cloud.read(1).ravel()[lookup]
    raw[:, lookup < 0] = 0
    return raw


def quality_status(raw, cfg):
    thermal, pixel, radsat, uncertainty, distance = raw
    # Select the first failing condition; zero is a valid QA_RADSAT bit pattern.
    failed = (
        (pixel == 0) | ((pixel & 1) != 0), thermal == 0,
        (pixel & 0b1110) != 0, (pixel & (1 << 4)) != 0,
        (pixel & (1 << 5)) != 0, (pixel & (1 << 7)) != 0, radsat != 0,
        (uncertainty == 0) | (uncertainty > 32767),
        uncertainty > round(cfg["max_uncertainty_k"] * 100),
        (distance == 0) | (distance > 24000) | (distance < round(cfg["min_cloud_distance_km"] * 100)),
    )
    return np.select(failed, np.arange(VALID, dtype="uint8"), default=np.uint8(VALID))


def write_raster(path, bands, descriptions, grid, tags, nodata=None):
    data = bands[0]
    with rasterio.open(path, "w", driver="GTiff", **grid, count=len(bands),
                       dtype=data.dtype, nodata=nodata, compress="deflate", tiled=True,
                       predictor=3 if data.dtype.kind == "f" else 2) as dst:
        for i, (band, label) in enumerate(zip(bands, descriptions, strict=True), start=1):
            dst.write(band, i)
            dst.set_band_description(i, label)
        dst.update_tags(**tags)


def build_date(root, folder, day, scenes, grid, inside, cfg):
    if len(scenes) > 255:
        raise ValueError("Daily source indexes exceed the uint8 raster format")
    status = np.zeros(inside.shape, dtype="uint8")
    source = np.zeros_like(status)
    observed = np.zeros_like(status)
    qualified = np.zeros_like(status)
    selected_dn = np.zeros(inside.shape, dtype="uint16")
    best_uncertainty = np.full_like(selected_dn, 65535)
    for index, scene in enumerate(scenes, start=1):
        raw = aligned_bands(root, scene, grid)
        candidate = quality_status(raw, cfg)
        valid = candidate == VALID
        observed += candidate > 0
        qualified += valid
        # Scenes are in lexical ID order. Equal uncertainty keeps the earlier ID.
        take = valid & (raw[3] < best_uncertainty)
        selected_dn[take] = raw[0][take]
        source[take] = index
        best_uncertainty[take] = raw[3][take]
        np.maximum(status, candidate, out=status)
    valid = status == VALID
    target = inside & valid
    lst = np.full(inside.shape, NODATA, dtype="float32")
    lst[valid] = selected_dn[valid].astype("float64") * 0.00341802 + 149 - 273.15
    scene_ids = [row["scene_id"] for row in scenes]
    tags = dict(date=day, source_ids=json.dumps(scene_ids), run=folder.parent.name)
    folder.mkdir()
    write_raster(folder / "lst_c.tif", [lst], ["land_surface_temperature_C"], grid, tags, NODATA)
    write_raster(folder / "valid_land.tif", [target.astype("uint8")], ["valid_HK_target_0_or_1"],
                 grid, tags)
    write_raster(folder / "quality.tif", [status, source, observed, qualified],
                 ["screening_status", "selected_scene_1_based", "observed_scene_count",
                  "qualified_scene_count"], grid, dict(tags, status_codes=json.dumps(dict(enumerate(STATUS)))))

    values = lst[target]
    counts = np.bincount(status[inside], minlength=len(STATUS))
    stats = dict(date=day, scenes=len(scenes), scene_ids="|".join(scene_ids),
                 hk_admin_cells=int(counts.sum()), hk_observed_cells=int(counts[1:].sum()),
                 hk_overlap_observed_cells=int((inside & (observed > 1)).sum()),
                 hk_qualified_scene_observations=int(qualified[inside].sum()),
                 hk_overlap_qualified_cells=int((inside & (qualified > 1)).sum()),
                 hk_valid_targets=values.size, valid_context_outside_hk=int((valid & ~inside).sum()))
    flags = []
    if not values.size:
        flags.append("no_valid_targets")
    else:
        quantiles = np.percentile(values, [0, 5, 50, 95, 100])
        low, high = cfg["review_median_c_range"]
        if not low <= quantiles[2] <= high:
            flags.append("review_median")
        if values.size < cfg["review_min_targets"]:
            flags.append("few_targets")
        elif quantiles[3] - quantiles[1] < cfg["review_min_p95_minus_p05_c"]:
            flags.append("review_narrow_spread")
    for i, label in enumerate(("min_c", "p05_c", "median_c", "p95_c", "max_c")):
        stats[label] = round(float(quantiles[i]), 3) if values.size else ""
    stats["date_flags"] = "|".join(flags) or "ok"
    if not values.size:
        stats["gap_screening_status"] = "empty"
    elif any(flag.startswith("review_") for flag in flags):
        stats["gap_screening_status"] = "hold_for_review"
    elif "few_targets" in flags:
        stats["gap_screening_status"] = "low_support"
    else:
        stats["gap_screening_status"] = "candidate"
    stats.update({f"hk_{label}": int(n) for label, n in zip(STATUS[:-1], counts[:-1], strict=True)})
    return stats


def plot_example(folder, inside, path):
    with rasterio.open(folder / "lst_c.tif") as src:
        temperature = src.read(1, masked=True)
        xmin, ymin, xmax, ymax = (v / 1000 for v in src.bounds)
    with rasterio.open(folder / "valid_land.tif") as src:
        valid = src.read(1).astype(bool)
    figure = Figure(figsize=(8.2, 5.9), layout="constrained")
    FigureCanvasAgg(figure)
    ax = figure.subplots()
    # Draw the boundary in pixel coordinates on the same pixel-centre grid as the image.
    height, width = inside.shape
    xs = xmin + (np.arange(width) + 0.5) * (xmax - xmin) / width
    ys = ymax - (np.arange(height) + 0.5) * (ymax - ymin) / height
    ax.contour(xs, ys, inside, levels=[0.5], colors="#73818a", linewidths=0.65)
    image = ax.imshow(np.ma.masked_where(~valid, temperature), origin="upper", cmap="inferno",
                      extent=(xmin, xmax, ymin, ymax), interpolation="nearest")
    ax.set_title(f"Quality-screened Hong Kong land surface temperature  |  {folder.name}", fontsize=12)
    ax.set_xlabel("Easting (km)   ·   Hong Kong 1980 Grid")
    ax.set_ylabel("Northing (km)")
    figure.colorbar(image, ax=ax, shrink=0.8, label="Land surface temperature (°C)")
    figure.savefig(path, dpi=150, bbox_inches="tight")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    root = args.root.resolve()
    checks = root / "output/checks"
    cfg = json.loads((root / "config/step-02_quality.json").read_bytes())
    if not (cfg["resolution_m"] > 0 and cfg["border_context_m"] >= 0
            and 0 < cfg["max_uncertainty_k"] <= 327.67 and 0 < cfg["min_cloud_distance_km"] <= 240):
        raise ValueError("Invalid grid or quality parameters")
    dates = inputs(root)
    boundary_path = checks / "hk_admin_extent.geojson"
    grid, inside = common_grid(json.loads(boundary_path.read_bytes())["geometry"], cfg)
    settings = dict(
        config=cfg, code_sha256=digest(Path(__file__)), scene_audit_sha256=digest(checks / "scene_audit.csv"),
        boundary_sha256=digest(boundary_path), rasterio=rasterio.__version__, gdal=rasterio.__gdal_version__,
        proj=rasterio.__proj_version__, pyproj=pyproj.__version__, pyproj_proj=pyproj.proj_version_str,
        numpy=np.__version__,
        crs=grid["crs"], width=grid["width"], height=grid["height"], affine=list(grid["transform"])[:6],
        status_codes=dict(enumerate(STATUS)), uncertainty_unit="0.01 K per DN", distance_unit="0.01 km per DN",
        policy="All bands nearest-neighbour. QA flags applied to raw DN. Reject uncertain zero ST_QA "
               "or zero ST_CDIST due to ambiguous export fill. Keep QA_RADSAT=0. Select lowest ST_QA, "
               "then lowest scene ID. Date flags are for review; retain observations.",
        screening_counts="Each HK cell is counted once. First failing check per scene; take the "
                         "furthest stage reached across overlapping scenes. Counts include sea in HK extent.",
        target_and_context="valid_land=1 for valid cells centred inside HK. lst_c also retains visible "
                           "land outside HK in the rectangular working grid. Zero source index = no selected scene.",
        source="https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2",
    )
    run_id = hashlib.sha256(json.dumps(settings, sort_keys=True).encode()).hexdigest()[:16]
    base = root / "data/processed/daily"
    base.mkdir(parents=True, exist_ok=True)
    run = base / run_id
    # Publish a complete immutable run first, then update the user-facing index.
    # Each CSV row references its own run, so interrupted updates cannot mix daily maps.
    with TemporaryDirectory(dir=base, prefix=".build-") as tmp:
        staged = Path(tmp) / run_id
        staged.mkdir()
        rows = []
        for day, scenes in sorted(dates.items()):
            row = build_date(root, staged / day, day, scenes, grid, inside, cfg)
            row["raster_dir"] = (run / day).relative_to(root).as_posix()
            rows.append(row)
            print(f"{day}  {row['hk_valid_targets']:,} targets  {row['date_flags']}", flush=True)
        with (staged / "daily_quality.csv").open("w", encoding="utf-8-sig", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
        (staged / "processing.json").write_text(json.dumps(settings, ensure_ascii=False, indent=2) + "\n")
        example = cfg["development_example"]
        if example in dates:
            plot_example(staged / example, inside, staged / f"{example}_lst.png")
        if not run.exists():
            try:
                staged.rename(run)
            except OSError:
                if not run.is_dir():
                    raise
        if staged.exists():
            # Repair an incomplete copy of the same immutable run, e.g. after a file was lost.
            for artifact in sorted(staged.rglob("*")):
                destination = run / artifact.relative_to(staged)
                if artifact.is_dir():
                    destination.mkdir(exist_ok=True)
                elif not destination.exists() or digest(artifact) != digest(destination):
                    artifact.replace(destination)
    with TemporaryDirectory(dir=checks) as tmp:
        summary = Path(tmp) / "daily_quality.csv"
        shutil.copyfile(run / summary.name, summary)
        destination = checks / summary.name
        if not destination.exists() or digest(summary) != digest(destination):
            summary.replace(destination)
    print(f"{len(dates)} dates. Run {run_id}. Summary: {destination}")


if __name__ == "__main__":
    main()
