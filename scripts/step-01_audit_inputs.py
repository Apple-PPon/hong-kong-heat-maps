# /// script
# requires-python = ">=3.12"
# dependencies = ["rasterio==1.5.2", "matplotlib==3.11.1", "shapely==2.2.0", "pyproj==3.8.0"]
# ///
"""Audit the Hong Kong Landsat exports and their coverage."""

import argparse
import ast
import csv
import filecmp
import hashlib
from importlib import import_module
import json
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path
from tempfile import TemporaryDirectory

import rasterio
from rasterio import Affine

write_coverage = import_module("step-01_audit_coverage").write_coverage


ROOT = Path(__file__).resolve().parents[1]
LANDSAT = Path("data/raw/landsat")
EXPORTS = {
    "main": (LANDSAT, ("ST_B10", "QA_PIXEL", "QA_RADSAT", "ST_QA"),
             "landsat_download_manifest.csv"),
    "cloud": (LANDSAT / "cloud_distance", ("ST_CDIST",),
              "landsat_download_manifest_cloud_distance.csv"),
}
FIELDS = (
    "scene_id date product_id main_path cloud_path main_bands cloud_bands crs width height "
    "pixel_width_m pixel_height_m origin_x origin_y pair_grid_match main_sha256 cloud_sha256 "
    "status issues"
).split()


def records_by_scene(path):
    index = defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as file:
        for record in csv.DictReader(file):
            scene = record["asset_id"].rsplit("/", 1)[-1]
            if not scene or Path(scene).name != scene or scene in {".", ".."}:
                raise ValueError(f"Invalid scene ID in {path.name}: {scene!r}")
            index[scene].append(record)
    return index


def single_record(index, scene, label, issues):
    rows = index.get(scene, [])
    if len(rows) == 1:
        return rows[0]
    issues.append(f"{label}: expected one record, found {len(rows)}")
    return {}


def check_export(root, scene, role, manifest, inventory, row, issues):
    folder, bands, _ = EXPORTS[role]
    relative = folder / f"{scene}.tif"
    path = root / relative
    row[f"{role}_path"] = relative.as_posix()

    def check(label, actual, expected):
        if actual != expected:
            issues.append(f"{role} {label}: {actual!r} != {expected!r}")

    with path.open("rb") as file:
        digest = hashlib.file_digest(file, "sha256").hexdigest()
    row[f"{role}_sha256"] = digest
    with rasterio.open(path) as ds:
        tags = ds.tags()
        crs = ds.crs.to_string() if ds.crs else ""
        grid = (crs, ds.width, ds.height, ds.transform)
        row[f"{role}_bands"] = ",".join(name or "?" for name in ds.descriptions)
        check("driver", ds.driver, "GTiff")
        check("band order", ds.descriptions, bands)
        check("raw types", ds.dtypes, ("uint16",) * len(bands))
        check("GDAL nodata", ds.nodatavals, (None,) * len(bands))
        check("export outside/missing tag", tags.get("outside_or_missing_value"), "0")
        check("encoding tag", tags.get("scaling"), "raw_DN_not_temperature")
        check("pixel transform", (ds.transform.a, ds.transform.b, ds.transform.d, ds.transform.e),
              (30, 0, 0, -30))
        if inventory:
            check("inventory grid", grid[:3], (inventory["native_crs"],
                  int(inventory["crop_width"]), int(inventory["crop_height"])))
        if role == "main":
            row.update(crs=crs, width=ds.width, height=ds.height,
                       pixel_width_m=ds.res[0], pixel_height_m=ds.res[1],
                       origin_x=ds.transform.c, origin_y=ds.transform.f)

        sidecar = json.loads(path.with_suffix(".json").read_bytes())
        asset_id = f"LANDSAT/LC08/C02/T1_L2/{scene}"
        check("embedded asset ID", tags.get("earth_engine_asset"), asset_id)
        expected_metadata = {
            "asset_id": asset_id, "date": row["date"], "product_id": row["product_id"],
            "path": relative.as_posix(), "crs": crs, "sha256": digest,
        }
        for key, expected in expected_metadata.items():
            check(f"sidecar {key}", sidecar.get(key), expected)
            if manifest:
                check(f"manifest {key}", manifest.get(key), expected)
        check("sidecar bytes", sidecar["local_bytes"], path.stat().st_size)
        check("sidecar bands", tuple(sidecar["bands"]), bands)
        if manifest:
            check("manifest bytes", int(manifest["local_bytes"]), path.stat().st_size)
            check("manifest bands", tuple(ast.literal_eval(manifest["bands"])), bands)
        native = sidecar["native_grid"]
        affine = native["affineTransform"]
        transform = Affine(*(affine[k] for k in (
            "scaleX", "shearX", "translateX", "shearY", "scaleY", "translateY")))
        check("sidecar grid", (native["crsCode"], native["dimensions"]["width"],
                               native["dimensions"]["height"], transform), grid)
        return grid


def audit_scenes(root):
    metadata = root / "metadata"
    inventory = records_by_scene(metadata / "scene_inventory.csv")
    manifests = {role: records_by_scene(metadata / filename)
                 for role, (_, _, filename) in EXPORTS.items()}
    scenes = set(inventory)
    for role, (folder, _, _) in EXPORTS.items():
        scenes.update(manifests[role])
        for suffix in ("*.tif", "*.json"):
            scenes.update(path.stem for path in (root / folder).glob(suffix))
    if not scenes:
        raise ValueError("No scenes in the inventory, manifests or raw directories")

    rows = []
    footprints = Counter()
    for scene in sorted(scenes):
        issues = []
        entry = single_record(inventory, scene, "inventory", issues)
        row = dict(scene_id=scene, date=entry.get("DATE_ACQUIRED", ""),
                   product_id=entry.get("LANDSAT_PRODUCT_ID", ""))
        if entry:
            try:
                expected_id = (f"LC08_{int(entry['WRS_PATH']):03d}{int(entry['WRS_ROW']):03d}_"
                               f"{date.fromisoformat(row['date']):%Y%m%d}")
                if scene != expected_id or entry["PROCESSING_LEVEL"] != "L2SP":
                    issues.append("Inventory acquisition ID or processing level inconsistent")
            except (KeyError, ValueError, TypeError) as error:
                issues.append(f"Malformed inventory entry: {error}")
        grids = {}
        for role, index in manifests.items():
            record = single_record(index, scene, f"{role} manifest", issues)
            try:
                grids[role] = check_export(root, scene, role, record, entry, row, issues)
            except (OSError, ValueError, TypeError, KeyError, SyntaxError, rasterio.errors.RasterioError) as error:
                issues.append(f"{role}: {error}")
        if len(grids) == 2:
            row["pair_grid_match"] = grids["main"] == grids["cloud"]
            if not row["pair_grid_match"]:
                issues.append("Main and cloud-distance TIFF grids differ")
        row.update(status="fail" if issues else "pass", issues=" | ".join(issues))
        rows.append(row)
        if not issues:
            footprints[grids["main"]] += 1
    return rows, footprints


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="Research directory")
    parser.add_argument("--output", type=Path, help="Default: <root>/output/checks")
    args = parser.parse_args()
    root = args.root.resolve()
    out = args.output or root / "output/checks"
    rows, footprints = audit_scenes(root)
    passed = sum(row["status"] == "pass" for row in rows)
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as work:
        stage = Path(work)
        with (stage / "scene_audit.csv").open("w", encoding="utf-8-sig", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        summary = {
            "scenes": len(rows), "passed": passed, "failed": len(rows) - passed,
            "candidate_dates": len({row["date"] for row in rows if row["date"]}),
            "rasterio_version": rasterio.__version__,
            "encoding": "Raw uint16 DN. Export outside/missing sentinel 0. GDAL nodata unset. "
                        "Interpret QA bits per band; QA_RADSAT=0 is a valid flag value.",
            "bands_source": "https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2",
        }
        try:
            summary["coverage"] = write_coverage(root, stage, footprints)
        except (OSError, ValueError, KeyError, TypeError) as error:
            summary["coverage"] = {"status": "fail", "issue": str(error)}
        if summary["coverage"]["status"] == "fail":
            for name in ("hk_admin_extent.geojson", "boundary_coverage.png"):
                (stage / name).unlink(missing_ok=True)
                (out / name).unlink(missing_ok=True)
        (stage / "audit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        for artifact in sorted(stage.iterdir(), key=lambda path: path.name == "audit_summary.json"):
            destination = out / artifact.name
            if not destination.exists() or not filecmp.cmp(artifact, destination, shallow=False):
                artifact.replace(destination)
    print(f"{passed}/{len(rows)} scenes passed; boundary {summary['coverage']['status']}. {out}")
    return int(passed != len(rows) or summary["coverage"]["status"] != "pass")


if __name__ == "__main__":
    raise SystemExit(main())
