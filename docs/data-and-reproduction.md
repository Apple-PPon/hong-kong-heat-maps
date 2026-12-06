# Data sources and reproduction

The project uses two external inputs. Download each from the publisher under its current terms. The repository distributes the team’s code, export specifications, aggregate results and original illustrations. A reader can check the published scores without acquiring any satellite pixels.

## Landsat 8 surface temperature and quality bands

**Publisher:** U.S. Geological Survey. **Collection:** Landsat 8 Collection 2 Level-2, Tier 1. **Earth Engine ID:** `LANDSAT/LC08/C02/T1_L2`. We used L2SP scenes over Hong Kong in June–August 2020, 2021 and 2022. The inventory lists all 58 scene identifiers, acquisition dates, USGS product IDs, CRS and crop dimensions. [Official band descriptions and terms](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2) · [Scene inventory](../metadata/scene_inventory.csv)

For example, the first inventory row identifies Earth Engine asset `LANDSAT/LC08/C02/T1_L2/LC08_121044_20200602`, USGS product `LC08_L2SP_121044_20200602_20200825_02_T1`. Each main export contains `ST_B10`, `QA_PIXEL`, `QA_RADSAT` and `ST_QA` in that order. Each paired export contains `ST_CDIST` from the same asset. Preserve original unsigned 16-bit codes. The analysis converts the temperature band to Celsius using `DN × 0.00341802 + 149.0 − 273.15`.

Select each inventory asset, choose its band set, and export on its recorded UTM grid. The two grid definitions specify dimensions, affine transform and CRS. Both exports for one scene must share the grid. The later analysis projects to EPSG:2326. [Exact native grids](../metadata/export_grids.json) · [Main export manifest](../metadata/landsat_download_manifest.csv) · [Cloud-distance manifest](../metadata/landsat_download_manifest_cloud_distance.csv) · [Earth Engine authentication](https://developers.google.com/earth-engine/guides/auth)

## Hong Kong study extent

**Publisher:** Electoral Affairs Commission, Hong Kong SAR Government. **Resource:** *2019 District Council Ordinary Election Constituency Boundaries (JSON)*, published 31 August 2020, updated 1 September 2020. The experiment dissolved the 452 constituencies in EPSG:2326. The extent includes sea, so the Landsat flags separately determine eligibility on land. The source record includes the SHA-256 checksum of the version used. [Official catalogue and ownership](https://data.gov.hk/en-data/dataset/eac-eacpsi01-dcca-boundaries-2019/resource/c1848044-0ec2-4ddf-847d-0c136d2f9722) · [Publisher download](https://www.eac.hk/datagovhk/dc2019/DCCA2019.json) · [Version record](../metadata/DCCA2019.source.json)

The proposal discussed Dynamic World and Land Utilization in Hong Kong as optional extensions. Neither supplied an input to the reported experiments.

## Check the published evaluation

Run `python tools/check_results.py` from the repository root with Python 3.8 or later. It recomputes the equal-date MAEs using the per-date table, checks counts and coverage for each model, and checks the reported paired comparisons. This path uses only the Python standard library.

## Rerun the six-stage experiment

Use a local working copy. Keep the publisher data and generated products outside version control. The acquisition scripts used to make the original exports were not present in the submitted project. The audit checks byte hashes, sidecars, band order and GeoTIFF tags. An independent download can contain equivalent pixels with different bytes.

1. Place the original authorized exports, if you have them, at `data/raw/landsat/<scene>.tif` and `data/raw/landsat/cloud_distance/<scene>.tif`. Each TIFF has a sibling JSON sidecar. Obtain the official boundary JSON at the link above and save it as `data/reference/DCCA2019.json`. Copy the supplied `metadata/DCCA2019.source.json` to `data/reference/DCCA2019.source.json`.
2. For independent exports use the exact scene IDs and grids above. Write a sidecar for each TIFF recording its asset ID, product ID, date, relative path, band list, CRS, native grid, actual byte count and SHA-256. Set the TIFF band descriptions to their names and the audit tags `earth_engine_asset`, `scaling=raw_DN_not_temperature` and `outside_or_missing_value=0`. Preserve the 30 m affine transform and uint16 values, use zero for missing samples and leave the GDAL nodata value unset. In a separate working copy regenerate the two export manifests from your files while retaining the archived metadata here for comparison. [Audit specification in code](../scripts/step-01_audit_inputs.py)
3. Run the six commands below in order with **uv**. The archived training record used Python 3.13.14. Each script declares its own dependencies. After each stage check its printed output path. If your inputs or environment generate a different run ID, update the corresponding `step03_run`, `step04_run` or `step05_run` in the next configuration before continuing.
4. Compare your aggregate results with the frozen CSVs. The seed is 5230. The four held-out dates and the date-selection rule are in the gap configuration. [Configuration](../config/step-03_gaps.json) · [Frozen split](../results/date_splits.csv) · [Selected parameters](../results/selection.json)

```sh
uv run --python 3.13.14 scripts/step-01_audit_inputs.py
uv run --python 3.13.14 scripts/step-02_build_daily_maps.py
uv run --python 3.13.14 scripts/step-03_design_gaps.py
uv run --python 3.13.14 scripts/step-04_build_features.py
uv run --python 3.13.14 scripts/step-05_train_models.py
uv run --python 3.13.14 scripts/step-06_evaluate.py
```

Step 01 checks the paired exports and the boundary. Step 02 builds daily maps. Step 03 fixes dates and gaps. Step 04 creates target labels and visible-neighbour features. Step 05 tunes and fits the models. Step 06 scores the predictions and writes plots. A full local run also produces rasters, pixel tables, model objects and case maps. Keep those outputs in your own working copy.
