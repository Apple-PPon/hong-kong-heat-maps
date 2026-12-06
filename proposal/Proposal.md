---
lang: en
papersize: a4
fontsize: 11pt
geometry: margin=1.8cm
colorlinks: true
urlcolor: MidnightBlue

---

# Filling Gaps in Hong Kong’s Land Surface Temperature Maps

## 1. Project Summary

Clouds and cloud shadows leave gaps in satellite land surface temperature (LST) maps, making it harder to compare summer surface heat across Hong Kong’s built-up areas and green spaces. We ask how accurately contiguous gaps can be filled using visible observations from the same Landsat 8 overpass, and when machine learning improves on spatial interpolation. We will temporarily mask quality-screened land patches and compare inverse-distance weighting (IDW), ridge regression, and random forest on held-out dates. The resulting benchmark and diagnostic maps will show how accuracy and coverage vary with gap size and distance to visible land, helping researchers judge where reconstructed maps are reliable for comparing surface heat.

## 2. Research Goals & Expected Outcomes

1. **Build a reproducible benchmark.** Screen Landsat observations, construct contiguous gaps, and check that hidden values enter only the labels and scores.
2. **Compare three reconstruction methods.** Estimate the size, direction, and consistency of paired error differences across held-out dates.
3. **Identify harder-to-fill locations.** Measure error and prediction coverage by gap size and distance to visible land, including gap interiors and sparsely observed coastlines.
4. **Test the value of the IDW feature.** Retrain random forest with the five other predictors to measure the IDW estimate’s incremental predictive value.

The benchmark will show where simple interpolation suffices and whether more flexible models improve prediction.

## 3. Dataset

We have downloaded **58 Hong Kong-area scenes** from the [USGS Landsat 8 Collection 2 Level-2 archive in Google Earth Engine](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2), covering **31 candidate overpass dates** in June–August 2020–2022. The 30 m product grid is derived from thermal observations at roughly 100 m resolution. We use `ST_B10` with `QA_PIXEL`, `QA_RADSAT`, and `ST_QA`, plus a separately downloaded `ST_CDIST` layer for each scene. Usable dates, gaps, and pixels will be counted after quality and contiguous-land screening. 

One observation is a valid land pixel in an artificial gap on one overpass date. Its target is the pre-mask Landsat LST (°C). Six predictors summarize visible same-date neighbors: mean and standard deviation of their LST, nearest and farthest selected distances (m), neighbor count, and IDW estimate.

If data and time permit, we will use multi-date [Dynamic World](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_DYNAMICWORLD_V1) composites to stratify errors across built-up, vegetated, and mixed areas, and may add these features to random forest. Hong Kong’s [LUHK](https://data.gov.hk/en-data/dataset/hk-pland-pland1-land-utilization-in-hong-kong-raster-grid) raster can provide land-use context. Both layers require acquisition, alignment, and quality checks. The composites can be prepared independently of clear optical coverage on the target date.

\newpage

## 4. Machine Learning Methods

**Quality screening and masking.** We will convert `ST_B10` to °C using the USGS scale and offset, exclude fill, water, clouds, and shadows, and screen for high LST uncertainty, proximity to clouds, and date-level anomalies. We will align the two source UTM grids to a common 30 m metric grid, restrict targets to Hong Kong, and merge same-date overlaps before masking. After assigning dates to development and test sets, we will use development dates to set a minimum valid-land fraction for 300 m (10 × 10) and 600 m (20 × 20) squares. We will sample non-overlapping locations and mask one whole square per reconstruction so its hidden pixels cannot supply each other’s predictors.

**Models and neighbors.** All methods share the same valid same-date neighbors: up to eight nearest land pixels in a common search radius, initially 600 m. The ablation uses identical gaps, date splits, and tuning grids to measure the predictive value of including IDW.

| Method                 | Inputs and role                   | Model-specific tuning         |
| ---------------------- | --------------------------------- | ----------------------------- |
| IDW (baseline)         | Distance-weighted neighbor LST    | Distance exponent ($p$)       |
| Ridge regression       | Linear fit, all six predictors    | L2 penalty ($\alpha$)         |
| Random forest          | Nonlinear fit, all six predictors | Max. depth and min. leaf size |
| Random forest ablation | Five predictors, omitting IDW     | Same grid as full forest      |

**Validation and leakage checks.** Pixels in the same gap or date share neighbors and weather conditions. We will use date-grouped cross-validation on development dates to select a shared radius (450, 600, or 900 m) and tune model settings. We will fit learned preprocessing, such as ridge standardization, within each training fold and refit the selected models on all development dates. At test time, only visible pixels outside the gap supply predictors; hidden LST supplies the reference values. Perturbing a hidden LST value must leave every predictor for its gap unchanged.

## 5. Evaluation

Our primary metric is mean absolute error (MAE, °C). Root mean square error (RMSE, °C) highlights large errors, and mean bias error (MBE, °C; prediction minus reference) measures warm or cool bias. We will score models on their common predicted pixels, weight dates equally, and report paired per-date differences. Coverage is the share of all scorable target pixels receiving a prediction, including targets with no eligible neighbors in the denominator. Within each gap size, we will summarize errors, coverage, and sample counts by distance to the nearest visible land pixel.

Four-panel maps will show reference LST, the masked image, the reconstruction, and absolute errors for representative scenes such as uniform terrain and urban–green or coastal boundaries. The benchmark measures clear-sky product recovery under artificial masking. Accuracy beneath real clouds remains unverified because clouds can also alter surface heating.

## 6. Feasibility, Technology & Deliverables

Over one to two weeks, we will use Python with Rasterio for raster processing, NumPy and SciPy for spatial search and IDW, scikit-learn for model fitting and validation, and Matplotlib for figures. With the primary imagery available locally, we will prioritize quality checks, masking, the three-model benchmark, and one ablation. We will use small tuning grids and reserve time for reporting. Deliverables include reproducible code with date splits, gap locations and IDs, seeds, and model settings; a data-quality summary, model and ablation tables, error curves by gap size and distance, and case maps; and the final report and class presentation.
