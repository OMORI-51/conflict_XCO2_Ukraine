# Spatial and Temporal Effects of Armed Conflict on Satellite-Derived XCO2 in Ukraine

Code, monthly panels and figures for *Spatial and Temporal Effects of Armed Conflict on Satellite-Derived XCO2 in Ukraine during the Russia-Ukraine Conflict*. XCO2 concentrations are in ppm.

[Figure 1: Conflict fatalities](Figure_1.pdf) | [Figure 2: Counterfactual and event-time analysis](Figure_2.pdf) | [Figure 3: SAR impacts](Figure_3.pdf)

## Start here

Run all commands from the repository root after installing the [software](#software). The supplied panels are ready for analysis. Rebuilding the satellite field is optional.

### Main analysis: two-way fixed-effects SAR

Extract [S5_inputs.zip](S5_inputs.zip) **once into the parent directory of the repository**. The archive already contains the folder `external_data/S5/`. The baseline reads `../external_data/S5/W_legacy_224.csv` and the v1 panel in the repository root.

```sh
python -m zipfile -e S5_inputs.zip ..
Rscript --vanilla SAR_bootstrap.R
```

To check the results, open `results/SAR_baseline/ONLY_conflict_window_SAR_impacts.csv` and select `exposure_base = ln_conflict_deaths` and `effect_type = total`. The reference run used 224 cells and 40 months (8,960 observations).

| Exposure window | `conflict_window` | Total impact (`estimate`) | Bootstrap SD (`boot_se`) |
|---|---|---:|---:|
| Short term | `short_L0_L3` | 0.1002 | 0.0267 |
| Medium term | `medium_L4_L7` | -0.0748 | 0.0365 |
| Long term | `long_L8_L12` | -0.0628 | 0.0328 |

### Supplementary sensitivity analysis: observational coverage (TWFE)

This non-spatial comparison uses only the supplied v1 and v2 panels. It runs independently of the SAR workflow.

```sh
Rscript --vanilla Supplementary_analysis/TWFE_bootstrap.R
```

Scripts write to `results/`. Most reruns overwrite earlier outputs. For the optional satellite reconstruction, use a fresh output directory for Step 1 and a new CSV filename for Step 2.

## Repository layout

```text
.
|-- README.md
|-- LICENSE
|-- SAR_bootstrap.R
|-- SAR_four_models_COVID_toggle.R
|-- merged_conflict_era5_env_frp_201908_202311.csv
|-- S5_inputs.zip
|-- figure1.py
|-- figure2.R
|-- figure3.py
|-- Figure_1.pdf
|-- Figure_2.pdf
|-- Figure_3.pdf
|-- LM_test.R
|-- WALD.R
|-- Data_preparation/
|   |-- CO2_step1.py
|   `-- CO2_step2_v1_reconstructed.py
`-- Supplementary_analysis/
    |-- LM_test.R
    |-- WALD.R
    |-- Kriging_spatial_validation.py
    |-- IDW_interpolation.py
    |-- TWFE_bootstrap.R
    `-- data/
        `-- merged_conflict_era5_env_frp_201908_202311_v2.csv
```

**Diagnostic scripts.** Use [Supplementary_analysis/LM_test.R](Supplementary_analysis/LM_test.R) and [Supplementary_analysis/WALD.R](Supplementary_analysis/WALD.R). They locate the panel relative to the parent of their script directory. The files with the same names at the repository root are not part of the execution sequence below.

## Input data

Both CSVs contain 1,120 rows (224 PRIO-GRID cells by five calendar years). Each row has a unique `gid` and `Year` pair. Monthly suffixes run from 1 to 12, e.g. `CO2_8` is August XCO2. The analysis uses August 2019 through November 2023.

| Panel | Columns | Valid XCO2 grid-months | Use |
|---|---:|---:|---|
| [v1](merged_conflict_era5_env_frp_201908_202311.csv) | 122 | 11,648 | Complete production series, conflict exposures and weather controls |
| [v2](Supplementary_analysis/data/merged_conflict_era5_env_frp_201908_202311_v2.csv) | 121 | 4,789 | Observed XCO2 and the observation mask for the TWFE comparison |

The panels share the same conflict counts, fatalities and weather variables. All Novembers in the study period lack direct XCO2 observations, so v2 omits `CO2_11`. The TWFE script retains those months on the calendar with missing responses. After 12 months of lag history, the candidate regression period is August 2020 through November 2023.

### Archived inputs and external data

The first four files below come from the included ZIP. The remaining paths are needed only for the analyses listed in the last column. Paths are relative to `../external_data/`.

| Path | Contents | Used for |
|---|---|---|
| `S5/W_legacy_224.csv` | Frozen row-standardized KNN-5 matrix with gid labels | Baseline SAR and Table S10 |
| `S5/global_monthly_inputs.npz` | Global grid coordinates and observed monthly means | Tables S9 and S10 |
| `S5/original_oof.csv.gz` | Held-out observations and kriging predictions by partition and fold | Table S9 |
| `S5/month_support.csv` | Monthly coverage and validation eligibility | Table S9 |
| `shp/PRIO-GRID/PRIO-GRID.shp` | Global PRIO-GRID polygons | Table 1, diagnostics, Figure 1, XCO2 reconstruction and alternative weights |
| `shp/Ukraine/gadm41_UKR_0.shp` | GADM 4.1 national boundary | Figure 1 |
| `UCDP/ged251-csv/GEDEvent_v25_1.csv` | UCDP-GED v25.1 events | Figure 1 |
| `CO2/OCO-3/` | Daily NASA OCO-3 Lite FP v11r files | Optional XCO2 reconstruction |

For shapefiles, include the matching `.dbf`, `.shx` and `.prj` files. To use a different data directory, set `XCO2_DATA_DIR` to the absolute path containing the required subfolders, including `S5/` if using the archived inputs. ERA5 weather controls are already in the panels.

## Software

Reference environment: R 4.5.1 and Python 3.12.3. Install the applicable packages before running scripts. Example R setup:

```r
install.packages(c("dplyr", "tidyr", "readr", "sf", "spdep", "splm", "plm",
                   "Matrix", "purrr", "tibble", "lubridate", "zoo", "CausalImpact",
                   "ggplot2", "fixest", "dqrng"), repos = "https://cloud.r-project.org")
install.packages(c("summclust", "fwildclusterboot"),
                 repos = c("https://s3alfisc.r-universe.dev", "https://cloud.r-project.org"))
```

For numerical comparison, the reference runs used splm 1.6-5, plm 2.6-6, spdep 1.4-2, fixest 0.12.1, fwildclusterboot 0.14.3, summclust 0.7.0 and dqrng 0.4.1. Package versions and RNG implementations can affect bootstrap results.

```sh
python -m pip install numpy pandas scipy matplotlib geopandas
# Optional v1 production workflow:
python -m pip install xarray netCDF4 shapely tqdm PyKrige==1.7.2
# For S9 refits rather than scoring the stored predictions:
python -m pip install PyKrige==1.7.2 numba llvmlite threadpoolctl
```

## Main analysis and diagnostics

### Model and lag windows

[SAR_bootstrap.R](SAR_bootstrap.R) fits separate models for `log1p(ConflictDeaths)` and `log1p(ConflictCount)`. For each grid cell, calculate the arithmetic mean of the monthly log-transformed exposures in each window on the full calendar. Lag 0 is the current month.

| Window | Lags | Months | Single-window specification |
|---|---|---:|---|
| Short | L0-L3 | 4 | M1 |
| Medium | L4-L7 | 4 | M2 |
| Long | L8-L12 | 5 | M3 |

M4 includes all three windows jointly. Each specification controls for precipitation, temperature and wind speed, with grid-cell and year-month fixed effects. The SAR model is `y_t = rho W y_t + X_t beta + cell effects + year-month effect + error_t`.

The baseline uses the archived 224-by-224 KNN-5 matrix. Each cell has five neighbours with weight 0.2 each. If the matrix is unavailable, the baseline builds weights from projected PRIO-GRID centroids. Use the archived matrix to reproduce the original choices at distance ties.

### Table 1 and spatial diagnostics

The four-model and diagnostic scripts require the PRIO-GRID polygons. Their default joint fatality specification uses the same three windows and weather controls as the baseline, without a COVID interaction.

```sh
Rscript --vanilla SAR_four_models_COVID_toggle.R
Rscript --vanilla Supplementary_analysis/LM_test.R
Rscript --vanilla Supplementary_analysis/WALD.R
```

| Analysis | Output relative to `results/` |
|---|---|
| Table 1: coefficients from M1-M4 | `SAR_models/ALL_Table1_four_model_SAR_coefficients_paper_format.csv` |
| LM and Hausman diagnostics | `LM/LM_Hausman_tests_results_deaths.csv` |
| Wald and likelihood ratio diagnostics | `Wald_LR/Wald_LR_tests.csv` |

### Table 2 and spatial impacts

The [baseline command](#main-analysis-two-way-fixed-effects-sar) produces `results/SAR_baseline/ALL_window_SAR_impacts.csv` for the conflict windows and controls. Select `exposure_base = ln_conflict_deaths` for Table 2. For each regressor, direct impacts average the diagonal of `(I - rho W)^(-1) beta_k`, total impacts average its row sums, and indirect impacts are the difference between total and direct impacts.

**SAR bootstrap.** The script requests 1,000 draws per exposure, with seeds 123 (counts) and 124 (fatalities). It aligns the structural residuals to the panel keys, subtracts them from the original response to obtain the fitted component, and centres residuals using the overall mean. Each draw adds residuals sampled with replacement within each gid to the fitted component and refits the SAR model with W fixed. The script reports the bootstrap SD and percentile limits (2.5% and 97.5%), logs failures and stops below 95% success. This conditional procedure treats the interpolated panel and observed spatial feedback as fixed during resampling.

Use `estimate` for the point estimate and `boot_se` for its bootstrap standard error. The percentile interval excludes zero when `boot_low` and `boot_high` have the same nonzero sign.

### Figures

The repository includes the three PDFs linked above. The following commands write regenerated figures to `results/Figure1/`, `results/Figure2/` and `results/Figure3/`. Run the baseline SAR before generating Figure 3.

```sh
python figure1.py
Rscript --vanilla figure2.R
python figure3.py
```

- **Figure 1.** Maps aggregate UCDP-GED fatalities in PRIO-GRID cells clipped to Ukraine. Positive values use a logarithmic colour scale; zero has a separate colour. Panel c plots log(1 + monthly fatalities) for the 224 study cells.
- **Figure 2.** Panels a and b cover September 2019 through November 2023. CausalImpact uses 5,000 iterations and seed 2026. The post-period starts in February 2022; the exposure groups use event counts from March 2022 through November 2023. Panel c uses 117 cells with complete follow-up. Each window uses an intercept-only restricted wild cluster bootstrap-t test by gid (9,999 draws; seeds 20260714-20260716). Intervals are pointwise 95% test inversions. Stars use Holm-adjusted two-sided p-values.
- **Figure 3.** The plot reads the baseline impacts CSV and displays `boot_mean` with percentile limits `boot_low` and `boot_high`. Table 2 reports `estimate` and `boot_se`.

### Alternative specifications

For KNN-4, KNN-8 or Queen checks, adjust `K_NEIGHBOR` or `W_TYPE` and supply the polygons. For alternate windows, change lag ranges and output labels together. Use a distinct `OUT_DIR` for each manual variant. The ACLED specification requires a separate conflict dataset.

## Supplementary analyses

### S5.1: Ordinary kriging (Table S9)

```sh
python Supplementary_analysis/Kriging_spatial_validation.py
# Optional: refit a single month, partition and fold (zero-based)
python Supplementary_analysis/Kriging_spatial_validation.py --refit 202310 0 0
# Optional, computationally intensive: refit every eligible fold
python Supplementary_analysis/Kriging_spatial_validation.py --refit-all
```

The default command verifies the spatial splits and scores archived out-of-fold predictions, writing `results/Kriging/Table_S9.csv`. Each of three partitions uses 200 km blocks to assign folds. Each evaluates 6,189 records across 296 cells in 40 months selected by observation coverage. These dates differ from the consecutive SAR regression months. Refits use the training fold complement, including observations outside Ukraine, with six unweighted Euclidean distance bins in longitude/latitude degrees, a spherical variogram and no nearest-neighbour fallback.

### S5.2: IDW and SAR (Table S10)

```sh
python Supplementary_analysis/IDW_interpolation.py
Rscript --vanilla SAR_bootstrap.R idw_k06_p1
Rscript --vanilla SAR_bootstrap.R idw_k12_p1
```

IDW retains observed monthly training values and fills gaps using the 6 or 12 nearest observations by great-circle distance, with exponent 1. The script writes `results/IDW/idw_panel.csv` and compares training values with v2 at common positions in `training_vs_v2.csv`. The R script matches by gid and month and replaces only the outcome.

For each IDW run, use the baseline filter on `ONLY_conflict_window_SAR_impacts.csv` in `results/SAR_idw_k06_p1/` or `results/SAR_idw_k12_p1/`. Report `estimate`, `boot_se` and whether the percentile interval excludes zero. Both runs use the baseline fatality model, archived KNN-5 weights and bootstrap settings.

### S5.3: TWFE sensitivity analysis (Tables S11-S12)

The [TWFE script](Supplementary_analysis/TWFE_bootstrap.R) uses fatalities and the same weather controls and lag windows as the joint SAR model. It constructs lags before applying the observation mask and fits grid-cell and year-month fixed effects without a spatial lag. It writes `Table_S11.csv` and `Table_S12.csv` to `results/TWFE/`.

| Group | Response | Retained rows | Months |
|---|---|---:|---:|
| A | Complete v1 | 8,960 | 40 |
| B | v1 at observed v2 positions | 3,595 | 35 |
| C | Unfilled v2 at the same positions | 3,595 | 35 |

A and B share the same v1 concentrations; B and C share the same grid-month keys. The first comparison changes coverage, and the second changes the XCO2 values at those keys.

The nine two-sided tests use a restricted wild cluster bootstrap-t (WCR11) with 9,999 valid Rademacher draws by gid and 95% intervals obtained by test inversion. Seeds run from 10123 to 18123 in steps of 1000 by group and window. Table S11 reports TWFE coefficients and marks unadjusted p < 0.05.

## Reconstructing v1 XCO2 (optional)

To rebuild the XCO2 field from daily data, place the OCO-3 Lite files in `../external_data/CO2/OCO-3/` (one per available day, named `oco3_LtCO2_YYMMDD_*.nc4` or `oco3_LtCO2_YYYYMMDD_*.nc4`). Use the global geographic PRIO-GRID layer. From the repository root:

```sh
python Data_preparation/CO2_step1.py
python Data_preparation/CO2_step2_v1_reconstructed.py results/OCO3_monthly results/v1_study.csv --panel merged_conflict_era5_env_frp_201908_202311.csv
```

**Step 1: monthly aggregation and interpolation.** The script defaults to August 2019 through November 2023. It accepts `--daily-dir`, `--grid`, `--output-dir`, `--start YYYY-MM` and `--end YYYY-MM`. It skips missing days and stops on duplicate files or read errors.

1. Retain retrievals with `xco2_quality_flag == 0` strictly inside a grid polygon. Weight daily cell means by valid retrieval count to obtain monthly means. A single valid retrieval qualifies.
2. Fit ordinary kriging to the global monthly cell means using Euclidean distances in longitude/latitude degrees, a spherical variogram, six unweighted distance bins and exact interpolation at training locations. If the solver raises an exception, use the nearest observation. Months without global observations remain missing.
3. Write `oco3_monthly_YYYYMM.nc` with `gid`, `xco2`, `observation_count`, `xco2_interpolated` and `kriging_variance`. The `interpolation_method` attribute records the method. Under nearest-neighbour fallback, zero variance is a placeholder.

The archived v1 panel has 4,789 directly observed grid-months, including 843 with 1-9 retrievals, and 6,859 estimated grid-months. In June 2023, all 27 unobserved study cells match nearest-neighbour predictions. A successful kriging fit for that month can therefore differ from v1.

**Step 2: reconstructed exporter.** The exporter aligns monthly NetCDF files by gid and writes the interpolated XCO2 matrix. By default it exports all grids. With `--panel`, it selects the 224 study cells and checks concentrations against v1 by gid and month (tolerance 0.000001 ppm). The check stops at the first difference above tolerance. Omit `--panel` to export the independently reconstructed global field.

## License

The MIT license applies to the code. Third-party datasets remain subject to their respective terms of use.
