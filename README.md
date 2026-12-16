# Spatial and Temporal Effects of Armed Conflict on Satellite-Derived XCO2 in Ukraine

Analysis scripts for the manuscript *Spatial and Temporal Effects of Armed Conflict on Satellite-Derived XCO2 in Ukraine during the Russia-Ukraine Conflict*. The regressions use supplied monthly panels. An optional two-step workflow reconstructs the v1 XCO2 field from daily OCO-3 Lite files. Concentrations are in ppm.

## Start here

Run commands from the repository root. Results go to a generated `results/` folder, separate from the inputs. Repeating a command replaces its earlier output. The two panel files alone suffice for the supplementary TWFE analysis:

```sh
Rscript --vanilla Supplementary_analysis/TWFE_bootstrap.R
```

| Analysis | Script | Additional inputs |
|---|---|---|
| v1 processing, Step 1: monthly aggregation and kriging | [CO2_step1.py](Data_preparation/CO2_step1.py) | Daily OCO-3 Lite files and global PRIO-GRID polygons |
| v1 processing, Step 2: export and verification | [CO2_step2_v1_reconstructed.py](Data_preparation/CO2_step2_v1_reconstructed.py) | Monthly NetCDF files from Step 1 |
| Joint SAR, impacts and residual bootstrap | [SAR_bootstrap.R](SAR_bootstrap.R) | Archived KNN-5 matrix or PRIO-GRID polygons |
| Separate and joint SAR specifications | [SAR_four_models_COVID_toggle.R](SAR_four_models_COVID_toggle.R) | PRIO-GRID polygons |
| Figure 1: conflict maps and monthly fatalities | [figure1.py](figure1.py) | GADM boundary, PRIO-GRID polygons, UCDP-GED events |
| Figure 2: counterfactual and event-time analysis | [figure2.R](figure2.R) | None |
| Figure 3: SAR impact decomposition | [figure3.py](figure3.py) | Baseline SAR bootstrap output |
| LM and Hausman diagnostics | [LM_test.R](Supplementary_analysis/LM_test.R) | PRIO-GRID polygons |
| Wald and likelihood ratio diagnostics | [WALD.R](Supplementary_analysis/WALD.R) | PRIO-GRID polygons |
| Table S9: spatial block validation | [Kriging_spatial_validation.py](Supplementary_analysis/Kriging_spatial_validation.py) | S5 companion data |
| Table S10: alternative interpolation | [IDW_interpolation.py](Supplementary_analysis/IDW_interpolation.py), then SAR_bootstrap.R | S5 companion data |
| Tables S11-S12: TWFE A/B/C | [TWFE_bootstrap.R](Supplementary_analysis/TWFE_bootstrap.R) | None |

## Input files

- [v1](merged_conflict_era5_env_frp_201908_202311.csv): original production kriging panel, UCDP-GED conflict counts and fatalities, ERA5 controls and other monthly variables.
- [v2](Supplementary_analysis/data/merged_conflict_era5_env_frp_201908_202311_v2.csv): observed OCO-3 XCO2 with missing values retained. The absent `CO2_11` column means **no November observations**, not zero concentrations. The scripts keep November on the calendar.

Both CSVs are wide, keyed by `gid` and `Year`, with numbered monthly columns. The analysis covers 224 PRIO-GRID cells from August 2019 through November 2023. The regression calendar begins in August 2020 after 12 lag months. The joint model averages log(1 + exposure) over lags 0-3, 4-7 and 8-12, controls for precipitation, temperature and wind speed, and includes cell and year-month fixed effects.

### External data

Unpack **S5_inputs.zip** next to the repository, not inside it. The expected layout is below. The S5 archive contains only the four files under `S5/`. The two Ukrainian panels cannot replace the global monthly training set. Obtain raw OCO-3, geographic files and event data separately for the scripts that require them. Include the matching shapefile sidecars (.dbf, .shx, .prj).

```text
parent/
  github/                         # this repository
  external_data/
    CO2/OCO-3/                    # optional daily oco3_LtCO2_*.nc4 files
    S5/
      global_monthly_inputs.npz
      original_oof.csv.gz
      month_support.csv
      W_legacy_224.csv
    shp/PRIO-GRID/PRIO-GRID.shp
    shp/Ukraine/gadm41_UKR_0.shp
    UCDP/ged251-csv/GEDEvent_v25_1.csv
```

To use another location, set the environment variable `XCO2_DATA_DIR` to the absolute path of the directory containing these subfolders. The default is `../external_data` relative to the repository. No personal directory names are needed. Data sources: NASA OCO-3 Lite FP v11r, UCDP-GED v25.1, ERA5, PRIO-GRID and GADM 4.1. Source-specific data terms apply.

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

## Reconstructing v1 XCO2 (optional)

Skip these steps to analyse the supplied panels. To rebuild concentrations, place the original daily OCO-3 Lite files directly in `external_data/CO2/OCO-3/` (one file per available day, named `oco3_LtCO2_YYMMDD_*.nc4` or `oco3_LtCO2_YYYYMMDD_*.nc4`). Use the global geographic PRIO-GRID layer, not the 224-cell subset. From the repository root:

```sh
python Data_preparation/CO2_step1.py
python Data_preparation/CO2_step2_v1_reconstructed.py results/OCO3_monthly results/v1_study.csv --panel merged_conflict_era5_env_frp_201908_202311.csv
```

**Step 1: production algorithm.** This portable adaptation of the original script defaults to August 2019 through November 2023. It accepts `--daily-dir`, `--grid`, `--output-dir`, `--start YYYY-MM` and `--end YYYY-MM`. Use a new output directory for each run. Missing daily files do not contribute observations. The script stops on duplicate daily inputs or read errors.

1. Retain retrievals with `xco2_quality_flag == 0` strictly inside a PRIO-GRID polygon. Compute daily cell means and weight them by valid retrieval count to obtain monthly means. **No additional ten-retrieval minimum is imposed.** A single valid retrieval is sufficient.
2. Fit ordinary kriging to the nonmissing global cell means each month. The original geometry uses Euclidean distances in longitude/latitude degrees, a spherical variogram, six unweighted distance bins and exact interpolation at training locations. Evaluate at all grid centres. If kriging raises an exception, the production procedure falls back to nearest-neighbour interpolation. The adapted script records the method in the NetCDF attribute `interpolation_method`. With no valid observations globally, XCO2 remains missing.
3. Write `oco3_monthly_YYYYMM.nc` with `gid`, `xco2`, `observation_count`, `xco2_interpolated` and `kriging_variance`. A local count of zero does not imply zero concentration. A zero variance placeholder from a fallback is not an uncertainty estimate. Full global fits can require substantial RAM; fallback months may differ between environments.

**Step 2: reconstructed exporter.** This is a reconstruction, not the archived historical source. It aligns the 52 monthly files by gid and exports `xco2_interpolated` without applying a count filter. Omitting `--panel` exports all grids. With `--panel`, the supplied v1 CSV selects study gids and checks the reconstructed concentrations by gid and month (absolute tolerance 0.000001 ppm); it never supplies prediction values. The script refuses to overwrite an existing CSV. The output is a concentration matrix, not a replacement for the merged conflict and meteorological panel.

For the archived monthly inputs, 4,789 of 11,648 study grid-months had direct observations, including 843 with 1-9 retrievals. The remaining 6,859 had no direct observation and received estimates. This production workflow is distinct from the no-fallback spatial holdout exercise in Table S9 and does not generate the independent v2 product.

## Main analysis and diagnostics

```sh
Rscript --vanilla SAR_four_models_COVID_toggle.R
Rscript --vanilla SAR_bootstrap.R
python figure1.py
Rscript --vanilla figure2.R
python figure3.py
Rscript --vanilla Supplementary_analysis/LM_test.R
Rscript --vanilla Supplementary_analysis/WALD.R
```

The default SAR bootstrap fits event counts and fatalities separately. With the S5 archive, it reads the frozen row-standardized 224 x 224 KNN-5 matrix and checks both gid axes. Otherwise it builds weights from the projected PRIO-GRID centroids. Use the archived matrix for the manuscript comparison to avoid differences in resolving distance ties. The four-model script defaults to `USE_COVID_CONTROL <- FALSE`. The original diagnostic scripts include `covid_preco2`, whereas the baseline bootstrap regression does not.

Construct all lags on the complete calendar before any response masking. Lag 0 is the current month. The three windows contain 4, 4 and 5 monthly log-transformed values respectively. M1, M2 and M3 enter only the short, medium and long window, respectively. M4 enters all three jointly. The two-way fixed-effects SAR model is `y_t = rho W y_t + X_t beta + cell effects + year-month effect + error_t`. Direct impacts average the diagonal of `(I - rho W)^(-1) beta_k`, total impacts average its row sums, and indirect impacts are the difference.

**SAR bootstrap.** Use 1,000 requested replicates with seeds 123 (counts) and 124 (fatalities). Align the original structural residuals to the panel keys, subtract them from the original response to obtain the fitted component, and globally centre the residual pool. Resample with replacement within each gid, add the draw to the fitted component and refit the same SAR model with W fixed. Recompute impacts for each successful fit. Report the bootstrap SD and 2.5th and 97.5th percentiles. Failures are logged; a success rate below 95% stops the procedure.

**Figure 2.** Panels a and b use CausalImpact (5,000 iterations, seed 2026). Panel c uses separate intercept-only, restricted wild cluster bootstrap-t tests by gid with 9,999 draws per window (seeds 20260714-20260716). Confidence intervals are pointwise 95% test inversions. Stars use Holm-adjusted two-sided p-values across the three windows, unlike Table S11.

Figure 3 reads `results/SAR_baseline/ONLY_conflict_window_SAR_impacts.csv` and plots bootstrap means, not the original point estimates. For KNN-4, KNN-8 or Queen checks, adjust `K_NEIGHBOR` or `W_TYPE` in a separate run using the polygons. For alternate windows update the lag ranges and their output labels together. Set a different `OUT_DIR` for each manual variant to preserve the baseline. An ACLED rerun requires separate conflict data, not the v2 outcome file.

## Supplementary analyses

### S5.1: Ordinary kriging (Table S9)

```sh
python Supplementary_analysis/Kriging_spatial_validation.py
# Optional: refit a single month, partition and fold (zero-based)
python Supplementary_analysis/Kriging_spatial_validation.py --refit 202310 0 0
# Optional, computationally intensive: refit every eligible fold
python Supplementary_analysis/Kriging_spatial_validation.py --refit-all
```

The default command reconstructs the spatial splits and scores archived out-of-fold predictions in `results/Kriging/Table_S9.csv`. The 200 km blocks are not exclusion buffers. Each partition evaluates the same 6,189 records across 296 cells and 40 eligible months, **not** the 40 consecutive SAR months. Each refit uses the training fold complement, including observations outside Ukraine, and a spherical variogram fitted in six unweighted longitude/latitude Euclidean distance bins. No nearest-neighbor fallback is used.

### S5.2: IDW and SAR (Table S10)

```sh
python Supplementary_analysis/IDW_interpolation.py
Rscript --vanilla SAR_bootstrap.R idw_k06_p1
Rscript --vanilla SAR_bootstrap.R idw_k12_p1
```

IDW preserves observed monthly training values and fills gaps using the 6 or 12 nearest observations by great-circle distance, with exponent 1. Its training values and the separate v2 product can differ even at the same observed keys. The Python script reports these differences and writes `results/IDW/idw_panel.csv`. The R script matches by gid and calendar month, replacing only the outcome. Both IDW runs use fatalities, the archived KNN-5 network and the same SAR routine as the baseline.

In each of `results/SAR_baseline/`, `results/SAR_idw_k06_p1/` and `results/SAR_idw_k12_p1/`, select `exposure_base = ln_conflict_deaths` and `effect_type = total` from `ONLY_conflict_window_SAR_impacts.csv`. Report `estimate`, `boot_se` and zero exclusion by the percentile interval. The conditional residual bootstrap uses 1,000 draws, seed 124 for fatalities, global centering and within-cell resampling with fixed weights. It does not resimulate equilibrium feedback or propagate interpolation uncertainty.

### S5.3: TWFE (Tables S11-S12)

The first command in this README reconstructs lags before masking the response and writes `results/TWFE/Table_S11.csv` and `Table_S12.csv`. No preprocessed panel, geographic file or spatial lag is needed.

| Group | Response | Retained rows | Months |
|---|---|---:|---:|
| A | Complete v1 | 8,960 | 40 |
| B | v1 at observed v2 positions | 3,595 | 35 |
| C | Unfilled v2 at the same positions | 3,595 | 35 |

The nine two-sided tests use a restricted wild cluster bootstrap-t (WCR11) with 9,999 valid Rademacher draws by gid and 95% intervals obtained by test inversion. Seeds run from 10123 to 18123 by 1000 in group and window order. Table S11 marks unadjusted p < 0.05. These are TWFE coefficients, not SAR total impacts.

## License

The original code license is MIT. The license does not extend to third-party data.
