# Spatial and temporal effects of armed conflict on satellite-derived XCO₂ in Ukraine during the Russia–Ukraine conflict

This repository contains the code and supporting materials used for the manuscript:

**"Spatial and temporal effects of armed conflict on satellite-derived XCO₂ in Ukraine during the Russia–Ukraine conflict"**

This study investigates the spatial and temporal effects of armed conflict exposure on satellite-derived atmospheric XCO₂ concentrations in Ukraine during the Russia–Ukraine conflict. The analysis integrates satellite observations, georeferenced conflict records, meteorological variables, and spatial econometric models to examine conflict-associated variations in atmospheric XCO₂.

## Repository contents

### Spatial autoregressive (SAR) analysis

The following scripts implement the main spatial econometric analyses:

- `SAR_four_models_COVID_toggle.R`

  Estimates the baseline two-way fixed-effects spatial autoregressive (SAR) models under different conflict exposure windows.

- `SAR_bootstrap.R`

  Performs bootstrap inference for SAR models and estimates confidence intervals for direct, indirect, and total spatial impacts.

### Spatial model diagnostics

- `LM_test.R`

  Conducts Lagrange Multiplier (LM) tests to evaluate spatial dependence and model specification.

- `WALD.R`

  Performs Wald tests for spatial model comparison and specification assessment.

### Counterfactual analysis

- `CausalImpact_final_Ukraine.R`

  Performs Bayesian structural time-series counterfactual analysis to evaluate deviations between observed and counterfactual XCO₂ concentrations following the onset of the full-scale conflict.

### Figure generation

- `image_7_SAR.py`

  Generates visualization outputs associated with the SAR analyses.

- `Figure_1.pdf`

  Spatial and temporal overview of conflict-related fatalities.

- `Figure_2.pdf`

  Counterfactual analysis results.

- `Figure_3.pdf`

  Event-time analysis results.

## Data

The analyses use a monthly grid-cell dataset integrating:

- satellite-derived XCO₂ observations from NASA OCO-3;
- georeferenced conflict event records;
- ERA5 meteorological variables;
- environmental covariates.

The processed analytical dataset used in the analyses is:

`merged_conflict_era5_env_frp_201908_202311.csv`

Original datasets should be obtained from their respective data providers according to their access policies and data-use requirements.

## Software requirements

### R

The analyses were conducted using R.

Required packages include:

- splm
- spdep
- plm
- sf
- CausalImpact
- dplyr
- tidyr
- readr

### Python

The figure-generation scripts require Python.

Required packages include:

- pandas
- geopandas
- numpy
- matplotlib

## Reproducing the analyses

The analyses reported in the manuscript can be reproduced using the scripts provided in this repository. The recommended workflow is to first run `CausalImpact_final_Ukraine.R` to perform the Bayesian structural time-series counterfactual analysis and evaluate deviations between observed and counterfactual XCO₂ concentrations after the onset of the full-scale conflict. The spatial autoregressive (SAR) analyses can then be reproduced using `SAR_four_models_COVID_toggle.R`, which estimates the two-way fixed-effects SAR models under different conflict exposure windows. Bootstrap inference for the SAR spatial impacts, including direct, indirect, and total effects, can be obtained using `SAR_bootstrap.R`. Spatial model diagnostics and specification tests can be reproduced using `LM_test.R` and `WALD.R`. Finally, `image_7_SAR.py` can be used to generate the SAR-related visualization outputs reported in the manuscript.

## Reproducibility statement

All statistical analyses and figures reported in the manuscript were generated using the scripts provided in this repository.

This repository is intended to facilitate transparency and reproducibility of the reported analyses.
