# Spatial and Temporal Effects of Armed Conflict on Satellite-Derived XCO2 in Ukraine


This repository contains the R scripts and processed datasets used for the manuscript:

"Spatial and Temporal Effects of Armed Conflict on Satellite-Derived XCO₂ in Ukraine during the Russia-Ukraine Conflict"


## Overview

This study investigates how armed conflict exposure is associated with satellite-derived atmospheric CO₂ concentrations (XCO₂).

We construct a monthly spatial panel dataset covering Ukraine from August 2019 to November 2023 and estimate two-way fixed-effects spatial autoregressive models.


## Study design

Spatial unit:
- PRIO-GRID 0.5° × 0.5° cells

Temporal coverage:
- August 2019 – November 2023

Observation:
- 224 grid cells
- 52 months


## Data sources

### Satellite-derived XCO₂

Source:
NASA Orbiting Carbon Observatory-3 (OCO-3)

Product:
OCO3_L2_Lite_FP Version 11r


### Armed conflict data

Source:
Uppsala Conflict Data Program Georeferenced Event Dataset (UCDP-GED)

Variable:
- conflict-related fatalities
- conflict event counts


### Meteorological variables

Source:
ERA5 reanalysis dataset

Variables:
- temperature
- precipitation
- wind speed


## Repository structure


scripts/
    R scripts for data processing and analysis

data/
    processed datasets used for modelling

results/
    generated tables and figures


## Workflow


1. Process satellite XCO₂ observations

2. Aggregate conflict events to spatial grids

3. Construct monthly panel dataset

4. Generate conflict exposure windows:

   - short-term (0–3 months)
   - medium-term (4–7 months)
   - long-term (8–12 months)

5. Estimate spatial autoregressive models

6. Decompose direct, indirect, and total spatial effects

7. Conduct robustness analyses


## Software requirements

R version:
>= 4.x


Main packages:

- sf
- terra
- tidyverse
- spdep
- splm
- spatialreg
- ggplot2


## Reproducibility

Run scripts in numerical order:

01_download_data.R

02_process_XCO2.R

03_process_conflict.R

04_merge_panel_data.R

05_construct_exposure_windows.R

06_SAR_model.R

07_effect_decomposition.R

08_robustness_checks.R


## Citation

If you use this repository, please cite:

A citation entry will be provided after the repository is archived on Zenodo.


## License

MIT License