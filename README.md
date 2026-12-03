# Spatiotemporal patterns of overweight and obesity among women in Ghana, 2003–2022

R code for the MSc thesis chapter by Ignatius Atuguba (Epidemiology and Biostatistics, Western University). The pipeline pools the 2003, 2008, 2014 and 2022 Ghana Demographic and Health Surveys (GDHS), fits Bayesian spatiotemporal models with R-INLA at district level (260 districts), and produces age-standardised district prevalence, change, hotspot and persistence estimates, a Getis-Ord Gi* comparison, validation and sensitivity analyses.

## Model

Counts of women aged 15–49 with BMI ≥ 25 kg/m² are modelled per cluster × age group × survey with a binomial likelihood:

logit(p) = intercept + survey year + age group + urban/rural + district effect (BYM2) + space–time interaction (Knorr-Held types I–IV) + cluster effect

Penalised-complexity priors are used throughout. The interaction structure is chosen with a rule fixed before fitting (WAIC, then LCPO, then simplicity; see R/03_fit_models.R and R/config.R). District prevalence is age-standardised and combined over urban and rural parts using district urban shares from WorldPop grids calibrated to each survey's urban share. Bayesian hotspots are districts with P(prevalence > national) ≥ 0.8; persistent hotspots are hotspots in at least 3 of the 4 surveys.

## Scripts (run in order, or source("run_all.R"))

| Script | What it does |
|---|---|
| R/00_setup.R | Installs packages (incl. R-INLA), creates folders, unzips DHS files, prepares district boundaries |
| R/01_prepare_data.R | Cleans BMI, applies DHS exclusions, links clusters to districts, builds model cells |
| R/02_direct_estimates.R | Survey-weighted national, urban/rural and regional estimates; age-standard weights |
| R/02b_urban_shares.R | District urban shares from WorldPop, calibrated to survey urban shares |
| R/03_fit_models.R | Fits the five space–time models and the sensitivity models; model selection |
| R/04_posterior_estimates.R | District prevalence, change, exceedance probabilities, hotspots, persistence |
| R/05_maps_figures.R | Maps and figures (F1–F14) |
| R/06_hotspots_gistar.R | Getis-Ord Gi* on model-based and direct estimates; agreement (Cohen's kappa) |
| R/07_validation.R | Model vs design-based estimates; PIT histogram; sensitivity summaries |
| R/08_robustness_checks.R | Hotspot agreement under the runner-up model, other priors and no urban term |
| R/config.R, R/functions.R, R/posterior_functions.R | Settings and helper functions |

## Data (not included)

- **GDHS 2003, 2008, 2014, 2022** Women's Recode (Stata) and GPS (GE) files. These cannot be redistributed; request them free of charge from the DHS Program (https://dhsprogram.com/data/) and place the downloaded zips in data/raw/dhs/zips/.
- **District boundaries:** Ghana COD-AB (version 01, Ghana Statistical Service), https://data.humdata.org/dataset/cod-ab-gha, placed in data/raw/boundaries/.
- **WorldPop** 100 m population counts (UN-adjusted), downloaded automatically by R/02b_urban_shares.R.

## Software

Analyses were run in R 4.5.1 with R-INLA 25.10.19, sf, spdep, survey, terra, exactextractr, dplyr, ggplot2, patchwork and ggrepel. Run the scripts from the project folder (the folder that contains run_all.R).

## Topic 2 (Chapter 5): robustness of the hotspots

Scripts `R/10_t2_prepare.R` to `R/16_t2_synthesis_figures.R`, with settings in `R/config_topic2.R` and helpers in `R/topic2_functions.R`, test how robust the district hotspots are to the spatial weights, multiple-testing control, DHS GPS displacement and the areal unit. Run them after the Topic 1 pipeline with `source("run_topic2.R")`. See [README_topic2.md](README_topic2.md) for the run order, run time and outputs.
