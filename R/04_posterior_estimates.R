# =============================================================================
# 04_posterior_estimates.R
# Turns the selected model into district-by-survey estimates.
#
# For every posterior draw m, district s, survey t:
#   p_st = q_st * P(urban) + (1 - q_st) * P(rural)
#   where P(urban), P(rural) are age-standardised over the 7 age groups
#   (weights from 02_direct_estimates.R) and the cluster random effect is
#   integrated out with the logit-normal approximation (Zeger et al. 1988).
#   q_st = district urban share (02b_urban_shares.R; census file if supplied;
#   region x year survey shares as last resort).
#
# Hotspot rules (README section 6):
#   - Bayesian hotspot: P(p_st > age-standardised national prevalence) >= 0.8,
#     coldspot <= 0.2 (Richardson et al. 2004)
#   - Persistent hotspot: hotspot in >= 3 of the 4 surveys
#   - Supporting absolute measure: P(p_st > 50%)
#
# Outputs (output/tables):
#   district_year_estimates.csv     median, 95% CrI, SD, CV, exceedance
#                                   probabilities, hotspot class
#   district_persistence.csv        hotspot persistence across surveys
#   district_change_2003_2022.csv   change in prevalence with 95% CrI
#   district_relative_odds.csv      exp(u_s + delta_st): residual district odds
# =============================================================================

source("R/config.R"); source("R/functions.R"); source("R/posterior_functions.R")
suppressPackageStartupMessages({ library(INLA); library(dplyr); library(readr) })

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
md        <- readRDS(file.path(DIR_DERIVED, "model_data.rds"))
best      <- readLines(file.path(DIR_MODELS, "best_model.txt"))[1]
fit       <- readRDS(file.path(DIR_MODELS, paste0("fit_", best, ".rds")))
msg("Using model:", best, "| drawing", N_POST_SAMPLES, "posterior samples")

res <- estimates_from_fit(fit, best, districts, md)
msg("Urban shares:", res$urban_source)

saveRDS(res$prev, file.path(DIR_MODELS, "district_prevalence_draws.rds"))
write_csv(res$est,     file.path(DIR_TABLES, "district_year_estimates.csv"))
write_csv(res$persist, file.path(DIR_TABLES, "district_persistence.csv"))
write_csv(res$chg,     file.path(DIR_TABLES, "district_change_2003_2022.csv"))
write_csv(res$ro,      file.path(DIR_TABLES, "district_relative_odds.csv"))

res$est |> group_by(year) |>
  summarise(median_district_prev = round(median(median), 3),
            min = round(min(median), 3), max = round(max(median), 3),
            hotspots = sum(bayes_class == "Hotspot (P>=0.8)"),
            coldspots = sum(bayes_class == "Coldspot (P<=0.2)"),
            p_above_50pct_ge_0.8 = sum(p_exceed_abs >= 0.8)) |>
  print()
print(table(res$persist$persistence))
msg("District estimates written to", DIR_TABLES)
