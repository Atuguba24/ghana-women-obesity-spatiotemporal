# =============================================================================
# 02_direct_estimates.R
# Survey-weighted (design-based) estimates. These are the descriptive results
# and the benchmarks the model is checked against.
#   T1_sample_characteristics.csv   weighted % by year (thesis Table 1)
#   T2_prevalence_national.csv      national prevalence by year, 95% CI
#   T2b_prevalence_urban_rural.csv
#   T3_prevalence_region10.csv      10 harmonised regions x year
#   age_standard.csv                age-standardisation weights (pooled)
#   urban_share_region10.csv        fallback urban shares for aggregation
#   direct_district.csv             weighted district proportions (unstable;
#                                   used only for the Gi* comparison)
#   direct_cluster.csv              cluster-level weighted proportions
#                                   (needed for Topic 2)
# =============================================================================

source("R/config.R"); source("R/functions.R")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(survey)
})
options(survey.lonely.psu = "adjust")

women <- readRDS(file.path(DIR_DERIVED, "women.rds"))
des <- svydesign(ids = ~clust_id, strata = ~strata_id, weights = ~wt,
                 data = women, nest = TRUE)

ci_tab <- function(formula, by, design) {
  out <- svyby(formula, by, design, svyciprop, vartype = "ci", method = "logit")
  names(out)[(ncol(out) - 2):ncol(out)] <- c("prev", "lower", "upper")
  out |> mutate(across(c(prev, lower, upper), ~ round(100 * .x, 1)))
}

# ---- Table 1: sample characteristics --------------------------------------------
char_vars <- list(agegrp = "agegrp", residence = "urban", education = "educ",
                  wealth = "wealth", region = "region10")
women_t1 <- women |>
  mutate(urban = factor(urban, 0:1, c("Rural", "Urban")),
         educ = factor(educ, 0:3, c("None", "Primary", "Secondary", "Higher")),
         wealth = factor(wealth, 1:5, c("Poorest", "Poorer", "Middle", "Richer", "Richest")))
t1 <- bind_rows(lapply(names(char_vars), function(lbl) {
  v <- char_vars[[lbl]]
  women_t1 |>
    group_by(year, level = .data[[v]]) |>
    summarise(n = n(), w = sum(wt), .groups = "drop_last") |>
    mutate(pct_weighted = round(100 * w / sum(w), 1), characteristic = lbl) |>
    ungroup() |> select(characteristic, level, year, n, pct_weighted)
})) |>
  pivot_wider(names_from = year, values_from = c(n, pct_weighted))
write_csv(t1, file.path(DIR_TABLES, "T1_sample_characteristics.csv"))

# ---- Table 2: prevalence --------------------------------------------------------------
t2 <- ci_tab(~owob, ~year, des) |> mutate(outcome = "Overweight/obesity (BMI>=25)") |>
  bind_rows(ci_tab(~obese, ~year, des) |> mutate(outcome = "Obesity (BMI>=30)"))
write_csv(t2, file.path(DIR_TABLES, "T2_prevalence_national.csv"))
print(t2)

t2b <- ci_tab(~owob, ~year + urban, des)
write_csv(t2b, file.path(DIR_TABLES, "T2b_prevalence_urban_rural.csv"))

t3 <- ci_tab(~owob, ~year + region10, des)
write_csv(t3, file.path(DIR_TABLES, "T3_prevalence_region10.csv"))

# ---- Age-standardisation weights ----------------------------------------------------------
# Pooled weighted age distribution of eligible women, each survey given equal weight.
age_std <- women |>
  group_by(year, agegrp) |> summarise(w = sum(wt), .groups = "drop_last") |>
  mutate(w = w / sum(w)) |> group_by(agegrp) |> summarise(weight = mean(w)) |>
  mutate(weight = weight / sum(weight))
write_csv(age_std, file.path(DIR_TABLES, "age_standard.csv"))

# Age-standardised national prevalence (same standard as the district estimates).
# This, not the crude figure, is the threshold for the exceedance probabilities,
# so districts and the nation are compared on the same age structure.
nat_std <- women |>
  group_by(year, agegrp) |>
  summarise(p = sum(wt * owob) / sum(wt), .groups = "drop") |>
  left_join(age_std, by = "agegrp") |>
  group_by(year) |>
  summarise(prev_age_std = sum(weight * p))
write_csv(nat_std, file.path(DIR_TABLES, "T2c_prevalence_national_age_std.csv"))

# ---- Urban share by region x year (fallback for aggregation) --------------------------------
urb <- women |>
  group_by(year, region10) |>
  summarise(urban_share = sum(wt * urban) / sum(wt), .groups = "drop")
write_csv(urb, file.path(DIR_TABLES, "urban_share_region10.csv"))

# ---- Direct district and cluster estimates (descriptive only) ------------------------------
direct_district <- women |>
  group_by(year, district_id) |>
  summarise(n_women = n(), n_clusters = n_distinct(cluster),
            prev_direct = sum(wt * owob) / sum(wt), .groups = "drop")
write_csv(direct_district, file.path(DIR_TABLES, "direct_district.csv"))

direct_cluster <- women |>
  group_by(year, cluster, district_id, urban) |>
  summarise(n_women = n(), prev_unweighted = mean(owob),
            prev_weighted = sum(wt * owob) / sum(wt), wt_sum = sum(wt), .groups = "drop")
write_csv(direct_cluster, file.path(DIR_TABLES, "direct_cluster.csv"))

msg("Direct estimates written to", DIR_TABLES)
