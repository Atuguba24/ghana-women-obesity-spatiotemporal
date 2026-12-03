# =============================================================================
# 13_t2_multiplicity.R   (Topic 2 / Chapter 5, part B)
# How much do hotspots depend on multiple-testing control and decision cut-offs?
#  B1. Gi* (queen weights, as in Topic 1) with analytic and conditional-
#      permutation p-values, each with no correction, Benjamini-Hochberg (BH),
#      Benjamini-Yekutieli (BY, valid under dependence), Holm and Bonferroni.
#  B2. Bayesian exceedance cut-offs 0.70/0.30, 0.80/0.20 (main), 0.90/0.10 and
#      0.95/0.05, including their effect on persistence.
#  B3. Bayesian false discovery rate: the largest hotspot list whose expected
#      proportion of false hotspots is <= 5% or 10%, and the expected FDR implied
#      by the main 0.8 rule.
# Outputs: T2_B1_gistar_corrections_long.csv, T2_B1_gistar_corrections_summary.csv,
#          T2_B2_bayes_cutoffs.csv, T2_B2_bayes_cutoffs_persistence.csv,
#          T2_B3_bayes_fdr.csv, T2_B3_bayes_fdr_districts.csv
# =============================================================================

source("R/config.R"); source("R/config_topic2.R"); source("R/functions.R"); source("R/topic2_functions.R")
suppressPackageStartupMessages({ library(sf); library(dplyr); library(readr); library(tidyr) })
sf::sf_use_s2(FALSE)

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
est <- read_csv(file.path(DIR_TABLES, "district_year_estimates.csv"), show_col_types = FALSE) |>
  mutate(class_main = bayes3(bayes_class))
dd  <- read_csv(file.path(DIR_TABLES, "direct_district.csv"), show_col_types = FALSE)

# ---- B1. Gi* p-values and corrections ---------------------------------------------------
res <- list()
for (yr in YEARS) {
  e <- est |> filter(year == yr); d <- dd |> filter(year == yr)
  inputs <- list(
    "Model-based median" = e$median[match(districts$district_id, e$district_id)],
    "Direct weighted proportion" = d$prev_direct[match(districts$district_id, d$district_id)])
  for (inp in names(inputs)) {
    res[[paste(yr, inp)]] <- gistar_multi(districts, inputs[[inp]], districts$district_id,
                                          scheme = "queen", nsim = GI_NSIM, seed = SEED_T2 + yr) |>
      mutate(year = yr, input = inp)
  }
  msg("Gi* permutations:", yr)
}
long <- bind_rows(res) |> rename(district_id = id) |>
  left_join(est |> select(district_id, year, class_main), by = c("district_id", "year"))
write_csv(long, file.path(DIR_T2_TABLES, "T2_B1_gistar_corrections_long.csv"))

summ <- long |>
  pivot_longer(matches(paste0("^class(perm)?_(", paste(GI_CORRECTIONS, collapse = "|"), ")$")), names_to = "rule", values_to = "class") |>
  mutate(p_value = ifelse(grepl("^classperm_", rule), "Permutation", "Analytic (normal)"),
         correction = sub("^class(perm)?_", "", rule)) |>
  group_by(year, input, p_value, correction) |>
  summarise(n_districts = sum(!is.na(class)), hot = sum(class == "Hotspot", na.rm = TRUE),
            cold = sum(class == "Coldspot", na.rm = TRUE),
            kappa_vs_bayes = kappa3(class, class_main), .groups = "drop") |>
  mutate(correction = factor(correction, levels = GI_CORRECTIONS)) |> arrange(input, year, p_value, correction)
write_csv(summ, file.path(DIR_T2_TABLES, "T2_B1_gistar_corrections_summary.csv"))
print(summ, n = 80)

# ---- B2. Bayesian cut-offs ----------------------------------------------------------------
cut_long <- bind_rows(lapply(BAYES_CUTOFFS, function(cc) {
  est |> transmute(district_id, year, rule = sprintf("%.2f/%.2f", cc[1], cc[2]),
                   class = classify_cutoff(p_exceed_national, cc[1], cc[2]), class_main)
}))
cuts <- cut_long |> group_by(rule, year) |>
  summarise(hot = sum(class == "Hotspot"), cold = sum(class == "Coldspot"),
            not_distinct = sum(class == "Not significant"),
            kappa_vs_main = kappa3(class, class_main), .groups = "drop")
write_csv(cuts, file.path(DIR_T2_TABLES, "T2_B2_bayes_cutoffs.csv")); print(cuts)

per_main <- persistence_from_classes(est |> mutate(class = class_main))
cut_pers <- bind_rows(lapply(unique(cut_long$rule), function(r) {
  p <- persistence_from_classes(cut_long |> filter(rule == r))
  m <- per_main |> select(district_id, p_main = persistence) |> left_join(p, by = "district_id")
  data.frame(rule = r, persistent_hot = sum(m$persistence == "Persistent hotspot"),
             persistent_cold = sum(m$persistence == "Persistent coldspot"),
             pct_same_as_main = round(100 * mean(m$persistence == m$p_main), 1),
             kappa_vs_main = round(cohen_kappa(m$persistence, m$p_main), 3))
}))
write_csv(cut_pers, file.path(DIR_T2_TABLES, "T2_B2_bayes_cutoffs_persistence.csv")); print(cut_pers)

# ---- B3. Bayesian FDR -------------------------------------------------------------------------
fdr_d <- est
for (a in BAYES_FDR) {
  fdr_d[[paste0("fdr_", a * 100)]] <- as.logical(ave(fdr_d$p_exceed_national, fdr_d$year,
                                                     FUN = function(p) bayes_fdr_select(p, a)))
}
fdr_d <- fdr_d |> select(district_id, district_name, region16, year, p_exceed_national, class_main,
                         starts_with("fdr_"))
write_csv(fdr_d, file.path(DIR_T2_TABLES, "T2_B3_bayes_fdr_districts.csv"))
fdr <- fdr_d |> group_by(year) |>
  summarise(hot_main = sum(class_main == "Hotspot"),
            expected_FDR_main_rule = round(mean(1 - p_exceed_national[class_main == "Hotspot"]), 3),
            expected_false_hotspots_main = round(sum(1 - p_exceed_national[class_main == "Hotspot"]), 1),
            across(starts_with("fdr_"), list(n = ~ sum(.x),
                                              in_main = ~ sum(.x & class_main == "Hotspot")),
                   .names = "{.col}_{.fn}"), .groups = "drop")
write_csv(fdr, file.path(DIR_T2_TABLES, "T2_B3_bayes_fdr.csv")); print(fdr)
msg("Part B done")
