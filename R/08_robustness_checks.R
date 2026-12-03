# =============================================================================
# 08_robustness_checks.R
# Do the conclusions depend on the model choice or the priors?
# Recomputes district estimates and hotspot classes from:
#   - the runner-up model (selection rule, 03_fit_models.R)
#   - the prior-sensitivity fits (district-effect PC prior U = 0.5 and 2)
#   - the model without the urban/rural term
# and compares each with the main results.
# Output: T11_robustness_hotspot_agreement.csv
#         T12_robustness_persistence_agreement.csv
# Reading the results: kappa >= 0.8 = conclusions robust; 0.6-0.8 = mostly
# robust (describe the districts that change); < 0.6 = report as a limitation.
# =============================================================================

source("R/config.R"); source("R/functions.R"); source("R/posterior_functions.R")
suppressPackageStartupMessages({ library(INLA); library(dplyr); library(readr) })

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
md        <- readRDS(file.path(DIR_DERIVED, "model_data.rds"))
best      <- readLines(file.path(DIR_MODELS, "best_model.txt"))[1]
runner    <- readLines(file.path(DIR_MODELS, "runner_up.txt"))[1]
main_est  <- read_csv(file.path(DIR_TABLES, "district_year_estimates.csv"), show_col_types = FALSE)
main_pers <- read_csv(file.path(DIR_TABLES, "district_persistence.csv"), show_col_types = FALSE)

alts <- c(setNames(paste0("fit_", runner, ".rds"), paste("Runner-up model:", runner)),
          setNames(paste0("fit_sens_prior_U", PRIOR_SENS_U, ".rds"),
                   paste0("District prior U = ", PRIOR_SENS_U)),
          "No urban/rural term" = "fit_sens_nourban.rds")
alt_int <- c(runner, rep(best, length(PRIOR_SENS_U)), best)

agree <- list(); pagree <- list()
for (i in seq_along(alts)) {
  f <- file.path(DIR_MODELS, alts[[i]])
  if (!file.exists(f)) { msg("Missing", f, "- skipped"); next }
  msg("Robustness:", names(alts)[i])
  r <- estimates_from_fit(readRDS(f), alt_int[i], districts, md)
  cmp <- main_est |> select(district_id, year, median_main = median, class_main = bayes_class) |>
    left_join(r$est |> select(district_id, year, median_alt = median, class_alt = bayes_class),
              by = c("district_id", "year"))
  agree[[i]] <- cmp |> group_by(year) |>
    summarise(comparison = names(alts)[i],
              hotspots_main = sum(class_main == "Hotspot (P>=0.8)"),
              hotspots_alt = sum(class_alt == "Hotspot (P>=0.8)"),
              pct_same_class = round(100 * mean(class_main == class_alt), 1),
              kappa = round(cohen_kappa(class_main, class_alt), 2),
              cor_median = round(cor(median_main, median_alt), 3),
              max_abs_diff_pp = round(100 * max(abs(median_main - median_alt)), 1),
              .groups = "drop")
  pc <- main_pers |> select(district_id, p_main = persistence) |>
    left_join(r$persist |> select(district_id, p_alt = persistence), by = "district_id")
  pagree[[i]] <- tibble(comparison = names(alts)[i],
                        persistent_hot_main = sum(pc$p_main == "Persistent hotspot"),
                        persistent_hot_alt = sum(pc$p_alt == "Persistent hotspot"),
                        pct_same_persistence = round(100 * mean(pc$p_main == as.character(pc$p_alt)), 1),
                        kappa = round(cohen_kappa(pc$p_main, as.character(pc$p_alt)), 2))
}
t11 <- bind_rows(agree); t12 <- bind_rows(pagree)
write_csv(t11, file.path(DIR_TABLES, "T11_robustness_hotspot_agreement.csv"))
write_csv(t12, file.path(DIR_TABLES, "T12_robustness_persistence_agreement.csv"))
print(t11); print(t12)
