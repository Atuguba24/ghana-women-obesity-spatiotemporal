# =============================================================================
# 14_t2_displacement.R   (Topic 2 / Chapter 5, part C)
# How sensitive are the district results to DHS GPS displacement?
# The true cluster locations are unknown, so the displacement error is propagated
# by Monte Carlo re-displacement: in each replicate every cluster is moved again
# following the DHS rules (random direction; up to 2 km urban, 5 km rural, 10 km
# for 1% of rural clusters; kept inside the region used for stratification),
# re-assigned to a district, and the analysis is repeated:
#   - Gi* on direct district proportions (queen, BH-FDR), as in Topic 1
#   - (if DISPLACE_REFIT) the selected Bayesian model, refitted, with its
#     district prevalence and hotspot classes
# Re-displacing points that are already displaced roughly doubles the location
# error, so the results are an upper bound on the effect of displacement.
# Each replicate is saved to output/topic2/displacement/rep_XXX.rds; the script
# can be stopped and restarted and will continue where it left off.
# Outputs: T2_C1_reassignment(_by_rep).csv, T2_C1_cluster_reassignment.csv,
#          T2_C2_displacement_agreement(_by_rep).csv, T2_C3_district_stability.csv,
#          T2_C4_persistence_stability.csv
# Runtime: seconds per replicate without refits; with refits, one model fit
#          (minutes) per replicate. N_DISPLACE is set in config_topic2.R.
# =============================================================================

source("R/config.R"); source("R/config_topic2.R"); source("R/functions.R"); source("R/topic2_functions.R")
suppressPackageStartupMessages({ library(sf); library(dplyr); library(readr); library(tidyr) })
sf::sf_use_s2(FALSE)
if (DISPLACE_REFIT) { suppressPackageStartupMessages(library(INLA)); INLA::inla.setOption(num.threads = INLA_THREADS) }

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
regions   <- readRDS(file.path(DIR_DERIVED, "t2_regions.rds"))
clusters  <- readRDS(file.path(DIR_DERIVED, "clusters.rds"))
women     <- readRDS(file.path(DIR_DERIVED, "women.rds"))
md_main   <- readRDS(file.path(DIR_DERIVED, "model_data.rds"))
nb_main   <- readRDS(file.path(DIR_DERIVED, "district_nb.rds"))
best      <- readLines(file.path(DIR_MODELS, "best_model.txt"))[1]
main <- read_csv(file.path(DIR_TABLES, "district_year_estimates.csv"), show_col_types = FALSE) |>
  mutate(class_main = bayes3(bayes_class))
per_main <- read_csv(file.path(DIR_TABLES, "district_persistence.csv"), show_col_types = FALSE)
gi_t1 <- read_csv(file.path(DIR_TABLES, "T7_gistar_results.csv"), show_col_types = FALSE) |>
  filter(input == "Direct weighted proportion") |> select(district_id, year, gi_t1 = class_fdr)
S <- nrow(districts)
gs_main <- graph_structures(nb_main)
q <- district_q(districts)
age_w <- read_csv(file.path(DIR_TABLES, "age_standard.csv"), show_col_types = FALSE)
age_w <- age_w$weight[match(levels(md_main$agegrp), age_w$agegrp)]
nat <- read_csv(file.path(DIR_TABLES, "T2c_prevalence_national_age_std.csv"), show_col_types = FALSE) |>
  arrange(year) |> pull(prev_age_std)

# Constraining polygon for every cluster: the region (10 or 16, by survey) of the
# district it was assigned to in Topic 1
dinfo <- sf::st_drop_geometry(districts)
clusters <- clusters |> filter(!is.na(district_id)) |>
  mutate(cons_level = DISP_CONSTRAINT[as.character(year)],
         cons_region = ifelse(cons_level == "region10", dinfo$region10[district_id], dinfo$region16[district_id]))
clusters$poly_id <- NA_integer_

run_rep <- function(rep) {
  f_out <- file.path(DIR_T2_DISP, sprintf("rep_%03d.rds", rep))
  if (file.exists(f_out)) return(invisible(NULL))
  t0 <- Sys.time()
  # 1. re-displace, separately by survey because the constraint differs
  moved <- list()
  for (yr in YEARS) {
    p <- clusters[clusters$year == yr, ]
    lv <- DISP_CONSTRAINT[[as.character(yr)]]
    p$poly_id <- match(p$cons_region, regions[[lv]]$region)
    moved[[as.character(yr)]] <- displace_points(p, regions[[lv]], seed = SEED_T2 + 1000 * rep + yr)
    n_un <- attr(moved[[as.character(yr)]], "n_unmoved")
    if (n_un > 0) msg("Replicate", rep, "survey", yr, ":", n_un, "points kept at original location")
  }
  moved <- do.call(rbind, moved)
  moved$district_new <- assign_district(moved, districts)
  map <- sf::st_drop_geometry(moved) |> select(year, cluster, ur_gps, district_old = district_id, district_new)

  # 2. reassignment summary
  reas_cl <- map |> mutate(rep = rep, changed = district_new != district_old)
  w <- women |> left_join(map |> select(year, cluster, district_new), by = c("year", "cluster")) |>
    mutate(changed = district_new != district_id, district_id = district_new,
           region10 = dinfo$region10[district_id])
  reas <- reas_cl |> group_by(rep, year) |>
    summarise(pct_clusters_moved = 100 * mean(changed),
              pct_urban_moved = 100 * mean(changed[toupper(substr(ur_gps, 1, 1)) == "U"]),
              pct_rural_moved = 100 * mean(changed[toupper(substr(ur_gps, 1, 1)) == "R"]),
              .groups = "drop") |>
    left_join(w |> group_by(year) |> summarise(pct_women_moved = 100 * mean(changed)), by = "year")

  # 3. Gi* on direct district proportions
  dd <- w |> group_by(year, district_id) |> summarise(prev = sum(wt * owob) / sum(wt), .groups = "drop")
  gi <- bind_rows(lapply(YEARS, function(yr) {
    v <- dd |> filter(year == yr)
    gistar_multi(districts, v$prev[match(districts$district_id, v$district_id)], districts$district_id,
                 scheme = "queen", corrections = "BH", nsim = 0) |>
      transmute(district_id = id, year = yr, gi_class = class_BH)
  })) |> mutate(rep = rep)

  # 4. Bayesian refit
  est <- NULL
  if (DISPLACE_REFIT) {
    cells <- w |> group_by(year, clust_id, cluster, district_id, region10, urban, agegrp) |>
      summarise(n = n(), y_owob = sum(owob), y_obese = sum(obese), .groups = "drop")
    md <- build_model_data(cells, "district_id", S)
    fit <- fit_area_model(md, gs_main, interaction = best)
    est <- estimates_area(fit, best, S, q, age_w, nat, n_samples = N_POST_DISPLACE,
                          seed = SEED + rep)$est |>
      rename(district_id = area_id) |> mutate(rep = rep)
    rm(fit); gc(verbose = FALSE)
  }
  saveRDS(list(reassign = reas, clusters = reas_cl, gi = gi, est = est,
               n_unmoved = attr(moved, "n_unmoved")), f_out)
  msg(sprintf("Replicate %d/%d done (%.1f min)", rep, N_DISPLACE,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
for (rep in seq_len(N_DISPLACE)) run_rep(rep)

# ---- Summaries --------------------------------------------------------------------------
reps <- lapply(list.files(DIR_T2_DISP, "^rep_\\d+\\.rds$", full.names = TRUE), readRDS)
msg("Replicates available:", length(reps))

reas <- bind_rows(lapply(reps, `[[`, "reassign"))
reas_sum <- reas |> group_by(year) |>
  summarise(across(starts_with("pct_"), list(mean = mean, min = min, max = max)), .groups = "drop") |>
  mutate(across(where(is.numeric) & !year, ~ round(.x, 1)))
write_csv(reas_sum, file.path(DIR_T2_TABLES, "T2_C1_reassignment.csv")); print(reas_sum)
write_csv(reas, file.path(DIR_T2_TABLES, "T2_C1_reassignment_by_rep.csv"))
cl <- bind_rows(lapply(reps, `[[`, "clusters")) |> group_by(year, cluster, ur_gps, district_old) |>
  summarise(share_reps_moved = mean(changed), n_destinations = n_distinct(district_new), .groups = "drop")
write_csv(cl, file.path(DIR_T2_TABLES, "T2_C1_cluster_reassignment.csv"))

gi <- bind_rows(lapply(reps, `[[`, "gi")) |> left_join(gi_t1, by = c("district_id", "year"))
agree_gi <- gi |> group_by(rep, year) |>
  summarise(gi_hot = sum(gi_class == "Hotspot", na.rm = TRUE),
            gi_kappa_vs_topic1 = kappa3(gi_class, gi_t1), .groups = "drop")

agree <- agree_gi
if (DISPLACE_REFIT) {
  est <- bind_rows(lapply(reps, `[[`, "est")) |>
    left_join(main |> select(district_id, year, median_main = median, class_main), by = c("district_id", "year"))
  agree_b <- est |> group_by(rep, year) |>
    summarise(bayes_hot = sum(class == "Hotspot"), bayes_cold = sum(class == "Coldspot"),
              bayes_kappa_vs_main = kappa3(class, class_main),
              cor_median = cor(median, median_main),
              max_abs_diff_pp = 100 * max(abs(median - median_main)), .groups = "drop")
  agree <- agree |> left_join(agree_b, by = c("rep", "year"))

  stab <- est |> group_by(district_id, year) |>
    summarise(share_hot = mean(class == "Hotspot"), share_cold = mean(class == "Coldspot"),
              median_mean = mean(median), median_sd = sd(median), .groups = "drop") |>
    left_join(main |> select(district_id, district_name, region16, year, median_main = median, class_main),
              by = c("district_id", "year")) |>
    mutate(stable = case_when(class_main == "Hotspot" ~ share_hot >= ROBUST_SHARE,
                              class_main == "Coldspot" ~ share_cold >= ROBUST_SHARE,
                              TRUE ~ share_hot < ROBUST_SHARE & share_cold < ROBUST_SHARE))
  write_csv(stab, file.path(DIR_T2_TABLES, "T2_C3_district_stability.csv"))
  print(stab |> group_by(year, class_main) |> summarise(n = n(), pct_stable = round(100 * mean(stable), 1),
                                                        .groups = "drop"))

  ps <- est |> group_by(rep) |> group_modify(~ persistence_from_classes(.x)) |> ungroup() |>
    group_by(district_id) |>
    summarise(share_persistent_hot = mean(persistence == "Persistent hotspot"),
              share_persistent_cold = mean(persistence == "Persistent coldspot"), .groups = "drop") |>
    left_join(per_main |> select(district_id, district_name, region16, persistence_main = persistence),
              by = "district_id")
  write_csv(ps, file.path(DIR_T2_TABLES, "T2_C4_persistence_stability.csv"))
}
agree_sum <- agree |> group_by(year) |>
  summarise(across(-rep, list(mean = ~ round(mean(.x), 3), min = ~ round(min(.x), 3), max = ~ round(max(.x), 3))),
            .groups = "drop")
write_csv(agree, file.path(DIR_T2_TABLES, "T2_C2_displacement_agreement_by_rep.csv"))
write_csv(agree_sum, file.path(DIR_T2_TABLES, "T2_C2_displacement_agreement.csv")); print(agree_sum)
msg("Part C done")
