# =============================================================================
# 15_t2_areal_unit.R   (Topic 2 / Chapter 5, part D)
# Does the choice of areal unit change where the hotspots are? (the modifiable
# areal unit problem)
#  D1. Cluster level: Gi* on the cluster-level weighted proportions
#      (k = 8 nearest clusters, BH-FDR), summarised by district and compared
#      with the district classification.
#  D2. Region level (16 and 10 regions):
#      (a) design-based regional prevalence with 95% CI, classed as hot (cold)
#          when the whole CI lies above (below) the national prevalence;
#      (b) the selected Bayesian model refitted with regions as the areal unit.
#  D3. What the coarser unit hides: each district is given its region's class
#      and compared with its own class; "masked" hotspots are district hotspots
#      in regions that are not hotspots, with the population living in them.
# Outputs: T2_D1_cluster_gistar.csv, T2_D1_cluster_vs_district.csv,
#          T2_D2_region_direct.csv, T2_D2_region_model.csv,
#          T2_D3_unit_agreement.csv, T2_D3_masked_hotspots.csv
# Runtime: two small model fits (seconds to minutes).
# =============================================================================

source("R/config.R"); source("R/config_topic2.R"); source("R/functions.R"); source("R/topic2_functions.R")
suppressPackageStartupMessages({ library(INLA); library(sf); library(dplyr); library(readr); library(survey) })
sf::sf_use_s2(FALSE)
INLA::inla.setOption(num.threads = INLA_THREADS)
options(survey.lonely.psu = "adjust")

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
regions   <- readRDS(file.path(DIR_DERIVED, "t2_regions.rds"))
clusters  <- readRDS(file.path(DIR_DERIVED, "clusters.rds"))
women     <- readRDS(file.path(DIR_DERIVED, "women.rds"))
cells     <- readRDS(file.path(DIR_DERIVED, "cells.rds"))
md_main   <- readRDS(file.path(DIR_DERIVED, "model_data.rds"))
best      <- readLines(file.path(DIR_MODELS, "best_model.txt"))[1]
pop <- read_csv(file.path(DIR_DERIVED, "t2_district_population.csv"), show_col_types = FALSE)
main <- read_csv(file.path(DIR_TABLES, "district_year_estimates.csv"), show_col_types = FALSE) |>
  mutate(class_main = bayes3(bayes_class))
dc <- read_csv(file.path(DIR_TABLES, "direct_cluster.csv"), show_col_types = FALSE)
nat_crude <- read_csv(file.path(DIR_TABLES, "T2_prevalence_national.csv"), show_col_types = FALSE) |>
  filter(grepl("25", outcome)) |> select(year, nat = prev)
nat <- read_csv(file.path(DIR_TABLES, "T2c_prevalence_national_age_std.csv"), show_col_types = FALSE) |>
  arrange(year) |> pull(prev_age_std)
age_w <- read_csv(file.path(DIR_TABLES, "age_standard.csv"), show_col_types = FALSE)
age_w <- age_w$weight[match(levels(md_main$agegrp), age_w$agegrp)]
dinfo <- sf::st_drop_geometry(districts)
q_d <- district_q(districts)

# ---- D1. Cluster-level Gi* ------------------------------------------------------------
cl_res <- list()
for (yr in YEARS) {
  p <- clusters |> filter(year == yr) |> select(cluster, district_id) |>
    inner_join(dc |> filter(year == yr) |> select(cluster, prev_weighted, n_women), by = "cluster")
  g <- gistar_multi(p, p$prev_weighted, p$cluster, scheme = paste0("knn", CLUSTER_KNN),
                    corrections = c("none", "BH"), nsim = 0)
  cl_res[[as.character(yr)]] <- sf::st_drop_geometry(p) |>
    mutate(year = yr, z = g$z, class_none = g$class_none, class_BH = g$class_BH)
}
clg <- bind_rows(cl_res)
write_csv(clg, file.path(DIR_T2_TABLES, "T2_D1_cluster_gistar.csv"))

cl_d <- clg |> group_by(year, district_id) |>
  summarise(n_clusters = n(), hot_clusters = sum(class_BH == "Hotspot"),
            cold_clusters = sum(class_BH == "Coldspot"), .groups = "drop") |>
  mutate(class_from_clusters = case_when(hot_clusters / n_clusters >= 0.5 ~ "Hotspot",
                                         cold_clusters / n_clusters >= 0.5 ~ "Coldspot",
                                         TRUE ~ "Not significant")) |>
  left_join(main |> select(district_id, year, class_main), by = c("district_id", "year"))
cl_sum <- cl_d |> group_by(year) |>
  summarise(districts_with_clusters = n(),
            pct_clusters_hot = round(100 * sum(hot_clusters) / sum(n_clusters), 1),
            bayes_hot = sum(class_main == "Hotspot"),
            bayes_hot_with_any_hot_cluster = sum(class_main == "Hotspot" & hot_clusters > 0),
            districts_with_hot_cluster_not_bayes_hot = sum(class_main != "Hotspot" & hot_clusters > 0),
            kappa_majority_vs_bayes = kappa3(class_from_clusters, class_main), .groups = "drop")
write_csv(cl_sum, file.path(DIR_T2_TABLES, "T2_D1_cluster_vs_district.csv")); print(cl_sum)

# ---- D2a. Design-based regional estimates -------------------------------------------------
des <- svydesign(ids = ~clust_id, strata = ~strata_id, weights = ~wt, data = women, nest = TRUE)
reg_direct <- bind_rows(lapply(REGION_LEVELS, function(lv) {
  out <- svyby(~owob, as.formula(paste("~year +", lv)), des, svyciprop, vartype = "ci", method = "logit")
  names(out) <- c("year", "region", "prev", "lower", "upper")
  out |> mutate(level = lv, across(c(prev, lower, upper), ~ round(100 * .x, 1))) |>
    left_join(nat_crude, by = "year") |>
    mutate(class = case_when(lower > nat ~ "Hotspot", upper < nat ~ "Coldspot", TRUE ~ "Not significant"))
}))
write_csv(reg_direct, file.path(DIR_T2_TABLES, "T2_D2_region_direct.csv"))

# ---- D2b. Bayesian model with regions as the areal unit ------------------------------------
reg_model <- list()
for (lv in REGION_LEVELS) {
  R <- regions[[lv]]; nR <- nrow(R)
  rid <- match(dinfo[[lv]], R$region)                      # district -> region index
  cl_r <- cells |> mutate(region_id = rid[district_id])
  md <- build_model_data(cl_r, "region_id", nR)
  nb <- connect_nb(spdep::poly2nb(R, queen = TRUE), metric_coords(R))
  gs <- graph_structures(nb)
  f_out <- file.path(DIR_T2_MODELS, paste0("fit_", lv, ".rds"))
  fit <- if (file.exists(f_out)) readRDS(f_out) else { f <- fit_area_model(md, gs, interaction = best); saveRDS(f, f_out); f }
  # region urban share = population-weighted mean of its districts' shares
  qR <- sapply(seq_along(YEARS), function(t) {
    pp <- pop$pop[pop$year == YEARS[t]][match(dinfo$district_id, pop$district_id[pop$year == YEARS[t]])]
    tapply(q_d[, t] * pp, rid, sum) / tapply(pp, rid, sum)
  })
  e <- estimates_area(fit, best, nR, qR, age_w, nat)$est
  reg_model[[lv]] <- e |> mutate(level = lv, region = R$region[area_id])
  msg("Region model:", lv, "| hotspots by survey:",
      paste(tapply(e$class == "Hotspot", e$year, sum), collapse = ", "))
}
reg_model <- bind_rows(reg_model)
write_csv(reg_model, file.path(DIR_T2_TABLES, "T2_D2_region_model.csv"))

# ---- D3. What the region hides ---------------------------------------------------------------
cmp <- bind_rows(lapply(REGION_LEVELS, function(lv) {
  main |> select(district_id, district_name, year, class_main) |>
    mutate(level = lv, region = dinfo[[lv]][district_id]) |>
    left_join(reg_model |> filter(level == lv) |> select(region, year, region_model = class),
              by = c("region", "year")) |>
    left_join(reg_direct |> filter(level == lv) |> select(region, year, region_direct = class),
              by = c("region", "year")) |>
    left_join(pop, by = c("district_id", "year"))
}))
unit_agree <- cmp |> group_by(level, year) |>
  summarise(district_hot = sum(class_main == "Hotspot"),
            regions_hot_model = n_distinct(region[region_model == "Hotspot"]),
            regions_hot_direct = n_distinct(region[region_direct == "Hotspot"]),
            kappa_district_vs_region_model = kappa3(class_main, region_model),
            kappa_district_vs_region_direct = kappa3(class_main, region_direct),
            masked_hotspots_model = sum(class_main == "Hotspot" & region_model != "Hotspot"),
            pct_hotspot_pop_masked_model = round(100 * sum(pop[class_main == "Hotspot" & region_model != "Hotspot"]) /
                                                   sum(pop[class_main == "Hotspot"]), 1),
            masked_hotspots_direct = sum(class_main == "Hotspot" & region_direct != "Hotspot"),
            coldspots_inside_hot_regions = sum(class_main == "Coldspot" & region_model == "Hotspot"),
            .groups = "drop")
write_csv(unit_agree, file.path(DIR_T2_TABLES, "T2_D3_unit_agreement.csv")); print(unit_agree)
masked <- cmp |> filter(class_main == "Hotspot", region_model != "Hotspot") |>
  arrange(level, year, district_name)
write_csv(masked, file.path(DIR_T2_TABLES, "T2_D3_masked_hotspots.csv"))
msg("Part D done")
