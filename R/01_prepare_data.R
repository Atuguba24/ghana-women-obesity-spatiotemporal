# =============================================================================
# 01_prepare_data.R
# Builds the analysis datasets from the four GDHS Women's Recode files.
#   - cleans BMI, applies DHS exclusions (pregnant; birth < 2 months before
#     interview; missing/flagged BMI)
#   - links each woman's cluster to its GPS point and assigns every cluster
#     (all years) to ONE fixed district map (the current district boundaries)
#   - writes:
#       data/derived/women.rds            one row per woman (all years)
#       data/derived/cells.rds            one row per cluster x age group
#                                          (the model input)
#       data/derived/clusters.rds         cluster points with district
#       output/tables/T0_sample_flow.csv  exclusions by year (for the flowchart)
#       output/tables/T0_district_coverage.csv  clusters per district per year
# =============================================================================

source("R/config.R"); source("R/functions.R")
suppressPackageStartupMessages({
  library(sf); library(dplyr); library(tidyr); library(stringr); library(readr)
})
sf::sf_use_s2(FALSE)

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))

vars_wanted <- c("caseid", "v001", "v002", "v003", "v005", "v008", "v012", "v013",
                 "v021", "v022", "v023", "v024", "v025", "v106", "v190", "v213",
                 "v222", "b3_01", "b19_01", "v437", "v438", "v445")

flow <- list(); women_all <- list(); clusters_all <- list()

for (yr in YEARS) {
  msg("Year", yr)
  f_ir <- list.files(file.path(DIR_DHS, yr), pattern = "^GHIR.*\\.DTA$",
                     ignore.case = TRUE, full.names = TRUE)[1]
  f_ge <- list.files(file.path(DIR_DHS, yr), pattern = "^GHGE.*\\.shp$",
                     ignore.case = TRUE, full.names = TRUE)[1]
  if (is.na(f_ir) || is.na(f_ge)) stop("Missing IR or GE file for ", yr, ". Run 00_setup.R.")

  ir <- haven::read_dta(f_ir, col_select = dplyr::any_of(vars_wanted))
  names(ir) <- tolower(names(ir))
  n0 <- nrow(ir)

  d <- ir |>
    mutate(year    = yr,
           cluster = as_num(v001),
           wt      = as_num(v005) / 1e6,
           strata  = if ("v022" %in% names(ir)) as_num(v022) else as_num(v023),
           age     = as_num(v012),
           urban   = as.integer(as_num(v025) == 1),
           educ    = as_num(v106),
           wealth  = as_num(v190),
           pregnant = !is.na(as_num(v213)) & as_num(v213) == 1)
  d$recent_birth <- recent_birth_flag(ir)
  d$bmi <- clean_bmi(v445 = if ("v445" %in% names(ir)) ir$v445 else NULL,
                     v437 = if ("v437" %in% names(ir)) ir$v437 else NULL,
                     v438 = if ("v438" %in% names(ir)) ir$v438 else NULL)

  # Exclusion steps, in order (numbers feed the sample flowchart)
  s1 <- d |> filter(age >= 15, age <= 49)
  s2 <- s1 |> filter(!pregnant)
  s3 <- s2 |> filter(!recent_birth)
  s4 <- s3 |> filter(!is.na(bmi))

  # GPS
  ge <- sf::st_read(f_ge, quiet = TRUE)
  ge <- ge |>
    transmute(cluster = as.numeric(.data[[pick_col(ge, c("DHSCLUST", "dhsclust"))]]),
              lat = as.numeric(.data[[pick_col(ge, c("LATNUM"))]]),
              lon = as.numeric(.data[[pick_col(ge, c("LONGNUM"))]]),
              ur_gps = .data[[pick_col(ge, c("URBAN_RURA"))]]) |>
    sf::st_drop_geometry() |>
    filter(!(abs(lat) < 1e-6 & abs(lon) < 1e-6), !is.na(lat))   # (0,0) = missing GPS

  s5 <- s4 |> filter(cluster %in% ge$cluster)

  flow[[as.character(yr)]] <- tibble(
    year = yr, interviewed = n0, age_15_49 = nrow(s1), not_pregnant = nrow(s2),
    no_birth_last_2m = nrow(s3), valid_bmi = nrow(s4), with_gps = nrow(s5),
    clusters_with_gps = n_distinct(s5$cluster))

  pts <- sf::st_as_sf(ge, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  inside <- sf::st_join(pts, districts[, "district_id"], join = sf::st_within)
  inside <- inside[!duplicated(inside$cluster), ]
  outside <- is.na(inside$district_id)
  if (any(outside)) {
    # Displaced clusters near borders/coast can fall just outside every polygon
    inside$district_id[outside] <- districts$district_id[
      sf::st_nearest_feature(pts[outside, ], districts)]
  }
  inside$assigned_nearest <- outside
  inside$year <- yr
  clusters_all[[as.character(yr)]] <- inside

  women_all[[as.character(yr)]] <- s5 |>
    left_join(sf::st_drop_geometry(inside)[, c("cluster", "district_id", "assigned_nearest")],
              by = "cluster") |>
    select(year, cluster, district_id, assigned_nearest, wt, strata, age, urban,
           educ, wealth, bmi)
}

women <- bind_rows(women_all) |>
  mutate(agegrp   = age_group_from_age(age),
         owob     = as.integer(bmi >= BMI_CUTOFF_MAIN),
         obese    = as.integer(bmi >= BMI_CUTOFF_SENS),
         clust_id = as.integer(factor(paste(year, cluster))),
         strata_id = paste(year, strata, sep = "_")) |>
  left_join(sf::st_drop_geometry(districts)[, c("district_id", "district_name",
                                                 "region16", "region10")],
            by = "district_id")

clusters <- bind_rows(clusters_all)

# ---- Model input: cluster x age-group cells -----------------------------------
cells <- women |>
  group_by(year, clust_id, cluster, district_id, region10, urban, agegrp) |>
  summarise(n = n(), y_owob = sum(owob), y_obese = sum(obese), .groups = "drop")

# ---- Checks and tables ---------------------------------------------------------
sample_flow <- bind_rows(flow)
write_csv(sample_flow, file.path(DIR_TABLES, "T0_sample_flow.csv"))
print(sample_flow)

coverage <- clusters |>
  sf::st_drop_geometry() |>
  count(year, district_id, name = "n_clusters") |>
  complete(year = YEARS, district_id = districts$district_id, fill = list(n_clusters = 0))
cov_summary <- coverage |>
  group_by(year) |>
  summarise(districts = n(), with_0_clusters = sum(n_clusters == 0),
            median_clusters = median(n_clusters), max_clusters = max(n_clusters))
write_csv(coverage, file.path(DIR_TABLES, "T0_district_coverage.csv"))
write_csv(cov_summary, file.path(DIR_TABLES, "T0_district_coverage_summary.csv"))
print(cov_summary)

msg("Clusters assigned to nearest district (fell outside polygons):",
    sum(clusters$assigned_nearest))
msg("Women in analysis:", nrow(women), "| cells:", nrow(cells))

saveRDS(women, file.path(DIR_DERIVED, "women.rds"))
saveRDS(cells, file.path(DIR_DERIVED, "cells.rds"))
saveRDS(clusters, file.path(DIR_DERIVED, "clusters.rds"))
