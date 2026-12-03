# =============================================================================
# 10_t2_prepare.R   (Topic 2 / Chapter 5)
# Checks that the Topic 1 outputs exist and builds the shared inputs for the
# robustness analyses:
#   - district population by survey year (WorldPop, for population-weighted results)
#   - region polygons (16 and 10 regions) used as displacement constraints and
#     as alternative areal units
#   - the main (Topic 1) neighbour graph and the main district classification
# Outputs: data/derived/t2_district_population.csv, data/derived/t2_regions.rds,
#          output/topic2/tables/T2_00_inputs_check.csv
# =============================================================================

source("R/config.R"); source("R/config_topic2.R"); source("R/functions.R"); source("R/topic2_functions.R")
suppressPackageStartupMessages({ library(sf); library(dplyr); library(readr) })
sf::sf_use_s2(FALSE)

need <- c(file.path(DIR_DERIVED, c("districts.rds", "clusters.rds", "women.rds", "cells.rds",
                                   "model_data.rds", "district_nb.rds")),
          file.path(DIR_TABLES, c("district_year_estimates.csv", "district_persistence.csv",
                                  "direct_district.csv", "direct_cluster.csv", "age_standard.csv",
                                  "T2_prevalence_national.csv", "T2c_prevalence_national_age_std.csv")),
          file.path(DIR_MODELS, c("best_model.txt")), URBAN_SHARE_CSV)
chk <- data.frame(file = need, exists = file.exists(need))
write_csv(chk, file.path(DIR_T2_TABLES, "T2_00_inputs_check.csv"))
print(chk)
if (!all(chk$exists)) stop("Some Topic 1 outputs are missing. Run run_all.R (Topic 1) first.")

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
best <- readLines(file.path(DIR_MODELS, "best_model.txt"))[1]
msg("Topic 1 selected model:", best, "| districts:", nrow(districts))

# ---- District population per survey year -------------------------------------------
pop <- district_population(districts)
write_csv(pop, file.path(DIR_DERIVED, "t2_district_population.csv"))
msg("District population written; national totals:",
    paste(YEARS, round(tapply(pop$pop, pop$year, sum) / 1e6, 1), collapse = ", "), "million")

# ---- Region polygons -------------------------------------------------------------------
regions <- lapply(REGION_LEVELS, function(lv) {
  r <- districts |> group_by(region = .data[[lv]]) |> summarise(.groups = "drop") |>
    sf::st_make_valid() |> arrange(region) |> mutate(region_id = row_number())
  r
})
names(regions) <- REGION_LEVELS
saveRDS(regions, file.path(DIR_DERIVED, "t2_regions.rds"))
msg("Regions:", paste(sapply(regions, nrow), collapse = " and "))
