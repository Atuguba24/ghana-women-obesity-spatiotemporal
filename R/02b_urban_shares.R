# =============================================================================
# 02b_urban_shares.R
# District urban shares for each survey year, used to combine the urban and
# rural predictions into one district prevalence (04_posterior_estimates.R).
#
# Method (density-threshold calibration):
#   1. WorldPop population counts for the survey year (100 m, UN-adjusted;
#      2020 is used for the 2022 survey, the last year in the series),
#      summed to ~1 km cells.
#   2. Cells are ranked by population; the densest cells are labelled urban
#      until the urban share of Ghana's population equals the survey's own
#      weighted national urban share of women for that year. This keeps the
#      urban definition consistent with the one DHS used for that survey
#      (the urban/rural classes of its census sampling frame).
#   3. Each district's urban share = urban population / total population
#      inside the district (area-weighted with exactextractr).
# Total population is used as a proxy for women aged 15-49.
#
# Inputs : data/raw/worldpop/gha_ppp_<year>_UNadj.tif (downloaded if absent,
#          ~105 MB each), data/derived/women.rds, data/derived/districts.rds
# Outputs: data/derived/district_urban_share_worldpop.csv (district_code, year,
#          urban_share), output/tables/T0b_urban_calibration.csv
# =============================================================================

source("R/config.R"); source("R/functions.R")
for (p in c("terra", "exactextractr")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(terra); library(sf); library(dplyr); library(readr) })
sf::sf_use_s2(FALSE)
dir.create(DIR_WORLDPOP, recursive = TRUE, showWarnings = FALSE)
options(timeout = max(1800, getOption("timeout")))

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
women <- readRDS(file.path(DIR_DERIVED, "women.rds"))

target <- women |> group_by(year) |>
  summarise(target_urban = sum(wt * urban) / sum(wt))

out <- list(); calib <- list()
for (yr in YEARS) {
  wy <- WORLDPOP_YEAR[[as.character(yr)]]
  f <- file.path(DIR_WORLDPOP, sprintf("gha_ppp_%d_UNadj.tif", wy))
  if (!file.exists(f)) {
    url <- sprintf(WORLDPOP_URL, wy, wy)
    msg("Downloading", url)
    utils::download.file(url, f, mode = "wb")
  }
  r <- terra::rast(f)
  r <- terra::aggregate(r, fact = WORLDPOP_AGG_FACTOR, fun = "sum", na.rm = TRUE)
  r <- terra::mask(terra::crop(r, terra::vect(districts)), terra::vect(districts))

  v <- terra::values(r, mat = FALSE); v <- v[!is.na(v) & v > 0]
  tgt <- target$target_urban[target$year == yr]
  vs <- sort(v, decreasing = TRUE)
  cum <- cumsum(vs) / sum(vs)
  thr <- vs[which(cum >= tgt)[1]]
  urb <- r >= thr
  urb_pop <- r * urb

  tot <- exactextractr::exact_extract(r, districts, "sum", progress = FALSE)
  upop <- exactextractr::exact_extract(urb_pop, districts, "sum", progress = FALSE)
  share <- ifelse(tot > 0, upop / tot, NA_real_)

  achieved <- sum(upop, na.rm = TRUE) / sum(tot, na.rm = TRUE)
  calib[[as.character(yr)]] <- tibble(
    survey_year = yr, worldpop_year = wy, target_urban_share = round(tgt, 3),
    achieved_urban_share = round(achieved, 3),
    threshold_people_per_km2_cell = round(thr),
    districts_fully_rural = sum(share == 0, na.rm = TRUE),
    districts_fully_urban = sum(share >= 0.999, na.rm = TRUE))
  out[[as.character(yr)]] <- tibble(district_code = districts$district_code,
                                    region10 = districts$region10,
                                    year = yr, urban_share = share)
}

us <- bind_rows(out) |>
  group_by(region10, year) |>   # any district without population: regional mean
  mutate(urban_share = ifelse(is.na(urban_share), mean(urban_share, na.rm = TRUE), urban_share)) |>
  ungroup() |> select(district_code, year, urban_share)

write_csv(us, URBAN_SHARE_CSV)
write_csv(bind_rows(calib), file.path(DIR_TABLES, "T0b_urban_calibration.csv"))
print(bind_rows(calib))
msg("District urban shares written to", URBAN_SHARE_CSV)
