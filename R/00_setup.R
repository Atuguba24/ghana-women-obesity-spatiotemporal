# =============================================================================
# 00_setup.R
# 1. Installs/loads packages (including R-INLA)
# 2. Creates the folder structure
# 3. Unzips the DHS downloads and copies only the Women's Recode (IR, Stata)
#    and GPS (GE shapefile) into data/raw/dhs/<year>/
# 4. Prepares the district boundary file -> data/derived/districts.rds
#
# Run from the project folder:  source("R/00_setup.R")
# =============================================================================

source("R/config.R")
source("R/functions.R")

# ---- 1. Packages -----------------------------------------------------------------
cran_pkgs <- c("sf", "spdep", "haven", "dplyr", "tidyr", "purrr", "stringr",
               "readr", "survey", "Matrix", "ggplot2", "patchwork", "scales",
               "jsonlite", "terra", "exactextractr", "ggrepel")
missing <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)

if (!requireNamespace("INLA", quietly = TRUE)) {
  # Official R-INLA repository (not on CRAN)
  tryCatch(
    install.packages("INLA",
                     repos = c(getOption("repos"),
                               INLA = "https://inla.r-inla-download.org/R/stable"),
                     dep = TRUE),
    error = function(e) warning("INLA could not be installed: ", conditionMessage(e),
                                "\nSee https://www.r-inla.org/download-install"))
}
suppressPackageStartupMessages({
  library(sf); library(dplyr); library(stringr)
})
sf::sf_use_s2(FALSE)

# ---- 2. Folders --------------------------------------------------------------------
for (d in c(DIR_ZIPS, DIR_BOUND, DIR_DERIVED, DIR_TABLES, DIR_FIGS, DIR_MODELS, DIR_WORLDPOP,
            file.path(DIR_DHS, YEARS))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ---- 3. Unzip DHS downloads ------------------------------------------------------------
# Accepts either
#   (a) one bundle zip per survey, named like GH_2003_DHS_<date>_<id>.zip, or
#   (b) individual dataset zips (e.g. GHIR5ADT.ZIP, GHGE5AFL.ZIP).
# For (b) the year is taken from the known Ghana file codes below. CHECK the
# printed table at the end: each year must show 1 IR file and 1 GE .shp.
known_codes <- c(  # file-code letters -> survey year (Ghana)
  "IR4B" = 2003, "GE4B" = 2003,
  "IR5A" = 2008, "GE5A" = 2008,
  "IR72" = 2014, "IR71" = 2014, "GE71" = 2014, "GE72" = 2014,
  "IR8C" = 2022, "IR8A" = 2022, "IR8B" = 2022, "GE8A" = 2022, "GE8B" = 2022
)

unzip_recursive <- function(zipfile, exdir) {
  utils::unzip(zipfile, exdir = exdir)
  repeat {
    inner <- list.files(exdir, pattern = "\\.zip$", ignore.case = TRUE,
                        recursive = TRUE, full.names = TRUE)
    done_flag <- file.path(exdir, ".unzipped")
    done <- if (file.exists(done_flag)) readLines(done_flag) else character()
    todo <- setdiff(inner, done)
    if (!length(todo)) break
    for (z in todo) {
      utils::unzip(z, exdir = file.path(dirname(z), tools::file_path_sans_ext(basename(z))))
      cat(paste0(z, "\n"), file = done_flag, append = TRUE)
    }
  }
}

year_from_name <- function(f) {
  y <- str_match(basename(f), "GH_(\\d{4})")[, 2]
  if (!is.na(y)) return(as.integer(y))
  code <- toupper(str_match(basename(f), "^GH(IR|GE)(\\w\\w)")[, 2:3])
  key <- paste0(code[1], code[2])
  if (key %in% names(known_codes)) return(as.integer(known_codes[[key]]))
  NA_integer_
}

zips <- list.files(DIR_ZIPS, pattern = "\\.zip$", ignore.case = TRUE, full.names = TRUE)
msg("Found", length(zips), "zip file(s) in", DIR_ZIPS)

for (z in zips) {
  tmp <- file.path(tempdir(), tools::file_path_sans_ext(basename(z)))
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  unzip_recursive(z, tmp)
  files <- list.files(tmp, recursive = TRUE, full.names = TRUE)
  ir <- files[grepl("^GHIR.*\\.DTA$", basename(files), ignore.case = TRUE)]
  ge <- files[grepl("^GHGE.*\\.(shp|shx|dbf|prj|cpg)$", basename(files), ignore.case = TRUE)]
  for (f in c(ir, ge)) {
    yr <- year_from_name(z)
    if (is.na(yr)) yr <- year_from_name(f)
    if (is.na(yr) || !(yr %in% YEARS)) {
      msg("  skipped (year not recognised or not in YEARS):", basename(f)); next
    }
    file.copy(f, file.path(DIR_DHS, yr, basename(f)), overwrite = TRUE)
  }
}

check <- do.call(rbind, lapply(YEARS, function(y) {
  f <- list.files(file.path(DIR_DHS, y))
  data.frame(year = y,
             IR_dta = sum(grepl("^GHIR.*\\.DTA$", f, ignore.case = TRUE)),
             GE_shp = sum(grepl("^GHGE.*\\.shp$", f, ignore.case = TRUE)),
             files = paste(f, collapse = ", "))
}))
print(check[, 1:3])
if (any(check$IR_dta != 1 | check$GE_shp != 1)) {
  warning("Each year needs exactly 1 IR .DTA and 1 GE .shp. Fix before running 01_prepare_data.R")
}

# ---- 4. District boundaries ---------------------------------------------------------------
bzips <- list.files(DIR_BOUND, pattern = "\\.zip$", ignore.case = TRUE, full.names = TRUE)
for (z in bzips) utils::unzip(z, exdir = DIR_BOUND)
shp_files <- list.files(DIR_BOUND, pattern = ADM2_PATTERN, ignore.case = TRUE,
                        recursive = TRUE, full.names = TRUE)

# Keep only polygon layers (HDX zips also contain boundary lines and points)
is_polygon_file <- function(f) {
  g <- tryCatch(sf::st_geometry_type(sf::st_read(f, quiet = TRUE), by_geometry = FALSE),
                error = function(e) NA)
  isTRUE(as.character(g) %in% c("POLYGON", "MULTIPOLYGON"))
}
shp_files <- shp_files[vapply(shp_files, is_polygon_file, logical(1))]

if (length(shp_files) >= 1) {
  msg("Using district file:", shp_files[1])
  adm2 <- sf::st_read(shp_files[1], quiet = TRUE)
  source_note <- paste("COD-AB / local file:", basename(shp_files[1]))
} else {
  msg("No adm2 shapefile in", DIR_BOUND, "- downloading geoBoundaries gbOpen GHA ADM2")
  meta <- jsonlite::fromJSON("https://www.geoboundaries.org/api/current/gbOpen/GHA/ADM2/")
  dest <- file.path(DIR_BOUND, "geoBoundaries-GHA-ADM2.geojson")
  utils::download.file(meta$gjDownloadURL, dest, mode = "wb")
  adm2 <- sf::st_read(dest, quiet = TRUE)
  source_note <- paste("geoBoundaries gbOpen GHA ADM2, boundary year",
                       meta$boundaryYearRepresented %||% "unknown")
}

name_col <- pick_col(adm2, c("ADM2_EN", "ADM2_NAME", "shapeName", "NAME_2", "district", "adm2_name"))
code_col <- pick_col(adm2, c("ADM2_PCODE", "shapeID", "GID_2", "ADM2_CODE"), required = FALSE)
reg_col  <- pick_col(adm2, c("ADM1_EN", "ADM1_NAME", "NAME_1", "region", "adm1_name"), required = FALSE)

districts <- adm2 |>
  sf::st_make_valid() |>
  sf::st_transform(4326) |>
  mutate(district_name = .data[[name_col]],
         district_code = if (!is.na(code_col)) as.character(.data[[code_col]]) else district_name,
         region16 = if (!is.na(reg_col)) .data[[reg_col]] else NA_character_)

# geoBoundaries ADM2 has no region column: attach it from ADM1 if needed
if (all(is.na(districts$region16))) {
  msg("No region column in district file; attaching regions from geoBoundaries ADM1")
  meta1 <- jsonlite::fromJSON("https://www.geoboundaries.org/api/current/gbOpen/GHA/ADM1/")
  dest1 <- file.path(DIR_BOUND, "geoBoundaries-GHA-ADM1.geojson")
  utils::download.file(meta1$gjDownloadURL, dest1, mode = "wb")
  adm1 <- sf::st_read(dest1, quiet = TRUE) |> sf::st_make_valid() |> sf::st_transform(4326)
  pts <- sf::st_point_on_surface(sf::st_geometry(districts))
  idx <- sf::st_nearest_feature(pts, adm1)
  districts$region16 <- adm1$shapeName[idx]
}

districts <- districts |>
  mutate(region10 = region16_to_region10(region16)) |>
  arrange(region16, district_name) |>
  mutate(district_id = dplyr::row_number()) |>
  select(district_id, district_code, district_name, region16, region10)

msg("Districts:", nrow(districts), "| regions (16):", dplyr::n_distinct(districts$region16),
    "| unmapped to 10 regions:", sum(is.na(districts$region10)))
if (any(is.na(districts$region10))) {
  print(unique(sf::st_drop_geometry(districts)$region16[is.na(districts$region10)]))
  warning("Edit region16_to_region10() in functions.R so every region maps.")
}
attr(districts, "source_note") <- source_note
saveRDS(districts, file.path(DIR_DERIVED, "districts.rds"))
msg("Saved", file.path(DIR_DERIVED, "districts.rds"))
