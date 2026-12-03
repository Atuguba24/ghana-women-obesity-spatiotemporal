# =============================================================================
# config.R  -  every setting you might change lives here
# =============================================================================

PROJECT_DIR <- normalizePath(".", mustWork = TRUE)   # run scripts from the project folder

YEARS <- c(2003, 2008, 2014, 2022)

# Folders (created by 00_setup.R)
DIR_ZIPS     <- file.path("data", "raw", "dhs", "zips")   # put DHS bundle zips here
DIR_DHS      <- file.path("data", "raw", "dhs")           # data/raw/dhs/<year>/
DIR_BOUND    <- file.path("data", "raw", "boundaries")    # district shapefile goes here
DIR_DERIVED  <- file.path("data", "derived")
DIR_TABLES   <- file.path("output", "tables")
DIR_FIGS     <- file.path("output", "figures")
DIR_MODELS   <- file.path("output", "models")

# District boundaries -----------------------------------------------------------
# Preferred: HDX COD-AB from Ghana Statistical Service (gha_admbnda_gss_20210308_SHP.zip).
# Put the zip (or the unzipped files) in data/raw/boundaries/.
# The script looks for a polygon shapefile whose name contains "adm2" or "admin2"
# (HDX renamed the files in 2025-26: gha_admin_boundaries.shp.zip).
# If none is found it falls back to geoBoundaries (gbOpen GHA ADM2) via the internet.
ADM2_PATTERN <- "adm(in)?_?2.*\\.shp$"

# District urban shares used to combine urban and rural estimates.
# Default: built by 02b_urban_shares.R from WorldPop population grids, calibrated
# so each year's national urban share matches the survey's own urban share.
# To use census shares instead, point this to a CSV with columns
# district_code, urban_share (0-1) and optionally year.
# If the file is absent, 04 falls back to region-by-year survey shares.
URBAN_SHARE_CSV <- file.path("data", "derived", "district_urban_share_worldpop.csv")

# WorldPop 100 m population counts (UN-adjusted), one per survey year.
# 2022 uses 2020, the last year of the WorldPop Global 2000-2020 series.
DIR_WORLDPOP <- file.path("data", "raw", "worldpop")
WORLDPOP_YEAR <- c(`2003` = 2003, `2008` = 2008, `2014` = 2014, `2022` = 2020)
WORLDPOP_URL <- "https://data.worldpop.org/GIS/Population/Global_2000_2020/%d/GHA/gha_ppp_%d_UNadj.tif"
WORLDPOP_AGG_FACTOR <- 10   # 100 m -> ~1 km cells before thresholding

# Outcome -----------------------------------------------------------------------
BMI_CUTOFF_MAIN <- 25     # overweight/obesity
BMI_CUTOFF_SENS <- 30     # obesity (sensitivity analysis)

# Modelling ------------------------------------------------------------------------
N_POST_SAMPLES <- 1000    # posterior draws for district estimates (use 200 for a quick test)
INLA_THREADS   <- "4:1"   # change to match your computer's cores
INTERACTIONS   <- c("none", "I", "II", "III", "IV")   # Knorr-Held types to fit
SEED <- 20261202

# Priors (penalised complexity): P(SD > U) = alpha
PRIOR_BYM2_U   <- 1;   PRIOR_ALPHA <- 0.01   # district effect
PRIOR_PHI      <- c(0.5, 2 / 3)               # P(phi < 0.5) = 2/3
PRIOR_ST_U     <- 0.5                         # space-time interaction (tighter)
PRIOR_CLUST_U  <- 1                           # cluster effect
PRIOR_SENS_U   <- c(0.5, 2)                   # prior sensitivity for the district effect

# Model-selection rule (written before seeing results)
WAIC_MARGIN <- 4          # WAIC differences smaller than this are treated as ties
LCPO_TIE    <- 0.001      # LCPO differences smaller than this are treated as ties
MODEL_COMPLEXITY <- c(none = 0, I = 1, II = 2, III = 2, IV = 3)

# Hotspot rules -------------------------------------------------------------------
EXCEED_HI <- 0.8          # Bayesian hotspot if P(prevalence > national) >= 0.8
EXCEED_LO <- 0.2          # Bayesian coldspot if <= 0.2
GI_ALPHA  <- 0.05
PERSIST_MIN   <- 3        # persistent hotspot = hotspot in >= 3 of the 4 surveys
ABS_THRESHOLD <- 0.5      # supporting absolute measure: P(prevalence > 50%)
