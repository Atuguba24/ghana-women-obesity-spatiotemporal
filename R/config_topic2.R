# =============================================================================
# config_topic2.R  -  settings for Topic 2 (Chapter 5: robustness of hotspots)
# Sourced after config.R by every Topic 2 script (10_ ... 16_).
# Topic 2 re-uses the data, models and outputs of Topic 1; run run_all.R first.
# =============================================================================

DIR_T2        <- file.path("output", "topic2")
DIR_T2_TABLES <- file.path(DIR_T2, "tables")
DIR_T2_FIGS   <- file.path(DIR_T2, "figures")
DIR_T2_MODELS <- file.path(DIR_T2, "models")
DIR_T2_DISP   <- file.path(DIR_T2, "displacement")   # one file per replicate (resumable)
for (d in c(DIR_T2_TABLES, DIR_T2_FIGS, DIR_T2_MODELS, DIR_T2_DISP)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

SEED_T2   <- 20261203
CRS_METRIC <- 32630            # UTM zone 30N (metres), used for distances in Ghana

# ---- A. Spatial weights --------------------------------------------------------
# Gi* neighbourhood schemes compared with the Topic 1 scheme (queen contiguity).
# Every scheme includes the area itself (Gi*, not Gi) and uses binary weights,
# except "inverse distance".
KNN_K          <- c(4, 6, 8)   # k-nearest neighbours (made symmetric)
DIST_BAND_MULT <- 1            # distance band = this x the largest nearest-neighbour distance
IDW_BAND_MULT  <- 2            # inverse-distance weights within this x the same distance
# Alternative neighbourhood graphs for refitting the Bayesian model (ICAR part)
BAYES_GRAPHS   <- c("rook", "knn6")

# ---- B. Multiple testing / decision rules --------------------------------------
GI_CORRECTIONS <- c("none", "BH", "BY", "holm", "bonferroni")   # p.adjust methods
GI_NSIM        <- 19999        # FINAL value (test was 99) conditional permutations for permutation p-values
# Bayesian exceedance cut-offs (hot >= hi, cold <= lo); main rule is 0.8 / 0.2
BAYES_CUTOFFS  <- list(c(0.70, 0.30), c(0.80, 0.20), c(0.90, 0.10), c(0.95, 0.05))
BAYES_FDR      <- c(0.05, 0.10)  # Bayesian false discovery rate targets for hotspot lists

# ---- C. GPS displacement ---------------------------------------------------------
N_DISPLACE      <- 20          # FINAL value (test was 3) Monte Carlo replicates (50 for the final run if time allows)
DISPLACE_REFIT  <- TRUE        # refit the Bayesian model in each replicate (slow: minutes each)
N_POST_DISPLACE <- 500         # FINAL value (test was 100) posterior draws per replicate refit
DISP_MAX_URBAN  <- 2000        # metres
DISP_MAX_RURAL  <- 5000
DISP_MAX_RURAL_1PCT <- 10000   # 1% of rural clusters
DISP_MAX_TRIES  <- 100         # redraws allowed to stay inside the constraining region
# DHS constrains displacement within the region used for stratification:
# 10 regions in 2003, 2008 and 2014; 16 regions in 2022.
DISP_CONSTRAINT <- c(`2003` = "region10", `2008` = "region10", `2014` = "region10", `2022` = "region16")

# ---- D. Areal unit ------------------------------------------------------------------
CLUSTER_KNN   <- 8             # neighbours for cluster-level Gi*
REGION_LEVELS <- c("region16", "region10")

# ---- Synthesis ------------------------------------------------------------------------
ROBUST_SHARE  <- 0.8           # "robust hotspot": hot in the main model and in >= 80% of variants
