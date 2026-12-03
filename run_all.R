# =============================================================================
# run_all.R - runs the whole Topic 1 pipeline in order.
# Open the project folder in RStudio (or setwd() to it) and run:
#     source("run_all.R")
# =============================================================================
scripts <- c("R/00_setup.R", "R/01_prepare_data.R", "R/02_direct_estimates.R",
             "R/02b_urban_shares.R", "R/03_fit_models.R", "R/04_posterior_estimates.R",
             "R/05_maps_figures.R", "R/06_hotspots_gistar.R", "R/07_validation.R",
             "R/08_robustness_checks.R")
for (s in scripts) {
  cat("\n==================", s, "==================\n")
  source(s, echo = FALSE)
}
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
