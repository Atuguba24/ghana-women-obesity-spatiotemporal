# =============================================================================
# run_topic2.R - runs the Topic 2 (Chapter 5) robustness pipeline in order.
# Run Topic 1 first (source("run_all.R")): Topic 2 re-uses its data and outputs.
# Open the project folder in RStudio (or setwd() to it) and run:
#     source("run_topic2.R")
# The slow step is 14_t2_displacement.R when DISPLACE_REFIT = TRUE (one model
# fit per replicate). It saves each replicate as it goes, so it can be stopped
# and restarted. For a quick first pass set N_DISPLACE <- 5 in R/config_topic2.R.
# =============================================================================
scripts <- c("R/10_t2_prepare.R", "R/11_t2_weights_gistar.R", "R/12_t2_weights_bayes.R",
             "R/13_t2_multiplicity.R", "R/14_t2_displacement.R", "R/15_t2_areal_unit.R",
             "R/16_t2_synthesis_figures.R")
for (s in scripts) {
  cat("\n==================", s, "==================\n")
  source(s, echo = FALSE)
}
dir.create("output/topic2", showWarnings = FALSE, recursive = TRUE)
writeLines(capture.output(sessionInfo()), "output/topic2/sessionInfo.txt")
