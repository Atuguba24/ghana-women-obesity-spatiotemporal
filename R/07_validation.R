# =============================================================================
# 07_validation.R
# Checks that the selected model reproduces the design-based estimates.
#   1. Fitted cell probabilities are attached to each woman; their
#      survey-weighted mean by region x year is compared with the direct
#      survey-weighted prevalence (T9 + F9). Large gaps = model misfit.
#   2. PIT histogram from leave-one-out CPO (F10): roughly flat = good
#      calibration.
#   3. Sensitivity: district estimates from the obesity model and the
#      no-urban model are summarised and correlated with the main model (T10).
# =============================================================================

source("R/config.R"); source("R/functions.R")
suppressPackageStartupMessages({ library(INLA); library(dplyr); library(readr); library(ggplot2) })

md    <- readRDS(file.path(DIR_DERIVED, "model_data.rds"))
women <- readRDS(file.path(DIR_DERIVED, "women.rds"))
best  <- readLines(file.path(DIR_MODELS, "best_model.txt"))[1]
fit   <- readRDS(file.path(DIR_MODELS, paste0("fit_", best, ".rds")))
t3    <- read_csv(file.path(DIR_TABLES, "T3_prevalence_region10.csv"), show_col_types = FALSE)

# 1. Weighted mean of fitted probabilities vs direct estimates ------------------------
md$p_fit <- fit$summary.fitted.values$mean[seq_len(nrow(md))]
w2 <- women |> left_join(md |> select(clust_id, agegrp, p_fit), by = c("clust_id", "agegrp"))
stopifnot(!anyNA(w2$p_fit))
comp <- w2 |>
  group_by(year, region10) |>
  summarise(model = 100 * sum(wt * p_fit) / sum(wt), .groups = "drop") |>
  left_join(t3 |> select(year, region10, direct = prev, lower, upper), by = c("year", "region10")) |>
  mutate(diff = model - direct, inside_ci = model >= lower & model <= upper)
write_csv(comp, file.path(DIR_TABLES, "T9_validation_region.csv"))
msg("Mean absolute difference (pp):", round(mean(abs(comp$diff), na.rm = TRUE), 2),
    "| correlation:", round(cor(comp$model, comp$direct, use = "complete.obs"), 3),
    "| inside direct 95% CI:", sum(comp$inside_ci, na.rm = TRUE), "of", sum(!is.na(comp$inside_ci)))

p9 <- ggplot(comp, aes(direct, model, colour = factor(year))) +
  geom_abline(linetype = 2) +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0, alpha = 0.5, orientation = "y") +
  geom_point(size = 2) + coord_equal() +
  labs(x = "Direct survey-weighted prevalence (%)", y = "Model-based prevalence (%)",
       colour = "Survey", title = "Model vs design-based estimates, 10 regions x 4 surveys") +
  theme_minimal(base_size = 10)
ggsave(file.path(DIR_FIGS, "F9_validation_scatter.png"), p9, width = 6, height = 6, dpi = 300, bg = "white")

# 2. PIT ---------------------------------------------------------------------------------
pit <- fit$cpo$pit
png(file.path(DIR_FIGS, "F10_PIT_histogram.png"), width = 1600, height = 1200, res = 250)
hist(pit, breaks = 20, main = paste("PIT, model", best), xlab = "PIT", col = "grey80")
dev.off()

# 3. Sensitivity models ----------------------------------------------------------------
sens <- list(obesity = "fit_sens_obesity.rds", no_urban = "fit_sens_nourban.rds")
S <- length(unique(readRDS(file.path(DIR_DERIVED, "districts.rds"))$district_id))
u_main <- fit$summary.random$s$mean[seq_len(S)]
fx <- lapply(names(sens), function(k) {
  f <- readRDS(file.path(DIR_MODELS, sens[[k]]))
  data.frame(model = k, WAIC = f$waic$waic, DIC = f$dic$dic,
             phi = f$summary.hyperpar["Phi for s", "mean"],
             # agreement of district effects with the main model
             cor_district_effects = cor(u_main, f$summary.random$s$mean[seq_len(S)]))
})
write_csv(bind_rows(fx), file.path(DIR_TABLES, "T10_sensitivity_models.csv"))
print(bind_rows(fx))
