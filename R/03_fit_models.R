# =============================================================================
# 03_fit_models.R
# Bayesian spatiotemporal models fitted with R-INLA.
#
# Data: one row per cluster x age group x survey (binomial counts).
# Linear predictor for cell i in cluster c, district s, survey t, age group a:
#
#   logit(p_i) = b0 + beta_t (survey year, fixed) + alpha_a (age group)
#                + gamma * urban_c            (urban/rural = DHS stratification)
#                + u_s                        (district: BYM2, structured + unstructured)
#                + delta_st                   (space-time interaction, Knorr-Held I-IV)
#                + e_c                        (cluster iid: overdispersion/design)
#
# Models fitted: no interaction, and Knorr-Held types I, II, III, IV.
# Model selection follows a rule fixed in advance (see select_model() below and
# README section 6); the chosen model and the runner-up are written to
# output/models/best_model.txt and runner_up.txt, with a plain-language log.
# Sensitivity fits with the selected structure:
#   (a) obesity (BMI >= 30) as the outcome
#   (b) no urban/rural term
#   (c) prior sensitivity: district-effect PC prior P(SD > U) = 0.01, U = 0.5 and 2
#
# Outputs: output/models/fit_<name>.rds, T4_model_comparison.csv,
#          T5_fixed_effects_OR.csv, T6_hyperparameters.csv, best_model.txt,
#          runner_up.txt, model_selection_log.txt
# Runtime: minutes per model on a laptop; type IV is the slowest.
# =============================================================================

source("R/config.R"); source("R/functions.R")
suppressPackageStartupMessages({ library(INLA); library(dplyr); library(readr) })
INLA::inla.setOption(num.threads = INLA_THREADS)

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
cells     <- readRDS(file.path(DIR_DERIVED, "cells.rds"))

S <- nrow(districts); T <- length(YEARS)

# ---- Spatial graph and structure matrices -----------------------------------------
nb <- make_nb_connected(districts)
W  <- nb_to_adjacency(nb)
saveRDS(nb, file.path(DIR_DERIVED, "district_nb.rds"))
Rs <- scale_structure(icar_structure(W))   # scaled ICAR (space)
Rt <- scale_structure(rw1_structure(T))    # scaled RW1 (time)

KH <- lapply(c(II = "II", III = "III", IV = "IV"), knorr_held, Rs = Rs, Rt = Rt)

# ---- Model data ------------------------------------------------------------------------
age_levels <- levels(cells$agegrp)
md <- cells |>
  mutate(s = district_id,
         t = match(year, YEARS),
         st = (t - 1) * S + s,
         clust = clust_id,
         y2008 = as.integer(year == 2008),
         y2014 = as.integer(year == 2014),
         y2022 = as.integer(year == 2022))
for (k in 2:length(age_levels)) md[[paste0("a", k)]] <- as.integer(md$agegrp == age_levels[k])
age_terms <- paste0("a", 2:length(age_levels))
saveRDS(md, file.path(DIR_DERIVED, "model_data.rds"))

# ---- Priors (penalised complexity) -------------------------------------------------------
make_hyper_bym2 <- function(U = PRIOR_BYM2_U) {
  list(prec = list(prior = "pc.prec", param = c(U, PRIOR_ALPHA)),
       phi  = list(prior = "pc", param = PRIOR_PHI))
}
hyper_bym2  <- make_hyper_bym2()
hyper_clust <- list(prec = list(prior = "pc.prec", param = c(PRIOR_CLUST_U, PRIOR_ALPHA)))
hyper_st    <- list(prec = list(prior = "pc.prec", param = c(PRIOR_ST_U, PRIOR_ALPHA)))

# ---- Formula builder -------------------------------------------------------------------------
make_formula <- function(interaction = "none", outcome = "y_owob", urban = TRUE) {
  fx <- c("y2008", "y2014", "y2022", age_terms, if (urban) "urban")
  f <- paste(outcome, "~ 1 +", paste(fx, collapse = " + "),
             "+ f(s, model = 'bym2', graph = W, scale.model = TRUE, constr = TRUE, hyper = hyper_bym2)",
             "+ f(clust, model = 'iid', hyper = hyper_clust)")
  if (interaction == "I") {
    f <- paste(f, "+ f(st, model = 'iid', hyper = hyper_st)")
  } else if (interaction %in% c("II", "III", "IV")) {
    f <- paste0(f, " + f(st, model = 'generic0', Cmatrix = KH[['", interaction, "']]$R,",
                " rankdef = KH[['", interaction, "']]$rankdef, constr = FALSE,",
                " extraconstr = list(A = KH[['", interaction, "']]$A,",
                " e = rep(0, nrow(KH[['", interaction, "']]$A))), hyper = hyper_st)")
  }
  as.formula(f, env = globalenv())
}

fit_one <- function(interaction = "none", outcome = "y_owob", urban = TRUE,
                    bym2_U = PRIOR_BYM2_U) {
  msg("Fitting:", interaction, "| outcome:", outcome, "| urban term:", urban,
      "| district prior U:", bym2_U)
  hyper_bym2 <<- make_hyper_bym2(bym2_U)   # formula reads it from the global env
  on.exit(hyper_bym2 <<- make_hyper_bym2())
  INLA::inla(make_formula(interaction, outcome, urban),
             family = "binomial", Ntrials = md$n, data = md,
             control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
             control.predictor = list(compute = TRUE, link = 1),
             control.fixed = list(prec.intercept = 0.001, prec = 0.001),
             verbose = FALSE)
}

# ---- Main models -------------------------------------------------------------------------------
fits <- list()
for (k in INTERACTIONS) {
  fits[[k]] <- fit_one(k)
  saveRDS(fits[[k]], file.path(DIR_MODELS, paste0("fit_", k, ".rds")))
}

compare <- bind_rows(lapply(names(fits), function(k) {
  f <- fits[[k]]
  data.frame(model = ifelse(k == "none", "No interaction", paste("Type", k)),
             key = k,
             DIC = round(f$dic$dic, 1), pD = round(f$dic$p.eff, 1),
             WAIC = round(f$waic$waic, 1),
             LCPO = round(-mean(log(f$cpo$cpo), na.rm = TRUE), 4),
             cpo_failures = sum(f$cpo$failure > 0, na.rm = TRUE))
})) |> arrange(WAIC)
write_csv(compare, file.path(DIR_TABLES, "T4_model_comparison.csv"))
print(compare)

# ---- Pre-specified selection rule --------------------------------------------------------
# 1. An interaction model is preferred over "none" only if its WAIC is at least
#    WAIC_MARGIN lower. Otherwise: no interaction (stable geographic pattern).
# 2. Among interaction models, candidates = WAIC within WAIC_MARGIN of the lowest.
#    Pick the lowest LCPO; if LCPO ties (< LCPO_TIE apart), pick the simplest
#    (I < II = III < IV).
# 3. Sanity check: report the interaction SD; flag if its 97.5% limit is < 0.1.
# 4. Runner-up = the next model under the same ranking (used in 08 robustness).
rank_models <- function(cmp) {
  cmp <- cmp |> mutate(complexity = MODEL_COMPLEXITY[key])
  int <- cmp |> filter(key != "none")
  none <- cmp |> filter(key == "none")
  log <- character()
  best_int_waic <- min(int$WAIC)
  if (nrow(none) == 1 && (none$WAIC - best_int_waic) < WAIC_MARGIN) {
    log <- c(log, sprintf("Step 1: best interaction WAIC (%.1f) is not >= %g lower than no-interaction WAIC (%.1f): choose no interaction.",
                          best_int_waic, WAIC_MARGIN, none$WAIC))
    ord_int <- int |> arrange(WAIC, complexity)
    return(list(order = c("none", ord_int$key), log = log))
  }
  log <- c(log, sprintf("Step 1: interaction improves WAIC by >= %g (best %.1f vs none %.1f).",
                        WAIC_MARGIN, best_int_waic, none$WAIC))
  cand <- int |> filter(WAIC <= best_int_waic + WAIC_MARGIN)
  log <- c(log, paste("Step 2: candidates within", WAIC_MARGIN, "WAIC points:",
                      paste(cand$model, collapse = ", ")))
  cand <- cand |>
    mutate(lcpo_group = cumsum(c(TRUE, diff(sort(LCPO)) > LCPO_TIE))[rank(LCPO, ties.method = "first")]) |>
    arrange(lcpo_group, complexity, WAIC)
  rest <- int |> filter(!key %in% cand$key) |> arrange(WAIC, complexity)
  ord <- c(cand$key, rest$key, if (nrow(none)) "none")
  log <- c(log, paste("Step 2 result (LCPO, then simplicity):", paste(ord, collapse = " > ")))
  list(order = ord, log = log)
}
rk <- rank_models(compare)
best <- rk$order[1]; runner_up <- rk$order[2]
sel_log <- c(rk$log, paste("Chosen:", best, "| Runner-up:", runner_up))
if (best != "none") {
  st_sd <- INLA::inla.zmarginal(INLA::inla.tmarginal(function(x) 1 / sqrt(x),
             fits[[best]]$marginals.hyperpar[["Precision for st"]]), silent = TRUE)
  sel_log <- c(sel_log, sprintf("Step 3: interaction SD = %.3f (95%% CrI %.3f-%.3f)%s",
               st_sd$mean, st_sd$quant0.025, st_sd$quant0.975,
               ifelse(st_sd$quant0.975 < 0.1, "  -> FLAG: interaction negligible; discuss with supervisors", "")))
}
writeLines(best, file.path(DIR_MODELS, "best_model.txt"))
writeLines(runner_up, file.path(DIR_MODELS, "runner_up.txt"))
writeLines(sel_log, file.path(DIR_MODELS, "model_selection_log.txt"))
cat(sel_log, sep = "\n")

# ---- Tables for the selected model -----------------------------------------------------------
fb <- fits[[best]]
or_tab <- fb$summary.fixed |>
  tibble::rownames_to_column("term") |>
  transmute(term,
            OR = round(exp(mean), 2),
            lower = round(exp(`0.025quant`), 2),
            upper = round(exp(`0.975quant`), 2))
or_tab$term <- dplyr::recode(or_tab$term,
  !!!setNames(paste("Age", age_levels[-1], "vs", age_levels[1]), age_terms),
  y2008 = "Survey 2008 vs 2003", y2014 = "Survey 2014 vs 2003",
  y2022 = "Survey 2022 vs 2003", urban = "Urban vs rural")
write_csv(or_tab, file.path(DIR_TABLES, "T5_fixed_effects_OR.csv"))

# Precisions are reported as standard deviations (transformed marginals)
hyp_sd <- bind_rows(lapply(names(fb$marginals.hyperpar), function(p) {
  m <- fb$marginals.hyperpar[[p]]
  if (grepl("^Precision", p)) {
    m <- INLA::inla.tmarginal(function(x) 1 / sqrt(x), m)
    p <- sub("^Precision", "SD", p)
  }
  z <- INLA::inla.zmarginal(m, silent = TRUE)
  data.frame(parameter = p, mean = z$mean, lower = z$quant0.025,
             median = z$quant0.5, upper = z$quant0.975)
}))
write_csv(hyp_sd, file.path(DIR_TABLES, "T6_hyperparameters.csv"))
print(hyp_sd)   # 'Phi for s' = share of district variance that is spatially structured

# ---- Sensitivity fits ------------------------------------------------------------------------------
fit_obese   <- fit_one(best, outcome = "y_obese")
saveRDS(fit_obese, file.path(DIR_MODELS, "fit_sens_obesity.rds"))
fit_nourban <- fit_one(best, urban = FALSE)
saveRDS(fit_nourban, file.path(DIR_MODELS, "fit_sens_nourban.rds"))
for (U in PRIOR_SENS_U) {
  f <- fit_one(best, bym2_U = U)
  saveRDS(f, file.path(DIR_MODELS, paste0("fit_sens_prior_U", U, ".rds")))
}
msg("All models saved in", DIR_MODELS)
