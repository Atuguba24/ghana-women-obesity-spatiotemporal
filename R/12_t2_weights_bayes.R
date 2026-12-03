# =============================================================================
# 12_t2_weights_bayes.R   (Topic 2 / Chapter 5, part A2)
# Does the Bayesian classification depend on the neighbourhood graph?
# The selected Topic 1 model is refitted with the ICAR (and Knorr-Held) structure
# built on alternative graphs:
#   rook contiguity (connected), and symmetric 6-nearest neighbours
# and its district estimates and hotspot classes are compared with the main
# (queen) model. Same data, priors, urban shares and age standard as Topic 1.
# Outputs: models/fit_graph_<g>.rds, T2_A2_bayes_graph_estimates.csv,
#          T2_A2_bayes_graph_agreement.csv, T2_A2_bayes_graph_persistence.csv
# Runtime: one model fit per graph (minutes each).
# =============================================================================

source("R/config.R"); source("R/config_topic2.R"); source("R/functions.R"); source("R/topic2_functions.R")
suppressPackageStartupMessages({ library(INLA); library(sf); library(dplyr); library(readr) })
sf::sf_use_s2(FALSE)
INLA::inla.setOption(num.threads = INLA_THREADS)

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
md   <- readRDS(file.path(DIR_DERIVED, "model_data.rds"))
best <- readLines(file.path(DIR_MODELS, "best_model.txt"))[1]
main <- read_csv(file.path(DIR_TABLES, "district_year_estimates.csv"), show_col_types = FALSE) |>
  mutate(class_main = bayes3(bayes_class))
per_main <- read_csv(file.path(DIR_TABLES, "district_persistence.csv"), show_col_types = FALSE)
S <- nrow(districts)
q <- district_q(districts)
age_w <- read_csv(file.path(DIR_TABLES, "age_standard.csv"), show_col_types = FALSE)
age_w <- age_w$weight[match(levels(md$agegrp), age_w$agegrp)]
nat <- read_csv(file.path(DIR_TABLES, "T2c_prevalence_national_age_std.csv"), show_col_types = FALSE) |>
  arrange(year) |> pull(prev_age_std)

ests <- list(); fits_info <- list()
for (g in BAYES_GRAPHS) {
  f_out <- file.path(DIR_T2_MODELS, paste0("fit_graph_", g, ".rds"))
  nb <- connect_nb(make_nb(districts, g), metric_coords(districts))
  gs <- graph_structures(nb)
  if (file.exists(f_out)) {
    fit <- readRDS(f_out); msg("Loaded", f_out)
  } else {
    msg("Fitting", best, "with graph", g, "| mean neighbours", round(mean(spdep::card(nb)), 2))
    fit <- fit_area_model(md, gs, interaction = best)
    saveRDS(fit, f_out)
  }
  r <- estimates_area(fit, best, S, q, age_w, nat)
  ests[[g]] <- r$est |> rename(district_id = area_id) |> mutate(graph = g)
  fits_info[[g]] <- data.frame(graph = g, WAIC = fit$waic$waic, DIC = fit$dic$dic,
                               phi = fit$summary.hyperpar["Phi for s", "mean"],
                               mean_neighbours = mean(spdep::card(nb)))
}
est_g <- bind_rows(ests)
write_csv(est_g, file.path(DIR_T2_TABLES, "T2_A2_bayes_graph_estimates.csv"))

cmp <- est_g |> left_join(main |> select(district_id, year, median_main = median, class_main),
                          by = c("district_id", "year"))
agree <- cmp |> group_by(graph, year) |>
  summarise(hot_main = sum(class_main == "Hotspot"), hot_alt = sum(class == "Hotspot"),
            cold_main = sum(class_main == "Coldspot"), cold_alt = sum(class == "Coldspot"),
            pct_same = round(100 * mean(class == class_main), 1),
            kappa = kappa3(class, class_main),
            cor_median = round(cor(median, median_main), 3),
            max_abs_diff_pp = round(100 * max(abs(median - median_main)), 1), .groups = "drop") |>
  left_join(bind_rows(fits_info), by = "graph")
write_csv(agree, file.path(DIR_T2_TABLES, "T2_A2_bayes_graph_agreement.csv")); print(agree)

pers <- bind_rows(lapply(BAYES_GRAPHS, function(g) {
  p <- persistence_from_classes(est_g |> filter(graph == g))
  m <- per_main |> select(district_id, p_main = persistence) |> left_join(p, by = "district_id")
  data.frame(graph = g, persistent_hot_main = sum(m$p_main == "Persistent hotspot"),
             persistent_hot_alt = sum(m$persistence == "Persistent hotspot"),
             pct_same = round(100 * mean(m$p_main == m$persistence), 1),
             kappa = round(cohen_kappa(m$p_main, m$persistence), 3))
}))
write_csv(pers, file.path(DIR_T2_TABLES, "T2_A2_bayes_graph_persistence.csv")); print(pers)
msg("Part A2 done")
