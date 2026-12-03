# =============================================================================
# 11_t2_weights_gistar.R   (Topic 2 / Chapter 5, part A1)
# How much do Getis-Ord Gi* hotspots depend on the spatial weights?
# Gi* is recomputed for every survey under seven neighbourhood schemes:
#   queen (Topic 1), rook, k-nearest neighbours (k = 4, 6, 8), a distance band
#   and inverse-distance weights
# on both inputs used in Topic 1 (model-based district medians; direct
# survey-weighted district proportions), with five multiplicity corrections.
# Agreement is measured against (i) the Topic 1 Gi* scheme (queen, BH-FDR) and
# (ii) the Bayesian classification, with Cohen's kappa (3 classes).
# Outputs: T2_A1_gistar_weights_long.csv, T2_A1_gistar_weights_agreement.csv,
#          T2_A1_weights_summary.csv
# =============================================================================

source("R/config.R"); source("R/config_topic2.R"); source("R/functions.R"); source("R/topic2_functions.R")
suppressPackageStartupMessages({ library(sf); library(dplyr); library(readr); library(tidyr) })
sf::sf_use_s2(FALSE)

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
est <- read_csv(file.path(DIR_TABLES, "district_year_estimates.csv"), show_col_types = FALSE)
dd  <- read_csv(file.path(DIR_TABLES, "direct_district.csv"), show_col_types = FALSE)
schemes <- c("queen", "rook", paste0("knn", KNN_K), "dband", "idw")

# ---- Neighbour counts per scheme (all 260 districts) ------------------------------------
wsum <- bind_rows(lapply(schemes, function(sc) {
  nb <- make_nb(districts, sc); k <- spdep::card(nb)
  data.frame(scheme = sc, mean_neighbours = round(mean(k), 2), min = min(k), max = max(k),
             components = spdep::n.comp.nb(nb)$nc)
}))
write_csv(wsum, file.path(DIR_T2_TABLES, "T2_A1_weights_summary.csv")); print(wsum)

# ---- Gi* under every scheme -------------------------------------------------------------
res <- list()
for (yr in YEARS) {
  e <- est |> filter(year == yr); d <- dd |> filter(year == yr)
  inputs <- list(
    "Model-based median" = e$median[match(districts$district_id, e$district_id)],
    "Direct weighted proportion" = d$prev_direct[match(districts$district_id, d$district_id)])
  for (inp in names(inputs)) for (sc in schemes) {
    g <- gistar_multi(districts, inputs[[inp]], districts$district_id, scheme = sc, nsim = 0)
    res[[paste(yr, inp, sc)]] <- g |> mutate(year = yr, input = inp)
  }
  msg("Gi* weights:", yr)
}
long <- bind_rows(res) |> rename(district_id = id) |>
  left_join(est |> select(district_id, year, bayes_class), by = c("district_id", "year")) |>
  mutate(bayes3 = bayes3(bayes_class))
write_csv(long, file.path(DIR_T2_TABLES, "T2_A1_gistar_weights_long.csv"))

# ---- Agreement ---------------------------------------------------------------------------
ref <- long |> filter(scheme == "queen") |> select(district_id, year, input, ref_BH = class_BH)
agree <- long |> left_join(ref, by = c("district_id", "year", "input")) |>
  pivot_longer(starts_with("class_"), names_to = "correction", values_to = "class",
               names_prefix = "class_") |>
  group_by(year, input, scheme, correction) |>
  summarise(n_districts = sum(!is.na(class)),
            hot = sum(class == "Hotspot", na.rm = TRUE),
            cold = sum(class == "Coldspot", na.rm = TRUE),
            kappa_vs_queenBH = kappa3(class, ref_BH),
            pct_same_vs_queenBH = round(100 * mean(class == ref_BH, na.rm = TRUE), 1),
            kappa_vs_bayes = kappa3(class, bayes3),
            bayes_hot_among_tested = sum(bayes3 == "Hotspot" & !is.na(class)),
            .groups = "drop")
write_csv(agree, file.path(DIR_T2_TABLES, "T2_A1_gistar_weights_agreement.csv"))

# Compact view: BH-FDR only
print(agree |> filter(correction == "BH") |>
        select(year, input, scheme, hot, kappa_vs_queenBH, kappa_vs_bayes) |>
        arrange(input, year, scheme), n = 60)
msg("Part A1 done")
