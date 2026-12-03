# =============================================================================
# 06_hotspots_gistar.R
# Getis-Ord Gi* as the comparison method requested in the thesis plan.
#   A. Gi* on the model-based district prevalence (posterior medians)
#   B. Gi* on direct survey-weighted district proportions (districts with
#      data only - shows what a "conventional" DHS hotspot analysis finds)
# Each with and without Benjamini-Hochberg FDR correction, compared with the
# Bayesian exceedance classification (Cohen's kappa, 3 classes).
# Outputs: T7_gistar_results.csv, T8_hotspot_agreement.csv, F8_gistar_maps.png
# Note: Gi* on smoothed (model) estimates will tend to find larger, smoother
# hotspots because neighbouring estimates already borrow strength; say so in
# the Discussion. Topic 2 builds on these outputs.
# =============================================================================

source("R/config.R"); source("R/functions.R")
suppressPackageStartupMessages({ library(sf); library(dplyr); library(readr); library(ggplot2) })
sf::sf_use_s2(FALSE)

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
est <- read_csv(file.path(DIR_TABLES, "district_year_estimates.csv"), show_col_types = FALSE)
dd  <- read_csv(file.path(DIR_TABLES, "direct_district.csv"), show_col_types = FALSE)

res <- list()
for (yr in YEARS) {
  e <- est |> filter(year == yr)
  v_model <- e$median[match(districts$district_id, e$district_id)]
  g_model <- gistar_table(districts, v_model, districts$district_id, GI_ALPHA)
  d <- dd |> filter(year == yr)
  v_direct <- d$prev_direct[match(districts$district_id, d$district_id)]
  g_direct <- gistar_table(districts, v_direct, districts$district_id, GI_ALPHA)
  res[[as.character(yr)]] <- bind_rows(
    g_model  |> mutate(input = "Model-based median"),
    g_direct |> mutate(input = "Direct weighted proportion")) |>
    mutate(year = yr) |>
    left_join(e |> select(district_id, bayes_class), by = c("id" = "district_id"))
}
gi <- bind_rows(res) |> rename(district_id = id)
write_csv(gi, file.path(DIR_TABLES, "T7_gistar_results.csv"))

# Map Bayesian classes onto the same 3 labels for agreement
gi <- gi |> mutate(bayes3 = factor(dplyr::recode(as.character(bayes_class),
  "Hotspot (P>=0.8)" = "Hotspot", "Coldspot (P<=0.2)" = "Coldspot",
  "Not distinct" = "Not significant"), levels = c("Coldspot", "Not significant", "Hotspot")))

agree <- gi |>
  group_by(year, input) |>
  summarise(n_districts = sum(!is.na(class_raw)),
            hot_raw = sum(class_raw == "Hotspot", na.rm = TRUE),
            hot_fdr = sum(class_fdr == "Hotspot", na.rm = TRUE),
            hot_bayes = sum(bayes3 == "Hotspot" & !is.na(class_raw)),
            kappa_raw_vs_bayes = round(cohen_kappa(class_raw, bayes3), 2),
            kappa_fdr_vs_bayes = round(cohen_kappa(class_fdr, bayes3), 2),
            .groups = "drop")
write_csv(agree, file.path(DIR_TABLES, "T8_hotspot_agreement.csv"))
print(agree)

mapdat <- districts |> select(district_id) |>
  left_join(gi |> filter(input == "Model-based median") |>
              select(district_id, year, class_fdr), by = "district_id")
p <- ggplot(mapdat) + geom_sf(aes(fill = class_fdr), colour = "white", linewidth = 0.05) +
  facet_wrap(~year, nrow = 1) +
  scale_fill_manual(values = c(Coldspot = "#2166ac", "Not significant" = "grey88", Hotspot = "#b2182b"),
                    na.value = "white", drop = FALSE, name = "Gi* (FDR)") +
  theme_void(base_size = 10) +
  labs(title = "Getis-Ord Gi* hotspots on model-based district prevalence (BH-FDR 5%)")
ggsave(file.path(DIR_FIGS, "F8_gistar_maps.png"), p, width = 13, height = 4.8, dpi = 300, bg = "white")
msg("Gi* results written")
