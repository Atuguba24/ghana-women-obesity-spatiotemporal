# =============================================================================
# 05_maps_figures.R
# Figures for the chapter (PNG, 300 dpi, in output/figures):
#   F1_cluster_locations.png      GPS clusters by survey (data coverage)
#   F2_national_regional_trend.png direct estimates, 2003-2022
#   F3_prevalence_maps.png        posterior median prevalence by survey
#   F4_uncertainty_maps.png       width of 95% credible interval
#   F5_exceedance_maps.png        P(district > national) and hotspot class
#   F6_change_2003_2022.png       change in prevalence + P(faster than national)
#   F7_relative_odds_maps.png     residual district odds (net of age/urban/year)
#   F11_persistence_absolute.png  persistent hotspots + P(prevalence > 50%) in 2022
#   F12_insets_prevalence.png     Greater Accra and Kumasi close-ups, prevalence by survey
#   F13_insets_hotspots.png       Greater Accra and Kumasi close-ups, hotspot class by survey
#   F12b/F13b_..._2003_vs_2022    presentation versions (first vs last survey, larger labels)
# =============================================================================

source("R/config.R"); source("R/functions.R")
suppressPackageStartupMessages({
  library(sf); library(dplyr); library(readr); library(ggplot2); library(patchwork)
})
sf::sf_use_s2(FALSE)

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
clusters  <- readRDS(file.path(DIR_DERIVED, "clusters.rds"))
est  <- read_csv(file.path(DIR_TABLES, "district_year_estimates.csv"), show_col_types = FALSE) |>
  mutate(bayes_class = factor(bayes_class, levels = c("Coldspot (P<=0.2)", "Not distinct", "Hotspot (P>=0.8)")))
chg  <- read_csv(file.path(DIR_TABLES, "district_change_2003_2022.csv"), show_col_types = FALSE)
ro   <- read_csv(file.path(DIR_TABLES, "district_relative_odds.csv"), show_col_types = FALSE)
nat  <- read_csv(file.path(DIR_TABLES, "T2_prevalence_national.csv"), show_col_types = FALSE)
reg  <- read_csv(file.path(DIR_TABLES, "T3_prevalence_region10.csv"), show_col_types = FALSE)

regions10 <- districts |> group_by(region10) |> summarise(.groups = "drop")
theme_map <- theme_void(base_size = 10) +
  theme(legend.position = "right", strip.text = element_text(face = "bold", size = 11),
        plot.title = element_text(face = "bold"))
outline <- geom_sf(data = regions10, fill = NA, colour = "grey15", linewidth = 0.35)
save_fig <- function(p, name, w = 10, h = 7) {
  ggsave(file.path(DIR_FIGS, name), p, width = w, height = h, dpi = 300, bg = "white")
  msg("Saved", name)
}
map_df <- function(tab) districts |> select(district_id) |> left_join(tab, by = "district_id")

# F1 cluster locations
p1 <- ggplot() +
  geom_sf(data = districts, fill = "grey97", colour = "grey80", linewidth = 0.1) + outline +
  geom_sf(data = clusters, aes(colour = factor(ur_gps, levels = c("R", "U"), labels = c("Rural", "Urban"))),
          size = 0.5, alpha = 0.8) +
  scale_colour_manual(values = c(Rural = "#1b9e77", Urban = "#d95f02"), name = NULL) +
  facet_wrap(~year, nrow = 1) + theme_map +
  labs(title = "Survey clusters with GPS coordinates (displaced), GDHS 2003-2022")
save_fig(p1, "F1_cluster_locations.png", 12, 4.5)

# F2 trends (direct, design-based)
p2a <- nat |> ggplot(aes(year, prev, colour = outcome)) +
  geom_pointrange(aes(ymin = lower, ymax = upper), position = position_dodge(width = 0.8)) +
  geom_line() + scale_x_continuous(breaks = YEARS) +
  labs(x = NULL, y = "Prevalence (%)", colour = NULL, title = "National") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
p2b <- reg |> ggplot(aes(year, prev, colour = region10)) + geom_line() + geom_point() +
  scale_x_continuous(breaks = YEARS) +
  labs(x = NULL, y = "Overweight/obesity (%)", colour = NULL, title = "Regions (pre-2019 boundaries)") +
  theme_minimal(base_size = 10)
save_fig(p2a + p2b, "F2_national_regional_trend.png", 12, 5)

# F3 prevalence
lims <- range(est$median)
p3 <- ggplot(map_df(est)) + geom_sf(aes(fill = median), colour = "white", linewidth = 0.05) +
  outline + facet_wrap(~year, nrow = 1) +
  scale_fill_viridis_c(option = "magma", direction = -1, labels = scales::percent, limits = lims,
                       name = "Overweight/\nobesity") +
  theme_map + labs(title = "Age-standardised prevalence among women 15-49 (posterior median)")
save_fig(p3, "F3_prevalence_maps.png", 13, 4.8)

# F4 uncertainty
p4 <- ggplot(map_df(est |> mutate(width = upper - lower))) +
  geom_sf(aes(fill = width), colour = "white", linewidth = 0.05) + outline +
  facet_wrap(~year, nrow = 1) +
  scale_fill_viridis_c(option = "cividis", labels = scales::percent, name = "95% CrI\nwidth") +
  theme_map + labs(title = "Uncertainty of district estimates")
save_fig(p4, "F4_uncertainty_maps.png", 13, 4.8)

# F5 exceedance
p5a <- ggplot(map_df(est)) + geom_sf(aes(fill = p_exceed_national), colour = "white", linewidth = 0.05) +
  outline + facet_wrap(~year, nrow = 1) +
  scale_fill_distiller(palette = "RdBu", limits = c(0, 1), name = "P(above\nnational)") +
  theme_map + labs(title = "Probability that district prevalence exceeds the national prevalence")
p5b <- ggplot(map_df(est)) + geom_sf(aes(fill = bayes_class), colour = "white", linewidth = 0.05) +
  outline + facet_wrap(~year, nrow = 1) +
  scale_fill_manual(values = c("Coldspot (P<=0.2)" = "#2166ac", "Not distinct" = "grey88",
                               "Hotspot (P>=0.8)" = "#b2182b"), drop = FALSE, name = NULL) +
  theme_map + labs(title = "Bayesian hotspots and coldspots")
save_fig(p5a / p5b, "F5_exceedance_maps.png", 13, 9)

# F6 change
p6a <- ggplot(map_df(chg)) + geom_sf(aes(fill = median), colour = "white", linewidth = 0.05) + outline +
  scale_fill_distiller(palette = "PuOr", direction = -1, labels = scales::percent, name = "Change\n(pp)") +
  theme_map + labs(title = "Change 2003-2022 (posterior median)")
p6b <- ggplot(map_df(chg)) + geom_sf(aes(fill = p_faster_than_national), colour = "white", linewidth = 0.05) +
  outline + scale_fill_distiller(palette = "RdBu", limits = c(0, 1), name = "P(faster than\nnational)") +
  theme_map + labs(title = "Probability of a faster rise than nationally")
save_fig(p6a + p6b, "F6_change_2003_2022.png", 11, 5.5)

# F7 residual relative odds
p7 <- ggplot(map_df(ro)) + geom_sf(aes(fill = median), colour = "white", linewidth = 0.05) + outline +
  facet_wrap(~year, nrow = 1) +
  scale_fill_gradient2(trans = "log", midpoint = 0, low = "#2166ac", high = "#b2182b",
                       breaks = c(0.5, 0.75, 1, 1.5, 2), name = "Relative\nodds") +
  theme_map + labs(title = "District relative odds, net of age, urban residence and survey year")
save_fig(p7, "F7_relative_odds_maps.png", 13, 4.8)

# F11 persistence and absolute measure
pers <- read_csv(file.path(DIR_TABLES, "district_persistence.csv"), show_col_types = FALSE) |>
  mutate(persistence = factor(persistence, levels = c("Persistent coldspot", "Intermittent coldspot",
    "Never distinct", "Switched", "Intermittent hotspot", "Persistent hotspot")))
p11a <- ggplot(map_df(pers)) + geom_sf(aes(fill = persistence), colour = "white", linewidth = 0.05) +
  outline +
  scale_fill_manual(values = c("Persistent coldspot" = "#2166ac", "Intermittent coldspot" = "#92c5de",
                               "Never distinct" = "grey88", "Switched" = "#c2a5cf",
                               "Intermittent hotspot" = "#f4a582", "Persistent hotspot" = "#b2182b"),
                    drop = FALSE, name = NULL) +
  theme_map + labs(title = paste0("Hotspot persistence (hotspot in >= ", PERSIST_MIN, " of 4 surveys)"))
p11b <- ggplot(map_df(est |> filter(year == max(YEARS)))) +
  geom_sf(aes(fill = p_exceed_abs), colour = "white", linewidth = 0.05) + outline +
  scale_fill_distiller(palette = "Reds", direction = 1, limits = c(0, 1),
                       name = paste0("P(prevalence\n> ", ABS_THRESHOLD * 100, "%)")) +
  theme_map + labs(title = paste0("Absolute burden, ", max(YEARS)))
save_fig(p11a + p11b, "F11_persistence_absolute.png", 12, 5.5)


# F12/F13 close-ups of the two metropolitan areas (districts too small at national scale)
inset_box <- function(sel, pad = 0.03) {
  bb <- sf::st_bbox(sel)
  list(x = c(bb["xmin"] - pad, bb["xmax"] + pad), y = c(bb["ymin"] - pad, bb["ymax"] + pad))
}
accra_sel <- districts |> filter(region16 == "Greater Accra",
                                 !district_name %in% c("Ada East", "Ada West", "Shai Osudoku", "Ningo/Prampram"))
kumasi_core <- districts |> filter(district_name == "Kumasi Metropolitan")
insets <- list()
if (nrow(accra_sel) > 0) insets[["Greater Accra (metropolitan area)"]] <- inset_box(accra_sel)
if (nrow(kumasi_core) > 0) {
  km <- sf::st_geometry(kumasi_core) |> sf::st_transform(32630) |>     # UTM 30N (metres)
    sf::st_centroid() |> sf::st_buffer(25000) |> sf::st_transform(4326)  # 25 km radius
  insets[["Kumasi (metropolitan area)"]] <- inset_box(km, 0)
}
if (length(insets)) {
  lab_df <- function(box) {
    sf::st_drop_geometry(districts) |>
      mutate(pt = sf::st_transform(sf::st_point_on_surface(sf::st_transform(sf::st_geometry(districts), 32630)), 4326)) |>
      mutate(x = sf::st_coordinates(pt)[, 1], y = sf::st_coordinates(pt)[, 2]) |>
      filter(x > box$x[1], x < box$x[2], y > box$y[1], y < box$y[2]) |>
      mutate(short = gsub(" Municipal| Metropolitan| Metropolis", "", district_name))
  }
  # District names on a semi-transparent white box so they stay readable on dark fills
  inset_plot <- function(fill_var, scale, box, title, years = YEARS, label = TRUE, lab_size = 1.9) {
    p <- ggplot(map_df(est) |> filter(year %in% years)) +
      geom_sf(aes(fill = .data[[fill_var]]), colour = "white", linewidth = 0.2)
    if (label) p <- p + ggrepel::geom_label_repel(
      data = lab_df(box), aes(x, y, label = short), size = lab_size,
      fill = scales::alpha("white", 0.75), label.size = 0, label.padding = 0.08,
      min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf, seed = 1)
    p + facet_wrap(~year, nrow = 1) + scale +
      coord_sf(xlim = box$x, ylim = box$y, expand = FALSE) +
      theme_void(base_size = 9) +
      theme(strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold")) +
      labs(title = title)
  }
  prev_scale <- scale_fill_viridis_c(option = "magma", direction = -1, labels = scales::percent,
                                     limits = lims, name = "Overweight/\nobesity")
  class_scale <- scale_fill_manual(values = c("Coldspot (P<=0.2)" = "#2166ac", "Not distinct" = "grey88",
                                              "Hotspot (P>=0.8)" = "#b2182b"), drop = FALSE, name = NULL)
  p12 <- Reduce(`/`, lapply(names(insets), function(nm) inset_plot("median", prev_scale, insets[[nm]], nm))) +
    patchwork::plot_layout(guides = "collect")
  panel_h <- sum(sapply(insets, function(b) 13 / 4 * diff(b$y) / diff(b$x))) + 1.2 * length(insets)
  save_fig(p12, "F12_insets_prevalence.png", 13, panel_h)
  p13 <- Reduce(`/`, lapply(names(insets), function(nm) inset_plot("bayes_class", class_scale, insets[[nm]], nm))) +
    patchwork::plot_layout(guides = "collect")
  save_fig(p13, "F13_insets_hotspots.png", 13, panel_h)
  # Presentation versions: 2003 vs 2022 only, larger panels and labels (for slides/posters)
  ends <- c(min(YEARS), max(YEARS))
  pres_h <- sum(sapply(insets, function(b) 13 / 2 * diff(b$y) / diff(b$x))) + 1.2 * length(insets)
  p12b <- Reduce(`/`, lapply(names(insets), function(nm)
    inset_plot("median", prev_scale, insets[[nm]], nm, years = ends, lab_size = 3))) +
    patchwork::plot_layout(guides = "collect")
  save_fig(p12b, "F12b_insets_prevalence_2003_vs_2022.png", 13, pres_h)
  p13b <- Reduce(`/`, lapply(names(insets), function(nm)
    inset_plot("bayes_class", class_scale, insets[[nm]], nm, years = ends, lab_size = 3))) +
    patchwork::plot_layout(guides = "collect")
  save_fig(p13b, "F13b_insets_hotspots_2003_vs_2022.png", 13, pres_h)

  # Key map naming the districts in each close-up (for the appendix)
  keys <- lapply(names(insets), function(nm) {
    box <- insets[[nm]]
    ggplot(districts) + geom_sf(fill = "grey95", colour = "grey50", linewidth = 0.2) +
      ggrepel::geom_text_repel(data = lab_df(box), aes(x, y, label = short), size = 2.2,
                               min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf,
                               seed = 1) +
      coord_sf(xlim = box$x, ylim = box$y, expand = FALSE) + theme_void(base_size = 9) +
      labs(title = paste(nm, "- district names"))
  })
  save_fig(Reduce(`+`, keys), "F14_inset_district_key.png", 14, 7)
}
