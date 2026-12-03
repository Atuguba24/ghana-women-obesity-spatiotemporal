# =============================================================================
# 16_t2_synthesis_figures.R   (Topic 2 / Chapter 5, synthesis)
# Brings parts A-D together into one robustness verdict per district and makes
# the chapter figures.
#
# A district-survey hotspot from the main model is called ROBUST when it is also
# a hotspot under every available check:
#   - both alternative neighbourhood graphs (part A2)
#   - the stricter 0.90 exceedance cut-off (part B2)
#   - the 10% Bayesian FDR list (part B3)
#   - in >= ROBUST_SHARE of the displacement replicates (part C, if refitted)
# The robustness score is the share of these checks passed. The same is done
# for coldspots (0.10 cut-off; no FDR check). A persistent hotspot is robust
# when it is also persistent under both alternative graphs and in
# >= ROBUST_SHARE of displacement replicates.
# Outputs: T2_S1_robustness_districts.csv, T2_S2_robustness_summary.csv,
#          T2_S3_robust_persistent_hotspots.csv, figures F20-F26 (output/topic2/figures)
# =============================================================================

source("R/config.R"); source("R/config_topic2.R"); source("R/functions.R"); source("R/topic2_functions.R")
suppressPackageStartupMessages({ library(sf); library(dplyr); library(readr); library(tidyr); library(ggplot2); library(patchwork) })
sf::sf_use_s2(FALSE)
tf <- function(x) file.path(DIR_T2_TABLES, x)
rd <- function(x) if (file.exists(tf(x))) read_csv(tf(x), show_col_types = FALSE) else NULL

districts <- readRDS(file.path(DIR_DERIVED, "districts.rds"))
regions   <- readRDS(file.path(DIR_DERIVED, "t2_regions.rds"))
clusters  <- readRDS(file.path(DIR_DERIVED, "clusters.rds"))
main <- read_csv(file.path(DIR_TABLES, "district_year_estimates.csv"), show_col_types = FALSE) |>
  mutate(class_main = bayes3(bayes_class))
per_main <- read_csv(file.path(DIR_TABLES, "district_persistence.csv"), show_col_types = FALSE)
graph_est <- rd("T2_A2_bayes_graph_estimates.csv")
fdr_d     <- rd("T2_B3_bayes_fdr_districts.csv")
stab      <- rd("T2_C3_district_stability.csv")
pstab     <- rd("T2_C4_persistence_stability.csv")

# ---- Robustness per district and survey ---------------------------------------------------
rob <- main |> select(district_id, district_name, region16, year, median, p_exceed_national, class_main) |>
  mutate(chk_cut_hot = p_exceed_national >= 0.90, chk_cut_cold = p_exceed_national <= 0.10)
if (!is.null(graph_est)) for (g in unique(graph_est$graph)) {
  ge <- graph_est |> filter(graph == g) |> select(district_id, year, cls = class)
  rob <- rob |> left_join(ge, by = c("district_id", "year")) |>
    mutate("chk_graph_{g}_hot" := cls == "Hotspot", "chk_graph_{g}_cold" := cls == "Coldspot") |> select(-cls)
}
if (!is.null(fdr_d)) rob <- rob |>
  left_join(fdr_d |> select(district_id, year, chk_fdr_hot = fdr_10), by = c("district_id", "year"))
if (!is.null(stab)) rob <- rob |>
  left_join(stab |> select(district_id, year, share_hot, share_cold), by = c("district_id", "year")) |>
  mutate(chk_disp_hot = share_hot >= ROBUST_SHARE, chk_disp_cold = share_cold >= ROBUST_SHARE)
hot_chk  <- grep("^chk_.*_hot$", names(rob), value = TRUE)
cold_chk <- grep("^chk_.*_cold$", names(rob), value = TRUE)
rob <- rob |> mutate(
  score_hot  = ifelse(class_main == "Hotspot", rowMeans(across(all_of(hot_chk))), NA),
  score_cold = ifelse(class_main == "Coldspot", rowMeans(across(all_of(cold_chk))), NA),
  verdict = case_when(class_main == "Hotspot" & score_hot == 1 ~ "Robust hotspot",
                      class_main == "Hotspot" ~ "Fragile hotspot",
                      class_main == "Coldspot" & score_cold == 1 ~ "Robust coldspot",
                      class_main == "Coldspot" ~ "Fragile coldspot",
                      TRUE ~ "Not distinct"))
write_csv(rob, tf("T2_S1_robustness_districts.csv"))
msg("Checks used for hotspots:", paste(hot_chk, collapse = ", "))
summ <- rob |> count(year, verdict) |> pivot_wider(names_from = verdict, values_from = n, values_fill = 0)
write_csv(summ, tf("T2_S2_robustness_summary.csv")); print(summ)

# Persistent hotspots
ph <- per_main |> filter(persistence == "Persistent hotspot") |>
  select(district_id, district_name, region16, n_hot)
if (!is.null(graph_est)) for (g in unique(graph_est$graph)) {
  pg <- persistence_from_classes(graph_est |> filter(graph == g)) |>
    transmute(district_id, "persistent_{g}" := persistence == "Persistent hotspot")
  ph <- ph |> left_join(pg, by = "district_id")
}
if (!is.null(pstab)) ph <- ph |> left_join(pstab |> select(district_id, share_persistent_hot), by = "district_id") |>
  mutate(persistent_disp = share_persistent_hot >= ROBUST_SHARE)
pchk <- grep("^persistent_", names(ph), value = TRUE)
ph <- ph |> mutate(robust = if (length(pchk)) rowSums(across(all_of(pchk))) == length(pchk) else NA)
write_csv(ph, tf("T2_S3_robust_persistent_hotspots.csv"))
msg("Persistent hotspots:", nrow(ph), "| robust:", sum(ph$robust, na.rm = TRUE))

# ---- Figures ---------------------------------------------------------------------------------
reg10 <- regions[["region10"]]
outline <- geom_sf(data = reg10, fill = NA, colour = "grey15", linewidth = 0.3)
theme_map <- theme_void(base_size = 10) +
  theme(legend.position = "right", strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
cls_cols <- c(Coldspot = "#2166ac", "Not significant" = "grey88", Hotspot = "#b2182b")
save_fig <- function(p, name, w, h) { ggsave(file.path(DIR_T2_FIGS, name), p, width = w, height = h, dpi = 300, bg = "white"); msg("Saved", name) }
mapj <- function(tab) districts |> select(district_id) |> left_join(tab, by = "district_id")
last <- max(YEARS)
scheme_lab <- c(queen = "Queen (Topic 1)", rook = "Rook", knn4 = "4 nearest", knn6 = "6 nearest",
                knn8 = "8 nearest", dband = "Distance band", idw = "Inverse distance")

# F20 Gi* under seven weight schemes (model-based input, BH-FDR, last survey)
a1 <- rd("T2_A1_gistar_weights_long.csv")
if (!is.null(a1)) {
  d20 <- a1 |> filter(year == last, input == "Model-based median") |>
    mutate(scheme = factor(scheme_lab[scheme], levels = scheme_lab), class = factor(class_BH, levels = names(cls_cols)))
  p20 <- ggplot(mapj(d20)) + geom_sf(aes(fill = class), colour = "white", linewidth = 0.05) + outline +
    facet_wrap(~scheme, nrow = 2) + scale_fill_manual(values = cls_cols, drop = FALSE, na.value = "white", name = "Gi* (BH-FDR)") +
    theme_map + labs(title = paste0("Gi* hotspots under seven spatial weight schemes, ", last, " (model-based prevalence)"))
  save_fig(p20, "F20_gistar_weight_schemes.png", 13, 8)

  agr <- rd("T2_A1_gistar_weights_agreement.csv") |> filter(correction == "BH") |>
    mutate(scheme = factor(scheme_lab[scheme], levels = scheme_lab))
  p21 <- ggplot(agr, aes(factor(year), scheme, fill = kappa_vs_bayes)) + geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f\n(%d)", kappa_vs_bayes, hot)), size = 2.6) +
    facet_wrap(~input) + scale_fill_distiller(palette = "YlGnBu", direction = 1, limits = c(0, 1), name = "Kappa vs\nBayesian") +
    labs(x = NULL, y = NULL, title = "Agreement of Gi* (BH-FDR) with the Bayesian classification",
         subtitle = "Cell: Cohen's kappa (number of Gi* hotspots)") + theme_minimal(base_size = 10)
  save_fig(p21, "F21_gistar_weights_agreement.png", 11, 5)
}

# F22 Bayesian classes under alternative graphs (last survey)
if (!is.null(graph_est)) {
  d22 <- bind_rows(main |> filter(year == last) |> transmute(district_id, graph = "queen", class = class_main),
                   graph_est |> filter(year == last) |> select(district_id, graph, class)) |>
    mutate(graph = factor(scheme_lab[graph], levels = scheme_lab[c("queen", BAYES_GRAPHS)]),
           class = factor(class, levels = names(cls_cols)))
  p22 <- ggplot(mapj(d22)) + geom_sf(aes(fill = class), colour = "white", linewidth = 0.05) + outline +
    facet_wrap(~graph, nrow = 1) + scale_fill_manual(values = cls_cols, drop = FALSE, name = NULL) + theme_map +
    labs(title = paste0("Bayesian hotspots under three neighbourhood graphs, ", last))
  save_fig(p22, "F22_bayes_graphs.png", 12, 5)
}

# F23 Decision rules: hotspot counts by cut-off; Gi* counts by correction
cut_grid <- seq(0.50, 0.99, by = 0.01)
d23a <- bind_rows(lapply(cut_grid, function(cc) main |> group_by(year) |>
                           summarise(cutoff = cc, hot = sum(p_exceed_national >= cc), .groups = "drop")))
p23a <- ggplot(d23a, aes(cutoff, hot, colour = factor(year))) + geom_line(linewidth = 0.8) +
  geom_vline(xintercept = EXCEED_HI, linetype = 2) +
  labs(x = "Exceedance cut-off for a hotspot", y = "Number of hotspot districts", colour = "Survey",
       title = "Bayesian rule") + theme_minimal(base_size = 10)
b1 <- rd("T2_B1_gistar_corrections_summary.csv")
p23 <- p23a
if (!is.null(b1)) {
  p23b <- ggplot(b1 |> mutate(correction = factor(correction, levels = GI_CORRECTIONS)),
                 aes(correction, hot, fill = p_value)) + geom_col(position = "dodge") +
    facet_grid(input ~ year) + scale_fill_manual(values = c("grey55", "#d95f02"), name = "p-value") +
    labs(x = "Multiplicity correction", y = "Gi* hotspots", title = "Gi* (queen weights)") +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  p23 <- p23a + p23b + plot_layout(widths = c(1, 2))
}
save_fig(p23, "F23_decision_rules.png", 13, 5.5)

# F24 Displacement: % of clusters reassigned per replicate, and hotspot stability
c1 <- rd("T2_C1_reassignment_by_rep.csv")
if (!is.null(c1)) {
  c1l <- c1 |> select(rep, year, Urban = pct_urban_moved, Rural = pct_rural_moved) |>
    pivot_longer(c(Urban, Rural), names_to = "type", values_to = "pct") |>
    group_by(year, type) |> summarise(mean = mean(pct), lo = min(pct), hi = max(pct), .groups = "drop")
  p24a <- ggplot(c1l, aes(factor(year), mean, fill = type)) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.8), width = 0.25) +
    scale_fill_manual(values = c(Rural = "#1b9e77", Urban = "#d95f02"), name = NULL) +
    labs(x = NULL, y = "% of clusters moved to another district",
         title = "Cluster reassignment", subtitle = "Bar: mean over replicates; line: min-max") +
    theme_minimal(base_size = 10)
  p24 <- p24a
  if (!is.null(stab)) {
    p24b <- ggplot(mapj(stab |> filter(year == last))) + geom_sf(aes(fill = share_hot), colour = "white", linewidth = 0.05) +
      outline + scale_fill_distiller(palette = "Reds", direction = 1, limits = c(0, 1), name = "Share of\nreplicates\nhot") +
      theme_map + labs(title = paste0("Hotspot stability under displacement, ", last))
    p24 <- p24a + p24b + plot_layout(widths = c(1, 1.3))
  }
  save_fig(p24, "F24_displacement.png", 12, 5.5)
}

# F25 Areal unit: clusters, districts, 16 and 10 regions (last survey)
clg <- rd("T2_D1_cluster_gistar.csv"); regm <- rd("T2_D2_region_model.csv")
if (!is.null(clg) && !is.null(regm)) {
  pts <- clusters |> filter(year == last) |> select(cluster) |>
    inner_join(clg |> filter(year == last) |> select(cluster, class_BH), by = "cluster") |>
    mutate(class_BH = factor(class_BH, levels = names(cls_cols)))
  base <- geom_sf(data = districts, fill = "grey97", colour = "grey80", linewidth = 0.1)
  pa <- ggplot() + base + outline + geom_sf(data = pts, aes(colour = class_BH), size = 0.6) +
    scale_colour_manual(values = cls_cols, drop = FALSE, name = NULL) + theme_map + labs(title = "Clusters (Gi*)") +
    theme(legend.position = "none")
  pb <- ggplot(mapj(main |> filter(year == last) |> mutate(class = factor(class_main, levels = names(cls_cols))))) +
    geom_sf(aes(fill = class), colour = "white", linewidth = 0.05) + outline +
    scale_fill_manual(values = cls_cols, drop = FALSE) + theme_map + labs(title = "Districts (Bayesian)") +
    theme(legend.position = "none")
  preg <- function(lv, ttl) {
    r <- regions[[lv]] |> left_join(regm |> filter(level == lv, year == last) |> select(region, class), by = "region") |>
      mutate(class = factor(class, levels = names(cls_cols)))
    ggplot(r) + geom_sf(aes(fill = class), colour = "white", linewidth = 0.3, show.legend = TRUE) +
      scale_fill_manual(values = cls_cols, limits = names(cls_cols), drop = FALSE, name = NULL) +
      theme_map + labs(title = ttl)
  }
  p25 <- pa + pb + preg("region16", "16 regions (Bayesian)") + preg("region10", "10 regions (Bayesian)") +
    plot_layout(nrow = 1, guides = "collect") + plot_annotation(title = paste0("Hotspots by areal unit, ", last))
  save_fig(p25, "F25_areal_unit.png", 14, 5)
}

# F26 Robustness verdicts (last survey) and robust persistent hotspots
vcols <- c("Robust hotspot" = "#67001f", "Fragile hotspot" = "#f4a582", "Not distinct" = "grey88",
           "Fragile coldspot" = "#92c5de", "Robust coldspot" = "#053061")
p26a <- ggplot(mapj(rob |> filter(year == last) |> mutate(verdict = factor(verdict, levels = names(vcols))))) +
  geom_sf(aes(fill = verdict), colour = "white", linewidth = 0.05) + outline +
  scale_fill_manual(values = vcols, drop = FALSE, name = NULL) + theme_map + labs(title = paste0("Robustness of hotspots, ", last))
p26b <- ggplot(mapj(per_main |> select(district_id, persistence) |>
                      left_join(ph |> select(district_id, robust), by = "district_id") |>
                      mutate(lab = case_when(robust ~ "Robust persistent hotspot",
                                             persistence == "Persistent hotspot" ~ "Persistent, not robust",
                                             TRUE ~ "Other")))) +
  geom_sf(aes(fill = lab), colour = "white", linewidth = 0.05) + outline +
  scale_fill_manual(values = c("Robust persistent hotspot" = "#67001f", "Persistent, not robust" = "#f4a582", Other = "grey92"),
                    name = NULL) + theme_map + labs(title = "Persistent hotspots, 2003-2022")
save_fig(p26a + p26b, "F26_robustness_verdicts.png", 12, 5.5)
msg("Synthesis done")
