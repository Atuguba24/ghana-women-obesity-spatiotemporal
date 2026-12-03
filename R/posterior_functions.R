# =============================================================================
# posterior_functions.R
# Turns a fitted INLA model into district-by-survey prevalence estimates.
# Used by 04_posterior_estimates.R (selected model) and 08_robustness_checks.R
# (runner-up model and prior-sensitivity models). Requires INLA.
# =============================================================================

# Urban share matrix q (S x T)
load_urban_q <- function(districts) {
  S <- nrow(districts); T <- length(YEARS)
  dinfo <- sf::st_drop_geometry(districts)
  if (file.exists(URBAN_SHARE_CSV)) {
    us <- readr::read_csv(URBAN_SHARE_CSV, show_col_types = FALSE)
    if (!"year" %in% names(us)) us <- tidyr::crossing(us, year = YEARS)
    q_long <- tidyr::crossing(dinfo[, c("district_id", "district_code")], year = YEARS) |>
      dplyr::left_join(us |> dplyr::select(district_code, year, urban_share),
                       by = c("district_code", "year"))
    if (anyNA(q_long$urban_share)) stop("urban_share missing for some districts/years in ", URBAN_SHARE_CSV)
    attr_src <- paste("district shares from", URBAN_SHARE_CSV)
  } else {
    ur <- readr::read_csv(file.path(DIR_TABLES, "urban_share_region10.csv"), show_col_types = FALSE)
    q_long <- tidyr::crossing(dinfo[, c("district_id", "region10")], year = YEARS) |>
      dplyr::left_join(ur, by = c("region10", "year"))
    attr_src <- "FALLBACK: region x year survey shares"
  }
  q <- matrix(NA_real_, S, T)
  q[cbind(q_long$district_id, match(q_long$year, YEARS))] <- q_long$urban_share
  stopifnot(!anyNA(q))
  attr(q, "source") <- attr_src
  q
}

load_age_weights <- function(md) {
  age_std <- readr::read_csv(file.path(DIR_TABLES, "age_standard.csv"), show_col_types = FALSE)
  w <- age_std$weight[match(levels(md$agegrp), age_std$agegrp)]
  stopifnot(!anyNA(w))
  w
}

load_nat_prev <- function() {
  readr::read_csv(file.path(DIR_TABLES, "T2c_prevalence_national_age_std.csv"),
                  show_col_types = FALSE) |>
    dplyr::arrange(year) |> dplyr::pull(prev_age_std)
}

# Main function. `interaction` is the model key ("none", "I", ...).
estimates_from_fit <- function(fit, interaction, districts, md,
                               n_samples = N_POST_SAMPLES, seed = SEED) {
  S <- nrow(districts); T <- length(YEARS)
  age_levels <- levels(md$agegrp)
  age_w <- load_age_weights(md)
  q <- load_urban_q(districts)
  nat_prev <- load_nat_prev()

  draws <- INLA::inla.posterior.sample(n_samples, fit, seed = seed)
  rn <- rownames(draws[[1]]$latent)
  latent_block <- function(name, n = NULL) {
    idx <- grep(paste0("^", gsub("([()])", "\\\\\\1", name), ":"), rn)
    if (!is.null(n)) idx <- idx[seq_len(n)]
    if (!length(idx)) return(NULL)
    sapply(draws, function(d) d$latent[idx, 1])
  }
  b0 <- as.numeric(latent_block("(Intercept)"))
  beta_yr <- rbind(0, latent_block("y2008"), latent_block("y2014"), latent_block("y2022"))
  beta_age <- do.call(rbind, c(list(rep(0, n_samples)),
    lapply(paste0("a", 2:length(age_levels)), function(a) as.numeric(latent_block(a)))))
  urb <- latent_block("urban")
  beta_urb <- if (is.null(urb)) rep(0, n_samples) else as.numeric(urb)
  u_s <- latent_block("s", n = S)                 # BYM2: first S = total district effect
  st  <- if (interaction == "none") NULL else latent_block("st", n = S * T)
  sigma2_c <- 1 / sapply(draws, function(d) d$hyperpar[["Precision for clust"]])

  prev <- district_prevalence_draws(b0, beta_yr, beta_age, beta_urb, u_s, st,
                                    sigma2_c, age_w, q)     # S x T x M

  dinfo <- sf::st_drop_geometry(districts)
  est <- dplyr::bind_rows(lapply(seq_len(T), function(t) {
    sm <- summarise_draws(prev[, t, ])
    p_ex <- rowMeans(prev[, t, ] > nat_prev[t])
    cbind(dinfo, year = YEARS[t], sm,
          cv = sm$sd / sm$mean,
          national_age_std = nat_prev[t],
          p_exceed_national = p_ex,
          p_exceed_abs = rowMeans(prev[, t, ] > ABS_THRESHOLD),
          bayes_class = classify_exceedance(p_ex, EXCEED_HI, EXCEED_LO))
  }))

  chg <- prev[, T, ] - prev[, 1, ]
  chg_tab <- cbind(dinfo, summarise_draws(chg),
                   p_increase = rowMeans(chg > 0),
                   p_faster_than_national = rowMeans(chg > (nat_prev[T] - nat_prev[1])))

  ro <- dplyr::bind_rows(lapply(seq_len(T), function(t) {
    eff <- u_s + (if (is.null(st)) 0 else st[((t - 1) * S + 1):(t * S), ])
    cbind(dinfo, year = YEARS[t], summarise_draws(exp(eff)), p_above_1 = rowMeans(eff > 0))
  }))

  persist <- est |>
    dplyr::group_by(district_id, district_code, district_name, region16, region10) |>
    dplyr::summarise(n_hot = sum(bayes_class == "Hotspot (P>=0.8)"),
                     n_cold = sum(bayes_class == "Coldspot (P<=0.2)"),
                     .groups = "drop") |>
    dplyr::mutate(persistence = factor(dplyr::case_when(
      n_hot >= PERSIST_MIN ~ "Persistent hotspot",
      n_cold >= PERSIST_MIN ~ "Persistent coldspot",
      n_hot >= 1 & n_cold == 0 ~ "Intermittent hotspot",
      n_cold >= 1 & n_hot == 0 ~ "Intermittent coldspot",
      n_hot >= 1 & n_cold >= 1 ~ "Switched",
      TRUE ~ "Never distinct"),
      levels = c("Persistent coldspot", "Intermittent coldspot", "Never distinct",
                 "Switched", "Intermittent hotspot", "Persistent hotspot")))

  list(prev = prev, est = est, chg = chg_tab, ro = ro, persist = persist,
       urban_source = attr(q, "source"))
}
