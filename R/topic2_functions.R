# =============================================================================
# topic2_functions.R
# Helper functions for Topic 2 (Chapter 5): robustness of hotspot maps to
#   A. the spatial weights / neighbourhood graph
#   B. multiple-testing control and decision cut-offs
#   C. DHS GPS displacement
#   D. the areal unit of analysis
# Sourced after config.R, config_topic2.R and functions.R. Reads/writes no data.
# =============================================================================

# ---- 1. Neighbourhoods and spatial weights ------------------------------------

# Representative points in metres (inside each polygon, or the points themselves)
metric_coords <- function(x) {
  g <- sf::st_transform(sf::st_geometry(x), CRS_METRIC)
  if (!all(sf::st_geometry_type(g) %in% "POINT")) g <- sf::st_point_on_surface(g)
  sf::st_coordinates(g)[, 1:2, drop = FALSE]
}

# Link the components of a neighbour list into one connected graph by joining
# each stray component to its nearest point in the main component.
connect_nb <- function(nb, coords) {
  repeat {
    comp <- spdep::n.comp.nb(nb)$comp.id
    if (length(unique(comp)) == 1) break
    main <- as.integer(names(which.max(table(comp))))
    others <- which(comp != main); inmain <- which(comp == main)
    d <- as.matrix(dist(coords))[others, inmain, drop = FALSE]
    k <- which(d == min(d), arr.ind = TRUE)[1, ]
    i <- others[k[1]]; j <- inmain[k[2]]
    nb[[i]] <- sort(unique(c(setdiff(nb[[i]], 0L), j)))
    nb[[j]] <- sort(unique(c(setdiff(nb[[j]], 0L), i)))
  }
  nb
}

# Neighbour list for one scheme. `x` is an sf object of polygons or points.
# Schemes: "queen", "rook", "knn<k>" (e.g. "knn6"), "dband", "idw".
make_nb <- function(x, scheme) {
  coords <- metric_coords(x)
  if (scheme %in% c("queen", "rook")) {
    nb <- spdep::poly2nb(x, queen = scheme == "queen")
    if (any(spdep::card(nb) == 0) || spdep::n.comp.nb(nb)$nc > 1) nb <- connect_nb(nb, coords)
    return(nb)
  }
  if (grepl("^knn", scheme)) {
    k <- as.integer(sub("knn", "", scheme))
    return(spdep::make.sym.nb(spdep::knn2nb(spdep::knearneigh(coords, k = k))))
  }
  # distance-based: band = largest nearest-neighbour distance (every area has >= 1 neighbour)
  d1 <- max(unlist(spdep::nbdists(spdep::knn2nb(spdep::knearneigh(coords, k = 1)), coords)))
  mult <- if (scheme == "dband") DIST_BAND_MULT else IDW_BAND_MULT
  spdep::dnearneigh(coords, 0, d1 * mult * 1.0001)
}

# Spatial weights for Gi* (self included, as in Topic 1). "idw" uses 1/distance.
make_listw_gistar <- function(x, scheme) {
  nb <- make_nb(x, scheme)
  if (scheme == "idw") {
    coords <- metric_coords(x)
    dl <- spdep::nbdists(nb, coords)
    gl <- lapply(dl, function(d) 1 / (d / 1000))          # per km
    nbs <- spdep::include.self(nb)
    # self-weight = largest neighbour weight of that area (a common convention)
    gls <- mapply(function(nbi, nbself, g, i) {
      w <- numeric(length(nbself)); w[match(nbi, nbself)] <- g
      w[nbself == i] <- if (length(g)) max(g) else 1
      w
    }, nb, nbs, gl, seq_along(nb), SIMPLIFY = FALSE)
    return(spdep::nb2listw(nbs, glist = gls, style = "B", zero.policy = TRUE))
  }
  spdep::nb2listw(spdep::include.self(nb), style = "B", zero.policy = TRUE)
}

# ---- 2. Gi* with several multiplicity corrections --------------------------------

# Rank-based conditional permutation p-value for Gi* (two-sided), computed here
# rather than taken from spdep, whose "Sim" p-value columns have changed between
# versions. For area i, x_i stays in place and its neighbours' values are drawn
# at random (without replacement) from the other n-1 areas; p = 2 x the smaller
# tail share, with the usual +1 correction, so the smallest possible p is
# 2 / (nsim + 1).
gistar_perm_p <- function(v, lw, nsim, seed) {
  set.seed(seed)
  n <- length(v); S <- sum(v); p <- numeric(n)
  for (i in seq_len(n)) {
    nb <- lw$neighbours[[i]]; w <- lw$weights[[i]]
    self <- nb == i; w_self <- sum(w[self]); nb_o <- nb[!self]; w_o <- w[!self]
    k <- length(nb_o)
    obs <- (w_self * v[i] + sum(w_o * v[nb_o])) / S
    if (k == 0) { p[i] <- 1; next }
    others <- v[-i]
    draws <- matrix(others[replicate(nsim, sample.int(n - 1, k))], nrow = k)
    sim <- (w_self * v[i] + colSums(w_o * draws)) / S
    ge <- sum(sim >= obs); le <- sum(sim <= obs)
    p[i] <- min(1, 2 * (min(ge, le) + 1) / (nsim + 1))
  }
  p
}

# Gi* for `value` over `x` (rows aligned) under one weights scheme. NA values
# are dropped and the weights rebuilt on the remaining areas (as in Topic 1).
# Returns one row per area: z, analytic p, permutation p (if nsim > 0), and a
# class (Coldspot / Not significant / Hotspot) for every correction.
gistar_multi <- function(x, value, id, scheme = "queen", corrections = GI_CORRECTIONS,
                         alpha = GI_ALPHA, nsim = 0, seed = SEED_T2) {
  keep <- !is.na(value)
  x2 <- x[keep, ]; v <- value[keep]
  lw <- make_listw_gistar(x2, scheme)
  z <- as.numeric(spdep::localG(v, lw, zero.policy = TRUE))
  p_perm <- if (nsim > 0) gistar_perm_p(v, lw, nsim, seed) else NA_real_
  p <- 2 * stats::pnorm(-abs(z))
  lab <- function(pp) as.character(ifelse(pp < alpha & z > 0, "Hotspot",
                                   ifelse(pp < alpha & z < 0, "Coldspot", "Not significant")))
  out <- data.frame(id = id, scheme = scheme, z = NA_real_, p = NA_real_, p_perm = NA_real_)
  out$z[keep] <- z; out$p[keep] <- p; out$p_perm[keep] <- p_perm
  for (m in corrections) {
    cl <- rep(NA_character_, length(id))
    cl[keep] <- lab(stats::p.adjust(p, method = m))
    out[[paste0("class_", m)]] <- cl
    if (nsim > 0) {
      clp <- rep(NA_character_, length(id))
      clp[keep] <- lab(stats::p.adjust(p_perm, method = m))
      out[[paste0("classperm_", m)]] <- clp
    }
  }
  out
}

# Three-class labels for agreement with the Bayesian classification
bayes3 <- function(cls) {
  dplyr::recode(as.character(cls), "Hotspot (P>=0.8)" = "Hotspot",
                "Coldspot (P<=0.2)" = "Coldspot", "Not distinct" = "Not significant")
}
kappa3 <- function(a, b) round(cohen_kappa(
  factor(a, levels = c("Coldspot", "Not significant", "Hotspot")),
  factor(b, levels = c("Coldspot", "Not significant", "Hotspot"))), 3)

# ---- 3. Bayesian decision rules ---------------------------------------------------

classify_cutoff <- function(p, hi, lo) {
  as.character(ifelse(p >= hi, "Hotspot", ifelse(p <= lo, "Coldspot", "Not significant")))
}

# Bayesian FDR rule (Newton et al. 2004; Muller et al. 2006): declare the largest
# set of areas, taken in order of decreasing P(hot), whose average posterior
# probability of NOT being hot is <= alpha. Returns a logical vector.
bayes_fdr_select <- function(p, alpha) {
  o <- order(p, decreasing = TRUE)
  efdr <- cumsum(1 - p[o]) / seq_along(o)
  k <- max(c(0, which(efdr <= alpha)))
  sel <- logical(length(p)); if (k > 0) sel[o[seq_len(k)]] <- TRUE
  sel
}

# ---- 4. Generic model fitting (any areal unit, any graph) -----------------------

# Model data from cluster x age-group cells. `area` = column holding the area
# index (1..S). Column names match Topic 1 so posterior extraction is identical.
build_model_data <- function(cells, area, S) {
  age_levels <- levels(cells$agegrp)
  md <- cells |>
    dplyr::mutate(s = .data[[area]], t = match(year, YEARS),
                  st = (t - 1) * S + s, clust = clust_id,
                  y2008 = as.integer(year == 2008), y2014 = as.integer(year == 2014),
                  y2022 = as.integer(year == 2022))
  for (k in 2:length(age_levels)) md[[paste0("a", k)]] <- as.integer(md$agegrp == age_levels[k])
  md
}

# Structure matrices for a graph given as a neighbour list
graph_structures <- function(nb, T = length(YEARS)) {
  W  <- nb_to_adjacency(nb)
  Rs <- scale_structure(icar_structure(W))
  Rt <- scale_structure(rw1_structure(T))
  KH <- lapply(c(II = "II", III = "III", IV = "IV"), knorr_held, Rs = Rs, Rt = Rt)
  list(W = W, KH = KH)
}

# Fit one model. Same likelihood, priors and terms as 03_fit_models.R.
fit_area_model <- function(md, gs, interaction = "IV", outcome = "y_owob", urban = TRUE,
                           bym2_U = PRIOR_BYM2_U, cpo = FALSE) {
  e <- new.env(parent = globalenv())
  e$W <- gs$W; e$KH <- gs$KH
  e$hyper_bym2  <- list(prec = list(prior = "pc.prec", param = c(bym2_U, PRIOR_ALPHA)),
                        phi  = list(prior = "pc", param = PRIOR_PHI))
  e$hyper_clust <- list(prec = list(prior = "pc.prec", param = c(PRIOR_CLUST_U, PRIOR_ALPHA)))
  e$hyper_st    <- list(prec = list(prior = "pc.prec", param = c(PRIOR_ST_U, PRIOR_ALPHA)))
  age_terms <- grep("^a[0-9]+$", names(md), value = TRUE)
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
  INLA::inla(stats::as.formula(f, env = e), family = "binomial", Ntrials = md$n, data = md,
             control.compute = list(dic = TRUE, waic = TRUE, cpo = cpo, config = TRUE),
             control.predictor = list(compute = TRUE, link = 1),
             control.fixed = list(prec.intercept = 0.001, prec = 0.001),
             verbose = FALSE)
}

# Posterior prevalence for S areas x T surveys from any fitted model.
# q: S x T urban shares; returns list(prev = S x T x M array, est = data.frame).
estimates_area <- function(fit, interaction, S, q, age_w, nat_prev,
                           n_samples = N_POST_SAMPLES, seed = SEED, n_age = length(age_w)) {
  T <- length(YEARS)
  draws <- INLA::inla.posterior.sample(n_samples, fit, seed = seed)
  rn <- rownames(draws[[1]]$latent)
  lb <- function(name, n = NULL) {
    idx <- grep(paste0("^", gsub("([()])", "\\\\\\1", name), ":"), rn)
    if (!is.null(n)) idx <- idx[seq_len(n)]
    if (!length(idx)) return(NULL)
    sapply(draws, function(d) d$latent[idx, 1])
  }
  b0 <- as.numeric(lb("(Intercept)"))
  beta_yr <- rbind(0, lb("y2008"), lb("y2014"), lb("y2022"))
  beta_age <- do.call(rbind, c(list(rep(0, n_samples)),
                               lapply(paste0("a", 2:n_age), function(a) as.numeric(lb(a)))))
  urb <- lb("urban"); beta_urb <- if (is.null(urb)) rep(0, n_samples) else as.numeric(urb)
  u_s <- lb("s", n = S)
  st  <- if (interaction == "none") NULL else lb("st", n = S * T)
  sigma2_c <- 1 / sapply(draws, function(d) d$hyperpar[["Precision for clust"]])
  prev <- district_prevalence_draws(b0, beta_yr, beta_age, beta_urb, u_s, st, sigma2_c, age_w, q)
  est <- dplyr::bind_rows(lapply(seq_len(T), function(t) {
    pt <- matrix(prev[, t, ], nrow = S)
    sm <- summarise_draws(pt)
    p_ex <- rowMeans(pt > nat_prev[t])
    data.frame(area_id = seq_len(S), year = YEARS[t], sm, p_exceed_national = p_ex,
               p_exceed_abs = rowMeans(pt > ABS_THRESHOLD),
               class = classify_cutoff(p_ex, EXCEED_HI, EXCEED_LO))
  }))
  list(prev = prev, est = est)
}

# Urban-share matrix (S x T) for the districts, from the Topic 1 CSV
district_q <- function(districts) {
  us <- readr::read_csv(URBAN_SHARE_CSV, show_col_types = FALSE)
  if (!"year" %in% names(us)) us <- tidyr::crossing(us, year = YEARS)
  d <- sf::st_drop_geometry(districts)[, c("district_id", "district_code")]
  q <- matrix(NA_real_, nrow(d), length(YEARS))
  for (t in seq_along(YEARS)) {
    u <- us[us$year == YEARS[t], ]
    q[, t] <- u$urban_share[match(d$district_code, u$district_code)]
  }
  stopifnot(!anyNA(q)); q
}

# Persistence class from a district x year table of 3-class labels
persistence_from_classes <- function(df, id = "district_id", cls = "class") {
  df |> dplyr::group_by(.data[[id]]) |>
    dplyr::summarise(n_hot = sum(.data[[cls]] == "Hotspot"), n_cold = sum(.data[[cls]] == "Coldspot"),
                     .groups = "drop") |>
    dplyr::mutate(persistence = dplyr::case_when(
      n_hot >= PERSIST_MIN ~ "Persistent hotspot", n_cold >= PERSIST_MIN ~ "Persistent coldspot",
      n_hot >= 1 & n_cold == 0 ~ "Intermittent hotspot", n_cold >= 1 & n_hot == 0 ~ "Intermittent coldspot",
      n_hot >= 1 & n_cold >= 1 ~ "Switched", TRUE ~ "Never distinct"))
}

# ---- 5. GPS displacement ------------------------------------------------------------

# Re-displace cluster points following the DHS procedure (Burgert et al. 2013):
# random direction; random distance up to 2 km (urban) or 5 km (rural, 1% up to
# 10 km); redraw until the new point lies in the same constraining polygon.
# pts: sf POINTS with columns cluster, year, ur_gps ("U"/"R") and `poly_id`
# (row of `polys` that must contain the point). Returns sf POINTS (same order).
displace_points <- function(pts, polys, seed) {
  set.seed(seed)
  p_m <- sf::st_transform(pts, CRS_METRIC); polys_m <- sf::st_transform(sf::st_geometry(polys), CRS_METRIC)
  xy <- sf::st_coordinates(p_m)[, 1:2]
  n <- nrow(xy)
  urban <- toupper(substr(as.character(pts$ur_gps), 1, 1)) == "U"
  dmax <- ifelse(urban, DISP_MAX_URBAN,
                 ifelse(stats::runif(n) < 0.01, DISP_MAX_RURAL_1PCT, DISP_MAX_RURAL))
  new <- xy; ok <- rep(FALSE, n); tries <- 0
  while (any(!ok) && tries < DISP_MAX_TRIES) {
    i <- which(!ok); tries <- tries + 1
    ang <- stats::runif(length(i), 0, 2 * pi); dist <- stats::runif(length(i), 0, dmax[i])
    cand <- cbind(xy[i, 1] + dist * cos(ang), xy[i, 2] + dist * sin(ang))
    cand_sf <- sf::st_as_sf(data.frame(x = cand[, 1], y = cand[, 2]), coords = c("x", "y"), crs = CRS_METRIC)
    hits <- sf::st_intersects(cand_sf, polys_m)
    inside <- vapply(seq_along(i), function(k) pts$poly_id[i[k]] %in% hits[[k]], logical(1))
    new[i[inside], ] <- cand[inside, ]; ok[i[inside]] <- TRUE
  }
  # points that never landed inside (rare: tiny polygons) keep their position
  out <- sf::st_as_sf(data.frame(sf::st_drop_geometry(pts), x = new[, 1], y = new[, 2]),
                      coords = c("x", "y"), crs = CRS_METRIC)
  attr(out, "n_unmoved") <- sum(!ok)
  sf::st_transform(out, 4326)
}

# Assign points to districts (point-in-polygon, nearest district if outside all)
assign_district <- function(pts, districts) {
  pts <- sf::st_sf(.row_id = seq_len(nrow(pts)), geometry = sf::st_geometry(pts))
  districts <- sf::st_transform(districts[, "district_id"], sf::st_crs(pts))
  j <- sf::st_join(pts, districts, join = sf::st_within)
  j <- j[!duplicated(j$.row_id), ]
  j <- j[order(j$.row_id), ]
  miss <- is.na(j$district_id)
  if (any(miss)) j$district_id[miss] <- districts$district_id[sf::st_nearest_feature(j[miss, ], districts)]
  j$district_id
}

# ---- 6. Population per district (WorldPop, per survey year) ---------------------------

district_population <- function(districts) {
  out <- list()
  for (yr in YEARS) {
    wy <- WORLDPOP_YEAR[[as.character(yr)]]
    f <- file.path(DIR_WORLDPOP, sprintf("gha_ppp_%d_UNadj.tif", wy))
    if (!file.exists(f)) stop("WorldPop raster missing: ", f, " - run 02b_urban_shares.R first")
    r <- terra::rast(f)
    out[[as.character(yr)]] <- data.frame(
      district_id = districts$district_id, year = yr,
      pop = exactextractr::exact_extract(r, districts, "sum", progress = FALSE))
  }
  dplyr::bind_rows(out)
}
