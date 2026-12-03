# =============================================================================
# functions.R
# Helper functions for: Spatiotemporal mapping of women's overweight/obesity
# in Ghana, 2003-2022 (GDHS 2003, 2008, 2014, 2022)
# Sourced by every numbered script. Nothing here reads or writes data.
# =============================================================================

# ---- 1. General helpers ------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

expit <- function(x) 1 / (1 + exp(-x))

msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n")

# Return the first column name in `df` that matches any of `candidates`
# (case-insensitive). Used because shapefile / DHS column names vary by source.
pick_col <- function(df, candidates, required = TRUE) {
  nm <- names(df)
  hit <- nm[match(tolower(candidates), tolower(nm))]
  hit <- hit[!is.na(hit)]
  if (length(hit) == 0) {
    if (required) stop("None of these columns found: ",
                       paste(candidates, collapse = ", "),
                       "\nAvailable: ", paste(nm, collapse = ", "))
    return(NA_character_)
  }
  hit[1]
}

# Convert haven_labelled / factors to plain numeric
as_num <- function(x) as.numeric(haven::zap_labels(x))

# ---- 2. DHS anthropometry cleaning ------------------------------------------

# Clean women's BMI following DHS conventions.
#   v445 = BMI x 100 (flag codes 9998/9999; DHS treats 1200-6000 as valid)
#   v437 = weight kg x 10, v438 = height cm x 10 (fallback if v445 absent)
clean_bmi <- function(v445 = NULL, v437 = NULL, v438 = NULL) {
  n <- max(length(v445), length(v437), length(v438))
  bmi <- rep(NA_real_, n)
  if (!is.null(v445)) {
    b <- as_num(v445)
    ok <- !is.na(b) & b >= 1200 & b <= 6000
    bmi[ok] <- b[ok] / 100
  }
  if (!is.null(v437) && !is.null(v438)) {
    w <- as_num(v437) / 10; h <- as_num(v438) / 1000  # kg; v438 = cm x 10 -> metres
    okw <- !is.na(w) & w >= 20 & w <= 250
    okh <- !is.na(h) & h >= 1.0 & h <= 2.2
    calc <- ifelse(okw & okh, w / h^2, NA_real_)
    calc[!is.na(calc) & (calc < 12 | calc > 60)] <- NA_real_
    fill <- is.na(bmi) & !is.na(calc)
    bmi[fill] <- calc[fill]
  }
  bmi
}

# Women who gave birth in the 2 months before interview (DHS excludes them
# from BMI tabulations). Tries v222, then b19_01, then v008 - b3_01.
recent_birth_flag <- function(df) {
  out <- rep(FALSE, nrow(df))
  if ("v222" %in% names(df)) {
    x <- as_num(df$v222); out <- out | (!is.na(x) & x < 2)
  } else if ("b19_01" %in% names(df)) {
    x <- as_num(df$b19_01); out <- out | (!is.na(x) & x < 2)
  } else if (all(c("v008", "b3_01") %in% names(df))) {
    x <- as_num(df$v008) - as_num(df$b3_01); out <- out | (!is.na(x) & x < 2)
  } else {
    warning("No variable to identify recent births; none excluded.")
  }
  out
}

age_group_from_age <- function(age) {
  cut(age, breaks = c(15, 20, 25, 30, 35, 40, 45, 50), right = FALSE,
      labels = c("15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49"))
}

# ---- 3. Ghana regions: 16 (post-2018) -> 10 (pre-2019) -----------------------
# Lets every survey round be compared on the same regional geography.
region16_to_region10 <- function(r16) {
  r <- tolower(trimws(as.character(r16)))
  r <- gsub("\\s+region$", "", r)
  r <- gsub("[-_]", " ", r); r <- gsub("\\s+", " ", r)
  dplyr::case_when(
    r %in% c("ahafo", "bono", "bono east", "brong ahafo", "brong-ahafo") ~ "Brong-Ahafo",
    r %in% c("northern", "savannah", "north east", "north-east",
             "northern east", "northeast", "north eastern")                ~ "Northern",
    r %in% c("volta", "oti")                                              ~ "Volta",
    r %in% c("western", "western north")                                  ~ "Western",
    r %in% c("ashanti")                                                   ~ "Ashanti",
    r %in% c("central")                                                   ~ "Central",
    r %in% c("eastern")                                                   ~ "Eastern",
    r %in% c("greater accra")                                             ~ "Greater Accra",
    r %in% c("upper east")                                                ~ "Upper East",
    r %in% c("upper west")                                                ~ "Upper West",
    TRUE ~ NA_character_
  )
}

# ---- 4. Spatial structures ---------------------------------------------------

# Queen-contiguity neighbours; any district without neighbours (island) is
# linked to its nearest district by centroid distance so the ICAR graph is
# connected (required for one sum-to-zero constraint).
make_nb_connected <- function(shp) {
  nb <- spdep::poly2nb(shp, queen = TRUE)
  ncomp <- spdep::n.comp.nb(nb)
  if (ncomp$nc > 1) {
    msg("Graph has", ncomp$nc, "components; linking them to nearest neighbours.")
    cent <- sf::st_coordinates(sf::st_point_on_surface(sf::st_geometry(shp)))
    repeat {
      comp <- spdep::n.comp.nb(nb)$comp.id
      if (length(unique(comp)) == 1) break
      main <- as.integer(names(which.max(table(comp))))
      others <- which(comp != main)
      inmain <- which(comp == main)
      d <- as.matrix(dist(cent))[others, inmain, drop = FALSE]
      k <- which(d == min(d), arr.ind = TRUE)[1, ]
      i <- others[k[1]]; j <- inmain[k[2]]
      nb[[i]] <- sort(unique(c(setdiff(nb[[i]], 0L), j)))
      nb[[j]] <- sort(unique(c(setdiff(nb[[j]], 0L), i)))
    }
  }
  nb
}

nb_to_adjacency <- function(nb) {
  n <- length(nb)
  i <- rep(seq_len(n), lengths(nb))
  j <- unlist(nb)
  keep <- j > 0
  W <- Matrix::sparseMatrix(i = i[keep], j = j[keep], x = 1, dims = c(n, n))
  W <- (W + Matrix::t(W)) > 0
  Matrix::Matrix(W * 1, sparse = TRUE)
}

# ICAR structure matrix R = D - W
icar_structure <- function(W) {
  Matrix::Diagonal(x = Matrix::rowSums(W)) - W
}

# RW1 structure matrix for T equally spaced time points
rw1_structure <- function(T) {
  D <- diff(diag(T))
  Matrix::Matrix(t(D) %*% D, sparse = TRUE)
}

# Scale an intrinsic structure matrix so the geometric mean of the marginal
# variances is 1 (Sorbye & Rue 2014). Same idea as INLA::inla.scale.model,
# written out so it can be checked without INLA.
scale_structure <- function(R) {
  n <- nrow(R)
  Rd <- as.matrix(R)
  # generalised inverse under sum-to-zero constraint
  A <- matrix(1, 1, n)
  Rp <- Rd + t(A) %*% A          # add rank-1 term to make it invertible
  Sigma <- solve(Rp)
  # project onto constraint space
  Sigma <- Sigma - Sigma %*% t(A) %*% solve(A %*% Sigma %*% t(A)) %*% A %*% Sigma
  sf <- exp(mean(log(diag(Sigma))))
  Matrix::Matrix(Rd * sf, sparse = TRUE)
}

# Knorr-Held (2000) space-time interaction structures for S areas, T times.
# Index of interaction element = (t - 1) * S + s  (time-major blocks).
# Returns list(R = structure matrix, A = constraint matrix, rankdef = ...)
knorr_held <- function(type = c("I", "II", "III", "IV"), Rs, Rt) {
  type <- match.arg(type)
  S <- nrow(Rs); T <- nrow(Rt)
  Is <- Matrix::Diagonal(S); It <- Matrix::Diagonal(T)
  if (type == "I") {
    return(list(R = Matrix::Diagonal(S * T), A = NULL, rankdef = 0))
  }
  # sum over time = 0 for each area  (S constraints)
  A_time <- Matrix::kronecker(matrix(1, 1, T), Is)
  # sum over space = 0 for each time (T constraints)
  A_space <- Matrix::kronecker(It, matrix(1, 1, S))
  if (type == "II") {
    R <- Matrix::kronecker(Rt, Is); A <- A_time
  } else if (type == "III") {
    R <- Matrix::kronecker(It, Rs); A <- A_space
  } else {
    R <- Matrix::kronecker(Rt, Rs)
    A <- rbind(A_time, A_space)
    A <- A[-nrow(A), , drop = FALSE]   # one constraint is redundant
  }
  list(R = R, A = as.matrix(A), rankdef = nrow(A))
}

# ---- 5. Posterior summaries -------------------------------------------------

# Logit-normal mean correction for a cluster-level iid effect with variance
# sigma2 (Zeger, Liang & Albert 1988): E[expit(eta + e)] ~ expit(eta / c).
zeger_c <- function(sigma2) sqrt(1 + (16 * sqrt(3) / (15 * pi))^2 * sigma2)

# Given posterior draws, compute age-standardised, urban/rural-aggregated
# district-year prevalence.
# Arguments (each matrix has one column per posterior draw, M draws):
#   b0      : 1 x M intercept
#   beta_yr : T x M year effects (first row 0 = reference year)
#   beta_age: A x M age-group effects (first row 0 = reference group)
#   beta_urb: 1 x M urban effect (0 if model has no urban term)
#   u_s     : S x M district (BYM2 total) effects
#   st      : (S*T) x M interaction effects (time-major) or NULL
#   sigma2_c: length-M cluster-effect variance (0 to switch correction off)
#   age_w   : length-A age standard weights (sum to 1)
#   q       : S x T matrix of urban shares
# Returns array S x T x M of prevalences.
district_prevalence_draws <- function(b0, beta_yr, beta_age, beta_urb, u_s, st,
                                      sigma2_c, age_w, q) {
  S <- nrow(u_s); T <- nrow(beta_yr); M <- ncol(u_s); A <- nrow(beta_age)
  stopifnot(length(age_w) == A, all(dim(q) == c(S, T)))
  out <- array(NA_real_, dim = c(S, T, M))
  cfac <- zeger_c(sigma2_c)
  for (m in seq_len(M)) {
    for (t in seq_len(T)) {
      st_t <- if (is.null(st)) 0 else st[((t - 1) * S + 1):(t * S), m]
      base <- b0[m] + beta_yr[t, m] + u_s[, m] + st_t          # length S
      p_r <- 0; p_u <- 0
      for (a in seq_len(A)) {
        eta_r <- base + beta_age[a, m]
        eta_u <- eta_r + beta_urb[m]
        p_r <- p_r + age_w[a] * expit(eta_r / cfac[m])
        p_u <- p_u + age_w[a] * expit(eta_u / cfac[m])
      }
      out[, t, m] <- q[, t] * p_u + (1 - q[, t]) * p_r
    }
  }
  out
}

summarise_draws <- function(x, probs = c(0.025, 0.5, 0.975)) {
  qs <- apply(x, 1, stats::quantile, probs = probs, na.rm = TRUE)
  data.frame(mean = rowMeans(x), sd = apply(x, 1, stats::sd),
             lower = qs[1, ], median = qs[2, ], upper = qs[3, ])
}

# Richardson et al. (2004) decision rule on exceedance probabilities
classify_exceedance <- function(p_exceed, hi = 0.8, lo = 0.2) {
  factor(ifelse(p_exceed >= hi, "Hotspot (P>=0.8)",
                ifelse(p_exceed <= lo, "Coldspot (P<=0.2)", "Not distinct")),
         levels = c("Coldspot (P<=0.2)", "Not distinct", "Hotspot (P>=0.8)"))
}

# ---- 6. Getis-Ord Gi* --------------------------------------------------------

# Gi* for a numeric vector over polygons `shp` (rows aligned).
# NA values are dropped and the neighbour list rebuilt on the remaining areas.
gistar_table <- function(shp, value, id, alpha = 0.05) {
  keep <- !is.na(value)
  shp2 <- shp[keep, ]; v <- value[keep]
  nb <- spdep::poly2nb(shp2, queen = TRUE)
  nb_self <- spdep::include.self(nb)
  lw <- spdep::nb2listw(nb_self, style = "B", zero.policy = TRUE)
  z <- as.numeric(spdep::localG(v, lw, zero.policy = TRUE))
  p <- 2 * stats::pnorm(-abs(z))
  p_fdr <- stats::p.adjust(p, method = "BH")
  lab <- function(pp) factor(ifelse(pp < alpha & z > 0, "Hotspot",
                                    ifelse(pp < alpha & z < 0, "Coldspot", "Not significant")),
                             levels = c("Coldspot", "Not significant", "Hotspot"))
  out <- data.frame(id = id, gi_z = NA_real_, p = NA_real_, p_fdr = NA_real_)
  out$gi_z[keep] <- z; out$p[keep] <- p; out$p_fdr[keep] <- p_fdr
  out$class_raw <- factor(NA, levels = levels(lab(p)))
  out$class_fdr <- factor(NA, levels = levels(lab(p)))
  out$class_raw[keep] <- lab(p); out$class_fdr[keep] <- lab(p_fdr)
  out
}

# Cohen's kappa for two factors with the same levels
cohen_kappa <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  if (!any(ok)) return(NA_real_)
  lev <- union(levels(factor(a)), levels(factor(b)))
  a <- factor(as.character(a[ok]), levels = lev)
  b <- factor(as.character(b[ok]), levels = lev)
  tab <- table(a, b); n <- sum(tab)
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  if (is.na(pe) || pe >= 1) return(NA_real_)   # all in one class: kappa undefined
  (po - pe) / (1 - pe)
}
