# Monotone Cubic I-Splines / M-Splines (Ramsay 1988) and 1D Penalized B-Splines

#' Internal raw evaluator for cubic I-splines and quadratic M-spline derivatives
#'
#' Computes Ramsay (1988) cubic I-splines (order 4, degree 3) and their exact
#' derivatives, order-3 (degree 2) M-splines, on \code{[L, U]} using base
#' \code{splines::splineDesign}.
#'
#' @param y Numeric vector of evaluation points.
#' @param knots_b4 Full order-4 knot vector (4 copies of L, interior, 4 copies of U).
#' @param knots_b3 Full order-3 knot vector (3 copies of L, interior, 3 copies of U).
#' @param boundary Numeric vector of length 2 giving \code{c(L, U)}.
#' @param extrapolate Logical; if \code{TRUE}, uses linear C1 tail extrapolation
#'   outside \code{[L, U]} for finite \code{y}. If \code{FALSE} (default), clamps
#'   \code{I = 0, M = 0} for \code{y < L} and \code{I = 1, M = 0} for \code{y > U}.
#'
#' @return A list with \code{I}, \code{M} (\code{length(y) x J} matrices) and
#'   logical vector \code{out_of_range}.
#' @keywords internal
#' @noRd
cppo_eval_ispline_raw <- function(y, knots_b4, knots_b3, boundary,
                                  extrapolate = FALSE) {
  y <- as.numeric(y)
  n <- length(y)
  J <- length(knots_b3) - 3L
  L <- boundary[1L]
  U <- boundary[2L]

  I_mat <- matrix(0.0, nrow = n, ncol = J)
  M_mat <- matrix(0.0, nrow = n, ncol = J)
  out_of_range <- rep(FALSE, n)

  if (n == 0L) {
    return(list(I = I_mat, M = M_mat, out_of_range = out_of_range))
  }

  is_na <- is.na(y)
  in_range <- !is_na & (y >= L) & (y <= U)
  below <- !is_na & (y < L)
  above <- !is_na & (y > U)
  out_of_range <- below | above

  # M-spline normalization factor: 3 / (t_{j+3} - t_j) for order-3 knots
  denom <- knots_b3[seq_len(J) + 3L] - knots_b3[seq_len(J)]
  m_scale <- 3.0 / denom

  if (any(in_range)) {
    y_in <- y[in_range]
    n_in <- length(y_in)

    # Order-4 (cubic) B-splines: n_in x (J + 1)
    B4 <- splines::splineDesign(
      knots = knots_b4, x = y_in, ord = 4L, derivs = 0L, outer.ok = TRUE
    )

    # I_j(y) = sum_{l = j + 1}^{J + 1} B4[, l]  (reverse cumsum of cols 2..(J+1))
    I_in <- matrix(0.0, nrow = n_in, ncol = J)
    I_in[, J] <- B4[, J + 1L]
    if (J > 1L) {
      for (j in seq.int(J - 1L, 1L, by = -1L)) {
        I_in[, j] <- I_in[, j + 1L] + B4[, j + 1L]
      }
    }
    I_in[I_in < 0.0] <- 0.0
    I_in[I_in > 1.0] <- 1.0

    # Exact endpoint values
    at_L <- y_in == L
    at_U <- y_in == U
    if (any(at_L)) I_in[at_L, ] <- 0.0
    if (any(at_U)) I_in[at_U, ] <- 1.0

    # Exact derivative: order-3 M-splines M_j(y) = 3 / (t_{j+3} - t_j) * B3[, j]
    B3 <- splines::splineDesign(
      knots = knots_b3, x = y_in, ord = 3L, derivs = 0L, outer.ok = TRUE
    )
    M_in <- B3 * rep(m_scale, each = n_in)
    M_in[M_in < 0.0] <- 0.0

    I_mat[in_range, ] <- I_in
    M_mat[in_range, ] <- M_in
  }

  if (any(below)) {
    if (isTRUE(extrapolate)) {
      below_fin <- below & is.finite(y)
      if (any(below_fin)) {
        # At y = L: I(L) = 0, M_1(L) = m_scale[1], M_{j>1}(L) = 0
        I_mat[below_fin, 1L] <- m_scale[1L] * (y[below_fin] - L)
        M_mat[below_fin, 1L] <- m_scale[1L]
      }
    }
    # Default (!extrapolate) or y = -Inf already has I = 0, M = 0
  }

  if (any(above)) {
    I_mat[above, ] <- 1.0
    if (isTRUE(extrapolate)) {
      above_fin <- above & is.finite(y)
      if (any(above_fin)) {
        # At y = U: I(U) = 1, M_J(U) = m_scale[J], M_{j<J}(U) = 0
        I_mat[above_fin, J] <- 1.0 + m_scale[J] * (y[above_fin] - U)
        M_mat[above_fin, J] <- m_scale[J]
      }
    }
  }

  if (any(is_na)) {
    I_mat[is_na, ] <- NA_real_
    M_mat[is_na, ] <- NA_real_
  }

  list(I = I_mat, M = M_mat, out_of_range = out_of_range)
}

#' Deduplicate sorted knots keeping values separated by at least tol
#'
#' If \code{pin} is provided and present in \code{k}, ensures \code{pin} is
#' always retained over any nearby knot.
#'
#' @keywords internal
#' @noRd
cppo_dedup_knots <- function(k, tol, pin = NULL) {
  if (length(k) <= 1L) return(k)
  k <- sort(as.numeric(k))
  if (!is.null(pin) && is.finite(pin)) {
    # Drop any knot within tol of pin, then re-insert pin
    k <- k[abs(k - pin) > tol]
    k <- sort(c(k, as.numeric(pin)))
  }
  keep <- rep(TRUE, length(k))
  last_kept <- k[1L]
  for (i in seq.int(2L, length(k))) {
    if (k[i] - last_kept <= tol) {
      # If current knot is pin, drop the previous kept one instead
      if (!is.null(pin) && is.finite(pin) && abs(k[i] - pin) <= tol * 0.5) {
        prev_idx <- max(which(keep[seq_len(i - 1L)]))
        keep[prev_idx] <- FALSE
        last_kept <- k[i]
      } else {
        keep[i] <- FALSE
      }
    } else {
      last_kept <- k[i]
    }
  }
  k[keep]
}

#' Construct knot specification for cubic I-splines
#'
#' Places boundary knots at \code{window} when supplied or at the finite observed
#' range otherwise, pins an interior knot at \code{cutoff} when supplied and
#' strictly inside the boundary knots, and constructs \code{J = length(interior) + 3}
#' cubic I-spline basis functions targeting \code{df}.
#'
#' @param y_lo Numeric vector of lower bounds (\code{-Inf} for left-censored).
#' @param y_hi Numeric vector of upper bounds (\code{+Inf} for right-censored).
#' @param obs_type Integer vector of observation types:
#'   \code{0} = exact, \code{1} = left-censored, \code{2} = right-censored,
#'   \code{3} = interval-censored, \code{4} = uninformative.
#' @param df Target number of I-spline basis functions (integer >= 3, default 8L).
#'   Ignored when explicit \code{knots} are supplied.
#' @param cutoff Optional numeric scalar cutoff; pinned as an interior knot when
#'   strictly inside boundary knots and used as anchor when inside boundary knots.
#' @param window Optional numeric vector \code{c(L, U)} with \code{L < U} fixing
#'   the boundary knots.
#' @param knots Optional explicit numeric vector of interior knots.
#'
#' @return A list (\code{knot_spec}) containing \code{boundary}, \code{interior},
#'   \code{knots_b4}, \code{knots_b3}, \code{J}, \code{anchor}, \code{I_anchor},
#'   \code{window}, and \code{cutoff}.
#' @keywords internal
#' @noRd
cppo_make_knots <- function(y_lo, y_hi, obs_type, df = 8L, cutoff = NULL,
                            window = NULL, knots = NULL) {
  y_lo <- as.numeric(y_lo)
  y_hi <- as.numeric(y_hi)
  obs_type <- as.integer(obs_type)
  n <- length(obs_type)
  if (length(y_lo) != n || length(y_hi) != n) {
    stop("`y_lo`, `y_hi`, and `obs_type` must have the same length.", call. = FALSE)
  }

  if (!is.null(cutoff)) {
    if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff)) {
      stop("`cutoff` must be a single finite numeric value or NULL.", call. = FALSE)
    }
    cutoff <- as.numeric(cutoff)
  }

  # Collect finite observed values by type
  vals_exact <- y_lo[obs_type == 0L & is.finite(y_lo)]
  vals_left <- y_hi[obs_type == 1L & is.finite(y_hi)]
  vals_right <- y_lo[obs_type == 2L & is.finite(y_lo)]
  idx_int <- obs_type == 3L & is.finite(y_lo) & is.finite(y_hi)
  vals_int_lo <- y_lo[idx_int]
  vals_int_hi <- y_hi[idx_int]
  vals_int_mid <- 0.5 * (vals_int_lo + vals_int_hi)
  all_bounds <- c(vals_exact, vals_left, vals_right, vals_int_lo, vals_int_hi)

  # Boundary knots
  if (!is.null(window)) {
    if (!is.numeric(window) || length(window) != 2L ||
        any(!is.finite(window)) || window[1L] >= window[2L]) {
      stop("`window` must be a finite numeric vector c(L, U) with L < U.", call. = FALSE)
    }
    L <- as.numeric(window[1L])
    U <- as.numeric(window[2L])
  } else {
    if (length(all_bounds) == 0L) {
      stop("No finite outcome values available to determine boundary knots.", call. = FALSE)
    }
    L <- min(all_bounds)
    U <- max(all_bounds)
    if (L == U) {
      pad <- if (abs(L) > 0) 0.5 * abs(L) else 0.5
      if (pad > 0.5) pad <- 0.5
      L <- L - pad
      U <- U + pad
    }
  }

  span <- U - L
  tol_k <- 1e-8 * span

  pin_cutoff <- !is.null(cutoff) && (cutoff > L + tol_k) && (cutoff < U - tol_k)

  if (!is.null(knots)) {
    if (!is.numeric(knots) || any(!is.finite(knots))) {
      stop("`knots` must be a finite numeric vector or NULL.", call. = FALSE)
    }
    interior <- as.numeric(knots)
    interior <- interior[interior > L + tol_k & interior < U - tol_k]
    if (pin_cutoff) {
      interior <- c(interior, cutoff)
    }
    interior <- cppo_dedup_knots(interior, tol = tol_k, pin = if (pin_cutoff) cutoff else NULL)
  } else {
    if (!is.numeric(df) || length(df) != 1L || !is.finite(df) || df < 3) {
      stop("`df` must be a single integer >= 3.", call. = FALSE)
    }
    df_int <- as.integer(round(df))
    n_int <- max(0L, df_int - 3L)

    # Interior candidate data
    obs_in <- vals_exact[vals_exact > L + tol_k & vals_exact < U - tol_k]
    if (length(unique(obs_in)) < max(n_int + 1L, 3L)) {
      obs_supp <- c(vals_exact, vals_left, vals_right, vals_int_mid)
      obs_in <- obs_supp[obs_supp > L + tol_k & obs_supp < U - tol_k]
    }

    if (n_int == 0L) {
      interior <- if (pin_cutoff) cutoff else numeric(0)
    } else if (pin_cutoff) {
      if (n_int == 1L) {
        interior <- cutoff
      } else {
        probs <- seq_len(n_int) / (n_int + 1.0)
        if (length(obs_in) > 0L) {
          cand <- as.numeric(stats::quantile(obs_in, probs = probs, names = FALSE, type = 7L))
        } else {
          cand <- seq(L, U, length.out = n_int + 2L)[-c(1L, n_int + 2L)]
        }
        cand <- cand[cand > L + tol_k & cand < U - tol_k]
        if (length(cand) >= n_int) {
          drop_i <- which.min(abs(cand - cutoff))
          cand <- cand[-drop_i]
        }
        interior <- cppo_dedup_knots(c(cand, cutoff), tol = tol_k, pin = cutoff)
      }
    } else {
      probs <- seq_len(n_int) / (n_int + 1.0)
      if (length(obs_in) > 0L) {
        cand <- as.numeric(stats::quantile(obs_in, probs = probs, names = FALSE, type = 7L))
      } else {
        cand <- seq(L, U, length.out = n_int + 2L)[-c(1L, n_int + 2L)]
      }
      cand <- cand[cand > L + tol_k & cand < U - tol_k]
      interior <- cppo_dedup_knots(cand, tol = tol_k)
    }
  }

  knots_b4 <- c(rep(L, 4L), interior, rep(U, 4L))
  knots_b3 <- c(rep(L, 3L), interior, rep(U, 3L))
  J <- length(interior) + 3L

  # Anchor point
  if (!is.null(cutoff) && cutoff >= L && cutoff <= U) {
    anchor <- cutoff
  } else {
    obs_anc <- c(vals_exact, vals_left, vals_right, vals_int_mid)
    obs_anc <- obs_anc[obs_anc >= L & obs_anc <= U]
    if (length(obs_anc) > 0L) {
      anchor <- as.numeric(stats::median(obs_anc))
    } else {
      anchor <- 0.5 * (L + U)
    }
  }

  I_anchor <- as.numeric(
    cppo_eval_ispline_raw(anchor, knots_b4, knots_b3, c(L, U), extrapolate = FALSE)$I
  )

  list(
    boundary = c(L, U),
    interior = interior,
    knots_b4 = knots_b4,
    knots_b3 = knots_b3,
    J = as.integer(J),
    anchor = anchor,
    I_anchor = I_anchor,
    window = if (!is.null(window)) c(L, U) else NULL,
    cutoff = cutoff
  )
}

#' Evaluate cubic I-spline and M-spline basis matrices
#'
#' @param y Numeric vector of evaluation points.
#' @param knot_spec Knot specification returned by \code{cppo_make_knots()}.
#' @param anchor Numeric scalar anchor point (defaults to \code{knot_spec$anchor}).
#' @param extrapolate Logical; passed to \code{cppo_eval_ispline_raw()}.
#'
#' @return A list with \code{I}, \code{It} (\code{I(y) - I(anchor)}), \code{M},
#'   and logical vector \code{out_of_range}.
#' @keywords internal
#' @noRd
cppo_eval_ispline <- function(y, knot_spec, anchor = knot_spec$anchor,
                              extrapolate = FALSE) {
  res <- cppo_eval_ispline_raw(
    y = y,
    knots_b4 = knot_spec$knots_b4,
    knots_b3 = knot_spec$knots_b3,
    boundary = knot_spec$boundary,
    extrapolate = extrapolate
  )

  if (!is.null(knot_spec$I_anchor) &&
      length(anchor) == 1L &&
      isTRUE(all.equal(as.numeric(anchor), as.numeric(knot_spec$anchor), tolerance = 0)) &&
      !isTRUE(extrapolate)) {
    I_anc <- knot_spec$I_anchor
  } else {
    I_anc <- as.numeric(
      cppo_eval_ispline_raw(
        y = anchor,
        knots_b4 = knot_spec$knots_b4,
        knots_b3 = knot_spec$knots_b3,
        boundary = knot_spec$boundary,
        extrapolate = extrapolate
      )$I
    )
  }

  n <- nrow(res$I)
  if (n > 0L) {
    It <- res$I - rep(I_anc, each = n)
  } else {
    It <- res$I
  }

  list(
    I = res$I,
    It = It,
    M = res$M,
    out_of_range = res$out_of_range
  )
}

#' Internal raw cubic B-spline evaluator with linear tail extrapolation
#'
#' @keywords internal
#' @noRd
cppo_eval_bspline_raw <- function(x, knots_all, boundary, B_L, dB_L, B_U, dB_U) {
  x <- as.numeric(x)
  n <- length(x)
  K_raw <- length(knots_all) - 4L
  L <- boundary[1L]
  U <- boundary[2L]

  B <- matrix(0.0, nrow = n, ncol = K_raw)
  if (n == 0L) return(B)

  is_na <- is.na(x)
  in_range <- !is_na & (x >= L) & (x <= U)
  below <- !is_na & (x < L)
  above <- !is_na & (x > U)

  if (any(in_range)) {
    B[in_range, ] <- splines::splineDesign(
      knots = knots_all, x = x[in_range], ord = 4L, derivs = 0L, outer.ok = TRUE
    )
  }
  if (any(below)) {
    dx <- x[below] - L
    B[below, ] <- rep(B_L, each = length(dx)) + outer(dx, dB_L)
  }
  if (any(above)) {
    dx <- x[above] - U
    B[above, ] <- rep(B_U, each = length(dx)) + outer(dx, dB_U)
  }
  if (any(is_na)) {
    B[is_na, ] <- NA_real_
  }

  B
}

#' Construct a 1D penalized cubic B-spline basis with sum-to-zero constraint
#'
#' Builds a cubic B-spline basis of raw dimension \code{k} (with \code{k - 4}
#' interior knots), absorbs a sum-to-zero identifiability constraint via QR
#' projection so the resulting \code{k - 1} columns are orthogonal to the
#' intercept, and constructs a normalized 2nd-difference roughness penalty
#' \code{S} of dimension \code{(k - 1) x (k - 1)} and rank \code{k - 2}
#' (nullspace = linear trend).
#'
#' @param x Numeric covariate vector.
#' @param k Integer raw B-spline basis dimension (>= 4L, default 8L).
#'   The constrained basis has \code{k - 1} columns and penalty rank \code{k - 2}.
#'
#' @return A smooth specification list with \code{X} (constrained basis matrix),
#'   \code{S} (normalized symmetric PSD penalty matrix with \code{mean(diag(S)) == 1}),
#'   \code{rank_S} (integer rank of \code{S}), \code{log_det_S} (log pseudo-determinant
#'   of \code{S}), and knot/projection metadata for \code{cppo_eval_smooth_1d()}.
#' @keywords internal
#' @noRd
cppo_make_smooth_1d <- function(x, k = 8L) {
  x <- as.numeric(x)
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 4) {
    stop("`k` must be a single integer >= 4.", call. = FALSE)
  }
  k_int <- as.integer(round(k))

  x_fin <- x[is.finite(x)]
  if (length(x_fin) < 2L) {
    stop("At least 2 finite values are required to build a 1D smooth.", call. = FALSE)
  }

  L <- min(x_fin)
  U <- max(x_fin)
  if (L == U) {
    stop("Covariate for 1D smooth is constant; cannot build spline basis.", call. = FALSE)
  }
  span <- U - L
  tol_k <- 1e-8 * span

  n_int <- k_int - 4L
  if (n_int > 0L) {
    probs <- seq_len(n_int) / (n_int + 1.0)
    cand <- as.numeric(stats::quantile(x_fin, probs = probs, names = FALSE, type = 7L))
    cand <- cand[cand > L + tol_k & cand < U - tol_k]
    interior <- cppo_dedup_knots(cand, tol = tol_k)
    if (length(interior) < n_int) {
      # Fallback to uniform interior knots if heavy ties collapsed quantiles
      u_cand <- seq(L, U, length.out = n_int + 2L)[-c(1L, n_int + 2L)]
      interior <- cppo_dedup_knots(u_cand, tol = tol_k)
    }
  } else {
    interior <- numeric(0)
  }

  knots_all <- c(rep(L, 4L), interior, rep(U, 4L))
  K_raw <- length(interior) + 4L

  # Endpoint values and derivatives for smooth linear tail extrapolation
  B_L <- as.numeric(splines::splineDesign(knots_all, L, ord = 4L, derivs = 0L, outer.ok = TRUE))
  dB_L <- as.numeric(splines::splineDesign(knots_all, L, ord = 4L, derivs = 1L, outer.ok = TRUE))
  B_U <- as.numeric(splines::splineDesign(knots_all, U, ord = 4L, derivs = 0L, outer.ok = TRUE))
  dB_U <- as.numeric(splines::splineDesign(knots_all, U, ord = 4L, derivs = 1L, outer.ok = TRUE))

  B <- cppo_eval_bspline_raw(x, knots_all, c(L, U), B_L, dB_L, B_U, dB_U)

  # Sum-to-zero constraint on finite training rows: colMeans(B_fin) %*% gamma = 0
  B_fin <- B[is.finite(x), , drop = FALSE]
  c_vec <- colMeans(B_fin)
  qr_c <- qr(matrix(c_vec, ncol = 1L))
  Z_con <- qr.Q(qr_c, complete = TRUE)[, -1L, drop = FALSE]

  X_s <- B %*% Z_con

  # Exact integrated squared 2nd derivative roughness penalty:
  # S_raw[i, j] = integral_L^U B''_i(x) B''_j(x) dx.
  # Since B''_i(x) is piecewise linear on each knot interval, B''_i * B''_j is
  # piecewise quadratic and 2-point Gauss-Legendre quadrature is exact to machine precision.
  u_knots <- c(L, interior, U)
  n_seg <- length(u_knots) - 1L
  a_seg <- u_knots[seq_len(n_seg)]
  b_seg <- u_knots[seq_len(n_seg) + 1L]
  mid_seg <- 0.5 * (a_seg + b_seg)
  half_seg <- 0.5 * (b_seg - a_seg)
  gl_off <- half_seg / sqrt(3.0)
  x_quad <- c(mid_seg - gl_off, mid_seg + gl_off)
  w_quad <- c(half_seg, half_seg)

  B2 <- splines::splineDesign(
    knots = knots_all, x = x_quad, ord = 4L, derivs = 2L, outer.ok = TRUE
  )
  S_raw <- crossprod(B2, w_quad * B2)
  S_con <- crossprod(Z_con, S_raw %*% Z_con)
  S_con <- 0.5 * (S_con + t(S_con))

  # Normalize so mean(diag(S)) == 1
  scale_S <- mean(diag(S_con))
  if (scale_S > 0) {
    S <- S_con / scale_S
  } else {
    S <- S_con
  }
  S <- 0.5 * (S + t(S))

  # Rank and log pseudo-determinant of S
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  ev_pos <- ev[ev > max(ev) * 1e-12]
  rank_S <- as.integer(length(ev_pos))
  log_det_S <- if (rank_S > 0L) sum(log(ev_pos)) else 0.0

  list(
    X = X_s,
    S = S,
    rank_S = rank_S,
    log_det_S = log_det_S,
    k = as.integer(K_raw),
    ncol = as.integer(ncol(X_s)),
    boundary = c(L, U),
    interior = interior,
    knots_all = knots_all,
    Z_con = Z_con,
    B_L = B_L,
    dB_L = dB_L,
    B_U = B_U,
    dB_U = dB_U
  )
}

#' Evaluate a 1D smooth specification at new covariate values
#'
#' @param x_new Numeric vector of new covariate values.
#' @param spec Smooth specification list returned by \code{cppo_make_smooth_1d()}.
#'
#' @return A numeric matrix with \code{length(x_new)} rows and \code{spec$ncol} columns.
#' @keywords internal
#' @noRd
cppo_eval_smooth_1d <- function(x_new, spec) {
  B_new <- cppo_eval_bspline_raw(
    x = x_new,
    knots_all = spec$knots_all,
    boundary = spec$boundary,
    B_L = spec$B_L,
    dB_L = spec$dB_L,
    B_U = spec$B_U,
    dB_U = spec$dB_U
  )
  B_new %*% spec$Z_con
}
