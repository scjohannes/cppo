# S3 Methods, Fast Vectorized Posterior Predictions, and Ecosystem Integration
# (`insight`, `marginaleffects`, `posterior`) for `bcppo` objects.

# ---- Internal draw-selection and summarization helpers ----

bcppo_validate_prob <- function(prob, arg = "prob") {
  if (!is.numeric(prob) || length(prob) != 1L || !is.finite(prob) ||
      prob <= 0 || prob >= 1) {
    rlang::abort(paste0("`", arg, "` must be a single finite number strictly between 0 and 1."))
  }
  as.numeric(prob)
}

bcppo_prob_bounds <- function(prob = 0.95, style = c("Q", "ci", "pct")) {
  style <- match.arg(style)
  prob <- bcppo_validate_prob(prob)
  alpha <- 0.5 * (1.0 - prob)
  q_probs <- c(alpha, 1.0 - alpha)
  if (style == "Q") {
    pct <- format(100.0 * q_probs, trim = TRUE, digits = 4L)
    labels <- paste0("Q", pct)
  } else if (style == "ci") {
    p_lbl <- format(100.0 * prob, trim = TRUE, digits = 4L)
    labels <- c(paste0("l-", p_lbl, "% CI"), paste0("u-", p_lbl, "% CI"))
  } else {
    pct <- format(100.0 * q_probs, trim = TRUE, digits = 3L)
    labels <- paste0(pct, " %")
  }
  list(prob = prob, probs = q_probs, labels = labels)
}

bcppo_select_draws <- function(object, ndraws = NULL, draw_ids = NULL) {
  S <- nrow(object$draws_theta)
  if (S < 1L) {
    rlang::abort("`bcppo` object contains no posterior draws.")
  }
  if (!is.null(draw_ids)) {
    if (!is.numeric(draw_ids) || length(draw_ids) < 1L || any(!is.finite(draw_ids)) ||
        any(draw_ids != floor(draw_ids)) || any(draw_ids < 1L) || any(draw_ids > S)) {
      rlang::abort(paste0("`draw_ids` must be integer indices in 1..", S, "."))
    }
    return(as.integer(draw_ids))
  }
  if (!is.null(ndraws)) {
    if (!is.numeric(ndraws) || length(ndraws) != 1L || !is.finite(ndraws) ||
        ndraws < 1 || ndraws != floor(ndraws)) {
      rlang::abort("`ndraws` must be a single positive integer.")
    }
    ndraws <- as.integer(ndraws)
    if (ndraws >= S) {
      return(seq_len(S))
    }
    # Deterministic evenly spaced thinning across all chains
    return(as.integer(round(seq(1.0, as.numeric(S), length.out = ndraws))))
  }
  seq_len(S)
}

# Summarize an S x K matrix of posterior draws into a K x 4 matrix
# with columns: Estimate, Est.Error, Q_lo, Q_hi (handling all-NA columns safely).
bcppo_summarize_draws_mat <- function(mat, prob = 0.95, style = "Q") {
  pb <- bcppo_prob_bounds(prob, style = style)
  K <- ncol(mat)
  out <- matrix(
    NA_real_,
    nrow = K,
    ncol = 4L,
    dimnames = list(colnames(mat), c("Estimate", "Est.Error", pb$labels))
  )
  if (K == 0L) {
    return(out)
  }

  has_fin <- colSums(!is.na(mat)) > 0L
  if (!any(has_fin)) {
    return(out)
  }

  sub <- mat[, has_fin, drop = FALSE]
  est <- colMeans(sub, na.rm = TRUE)
  sd_v <- apply(sub, 2L, stats::sd, na.rm = TRUE)
  qs <- apply(sub, 2L, stats::quantile, probs = pb$probs, na.rm = TRUE, names = FALSE)
  if (is.null(dim(qs))) {
    qs <- matrix(qs, nrow = 2L, ncol = ncol(sub))
  }

  out[has_fin, 1L] <- est
  out[has_fin, 2L] <- sd_v
  out[has_fin, 3L] <- qs[1L, ]
  out[has_fin, 4L] <- qs[2L, ]
  out
}

# ---- Internal unique-Z basis evaluator for fast vectorized draw predictions ----

# Deduplicate rows of Z (handling NA rows cleanly) so binary/categorical non_po
# terms (e.g. non_po = ~ arm) only evaluate exp(eta + Z*d) on U << n_new rows.
bcppo_unique_Z <- function(Z) {
  n <- nrow(Z)
  K <- ncol(Z)
  if (K == 0L || n == 0L) {
    return(list(U = 0L, Z_u = Z, map = integer(n), na_row = rep(FALSE, n)))
  }
  na_row <- rowSums(is.na(Z)) > 0L
  ok_idx <- which(!na_row)
  if (length(ok_idx) == 0L) {
    return(list(
      U = 0L,
      Z_u = Z[0L, , drop = FALSE],
      map = rep(NA_integer_, n),
      na_row = na_row
    ))
  }
  Z_ok <- Z[ok_idx, , drop = FALSE]
  if (K == 1L) {
    keys <- Z_ok[, 1L]
  } else {
    keys <- do.call(paste, c(unname(as.data.frame(Z_ok)), list(sep = "\r")))
  }
  first <- !duplicated(keys)
  Z_u <- Z_ok[first, , drop = FALSE]
  map <- rep(NA_integer_, n)
  map[ok_idx] <- match(keys, keys[first])
  list(U = nrow(Z_u), Z_u = Z_u, map = map, na_row = na_row)
}

# Precompute W_list[[j]] (S x U) for j = 1..J on unique Z rows Z_u (U x K_npo).
bcppo_eval_W_unique <- function(draws_eta, draws_d, Z_u, J, K_npo) {
  S <- nrow(draws_eta)
  U <- nrow(Z_u)
  W_list <- vector("list", J)
  if (U == 0L) {
    for (j in seq_len(J)) {
      W_list[[j]] <- matrix(numeric(0L), nrow = S, ncol = 0L)
    }
    return(W_list)
  }
  for (j in seq_len(J)) {
    cols_j <- (seq_len(K_npo) - 1L) * J + j
    log_wj <- draws_eta[, j] + tcrossprod(draws_d[, cols_j, drop = FALSE], Z_u)
    W_list[[j]] <- exp(pmin(pmax(log_wj, -500.0), 500.0))
  }
  W_list
}

# Combine W_list[[j]] (S x U) with a length-J basis vector b_vec and expand to
# all n_new observations via z_info$map (returning S x n_new).
bcppo_combine_W_basis <- function(W_list, b_vec, z_info, S, n_new) {
  U <- z_info$U
  if (U == 0L) {
    return(matrix(NA_real_, nrow = S, ncol = n_new))
  }
  acc_u <- matrix(0.0, nrow = S, ncol = U)
  nz <- which(b_vec != 0.0)
  for (j in nz) {
    acc_u <- acc_u + b_vec[j] * W_list[[j]]
  }
  if (!any(z_info$na_row)) {
    return(acc_u[, z_info$map, drop = FALSE])
  }
  out <- matrix(NA_real_, nrow = S, ncol = n_new)
  ok <- !z_info$na_row
  out[, ok] <- acc_u[, z_info$map[ok], drop = FALSE]
  out
}

# ---- Core vectorized posterior prediction engine ----

#' Compute posterior prediction draws from a bcppo model
#'
#' Fast vectorized evaluator returning raw posterior draws of CDF, survival,
#' density, mean, quantile, or linear predictor targets for `newdata`. Uses
#' strict-PO `gemv` fast paths and unique-`Z` deduplication for non-PO terms.
#'
#' @keywords internal
#' @noRd
bcppo_predict_draws <- function(
  object,
  newdata = NULL,
  type = c("cdf", "survival", "mean", "quantile", "prob", "lp", "response", "density"),
  cutoff = object$cutoff,
  probs = 0.5,
  re_form = NULL,
  ndraws = NULL,
  draw_ids = NULL
) {
  type <- match.arg(type)
  if (type %in% c("prob", "response")) {
    type <- "cdf"
  }

  idx_s <- bcppo_select_draws(object, ndraws = ndraws, draw_ids = draw_ids)
  S <- length(idx_s)

  des_new <- cppo_predict_design(object, newdata, re_form = re_form)
  X_lp <- des_new$X_lp
  Z <- des_new$Z
  n_new <- nrow(X_lp)

  P_lp <- object$P_lp
  J <- object$J
  K_npo <- object$K_npo

  draws_beta <- object$draws_theta[idx_s, seq_len(P_lp), drop = FALSE]
  LP <- tcrossprod(draws_beta, X_lp)

  if (type == "lp") {
    return(LP)
  }

  draws_eta <- object$draws_theta[idx_s, (P_lp + 1L):(P_lp + J), drop = FALSE]
  draws_d <- if (K_npo > 0L) {
    object$draws_theta[idx_s, (P_lp + J + 1L):object$P, drop = FALSE]
  } else {
    NULL
  }

  ks <- object$knot_spec
  L_k <- ks$boundary[1L]
  U_k <- ks$boundary[2L]

  # ---- cdf / survival / density ----
  if (type %in% c("cdf", "survival", "density")) {
    if (is.null(cutoff)) {
      rlang::abort(paste0(
        "`cutoff` must be supplied in `bcppo()` or `predict()` for `type = '",
        type, "'`."
      ))
    }
    if (!is.numeric(cutoff) || length(cutoff) < 1L || any(!is.finite(cutoff))) {
      rlang::abort("`cutoff` must be a finite numeric scalar or vector.")
    }
    cutoff <- as.numeric(cutoff)
    M <- length(cutoff)
    cppo_warn_cutoff_range(object, cutoff)

    out_win <- rep(FALSE, M)
    if (!is.null(object$window)) {
      out_win <- (cutoff < object$window[1L]) | (cutoff > object$window[2L])
      if (any(out_win)) {
        rlang::warn(paste0(
          "Requested `cutoff` value(s) outside the fitted window [",
          format(object$window[1L]), ", ", format(object$window[2L]),
          "] are unidentified and returned as NA."
        ))
      }
    }

    ev <- cppo_eval_ispline(cutoff, ks)
    It_c <- ev$It
    M_c <- ev$M

    res_arr <- array(NA_real_, dim = c(S, n_new, M))
    dimnames(res_arr) <- list(NULL, NULL, paste0("y=", format(cutoff)))

    if (K_npo == 0L) {
      W_base <- exp(pmin(pmax(draws_eta, -500.0), 500.0))
      base_It <- tcrossprod(W_base, It_c)
      base_M <- if (type == "density") tcrossprod(W_base, M_c) else NULL

      for (m in seq_len(M)) {
        if (out_win[m]) {
          next
        }
        H_m <- -LP + base_It[, m]
        if (type == "cdf") {
          res_arr[, , m] <- stats::plogis(H_m)
        } else if (type == "survival") {
          res_arr[, , m] <- stats::plogis(-H_m)
        } else {
          res_arr[, , m] <- stats::plogis(H_m) * stats::plogis(-H_m) * base_M[, m]
        }
      }
    } else {
      z_info <- bcppo_unique_Z(Z)
      # Chunk draws when S * U is large (continuous non_po) to bound peak RAM
      U_eff <- max(1L, z_info$U)
      chunk_s <- max(1L, as.integer(floor(2000000L / U_eff)))
      starts <- seq.int(1L, S, by = chunk_s)

      for (s0 in starts) {
        s1 <- min(S, s0 + chunk_s - 1L)
        s_idx <- s0:s1
        s_len <- length(s_idx)
        W_list <- bcppo_eval_W_unique(
          draws_eta = draws_eta[s_idx, , drop = FALSE],
          draws_d = draws_d[s_idx, , drop = FALSE],
          Z_u = z_info$Z_u,
          J = J,
          K_npo = K_npo
        )
        LP_sub <- LP[s_idx, , drop = FALSE]

        for (m in seq_len(M)) {
          if (out_win[m]) {
            next
          }
          it_term <- bcppo_combine_W_basis(W_list, It_c[m, ], z_info, s_len, n_new)
          H_m <- -LP_sub + it_term
          if (type == "cdf") {
            res_arr[s_idx, , m] <- stats::plogis(H_m)
          } else if (type == "survival") {
            res_arr[s_idx, , m] <- stats::plogis(-H_m)
          } else {
            m_term <- bcppo_combine_W_basis(W_list, M_c[m, ], z_info, s_len, n_new)
            res_arr[s_idx, , m] <- stats::plogis(H_m) * stats::plogis(-H_m) * m_term
          }
        }
      }
    }

    if (M == 1L) {
      return(matrix(res_arr[, , 1L], nrow = S, ncol = n_new))
    }
    return(res_arr)
  }

  # ---- mean ----
  if (type == "mean") {
    if (!is.null(object$window)) {
      rlang::abort(
        "`predict(..., type = 'mean')` is not identified under `window = c(L, U)` because tails outside `[L, U]` are censored."
      )
    }
    q_rule <- cppo_composite_gl(L_k, U_k, interior = ks$interior, n_total = 48L)
    It_q <- cppo_eval_ispline(q_rule$nodes, ks)$It
    wt_q <- q_rule$weights
    n_q <- length(wt_q)

    mean_mat <- matrix(L_k, nrow = S, ncol = n_new)
    if (K_npo == 0L) {
      W_base <- exp(pmin(pmax(draws_eta, -500.0), 500.0))
      base_It <- tcrossprod(W_base, It_q)
      for (q in seq_len(n_q)) {
        mean_mat <- mean_mat + wt_q[q] * stats::plogis(LP - base_It[, q])
      }
    } else {
      z_info <- bcppo_unique_Z(Z)
      U_eff <- max(1L, z_info$U)
      chunk_s <- max(1L, as.integer(floor(2000000L / U_eff)))
      starts <- seq.int(1L, S, by = chunk_s)

      for (s0 in starts) {
        s1 <- min(S, s0 + chunk_s - 1L)
        s_idx <- s0:s1
        s_len <- length(s_idx)
        W_list <- bcppo_eval_W_unique(
          draws_eta = draws_eta[s_idx, , drop = FALSE],
          draws_d = draws_d[s_idx, , drop = FALSE],
          Z_u = z_info$Z_u,
          J = J,
          K_npo = K_npo
        )
        LP_sub <- LP[s_idx, , drop = FALSE]
        acc <- matrix(L_k, nrow = s_len, ncol = n_new)
        for (q in seq_len(n_q)) {
          it_term <- bcppo_combine_W_basis(W_list, It_q[q, ], z_info, s_len, n_new)
          acc <- acc + wt_q[q] * stats::plogis(LP_sub - it_term)
        }
        mean_mat[s_idx, ] <- acc
      }
    }
    return(mean_mat)
  }

  # ---- quantile ----
  if (!is.numeric(probs) || length(probs) < 1L || any(!is.finite(probs)) ||
      any(probs <= 0) || any(probs >= 1)) {
    rlang::abort("`probs` must be finite numeric value(s) strictly in (0, 1).")
  }
  probs <- as.numeric(probs)
  Q <- length(probs)
  h_targets <- stats::qlogis(probs)
  ev_bnd <- cppo_eval_ispline(c(L_k, U_k), ks)$It
  tol_y <- 1e-12 * max(1.0, U_k - L_k)

  out_arr <- array(NA_real_, dim = c(S, n_new, Q))
  dimnames(out_arr) <- list(NULL, NULL, paste0("q", format(probs)))

  z_info <- if (K_npo > 0L) bcppo_unique_Z(Z) else NULL
  chunk_s <- max(1L, as.integer(floor(50000L / max(1L, n_new))))
  starts <- seq.int(1L, S, by = chunk_s)
  any_oob <- FALSE

  for (s0 in starts) {
    s1 <- min(S, s0 + chunk_s - 1L)
    s_idx <- s0:s1
    s_len <- length(s_idx)
    N_blk <- s_len * n_new

    LP_sub <- LP[s_idx, , drop = FALSE]
    lp_vec <- as.numeric(LP_sub)

    # Build W_blk (N_blk x J) aligned with column-major as.numeric(LP_sub)
    W_blk <- matrix(NA_real_, nrow = N_blk, ncol = J)
    if (K_npo == 0L) {
      W_base <- exp(pmin(pmax(draws_eta[s_idx, , drop = FALSE], -500.0), 500.0))
      for (j in seq_len(J)) {
        W_blk[, j] <- rep(W_base[, j], times = n_new)
      }
    } else {
      W_list <- bcppo_eval_W_unique(
        draws_eta = draws_eta[s_idx, , drop = FALSE],
        draws_d = draws_d[s_idx, , drop = FALSE],
        Z_u = z_info$Z_u,
        J = J,
        K_npo = K_npo
      )
      if (z_info$U > 0L) {
        ok_z <- !z_info$na_row
        for (j in seq_len(J)) {
          if (all(ok_z)) {
            W_blk[, j] <- as.numeric(W_list[[j]][, z_info$map, drop = FALSE])
          } else {
            tmp <- matrix(NA_real_, nrow = s_len, ncol = n_new)
            tmp[, ok_z] <- W_list[[j]][, z_info$map[ok_z], drop = FALSE]
            W_blk[, j] <- as.numeric(tmp)
          }
        }
      }
    }

    h_L <- -lp_vec + as.numeric(W_blk %*% ev_bnd[1L, ])
    h_U <- -lp_vec + as.numeric(W_blk %*% ev_bnd[2L, ])

    for (q in seq_len(Q)) {
      ht <- h_targets[q]
      valid <- !is.na(h_L) & !is.na(h_U)
      in_range <- valid & (ht >= h_L) & (ht <= h_U)
      if (any(valid & !in_range)) {
        any_oob <- TRUE
      }
      idx <- which(in_range)
      if (length(idx) == 0L) {
        next
      }

      lo <- rep(L_k, length(idx))
      hi <- rep(U_k, length(idx))
      y_cur <- rep(0.5 * (L_k + U_k), length(idx))
      lp_a <- lp_vec[idx]
      W_a <- W_blk[idx, , drop = FALSE]

      at_L <- abs(ht - h_L[idx]) < 1e-12
      at_U <- abs(ht - h_U[idx]) < 1e-12
      y_cur[at_L] <- L_k
      y_cur[at_U] <- U_k
      active <- which(!(at_L | at_U))

      for (iter in seq_len(60L)) {
        if (length(active) == 0L) {
          break
        }
        ev_a <- cppo_eval_ispline(y_cur[active], ks)
        h_val <- -lp_a[active] + rowSums(W_a[active, , drop = FALSE] * ev_a$It)
        hp_val <- rowSums(W_a[active, , drop = FALSE] * ev_a$M)
        diff <- h_val - ht

        neg <- diff < 0.0
        lo[active[neg]] <- y_cur[active[neg]]
        hi[active[!neg]] <- y_cur[active[!neg]]

        conv <- (abs(diff) < 1e-11) | ((hi[active] - lo[active]) < tol_y)
        if (all(conv)) {
          break
        }

        rem <- active[!conv]
        diff_r <- diff[!conv]
        hp_r <- hp_val[!conv]
        y_mid <- 0.5 * (lo[rem] + hi[rem])
        y_new <- ifelse(hp_r > 1e-12, y_cur[rem] - diff_r / hp_r, y_mid)
        bad_step <- !is.finite(y_new) | (y_new <= lo[rem]) | (y_new >= hi[rem])
        y_new[bad_step] <- y_mid[bad_step]
        y_cur[rem] <- y_new
        active <- rem
      }

      res_q <- rep(NA_real_, N_blk)
      res_q[idx] <- y_cur
      out_arr[s_idx, , q] <- matrix(res_q, nrow = s_len, ncol = n_new)
    }
  }

  if (any_oob) {
    if (!is.null(object$window)) {
      rlang::warn(paste0(
        "Requested quantile probability falls outside [F(L), F(U)] on window [",
        format(L_k), ", ", format(U_k), "]; returning NA for those entries."
      ))
    } else {
      rlang::warn(
        "Requested quantile probability falls outside [F(L_knot), F(U_knot)]; returning NA for those entries."
      )
    }
  }

  if (Q == 1L) {
    return(matrix(out_arr[, , 1L], nrow = S, ncol = n_new))
  }
  out_arr
}

# ---- Internal ranef implementation for cppo_ranef() on bcppo ----

bcppo_ranef_impl <- function(object, summary = TRUE, prob = 0.95) {
  if (!isTRUE(summary)) {
    return(structure(object$ranef_draws, sd = object$re_sd_draws))
  }
  pb <- bcppo_prob_bounds(prob, style = "Q")
  out <- lapply(object$ranef_draws, function(mat) {
    bcppo_summarize_draws_mat(mat, prob = pb$prob, style = "Q")
  })
  sd_summary <- if (!is.null(object$re_sd_draws) && ncol(object$re_sd_draws) > 0L) {
    bcppo_summarize_draws_mat(object$re_sd_draws, prob = pb$prob, style = "Q")
  } else {
    matrix(numeric(0L), nrow = 0L, ncol = 4L,
           dimnames = list(NULL, c("Estimate", "Est.Error", pb$labels)))
  }
  structure(out, sd = object$re_sd, sd_summary = sd_summary)
}

# ---- Standard S3 methods for bcppo ----

#' Coefficients of a Bayesian bcppo model
#'
#' Returns the posterior point estimates (mean by default, or median) for all
#' model parameters in the same unconstrained order and naming as [coef.cppo()],
#' or a posterior summary matrix when `summary = TRUE`.
#'
#' @param object A fitted [bcppo()] model.
#' @param type Posterior center to return when `summary = FALSE`: `"mean"`
#'   (default) or `"median"`.
#' @param summary Logical; if `FALSE` (default), returns a named numeric vector
#'   matching [coef.cppo()]. If `TRUE`, returns a matrix with columns `Estimate`,
#'   `Est.Error`, and equal-tailed credible interval bounds for `prob`.
#' @param prob Credible interval probability when `summary = TRUE` (default `0.95`).
#' @param ... Not used.
#'
#' @return A named numeric vector (when `summary = FALSE`) or a numeric matrix
#'   (when `summary = TRUE`).
#' @export
coef.bcppo <- function(
  object,
  type = c("mean", "median"),
  summary = FALSE,
  prob = 0.95,
  ...
) {
  type <- match.arg(type)
  if (!isTRUE(summary)) {
    if (type == "median" && !is.null(object$coefficients_median)) {
      return(object$coefficients_median)
    }
    return(object$coefficients)
  }
  mat <- bcppo_summarize_draws_mat(object$draws_theta, prob = prob, style = "Q")
  if (type == "median") {
    mat[, "Estimate"] <- apply(object$draws_theta, 2L, stats::median)
  }
  mat
}

#' Posterior covariance matrix of a bcppo model
#'
#' Returns the sample posterior covariance matrix across MCMC draws for the full
#' unconstrained parameter vector.
#'
#' @param object A fitted [bcppo()] model.
#' @param ... Not used.
#'
#' @return A symmetric positive-semidefinite matrix with one row and column per
#'   parameter.
#' @export
vcov.bcppo <- function(object, ...) {
  if (!is.null(object$vcov)) {
    return(object$vcov)
  }
  V <- stats::cov(object$draws_theta)
  V <- 0.5 * (V + t(V))
  nms <- colnames(object$draws_theta)
  dimnames(V) <- list(nms, nms)
  V
}

#' Posterior credible intervals for a bcppo model
#'
#' Computes equal-tailed posterior credible intervals for model parameters.
#'
#' @param object A fitted [bcppo()] model.
#' @param parm Optional character vector of parameter names or integer vector of
#'   indices. Defaults to all parameters.
#' @param level Credible interval level strictly in `(0, 1)` (default `0.95`).
#' @param ... Not used.
#'
#' @return A two-column numeric matrix with equal-tailed posterior credible
#'   interval bounds.
#' @exportS3Method stats::confint
confint.bcppo <- function(object, parm, level = 0.95, ...) {
  pb <- bcppo_prob_bounds(level, style = "pct")
  draws <- object$draws_theta
  all_nms <- colnames(draws)

  if (missing(parm)) {
    p_idx <- seq_along(all_nms)
  } else if (is.character(parm)) {
    p_idx <- match(parm, all_nms)
    missing_p <- is.na(p_idx)
    if (any(missing_p)) {
      rlang::abort(paste0(
        "Unknown parameter(s) in `parm`: ",
        paste(paste0("`", parm[missing_p], "`"), collapse = ", "), "."
      ))
    }
  } else if (is.numeric(parm)) {
    p_idx <- as.integer(parm)
    if (any(is.na(p_idx) | p_idx < 1L | p_idx > length(all_nms))) {
      rlang::abort("Numeric `parm` indices out of range.")
    }
  } else {
    rlang::abort("`parm` must be a character vector of parameter names or integer indices.")
  }

  sub <- draws[, p_idx, drop = FALSE]
  qs <- apply(sub, 2L, stats::quantile, probs = pb$probs, names = FALSE)
  if (is.null(dim(qs))) {
    qs <- matrix(qs, nrow = 2L, ncol = length(p_idx))
  }
  out <- t(qs)
  rownames(out) <- all_nms[p_idx]
  colnames(out) <- pb$labels
  out
}

#' Posterior predictions from a Bayesian bcppo model
#'
#' Computes posterior predictive summaries or raw posterior draws for response
#' probabilities (`"cdf"` / `"prob"` / `"response"`), exceedance probabilities
#' (`"survival"`), conditional densities (`"density"`), conditional means
#' (`"mean"`), quantiles (`"quantile"`), or exceedance linear predictors
#' (`"lp"`).
#'
#' For population-averaged risk differences, risk ratios, and odds ratios with
#' Bayesian credible intervals, use `marginaleffects::avg_predictions()` and
#' `marginaleffects::avg_comparisons()`.
#'
#' @param object A fitted [bcppo()] model.
#' @param newdata Optional data frame for prediction. Defaults to training data.
#' @param type Target quantity: `"cdf"` (or `"prob"`, `"response"`),
#'   `"survival"`, `"density"`, `"mean"`, `"quantile"`, or `"lp"`.
#' @param cutoff One or more cutoffs (for `"cdf"`, `"survival"`, `"density"`).
#'   Defaults to `object$cutoff`.
#' @param probs One or more probabilities in `(0, 1)` (for `type = "quantile"`).
#' @param re_form For random-intercept models: `NULL` (default) includes
#'   posterior random intercepts for known groups and `0` for unseen groups;
#'   `NA` sets all random intercepts to `0`.
#' @param summary Logical; if `TRUE` (default), returns posterior summaries
#'   (`Estimate`, `Est.Error`, and equal-tailed credible interval bounds).
#'   If `FALSE`, returns raw posterior draws (`ndraws x nrow(newdata)` matrix,
#'   or `ndraws x nrow(newdata) x n_targets` array for vector `cutoff` or
#'   multiple `probs`).
#' @param prob Credible interval probability when `summary = TRUE` (default `0.95`).
#' @param ndraws Optional positive integer number of draws to subsample evenly
#'   across chains.
#' @param draw_ids Optional integer vector of specific draw indices.
#' @param ... Additional arguments (supports `y` as an alias for `cutoff` when
#'   `cutoff` is not explicitly supplied).
#'
#' @return When `summary = TRUE`, a numeric matrix (`nrow(newdata) x 4`) for
#'   scalar targets, or a data frame with columns `rowid`, `cutoff`/`prob`,
#'   `Estimate`, `Est.Error`, and credible interval bounds for multi-valued
#'   targets. When `summary = FALSE`, a matrix or 3D array of posterior draws.
#' @export
predict.bcppo <- function(
  object,
  newdata = NULL,
  type = c("cdf", "survival", "mean", "quantile", "prob", "lp", "response", "density"),
  cutoff = object$cutoff,
  probs = 0.5,
  re_form = NULL,
  summary = TRUE,
  prob = 0.95,
  ndraws = NULL,
  draw_ids = NULL,
  ...
) {
  type <- match.arg(type)
  dots <- list(...)
  if (missing(cutoff) && !is.null(dots$y)) {
    cutoff <- dots$y
  }

  draws <- bcppo_predict_draws(
    object = object,
    newdata = newdata,
    type = type,
    cutoff = cutoff,
    probs = probs,
    re_form = re_form,
    ndraws = ndraws,
    draw_ids = draw_ids
  )

  if (!isTRUE(summary)) {
    return(draws)
  }

  pb <- bcppo_prob_bounds(prob, style = "Q")
  if (length(dim(draws)) == 2L) {
    out <- bcppo_summarize_draws_mat(draws, prob = pb$prob, style = "Q")
    if (!is.null(newdata) && !is.null(rownames(newdata)) &&
        length(rownames(newdata)) == nrow(out)) {
      rownames(out) <- rownames(newdata)
    }
    return(out)
  }

  # 3D array: [S, n_new, K_grp] -> tidy data.frame
  n_new <- dim(draws)[2L]
  K_grp <- dim(draws)[3L]
  grp_names <- dimnames(draws)[[3L]]
  target_col <- if (type == "quantile") "prob" else "cutoff"
  target_vals <- if (type == "quantile") as.numeric(probs) else as.numeric(cutoff)

  pieces <- vector("list", K_grp)
  for (g in seq_len(K_grp)) {
    mat_g <- matrix(draws[, , g], nrow = dim(draws)[1L], ncol = n_new)
    sm_g <- bcppo_summarize_draws_mat(mat_g, prob = pb$prob, style = "Q")
    df_g <- data.frame(
      rowid = seq_len(n_new),
      target = rep(target_vals[g], n_new),
      sm_g,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    names(df_g)[2L] <- target_col
    pieces[[g]] <- df_g
  }
  out_df <- do.call(rbind, pieces)
  rownames(out_df) <- NULL
  attr(out_df, "group_labels") <- grp_names
  out_df
}

#' @export
fitted.bcppo <- function(object, summary = TRUE, ...) {
  if (!is.null(object$cutoff)) {
    stats::predict(object, type = "cdf", summary = summary, ...)
  } else if (is.null(object$window)) {
    stats::predict(object, type = "mean", summary = summary, ...)
  } else {
    stats::predict(object, type = "lp", summary = summary, ...)
  }
}

#' @export
nobs.bcppo <- function(object, ...) {
  object$nobs
}

#' @export
formula.bcppo <- function(x, ...) {
  x$formula
}

#' @export
terms.bcppo <- function(x, ...) {
  x$terms
}

#' @export
model.frame.bcppo <- function(formula, ...) {
  formula$model
}

#' @export
logLik.bcppo <- function(object, ...) {
  ll_mat <- bcppo_log_lik(object)
  total_per_draw <- rowSums(ll_mat)
  # Log pointwise predictive density (lppd)
  lppd <- sum(apply(ll_mat, 2L, function(v) {
    m <- max(v)
    if (!is.finite(m)) {
      return(m)
    }
    m + log(mean(exp(v - m)))
  }))
  structure(
    mean(total_per_draw),
    df = NA_real_,
    nobs = object$nobs,
    lppd = lppd,
    class = "logLik"
  )
}

# Build a parameter summary table combining posterior draws + Rhat/ESS from
# precomputed `summary_df`.
bcppo_build_param_table <- function(draws_mat, summary_df, prob = 0.95) {
  pb <- bcppo_prob_bounds(prob, style = "ci")
  base_mat <- bcppo_summarize_draws_mat(draws_mat, prob = pb$prob, style = "ci")
  nms <- colnames(draws_mat)
  n_p <- length(nms)

  rhat <- rep(NA_real_, n_p)
  ess_b <- rep(NA_real_, n_p)
  ess_t <- rep(NA_real_, n_p)
  if (is.data.frame(summary_df) && nrow(summary_df) > 0L && "variable" %in% names(summary_df)) {
    idx <- match(nms, summary_df$variable)
    ok <- !is.na(idx)
    if (any(ok)) {
      if ("rhat" %in% names(summary_df)) rhat[ok] <- summary_df$rhat[idx[ok]]
      if ("ess_bulk" %in% names(summary_df)) ess_b[ok] <- summary_df$ess_bulk[idx[ok]]
      if ("ess_tail" %in% names(summary_df)) ess_t[ok] <- summary_df$ess_tail[idx[ok]]
    }
  }

  tab <- cbind(
    base_mat,
    Rhat = rhat,
    Bulk_ESS = ess_b,
    Tail_ESS = ess_t
  )
  rownames(tab) <- nms
  tab
}

#' @export
print.bcppo <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  prob = 0.95,
  ...
) {
  cat("Bayesian Continuous Partial Proportional Odds (bcppo) Model\n")
  cat("Formula: ", deparse1(x$formula), "\n", sep = "")
  if (!is.null(x$non_po)) {
    cat("Non-PO:  ", deparse1(x$non_po), "\n", sep = "")
  } else {
    cat("Non-PO:  <none> (strict proportional odds)\n")
  }

  diag <- x$diagnostics
  arr_dim <- dim(x$draws_theta_array)
  n_chains <- if (length(arr_dim) == 3L) arr_dim[2L] else diag$chains
  n_samp <- if (length(arr_dim) == 3L) arr_dim[1L] else diag$iter_sampling
  n_draws <- nrow(x$draws_theta)
  tot_sec <- if (!is.null(x$timing$total_seconds)) x$timing$total_seconds else diag$total_seconds

  cat(
    "Obs: ", x$nobs,
    " | Basis J: ", x$J,
    " | Draws: ", n_draws, " (", n_chains, " x ", n_samp, ")",
    if (is.numeric(tot_sec) && is.finite(tot_sec)) {
      paste0(" | Time: ", formatC(tot_sec, digits = 2L, format = "f"), "s")
    } else {
      ""
    },
    "\n",
    sep = ""
  )
  if (!is.null(x$cutoff)) {
    cat("Cutoff:  ", format(x$cutoff), "\n", sep = "")
  }
  if (!is.null(x$window)) {
    cat("Window:  [", format(x$window[1L]), ", ", format(x$window[2L]), "]\n", sep = "")
  }

  if (!is.null(diag)) {
    n_div <- if (!is.null(diag$n_divergent)) diag$n_divergent else 0L
    n_td <- if (!is.null(diag$n_max_treedepth)) diag$n_max_treedepth else 0L
    max_rh <- if (!is.null(diag$max_rhat) && is.finite(diag$max_rhat)) {
      formatC(diag$max_rhat, digits = 3L, format = "f")
    } else {
      "NA"
    }
    min_eb <- if (!is.null(diag$min_ess_bulk) && is.finite(diag$min_ess_bulk)) {
      formatC(round(diag$min_ess_bulk), format = "d")
    } else {
      "NA"
    }
    flag <- if (n_div > 0L || (!is.null(diag$max_rhat) && is.finite(diag$max_rhat) && diag$max_rhat > 1.01)) {
      " [!]"
    } else {
      ""
    }
    cat(
      "MCMC:    ", n_div, " divergent | ", n_td, " max treedepth | max Rhat = ",
      max_rh, " | min Bulk ESS = ", min_eb, flag, "\n",
      sep = ""
    )
  }

  if (length(x$re_sd) > 0L && !is.null(x$re_sd_draws) && ncol(x$re_sd_draws) > 0L) {
    re_sm <- bcppo_summarize_draws_mat(x$re_sd_draws, prob = prob, style = "ci")
    cat("Random effects SD (Gaussian intercepts):\n")
    print(round(re_sm, digits = digits))
  }

  if (!is.null(x$draws_tau) && ncol(x$draws_tau) > 0L) {
    non_re <- !grepl("^re:", colnames(x$draws_tau))
    if (any(non_re)) {
      tau_sm <- bcppo_summarize_draws_mat(x$draws_tau[, non_re, drop = FALSE], prob = prob, style = "ci")
      cat("Smoothing / non-PO SDs (tau):\n")
      print(round(tau_sm, digits = digits))
    }
  }

  p_show <- if (!is.null(x$P_param)) x$P_param else x$P_lp
  lp_sm <- bcppo_summarize_draws_mat(x$draws_theta[, seq_len(p_show), drop = FALSE], prob = prob, style = "ci")
  cat("Linear predictor coefficients:\n")
  print(round(lp_sm, digits = digits))
  invisible(x)
}

#' @export
summary.bcppo <- function(object, prob = 0.95, ...) {
  prob <- bcppo_validate_prob(prob)
  coef_tab <- bcppo_build_param_table(object$draws_theta, object$summary_theta, prob = prob)
  p_show <- if (!is.null(object$P_param)) object$P_param else object$P_lp
  lp_tab <- coef_tab[seq_len(p_show), , drop = FALSE]

  tau_tab <- NULL
  re_tab <- NULL
  if (!is.null(object$draws_tau) && ncol(object$draws_tau) > 0L) {
    tau_mat <- bcppo_build_param_table(object$draws_tau, object$summary_tau, prob = prob)
    tau_df <- as.data.frame(tau_mat, check.names = FALSE)
    tau_df$fixed <- unname(as.logical(object$sp_is_fixed[rownames(tau_mat)]))
    if (!is.null(object$lambdas) && length(object$lambdas) == nrow(tau_df)) {
      tau_df$lambda_med <- unname(object$lambdas[rownames(tau_mat)])
    }
    tau_tab <- tau_df

    is_re <- grepl("^re:", rownames(tau_mat))
    if (any(is_re)) {
      re_rows <- tau_mat[is_re, , drop = FALSE]
      re_labels <- sub("^re:", "", rownames(re_rows))
      re_levs <- vapply(re_labels, function(lbl) {
        hit <- Filter(function(r) identical(r$label, lbl), object$design$re_specs)
        if (length(hit) > 0L) as.integer(hit[[1L]]$n_levels) else NA_integer_
      }, integer(1L))
      re_tab <- data.frame(
        Group = re_labels,
        Levels = unname(re_levs),
        re_rows,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
      rownames(re_tab) <- NULL
    }
  }

  structure(
    list(
      call = object$call,
      formula = object$formula,
      non_po = object$non_po,
      prob = prob,
      coefficients = coef_tab,
      lp_table = lp_tab,
      re_table = re_tab,
      tau_table = tau_tab,
      diagnostics = object$diagnostics,
      timing = object$timing,
      nobs = object$nobs,
      n_active = object$n_active,
      J = object$J,
      K_npo = object$K_npo,
      cutoff = object$cutoff,
      window = object$window
    ),
    class = "summary.bcppo"
  )
}

#' @export
print.summary.bcppo <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Bayesian Continuous Partial Proportional Odds (bcppo) Model Summary\n")
  cat("Formula: ", deparse1(x$formula), "\n", sep = "")
  if (!is.null(x$non_po)) {
    cat("Non-PO:  ", deparse1(x$non_po), "\n", sep = "")
  }
  if (!is.null(x$cutoff)) {
    cat("Cutoff:  ", format(x$cutoff), "\n", sep = "")
  }
  if (!is.null(x$window)) {
    cat("Window:  [", format(x$window[1L]), ", ", format(x$window[2L]), "]\n", sep = "")
  }

  fmt_table <- function(mat) {
    df <- as.data.frame(mat, check.names = FALSE)
    num_cols <- vapply(df, is.numeric, logical(1L))
    for (nm in names(df)[num_cols]) {
      if (nm %in% c("Bulk_ESS", "Tail_ESS", "Levels")) {
        df[[nm]] <- round(df[[nm]])
      } else if (nm == "Rhat") {
        df[[nm]] <- round(df[[nm]], digits = max(3L, digits))
      } else {
        df[[nm]] <- round(df[[nm]], digits = digits)
      }
    }
    df
  }

  cat("\nLinear predictor coefficients:\n")
  print(fmt_table(x$lp_table))

  if (!is.null(x$re_table)) {
    cat("\nRandom effects (Gaussian intercept SDs):\n")
    print(fmt_table(x$re_table), row.names = FALSE)
  }

  if (!is.null(x$tau_table)) {
    non_re <- !grepl("^re:", rownames(x$tau_table))
    if (any(non_re)) {
      cat("\nSmoothing & non-PO scale parameters (tau = 1 / sqrt(lambda)):\n")
      print(fmt_table(x$tau_table[non_re, , drop = FALSE]))
    }
  }

  d <- x$diagnostics
  if (!is.null(d)) {
    cat(
      "\nMCMC Diagnostics:\n",
      "  Chains: ", d$chains,
      " | Warmup: ", d$iter_warmup,
      " | Sampling: ", d$iter_sampling,
      " | Total draws: ", d$ndraws, "\n",
      "  Divergences: ", d$n_divergent,
      " | Max treedepth hits: ", d$n_max_treedepth,
      " | Min E-BFMI: ",
      if (is.numeric(d$min_ebfmi) && is.finite(d$min_ebfmi)) {
        formatC(d$min_ebfmi, digits = 3L, format = "f")
      } else {
        "NA"
      },
      "\n",
      "  Max Rhat: ",
      if (is.numeric(d$max_rhat) && is.finite(d$max_rhat)) {
        formatC(d$max_rhat, digits = 3L, format = "f")
      } else {
        "NA"
      },
      " | Min Bulk ESS: ",
      if (is.numeric(d$min_ess_bulk) && is.finite(d$min_ess_bulk)) {
        formatC(round(d$min_ess_bulk), format = "d")
      } else {
        "NA"
      },
      " | Min Tail ESS: ",
      if (is.numeric(d$min_ess_tail) && is.finite(d$min_ess_tail)) {
        formatC(round(d$min_ess_tail), format = "d")
      } else {
        "NA"
      },
      "\n",
      sep = ""
    )
    if (!is.null(d$total_seconds) && is.finite(d$total_seconds)) {
      cat(
        "  Timing: ", formatC(d$total_seconds, digits = 2L, format = "f"), "s total\n",
        sep = ""
      )
    }
  }

  cat(
    "Obs: ", x$nobs,
    " | Basis J: ", x$J,
    " | Non-PO cols: ", x$K_npo,
    "\n",
    sep = ""
  )
  invisible(x)
}

# ---- insight delayed S3 methods ----

#' @exportS3Method insight::find_formula
find_formula.bcppo <- function(x, ...) {
  out <- list(conditional = x$formula)
  if (!is.null(x$non_po)) {
    out$non_po <- x$non_po
  }
  structure(out, class = c("insight_formula", "list"))
}

#' @exportS3Method insight::find_predictors
find_predictors.bcppo <- function(
  x,
  effects = "fixed",
  component = "all",
  flatten = FALSE,
  ...
) {
  vars <- x$design$all_pred_vars
  if (isTRUE(flatten)) {
    return(vars)
  }
  list(conditional = vars)
}

#' @exportS3Method insight::find_response
find_response.bcppo <- function(x, combine = TRUE, ...) {
  if (isTRUE(combine)) {
    deparse1(x$design$lhs)
  } else {
    all.vars(x$design$lhs)
  }
}

#' @exportS3Method insight::get_data
get_data.bcppo <- function(x, ...) {
  cppo_clean_get_data(x$data)
}

#' @exportS3Method insight::get_response
get_response.bcppo <- function(x, ...) {
  stats::model.response(x$model)
}

#' @exportS3Method insight::get_parameters
get_parameters.bcppo <- function(
  x,
  effects = "all",
  component = "all",
  parameters = NULL,
  summary = FALSE,
  centrality = "mean",
  ...
) {
  draws <- x$draws_theta
  nms <- colnames(draws)

  if (identical(effects, "fixed")) {
    p_show <- if (!is.null(x$P_param)) x$P_param else x$P_lp
    keep <- seq_len(p_show)
  } else if (identical(effects, "random")) {
    re_cols <- unlist(lapply(x$design$re_specs, function(r) seq.int(r$col_start, r$col_end)))
    keep <- as.integer(re_cols)
  } else {
    keep <- seq_along(nms)
  }

  if (!is.null(parameters) && is.character(parameters)) {
    pat <- paste(parameters, collapse = "|")
    keep <- keep[grepl(pat, nms[keep])]
  }

  sub <- draws[, keep, drop = FALSE]
  if (isTRUE(summary)) {
    if (ncol(sub) == 0L) {
      return(data.frame(
        Parameter = character(0L),
        Estimate = numeric(0L),
        stringsAsFactors = FALSE
      ))
    }
    est <- if (identical(centrality, "median")) {
      apply(sub, 2L, stats::median)
    } else {
      colMeans(sub)
    }
    return(data.frame(
      Parameter = colnames(sub),
      Estimate = unname(as.numeric(est)),
      stringsAsFactors = FALSE
    ))
  }

  as.data.frame(sub, check.names = FALSE)
}

#' @exportS3Method insight::get_varcov
get_varcov.bcppo <- function(x, ...) {
  stats::vcov(x)
}

#' @exportS3Method insight::get_statistic
get_statistic.bcppo <- function(x, ...) {
  NULL
}

#' @exportS3Method insight::n_obs
n_obs.bcppo <- function(x, ...) {
  x$nobs
}

#' @exportS3Method insight::model_info
model_info.bcppo <- function(x, ...) {
  list(
    is_binomial = FALSE,
    is_bernoulli = FALSE,
    is_count = FALSE,
    is_poisson = FALSE,
    is_negbin = FALSE,
    is_beta = FALSE,
    is_logit = TRUE,
    is_probit = FALSE,
    is_censored = any(x$obs_type %in% c(1L, 2L, 3L)),
    is_truncated = FALSE,
    is_survival = FALSE,
    is_linear = FALSE,
    is_ordinal = TRUE,
    is_cumulative = TRUE,
    is_multinomial = FALSE,
    is_categorical = FALSE,
    is_mixed = length(x$design$re_specs) > 0L,
    is_multivariate = FALSE,
    is_bayesian = TRUE,
    is_gam = length(x$design$main_smooths) > 0L || length(x$design$nonpo_smooths) > 0L,
    link_function = "logit",
    family = "cumulative",
    n_obs = x$nobs
  )
}

# ---- marginaleffects delayed S3 methods ----

#' @exportS3Method marginaleffects::get_coef
get_coef.bcppo <- function(model, ...) {
  stats::coef(model)
}

#' @exportS3Method marginaleffects::set_coef
set_coef.bcppo <- function(model, coefs, ...) {
  if (!is.numeric(coefs)) {
    rlang::abort("`coefs` must be a numeric vector.")
  }
  old_nms <- names(model$coefficients)
  if (length(coefs) == length(old_nms)) {
    if (is.null(names(coefs)) || identical(names(coefs), old_nms)) {
      model$coefficients <- stats::setNames(as.numeric(coefs), old_nms)
      return(model)
    }
    if (all(old_nms %in% names(coefs))) {
      model$coefficients <- stats::setNames(as.numeric(coefs[old_nms]), old_nms)
      return(model)
    }
  }
  if (!is.null(names(coefs)) && all(names(coefs) %in% old_nms)) {
    model$coefficients[names(coefs)] <- as.numeric(coefs)
    return(model)
  }
  rlang::abort("`coefs` names or length do not match `coef(model)`.")
}

#' @exportS3Method marginaleffects::get_vcov
get_vcov.bcppo <- function(model, vcov = NULL, ...) {
  if (!is.null(vcov) && !is.logical(vcov)) {
    rlang::warn("The `vcov` argument is ignored for Bayesian `bcppo` models; inference uses posterior draws.")
  }
  NULL
}

#' @exportS3Method marginaleffects::get_predict
get_predict.bcppo <- function(
  model,
  newdata,
  type = "response",
  mfx = NULL,
  newparams = NULL,
  ndraws = NULL,
  se.fit = NULL,
  ...
) {
  dots <- list(...)
  unused <- c(
    "normalize_dydx", "eps", "numDeriv_method", "internal_call",
    "draw", "modeldata", "flag", "marginaleffects", "mfx", "vcov"
  )
  dots <- dots[setdiff(names(dots), unused)]

  pred_type <- type
  if (is.null(pred_type) || identical(pred_type, "response")) {
    has_cut <- !is.null(dots$cutoff) || !is.null(dots$y) || !is.null(model$cutoff)
    pred_type <- if (has_cut) {
      "cdf"
    } else if (is.null(model$window)) {
      "mean"
    } else {
      "lp"
    }
  } else if (identical(pred_type, "link")) {
    pred_type <- "lp"
  }

  cutoff_arg <- if (!is.null(dots$cutoff)) {
    dots$cutoff
  } else if (!is.null(dots$y)) {
    dots$y
  } else {
    model$cutoff
  }
  probs_arg <- if (!is.null(dots$probs)) dots$probs else 0.5
  re_form_arg <- dots$re_form

  draws <- bcppo_predict_draws(
    object = model,
    newdata = newdata,
    type = pred_type,
    cutoff = cutoff_arg,
    probs = probs_arg,
    re_form = re_form_arg,
    ndraws = ndraws,
    draw_ids = dots$draw_ids
  )

  rid <- if ("rowid" %in% names(newdata)) newdata$rowid else seq_len(nrow(newdata))

  if (length(dim(draws)) == 2L) {
    est <- apply(draws, 2L, stats::median, na.rm = TRUE)
    out <- data.frame(
      rowid = rid,
      estimate = as.numeric(est),
      stringsAsFactors = FALSE
    )
    attr(out, "posterior_draws") <- t(draws)
    return(out)
  }

  # 3D array [S, n_new, K_grp] -> stack by group preserving exact rowid/group alignment
  S <- dim(draws)[1L]
  n_new <- dim(draws)[2L]
  K_grp <- dim(draws)[3L]
  cn <- dimnames(draws)[[3L]]
  if (is.null(cn)) {
    cn <- as.character(seq_len(K_grp))
  }

  draws_list <- lapply(seq_len(K_grp), function(g) {
    matrix(draws[, , g], nrow = S, ncol = n_new)
  })
  draws_2d <- do.call(cbind, draws_list)
  est <- apply(draws_2d, 2L, stats::median, na.rm = TRUE)

  out <- data.frame(
    rowid = rep(rid, times = K_grp),
    group = factor(rep(cn, each = n_new), levels = cn),
    estimate = as.numeric(est),
    stringsAsFactors = FALSE
  )
  attr(out, "posterior_draws") <- t(draws_2d)
  out
}

# ---- posterior delayed S3 methods ----

bcppo_combined_draws_array <- function(x, include_tau = TRUE) {
  arr <- x$draws_theta_array
  if (isTRUE(include_tau) && !is.null(x$draws_tau_array) &&
      length(dim(x$draws_tau_array)) == 3L && dim(x$draws_tau_array)[3L] > 0L) {
    tau_arr <- x$draws_tau_array
    tau_nms <- dimnames(tau_arr)[[3L]]
    if (is.null(tau_nms)) {
      tau_nms <- paste0("tau.", seq_len(dim(tau_arr)[3L]))
    } else {
      tau_nms <- paste0("tau:", tau_nms)
    }
    n_it <- dim(arr)[1L]
    n_ch <- dim(arr)[2L]
    p_th <- dim(arr)[3L]
    p_ta <- dim(tau_arr)[3L]
    comb <- array(
      0.0,
      dim = c(n_it, n_ch, p_th + p_ta),
      dimnames = list(
        iteration = dimnames(arr)[[1L]],
        chain = dimnames(arr)[[2L]],
        variable = c(dimnames(arr)[[3L]], tau_nms)
      )
    )
    comb[, , seq_len(p_th)] <- arr
    comb[, , (p_th + 1L):(p_th + p_ta)] <- tau_arr
    return(comb)
  }
  dimnames(arr) <- list(
    iteration = dimnames(arr)[[1L]],
    chain = dimnames(arr)[[2L]],
    variable = dimnames(arr)[[3L]]
  )
  arr
}

#' @exportS3Method posterior::as_draws_array
as_draws_array.bcppo <- function(x, include_tau = TRUE, ...) {
  rlang::check_installed("posterior")
  posterior::as_draws_array(bcppo_combined_draws_array(x, include_tau = include_tau), ...)
}

#' @exportS3Method posterior::as_draws
as_draws.bcppo <- function(x, include_tau = TRUE, ...) {
  as_draws_array.bcppo(x, include_tau = include_tau, ...)
}

#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.bcppo <- function(x, include_tau = TRUE, ...) {
  rlang::check_installed("posterior")
  posterior::as_draws_matrix(as_draws_array.bcppo(x, include_tau = include_tau), ...)
}

#' @exportS3Method posterior::as_draws_df
as_draws_df.bcppo <- function(x, include_tau = TRUE, ...) {
  rlang::check_installed("posterior")
  posterior::as_draws_df(as_draws_array.bcppo(x, include_tau = include_tau), ...)
}
