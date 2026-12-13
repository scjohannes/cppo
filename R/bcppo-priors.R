# Prior Configuration, Spectral Whitening, QR Preparation, Warm-Start Inits,
# and Vectorized Draw Back-Transformation for bcppo()

#' Prior specification for bcppo()
#'
#' Configures weakly informative or domain-specific priors for [bcppo()]. All
#' default scales live on the dimensionless log-odds / log-slope scale and are
#' invariant to rescaling continuous covariates when `autoscale = TRUE`.
#'
#' @param intercept_sd Positive scalar prior SD for the centered intercept
#'   (log-odds of exceedance at the anchor cutoff and mean covariate profile).
#'   Default `5.0`.
#' @param intercept_mean Finite scalar prior mean for the centered intercept.
#'   Default `0.0`.
#' @param beta_sd Positive scalar default prior SD for parametric linear
#'   predictor slopes (and unpenalized linear-trend modes of 1D smooths). When
#'   `autoscale = TRUE`, divided by `sd(x)` for continuous covariates and left
#'   unscaled (`1`) for binary `0/1` indicators. Default `2.5`.
#' @param beta_mean Finite scalar default prior mean for parametric slopes.
#'   Default `0.0`.
#' @param beta_prior Optional named list or named numeric vector of explicit
#'   original-scale prior overrides for specific parametric coefficients
#'   (matching `colnames(X_param)` excluding `(Intercept)`). Each entry may be
#'   either a single positive number (overriding `sd` with mean `0`), a length-2
#'   numeric vector `c(mean, sd)`, or `list(mean = ..., sd = ...)`. Overrides are
#'   NOT autoscaled.
#' @param eta_mean Optional numeric scalar or length-`J` vector giving the prior
#'   mean for baseline I-spline log-slopes `eta`. `NULL` (default) uses
#'   `log(8.0 / J)`, which is invariant to outcome scale.
#' @param eta_sd Positive scalar (or length-`J` vector) prior SD for baseline
#'   I-spline log-slopes `eta`. Default `2.5`.
#' @param smooth_sd Positive scalar (or named numeric vector keyed by smooth
#'   label, e.g. `"s(age)"`) scale of the half-Student-t / half-Normal prior on
#'   1D main smooth standard deviations `tau = 1 / sqrt(lambda)`. Default `1.5`.
#' @param smooth_df Degrees of freedom for the half-Student-t prior on 1D smooth
#'   SDs. `Inf` uses a half-Normal prior; finite values `>= 1` use a
#'   half-Student-t prior. Default `3.0`.
#' @param re_sd Positive scalar (or named numeric vector keyed by grouping
#'   label, e.g. `"site"`) scale of the half-Student-t / half-Normal prior on
#'   random-intercept standard deviations. Default `1.0`.
#' @param re_df Degrees of freedom for the random-intercept SD prior (`Inf` for
#'   half-Normal, finite `>= 1` for half-Student-t). Default `3.0`.
#' @param npo_sd Positive scalar (or named numeric vector keyed by `non_po` term
#'   label) scale of the prior on non-proportional-odds deviation SDs
#'   `tau = 1 / sqrt(lambda)`. Default `1.0`.
#' @param npo_df Degrees of freedom for the non-PO SD prior (`Inf`, the default,
#'   uses a half-Normal prior to prevent extreme `exp(Z * d)` excursions).
#' @param autoscale Logical; if `TRUE` (default), `beta_sd` is divided by the
#'   sample SD of each continuous covariate on active observations (leaving
#'   binary `0/1` indicators unscaled). Explicit `beta_prior` entries are never
#'   autoscaled.
#'
#' @return An object of class `bcppo_priors` for the `priors` argument of
#'   [bcppo()].
#' @seealso [bcppo()]
#' @export
bcppo_priors <- function(
  intercept_sd = 5.0,
  intercept_mean = 0.0,
  beta_sd = 2.5,
  beta_mean = 0.0,
  beta_prior = NULL,
  eta_mean = NULL,
  eta_sd = 2.5,
  smooth_sd = 1.5,
  smooth_df = 3.0,
  re_sd = 1.0,
  re_df = 3.0,
  npo_sd = 1.0,
  npo_df = Inf,
  autoscale = TRUE
) {
  check_pos_scalar <- function(x, nm) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
      rlang::abort(paste0("`", nm, "` must be a single finite positive number."))
    }
    as.numeric(x)
  }
  check_fin_scalar <- function(x, nm) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
      rlang::abort(paste0("`", nm, "` must be a single finite number."))
    }
    as.numeric(x)
  }
  check_df <- function(x, nm) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1) {
      rlang::abort(paste0("`", nm, "` must be `Inf` or a single number >= 1."))
    }
    as.numeric(x)
  }
  check_scale_spec <- function(x, nm) {
    if (!is.numeric(x) || length(x) < 1L || any(!is.finite(x)) || any(x <= 0)) {
      rlang::abort(paste0("`", nm, "` must be a positive finite numeric scalar or named vector."))
    }
    if (length(x) > 1L && (is.null(names(x)) || any(!nzchar(names(x))))) {
      rlang::abort(paste0("Multi-element `", nm, "` must be a named numeric vector."))
    }
    if (!is.null(names(x)) && anyDuplicated(names(x))) {
      rlang::abort(paste0("Named `", nm, "` must have unique names."))
    }
    stats::setNames(as.numeric(x), names(x))
  }

  intercept_sd <- check_pos_scalar(intercept_sd, "intercept_sd")
  intercept_mean <- check_fin_scalar(intercept_mean, "intercept_mean")
  beta_sd <- check_pos_scalar(beta_sd, "beta_sd")
  beta_mean <- check_fin_scalar(beta_mean, "beta_mean")

  if (!is.null(beta_prior)) {
    if (!(is.list(beta_prior) || is.numeric(beta_prior)) || length(beta_prior) == 0L) {
      rlang::abort("`beta_prior` must be `NULL`, a named numeric vector, or a named list.")
    }
    bp_nms <- names(beta_prior)
    if (is.null(bp_nms) || any(!nzchar(bp_nms)) || anyDuplicated(bp_nms)) {
      rlang::abort("`beta_prior` must have unique non-empty names.")
    }
    bp_clean <- list()
    for (nm in bp_nms) {
      el <- beta_prior[[nm]]
      if (is.list(el)) {
        m_val <- if (is.null(el$mean)) 0.0 else el$mean
        s_val <- el$sd
        if (is.null(s_val)) {
          rlang::abort(paste0("`beta_prior[['", nm, "']]` list must contain `$sd`."))
        }
        bp_clean[[nm]] <- c(
          mean = check_fin_scalar(m_val, paste0("beta_prior[['", nm, "']]$mean")),
          sd = check_pos_scalar(s_val, paste0("beta_prior[['", nm, "']]$sd"))
        )
      } else if (is.numeric(el) && length(el) == 1L) {
        bp_clean[[nm]] <- c(
          mean = 0.0,
          sd = check_pos_scalar(el, paste0("beta_prior[['", nm, "']]"))
        )
      } else if (is.numeric(el) && length(el) == 2L) {
        bp_clean[[nm]] <- c(
          mean = check_fin_scalar(el[1L], paste0("beta_prior[['", nm, "']][1]")),
          sd = check_pos_scalar(el[2L], paste0("beta_prior[['", nm, "']][2]"))
        )
      } else {
        rlang::abort(paste0(
          "Each entry of `beta_prior` must be a positive SD, `c(mean, sd)`, or `list(mean, sd)` (invalid entry `",
          nm, "`)."
        ))
      }
    }
    beta_prior <- bp_clean
  }

  if (!is.null(eta_mean)) {
    if (!is.numeric(eta_mean) || length(eta_mean) < 1L || any(!is.finite(eta_mean))) {
      rlang::abort("`eta_mean` must be `NULL` or a finite numeric scalar/vector.")
    }
    eta_mean <- as.numeric(eta_mean)
  }
  if (!is.numeric(eta_sd) || length(eta_sd) < 1L || any(!is.finite(eta_sd)) || any(eta_sd <= 0)) {
    rlang::abort("`eta_sd` must be a positive finite numeric scalar/vector.")
  }
  eta_sd <- as.numeric(eta_sd)

  smooth_sd <- check_scale_spec(smooth_sd, "smooth_sd")
  smooth_df <- check_df(smooth_df, "smooth_df")
  re_sd <- check_scale_spec(re_sd, "re_sd")
  re_df <- check_df(re_df, "re_df")
  npo_sd <- check_scale_spec(npo_sd, "npo_sd")
  npo_df <- check_df(npo_df, "npo_df")

  if (!is.logical(autoscale) || length(autoscale) != 1L || is.na(autoscale)) {
    rlang::abort("`autoscale` must be `TRUE` or `FALSE`.")
  }

  structure(
    list(
      intercept_sd = intercept_sd,
      intercept_mean = intercept_mean,
      beta_sd = beta_sd,
      beta_mean = beta_mean,
      beta_prior = beta_prior,
      eta_mean = eta_mean,
      eta_sd = eta_sd,
      smooth_sd = smooth_sd,
      smooth_df = smooth_df,
      re_sd = re_sd,
      re_df = re_df,
      npo_sd = npo_sd,
      npo_df = npo_df,
      autoscale = isTRUE(autoscale)
    ),
    class = "bcppo_priors"
  )
}

#' @export
print.bcppo_priors <- function(x, digits = 3L, ...) {
  fmt_half <- function(sc, df) {
    dist <- if (is.infinite(df)) {
      "Half-Normal"
    } else {
      paste0("Half-Student-t(df = ", format(df, digits = digits), ")")
    }
    sc_txt <- if (length(sc) == 1L && is.null(names(sc))) {
      format(sc, digits = digits)
    } else {
      paste(paste0(names(sc), "=", format(sc, digits = digits)), collapse = ", ")
    }
    paste0(dist, "(0, ", sc_txt, ")")
  }

  cat("bcppo prior specification:\n")
  cat(
    "  Centered intercept : Normal(",
    format(x$intercept_mean, digits = digits), ", ",
    format(x$intercept_sd, digits = digits), ")\n",
    sep = ""
  )
  cat(
    "  Parametric slopes  : Normal(",
    format(x$beta_mean, digits = digits), ", ",
    format(x$beta_sd, digits = digits), ")",
    if (isTRUE(x$autoscale)) " [autoscaled]" else " [raw scale]",
    "\n",
    sep = ""
  )
  if (!is.null(x$beta_prior)) {
    overrides <- vapply(names(x$beta_prior), function(nm) {
      el <- x$beta_prior[[nm]]
      paste0(
        nm, " ~ Normal(", format(el[["mean"]], digits = digits), ", ",
        format(el[["sd"]], digits = digits), ")"
      )
    }, character(1L))
    cat("  Slope overrides    : ", paste(overrides, collapse = "; "), "\n", sep = "")
  }
  eta_m_txt <- if (is.null(x$eta_mean)) {
    "log(8/J)"
  } else {
    paste(format(x$eta_mean, digits = digits), collapse = ", ")
  }
  eta_s_txt <- paste(format(x$eta_sd, digits = digits), collapse = ", ")
  cat("  Baseline eta       : Normal(", eta_m_txt, ", ", eta_s_txt, ")\n", sep = "")
  cat("  1D smooth SD (tau) : ", fmt_half(x$smooth_sd, x$smooth_df), "\n", sep = "")
  cat("  Random effect SD   : ", fmt_half(x$re_sd, x$re_df), "\n", sep = "")
  cat("  Non-PO SD (tau)    : ", fmt_half(x$npo_sd, x$npo_df), "\n", sep = "")
  invisible(x)
}

# Helper to resolve scalar or named prior scale vector for a list of term labels
bcppo_lookup_term_scale <- function(
  spec,
  labels,
  default_fallback,
  spec_name,
  alt_prefixes = character(0L),
  warn_unused = TRUE
) {
  n_lbl <- length(labels)
  if (n_lbl == 0L) {
    return(numeric(0L))
  }
  nms <- names(spec)
  if (length(spec) == 1L && (is.null(nms) || !nzchar(nms[1L]))) {
    return(rep(as.numeric(spec[1L]), n_lbl))
  }
  out <- rep(as.numeric(default_fallback), n_lbl)
  valid_all <- character(0L)
  for (i in seq_len(n_lbl)) {
    cands <- c(labels[i], paste0(alt_prefixes, labels[i]))
    valid_all <- c(valid_all, cands)
    hit <- intersect(cands, nms)
    if (length(hit) > 0L) {
      out[i] <- as.numeric(spec[[hit[length(hit)]]])
    }
  }
  if (isTRUE(warn_unused)) {
    unknown <- setdiff(nms, valid_all)
    if (length(unknown) > 0L) {
      rlang::warn(paste0(
        "Unused name(s) in `priors$", spec_name, "`: ",
        paste(paste0("`", unknown, "`"), collapse = ", "), "."
      ))
    }
  }
  out
}

# Resolve per-coefficient priors for parametric covariates + smooth nullspace
# columns, baseline eta, and per-block hierarchical scale hyperparameters.
bcppo_resolve_priors <- function(
  priors,
  X_cov_active,
  cov_names,
  sm_null_names,
  J,
  sm_labels,
  re_labels,
  npo_p_labels,
  npo_2d_labels
) {
  P_cov <- length(cov_names)
  P_sm_null <- length(sm_null_names)
  P_lin <- P_cov + P_sm_null

  beta_mean <- rep(priors$beta_mean, P_lin)
  beta_sd <- rep(priors$beta_sd, P_lin)

  if (P_cov > 0L && isTRUE(priors$autoscale)) {
    for (j in seq_len(P_cov)) {
      col_j <- X_cov_active[, j]
      is_bin <- all(col_j %in% c(0.0, 1.0))
      if (!is_bin) {
        sd_j <- stats::sd(col_j)
        if (is.finite(sd_j) && sd_j > 0.0) {
          beta_sd[j] <- priors$beta_sd / sd_j
        }
      }
    }
  }
  # Smooth nullspace columns are pre-standardized to unit SD on active rows,
  # so their default prior SD is directly `priors$beta_sd` (scale-invariant).

  if (!is.null(priors$beta_prior)) {
    unknown <- setdiff(names(priors$beta_prior), cov_names)
    if (length(unknown) > 0L) {
      rlang::warn(paste0(
        "Unknown coefficient name(s) in `priors$beta_prior`: ",
        paste(paste0("`", unknown, "`"), collapse = ", "),
        ". Available parametric slopes: ",
        if (P_cov > 0L) paste(paste0("`", cov_names, "`"), collapse = ", ") else "<none>",
        "."
      ))
    }
    for (nm in intersect(names(priors$beta_prior), cov_names)) {
      idx <- match(nm, cov_names)
      beta_mean[idx] <- priors$beta_prior[[nm]][["mean"]]
      beta_sd[idx] <- priors$beta_prior[[nm]][["sd"]]
    }
  }

  eta_mean <- if (is.null(priors$eta_mean)) {
    rep(log(8.0 / J), J)
  } else if (length(priors$eta_mean) == 1L) {
    rep(priors$eta_mean, J)
  } else if (length(priors$eta_mean) == J) {
    priors$eta_mean
  } else {
    rlang::abort(paste0("`priors$eta_mean` must have length 1 or J = ", J, "."))
  }

  eta_sd <- if (length(priors$eta_sd) == 1L) {
    rep(priors$eta_sd, J)
  } else if (length(priors$eta_sd) == J) {
    priors$eta_sd
  } else {
    rlang::abort(paste0("`priors$eta_sd` must have length 1 or J = ", J, "."))
  }

  sm_sd_all <- bcppo_lookup_term_scale(priors$smooth_sd, sm_labels, 1.5, "smooth_sd")
  re_sd_all <- bcppo_lookup_term_scale(priors$re_sd, re_labels, 1.0, "re_sd", alt_prefixes = "re:")
  npo_p_sd_all <- bcppo_lookup_term_scale(
    priors$npo_sd, npo_p_labels, 1.0, "npo_sd",
    alt_prefixes = "npo:", warn_unused = FALSE
  )

  npo_2dy_sd_all <- rep(1.0, length(npo_2d_labels))
  npo_2dx_sd_all <- rep(1.0, length(npo_2d_labels))
  spec_npo <- priors$npo_sd
  nms_npo <- names(spec_npo)
  if (length(npo_2d_labels) > 0L) {
    if (length(spec_npo) == 1L && (is.null(nms_npo) || !nzchar(nms_npo[1L]))) {
      npo_2dy_sd_all[] <- as.numeric(spec_npo[1L])
      npo_2dx_sd_all[] <- as.numeric(spec_npo[1L])
    } else {
      for (i in seq_along(npo_2d_labels)) {
        lbl <- npo_2d_labels[i]
        for (cand in c(lbl, paste0("npo:", lbl))) {
          if (cand %in% nms_npo) {
            npo_2dy_sd_all[i] <- as.numeric(spec_npo[[cand]])
            npo_2dx_sd_all[i] <- as.numeric(spec_npo[[cand]])
          }
        }
        for (cand in c(paste0(lbl, ":y"), paste0("npo:", lbl, ":y"))) {
          if (cand %in% nms_npo) npo_2dy_sd_all[i] <- as.numeric(spec_npo[[cand]])
        }
        for (cand in c(paste0(lbl, ":x"), paste0("npo:", lbl, ":x"))) {
          if (cand %in% nms_npo) npo_2dx_sd_all[i] <- as.numeric(spec_npo[[cand]])
        }
      }
    }
  }
  if ((length(npo_p_labels) > 0L || length(npo_2d_labels) > 0L) &&
      !is.null(nms_npo) && any(nzchar(nms_npo))) {
    valid_npo <- c(
      npo_p_labels,
      if (length(npo_p_labels) > 0L) paste0("npo:", npo_p_labels),
      npo_2d_labels,
      if (length(npo_2d_labels) > 0L) c(
        paste0("npo:", npo_2d_labels),
        paste0(npo_2d_labels, ":y"),
        paste0("npo:", npo_2d_labels, ":y"),
        paste0(npo_2d_labels, ":x"),
        paste0("npo:", npo_2d_labels, ":x")
      )
    )
    unknown_npo <- setdiff(nms_npo[nzchar(nms_npo)], valid_npo)
    if (length(unknown_npo) > 0L) {
      rlang::warn(paste0(
        "Unused name(s) in `priors$npo_sd`: ",
        paste(paste0("`", unknown_npo, "`"), collapse = ", "), "."
      ))
    }
  }

  list(
    intercept_mean = priors$intercept_mean,
    intercept_sd = priors$intercept_sd,
    beta_mean = beta_mean,
    beta_sd = beta_sd,
    eta_mean = eta_mean,
    eta_sd = eta_sd,
    sm_sd = sm_sd_all,
    sm_df = if (is.infinite(priors$smooth_df)) 0.0 else priors$smooth_df,
    re_sd = re_sd_all,
    re_df = if (is.infinite(priors$re_df)) 0.0 else priors$re_df,
    npo_p_sd = npo_p_sd_all,
    npo_2dy_sd = npo_2dy_sd_all,
    npo_2dx_sd = npo_2dx_sd_all,
    npo_df = if (is.infinite(priors$npo_df)) 0.0 else priors$npo_df
  )
}

# Prepare Stan data list and exact transform metadata for inst/stan/bcppo.stan.
# Guarantees exact zero-weight exclusion invariance, pre-partitioned obs blocks,
# scaled thin QR (with rank-deficiency fallback), spectral whitening of 1D
# smooths and S_y, and exact simultaneous diagonalization of 2D tensor smooths.
bcppo_prepare_stan_data <- function(
  des,
  resp,
  knot_spec,
  It_a,
  M_a,
  It_b,
  non_po_sp = NULL,
  penalty_ratio = 1.0,
  priors = bcppo_priors()
) {
  X_lp <- des$X_lp
  Z <- des$Z
  weights <- as.numeric(des$weights)
  obs_type <- as.integer(resp$obs_type)
  J <- as.integer(knot_spec$J)
  P_lp <- as.integer(ncol(X_lp))
  P_re <- sum(vapply(des$re_specs, function(r) as.integer(r$n_levels), integer(1L)))
  P_sm <- sum(vapply(des$main_smooths, function(s) as.integer(s$n_cols), integer(1L)))
  P_param <- as.integer(P_lp - P_sm - P_re)
  P_cov <- as.integer(P_param - 1L)
  K_npo <- as.integer(ncol(Z))
  P <- as.integer(P_lp + J + K_npo * J)

  # Parameter names matching cppo() 1-to-1
  npo_names <- if (K_npo > 0L) {
    unlist(lapply(colnames(Z), function(nm) {
      paste0("npo:", nm, ".", seq_len(J))
    }), use.names = FALSE)
  } else {
    character(0L)
  }
  theta_names <- c(colnames(X_lp), paste0("eta.", seq_len(J)), npo_names)

  # 1. Drop zero-weight and uninformative (obs_type == 4) rows and partition
  #    into 4 contiguous blocks: [0 (exact); 1 (left); 2 (right); 3 (interval)].
  #    When K_npo > 0 and active rows have U <= 32 unique Z rows, sub-sort each
  #    obs block by unique-Z group u = 1..U for the block-gemv fast path.
  pos_w <- weights > 0.0
  idx0 <- which(pos_w & obs_type == 0L)
  idx1 <- which(pos_w & obs_type == 1L)
  idx2 <- which(pos_w & obs_type == 2L)
  idx3 <- which(pos_w & obs_type == 3L)
  active_idx <- c(idx0, idx1, idx2, idx3)

  N0 <- as.integer(length(idx0))
  N1 <- as.integer(length(idx1))
  N2 <- as.integer(length(idx2))
  N3 <- as.integer(length(idx3))
  N <- as.integer(length(active_idx))
  if (N < 1L) {
    rlang::abort("No informative positive-weight observations available for `bcppo()`.")
  }

  use_unique_z <- 0L
  U_npo <- 0L
  first_rep <- integer(0L)
  u0_start <- integer(0L)
  u0_end <- integer(0L)
  u1_start <- integer(0L)
  u1_end <- integer(0L)
  u2_start <- integer(0L)
  u2_end <- integer(0L)
  u3_start <- integer(0L)
  u3_end <- integer(0L)

  if (K_npo > 0L) {
    Z_init <- Z[active_idx, , drop = FALSE]
    too_many_u <- FALSE
    for (jc in seq_len(K_npo)) {
      if (length(unique(Z_init[, jc])) > 32L) {
        too_many_u <- TRUE
        break
      }
    }
    if (!too_many_u) {
      key_cols <- lapply(seq_len(K_npo), function(jc) sprintf("%.17g", Z_init[, jc]))
      u_keys <- do.call(paste, c(key_cols, list(sep = "\r")))
      uniq_keys <- unique(u_keys)
      U_found <- length(uniq_keys)
      if (U_found <= 32L) {
        use_unique_z <- 1L
        U_npo <- as.integer(U_found)
        u_all <- match(u_keys, uniq_keys)

        subsort_block <- function(idx_blk, u_blk, U_cnt) {
          st <- rep(1L, U_cnt)
          en <- rep(0L, U_cnt)
          if (length(idx_blk) == 0L) {
            return(list(idx = idx_blk, u = u_blk, start = st, end = en))
          }
          ord <- order(u_blk)
          idx_s <- idx_blk[ord]
          u_s <- u_blk[ord]
          for (uu in seq_len(U_cnt)) {
            pos_u <- which(u_s == uu)
            if (length(pos_u) > 0L) {
              st[uu] <- as.integer(pos_u[1L])
              en[uu] <- as.integer(pos_u[length(pos_u)])
            }
          }
          list(idx = idx_s, u = u_s, start = st, end = en)
        }

        off0 <- seq_len(N0)
        off1 <- if (N1 > 0L) (N0 + seq_len(N1)) else integer(0L)
        off2 <- if (N2 > 0L) (N0 + N1 + seq_len(N2)) else integer(0L)
        off3 <- if (N3 > 0L) (N0 + N1 + N2 + seq_len(N3)) else integer(0L)

        b0 <- subsort_block(idx0, u_all[off0], U_npo)
        b1 <- subsort_block(idx1, u_all[off1], U_npo)
        b2 <- subsort_block(idx2, u_all[off2], U_npo)
        b3 <- subsort_block(idx3, u_all[off3], U_npo)

        idx0 <- b0$idx
        idx1 <- b1$idx
        idx2 <- b2$idx
        idx3 <- b3$idx
        u0_start <- b0$start
        u0_end <- b0$end
        u1_start <- b1$start
        u1_end <- b1$end
        u2_start <- b2$start
        u2_end <- b2$end
        u3_start <- b3$start
        u3_end <- b3$end

        active_idx <- c(idx0, idx1, idx2, idx3)
        u_sorted <- c(b0$u, b1$u, b2$u, b3$u)
        first_rep <- match(seq_len(U_npo), u_sorted)
      }
    }
  }

  It_a0 <- if (N0 > 0L) It_a[idx0, , drop = FALSE] else matrix(0.0, nrow = 0L, ncol = J)
  M_a0 <- if (N0 > 0L) M_a[idx0, , drop = FALSE] else matrix(0.0, nrow = 0L, ncol = J)
  It_b1 <- if (N1 > 0L) It_b[idx1, , drop = FALSE] else matrix(0.0, nrow = 0L, ncol = J)
  It_a2 <- if (N2 > 0L) It_a[idx2, , drop = FALSE] else matrix(0.0, nrow = 0L, ncol = J)
  It_a3 <- if (N3 > 0L) It_a[idx3, , drop = FALSE] else matrix(0.0, nrow = 0L, ncol = J)
  It_b3 <- if (N3 > 0L) It_b[idx3, , drop = FALSE] else matrix(0.0, nrow = 0L, ncol = J)
  It_diff3 <- if (N3 > 0L) pmax(It_b3 - It_a3, 0.0) else matrix(0.0, nrow = 0L, ncol = J)
  storage.mode(It_a0) <- "double"
  storage.mode(M_a0) <- "double"
  storage.mode(It_b1) <- "double"
  storage.mode(It_a2) <- "double"
  storage.mode(It_a3) <- "double"
  storage.mode(It_b3) <- "double"
  storage.mode(It_diff3) <- "double"

  w_act <- weights[active_idx]
  has_weights <- as.integer(any(abs(w_act - 1.0) > 1e-15))
  weights_stan <- if (has_weights == 1L) as.numeric(w_act) else rep(1.0, N)

  # 2. Spectral null/range decomposition of 1D main smooths
  M_sm <- as.integer(length(des$main_smooths))
  sm_labels <- vapply(des$main_smooths, function(s) s$label, character(1L))
  sm_transforms <- list()
  X_sm_null_list <- list()
  sm_null_names <- character(0L)
  X_sm_pen_list <- list()
  sm_pen_block <- integer(0L)
  sm_free_idx <- integer(M_sm)
  sm_tau_fixed <- rep(1.0, M_sm)
  sm_is_fixed <- logical(M_sm)
  M_sm_free <- 0L
  cur_null_offset <- P_cov
  cur_pen_offset <- 0L

  for (m in seq_len(M_sm)) {
    sm <- des$main_smooths[[m]]
    S_m <- 0.5 * (sm$spec$S + t(sm$spec$S))
    eig <- eigen(S_m, symmetric = TRUE)
    max_ev <- max(eig$values)
    is_pos <- if (max_ev > 0.0) eig$values > max_ev * 1e-12 else rep(FALSE, length(eig$values))

    U_pos <- eig$vectors[, is_pos, drop = FALSE]
    ev_pos <- eig$values[is_pos]
    U_null <- eig$vectors[, !is_pos, drop = FALSE]

    r_m <- ncol(U_pos)
    n0_m <- ncol(U_null)
    X_s_act <- X_lp[active_idx, sm$col_start:sm$col_end, drop = FALSE]

    # Penalized whitened range-space factor: L_pen %*% t(L_pen) == S_m^+
    if (r_m > 0L) {
      inv_sqrt_ev <- 1.0 / sqrt(ev_pos)
      L_pen <- U_pos * rep(inv_sqrt_ev, each = nrow(U_pos))
      X_pen_m <- X_s_act %*% L_pen
      X_sm_pen_list[[length(X_sm_pen_list) + 1L]] <- X_pen_m
      sm_pen_block <- c(sm_pen_block, rep(as.integer(m), r_m))
    } else {
      inv_sqrt_ev <- numeric(0L)
      L_pen <- matrix(0.0, nrow = nrow(S_m), ncol = 0L)
    }

    # Unpenalized nullspace factor (standardized to unit SD on active rows)
    if (n0_m > 0L) {
      X_null_raw <- X_s_act %*% U_null
      sd_null <- apply(X_null_raw, 2L, stats::sd)
      sd_null[!is.finite(sd_null) | sd_null <= 1e-12] <- 1.0
      L_null <- U_null * rep(1.0 / sd_null, each = nrow(U_null))
      X_null_m <- X_s_act %*% L_null
      X_sm_null_list[[length(X_sm_null_list) + 1L]] <- X_null_m
      sm_null_names <- c(sm_null_names, paste0(sm$label, ".null", seq_len(n0_m)))
    } else {
      sd_null <- numeric(0L)
      L_null <- matrix(0.0, nrow = nrow(S_m), ncol = 0L)
    }

    if (!is.null(sm$sp) && !is.na(sm$sp)) {
      sm_free_idx[m] <- 0L
      sm_tau_fixed[m] <- 1.0 / sqrt(as.numeric(sm$sp))
      sm_is_fixed[m] <- TRUE
    } else {
      M_sm_free <- M_sm_free + 1L
      sm_free_idx[m] <- as.integer(M_sm_free)
      sm_tau_fixed[m] <- 1.0
      sm_is_fixed[m] <- FALSE
    }

    sm_transforms[[m]] <- list(
      label = sm$label,
      col_start = as.integer(sm$col_start),
      col_end = as.integer(sm$col_end),
      n_cols = as.integer(sm$n_cols),
      U_pos = U_pos,
      ev_pos = ev_pos,
      L_pen = L_pen,
      U_null = U_null,
      sd_null = sd_null,
      L_null = L_null,
      null_lin_idx = if (n0_m > 0L) (cur_null_offset + seq_len(n0_m)) else integer(0L),
      pen_z_idx = if (r_m > 0L) (cur_pen_offset + seq_len(r_m)) else integer(0L),
      free_idx = sm_free_idx[m],
      tau_fixed = sm_tau_fixed[m],
      is_fixed = sm_is_fixed[m]
    )
    cur_null_offset <- cur_null_offset + n0_m
    cur_pen_offset <- cur_pen_offset + r_m
  }

  P_sm_pen <- as.integer(cur_pen_offset)
  X_sm_pen <- if (P_sm_pen > 0L) {
    do.call(cbind, X_sm_pen_list)
  } else {
    matrix(0.0, nrow = N, ncol = 0L)
  }
  storage.mode(X_sm_pen) <- "double"

  # 3. Centered linear block X_lin = [X_cov, X_sm_null] and scaled thin QR
  cov_names <- if (P_cov > 0L) colnames(X_lp)[2L:P_param] else character(0L)
  X_cov_act <- if (P_cov > 0L) {
    X_lp[active_idx, 2L:P_param, drop = FALSE]
  } else {
    matrix(0.0, nrow = N, ncol = 0L)
  }
  X_sm_null_act <- if (length(X_sm_null_list) > 0L) {
    do.call(cbind, X_sm_null_list)
  } else {
    matrix(0.0, nrow = N, ncol = 0L)
  }
  X_lin_raw <- cbind(X_cov_act, X_sm_null_act)
  storage.mode(X_lin_raw) <- "double"
  P_lin <- as.integer(ncol(X_lin_raw))

  if (P_lin > 0L) {
    x_lin_bar <- as.numeric(colMeans(X_lin_raw))
    X_lin_c <- sweep(X_lin_raw, 2L, x_lin_bar, "-")
    use_qr <- 0L
    if (N > P_lin + 1L) {
      qr_obj <- qr(X_lin_c)
      if (qr_obj$rank == P_lin && identical(as.integer(qr_obj$pivot), seq_len(P_lin))) {
        R_raw <- qr.R(qr_obj)
        d_abs <- abs(diag(R_raw))
        if (all(is.finite(d_abs)) && min(d_abs) > 1e-8 * max(d_abs) && max(d_abs) > 0.0) {
          scale_qr <- sqrt(N - 1.0)
          Q_ast <- qr.Q(qr_obj) * scale_qr
          R_ast <- R_raw / scale_qr
          R_ast_inv <- backsolve(R_ast, diag(P_lin))
          if (all(is.finite(Q_ast)) && all(is.finite(R_ast_inv))) {
            use_qr <- 1L
            X_lin_stan <- Q_ast
          }
        }
      }
    }
    if (use_qr == 0L) {
      X_lin_stan <- X_lin_c
      R_ast <- diag(P_lin)
      R_ast_inv <- diag(P_lin)
    }
  } else {
    x_lin_bar <- numeric(0L)
    use_qr <- 0L
    X_lin_stan <- matrix(0.0, nrow = N, ncol = 0L)
    R_ast <- matrix(0.0, nrow = 0L, ncol = 0L)
    R_ast_inv <- matrix(0.0, nrow = 0L, ncol = 0L)
  }
  storage.mode(X_lin_stan) <- "double"
  storage.mode(R_ast) <- "double"
  storage.mode(R_ast_inv) <- "double"

  # 4. Random intercepts (flattened O(N) indexing)
  M_re <- as.integer(length(des$re_specs))
  re_labels <- vapply(des$re_specs, function(r) r$label, character(1L))
  re_transforms <- list()
  re_obs_idx <- matrix(integer(0L), nrow = M_re, ncol = N)
  re_level_block <- integer(0L)
  re_free_idx <- integer(M_re)
  re_tau_fixed <- rep(1.0, M_re)
  re_is_fixed <- logical(M_re)
  M_re_free <- 0L
  cur_re_offset <- 0L

  for (r in seq_len(M_re)) {
    rs <- des$re_specs[[r]]
    G_r <- as.integer(rs$n_levels)
    Z_re_act <- X_lp[active_idx, rs$col_start:rs$col_end, drop = FALSE]
    # Exact 1-based local level index per active row from one-hot columns
    local_idx <- max.col(Z_re_act, ties.method = "first")
    if (any(Z_re_act[cbind(seq_len(N), local_idx)] != 1.0)) {
      rlang::abort(paste0(
        "Active observation missing valid level for random-effect group `",
        rs$label, "`."
      ))
    }
    re_obs_idx[r, ] <- as.integer(cur_re_offset + local_idx)
    re_level_block <- c(re_level_block, rep(as.integer(r), G_r))

    if (!is.null(rs$sp) && !is.na(rs$sp)) {
      re_free_idx[r] <- 0L
      re_tau_fixed[r] <- 1.0 / sqrt(as.numeric(rs$sp))
      re_is_fixed[r] <- TRUE
    } else {
      M_re_free <- M_re_free + 1L
      re_free_idx[r] <- as.integer(M_re_free)
      re_tau_fixed[r] <- 1.0
      re_is_fixed[r] <- FALSE
    }

    re_transforms[[r]] <- list(
      label = rs$label,
      levels = rs$levels,
      n_levels = G_r,
      col_start = as.integer(rs$col_start),
      col_end = as.integer(rs$col_end),
      z_idx = as.integer(cur_re_offset + seq_len(G_r)),
      free_idx = re_free_idx[r],
      tau_fixed = re_tau_fixed[r],
      is_fixed = re_is_fixed[r]
    )
    cur_re_offset <- cur_re_offset + G_r
  }
  P_re_tot <- as.integer(cur_re_offset)
  storage.mode(re_obs_idx) <- "integer"

  # 5. Non-PO blocks (shared S_y eigenstructure + parametric + 2D tensor smooths)
  resolved_npo_sp <- cppo_resolve_nonpo_sp(des$Z_blocks, non_po_sp)

  if (K_npo > 0L) {
    S_y <- cppo_nonpo_penalty(J = J, penalty_ratio = penalty_ratio, n_cols = 1L)$S
    eig_y <- eigen(0.5 * (S_y + t(S_y)), symmetric = TRUE)
    ev_y <- pmax(eig_y$values, .Machine$double.eps)
    sqrt_ev_y <- sqrt(ev_y)
    U_y <- eig_y$vectors
    U_y_T <- t(U_y)
    # L_y_inv_T = diag(1 / sqrt(ev_y)) %*% U_y_T => L_y_inv %*% t(L_y_inv) == S_y^{-1}
    L_y_inv_T <- (1.0 / sqrt_ev_y) * U_y_T
  } else {
    ev_y <- rep(1.0, J)
    sqrt_ev_y <- rep(1.0, J)
    U_y <- diag(J)
    U_y_T <- diag(J)
    L_y_inv_T <- diag(J)
  }
  storage.mode(U_y_T) <- "double"
  storage.mode(L_y_inv_T) <- "double"

  Z_act <- if (K_npo > 0L) {
    Z[active_idx, , drop = FALSE]
  } else {
    matrix(0.0, nrow = N, ncol = 0L)
  }

  Z_p_list <- list()
  npo_p_col_block <- integer(0L)
  npo_p_free_idx <- integer(0L)
  npo_p_tau_fixed <- numeric(0L)
  npo_p_is_fixed <- logical(0L)
  npo_p_labels <- character(0L)
  npo_p_transforms <- list()
  M_npo_p <- 0L
  M_npo_p_free <- 0L
  K_npo_p <- 0L

  Z_2d_list <- list()
  npo_2d_col_block <- integer(0L)
  sqrt_ev_x_2d <- numeric(0L)
  npo_2d_y_free_idx <- integer(0L)
  npo_2d_x_free_idx <- integer(0L)
  npo_2d_tau_y_fixed <- numeric(0L)
  npo_2d_tau_x_fixed <- numeric(0L)
  npo_2d_y_is_fixed <- logical(0L)
  npo_2d_x_is_fixed <- logical(0L)
  npo_2d_labels <- character(0L)
  npo_2d_transforms <- list()
  M_npo_2d <- 0L
  M_npo_2d_y_free <- 0L
  M_npo_2d_x_free <- 0L
  K_npo_2d <- 0L

  # Track exact sp_names order matching cppo(): smooths, RE, then Z_blocks in order
  sp_order <- list()
  for (m in seq_len(M_sm)) {
    sp_order[[length(sp_order) + 1L]] <- list(
      name = sm_labels[m],
      kind = "sm",
      block = m,
      is_fixed = sm_is_fixed[m],
      free_idx = sm_free_idx[m],
      tau_fixed = sm_tau_fixed[m]
    )
  }
  for (r in seq_len(M_re)) {
    sp_order[[length(sp_order) + 1L]] <- list(
      name = paste0("re:", re_labels[r]),
      kind = "re",
      block = r,
      is_fixed = re_is_fixed[r],
      free_idx = re_free_idx[r],
      tau_fixed = re_tau_fixed[r]
    )
  }

  for (b in seq_along(des$Z_blocks)) {
    blk <- des$Z_blocks[[b]]
    sp_b <- resolved_npo_sp[[b]]
    z_cols <- blk$z_start:blk$z_end
    Z_b <- Z_act[, z_cols, drop = FALSE]

    if (blk$type == "parametric") {
      M_npo_p <- M_npo_p + 1L
      npo_p_labels <- c(npo_p_labels, blk$label)
      Z_p_list[[M_npo_p]] <- Z_b
      npo_p_col_block <- c(npo_p_col_block, rep(as.integer(M_npo_p), blk$n_cols))

      if (!is.na(sp_b[1L])) {
        f_idx <- 0L
        t_fix <- 1.0 / sqrt(as.numeric(sp_b[1L]))
        is_fix <- TRUE
      } else {
        M_npo_p_free <- M_npo_p_free + 1L
        f_idx <- as.integer(M_npo_p_free)
        t_fix <- 1.0
        is_fix <- FALSE
      }
      npo_p_free_idx <- c(npo_p_free_idx, f_idx)
      npo_p_tau_fixed <- c(npo_p_tau_fixed, t_fix)
      npo_p_is_fixed <- c(npo_p_is_fixed, is_fix)

      p_rows <- as.integer(K_npo_p + seq_len(blk$n_cols))
      npo_p_transforms[[M_npo_p]] <- list(
        label = blk$label,
        z_cols = as.integer(z_cols),
        p_rows = p_rows,
        n_cols = as.integer(blk$n_cols),
        free_idx = f_idx,
        tau_fixed = t_fix,
        is_fixed = is_fix
      )
      K_npo_p <- as.integer(K_npo_p + blk$n_cols)

      sp_order[[length(sp_order) + 1L]] <- list(
        name = paste0("npo:", blk$label),
        kind = "npo_p",
        block = M_npo_p,
        is_fixed = is_fix,
        free_idx = f_idx,
        tau_fixed = t_fix
      )
    } else {
      M_npo_2d <- M_npo_2d + 1L
      npo_2d_labels <- c(npo_2d_labels, blk$label)

      # Normalize S_x identically to cppo_nonpo_smooth_penalties()
      S_x <- 0.5 * (blk$spec$S + t(blk$spec$S))
      md_x <- mean(diag(S_x))
      if (md_x > 0.0) S_x <- S_x / md_x
      S_x <- 0.5 * (S_x + t(S_x))
      eig_x <- eigen(S_x, symmetric = TRUE)
      max_ev_x <- max(eig_x$values)
      ev_x <- if (max_ev_x > 0.0) {
        ifelse(eig_x$values > max_ev_x * 1e-12, eig_x$values, 0.0)
      } else {
        rep(0.0, length(eig_x$values))
      }
      sqrt_ev_x <- sqrt(ev_x)
      U_x <- eig_x$vectors
      Z_b_star <- Z_b %*% U_x

      Z_2d_list[[M_npo_2d]] <- Z_b_star
      npo_2d_col_block <- c(npo_2d_col_block, rep(as.integer(M_npo_2d), blk$n_cols))
      sqrt_ev_x_2d <- c(sqrt_ev_x_2d, sqrt_ev_x)

      if (!is.na(sp_b[1L])) {
        fy_idx <- 0L
        ty_fix <- 1.0 / sqrt(as.numeric(sp_b[1L]))
        y_fix <- TRUE
      } else {
        M_npo_2d_y_free <- M_npo_2d_y_free + 1L
        fy_idx <- as.integer(M_npo_2d_y_free)
        ty_fix <- 1.0
        y_fix <- FALSE
      }
      if (!is.na(sp_b[2L])) {
        fx_idx <- 0L
        tx_fix <- 1.0 / sqrt(as.numeric(sp_b[2L]))
        x_fix <- TRUE
      } else {
        M_npo_2d_x_free <- M_npo_2d_x_free + 1L
        fx_idx <- as.integer(M_npo_2d_x_free)
        tx_fix <- 1.0
        x_fix <- FALSE
      }
      npo_2d_y_free_idx <- c(npo_2d_y_free_idx, fy_idx)
      npo_2d_x_free_idx <- c(npo_2d_x_free_idx, fx_idx)
      npo_2d_tau_y_fixed <- c(npo_2d_tau_y_fixed, ty_fix)
      npo_2d_tau_x_fixed <- c(npo_2d_tau_x_fixed, tx_fix)
      npo_2d_y_is_fixed <- c(npo_2d_y_is_fixed, y_fix)
      npo_2d_x_is_fixed <- c(npo_2d_x_is_fixed, x_fix)

      d2_rows <- as.integer(K_npo_2d + seq_len(blk$n_cols))
      npo_2d_transforms[[M_npo_2d]] <- list(
        label = blk$label,
        z_cols = as.integer(z_cols),
        d2_rows = d2_rows,
        n_cols = as.integer(blk$n_cols),
        U_x = U_x,
        sqrt_ev_x = sqrt_ev_x,
        y_free_idx = fy_idx,
        x_free_idx = fx_idx,
        tau_y_fixed = ty_fix,
        tau_x_fixed = tx_fix,
        y_is_fixed = y_fix,
        x_is_fixed = x_fix
      )
      K_npo_2d <- as.integer(K_npo_2d + blk$n_cols)

      sp_order[[length(sp_order) + 1L]] <- list(
        name = paste0("npo:", blk$label, ":y"),
        kind = "npo_2d_y",
        block = M_npo_2d,
        is_fixed = y_fix,
        free_idx = fy_idx,
        tau_fixed = ty_fix
      )
      sp_order[[length(sp_order) + 1L]] <- list(
        name = paste0("npo:", blk$label, ":x"),
        kind = "npo_2d_x",
        block = M_npo_2d,
        is_fixed = x_fix,
        free_idx = fx_idx,
        tau_fixed = tx_fix
      )
    }
  }

  Z_p_raw <- if (K_npo_p > 0L) do.call(cbind, Z_p_list) else matrix(0.0, nrow = N, ncol = 0L)
  Z_2d_star_raw <- if (K_npo_2d > 0L) do.call(cbind, Z_2d_list) else matrix(0.0, nrow = N, ncol = 0L)
  storage.mode(Z_p_raw) <- "double"
  storage.mode(Z_2d_star_raw) <- "double"

  # Center non-PO design matrices on active rows for orthogonal eta_c geometry
  # (unit-Jacobian reparameterization preserving 100% exact target posterior)
  z_p_bar <- if (K_npo_p > 0L) as.numeric(colMeans(Z_p_raw)) else numeric(0L)
  Z_p_c <- if (K_npo_p > 0L) sweep(Z_p_raw, 2L, z_p_bar, "-") else matrix(0.0, nrow = N, ncol = 0L)
  z_2d_star_bar <- if (K_npo_2d > 0L) as.numeric(colMeans(Z_2d_star_raw)) else numeric(0L)
  Z_2d_star_c <- if (K_npo_2d > 0L) sweep(Z_2d_star_raw, 2L, z_2d_star_bar, "-") else matrix(0.0, nrow = N, ncol = 0L)

  if (use_unique_z == 1L) {
    N_z_full <- 0L
    Z_p <- matrix(0.0, nrow = 0L, ncol = K_npo_p)
    Z_p_u <- if (K_npo_p > 0L) Z_p_c[first_rep, , drop = FALSE] else matrix(0.0, nrow = U_npo, ncol = 0L)
    Z_2d_star <- matrix(0.0, nrow = 0L, ncol = K_npo_2d)
    Z_2d_star_u <- if (K_npo_2d > 0L) Z_2d_star_c[first_rep, , drop = FALSE] else matrix(0.0, nrow = U_npo, ncol = 0L)
  } else {
    N_z_full <- if (K_npo > 0L) as.integer(N) else 0L
    Z_p <- if (N_z_full > 0L) Z_p_c else matrix(0.0, nrow = 0L, ncol = K_npo_p)
    Z_p_u <- matrix(0.0, nrow = 0L, ncol = K_npo_p)
    Z_2d_star <- if (N_z_full > 0L) Z_2d_star_c else matrix(0.0, nrow = 0L, ncol = K_npo_2d)
    Z_2d_star_u <- matrix(0.0, nrow = 0L, ncol = K_npo_2d)
  }
  storage.mode(Z_p) <- "double"
  storage.mode(Z_p_u) <- "double"
  storage.mode(Z_2d_star) <- "double"
  storage.mode(Z_2d_star_u) <- "double"

  # 6. Resolve priors (matching free block indices exactly)
  pr <- bcppo_resolve_priors(
    priors = priors,
    X_cov_active = X_cov_act,
    cov_names = cov_names,
    sm_null_names = sm_null_names,
    J = J,
    sm_labels = sm_labels,
    re_labels = re_labels,
    npo_p_labels = npo_p_labels,
    npo_2d_labels = npo_2d_labels
  )

  prior_sm_sd <- if (M_sm_free > 0L) as.numeric(pr$sm_sd[!sm_is_fixed]) else numeric(0L)
  prior_sm_df <- rep(as.numeric(pr$sm_df), M_sm_free)
  prior_re_sd <- if (M_re_free > 0L) as.numeric(pr$re_sd[!re_is_fixed]) else numeric(0L)
  prior_re_df <- rep(as.numeric(pr$re_df), M_re_free)
  prior_npo_p_sd <- if (M_npo_p_free > 0L) as.numeric(pr$npo_p_sd[!npo_p_is_fixed]) else numeric(0L)
  prior_npo_p_df <- rep(as.numeric(pr$npo_df), M_npo_p_free)
  prior_npo_2d_y_sd <- if (M_npo_2d_y_free > 0L) as.numeric(pr$npo_2dy_sd[!npo_2d_y_is_fixed]) else numeric(0L)
  prior_npo_2d_y_df <- rep(as.numeric(pr$npo_df), M_npo_2d_y_free)
  prior_npo_2d_x_sd <- if (M_npo_2d_x_free > 0L) as.numeric(pr$npo_2dx_sd[!npo_2d_x_is_fixed]) else numeric(0L)
  prior_npo_2d_x_df <- rep(as.numeric(pr$npo_df), M_npo_2d_x_free)

  # 7. Assemble exact inst/stan/bcppo.stan data list (strict integer coercions)
  stan_data <- list(
    N0 = as.integer(N0),
    N1 = as.integer(N1),
    N2 = as.integer(N2),
    N3 = as.integer(N3),
    J = as.integer(J),
    It_a0 = It_a0,
    M_a0 = M_a0,
    It_b1 = It_b1,
    It_a2 = It_a2,
    It_a3 = It_a3,
    It_b3 = It_b3,
    It_diff3 = It_diff3,
    has_weights = as.integer(has_weights),
    weights = as.numeric(weights_stan),
    prior_intercept_mean = as.numeric(pr$intercept_mean),
    prior_intercept_sd = as.numeric(pr$intercept_sd),
    P_lin = as.integer(P_lin),
    use_qr = as.integer(use_qr),
    X_lin = X_lin_stan,
    R_ast_inv = R_ast_inv,
    prior_beta_mean = as.numeric(pr$beta_mean),
    prior_beta_sd = as.numeric(pr$beta_sd),
    prior_eta_mean = as.numeric(pr$eta_mean),
    prior_eta_sd = as.numeric(pr$eta_sd),
    M_sm = as.integer(M_sm),
    M_sm_free = as.integer(M_sm_free),
    P_sm_pen = as.integer(P_sm_pen),
    X_sm_pen = X_sm_pen,
    sm_pen_block = as.integer(sm_pen_block),
    sm_free_idx = as.integer(sm_free_idx),
    sm_tau_fixed = as.numeric(sm_tau_fixed),
    prior_sm_sd = as.numeric(prior_sm_sd),
    prior_sm_df = as.numeric(prior_sm_df),
    M_re = as.integer(M_re),
    M_re_free = as.integer(M_re_free),
    P_re_tot = as.integer(P_re_tot),
    re_obs_idx = re_obs_idx,
    re_level_block = as.integer(re_level_block),
    re_free_idx = as.integer(re_free_idx),
    re_tau_fixed = as.numeric(re_tau_fixed),
    prior_re_sd = as.numeric(prior_re_sd),
    prior_re_df = as.numeric(prior_re_df),
    use_unique_z = as.integer(use_unique_z),
    U_npo = as.integer(U_npo),
    N_z_full = as.integer(N_z_full),
    u0_start = as.integer(u0_start),
    u0_end = as.integer(u0_end),
    u1_start = as.integer(u1_start),
    u1_end = as.integer(u1_end),
    u2_start = as.integer(u2_start),
    u2_end = as.integer(u2_end),
    u3_start = as.integer(u3_start),
    u3_end = as.integer(u3_end),
    M_npo_p = as.integer(M_npo_p),
    M_npo_p_free = as.integer(M_npo_p_free),
    K_npo_p = as.integer(K_npo_p),
    Z_p = Z_p,
    Z_p_u = Z_p_u,
    z_p_bar = as.numeric(z_p_bar),
    npo_p_col_block = as.integer(npo_p_col_block),
    L_y_inv_T = L_y_inv_T,
    npo_p_free_idx = as.integer(npo_p_free_idx),
    npo_p_tau_fixed = as.numeric(npo_p_tau_fixed),
    prior_npo_p_sd = as.numeric(prior_npo_p_sd),
    prior_npo_p_df = as.numeric(prior_npo_p_df),
    M_npo_2d = as.integer(M_npo_2d),
    M_npo_2d_y_free = as.integer(M_npo_2d_y_free),
    M_npo_2d_x_free = as.integer(M_npo_2d_x_free),
    K_npo_2d = as.integer(K_npo_2d),
    Z_2d_star = Z_2d_star,
    Z_2d_star_u = Z_2d_star_u,
    z_2d_star_bar = as.numeric(z_2d_star_bar),
    npo_2d_col_block = as.integer(npo_2d_col_block),
    sqrt_ev_x_2d = as.numeric(sqrt_ev_x_2d),
    sqrt_ev_y = as.numeric(sqrt_ev_y),
    U_y_T = U_y_T,
    npo_2d_y_free_idx = as.integer(npo_2d_y_free_idx),
    npo_2d_x_free_idx = as.integer(npo_2d_x_free_idx),
    npo_2d_tau_y_fixed = as.numeric(npo_2d_tau_y_fixed),
    npo_2d_tau_x_fixed = as.numeric(npo_2d_tau_x_fixed),
    prior_npo_2d_y_sd = as.numeric(prior_npo_2d_y_sd),
    prior_npo_2d_y_df = as.numeric(prior_npo_2d_y_df),
    prior_npo_2d_x_sd = as.numeric(prior_npo_2d_x_sd),
    prior_npo_2d_x_df = as.numeric(prior_npo_2d_x_df)
  )

  # Strict finiteness validation before handing to Stan
  for (nm in names(stan_data)) {
    val <- stan_data[[nm]]
    if (length(val) > 0L && any(!is.finite(val))) {
      rlang::abort(paste0(
        "Non-finite value detected in prepared Stan data field `", nm, "`."
      ))
    }
  }

  sp_names <- vapply(sp_order, function(e) e$name, character(1L))
  sp_is_fixed <- stats::setNames(
    vapply(sp_order, function(e) isTRUE(e$is_fixed), logical(1L)),
    sp_names
  )

  transforms <- list(
    N = N,
    N0 = N0,
    N1 = N1,
    N2 = N2,
    N3 = N3,
    active_idx = active_idx,
    P_param = P_param,
    P_cov = P_cov,
    P_lp = P_lp,
    P_lin = P_lin,
    P_sm_pen = P_sm_pen,
    P_re_tot = P_re_tot,
    J = J,
    K_npo = K_npo,
    K_npo_p = K_npo_p,
    K_npo_2d = K_npo_2d,
    P = P,
    theta_names = theta_names,
    sp_names = sp_names,
    sp_is_fixed = sp_is_fixed,
    sp_order = sp_order,
    use_qr = use_qr,
    use_unique_z = use_unique_z,
    U_npo = U_npo,
    x_lin_bar = x_lin_bar,
    z_p_bar = z_p_bar,
    z_2d_star_bar = z_2d_star_bar,
    R_ast = R_ast,
    R_ast_inv = R_ast_inv,
    eta_mean = as.numeric(pr$eta_mean),
    eta_sd = as.numeric(pr$eta_sd),
    U_y = U_y,
    U_y_T = U_y_T,
    sqrt_ev_y = sqrt_ev_y,
    L_y_inv_T = L_y_inv_T,
    sm_transforms = sm_transforms,
    re_transforms = re_transforms,
    npo_p_transforms = npo_p_transforms,
    npo_2d_transforms = npo_2d_transforms
  )

  list(stan_data = stan_data, transforms = transforms, resolved_priors = pr)
}

# Build per-chain constrained initialization list for bcppo_stan_sample().
# Supports init = "cppo" (fast capped C++ warm-start + reproducible jitter),
# init = "neutral", numeric scalar init radius, or custom user list/function.
bcppo_make_inits <- function(
  init,
  chains,
  seed,
  prep,
  des = NULL,
  resp = NULL,
  knot_spec = NULL,
  It_a = NULL,
  M_a = NULL,
  It_b = NULL,
  non_po_sp = NULL,
  penalty_ratio = 1.0
) {
  if (is.null(init) || is.numeric(init) || is.function(init) || is.list(init)) {
    return(init)
  }
  if (!is.character(init) || length(init) != 1L) {
    rlang::abort("`init` must be 'cppo', 'neutral', a numeric radius, a list, or a function.")
  }
  init <- match.arg(init, c("cppo", "neutral"))

  sd_data <- prep$stan_data
  tr <- prep$transforms

  # Neutral base point (guaranteed finite and inside typical set)
  base_beta0_c <- 0.0
  if (!is.null(resp) && !is.null(knot_spec) && !is.null(des)) {
    anc <- knot_spec$anchor
    is_below <- ifelse(
      resp$obs_type == 0L, resp$a <= anc,
      ifelse(
        resp$obs_type == 1L, resp$b <= anc,
        ifelse(
          resp$obs_type == 2L, FALSE,
          ifelse(resp$obs_type == 3L, 0.5 * (resp$a + resp$b) <= anc, NA)
        )
      )
    )
    valid_info <- des$rep_idx & !is.na(is_below)
    if (any(valid_info)) {
      p0 <- stats::weighted.mean(as.numeric(is_below[valid_info]), des$weights[valid_info])
      p0 <- min(max(p0, 0.05), 0.95)
      base_beta0_c <- -stats::qlogis(p0)
    }
  }

  base <- list(
    beta0_c = base_beta0_c,
    theta_lin = rep(0.0, tr$P_lin),
    eta_raw = (rep(log(6.0 / tr$J), tr$J) - tr$eta_mean) / tr$eta_sd,
    tau_sm_free = rep(0.4, sd_data$M_sm_free),
    z_sm = rep(0.0, tr$P_sm_pen),
    tau_re_free = rep(0.4, sd_data$M_re_free),
    z_re = rep(0.0, tr$P_re_tot),
    tau_npo_p_free = rep(0.3, sd_data$M_npo_p_free),
    z_npo_p = matrix(0.0, nrow = tr$K_npo_p, ncol = tr$J),
    tau_npo_2d_y_free = rep(0.3, sd_data$M_npo_2d_y_free),
    tau_npo_2d_x_free = rep(0.4, sd_data$M_npo_2d_x_free),
    z_npo_2d = matrix(0.0, nrow = tr$K_npo_2d, ncol = tr$J)
  )

  if (init == "cppo" && !is.null(des) && !is.null(resp) && !is.null(knot_spec)) {
    warm <- tryCatch(
      bcppo_fast_cppo_warmstart(
        des = des,
        resp = resp,
        knot_spec = knot_spec,
        It_a = It_a,
        M_a = M_a,
        It_b = It_b,
        non_po_sp = non_po_sp,
        penalty_ratio = penalty_ratio,
        tr = tr,
        sd_data = sd_data,
        base = base
      ),
      error = function(e) NULL
    )
    if (!is.null(warm)) {
      base <- warm
    }
  }

  # Generate reproducible per-chain constrained lists with gentle N(0, 0.1^2) jitter
  jitter_sd <- 0.1
  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (old_seed_exists) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
  } else {
    on.exit(if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
  }

  out <- vector("list", chains)
  for (ch in seq_len(chains)) {
    set.seed(as.integer((as.numeric(seed) + 1009 * ch) %% 2147483647))
    init_c <- list(
      beta0_c = base$beta0_c + stats::rnorm(1L, 0.0, jitter_sd),
      eta_raw = base$eta_raw + stats::rnorm(tr$J, 0.0, jitter_sd)
    )
    if (tr$P_lin > 0L) {
      init_c$theta_lin <- base$theta_lin + stats::rnorm(tr$P_lin, 0.0, jitter_sd)
    }
    if (sd_data$M_sm_free > 0L) {
      init_c$tau_sm_free <- pmax(0.05, base$tau_sm_free * exp(stats::rnorm(sd_data$M_sm_free, 0.0, jitter_sd)))
    }
    if (tr$P_sm_pen > 0L) {
      init_c$z_sm <- base$z_sm + stats::rnorm(tr$P_sm_pen, 0.0, jitter_sd)
    }
    if (sd_data$M_re_free > 0L) {
      init_c$tau_re_free <- pmax(0.05, base$tau_re_free * exp(stats::rnorm(sd_data$M_re_free, 0.0, jitter_sd)))
    }
    if (tr$P_re_tot > 0L) {
      init_c$z_re <- base$z_re + stats::rnorm(tr$P_re_tot, 0.0, jitter_sd)
    }
    if (sd_data$M_npo_p_free > 0L) {
      init_c$tau_npo_p_free <- pmax(0.05, base$tau_npo_p_free * exp(stats::rnorm(sd_data$M_npo_p_free, 0.0, jitter_sd)))
    }
    if (tr$K_npo_p > 0L) {
      init_c$z_npo_p <- base$z_npo_p + matrix(stats::rnorm(tr$K_npo_p * tr$J, 0.0, jitter_sd),
                                              nrow = tr$K_npo_p, ncol = tr$J)
    }
    if (sd_data$M_npo_2d_y_free > 0L) {
      init_c$tau_npo_2d_y_free <- pmax(0.05, base$tau_npo_2d_y_free * exp(stats::rnorm(sd_data$M_npo_2d_y_free, 0.0, jitter_sd)))
    }
    if (sd_data$M_npo_2d_x_free > 0L) {
      init_c$tau_npo_2d_x_free <- pmax(0.05, base$tau_npo_2d_x_free * exp(stats::rnorm(sd_data$M_npo_2d_x_free, 0.0, jitter_sd)))
    }
    if (tr$K_npo_2d > 0L) {
      init_c$z_npo_2d <- base$z_npo_2d + matrix(stats::rnorm(tr$K_npo_2d * tr$J, 0.0, jitter_sd),
                                                nrow = tr$K_npo_2d, ncol = tr$J)
    }
    out[[ch]] <- init_c
  }
  out
}

# Fast capped C++ cppo_fit_cpp() warm-start projected into whitened Stan coords.
bcppo_fast_cppo_warmstart <- function(
  des,
  resp,
  knot_spec,
  It_a,
  M_a,
  It_b,
  non_po_sp,
  penalty_ratio,
  tr,
  sd_data,
  base
) {
  X_lp <- des$X_lp
  Z <- des$Z
  J <- tr$J
  P_lp <- tr$P_lp
  P <- tr$P

  # Build exact C++ penalty lists (same logic as cppo())
  S_list <- list()
  S_starts <- integer(0L)
  S_dims <- integer(0L)
  S_ranks <- integer(0L)
  sp_init <- numeric(0L)
  sp_is_fixed <- logical(0L)

  for (sm in des$main_smooths) {
    m <- length(S_list) + 1L
    S_mat <- sm$spec$S
    storage.mode(S_mat) <- "double"
    S_list[[m]] <- S_mat
    S_starts <- c(S_starts, as.integer(sm$col_start - 1L))
    S_dims <- c(S_dims, as.integer(sm$n_cols))
    S_ranks <- c(S_ranks, as.integer(sm$spec$rank_S))
    if (!is.null(sm$sp) && !is.na(sm$sp)) {
      sp_init <- c(sp_init, as.numeric(sm$sp))
      sp_is_fixed <- c(sp_is_fixed, TRUE)
    } else {
      sp_init <- c(sp_init, 1.0)
      sp_is_fixed <- c(sp_is_fixed, FALSE)
    }
  }

  for (rs in des$re_specs) {
    m <- length(S_list) + 1L
    G <- as.integer(rs$n_levels)
    S_re <- diag(G)
    storage.mode(S_re) <- "double"
    S_list[[m]] <- S_re
    S_starts <- c(S_starts, as.integer(rs$col_start - 1L))
    S_dims <- c(S_dims, G)
    S_ranks <- c(S_ranks, G)
    if (!is.null(rs$sp) && !is.na(rs$sp)) {
      sp_init <- c(sp_init, as.numeric(rs$sp))
      sp_is_fixed <- c(sp_is_fixed, TRUE)
    } else {
      sp_init <- c(sp_init, 1.0)
      sp_is_fixed <- c(sp_is_fixed, FALSE)
    }
  }

  resolved_npo_sp <- cppo_resolve_nonpo_sp(des$Z_blocks, non_po_sp)
  for (b in seq_along(des$Z_blocks)) {
    blk <- des$Z_blocks[[b]]
    blk_start <- as.integer(P_lp + J + (blk$z_start - 1L) * J)
    blk_dim <- as.integer(blk$n_cols * J)
    sp_b <- resolved_npo_sp[[b]]
    if (blk$type == "parametric") {
      pen <- cppo_nonpo_penalty(J = J, penalty_ratio = penalty_ratio, n_cols = blk$n_cols)
      S_mat <- pen$S
      storage.mode(S_mat) <- "double"
      m <- length(S_list) + 1L
      S_list[[m]] <- S_mat
      S_starts <- c(S_starts, blk_start)
      S_dims <- c(S_dims, blk_dim)
      S_ranks <- c(S_ranks, as.integer(pen$rank))
      if (!is.na(sp_b[1L])) {
        sp_init <- c(sp_init, as.numeric(sp_b[1L]))
        sp_is_fixed <- c(sp_is_fixed, TRUE)
      } else {
        sp_init <- c(sp_init, 1.0)
        sp_is_fixed <- c(sp_is_fixed, FALSE)
      }
    } else {
      pens <- cppo_nonpo_smooth_penalties(J = J, S_x = blk$spec$S, penalty_ratio = penalty_ratio)
      for (k_dir in 1L:2L) {
        S_mat <- pens$S_list[[k_dir]]
        storage.mode(S_mat) <- "double"
        m <- length(S_list) + 1L
        S_list[[m]] <- S_mat
        S_starts <- c(S_starts, blk_start)
        S_dims <- c(S_dims, blk_dim)
        S_ranks <- c(S_ranks, as.integer(pens$ranks[[k_dir]]))
        if (!is.na(sp_b[k_dir])) {
          sp_init <- c(sp_init, as.numeric(sp_b[k_dir]))
          sp_is_fixed <- c(sp_is_fixed, TRUE)
        } else {
          sp_init <- c(sp_init, 1.0)
          sp_is_fixed <- c(sp_is_fixed, FALSE)
        }
      }
    }
  }

  theta_init <- numeric(P)
  theta_init[1L] <- base$beta0_c
  theta_init[(P_lp + 1L):(P_lp + J)] <- log(6.0 / J)

  fit_cpp <- cppo_fit_cpp(
    theta_init = theta_init,
    X_lp = X_lp,
    Z = Z,
    It_a = It_a,
    M_a = M_a,
    It_b = It_b,
    obs_type = as.integer(resp$obs_type),
    weights = as.numeric(des$weights),
    S_list = S_list,
    S_starts = as.integer(S_starts),
    S_dims = as.integer(S_dims),
    S_ranks = as.integer(S_ranks),
    sp_init = as.numeric(sp_init),
    sp_is_fixed = as.logical(sp_is_fixed),
    sp_min = 1e-4,
    sp_max = 1e6,
    max_iter = 50L,
    tol = 1e-5,
    max_reml_iter = 15L,
    reml_tol = 1e-4,
    n_threads = 1L
  )

  th <- as.numeric(fit_cpp$theta)
  lam <- as.numeric(fit_cpp$lambdas)
  if (length(th) != P || any(!is.finite(th))) {
    return(NULL)
  }

  clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)

  # Map lambdas -> tau in [0.1, 1.5]
  tau_all <- clamp(1.0 / sqrt(pmax(lam, 1e-4)), 0.1, 1.5)
  sp_pos <- 0L

  # Linear predictor (parametric + smooth nullspaces)
  beta0_hat <- th[1L]
  beta_lin_hat <- numeric(tr$P_lin)
  if (tr$P_cov > 0L) {
    beta_lin_hat[seq_len(tr$P_cov)] <- th[2L:tr$P_param]
  }

  # 1D smooths
  tau_sm_free <- base$tau_sm_free
  z_sm <- numeric(tr$P_sm_pen)
  for (m in seq_along(tr$sm_transforms)) {
    sp_pos <- sp_pos + 1L
    smt <- tr$sm_transforms[[m]]
    bs_hat <- th[smt$col_start:smt$col_end]
    tau_m <- if (smt$is_fixed) smt$tau_fixed else tau_all[sp_pos]
    if (!smt$is_fixed) tau_sm_free[smt$free_idx] <- tau_m
    if (length(smt$null_lin_idx) > 0L) {
      beta_lin_hat[smt$null_lin_idx] <- as.numeric(smt$sd_null * crossprod(smt$U_null, bs_hat))
    }
    if (length(smt$pen_z_idx) > 0L) {
      z_m <- as.numeric(sqrt(smt$ev_pos) * crossprod(smt$U_pos, bs_hat)) / tau_m
      z_sm[smt$pen_z_idx] <- clamp(z_m, -2.0, 2.0)
    }
  }

  if (tr$P_lin > 0L) {
    beta0_c_hat <- beta0_hat + sum(tr$x_lin_bar * beta_lin_hat)
    theta_lin_hat <- if (tr$use_qr == 1L) as.numeric(tr$R_ast %*% beta_lin_hat) else beta_lin_hat
  } else {
    beta0_c_hat <- beta0_hat
    theta_lin_hat <- numeric(0L)
  }

  # Baseline eta (centered eta_c = eta + D_p' * z_p_bar + D_2d_star' * z_2d_star_bar)
  eta_hat <- th[(P_lp + 1L):(P_lp + J)]
  eta_c_hat <- eta_hat

  # Random intercepts
  tau_re_free <- base$tau_re_free
  z_re <- numeric(tr$P_re_tot)
  for (r in seq_along(tr$re_transforms)) {
    sp_pos <- sp_pos + 1L
    rt <- tr$re_transforms[[r]]
    u_hat <- th[rt$col_start:rt$col_end]
    tau_r <- if (rt$is_fixed) rt$tau_fixed else tau_all[sp_pos]
    if (!rt$is_fixed) tau_re_free[rt$free_idx] <- tau_r
    z_re[rt$z_idx] <- clamp(u_hat / tau_r, -2.0, 2.0)
  }

  # Non-PO blocks (in Z_blocks order to stay aligned with sp_pos)
  tau_npo_p_free <- base$tau_npo_p_free
  z_npo_p <- matrix(0.0, nrow = tr$K_npo_p, ncol = J)
  tau_npo_2d_y_free <- base$tau_npo_2d_y_free
  tau_npo_2d_x_free <- base$tau_npo_2d_x_free
  z_npo_2d <- matrix(0.0, nrow = tr$K_npo_2d, ncol = J)

  if (tr$K_npo > 0L) {
    D_full <- matrix(th[(P_lp + J + 1L):P], nrow = tr$K_npo, ncol = J, byrow = TRUE)
    p_ctr <- 0L
    d2_ctr <- 0L
    for (b in seq_along(des$Z_blocks)) {
      blk <- des$Z_blocks[[b]]
      if (blk$type == "parametric") {
        sp_pos <- sp_pos + 1L
        p_ctr <- p_ctr + 1L
        pt <- tr$npo_p_transforms[[p_ctr]]
        tau_b <- if (pt$is_fixed) pt$tau_fixed else tau_all[sp_pos]
        if (!pt$is_fixed) tau_npo_p_free[pt$free_idx] <- tau_b
        D_b <- D_full[pt$z_cols, , drop = FALSE]
        eta_c_hat <- eta_c_hat + as.numeric(crossprod(D_b, tr$z_p_bar[pt$p_rows]))
        # D_b = tau_b * z_b %*% L_y_inv_T => z_b = (D_b %*% U_y * sqrt_ev_y) / tau_b
        z_b <- sweep(D_b %*% tr$U_y, 2L, tr$sqrt_ev_y, "*") / tau_b
        z_npo_p[pt$p_rows, ] <- clamp(z_b, -2.0, 2.0)
      } else {
        sp_pos <- sp_pos + 2L
        d2_ctr <- d2_ctr + 1L
        dt <- tr$npo_2d_transforms[[d2_ctr]]
        ty_b <- if (dt$y_is_fixed) dt$tau_y_fixed else tau_all[sp_pos - 1L]
        tx_b <- if (dt$x_is_fixed) dt$tau_x_fixed else tau_all[sp_pos]
        if (!dt$y_is_fixed) tau_npo_2d_y_free[dt$y_free_idx] <- ty_b
        if (!dt$x_is_fixed) tau_npo_2d_x_free[dt$x_free_idx] <- tx_b
        D_b <- D_full[dt$z_cols, , drop = FALSE]
        D_b_star <- crossprod(dt$U_x, D_b)
        eta_c_hat <- eta_c_hat + as.numeric(crossprod(D_b_star, tr$z_2d_star_bar[dt$d2_rows]))
        sd_mat <- matrix(0.0, nrow = dt$n_cols, ncol = J)
        for (k in seq_len(dt$n_cols)) {
          if (dt$sqrt_ev_x[k] == 0.0) {
            sd_mat[k, ] <- ty_b / tr$sqrt_ev_y
          } else {
            sd_mat[k, ] <- (ty_b * tx_b) / sqrt((tx_b * tr$sqrt_ev_y)^2 + (ty_b * dt$sqrt_ev_x[k])^2)
          }
        }
        z_b <- (D_b_star %*% tr$U_y) / sd_mat
        z_npo_2d[dt$d2_rows, ] <- clamp(z_b, -2.0, 2.0)
      }
    }
  }
  eta_raw_hat <- clamp((eta_c_hat - tr$eta_mean) / tr$eta_sd, -2.5, 2.5)

  out <- list(
    beta0_c = clamp(beta0_c_hat, -15.0, 15.0),
    theta_lin = clamp(theta_lin_hat, -15.0, 15.0),
    eta_raw = eta_raw_hat,
    tau_sm_free = tau_sm_free,
    z_sm = z_sm,
    tau_re_free = tau_re_free,
    z_re = z_re,
    tau_npo_p_free = tau_npo_p_free,
    z_npo_p = z_npo_p,
    tau_npo_2d_y_free = tau_npo_2d_y_free,
    tau_npo_2d_x_free = tau_npo_2d_x_free,
    z_npo_2d = z_npo_2d
  )

  # Final finiteness guard
  for (el in out) {
    if (length(el) > 0L && any(!is.finite(el))) {
      return(NULL)
    }
  }
  out
}

# Helper to pull named parameter columns from a 2D (S x raw_P) draws matrix
bcppo_extract_cols <- function(raw_mat, raw_names, target_names) {
  if (length(target_names) == 0L) {
    return(matrix(0.0, nrow = nrow(raw_mat), ncol = 0L))
  }
  idx <- match(target_names, raw_names)
  if (anyNA(idx)) {
    miss <- target_names[is.na(idx)]
    rlang::abort(paste0(
      "Missing expected Stan parameter(s) in draws: ",
      paste(miss[seq_len(min(5L, length(miss)))], collapse = ", "), "."
    ))
  }
  raw_mat[, idx, drop = FALSE]
}

# Vectorized back-transform of Stan's 3D [iter, chain, raw_var] draws array into
# original cppo() parameter space theta (length P) and smoothing/RE scales tau / lambda.
bcppo_reconstruct_draws <- function(raw_draws_array, prep) {
  dm <- dim(raw_draws_array)
  if (length(dm) != 3L) {
    rlang::abort("`raw_draws_array` must be a 3D numeric array [iter, chain, var].")
  }
  n_iter <- dm[1L]
  n_chains <- dm[2L]
  S <- as.integer(n_iter * n_chains)
  raw_names <- dimnames(raw_draws_array)[[3L]]

  # Flatten [iter, chain, var] -> [S, var] (iter fast, chain slow)
  raw_mat <- matrix(raw_draws_array, nrow = S, ncol = dm[3L])
  tr <- prep$transforms
  P <- tr$P
  P_lp <- tr$P_lp
  J <- tr$J

  draws_theta <- matrix(0.0, nrow = S, ncol = P)
  colnames(draws_theta) <- tr$theta_names

  # 1. Intercept and linear block [X_cov, X_sm_null]
  beta0_c <- as.numeric(bcppo_extract_cols(raw_mat, raw_names, "beta0_c"))
  if (tr$P_lin > 0L) {
    theta_lin_names <- paste0("theta_lin[", seq_len(tr$P_lin), "]")
    theta_lin <- bcppo_extract_cols(raw_mat, raw_names, theta_lin_names)
    beta_lin <- if (tr$use_qr == 1L) theta_lin %*% t(tr$R_ast_inv) else theta_lin
    draws_theta[, 1L] <- beta0_c - as.numeric(beta_lin %*% tr$x_lin_bar)
    if (tr$P_cov > 0L) {
      draws_theta[, 2L:tr$P_param] <- beta_lin[, seq_len(tr$P_cov), drop = FALSE]
    }
  } else {
    beta_lin <- matrix(0.0, nrow = S, ncol = 0L)
    draws_theta[, 1L] <- beta0_c
  }

  # 2. 1D main smooths
  M_sm <- length(tr$sm_transforms)
  tau_sm_mat <- matrix(0.0, nrow = S, ncol = M_sm)
  if (M_sm > 0L) {
    z_sm_all <- if (tr$P_sm_pen > 0L) {
      bcppo_extract_cols(raw_mat, raw_names, paste0("z_sm[", seq_len(tr$P_sm_pen), "]"))
    } else {
      matrix(0.0, nrow = S, ncol = 0L)
    }
    for (m in seq_len(M_sm)) {
      smt <- tr$sm_transforms[[m]]
      tau_m <- if (smt$is_fixed) {
        rep(smt$tau_fixed, S)
      } else {
        as.numeric(bcppo_extract_cols(raw_mat, raw_names, paste0("tau_sm_free[", smt$free_idx, "]")))
      }
      tau_sm_mat[, m] <- tau_m

      bs_mat <- matrix(0.0, nrow = S, ncol = smt$n_cols)
      if (length(smt$null_lin_idx) > 0L) {
        bs_mat <- bs_mat + beta_lin[, smt$null_lin_idx, drop = FALSE] %*% t(smt$L_null)
      }
      if (length(smt$pen_z_idx) > 0L) {
        z_m <- z_sm_all[, smt$pen_z_idx, drop = FALSE]
        bs_mat <- bs_mat + (z_m * tau_m) %*% t(smt$L_pen)
      }
      draws_theta[, smt$col_start:smt$col_end] <- bs_mat
    }
  }

  # 3. Random intercepts
  M_re <- length(tr$re_transforms)
  tau_re_mat <- matrix(0.0, nrow = S, ncol = M_re)
  if (M_re > 0L) {
    z_re_all <- bcppo_extract_cols(raw_mat, raw_names, paste0("z_re[", seq_len(tr$P_re_tot), "]"))
    for (r in seq_len(M_re)) {
      rt <- tr$re_transforms[[r]]
      tau_r <- if (rt$is_fixed) {
        rep(rt$tau_fixed, S)
      } else {
        as.numeric(bcppo_extract_cols(raw_mat, raw_names, paste0("tau_re_free[", rt$free_idx, "]")))
      }
      tau_re_mat[, r] <- tau_r
      u_r <- z_re_all[, rt$z_idx, drop = FALSE] * tau_r
      draws_theta[, rt$col_start:rt$col_end] <- u_r
    }
  }

  # 4. Centered baseline I-spline log-slopes eta_c; uncentered eta is recovered
  #    by subtracting D_p' * z_p_bar and D_2d_star' * z_2d_star_bar below.
  eta_raw <- bcppo_extract_cols(raw_mat, raw_names, paste0("eta_raw[", seq_len(J), "]"))
  eta_draws <- sweep(
    sweep(eta_raw, 2L, tr$eta_sd, "*"),
    2L, tr$eta_mean, "+"
  )

  # 5a. Parametric non-PO deviations
  M_npo_p <- length(tr$npo_p_transforms)
  tau_npo_p_mat <- matrix(0.0, nrow = S, ncol = M_npo_p)
  if (M_npo_p > 0L) {
    for (b in seq_len(M_npo_p)) {
      pt <- tr$npo_p_transforms[[b]]
      tau_b <- if (pt$is_fixed) {
        rep(pt$tau_fixed, S)
      } else {
        as.numeric(bcppo_extract_cols(raw_mat, raw_names, paste0("tau_npo_p_free[", pt$free_idx, "]")))
      }
      tau_npo_p_mat[, b] <- tau_b

      for (idx_local in seq_len(pt$n_cols)) {
        k_p <- pt$p_rows[idx_local]
        k_z <- pt$z_cols[idx_local]
        z_nms <- paste0("z_npo_p[", k_p, ",", seq_len(J), "]")
        z_k <- bcppo_extract_cols(raw_mat, raw_names, z_nms)
        # D_p[k, ] = tau_b * z_k %*% L_y_inv_T
        d_k <- (z_k * tau_b) %*% tr$L_y_inv_T
        th_cols <- P_lp + J + (k_z - 1L) * J + seq_len(J)
        draws_theta[, th_cols] <- d_k
        if (tr$z_p_bar[k_p] != 0.0) {
          eta_draws <- eta_draws - tr$z_p_bar[k_p] * d_k
        }
      }
    }
  }

  # 5b. 2D tensor-product non-PO smooths
  M_npo_2d <- length(tr$npo_2d_transforms)
  tau_npo_2d_y_mat <- matrix(0.0, nrow = S, ncol = M_npo_2d)
  tau_npo_2d_x_mat <- matrix(0.0, nrow = S, ncol = M_npo_2d)
  if (M_npo_2d > 0L) {
    for (b in seq_len(M_npo_2d)) {
      dt <- tr$npo_2d_transforms[[b]]
      ty <- if (dt$y_is_fixed) {
        rep(dt$tau_y_fixed, S)
      } else {
        as.numeric(bcppo_extract_cols(raw_mat, raw_names, paste0("tau_npo_2d_y_free[", dt$y_free_idx, "]")))
      }
      tx <- if (dt$x_is_fixed) {
        rep(dt$tau_x_fixed, S)
      } else {
        as.numeric(bcppo_extract_cols(raw_mat, raw_names, paste0("tau_npo_2d_x_free[", dt$x_free_idx, "]")))
      }
      tau_npo_2d_y_mat[, b] <- ty
      tau_npo_2d_x_mat[, b] <- tx

      K_b <- dt$n_cols
      # Compute D_star[s, k, j] = sum_l (sd_2d[s, k, l] * z[s, k, l]) * U_y_T[l, j]
      # Stored as array [S, K_b, J]
      D_star <- array(0.0, dim = c(S, K_b, J))
      for (k_loc in seq_len(K_b)) {
        k_row <- dt$d2_rows[k_loc]
        z_nms <- paste0("z_npo_2d[", k_row, ",", seq_len(J), "]")
        z_k <- bcppo_extract_cols(raw_mat, raw_names, z_nms)
        if (dt$sqrt_ev_x[k_loc] == 0.0) {
          # sd[s, j] = ty[s] / sqrt_ev_y[j]
          scaled_z <- sweep(z_k * ty, 2L, tr$sqrt_ev_y, "/")
        } else {
          # sd[s, j] = (ty[s] * tx[s]) / sqrt((tx[s] * sqrt_ev_y[j])^2 + (ty[s] * sqrt_ev_x[k])^2)
          ty_tx <- ty * tx
          a2 <- (ty * dt$sqrt_ev_x[k_loc])^2
          denom <- sqrt(outer(tx^2, tr$sqrt_ev_y^2, "*") + a2)
          scaled_z <- z_k * (ty_tx / denom)
        }
        D_star_k <- scaled_z %*% tr$U_y_T
        D_star[, k_loc, ] <- D_star_k
        if (tr$z_2d_star_bar[k_row] != 0.0) {
          eta_draws <- eta_draws - tr$z_2d_star_bar[k_row] * D_star_k
        }
      }

      # Rotate back to original B-spline basis: D_b[s, , ] = U_x %*% D_star[s, , ]
      # Vectorized across all S draws per outcome basis j:
      # D_b[, , j] = D_star[, , j] %*% t(U_x)
      U_x_T <- t(dt$U_x)
      for (j in seq_len(J)) {
        D_j <- D_star[, , j, drop = FALSE]
        dim(D_j) <- c(S, K_b)
        D_orig_j <- D_j %*% U_x_T
        th_cols_j <- P_lp + J + (dt$z_cols - 1L) * J + j
        draws_theta[, th_cols_j] <- D_orig_j
      }
    }
  }

  draws_theta[, (P_lp + 1L):(P_lp + J)] <- eta_draws

  # 6. Assemble draws_tau and draws_lambda in exact cppo() sp_names order
  M_sp <- length(tr$sp_order)
  draws_tau <- matrix(0.0, nrow = S, ncol = M_sp)
  colnames(draws_tau) <- tr$sp_names
  for (m in seq_len(M_sp)) {
    entry <- tr$sp_order[[m]]
    draws_tau[, m] <- switch(
      entry$kind,
      sm = tau_sm_mat[, entry$block],
      re = tau_re_mat[, entry$block],
      npo_p = tau_npo_p_mat[, entry$block],
      npo_2d_y = tau_npo_2d_y_mat[, entry$block],
      npo_2d_x = tau_npo_2d_x_mat[, entry$block]
    )
  }
  draws_lambda <- 1.0 / pmax(draws_tau^2, .Machine$double.eps)
  colnames(draws_lambda) <- tr$sp_names

  # 7. Reshape to 3D [iter, chain, var] arrays
  draws_theta_array <- array(
    draws_theta,
    dim = c(n_iter, n_chains, P),
    dimnames = list(iteration = NULL, chain = NULL, variable = tr$theta_names)
  )
  draws_tau_array <- array(
    draws_tau,
    dim = c(n_iter, n_chains, M_sp),
    dimnames = list(iteration = NULL, chain = NULL, variable = tr$sp_names)
  )

  list(
    draws_theta = draws_theta,
    draws_theta_array = draws_theta_array,
    draws_tau = draws_tau,
    draws_tau_array = draws_tau_array,
    draws_lambda = draws_lambda
  )
}
