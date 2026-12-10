# Resolve smoothing parameter specifications for all `non_po` blocks.
cppo_resolve_nonpo_sp <- function(Z_blocks, non_po_sp) {
  n_blk <- length(Z_blocks)
  if (n_blk == 0L) {
    if (!is.null(non_po_sp)) {
      rlang::warn("`non_po_sp` is ignored because `non_po` is `NULL` or empty.")
    }
    return(list())
  }

  resolved <- lapply(Z_blocks, function(blk) {
    if (blk$type == "parametric") {
      NA_real_
    } else {
      if (is.null(blk$sp)) {
        c(NA_real_, NA_real_)
      } else if (length(blk$sp) == 1L) {
        c(blk$sp, blk$sp)
      } else {
        blk$sp
      }
    }
  })

  if (is.null(non_po_sp)) {
    return(resolved)
  }

  if (is.logical(non_po_sp) && all(is.na(non_po_sp))) {
    non_po_sp <- as.numeric(non_po_sp)
  }
  if (!is.numeric(non_po_sp) || length(non_po_sp) == 0L) {
    rlang::abort("`non_po_sp` must be `NULL` or a numeric scalar/vector.")
  }
  bad <- !is.na(non_po_sp) & (!is.finite(non_po_sp) | non_po_sp <= 0)
  if (any(bad)) {
    rlang::abort("Non-missing values in `non_po_sp` must be finite and > 0.")
  }
  non_po_sp <- as.numeric(non_po_sp)
  nms <- names(non_po_sp)

  if (length(non_po_sp) == 1L && (is.null(nms) || !nzchar(nms[1L]))) {
    val <- non_po_sp[1L]
    for (b in seq_len(n_blk)) {
      miss <- is.na(resolved[[b]])
      resolved[[b]][miss] <- val
    }
    return(resolved)
  }

  if (!is.null(nms)) {
    if (any(!nzchar(nms))) {
      rlang::abort("Named `non_po_sp` vector must name all elements.")
    }
    block_labels <- vapply(Z_blocks, function(b) b$label, character(1L))
    valid_names <- character(0L)
    for (b in seq_len(n_blk)) {
      lbl <- Z_blocks[[b]]$label
      valid_names <- c(valid_names, lbl, paste0("npo:", lbl))
      if (Z_blocks[[b]]$type == "smooth") {
        valid_names <- c(
          valid_names,
          paste0(lbl, ":y"), paste0(lbl, ":x"),
          paste0("npo:", lbl, ":y"), paste0("npo:", lbl, ":x")
        )
      }
    }
    unknown <- setdiff(nms, valid_names)
    if (length(unknown) > 0L) {
      rlang::abort(paste0(
        "Unknown term(s) in `non_po_sp`: ",
        paste(paste0("`", unknown, "`"), collapse = ", "),
        ". Valid `non_po` terms: ",
        paste(paste0("`", block_labels, "`"), collapse = ", "), "."
      ))
    }

    for (b in seq_len(n_blk)) {
      lbl <- Z_blocks[[b]]$label
      if (Z_blocks[[b]]$type == "parametric") {
        for (cand in c(lbl, paste0("npo:", lbl))) {
          if (cand %in% nms) {
            resolved[[b]] <- non_po_sp[[cand]]
          }
        }
      } else {
        for (cand in c(lbl, paste0("npo:", lbl))) {
          if (cand %in% nms) {
            resolved[[b]] <- rep(non_po_sp[[cand]], 2L)
          }
        }
        for (cand in c(paste0(lbl, ":y"), paste0("npo:", lbl, ":y"))) {
          if (cand %in% nms) {
            resolved[[b]][1L] <- non_po_sp[[cand]]
          }
        }
        for (cand in c(paste0(lbl, ":x"), paste0("npo:", lbl, ":x"))) {
          if (cand %in% nms) {
            resolved[[b]][2L] <- non_po_sp[[cand]]
          }
        }
      }
    }
    return(resolved)
  }

  n_pen_total <- sum(vapply(Z_blocks, function(b) {
    if (b$type == "parametric") 1L else 2L
  }, integer(1L)))

  if (length(non_po_sp) == n_blk) {
    for (b in seq_len(n_blk)) {
      if (Z_blocks[[b]]$type == "parametric") {
        resolved[[b]] <- non_po_sp[b]
      } else {
        resolved[[b]] <- rep(non_po_sp[b], 2L)
      }
    }
    return(resolved)
  }

  if (length(non_po_sp) == n_pen_total) {
    idx <- 1L
    for (b in seq_len(n_blk)) {
      if (Z_blocks[[b]]$type == "parametric") {
        resolved[[b]] <- non_po_sp[idx]
        idx <- idx + 1L
      } else {
        resolved[[b]] <- non_po_sp[c(idx, idx + 1L)]
        idx <- idx + 2L
      }
    }
    return(resolved)
  }

  rlang::abort(paste0(
    "Unnamed `non_po_sp` has length ", length(non_po_sp),
    ", expected 1, ", n_blk, " (number of `non_po` terms), or ",
    n_pen_total, " (number of `non_po` penalties). ",
    "Consider using a named numeric vector."
  ))
}

#' Fit a Continuous Partial Proportional Odds (CPPO) Model
#'
#' Fits a continuous partial proportional odds (CPPO) semiparametric CDF model
#' using monotone cubic I-splines, exact censoring/windowing likelihoods,
#' Laplace-REML smoothing parameter selection, and Wood (2016) unconditional
#' variance estimation.
#'
#' The conditional cumulative distribution function is modeled as
#' \deqn{F(y \mid x, z) = P(Y \le y \mid x, z) = \operatorname{expit}\!\left(
#'   x_{\mathrm{lp}}^\top \beta + \sum_{j=1}^J w_j(z)\,\tilde{I}_j(y)
#' \right),}
#' where \eqn{w_j(z) = \exp(\eta_j + \sum_k Z_{ik} d_{k,j}) > 0} guarantees
#' strict monotonicity of the conditional CDF for all covariate values and all
#' parameter vectors \eqn{\theta}.
#'
#' @param formula A two-sided model formula (e.g., `y ~ trt + x0`,
#'   `y ~ trt + s(age, k = 8)`, or `y ~ trt + x0 + (1 | site)`). Bare
#'   `s(var, k = 8L, sp = NULL)` smooth calls and Gaussian random intercepts
#'   `(1 | g)` (including nested `(1 | a/b)`) or `re(g, sp = NULL)` are parsed
#'   directly from the formula AST without exporting `s()` or `re()`. The
#'   response may be numeric, [cens_y()], `survival::Surv`, or `rms::Ocens`.
#' @param data Optional data frame containing variables referenced in `formula`,
#'   `non_po`, `weights`, and `subset`.
#' @param non_po Optional one-sided formula specifying covariates whose effects
#'   may depart from proportional odds (e.g., `~ trt` or `~ trt + s(x0, k = 6)`).
#'   When `NULL`, a strict proportional odds model is fit.
#' @param cutoff Optional numeric scalar outcome threshold. When supplied, an
#'   interior spline knot is pinned at `cutoff`, the spline anchor is centered
#'   at `cutoff`, and `predict(fit)` defaults to evaluating `F(cutoff | x, z)`.
#' @param window Optional length-2 numeric vector `c(L, U)` with `L < U`.
#'   Applies exact tail-censoring outside `[L, U]` and places boundary knots at
#'   `L` and `U` so tail deviations cannot leak into the targeted window.
#' @param df Positive integer target degrees of freedom for the baseline
#'   monotone cubic I-spline basis. Defaults to `8L`.
#' @param knots Optional numeric vector of explicit interior knots.
#' @param non_po_sp Optional smoothing parameter specification for `non_po`
#'   terms: `NULL` (default) estimates all smoothing parameters via
#'   Laplace-REML; a positive scalar fixes a shared smoothing parameter across
#'   `non_po` terms; or a named/positional numeric vector specifies per-term
#'   values (with `NA` indicating REML estimation).
#' @param sp_max Positive numeric upper bound on smoothing parameters (may be
#'   `Inf`, the default).
#' @param weights Optional non-negative observation weights (evaluated in
#'   `data`).
#' @param subset Optional subsetting expression (evaluated in `data`).
#' @param na.action Function handling missing values. Defaults to
#'   `stats::na.omit`.
#' @param control A [cppo_control()] list.
#'
#' @return An S3 object of class `"cppo"` supporting `coef()`, `vcov()`,
#'   `predict()`, `summary()`, `logLik()`, `nobs()`, `df.residual()`,
#'   `formula()`, `terms()`, `model.frame()`, `fitted()`, [cppo_ranef()], and
#'   native `insight` / `marginaleffects` integration.
#' @export
cppo <- function(
  formula,
  data = NULL,
  non_po = NULL,
  cutoff = NULL,
  window = NULL,
  df = 8L,
  knots = NULL,
  non_po_sp = NULL,
  sp_max = Inf,
  weights = NULL,
  subset = NULL,
  na.action = stats::na.omit,
  control = cppo_control()
) {
  cl <- match.call()

  if (is.list(control) && !inherits(control, "cppo_control")) {
    control <- do.call(cppo_control, control)
  }
  if (!inherits(control, "cppo_control")) {
    rlang::abort("`control` must be created by `cppo_control()`.")
  }

  if (!is.null(cutoff)) {
    if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff)) {
      rlang::abort("`cutoff` must be `NULL` or a single finite numeric value.")
    }
    cutoff <- as.numeric(cutoff)
  }
  if (!is.null(window)) {
    if (!is.numeric(window) || length(window) != 2L ||
        any(!is.finite(window)) || window[1L] >= window[2L]) {
      rlang::abort("`window` must be `NULL` or a length-2 finite numeric vector `c(L, U)` with `L < U`.")
    }
    window <- as.numeric(window)
  }
  if (!is.numeric(df) || length(df) != 1L || !is.finite(df) ||
      df < 3 || df != floor(df)) {
    rlang::abort("`df` must be a single integer >= 3.")
  }
  df <- as.integer(df)
  if (!is.null(knots)) {
    if (!is.numeric(knots) || any(!is.finite(knots))) {
      rlang::abort("`knots` must be `NULL` or a finite numeric vector.")
    }
    knots <- sort(unique(as.numeric(knots)))
  }
  if (!is.numeric(sp_max) || length(sp_max) != 1L || is.na(sp_max) ||
      sp_max <= 0 || sp_max < control$sp_min) {
    rlang::abort("`sp_max` must be a positive number >= `control$sp_min` (or `Inf`).")
  }
  sp_max <- as.numeric(sp_max)

  mf_call <- match.call(expand.dots = FALSE)
  m_idx <- match(c("data", "subset", "weights", "na.action"), names(mf_call), 0L)
  mf_call <- mf_call[c(1L, m_idx)]
  if (!("na.action" %in% names(mf_call))) {
    mf_call$na.action <- na.action
  }

  des <- cppo_build_design(
    formula = formula,
    data = data,
    non_po = non_po,
    mf_call = mf_call,
    parent_env = parent.frame(),
    na.action = na.action
  )

  rep_idx <- des$rep_idx
  n_rep <- sum(rep_idx)

  # Parse response and apply optional window clamping
  resp <- cppo_parse_response(des$y_raw, window = window)
  if (all(resp$obs_type[rep_idx] == 4L)) {
    rlang::abort(
      "All positive-weight observations are uninformative after censoring/window clamping."
    )
  }

  # Build knot spec on represented (positive-weight) rows for exact 0-weight invariance
  knot_spec <- cppo_make_knots(
    y_lo = resp$a[rep_idx],
    y_hi = resp$b[rep_idx],
    obs_type = resp$obs_type[rep_idx],
    df = df,
    cutoff = cutoff,
    window = window,
    knots = knots
  )

  a_safe <- ifelse(is.finite(resp$a), resp$a, knot_spec$anchor)
  b_safe <- ifelse(is.finite(resp$b), resp$b, knot_spec$anchor)

  eval_a <- cppo_eval_ispline(a_safe, knot_spec)
  eval_b <- cppo_eval_ispline(b_safe, knot_spec)

  It_a <- eval_a$It
  M_a <- eval_a$M
  It_b <- eval_b$It
  storage.mode(It_a) <- "double"
  storage.mode(M_a) <- "double"
  storage.mode(It_b) <- "double"

  X_lp <- des$X_lp
  Z <- des$Z
  n_rows <- nrow(X_lp)
  P_lp <- ncol(X_lp)
  P_re <- sum(vapply(des$re_specs, function(r) r$n_levels, integer(1L)))
  P_sm <- sum(vapply(des$main_smooths, function(s) s$n_cols, integer(1L)))
  P_param <- as.integer(P_lp - P_sm - P_re)
  J <- as.integer(knot_spec$J)
  K_npo <- ncol(Z)
  P <- as.integer(P_lp + J + K_npo * J)

  if (P > 250L) {
    rlang::inform(paste0(
      "Model has P = ", P,
      " parameters; the dense Laplace-REML solver scales as O(P^3) and may be slow for very large P."
    ))
  }

  # Assemble penalties (0-based C++ indices)
  S_list <- list()
  S_starts <- integer(0L)
  S_dims <- integer(0L)
  S_ranks <- integer(0L)
  sp_init <- numeric(0L)
  sp_is_fixed <- logical(0L)
  sp_names <- character(0L)

  # (A) Main 1D smooth terms in X_lp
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
    sp_names <- c(sp_names, sm$label)
  }

  # (B) Gaussian random-intercept terms `(1 | g)` / `re(g)` in X_lp (S_re = I_G)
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
    sp_names <- c(sp_names, paste0("re:", rs$label))
  }

  # (C) Non-PO terms in Z (parametric + 2D tensor-product smooths)
  resolved_npo_sp <- cppo_resolve_nonpo_sp(des$Z_blocks, non_po_sp)
  for (b in seq_along(des$Z_blocks)) {
    blk <- des$Z_blocks[[b]]
    blk_start <- as.integer(P_lp + J + (blk$z_start - 1L) * J)
    blk_dim <- as.integer(blk$n_cols * J)
    sp_b <- resolved_npo_sp[[b]]

    if (blk$type == "parametric") {
      pen <- cppo_nonpo_penalty(
        J = J,
        penalty_ratio = control$penalty_ratio,
        n_cols = blk$n_cols
      )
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
      sp_names <- c(sp_names, paste0("npo:", blk$label))
    } else {
      pens <- cppo_nonpo_smooth_penalties(
        J = J,
        S_x = blk$spec$S,
        penalty_ratio = control$penalty_ratio
      )
      S_y_mat <- pens$S_list$S_y
      storage.mode(S_y_mat) <- "double"
      m1 <- length(S_list) + 1L
      S_list[[m1]] <- S_y_mat
      S_starts <- c(S_starts, blk_start)
      S_dims <- c(S_dims, blk_dim)
      S_ranks <- c(S_ranks, as.integer(pens$ranks[["S_y"]]))
      if (!is.na(sp_b[1L])) {
        sp_init <- c(sp_init, as.numeric(sp_b[1L]))
        sp_is_fixed <- c(sp_is_fixed, TRUE)
      } else {
        sp_init <- c(sp_init, 1.0)
        sp_is_fixed <- c(sp_is_fixed, FALSE)
      }
      sp_names <- c(sp_names, paste0("npo:", blk$label, ":y"))

      S_x_mat <- pens$S_list$S_x
      storage.mode(S_x_mat) <- "double"
      m2 <- length(S_list) + 1L
      S_list[[m2]] <- S_x_mat
      S_starts <- c(S_starts, blk_start)
      S_dims <- c(S_dims, blk_dim)
      S_ranks <- c(S_ranks, as.integer(pens$ranks[["S_x"]]))
      if (!is.na(sp_b[2L])) {
        sp_init <- c(sp_init, as.numeric(sp_b[2L]))
        sp_is_fixed <- c(sp_is_fixed, TRUE)
      } else {
        sp_init <- c(sp_init, 1.0)
        sp_is_fixed <- c(sp_is_fixed, FALSE)
      }
      sp_names <- c(sp_names, paste0("npo:", blk$label, ":x"))
    }
  }

  # Parameter names
  npo_names <- if (K_npo > 0L) {
    unlist(lapply(colnames(Z), function(nm) {
      paste0("npo:", nm, ".", seq_len(J))
    }), use.names = FALSE)
  } else {
    character(0L)
  }
  theta_names <- c(colnames(X_lp), paste0("eta.", seq_len(J)), npo_names)

  # Smart neutral initial parameter vector
  theta_init <- numeric(P)
  anc <- knot_spec$anchor
  is_below <- ifelse(
    resp$obs_type == 0L, resp$a <= anc,
    ifelse(
      resp$obs_type == 1L, resp$b <= anc,
      ifelse(resp$obs_type == 2L, FALSE,
        ifelse(resp$obs_type == 3L, 0.5 * (resp$a + resp$b) <= anc, NA)
      )
    )
  )
  valid_info <- rep_idx & !is.na(is_below)
  if (any(valid_info)) {
    p0 <- stats::weighted.mean(as.numeric(is_below[valid_info]), des$weights[valid_info])
    p0 <- min(max(p0, 0.05), 0.95)
    theta_init[1L] <- stats::qlogis(p0)
  }
  theta_init[(P_lp + 1L):(P_lp + J)] <- log(6.0 / J)

  # Call C++20 solver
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
    sp_min = as.numeric(control$sp_min),
    sp_max = as.numeric(sp_max),
    max_iter = as.integer(control$max_iter),
    tol = as.numeric(control$tol),
    max_reml_iter = as.integer(control$max_reml_iter),
    reml_tol = as.numeric(control$reml_tol),
    n_threads = as.integer(control$n_threads)
  )

  theta <- stats::setNames(as.numeric(fit_cpp$theta), theta_names)
  hess_pen <- fit_cpp$hess_pen
  vcov_model <- fit_cpp$vcov_model
  vcov_uncond <- fit_cpp$vcov_uncond
  score_mat <- fit_cpp$score_mat
  dimnames(hess_pen) <- list(theta_names, theta_names)
  dimnames(vcov_model) <- list(theta_names, theta_names)
  dimnames(vcov_uncond) <- list(theta_names, theta_names)
  colnames(score_mat) <- theta_names

  lambdas <- stats::setNames(as.numeric(fit_cpp$lambdas), sp_names)
  edf_per_term <- as.numeric(fit_cpp$edf_per_term)
  if (length(edf_per_term) == length(sp_names)) {
    names(edf_per_term) <- sp_names
  }

  # Exact analytic penalty gradient S_total(lambda) %*% theta_hat for robust vcov
  penalty_grad <- numeric(P)
  for (m in seq_along(S_list)) {
    idx <- (S_starts[m] + 1L):(S_starts[m] + S_dims[m])
    penalty_grad[idx] <- penalty_grad[idx] +
      lambdas[m] * as.numeric(S_list[[m]] %*% theta[idx])
  }
  names(penalty_grad) <- theta_names

  # Extract Gaussian random-intercept BLUPs and SDs (sigma_g = 1 / sqrt(lambda_re))
  ranef_list <- list()
  re_sd <- numeric(0L)
  for (rs in des$re_specs) {
    u_hat <- stats::setNames(
      as.numeric(theta[rs$col_start:rs$col_end]),
      rs$levels
    )
    ranef_list[[rs$label]] <- u_hat
    lam_re <- lambdas[[paste0("re:", rs$label)]]
    re_sd[[rs$label]] <- 1.0 / sqrt(max(lam_re, .Machine$double.eps))
  }

  has_reml <- any(!sp_is_fixed)
  default_vcov_type <- if (has_reml) "unconditional" else "model"

  if (!isTRUE(fit_cpp$converged)) {
    rlang::warn(paste0(
      "`cppo()` did not fully converge (grad_norm = ",
      signif(fit_cpp$grad_norm, 3), ", iter = ", fit_cpp$iter, ")."
    ))
  }

  lp_train <- as.numeric(X_lp %*% theta[seq_len(P_lp)])

  design_store <- list(
    X_lp = X_lp,
    Z = Z,
    terms_param = des$terms_param,
    xlev_param = des$xlev_param,
    contrasts_param = des$contrasts_param,
    main_smooths = des$main_smooths,
    re_specs = des$re_specs,
    terms_nonpo = des$terms_nonpo,
    xlev_nonpo = des$xlev_nonpo,
    contrasts_nonpo = des$contrasts_nonpo,
    nonpo_smooths = des$nonpo_smooths,
    Z_blocks = des$Z_blocks,
    Z_center = des$Z_center,
    Z_scale = des$Z_scale,
    all_pred_vars = des$all_pred_vars,
    main_env = des$main_env,
    nonpo_env = des$nonpo_env,
    lhs = des$parsed_main$lhs
  )

  structure(
    list(
      coefficients = theta,
      vcov_model = vcov_model,
      vcov_uncond = vcov_uncond,
      vcov_type = default_vcov_type,
      hess_pen = hess_pen,
      score_mat = score_mat,
      penalty_grad = penalty_grad,
      lp = lp_train,
      loglik = as.numeric(fit_cpp$loglik),
      nll_pen = as.numeric(fit_cpp$nll_pen),
      reml = as.numeric(fit_cpp$reml),
      edf = as.numeric(fit_cpp$edf),
      edf_per_term = edf_per_term,
      lambdas = lambdas,
      sp_is_fixed = stats::setNames(sp_is_fixed, sp_names),
      sp_names = sp_names,
      has_reml = has_reml,
      ranef = ranef_list,
      re_sd = re_sd,
      converged = isTRUE(fit_cpp$converged),
      iter = as.integer(fit_cpp$iter),
      reml_iter = as.integer(fit_cpp$reml_iter),
      grad_norm = as.numeric(fit_cpp$grad_norm),
      cutoff = cutoff,
      window = window,
      df = df,
      knot_spec = knot_spec,
      control = control,
      sp_max = sp_max,
      formula = formula,
      non_po = non_po,
      call = cl,
      terms = des$terms_mf,
      model = des$mf,
      data = des$data_used,
      weights = des$weights,
      obs_type = resp$obs_type,
      nobs = as.integer(n_rep),
      n_rows = as.integer(n_rows),
      P_param = P_param,
      P_lp = P_lp,
      J = J,
      K_npo = K_npo,
      P = P,
      design = design_store
    ),
    class = "cppo"
  )
}
