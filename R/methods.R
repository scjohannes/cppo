# Register custom model classes with marginaleffects when package loads
# (keeps marginaleffects strictly in Suggests while enabling native dispatch).
.onLoad <- function(libname, pkgname) {
  existing <- getOption("marginaleffects_model_classes", default = character(0L))
  options(marginaleffects_model_classes = unique(c(
    existing, "cppo", "bcppo", "two_part_responder"
  )))
  invisible(NULL)
}

# Compute n-point Gauss-Legendre quadrature nodes and weights on [-1, 1]
# via the Golub-Welsch symmetric tridiagonal eigenvalue algorithm.
cppo_gauss_legendre <- function(n = 48L) {
  n <- as.integer(n)
  if (n < 1L) {
    rlang::abort("`n` must be a positive integer for Gauss-Legendre quadrature.")
  }
  if (n == 1L) {
    return(list(nodes = 0.0, weights = 2.0))
  }
  i <- seq_len(n - 1L)
  b <- i / sqrt(4 * i^2 - 1)
  J_mat <- matrix(0.0, nrow = n, ncol = n)
  J_mat[cbind(i, i + 1L)] <- b
  J_mat[cbind(i + 1L, i)] <- b
  eig <- eigen(J_mat, symmetric = TRUE)
  ord <- order(eig$values)
  nodes <- eig$values[ord]
  weights <- 2 * (eig$vectors[1L, ord]^2)
  list(nodes = nodes, weights = weights)
}

# Composite knot-aligned Gauss-Legendre quadrature on [a, b] split at any
# spline interior knots inside (a, b) so the integrand is C^inf on every piece.
cppo_composite_gl <- function(a, b, interior = numeric(0L), n_total = 24L) {
  if (b <= a) {
    return(list(nodes = numeric(0L), weights = numeric(0L)))
  }
  cuts <- sort(unique(c(a, interior[interior > a & interior < b], b)))
  n_sub <- length(cuts) - 1L
  n_per <- max(6L, as.integer(ceiling(n_total / n_sub)))
  gl <- cppo_gauss_legendre(n_per)
  nodes <- numeric(n_sub * n_per)
  weights <- numeric(n_sub * n_per)
  pos <- 1L
  for (s in seq_len(n_sub)) {
    lo <- cuts[s]
    hi <- cuts[s + 1L]
    half_len <- 0.5 * (hi - lo)
    mid <- 0.5 * (hi + lo)
    idx <- pos:(pos + n_per - 1L)
    nodes[idx] <- mid + half_len * gl$nodes
    weights[idx] <- half_len * gl$weights
    pos <- pos + n_per
  }
  list(nodes = nodes, weights = weights)
}

# Unpack unconstrained parameter vector theta into (beta_lp, eta, d_mat)
cppo_unpack_theta <- function(object, theta = object$coefficients) {
  P_lp <- object$P_lp
  J <- object$J
  K_npo <- object$K_npo
  beta_lp <- as.numeric(theta[seq_len(P_lp)])
  eta <- as.numeric(theta[(P_lp + 1L):(P_lp + J)])
  d_mat <- if (K_npo > 0L) {
    matrix(
      as.numeric(theta[(P_lp + J + 1L):object$P]),
      nrow = K_npo,
      ncol = J,
      byrow = TRUE
    )
  } else {
    matrix(0.0, nrow = 0L, ncol = J)
  }
  list(beta_lp = beta_lp, eta = eta, d_mat = d_mat)
}

# Compute linear predictor lp and positive spline slope matrix W (n x J)
cppo_eval_lp_W <- function(object, X_lp, Z, theta = object$coefficients) {
  parts <- cppo_unpack_theta(object, theta)
  n <- nrow(X_lp)
  J <- object$J
  lp <- as.numeric(X_lp %*% parts$beta_lp)
  if (object$K_npo > 0L) {
    log_w <- sweep(Z %*% parts$d_mat, 2L, parts$eta, "+")
  } else {
    log_w <- matrix(rep(parts$eta, each = n), nrow = n, ncol = J)
  }
  log_w <- pmin(pmax(log_w, -500.0), 500.0)
  W <- exp(log_w)
  list(lp = lp, W = W)
}

# Flag finite cutoffs outside the boundary knots, beyond floating point error.
cppo_cutoff_outside <- function(cutoff, boundary) {
  tol <- max(1e-8 * diff(boundary), 8 * .Machine$double.eps * max(abs(boundary)))
  is.finite(cutoff) & (cutoff < boundary[1L] - tol | cutoff > boundary[2L] + tol)
}

# Warn once about cutoffs outside the observed outcome range of a cppo fit.
# Fits with a window have their own warning and return NA there.
cppo_warn_cutoff_range <- function(object, cutoff) {
  if (!is.null(object$window)) {
    return(invisible(NULL))
  }
  bnd <- object$knot_spec$boundary
  bad <- unique(cutoff[cppo_cutoff_outside(cutoff, bnd)])
  if (length(bad) > 0L) {
    shown <- paste(signif(bad[seq_len(min(5L, length(bad)))], 7L), collapse = ", ")
    rlang::warn(paste0(
      "Requested `cutoff` value(s) outside the observed range [",
      format(bnd[1L]), ", ", format(bnd[2L]), "] of the outcome: ",
      shown, if (length(bad) > 5L) paste0(" and ", length(bad) - 5L, " more"),
      ". The probability at the nearest end of the range is returned."
    ))
  }
  invisible(NULL)
}

# Resolve a single or multi-way cluster specification (vector, one-sided
# formula `~ id` or `~ site + physician`, character vector of column names,
# or list / data.frame of vectors) into a list of cluster vectors aligned
# to `nrow(object$score_mat)`.
cppo_resolve_clusters <- function(object, cluster) {
  n_rows <- nrow(object$score_mat)
  rep_idx <- object$weights > 0

  if (inherits(cluster, "formula")) {
    vars <- all.vars(cluster)
    if (length(vars) < 1L) {
      rlang::abort("`cluster` formula must reference at least one clustering variable.")
    }
    missing_v <- setdiff(vars, names(object$data))
    if (length(missing_v) > 0L) {
      rlang::abort(paste0(
        "Cluster variable(s) not found in model data: ",
        paste(paste0("`", missing_v, "`"), collapse = ", "), "."
      ))
    }
    cl_list <- lapply(vars, function(v) object$data[[v]])
    names(cl_list) <- vars
  } else if (is.character(cluster) && length(cluster) >= 1L &&
             length(cluster) != n_rows && all(cluster %in% names(object$data))) {
    cl_list <- lapply(cluster, function(v) object$data[[v]])
    names(cl_list) <- cluster
  } else if (is.data.frame(cluster) || is.list(cluster)) {
    if (length(cluster) < 1L) {
      rlang::abort("`cluster` list/data.frame must contain at least one cluster vector.")
    }
    cl_list <- as.list(cluster)
  } else {
    cl_list <- list(cluster)
  }

  for (k in seq_along(cl_list)) {
    v <- cl_list[[k]]
    if (length(v) != n_rows) {
      rlang::abort(paste0(
        "`cluster` vector ", k, " must have length ", n_rows,
        " (got ", length(v), ")."
      ))
    }
    if (anyNA(v[rep_idx])) {
      rlang::abort(paste0(
        "`cluster` vector ", k, " contains missing values on positive-weight observations."
      ))
    }
  }
  cl_list
}

# Compute single-way exact PSD Gram sandwich covariance with analytic
# penalized score adjustment (`penalty_grad / G`) on represented rows.
cppo_vcov_oneway <- function(
  S_rep,
  V_b,
  penalty_grad,
  cl_rep = NULL,
  hc_factor = 1.0,
  cadjust = FALSE
) {
  if (is.null(cl_rep)) {
    U <- S_rep
    G <- nrow(U)
  } else {
    g_fac <- droplevels(factor(cl_rep))
    G <- nlevels(g_fac)
    if (G < 2L) {
      rlang::abort("At least 2 non-empty clusters are required for cluster-robust covariance.")
    }
    U <- rowsum(S_rep, group = g_fac, reorder = FALSE)
  }

  # Critical penalized score adjustment (mostr):
  # At a penalized optimum, colSums(S_rep) == penalty_grad != 0.
  # Subtract the exact analytic share penalty_grad / G from each unit
  # before forming the Gram product so penalized SEs are not inflated.
  if (any(penalty_grad != 0.0)) {
    U <- sweep(U, 2L, penalty_grad / G, "-")
  }

  adj <- hc_factor * (if (isTRUE(cadjust)) G / (G - 1.0) else 1.0)
  T_mat <- U %*% V_b
  V <- adj * crossprod(T_mat)
  0.5 * (V + t(V))
}

#' Coefficients of a cppo model
#'
#' Returns all parameters of the model. The ones you are likely to want come first
#' and carry the names of the covariates. A positive value means that higher
#' outcomes are more likely (matching `rms::orm()`). Exponentiate it to get an
#' odds ratio for higher outcomes. For variables in `non_po`, the coefficient is
#' the log odds ratio at the cutoff.
#'
#' Further entries describe smooth terms (`s(age).1`, ...), group effects
#' (`re(site).S01`, ...), the shape of the outcome distribution (`eta.1`, ...) and
#' departures from proportional odds (`npo:armdrug.1`, ...). They have no simple
#' interpretation.
#'
#' @param object A fitted [cppo()] model.
#' @param ... Not used.
#'
#' @return A named numeric vector.
#' @seealso [cppo_ranef()] for group effects, `vignette("model-and-likelihood")`
#'   for the definition of each parameter.
#' @examples
#' fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
#' exp(coef(fit)["armdrug"]) # exceedance odds ratio (Y >= y)
#' @export
coef.cppo <- function(object, ...) {
  object$coefficients
}

#' Estimated group effects
#'
#' For models with random intercepts, such as `(1 | site)`, returns the estimated
#' effect of each group on the log odds scale. Positive values mean that higher
#' outcomes are more likely in that group than on average.
#'
#' @param object A fitted [cppo()] or [bcppo()] model.
#' @param summary Logical (for [bcppo()] fits only); if `TRUE` (default),
#'   returns posterior summaries (mean, SD, and equal-tailed credible interval)
#'   per group level. If `FALSE`, returns raw posterior draw matrices.
#' @param prob Credible interval probability for [bcppo()] summaries (default
#'   `0.95`).
#' @param ... Not used.
#'
#' @return For [cppo()] models, a list with one named numeric vector per
#'   grouping variable and attribute `"sd"` holding the estimated standard
#'   deviations between groups. For [bcppo()] models, a list with one posterior
#'   summary matrix (or draw matrix when `summary = FALSE`) per grouping
#'   variable, with attribute `"sd"` holding the posterior mean group standard
#'   deviations (or draw matrix) and `"sd_summary"` holding their summaries.
#' @seealso `vignette("covariates-and-sites")`
#' @examples
#' fit <- cppo(hba1c ~ arm + baseline + (1 | site), data = diabetes_trial, cutoff = 7)
#' effects <- cppo_ranef(fit)
#' sort(effects$site)
#' attr(effects, "sd")
#' @export
cppo_ranef <- function(object, summary = TRUE, prob = 0.95, ...) {
  if (inherits(object, "cppo")) {
    return(structure(object$ranef, sd = object$re_sd))
  }
  if (inherits(object, "bcppo")) {
    return(bcppo_ranef_impl(object, summary = summary, prob = prob))
  }
  rlang::abort("`object` must be a fitted `cppo` or `bcppo` object.")
}

#' Covariance matrix of a cppo model
#'
#' Returns the covariance matrix of the coefficients. To get robust or clustered
#' standard errors for a risk difference, you do not need this function. Use the
#' `vcov` argument of `marginaleffects::avg_comparisons()` instead, for example
#' `vcov = ~site` or `vcov = "HC1"`.
#'
#' @param object A fitted [cppo()] model.
#' @param type Which matrix to return:
#'   * `"model"`: the usual model-based one.
#'   * `"unconditional"`: model-based, with an allowance for having estimated the
#'     amount of smoothing (Wood, Pya and Säfken 2016).
#'   * `"HC0"`, `"HC1"`: robust (sandwich) versions. `"HC1"` includes a small-sample
#'     correction.
#'   * `"cluster"`: the same as `"HC0"` with `cluster`.
#'
#'   The default is `"HC0"` if `cluster` is given. Otherwise it is
#'   `"unconditional"` if any smoothing parameter was estimated and `"model"` if
#'   not.
#' @param cluster Groups of observations that may be correlated, as a formula
#'   (`~ site`), a vector, or column names of the data. With several variables
#'   (`~ site + physician`), multiway clustering is used (Cameron, Gelbach and
#'   Miller 2011).
#' @param cadjust Whether to multiply by \eqn{G / (G - 1)}, where \eqn{G} is the
#'   number of groups. On by default if `cluster` is given.
#' @param fix Whether to set negative eigenvalues to zero, which can occur with
#'   multiway clustering.
#' @param ... Not used.
#'
#' @return A matrix with one row and column per coefficient.
#' @references
#' Cameron AC, Gelbach JB, Miller DL (2011). Robust inference with multiway
#' clustering. *Journal of Business & Economic Statistics* 29:238-249.
#' \doi{10.1198/jbes.2010.07136}
#'
#' Wood SN, Pya N, Säfken B (2016). Smoothing parameter and model selection for
#' general smooth models. *Journal of the American Statistical Association*
#' 111:1548-1563. \doi{10.1080/01621459.2016.1180986}
#' @seealso `vignette("penalties-and-inference")`
#' @examples
#' fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
#'
#' se <- function(...) sqrt(diag(vcov(fit, ...)))["armdrug"]
#' se()
#' se(type = "HC1")
#' se(cluster = ~ site)
#' @export
vcov.cppo <- function(
  object,
  type = NULL,
  cluster = NULL,
  cadjust = NULL,
  fix = TRUE,
  ...
) {
  has_cluster <- !is.null(cluster)
  if (is.null(type)) {
    type <- if (has_cluster) "HC0" else object$vcov_type
  }
  type <- match.arg(type, c("unconditional", "model", "HC0", "HC1", "cluster"))

  if (type == "model") {
    if (has_cluster) {
      rlang::abort("`cluster` cannot be combined with `type = 'model'`; use `type = 'HC0'`, `'HC1'`, or `'cluster'`.")
    }
    return(object$vcov_model)
  }
  if (type == "unconditional") {
    if (has_cluster) {
      rlang::abort("`cluster` cannot be combined with `type = 'unconditional'`; use `type = 'HC0'`, `'HC1'`, or `'cluster'`.")
    }
    return(object$vcov_uncond)
  }

  if (type == "cluster" && !has_cluster) {
    rlang::abort("`cluster` must be provided when `type = 'cluster'`.")
  }

  if (is.null(cadjust)) {
    cadjust <- has_cluster
  }
  cadjust <- isTRUE(cadjust)

  rep_idx <- object$weights > 0
  S_rep <- object$score_mat[rep_idx, , drop = FALSE]
  n_rep <- nrow(S_rep)
  V_b <- object$vcov_model
  nms <- names(object$coefficients)

  p_grad <- object$penalty_grad
  if (is.null(p_grad)) {
    p_grad <- numeric(ncol(S_rep))
  }

  if (type == "HC1") {
    if (n_rep <= object$edf) {
      rlang::abort(paste0(
        "`type = 'HC1'` requires `n_rep > edf` (got n_rep = ", n_rep,
        ", edf = ", signif(object$edf, 4), ")."
      ))
    }
    hc_factor <- if (has_cluster) {
      (n_rep - 1.0) / (n_rep - object$edf)
    } else {
      n_rep / (n_rep - object$edf)
    }
  } else {
    hc_factor <- 1.0
  }

  if (!has_cluster) {
    V <- cppo_vcov_oneway(
      S_rep = S_rep,
      V_b = V_b,
      penalty_grad = p_grad,
      cl_rep = NULL,
      hc_factor = hc_factor,
      cadjust = cadjust
    )
    dimnames(V) <- list(nms, nms)
    return(V)
  }

  cl_list <- cppo_resolve_clusters(object, cluster)
  cl_rep_list <- lapply(cl_list, function(v) v[rep_idx])
  K <- length(cl_rep_list)

  if (K == 1L) {
    V <- cppo_vcov_oneway(
      S_rep = S_rep,
      V_b = V_b,
      penalty_grad = p_grad,
      cl_rep = cl_rep_list[[1L]],
      hc_factor = hc_factor,
      cadjust = cadjust
    )
    dimnames(V) <- list(nms, nms)
    return(V)
  }

  # Multi-way clustering (Cameron-Gelbach-Miller 2011) via inclusion-exclusion
  # over all 2^K - 1 non-empty subsets A of {1, ..., K}
  P <- ncol(S_rep)
  V <- matrix(0.0, nrow = P, ncol = P)
  n_masks <- bitwShiftL(1L, K) - 1L
  for (mask in seq_len(n_masks)) {
    sub <- which(vapply(seq_len(K), function(b) bitwAnd(mask, bitwShiftL(1L, b - 1L)) != 0L, logical(1L)))
    sgn <- if ((length(sub) %% 2L) == 1L) 1.0 else -1.0
    cl_sub <- if (length(sub) == 1L) {
      cl_rep_list[[sub]]
    } else {
      do.call(interaction, c(cl_rep_list[sub], list(drop = TRUE, sep = "\r")))
    }
    V <- V + sgn * cppo_vcov_oneway(
      S_rep = S_rep,
      V_b = V_b,
      penalty_grad = p_grad,
      cl_rep = cl_sub,
      hc_factor = hc_factor,
      cadjust = cadjust
    )
  }

  V <- 0.5 * (V + t(V))
  if (isTRUE(fix)) {
    eig <- eigen(V, symmetric = TRUE)
    if (any(eig$values < 0.0)) {
      ev_fix <- pmax(eig$values, 0.0)
      V <- eig$vectors %*% (ev_fix * t(eig$vectors))
      V <- 0.5 * (V + t(V))
    }
  }
  dimnames(V) <- list(nms, nms)
  V
}

#' Predictions from a cppo model
#'
#' Predicts response probabilities, means or quantiles for individual patients. For
#' averages over a study population and comparisons between groups, use
#' `marginaleffects::avg_predictions()` and `avg_comparisons()`, which call this
#' function and add confidence intervals.
#'
#' @param object A fitted [cppo()] model.
#' @param newdata A data frame with the patients to predict for. By default, the
#'   data used to fit the model.
#' @param type What to predict:
#'   * `"cdf"` (also `"prob"` or `"response"`): the probability of an outcome at or
#'     below `cutoff`.
#'   * `"survival"`: the probability of an outcome above `cutoff`.
#'   * `"quantile"`: the value below which a fraction `probs` of outcomes falls. The
#'     default is the median.
#'   * `"mean"`: the mean outcome.
#'   * `"lp"`: the exceedance linear predictor at the anchor/cutoff (larger
#'     values mean higher outcomes, matching `rms::orm()`), for technical use.
#' @param cutoff One or more cutoffs. By default, the one used in fitting.
#' @param probs One or more probabilities between 0 and 1, for
#'   `type = "quantile"`.
#' @param re_form For models with random intercepts. `NULL` uses the estimated
#'   effect of each group, and zero for groups not seen before. `NA` uses zero for
#'   all groups.
#' @param ... Not used.
#'
#' @details
#' The model knows nothing about the outcome outside the range it was observed in.
#' * Probabilities stay constant beyond the smallest and largest observed value or
#'   detection limit, and there is a warning. Outside a `window` they are `NA`.
#' * Quantiles that fall outside the range are `NA`.
#' * Means count outcomes beyond a detection limit as being at the limit. They are
#'   not available for models with a `window`.
#'
#' @return A numeric vector with one prediction per row, or a matrix with one column
#'   per cutoff or probability if several were requested.
#' @examples
#' fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
#' patients <- data.frame(arm = c("control", "drug"), baseline = 8)
#'
#' predict(fit, patients) # chance of 7.0 or lower
#' predict(fit, patients, cutoff = c(6.5, 7, 8))
#' predict(fit, patients, type = "mean")
#' predict(fit, patients, type = "quantile", probs = c(0.25, 0.5, 0.75))
#' @export
predict.cppo <- function(
  object,
  newdata = NULL,
  type = c("cdf", "survival", "mean", "quantile", "prob", "lp", "response"),
  cutoff = object$cutoff,
  probs = 0.5,
  re_form = NULL,
  ...
) {
  type <- match.arg(type)
  if (type %in% c("prob", "response")) {
    type <- "cdf"
  }

  des_new <- cppo_predict_design(object, newdata, re_form = re_form)
  eval_lin <- cppo_eval_lp_W(object, des_new$X_lp, des_new$Z)
  lp <- eval_lin$lp
  W <- eval_lin$W
  n_new <- length(lp)

  if (type == "lp") {
    return(as.numeric(lp))
  }

  ks <- object$knot_spec
  L_k <- ks$boundary[1L]
  U_k <- ks$boundary[2L]

  if (type %in% c("cdf", "survival")) {
    if (is.null(cutoff)) {
      rlang::abort(paste0(
        "`cutoff` must be supplied in `cppo()` or `predict()` for `type = '",
        type, "'`."
      ))
    }
    if (!is.numeric(cutoff) || length(cutoff) < 1L || any(!is.finite(cutoff))) {
      rlang::abort("`cutoff` must be a finite numeric scalar or vector.")
    }
    cutoff <- as.numeric(cutoff)
    cppo_warn_cutoff_range(object, cutoff)

    out_win <- rep(FALSE, length(cutoff))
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
    H <- -lp + tcrossprod(W, It_c)
    res <- if (type == "cdf") stats::plogis(H) else stats::plogis(-H)
    if (any(out_win)) {
      res[, out_win] <- NA_real_
    }

    if (length(cutoff) == 1L) {
      return(as.numeric(res[, 1L]))
    }
    colnames(res) <- paste0("y=", format(cutoff))
    return(res)
  }

  if (type == "mean") {
    if (!is.null(object$window)) {
      rlang::abort(
        "`predict(..., type = 'mean')` is not identified under `window = c(L, U)` because tails outside `[L, U]` are censored."
      )
    }
    q_rule <- cppo_composite_gl(L_k, U_k, interior = ks$interior, n_total = 48L)
    It_q <- cppo_eval_ispline(q_rule$nodes, ks)$It
    H_q <- -lp + tcrossprod(W, It_q)
    S_q <- stats::plogis(-H_q)
    return(as.numeric(L_k + S_q %*% q_rule$weights))
  }

  # type == "quantile"
  if (!is.numeric(probs) || length(probs) < 1L || any(!is.finite(probs)) ||
      any(probs <= 0) || any(probs >= 1)) {
    rlang::abort("`probs` must be finite numeric value(s) strictly in (0, 1).")
  }
  probs <- as.numeric(probs)
  Q <- length(probs)
  h_targets <- stats::qlogis(probs)

  ev_bnd <- cppo_eval_ispline(c(L_k, U_k), ks)$It
  h_L <- -lp + as.numeric(W %*% ev_bnd[1L, ])
  h_U <- -lp + as.numeric(W %*% ev_bnd[2L, ])

  out_mat <- matrix(NA_real_, nrow = n_new, ncol = Q)
  any_oob <- FALSE
  tol_y <- 1e-12 * max(1.0, U_k - L_k)

  for (q in seq_len(Q)) {
    ht <- h_targets[q]
    in_range <- !is.na(h_L) & !is.na(h_U) & (ht >= h_L) & (ht <= h_U)
    if (any(!in_range & !is.na(h_L))) {
      any_oob <- TRUE
    }
    idx <- which(in_range)
    if (length(idx) == 0L) {
      next
    }

    lo <- rep(L_k, length(idx))
    hi <- rep(U_k, length(idx))
    y_cur <- rep(0.5 * (L_k + U_k), length(idx))
    lp_sub <- lp[idx]
    W_sub <- W[idx, , drop = FALSE]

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
      h_val <- -lp_sub[active] + rowSums(W_sub[active, , drop = FALSE] * ev_a$It)
      hp_val <- rowSums(W_sub[active, , drop = FALSE] * ev_a$M)
      diff <- h_val - ht

      neg <- diff < 0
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

    out_mat[idx, q] <- y_cur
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
    return(as.numeric(out_mat[, 1L]))
  }
  colnames(out_mat) <- paste0("q", format(probs))
  out_mat
}

#' @export
fitted.cppo <- function(object, ...) {
  if (!is.null(object$cutoff)) {
    stats::predict(object, type = "cdf", ...)
  } else if (is.null(object$window)) {
    stats::predict(object, type = "mean", ...)
  } else {
    stats::predict(object, type = "lp", ...)
  }
}

#' @export
logLik.cppo <- function(object, ...) {
  structure(
    object$loglik,
    df = object$edf,
    nobs = object$nobs,
    class = "logLik"
  )
}

#' @export
nobs.cppo <- function(object, ...) {
  object$nobs
}

#' @export
df.residual.cppo <- function(object, ...) {
  max(0.0, as.numeric(object$nobs) - as.numeric(object$edf))
}

#' @export
formula.cppo <- function(x, ...) {
  x$formula
}

#' @export
terms.cppo <- function(x, ...) {
  x$terms
}

#' @export
model.frame.cppo <- function(formula, ...) {
  formula$model
}

#' @export
print.cppo <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Continuous Partial Proportional Odds (cppo) Model\n")
  cat("Formula: ", deparse1(x$formula), "\n", sep = "")
  if (!is.null(x$non_po)) {
    cat("Non-PO:  ", deparse1(x$non_po), "\n", sep = "")
  } else {
    cat("Non-PO:  <none> (strict proportional odds)\n")
  }
  cat(
    "Obs: ", x$nobs,
    " | Basis J: ", x$J,
    " | EDF: ", formatC(x$edf, digits = digits, format = "f"),
    " | LogLik: ", formatC(x$loglik, digits = digits, format = "f"),
    "\n",
    sep = ""
  )
  if (!is.null(x$cutoff)) {
    cat("Cutoff:  ", format(x$cutoff), "\n", sep = "")
  }
  if (!is.null(x$window)) {
    cat("Window:  [", format(x$window[1L]), ", ", format(x$window[2L]), "]\n", sep = "")
  }
  if (length(x$re_sd) > 0L) {
    cat("Random effects (Gaussian intercepts):\n")
    for (rs in x$design$re_specs) {
      cat(
        "  ", rs$label, " (", rs$n_levels, " levels): sd = ",
        formatC(x$re_sd[[rs$label]], digits = digits, format = "f"),
        "\n",
        sep = ""
      )
    }
  }
  if (length(x$lambdas) > 0L) {
    cat("Smoothing parameters (", if (x$has_reml) "REML" else "fixed", "):\n", sep = "")
    print(round(x$lambdas, digits = digits))
  }
  p_show <- if (!is.null(x$P_param)) x$P_param else x$P_lp
  cat("Linear predictor coefficients:\n")
  print(round(x$coefficients[seq_len(p_show)], digits = digits))
  invisible(x)
}

#' @export
summary.cppo <- function(object, vcov_type = NULL, cluster = NULL, ...) {
  V <- stats::vcov(object, type = vcov_type, cluster = cluster, ...)
  if (is.null(cluster)) {
    used_type <- if (is.null(vcov_type)) object$vcov_type else vcov_type
  } else {
    # Only HC0 and HC1 can be clustered; `type = "cluster"` is HC0
    used_type <- if (identical(vcov_type, "HC1")) "HC1, clustered" else "HC0, clustered"
    cl_names <- names(cppo_resolve_clusters(object, cluster))
    if (!is.null(cl_names) && all(nzchar(cl_names))) {
      used_type <- paste0(used_type, " by ", paste(cl_names, collapse = " + "))
    }
  }
  se <- sqrt(pmax(0.0, diag(V)))
  est <- object$coefficients
  z_val <- est / se
  p_val <- 2.0 * stats::pnorm(-abs(z_val))

  coef_tab <- cbind(
    Estimate = est,
    `Std. Error` = se,
    `z value` = z_val,
    `Pr(>|z|)` = p_val
  )
  p_show <- if (!is.null(object$P_param)) object$P_param else object$P_lp
  lp_tab <- coef_tab[seq_len(p_show), , drop = FALSE]

  re_tab <- NULL
  if (length(object$re_sd) > 0L) {
    re_tab <- data.frame(
      Group = vapply(object$design$re_specs, function(r) r$label, character(1L)),
      Levels = vapply(object$design$re_specs, function(r) r$n_levels, integer(1L)),
      SD = unname(object$re_sd),
      stringsAsFactors = FALSE
    )
    re_keys <- paste0("re:", re_tab$Group)
    if (all(re_keys %in% names(object$edf_per_term))) {
      re_tab$EDF <- unname(object$edf_per_term[re_keys])
    }
  }

  structure(
    list(
      call = object$call,
      formula = object$formula,
      non_po = object$non_po,
      coefficients = coef_tab,
      lp_table = lp_tab,
      re_table = re_tab,
      vcov_type = used_type,
      loglik = object$loglik,
      reml = object$reml,
      edf = object$edf,
      edf_per_term = object$edf_per_term,
      lambdas = object$lambdas,
      sp_is_fixed = object$sp_is_fixed,
      nobs = object$nobs,
      J = object$J,
      K_npo = object$K_npo,
      cutoff = object$cutoff,
      window = object$window,
      converged = object$converged,
      iter = object$iter,
      reml_iter = object$reml_iter
    ),
    class = "summary.cppo"
  )
}

#' @export
print.summary.cppo <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Continuous Partial Proportional Odds (cppo) Model Summary\n")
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
  cat("\nLinear predictor coefficients (vcov = '", x$vcov_type, "'):\n", sep = "")
  stats::printCoefmat(x$lp_table, digits = digits, P.values = TRUE, has.Pvalue = TRUE)

  if (!is.null(x$re_table)) {
    cat("\nRandom effects (Gaussian intercepts):\n")
    print(x$re_table, digits = digits, row.names = FALSE)
  }

  if (length(x$lambdas) > 0L) {
    cat("\nSmoothing parameters:\n")
    sp_df <- data.frame(
      lambda = x$lambdas,
      fixed = x$sp_is_fixed,
      stringsAsFactors = FALSE
    )
    if (length(x$edf_per_term) == length(x$lambdas)) {
      sp_df$edf <- x$edf_per_term
    }
    print(sp_df, digits = digits)
  }

  cat(
    "\nObs: ", x$nobs,
    " | Basis J: ", x$J,
    " | EDF: ", formatC(x$edf, digits = digits, format = "f"),
    " | LogLik: ", formatC(x$loglik, digits = digits, format = "f"),
    " | Converged: ", x$converged,
    "\n",
    sep = ""
  )
  invisible(x)
}

# ---- insight delayed S3 methods ----

#' @exportS3Method insight::find_formula
find_formula.cppo <- function(x, ...) {
  out <- list(conditional = x$formula)
  if (!is.null(x$non_po)) {
    out$non_po <- x$non_po
  }
  structure(out, class = c("insight_formula", "list"))
}

#' @exportS3Method insight::find_predictors
find_predictors.cppo <- function(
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
find_response.cppo <- function(x, combine = TRUE, ...) {
  if (isTRUE(combine)) {
    deparse1(x$design$lhs)
  } else {
    all.vars(x$design$lhs)
  }
}

# Strip matrix / censored response columns (cppo_cens, Surv, Ocens) from
# data returned to insight/marginaleffects so data.table::setDT() never fails
# or recurses on multi-column response objects.
cppo_clean_get_data <- function(df) {
  if (!is.data.frame(df)) {
    return(df)
  }
  keep <- vapply(df, function(col) {
    !inherits(col, c("cppo_cens", "Surv", "Ocens")) && !is.matrix(col)
  }, logical(1L))
  df[, keep, drop = FALSE]
}

#' @exportS3Method insight::get_data
get_data.cppo <- function(x, ...) {
  cppo_clean_get_data(x$data)
}

#' @exportS3Method insight::get_parameters
get_parameters.cppo <- function(x, ...) {
  data.frame(
    Parameter = names(x$coefficients),
    Estimate = unname(as.numeric(x$coefficients)),
    stringsAsFactors = FALSE
  )
}

#' @exportS3Method insight::get_varcov
get_varcov.cppo <- function(x, vcov = NULL, vcov_args = NULL, ...) {
  if (is.null(vcov)) {
    return(stats::vcov(x))
  }
  if (is.matrix(vcov)) {
    return(vcov)
  }
  if (is.function(vcov)) {
    return(vcov(x))
  }
  if (inherits(vcov, "formula")) {
    return(stats::vcov(x, type = "HC0", cluster = vcov, cadjust = TRUE))
  }
  if (is.character(vcov) && length(vcov) == 1L) {
    v_low <- tolower(vcov)
    if (v_low == "hc0") {
      return(stats::vcov(x, type = "HC0"))
    }
    if (v_low %in% c("hc1", "stata")) {
      return(stats::vcov(x, type = "HC1"))
    }
    if (v_low == "vcovcl") {
      cl <- if (is.list(vcov_args)) vcov_args$cluster else NULL
      return(stats::vcov(x, type = "HC0", cluster = cl, cadjust = TRUE))
    }
    if (v_low == "model") {
      return(stats::vcov(x, type = "model"))
    }
    if (v_low == "unconditional") {
      return(stats::vcov(x, type = "unconditional"))
    }
    rlang::abort(paste0(
      "Unsupported `vcov` specification `", vcov,
      "` for `cppo` (supported: 'unconditional', 'model', 'HC0', 'HC1', or cluster formula `~ id` / `~ a + b`)."
    ))
  }
  stats::vcov(x)
}

#' @exportS3Method insight::model_info
model_info.cppo <- function(x, ...) {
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
    is_bayesian = FALSE,
    is_gam = length(x$design$main_smooths) > 0L || length(x$design$nonpo_smooths) > 0L,
    link_function = "logit",
    family = "cumulative",
    n_obs = x$nobs
  )
}

# ---- marginaleffects delayed S3 methods ----

#' @exportS3Method marginaleffects::get_coef
get_coef.cppo <- function(model, ...) {
  stats::coef(model)
}

#' @exportS3Method marginaleffects::set_coef
set_coef.cppo <- function(model, coefs, ...) {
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
get_vcov.cppo <- function(model, vcov = NULL, ...) {
  if (isFALSE(vcov)) {
    return(NULL)
  }
  if (is.null(vcov) || isTRUE(vcov)) {
    return(stats::vcov(model))
  }
  get_varcov.cppo(model, vcov = vcov, ...)
}

#' @exportS3Method marginaleffects::get_predict
get_predict.cppo <- function(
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
    "draw", "modeldata", "flag", "marginaleffects", "mfx"
  )
  dots <- dots[setdiff(names(dots), unused)]

  pred_type <- type
  if (is.null(pred_type) || identical(pred_type, "response")) {
    has_cut <- !is.null(dots$cutoff) || !is.null(model$cutoff)
    pred_type <- if (has_cut) {
      "cdf"
    } else if (is.null(model$window)) {
      "mean"
    } else {
      "lp"
    }
  }

  pred <- do.call(
    stats::predict,
    c(list(object = model, newdata = newdata, type = pred_type), dots)
  )

  rid <- if ("rowid" %in% names(newdata)) newdata$rowid else seq_len(nrow(newdata))

  if (is.matrix(pred)) {
    cn <- colnames(pred)
    if (is.null(cn)) {
      cn <- as.character(seq_len(ncol(pred)))
    }
    data.frame(
      rowid = rep(rid, times = ncol(pred)),
      group = factor(rep(cn, each = nrow(pred)), levels = cn),
      estimate = as.numeric(pred),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      rowid = rid,
      estimate = as.numeric(pred),
      stringsAsFactors = FALSE
    )
  }
}
