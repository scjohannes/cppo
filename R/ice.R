# Extract training data frame cleanly from an arbitrary fitted model object
cppo_extract_fit_data <- function(fit) {
  n_fit <- tryCatch(stats::nobs(fit), error = function(e) NA_integer_)
  if (inherits(fit, "cppo") && is.data.frame(fit$data)) {
    return(fit$data)
  }
  mf <- tryCatch(stats::model.frame(fit), error = function(e) NULL)
  if (is.data.frame(fit$data)) {
    if (!is.na(n_fit) && nrow(fit$data) == n_fit) {
      return(fit$data)
    }
    if (!is.null(mf)) {
      rn <- rownames(mf)
      if (!is.null(rn) && all(rn %in% rownames(fit$data))) {
        sub_d <- fit$data[rn, , drop = FALSE]
        if (nrow(sub_d) == nrow(mf)) {
          return(sub_d)
        }
      }
      na_act <- attr(mf, "na.action")
      if (!is.null(na_act) && length(na_act) > 0L) {
        sub_d <- fit$data[-as.integer(na_act), , drop = FALSE]
        if (nrow(sub_d) == nrow(mf)) {
          return(sub_d)
        }
      }
    }
  }
  if (!is.null(mf)) {
    drop_cols <- colnames(mf) == "(weights)"
    return(as.data.frame(mf[, !drop_cols, drop = FALSE]))
  }
  rlang::abort("Could not extract training data from `ice_fit`.")
}

# Compute robust HC0/HC1 covariance for a glm object without external packages
cppo_glm_hc_vcov <- function(fit, type = c("HC0", "HC1")) {
  type <- match.arg(type)
  V_b <- stats::vcov(fit)
  X <- stats::model.matrix(fit)
  w <- stats::weights(fit, type = "working")
  r <- stats::residuals(fit, type = "working")
  # Handle aliased coefficients if any
  ok <- !is.na(stats::coef(fit))
  X <- X[, ok, drop = FALSE]
  S_mat <- X * (w * r)
  U <- S_mat %*% V_b
  n <- nrow(X)
  p <- ncol(X)
  scale_fac <- if (type == "HC1") n / max(1.0, n - p) else 1.0
  V <- scale_fac * crossprod(U)
  V <- 0.5 * (V + t(V))
  dimnames(V) <- dimnames(V_b)
  V
}

# Event indicator (TRUE = event) in the rows `used` of `data`, obtained by
# evaluating the response of the event model there. NULL if it cannot be determined.
cppo_event_indicator <- function(ice_fit, data, used) {
  f <- tryCatch(stats::formula(ice_fit), error = function(e) NULL)
  # Variables found outside `data` would not be aligned with its rows
  if (!inherits(f, "formula") || length(f) != 3L || !all(all.vars(f[[2L]]) %in% names(data))) {
    return(NULL)
  }
  d <- tryCatch(eval(f[[2L]], envir = data, enclos = environment(f)), error = function(e) NULL)
  if (is.null(d) || is.matrix(d) || length(d) != nrow(data)) {
    return(NULL)
  }
  d <- d[used & !is.na(d)]
  if (is.factor(d)) {
    # The first level counts as no event. Take it from the event model, because
    # levels may have been dropped from `data`.
    y_ice <- tryCatch(stats::model.response(stats::model.frame(ice_fit)), error = function(e) NULL)
    return(if (is.factor(y_ice)) as.character(d) != levels(y_ice)[1L])
  }
  if (is.logical(d) || (is.numeric(d) && all(d %in% c(0, 1)))) {
    return(as.logical(d))
  }
  NULL
}

# Check that the two models were fitted to the patients and predictors `type` requires
cppo_check_two_part_type <- function(type, ice_fit, cont_fit, ice_vars, ice_data) {
  if (type == "ltfu") {
    # A covariate may occur in the response as well (change from baseline), so one
    # shared variable proves nothing unless the response consists of limits.
    y_vars <- setdiff(all.vars(cont_fit$design$lhs), cont_fit$design$all_pred_vars)
    shared <- y_vars %in% ice_vars
    is_limits <- inherits(stats::model.response(cont_fit$model), c("cppo_cens", "Surv", "Ocens"))
    if (any(shared) && (is_limits || all(shared))) {
      rlang::abort(paste0(
        "`ice_fit` contains the outcome of `cont_fit` (",
        paste0("`", y_vars[shared], "`", collapse = ", "),
        ") as a predictor, which does not fit `type = 'ltfu'`. Use `type = 'dependent_ae'`, ",
        "or remove the outcome from `ice_fit`."
      ))
    }
  }

  # Rows without any information on the outcome (type 4) do not contribute to the fit
  cont_event <- cppo_event_indicator(
    ice_fit, cont_fit$data,
    used = cont_fit$weights > 0 & cont_fit$obs_type != 4L
  )
  if (length(cont_event) == 0L) {
    return(invisible(NULL))
  }

  if (type == "ltfu" && any(cont_event)) {
    rlang::warn(paste0(
      "`type = 'ltfu'` requires a `cont_fit` fitted to the patients without the event, but ",
      sum(cont_event), " of the ", length(cont_event), " patients in `cont_fit` had the event. ",
      "The result is probably wrong."
    ))
  }
  if (type == "dependent_ae" && !any(cont_event)) {
    w <- ice_fit$prior.weights
    ice_event <- cppo_event_indicator(
      ice_fit, ice_data,
      used = if (is.null(w)) rep(TRUE, nrow(ice_data)) else w > 0
    )
    if (any(ice_event)) {
      rlang::warn(paste0(
        "`type = 'dependent_ae'` requires a `cont_fit` fitted to all patients, but ",
        "none of the patients in `cont_fit` had the event. The result is probably wrong."
      ))
    }
  }
  invisible(NULL)
}

# Cluster ids of the rows `used` of one submodel, as a list with one character
# vector per variable. Factor codes may differ between the submodels, values do not.
cppo_two_part_cluster_ids <- function(vars, data, used, model) {
  missing_v <- setdiff(vars, names(data))
  if (length(missing_v) > 0L) {
    rlang::abort(paste0(
      "Cluster variable(s) not found in the data of `", model, "`: ",
      paste(paste0("`", missing_v, "`"), collapse = ", "), "."
    ))
  }
  lapply(stats::setNames(vars, vars), function(v) {
    id <- as.character(data[[v]])[used]
    if (anyNA(id)) {
      rlang::abort(paste0(
        "Cluster variable `", v, "` contains missing values in the data of `", model, "`."
      ))
    }
    id
  })
}

# Joint cluster-robust sandwich of the stacked estimating equations of both
# submodels. The same clusters contribute to both, hence the off-diagonal blocks.
cppo_two_part_cluster_vcov <- function(object, cluster, type = NULL, cadjust = NULL, fix = TRUE) {
  type <- match.arg(
    if (is.null(type)) "HC0" else type,
    c("unconditional", "model", "HC0", "HC1", "cluster")
  )
  if (type %in% c("model", "unconditional")) {
    rlang::abort(paste0(
      "`cluster` cannot be combined with `type = '", type,
      "'`; use `type = 'HC0'`, `'HC1'`, or `'cluster'`."
    ))
  }
  ice_fit <- object$ice_fit
  cont_fit <- object$cont_fit
  # gam and gee objects inherit from glm but solve other estimating equations
  if (!inherits(ice_fit, "glm") || inherits(ice_fit, c("gam", "gee"))) {
    rlang::abort("Clustered covariances require an `ice_fit` fitted with `stats::glm()`.")
  }

  if (inherits(cluster, "formula") && length(cluster) == 2L) {
    vars <- all.vars(cluster)
  } else if (is.character(cluster) &&
             (length(cluster) == 1L || all(cluster %in% names(object$data)))) {
    vars <- unique(cluster)
  } else {
    # Vectors cannot be matched to two models with different patients
    rlang::abort("`cluster` must be a one-sided formula such as `~ site`, or column names of the data.")
  }
  if (length(vars) < 1L) {
    rlang::abort("`cluster` formula must reference at least one clustering variable.")
  }

  # Factor of HC1 that each model would use on its own
  hc_factor <- function(n, edf, model) {
    if (type != "HC1") {
      return(1.0)
    }
    if (n <= edf) {
      rlang::abort(paste0("`type = 'HC1'` requires more observations than parameters in `", model, "`."))
    }
    (n - 1.0) / (n - edf)
  }

  # Scores are working weights times working residuals. The weights stored by glm()
  # date from before its last iteration, so they are evaluated at the final estimate.
  # Components are used directly because weights() and residuals() pad rows dropped
  # by na.exclude. The dispersion cancels between scores and bread, so neither has it.
  used <- ice_fit$prior.weights > 0
  X <- stats::model.matrix(ice_fit)
  fam <- stats::family(ice_fit)
  w <- ice_fit$prior.weights * fam$mu.eta(ice_fit$linear.predictors)^2 /
    fam$variance(ice_fit$fitted.values)
  ice <- list(
    S = (X * (w * ice_fit$residuals))[used, , drop = FALSE],
    V_b = summary(ice_fit, dispersion = 1)$cov.unscaled,
    penalty_grad = numeric(ncol(X)),
    hc = hc_factor(sum(used), ncol(X), "ice_fit"),
    ids = cppo_two_part_cluster_ids(vars, object$data, used, "ice_fit")
  )
  used <- cont_fit$weights > 0
  cont <- list(
    S = cont_fit$score_mat[used, , drop = FALSE],
    V_b = cont_fit$vcov_model,
    penalty_grad = cont_fit$penalty_grad,
    hc = hc_factor(sum(used), cont_fit$edf, "cont_fit"),
    ids = cppo_two_part_cluster_ids(vars, cont_fit$data, used, "cont_fit")
  )

  vcov_oneway <- function(sub) {
    cl_ice <- do.call(paste, c(unname(ice$ids[sub]), sep = "\r"))
    cl_cont <- do.call(paste, c(unname(cont$ids[sub]), sep = "\r"))
    cl_all <- unique(c(cl_ice, cl_cont))
    G <- length(cl_all)

    # G x P influence matrix; clusters without patients in this model stay zero
    influence <- function(part, cl) {
      U <- rowsum(part$S, group = cl)
      if (nrow(U) < 2L) {
        rlang::abort("At least 2 clusters are required in each model for cluster-robust covariance.")
      }
      # Penalized score adjustment, see cppo_vcov_oneway()
      U <- sweep(U, 2L, part$penalty_grad / nrow(U), "-")
      out <- matrix(0.0, nrow = G, ncol = ncol(U))
      out[match(rownames(U), cl_all), ] <- sqrt(part$hc) * U %*% part$V_b
      out
    }
    adj <- if (is.null(cadjust) || isTRUE(cadjust)) G / (G - 1.0) else 1.0
    adj * crossprod(cbind(influence(ice, cl_ice), influence(cont, cl_cont)))
  }

  # Inclusion-exclusion over all non-empty subsets of the variables, as in vcov.cppo()
  K <- length(vars)
  V <- 0.0
  for (mask in seq_len(bitwShiftL(1L, K) - 1L)) {
    sub <- which(bitwAnd(mask, bitwShiftL(1L, seq_len(K) - 1L)) != 0L)
    V <- V + (if (length(sub) %% 2L == 1L) 1.0 else -1.0) * vcov_oneway(sub)
  }
  if (K > 1L && isTRUE(fix)) {
    eig <- eigen(V, symmetric = TRUE)
    if (any(eig$values < 0.0)) {
      V <- eig$vectors %*% (pmax(eig$values, 0.0) * t(eig$vectors))
    }
  }
  V <- 0.5 * (V + t(V))
  nms <- names(object$coefficients)
  dimnames(V) <- list(nms, nms)
  V
}

# Update coefficients of an arbitrary ICE model (glm, cppo, etc.)
cppo_set_submodel_coef <- function(fit, coefs) {
  if (inherits(fit, "cppo")) {
    return(set_coef.cppo(fit, coefs))
  }
  if (!is.null(fit$coefficients)) {
    old <- fit$coefficients
    if (length(coefs) == length(old)) {
      fit$coefficients <- stats::setNames(as.numeric(coefs), names(old))
    } else if (!is.null(names(coefs)) && all(names(coefs) %in% names(old))) {
      fit$coefficients[names(coefs)] <- as.numeric(coefs)
    } else {
      rlang::abort("`coefs` do not match `ice_fit` coefficients.")
    }
    return(fit)
  }
  rlang::abort("`ice_fit` does not support in-place coefficient updates (`$coefficients`).")
}

#' Response rates for composite endpoints
#'
#' Use this when success means reaching the cutoff *without* some event, such as
#' rescue medication, dropout or a side effect. The function combines a model for
#' the event with a [cppo()] model for the outcome. The result works with
#' `marginaleffects::avg_predictions()` and `avg_comparisons()`.
#'
#' There are two ways to combine the models:
#' * `type = "ltfu"`: for events after which the outcome is missing or no longer
#'   relevant, such as rescue medication or dropout. Fit `cont_fit` to the patients
#'   **without** the event.
#' * `type = "dependent_ae"`: for events that are related to the outcome itself, such
#'   as hypoglycemia when blood sugar gets too low. The outcome must be known for
#'   everyone. Fit `cont_fit` to **all** patients and include the outcome as a
#'   predictor in `ice_fit`.
#'
#' @param ice_fit A binary regression for the event in all patients, with the event
#'   coded as 1. Usually `glm(event ~ arm + baseline, family = binomial)`. (ICE
#'   stands for *intercurrent event*.)
#' @param cont_fit A [cppo()] model for the outcome.
#' @param cutoff Success requires an outcome at or below this value. By default, the
#'   cutoff of `cont_fit`.
#' @param type How to combine the models, see above. Always set it explicitly. The
#'   function stops or warns if the models clearly do not fit the type, but it cannot
#'   catch every mistake.
#' @param y_var For `type = "dependent_ae"`, the name of the outcome variable in
#'   `ice_fit`. Found automatically if `ice_fit` and `cont_fit` use the same name.
#' @param n_quad For `type = "dependent_ae"`, the number of points for numerical
#'   integration.
#'
#' @details
#' With event \eqn{D} and outcome \eqn{Y}, the success probability is computed as
#' \deqn{P(D = 0 \mid x)\, P(Y \le c \mid D = 0, x)}
#' for `"ltfu"` and as
#' \deqn{\int_{-\infty}^c P(D = 0 \mid Y = y, x)\, dF(y \mid x)}
#' for `"dependent_ae"`.
#'
#' If success means being *above* a cutoff, reverse the sign of the outcome in both
#' models and use the negative cutoff.
#'
#' @section Limitations:
#' * Clustered standard errors, with `vcov = ~site` in `avg_comparisons()`, need an
#'   `ice_fit` from `glm()` and the cluster variable in the data of both models.
#' * Avoid `type = "dependent_ae"` with a `cont_fit` that uses a `window`.
#'
#' @return An object of class `two_part_responder`, with methods for `predict()`,
#'   `coef()`, `vcov()` and `summary()`.
#' @seealso `vignette("composite-endpoints")` for a worked example,
#'   `vignette("intercurrent-events")` for an illustrated explanation,
#'   `vignette("composite-theory")` for derivations.
#' @examples
#' # Success: HbA1c of 7.0 or lower without rescue medication
#' event <- glm(rescue ~ arm + baseline, family = binomial, data = diabetes_trial)
#' outcome <- cppo(
#'   hba1c ~ arm + baseline,
#'   data = subset(diabetes_trial, rescue == 0),
#'   cutoff = 7
#' )
#' success <- two_part_responder(event, outcome, type = "ltfu")
#'
#' if (requireNamespace("marginaleffects", quietly = TRUE)) {
#'   marginaleffects::avg_comparisons(success, variables = "arm")
#' }
#'
#' # Success: HbA1c of 7.0 or lower without hypoglycemia
#' event <- glm(hypo ~ arm + baseline + hba1c, family = binomial, data = diabetes_trial)
#' outcome <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
#' success <- two_part_responder(event, outcome, type = "dependent_ae")
#'
#' if (requireNamespace("marginaleffects", quietly = TRUE)) {
#'   marginaleffects::avg_comparisons(success, variables = "arm")
#' }
#' @export
two_part_responder <- function(
  ice_fit,
  cont_fit,
  cutoff = cont_fit$cutoff,
  type = c("ltfu", "dependent_ae"),
  y_var = NULL,
  n_quad = 24L
) {
  type <- match.arg(type)
  if (!inherits(cont_fit, "cppo")) {
    rlang::abort("`cont_fit` must be a fitted `cppo` object.")
  }

  ice_coef <- tryCatch(stats::coef(ice_fit), error = function(e) NULL)
  if (is.null(ice_coef) || !is.numeric(ice_coef)) {
    rlang::abort("`ice_fit` must support `stats::coef()`.")
  }
  ice_vcov <- tryCatch(stats::vcov(ice_fit), error = function(e) NULL)
  if (is.null(ice_vcov) || !is.matrix(ice_vcov)) {
    rlang::abort("`ice_fit` must support `stats::vcov()`.")
  }
  if (anyNA(ice_coef)) {
    rlang::abort("`ice_fit` contains rank-deficient (`NA`) coefficients.")
  }

  if (!is.null(cutoff)) {
    if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff)) {
      rlang::abort("`cutoff` must be `NULL` or a single finite numeric value.")
    }
    cutoff <- as.numeric(cutoff)
  }

  if (!is.numeric(n_quad) || length(n_quad) != 1L || !is.finite(n_quad) ||
      n_quad < 2 || n_quad != floor(n_quad)) {
    rlang::abort("`n_quad` must be a single integer >= 2.")
  }
  n_quad <- as.integer(n_quad)

  ice_formula <- tryCatch(stats::formula(ice_fit), error = function(e) NULL)
  ice_vars <- if (!is.null(ice_formula)) {
    if (length(ice_formula) == 3L) all.vars(ice_formula[[3L]]) else all.vars(ice_formula)
  } else {
    character(0L)
  }

  if (type == "dependent_ae") {
    if (is.null(y_var)) {
      cont_resp_vars <- all.vars(cont_fit$design$lhs)
      if (length(cont_resp_vars) == 1L && cont_resp_vars %in% ice_vars) {
        y_var <- cont_resp_vars
      } else {
        rlang::abort(
          "`y_var` must be specified for `type = 'dependent_ae'` when it cannot be uniquely inferred from `cont_fit` and `ice_fit`."
        )
      }
    }
    if (!is.character(y_var) || length(y_var) != 1L || !nzchar(y_var)) {
      rlang::abort("`y_var` must be a single non-empty character string.")
    }
  }

  ice_nms <- names(ice_coef)
  if (is.null(ice_nms)) {
    ice_nms <- paste0("b", seq_along(ice_coef))
  }
  cont_coef <- stats::coef(cont_fit)
  cont_nms <- names(cont_coef)

  joint_coef <- c(
    stats::setNames(as.numeric(ice_coef), paste0("ice:", ice_nms)),
    stats::setNames(as.numeric(cont_coef), paste0("cont:", cont_nms))
  )

  # Full-population data from ice_fit (critical for LTFU where cont_fit is D==0 subset)
  data_full <- cppo_extract_fit_data(ice_fit)
  mf_full <- tryCatch(stats::model.frame(ice_fit), error = function(e) data_full)
  terms_full <- tryCatch(stats::terms(ice_fit), error = function(e) cont_fit$terms)

  cppo_check_two_part_type(type, ice_fit, cont_fit, ice_vars = ice_vars, ice_data = data_full)

  pred_vars <- unique(c(
    setdiff(ice_vars, if (type == "dependent_ae") y_var else character(0L)),
    cont_fit$design$all_pred_vars
  ))

  structure(
    list(
      ice_fit = ice_fit,
      cont_fit = cont_fit,
      cutoff = cutoff,
      type = type,
      y_var = y_var,
      n_quad = n_quad,
      coefficients = joint_coef,
      p_ice = length(ice_coef),
      p_cont = length(cont_coef),
      ice_names = ice_nms,
      cont_names = cont_nms,
      pred_vars = pred_vars,
      data = data_full,
      model = mf_full,
      terms = terms_full,
      formula = if (!is.null(ice_formula)) ice_formula else cont_fit$formula,
      nobs = nrow(data_full)
    ),
    class = "two_part_responder"
  )
}

#' @export
coef.two_part_responder <- function(object, ...) {
  object$coefficients
}

#' @export
vcov.two_part_responder <- function(
  object,
  type = NULL,
  cluster = NULL,
  cadjust = NULL,
  fix = TRUE,
  ...
) {
  if (!is.null(cluster)) {
    return(cppo_two_part_cluster_vcov(object, cluster, type = type, cadjust = cadjust, fix = fix))
  }

  V_cont <- stats::vcov(object$cont_fit, type = type, cadjust = cadjust, ...)
  if (!is.null(type) && type %in% c("HC0", "HC1") && inherits(object$ice_fit, "glm")) {
    V_ice <- cppo_glm_hc_vcov(object$ice_fit, type = type)
  } else {
    V_ice <- stats::vcov(object$ice_fit)
  }

  p1 <- object$p_ice
  p2 <- object$p_cont
  P <- p1 + p2
  V <- matrix(0.0, nrow = P, ncol = P)
  V[seq_len(p1), seq_len(p1)] <- V_ice
  V[(p1 + 1L):P, (p1 + 1L):P] <- V_cont
  nms <- names(object$coefficients)
  dimnames(V) <- list(nms, nms)
  V
}

#' @export
predict.two_part_responder <- function(
  object,
  newdata = NULL,
  cutoff = object$cutoff,
  type = c("response", "prob"),
  ...
) {
  type <- match.arg(type)
  if (is.null(cutoff)) {
    rlang::abort("`cutoff` must be supplied in `two_part_responder()` or `predict()`.")
  }
  if (!is.numeric(cutoff) || length(cutoff) < 1L || any(!is.finite(cutoff))) {
    rlang::abort("`cutoff` must be a finite numeric scalar or vector.")
  }
  cutoff <- as.numeric(cutoff)

  if (is.null(newdata)) {
    newdata <- object$data
  } else if (!is.data.frame(newdata)) {
    newdata <- as.data.frame(newdata)
  }
  n_new <- nrow(newdata)

  if (object$type == "ltfu") {
    p_ice <- as.numeric(stats::predict(
      object$ice_fit,
      newdata = newdata,
      type = "response"
    ))
    p_no_ice <- 1.0 - p_ice
    F_c <- stats::predict(
      object$cont_fit,
      newdata = newdata,
      type = "cdf",
      cutoff = cutoff
    )
    if (is.matrix(F_c)) {
      res <- F_c * p_no_ice
      colnames(res) <- colnames(F_c)
      return(res)
    }
    return(as.numeric(p_no_ice * F_c))
  }

  # type == "dependent_ae": Gauss-Legendre integration over y <= cutoff
  cf <- object$cont_fit
  cppo_warn_cutoff_range(cf, cutoff)
  ks <- cf$knot_spec
  L_k <- ks$boundary[1L]
  U_k <- ks$boundary[2L]
  y_var <- object$y_var

  des_new <- cppo_predict_design(cf, newdata)
  eval_lin <- cppo_eval_lp_W(cf, des_new$X_lp, des_new$Z)
  lp <- eval_lin$lp
  W <- eval_lin$W

  # Boundary mass at L_k
  ev_L <- cppo_eval_ispline(L_k, ks)$It
  F_L <- stats::plogis(lp + as.numeric(W %*% ev_L[1L, ]))
  nd_L <- newdata
  nd_L[[y_var]] <- rep(L_k, n_new)
  p_no_ice_L <- 1.0 - as.numeric(stats::predict(
    object$ice_fit,
    newdata = nd_L,
    type = "response"
  ))

  out_mat <- matrix(NA_real_, nrow = n_new, ncol = length(cutoff))
  out_win <- rep(FALSE, length(cutoff))
  if (!is.null(cf$window)) {
    out_win <- (cutoff < cf$window[1L]) | (cutoff > cf$window[2L])
    if (any(out_win)) {
      rlang::warn(paste0(
        "Requested `cutoff` value(s) outside the fitted window [",
        format(cf$window[1L]), ", ", format(cf$window[2L]),
        "] are unidentified and returned as NA."
      ))
    }
  }

  for (m in seq_along(cutoff)) {
    c_val <- cutoff[m]
    if (out_win[m]) {
      next
    }
    if (c_val <= L_k) {
      # Only mass at/below L_k, where the fitted distribution function is constant
      nd_c <- newdata
      nd_c[[y_var]] <- rep(c_val, n_new)
      p_no_ice_c <- 1.0 - as.numeric(stats::predict(
        object$ice_fit,
        newdata = nd_c,
        type = "response"
      ))
      out_mat[, m] <- p_no_ice_c * F_L
      next
    }

    c_hi <- min(c_val, U_k)
    q_rule <- cppo_composite_gl(L_k, c_hi, interior = ks$interior, n_total = object$n_quad)
    y_q <- q_rule$nodes
    wt_q <- q_rule$weights
    n_q <- length(y_q)

    ev_q <- cppo_eval_ispline(y_q, ks)
    H_q <- lp + tcrossprod(W, ev_q$It)
    hp_q <- tcrossprod(W, ev_q$M)
    f_q <- stats::plogis(H_q) * stats::plogis(-H_q) * hp_q

    # Replicate newdata across quadrature nodes for a single vectorized predict call
    idx_rep <- rep(seq_len(n_new), times = n_q)
    nd_q <- newdata[idx_rep, , drop = FALSE]
    nd_q[[y_var]] <- rep(y_q, each = n_new)
    p_ice_q <- as.numeric(stats::predict(
      object$ice_fit,
      newdata = nd_q,
      type = "response"
    ))
    p_no_ice_q <- matrix(1.0 - p_ice_q, nrow = n_new, ncol = n_q)

    val <- p_no_ice_L * F_L + as.numeric((p_no_ice_q * f_q) %*% wt_q)

    # Upper tail mass if c_val > U_k (unwindowed)
    if (c_val > U_k) {
      ev_U <- cppo_eval_ispline(U_k, ks)$It
      S_U <- stats::plogis(-(lp + as.numeric(W %*% ev_U[1L, ])))
      nd_U <- newdata
      nd_U[[y_var]] <- rep(U_k, n_new)
      p_no_ice_U <- 1.0 - as.numeric(stats::predict(
        object$ice_fit,
        newdata = nd_U,
        type = "response"
      ))
      val <- val + p_no_ice_U * S_U
    }

    out_mat[, m] <- val
  }

  if (length(cutoff) == 1L) {
    return(as.numeric(out_mat[, 1L]))
  }
  colnames(out_mat) <- paste0("y=", format(cutoff))
  out_mat
}

#' @export
nobs.two_part_responder <- function(object, ...) {
  object$nobs
}

#' @export
formula.two_part_responder <- function(x, ...) {
  x$formula
}

#' @export
terms.two_part_responder <- function(x, ...) {
  x$terms
}

#' @export
model.frame.two_part_responder <- function(formula, ...) {
  formula$model
}

#' @export
print.two_part_responder <- function(x, ...) {
  cat("Two-Part Composite Responder Model (", x$type, ")\n", sep = "")
  cat("Cutoff:        ", if (is.null(x$cutoff)) "<none>" else format(x$cutoff), "\n", sep = "")
  cat("ICE params:    ", x$p_ice, " | CPPO params: ", x$p_cont, "\n", sep = "")
  cat("Population n:  ", x$nobs, " | Continuous n: ", stats::nobs(x$cont_fit), "\n", sep = "")
  if (x$type == "dependent_ae") {
    cat("Quadrature:    ", x$n_quad, "-point Gauss-Legendre over `", x$y_var, "`\n", sep = "")
  }
  invisible(x)
}

#' @export
summary.two_part_responder <- function(object, ...) {
  V <- stats::vcov(object, ...)
  est <- stats::coef(object)
  se <- sqrt(pmax(0.0, diag(V)))
  z_val <- est / se
  p_val <- 2.0 * stats::pnorm(-abs(z_val))
  tab <- cbind(
    Estimate = est,
    `Std. Error` = se,
    `z value` = z_val,
    `Pr(>|z|)` = p_val
  )
  structure(
    list(
      type = object$type,
      cutoff = object$cutoff,
      p_ice = object$p_ice,
      p_cont = object$p_cont,
      nobs = object$nobs,
      nobs_cont = stats::nobs(object$cont_fit),
      y_var = object$y_var,
      n_quad = object$n_quad,
      coefficients = tab,
      ice_table = tab[seq_len(object$p_ice), , drop = FALSE],
      cont_lp_table = tab[(object$p_ice + 1L):(object$p_ice + object$cont_fit$P_lp), , drop = FALSE]
    ),
    class = "summary.two_part_responder"
  )
}

#' @export
print.summary.two_part_responder <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  ...
) {
  cat("Two-Part Composite Responder Summary (", x$type, ")\n", sep = "")
  cat("Cutoff: ", if (is.null(x$cutoff)) "<none>" else format(x$cutoff),
      " | Population n: ", x$nobs,
      " | Continuous n: ", x$nobs_cont, "\n", sep = "")
  cat("\nICE model coefficients:\n")
  stats::printCoefmat(x$ice_table, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  cat("\nContinuous CPPO linear predictor coefficients:\n")
  stats::printCoefmat(x$cont_lp_table, digits = digits, P.values = TRUE, has.Pvalue = TRUE)
  invisible(x)
}

# ---- insight & marginaleffects delayed S3 methods for two_part_responder ----

#' @exportS3Method insight::find_formula
find_formula.two_part_responder <- function(x, ...) {
  out <- list(
    conditional = x$cont_fit$formula,
    ice = x$formula
  )
  if (!is.null(x$cont_fit$non_po)) {
    out$non_po <- x$cont_fit$non_po
  }
  structure(out, class = c("insight_formula", "list"))
}

#' @exportS3Method insight::find_predictors
find_predictors.two_part_responder <- function(
  x,
  effects = "fixed",
  component = "all",
  flatten = FALSE,
  ...
) {
  if (isTRUE(flatten)) {
    return(x$pred_vars)
  }
  list(conditional = x$pred_vars)
}

#' @exportS3Method insight::find_response
find_response.two_part_responder <- function(x, combine = TRUE, ...) {
  find_response.cppo(x$cont_fit, combine = combine, ...)
}

#' @exportS3Method insight::get_data
get_data.two_part_responder <- function(x, ...) {
  cppo_clean_get_data(x$data)
}

#' @exportS3Method insight::get_parameters
get_parameters.two_part_responder <- function(x, ...) {
  data.frame(
    Parameter = names(x$coefficients),
    Estimate = unname(as.numeric(x$coefficients)),
    stringsAsFactors = FALSE
  )
}

#' @exportS3Method insight::get_varcov
get_varcov.two_part_responder <- function(x, vcov = NULL, vcov_args = NULL, ...) {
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
      # Unlike "HC0", "cluster" is an error if no cluster variable was given
      return(stats::vcov(x, type = "cluster", cluster = cl, cadjust = TRUE))
    }
    if (v_low == "model") {
      return(stats::vcov(x, type = "model"))
    }
    if (v_low == "unconditional") {
      return(stats::vcov(x, type = "unconditional"))
    }
    rlang::abort(paste0(
      "Unsupported `vcov` specification `", vcov,
      "` for `two_part_responder` (supported: 'unconditional', 'model', 'HC0', 'HC1', or cluster formula `~ id` / `~ a + b`)."
    ))
  }
  stats::vcov(x)
}

#' @exportS3Method insight::model_info
model_info.two_part_responder <- function(x, ...) {
  list(
    is_binomial = TRUE,
    is_bernoulli = TRUE,
    is_count = FALSE,
    is_poisson = FALSE,
    is_negbin = FALSE,
    is_beta = FALSE,
    is_logit = TRUE,
    is_probit = FALSE,
    is_censored = any(x$cont_fit$obs_type %in% c(1L, 2L, 3L)),
    is_truncated = FALSE,
    is_survival = FALSE,
    is_linear = FALSE,
    is_ordinal = FALSE,
    is_cumulative = FALSE,
    is_multinomial = FALSE,
    is_categorical = FALSE,
    is_mixed = FALSE,
    is_multivariate = FALSE,
    is_bayesian = FALSE,
    is_gam = FALSE,
    link_function = "logit",
    family = "binomial",
    n_obs = x$nobs
  )
}

#' @exportS3Method marginaleffects::get_coef
get_coef.two_part_responder <- function(model, ...) {
  stats::coef(model)
}

#' @exportS3Method marginaleffects::set_coef
set_coef.two_part_responder <- function(model, coefs, ...) {
  if (!is.numeric(coefs)) {
    rlang::abort("`coefs` must be a numeric vector.")
  }
  old_nms <- names(model$coefficients)
  if (length(coefs) == length(old_nms)) {
    if (is.null(names(coefs)) || identical(names(coefs), old_nms)) {
      new_full <- stats::setNames(as.numeric(coefs), old_nms)
    } else if (all(old_nms %in% names(coefs))) {
      new_full <- stats::setNames(as.numeric(coefs[old_nms]), old_nms)
    } else {
      rlang::abort("`coefs` names do not match `coef(model)`.")
    }
  } else if (!is.null(names(coefs)) && all(names(coefs) %in% old_nms)) {
    new_full <- model$coefficients
    new_full[names(coefs)] <- as.numeric(coefs)
  } else {
    rlang::abort("`coefs` names or length do not match `coef(model)`.")
  }

  model$coefficients <- new_full
  p1 <- model$p_ice
  p2 <- model$p_cont
  ice_new <- stats::setNames(as.numeric(new_full[seq_len(p1)]), model$ice_names)
  cont_new <- stats::setNames(as.numeric(new_full[(p1 + 1L):(p1 + p2)]), model$cont_names)
  model$ice_fit <- cppo_set_submodel_coef(model$ice_fit, ice_new)
  model$cont_fit <- set_coef.cppo(model$cont_fit, cont_new)
  model
}

#' @exportS3Method marginaleffects::get_vcov
get_vcov.two_part_responder <- function(model, vcov = NULL, ...) {
  if (isFALSE(vcov)) {
    return(NULL)
  }
  if (is.null(vcov) || isTRUE(vcov)) {
    return(stats::vcov(model))
  }
  get_varcov.two_part_responder(model, vcov = vcov, ...)
}

#' @exportS3Method marginaleffects::get_predict
get_predict.two_part_responder <- function(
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
  pred <- do.call(
    stats::predict,
    c(list(object = model, newdata = newdata, type = "response"), dots)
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
