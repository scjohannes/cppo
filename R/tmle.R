# Decode a binary treatment column into 0/1 indicator plus counterfactual values
# preserving the original column type/levels for predict(newdata).
cppo_decode_binary_trt <- function(x, trt_name) {
  if (anyNA(x)) {
    rlang::abort(paste0("Treatment column `", trt_name, "` contains missing values."))
  }
  if (is.factor(x)) {
    levs <- levels(droplevels(x))
    if (length(levs) != 2L) {
      rlang::abort(paste0(
        "Treatment column `", trt_name, "` must have exactly 2 levels (found ",
        length(levs), ")."
      ))
    }
    full_levs <- levels(x)
    A <- as.integer(x == levs[2L])
    val0 <- factor(rep(levs[1L], length(x)), levels = full_levs)
    val1 <- factor(rep(levs[2L], length(x)), levels = full_levs)
    return(list(A = A, val0 = val0, val1 = val1, labels = levs))
  }
  if (is.logical(x)) {
    if (length(unique(x)) != 2L) {
      rlang::abort(paste0("Treatment column `", trt_name, "` must contain both TRUE and FALSE."))
    }
    return(list(
      A = as.integer(x),
      val0 = rep(FALSE, length(x)),
      val1 = rep(TRUE, length(x)),
      labels = c("FALSE", "TRUE")
    ))
  }
  if (is.character(x)) {
    u <- sort(unique(x))
    if (length(u) != 2L) {
      rlang::abort(paste0(
        "Treatment column `", trt_name, "` must have exactly 2 unique values (found ",
        length(u), ")."
      ))
    }
    return(list(
      A = as.integer(x == u[2L]),
      val0 = rep(u[1L], length(x)),
      val1 = rep(u[2L], length(x)),
      labels = u
    ))
  }
  if (is.numeric(x)) {
    u <- sort(unique(x))
    if (length(u) != 2L) {
      rlang::abort(paste0(
        "Treatment column `", trt_name, "` must have exactly 2 unique values (found ",
        length(u), ")."
      ))
    }
    return(list(
      A = as.integer(x == u[2L]),
      val0 = rep(u[1L], length(x)),
      val1 = rep(u[2L], length(x)),
      labels = as.character(u)
    ))
  }
  rlang::abort(paste0("Unsupported type for treatment column `", trt_name, "`."))
}

# Construct observed binary responder indicator S_i = I(Y_i <= cutoff & D_i == 0)
cppo_observed_responder <- function(object, data, cutoff, ice_var = NULL) {
  n <- nrow(data)
  is_tp <- inherits(object, "two_part_responder")
  cont_fit <- if (is_tp) object$cont_fit else object

  # Determine intercurrent event indicator D_i (1 = ICE occurred, 0 = ICE-free)
  D <- rep(0L, n)
  if (!is.null(ice_var)) {
    if (!is.character(ice_var) || length(ice_var) != 1L || !ice_var %in% names(data)) {
      rlang::abort(paste0("`ice_var` (`", ice_var, "`) not found in `data`."))
    }
    d_raw <- data[[ice_var]]
    if (anyNA(d_raw)) {
      rlang::abort(paste0("`ice_var` (`", ice_var, "`) must not contain missing values."))
    }
    if (is.logical(d_raw)) {
      D <- as.integer(d_raw)
    } else if (is.numeric(d_raw) && all(d_raw %in% c(0, 1))) {
      D <- as.integer(d_raw)
    } else {
      rlang::abort(paste0("`ice_var` (`", ice_var, "`) must be binary 0/1 or logical."))
    }
  } else if (is_tp) {
    ice_f <- tryCatch(stats::formula(object$ice_fit), error = function(e) NULL)
    if (!is.null(ice_f) && length(ice_f) == 3L) {
      d_raw <- tryCatch(
        eval(ice_f[[2L]], envir = data, enclos = environment(ice_f)),
        error = function(e) NULL
      )
      if (!is.null(d_raw) && length(d_raw) == n && !anyNA(d_raw)) {
        if (is.logical(d_raw) || (is.numeric(d_raw) && all(d_raw %in% c(0, 1)))) {
          D <- as.integer(d_raw)
        }
      }
    }
  }

  # Evaluate continuous outcome Y_i in data for D == 0 subjects
  lhs_expr <- cont_fit$design$lhs
  y_raw <- tryCatch(
    eval(lhs_expr, envir = data, enclos = cont_fit$design$main_env),
    error = function(e) NULL
  )
  if (is.null(y_raw)) {
    if (!is_tp && nrow(data) == cont_fit$nobs) {
      y_raw <- stats::model.response(cont_fit$model)
    } else {
      rlang::abort(paste0(
        "Could not evaluate outcome `", deparse1(lhs_expr), "` in `data`."
      ))
    }
  }

  S <- rep(NA_real_, n)
  S[D == 1L] <- 0.0

  idx0 <- which(D == 0L)
  if (length(idx0) > 0L) {
    y_sub <- if (is.matrix(y_raw) && !inherits(y_raw, c("cppo_cens", "Surv"))) {
      y_raw[idx0, , drop = FALSE]
    } else {
      y_raw[idx0]
    }
    if (any(is.na(y_sub))) {
      rlang::abort(
        "Missing outcome `Y` found among ICE-free (`D == 0`) observations; cannot determine observed binary responder status."
      )
    }
    parsed <- cppo_parse_response(y_sub, window = NULL)
    s0 <- rep(NA_real_, length(idx0))
    for (k in seq_along(idx0)) {
      ot <- parsed$obs_type[k]
      if (ot == 0L) {
        s0[k] <- as.numeric(parsed$a[k] <= cutoff)
      } else if (ot == 1L) {
        if (parsed$b[k] <= cutoff) {
          s0[k] <- 1.0
        }
      } else if (ot == 2L) {
        if (parsed$a[k] > cutoff) {
          s0[k] <- 0.0
        }
      } else if (ot == 3L) {
        if (parsed$b[k] <= cutoff) {
          s0[k] <- 1.0
        } else if (parsed$a[k] > cutoff) {
          s0[k] <- 0.0
        }
      }
    }
    if (anyNA(s0)) {
      rlang::abort(paste0(
        "Some censored observations straddle `cutoff = ", format(cutoff),
        "`, making observed binary responder status `I(Y <= cutoff)` unidentified."
      ))
    }
    S[idx0] <- s0
  }

  S
}

#' Check a risk difference against the observed responders
#'
#' Compares the risk difference from a [cppo()] or [two_part_responder()] model with
#' one that is corrected to fit the observed yes/no responses. If the two differ by
#' much more than chance would explain, the model is probably wrong at the cutoff.
#'
#' The corrected estimate does not rely on proportional odds. In exchange, it loses
#' the precision gained from the measured values and is about as precise as a
#' logistic regression. Treat it as a check and not as a replacement.
#'
#' @param object A fitted [cppo()] or [two_part_responder()] model.
#' @param trt Name of the treatment variable, which must have two values. The second
#'   level is compared with the first.
#' @param cutoff The cutoff. By default, the one used in `object`.
#' @param data The data to use. By default, the data `object` was fitted to.
#' @param ice_var Name of the event variable (1 = event) for composite endpoints.
#'   Found automatically for [two_part_responder()] models.
#' @param ps_fit For observational studies, a model for the probability of treatment
#'   given covariates, such as `glm(treated ~ age, family = binomial)`. Not needed in
#'   randomized trials with a constant allocation ratio.
#'
#' @details
#' The method is targeted maximum likelihood estimation (TMLE, van der Laan and Rubin
#' 2006) with one logistic update per treatment arm. In a randomized trial
#' without missing outcomes, the corrected estimate is consistent even if `object` is
#' misspecified. Its standard error assumes independent patients. With `ps_fit`,
#' it is consistent if either `object` or `ps_fit` is correct.
#'
#' As a rough guide to the size of chance differences, the standard error of the
#' difference is about `sqrt(se_tmle^2 - se_model^2)`, where `se_model` comes from
#' `marginaleffects::avg_comparisons()`.
#'
#' Every patient must be known to be a responder or not. The function stops if a
#' censored outcome could lie on either side of the cutoff.
#'
#' @return An object of class `tmle_responder`. Its most useful elements are
#'   `rd_tmle`, `se_tmle`, `ci_lower` and `ci_upper` (the corrected risk difference
#'   with its 95% confidence interval), `rd_plugin` (the estimate from `object`) and
#'   `diff_vs_plugin` (corrected minus original).
#' @references
#' van der Laan MJ, Rubin D (2006). Targeted maximum likelihood learning.
#' *International Journal of Biostatistics* 2(1). \doi{10.2202/1557-4679.1043}
#' @seealso `vignette("composite-endpoints")`, `vignette("composite-theory")`
#' @examples
#' # One odds ratio fits HbA1c well ...
#' fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
#' tmle_responder(fit, trt = "arm")
#'
#' # ... but not fasting glucose, where the gap is larger
#' fit <- cppo(glucose ~ arm + baseline, data = diabetes_trial, cutoff = 7)
#' tmle_responder(fit, trt = "arm")
#' @export
tmle_responder <- function(
  object,
  trt,
  cutoff = object$cutoff,
  data = NULL,
  ice_var = NULL,
  ps_fit = NULL
) {
  if (!inherits(object, c("cppo", "two_part_responder"))) {
    rlang::abort("`object` must be a fitted `cppo` or `two_part_responder` object.")
  }
  if (!is.character(trt) || length(trt) != 1L || !nzchar(trt)) {
    rlang::abort("`trt` must be a single character string naming the binary treatment column.")
  }
  if (is.null(cutoff) || !is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff)) {
    rlang::abort("`cutoff` must be a single finite numeric value.")
  }
  cutoff <- as.numeric(cutoff)

  if (is.null(data)) {
    data <- object$data
  }
  if (!is.data.frame(data) || nrow(data) < 2L) {
    rlang::abort("`data` must be a data frame with at least 2 rows.")
  }
  if (!trt %in% names(data)) {
    rlang::abort(paste0("Treatment variable `", trt, "` not found in `data`."))
  }

  n <- nrow(data)
  dec <- cppo_decode_binary_trt(data[[trt]], trt)
  A <- dec$A

  # Observed binary responder indicator S_i = I(Y_i <= cutoff & D_i == 0)
  S <- cppo_observed_responder(object, data = data, cutoff = cutoff, ice_var = ice_var)

  # Initial predictions Q^0(1, X0) and Q^0(0, X0)
  dat1 <- data
  dat1[[trt]] <- dec$val1
  dat0 <- data
  dat0[[trt]] <- dec$val0

  if (inherits(object, "cppo")) {
    Q1_raw <- as.numeric(stats::predict(object, newdata = dat1, type = "cdf", cutoff = cutoff))
    Q0_raw <- as.numeric(stats::predict(object, newdata = dat0, type = "cdf", cutoff = cutoff))
  } else {
    Q1_raw <- as.numeric(stats::predict(object, newdata = dat1, cutoff = cutoff))
    Q0_raw <- as.numeric(stats::predict(object, newdata = dat0, cutoff = cutoff))
  }
  if (anyNA(Q1_raw) || anyNA(Q0_raw)) {
    rlang::abort("Initial predictions contain `NA` (check whether `cutoff` lies inside the fitted window).")
  }

  eps_q <- 1e-6
  Q1_0 <- pmin(pmax(Q1_raw, eps_q), 1.0 - eps_q)
  Q0_0 <- pmin(pmax(Q0_raw, eps_q), 1.0 - eps_q)
  QA_0 <- ifelse(A == 1L, Q1_0, Q0_0)

  psi1_plugin <- mean(Q1_raw)
  psi0_plugin <- mean(Q0_raw)
  rd_plugin <- psi1_plugin - psi0_plugin

  # Propensity score g(X0) = P(A = 1 | X0)
  if (is.null(ps_fit)) {
    g_raw <- rep(mean(A), n)
    ps_source <- "empirical (RCT)"
  } else {
    g_raw <- as.numeric(stats::predict(ps_fit, newdata = data, type = "response"))
    if (length(g_raw) != n || any(!is.finite(g_raw))) {
      rlang::abort("`ps_fit` predictions must be finite numeric of length `nrow(data)`.")
    }
    ps_source <- "ps_fit"
  }
  g_hat <- pmin(pmax(g_raw, 1e-4), 1.0 - 1e-4)

  # 1-step arm-specific logistic fluctuation solving EIF for both arms and RD
  H1 <- A / g_hat
  H0 <- -(1.0 - A) / (1.0 - g_hat)
  logit_QA0 <- stats::qlogis(QA_0)

  fluc_df <- data.frame(S = S, H1 = H1, H0 = H0, off = logit_QA0)
  fluc_fit <- suppressWarnings(stats::glm(
    S ~ -1 + H1 + H0 + offset(off),
    data = fluc_df,
    family = stats::quasibinomial(),
    control = stats::glm.control(epsilon = 1e-12, maxit = 50L)
  ))
  eps_hat <- stats::coef(fluc_fit)
  eps_hat[is.na(eps_hat)] <- 0.0
  eps1 <- unname(eps_hat["H1"])
  eps0 <- unname(eps_hat["H0"])

  Q1_star <- stats::plogis(stats::qlogis(Q1_0) + eps1 / g_hat)
  Q0_star <- stats::plogis(stats::qlogis(Q0_0) - eps0 / (1.0 - g_hat))
  QA_star <- ifelse(A == 1L, Q1_star, Q0_star)

  psi1_tmle <- mean(Q1_star)
  psi0_tmle <- mean(Q0_star)
  rd_tmle <- psi1_tmle - psi0_tmle

  # Exact EIF-based inference
  D1 <- (A / g_hat) * (S - Q1_star) + (Q1_star - psi1_tmle)
  D0 <- ((1.0 - A) / (1.0 - g_hat)) * (S - Q0_star) + (Q0_star - psi0_tmle)
  eif_rd <- D1 - D0

  se1_tmle <- sqrt(stats::var(D1) / n)
  se0_tmle <- sqrt(stats::var(D0) / n)
  se_tmle <- sqrt(stats::var(eif_rd) / n)

  z_crit <- stats::qnorm(0.975)
  ci_lower <- rd_tmle - z_crit * se_tmle
  ci_upper <- rd_tmle + z_crit * se_tmle
  z_value <- if (se_tmle > 0) rd_tmle / se_tmle else NA_real_
  p_value <- if (is.finite(z_value)) 2.0 * stats::pnorm(-abs(z_value)) else NA_real_

  eif_score_mean <- mean((H1 + H0) * (S - QA_star))

  structure(
    list(
      rd_tmle = rd_tmle,
      se_tmle = se_tmle,
      ci_lower = ci_lower,
      ci_upper = ci_upper,
      z_value = z_value,
      p_value = p_value,
      psi1_tmle = psi1_tmle,
      psi0_tmle = psi0_tmle,
      se1_tmle = se1_tmle,
      se0_tmle = se0_tmle,
      rd_plugin = rd_plugin,
      psi1_plugin = psi1_plugin,
      psi0_plugin = psi0_plugin,
      diff_vs_plugin = rd_tmle - rd_plugin,
      epsilon = c(H1 = eps1, H0 = eps0),
      eif_rd = eif_rd,
      eif_score_mean = eif_score_mean,
      cutoff = cutoff,
      trt = trt,
      trt_labels = dec$labels,
      nobs = n,
      ps_source = ps_source
    ),
    class = "tmle_responder"
  )
}

#' @export
print.tmle_responder <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("TMLE Responder Sensitivity Check (1-step logistic fluctuation)\n")
  cat(
    "Treatment: ", x$trt, " (", x$trt_labels[2L], " vs ", x$trt_labels[1L], ")",
    " | Cutoff: ", format(x$cutoff),
    " | n: ", x$nobs,
    " | PS: ", x$ps_source, "\n",
    sep = ""
  )
  cat("\n")
  tab <- data.frame(
    Estimator = c("TMLE (fluctuated)", "Plug-in g-comp"),
    `P(S=1|A=1)` = c(x$psi1_tmle, x$psi1_plugin),
    `P(S=1|A=0)` = c(x$psi0_tmle, x$psi0_plugin),
    RD = c(x$rd_tmle, x$rd_plugin),
    SE = c(x$se_tmle, NA_real_),
    `CI_low` = c(x$ci_lower, NA_real_),
    `CI_high` = c(x$ci_upper, NA_real_),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  print(tab, digits = digits, row.names = FALSE)
  cat(
    "\nDifference (TMLE - plug-in): ",
    formatC(x$diff_vs_plugin, digits = digits, format = "f"),
    " | EIF score residual: ", formatC(x$eif_score_mean, digits = 2L, format = "e"),
    "\n",
    sep = ""
  )
  cat(
    "Note: TMLE uses only responder status at cutoff = ", format(x$cutoff),
    ", so it lacks the precision from continuous-Y borrowing.\n",
    "A gap well beyond sampling noise suggests that the model is biased there.\n",
    sep = ""
  )
  invisible(x)
}
