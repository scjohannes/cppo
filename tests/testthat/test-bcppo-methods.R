# S3 methods and ecosystem integration tests (insight, posterior, loo,
# marginaleffects) for bcppo(). Guarded by skip_if_no_stanli() + package checks.

skip_if_no_stanli <- function() {
  testthat::skip_if_not_installed("stanli")
  if (!isTRUE(stanli::stanli_available())) {
    testthat::skip("stanli precompiled runtime is not available")
  }
}

make_bcppo_methods_data <- function(n = 160L, seed = 601L) {
  set.seed(seed)
  trt <- rep(c(0, 1), length.out = n)
  x0 <- stats::rnorm(n, mean = 0, sd = 1)
  strata <- factor(rep(c("A", "B"), each = n / 2L))
  site <- factor(paste0("S", rep(seq_len(6L), length.out = n)))
  u_site <- seq(-0.6, 0.6, length.out = 6L)
  y <- 130 + 4.5 * trt - 2.5 * x0 + ifelse(strata == "B", 2.0, 0.0) +
    3.0 * u_site[as.integer(site)] + ifelse(trt == 1, 8.0, 5.5) * stats::rnorm(n)
  data.frame(
    y = y,
    trt = trt,
    x0 = x0,
    strata = strata,
    site = site
  )
}

test_that("coef, vcov, confint, fitted, print, summary, nobs, formula, terms, model.frame, logLik, bcppo_diagnostics, and cppo_ranef work on bcppo", {
  skip_if_no_stanli()

  dat <- make_bcppo_methods_data(n = 160L, seed = 602L)
  fit <- suppressWarnings(bcppo(
    y ~ trt + x0 + strata + (1 | site),
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 610L
  ))

  # coef()
  c_mean <- stats::coef(fit)
  c_med <- stats::coef(fit, type = "median")
  c_sum <- stats::coef(fit, summary = TRUE, prob = 0.8)
  expect_type(c_mean, "double")
  expect_identical(names(c_mean), colnames(fit$draws_theta))
  expect_equal(c_mean, colMeans(fit$draws_theta), tolerance = 1e-13)
  expect_equal(c_med, apply(fit$draws_theta, 2L, stats::median), tolerance = 1e-13)
  expect_true(is.matrix(c_sum))
  expect_identical(colnames(c_sum), c("Estimate", "Est.Error", "Q10", "Q90"))
  expect_true(all(c_sum[, "Q10"] <= c_sum[, "Q90"]))

  # vcov()
  V <- stats::vcov(fit)
  expect_equal(V, t(V), tolerance = 1e-13)
  expect_equal(V, stats::cov(fit$draws_theta), tolerance = 1e-13)
  expect_true(min(eigen(V, symmetric = TRUE, only.values = TRUE)$values) >= -1e-10)

  # confint()
  ci_all <- stats::confint(fit)
  expect_identical(dim(ci_all), c(fit$P, 2L))
  expect_identical(colnames(ci_all), c("2.5 %", "97.5 %"))
  expect_true(all(ci_all[, 1L] <= ci_all[, 2L]))
  ci_sub <- stats::confint(fit, parm = c("(Intercept)", "trt"), level = 0.9)
  expect_identical(rownames(ci_sub), c("(Intercept)", "trt"))
  expect_identical(colnames(ci_sub), c("5 %", "95 %"))
  ci_int <- stats::confint(fit, parm = 1:2)
  expect_identical(rownames(ci_int), colnames(fit$draws_theta)[1:2])
  expect_error(stats::confint(fit, parm = "not_a_param"), "Unknown parameter")

  # Standard generics
  expect_identical(stats::nobs(fit), nrow(dat))
  expect_identical(stats::formula(fit), y ~ trt + x0 + strata + (1 | site))
  expect_s3_class(stats::terms(fit), "terms")
  expect_true(is.data.frame(stats::model.frame(fit)))
  expect_identical(nrow(stats::model.frame(fit)), nrow(dat))

  ll <- stats::logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_true(is.finite(as.numeric(ll)))
  expect_true(is.finite(attr(ll, "lppd")))
  expect_identical(attr(ll, "nobs"), nrow(dat))

  # fitted()
  f_sum <- stats::fitted(fit)
  expect_true(is.matrix(f_sum))
  expect_identical(dim(f_sum), c(nrow(dat), 4L))
  expect_equal(f_sum, stats::predict(fit, type = "cdf"), tolerance = 1e-13)
  f_raw <- stats::fitted(fit, summary = FALSE, ndraws = 10L)
  expect_identical(dim(f_raw), c(10L, nrow(dat)))

  # print() & summary() & print.summary.bcppo()
  out_p <- capture.output(ret_p <- print(fit))
  expect_identical(ret_p, fit)
  expect_true(any(grepl("Bayesian Continuous Partial Proportional Odds", out_p)))
  expect_true(any(grepl("Random effects SD", out_p)))
  expect_true(any(grepl("Smoothing / non-PO SDs", out_p)))

  sm <- summary(fit, prob = 0.9)
  expect_s3_class(sm, "summary.bcppo")
  expect_true(is.data.frame(sm$re_table))
  expect_true(is.data.frame(sm$tau_table))
  out_s <- capture.output(ret_s <- print(sm))
  expect_identical(ret_s, sm)
  expect_true(any(grepl("Model Summary", out_s)))
  expect_true(any(grepl("MCMC Diagnostics", out_s)))

  # bcppo_diagnostics()
  dg <- bcppo_diagnostics(fit)
  expect_s3_class(dg, "bcppo_diagnostics")
  expect_identical(dg$chains, 2L)
  expect_identical(dg$ndraws, 500L)
  out_d <- capture.output(ret_d <- print(dg))
  expect_identical(ret_d, dg)
  expect_true(any(grepl("bcppo MCMC Diagnostics", out_d)))
  expect_error(bcppo_diagnostics(list()), "fitted `bcppo`")

  # cppo_ranef() on bcppo (summary = TRUE and summary = FALSE)
  re_sum <- cppo_ranef(fit, summary = TRUE, prob = 0.9)
  expect_named(re_sum, "site")
  expect_identical(dim(re_sum$site), c(nlevels(dat$site), 4L))
  expect_identical(colnames(re_sum$site), c("Estimate", "Est.Error", "Q5", "Q95"))
  expect_true(is.numeric(attr(re_sum, "sd")))
  expect_true(is.matrix(attr(re_sum, "sd_summary")))

  re_raw <- cppo_ranef(fit, summary = FALSE)
  expect_identical(dim(re_raw$site), c(500L, nlevels(dat$site)))
  expect_identical(dim(attr(re_raw, "sd")), c(500L, 1L))
})

test_that("predict.bcppo() handles all types, summary/raw, ndraws, re_form, multi-cutoff, NA rows, and window guards", {
  skip_if_no_stanli()

  dat <- make_bcppo_methods_data(n = 150L, seed = 603L)
  fit <- suppressWarnings(bcppo(
    y ~ trt + x0 + (1 | site),
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 611L
  ))
  nd <- dat[1:8, ]

  # 1. All prediction types with summary = FALSE & exact invariants
  p_cdf <- stats::predict(fit, newdata = nd, type = "cdf", summary = FALSE, ndraws = 30L)
  p_prob <- stats::predict(fit, newdata = nd, type = "prob", summary = FALSE, ndraws = 30L)
  p_resp <- stats::predict(fit, newdata = nd, type = "response", summary = FALSE, ndraws = 30L)
  p_surv <- stats::predict(fit, newdata = nd, type = "survival", summary = FALSE, ndraws = 30L)
  p_dens <- stats::predict(fit, newdata = nd, type = "density", summary = FALSE, ndraws = 30L)
  p_lp <- stats::predict(fit, newdata = nd, type = "lp", summary = FALSE, ndraws = 30L)

  expect_identical(dim(p_cdf), c(30L, nrow(nd)))
  expect_equal(p_cdf, p_prob, tolerance = 1e-14)
  expect_equal(p_cdf, p_resp, tolerance = 1e-14)
  expect_equal(p_cdf + p_surv, matrix(1.0, 30L, nrow(nd)), tolerance = 1e-14)
  expect_true(all(p_cdf >= 0.0 & p_cdf <= 1.0))
  expect_true(all(p_dens >= 0.0 & is.finite(p_dens)))
  # lp == -qlogis(cdf at anchor) on every single draw
  y0 <- fit$knot_spec$anchor
  p_cdf_y0 <- stats::predict(fit, newdata = nd, type = "cdf", cutoff = y0, summary = FALSE, ndraws = 30L)
  expect_equal(p_lp, -stats::qlogis(p_cdf_y0), ignore_attr = TRUE, tolerance = 1e-11)

  # y alias for cutoff
  p_y_alias <- stats::predict(fit, newdata = nd, type = "cdf", y = 132, summary = FALSE, draw_ids = 1:5)
  p_c_exact <- stats::predict(fit, newdata = nd, type = "cdf", cutoff = 132, summary = FALSE, draw_ids = 1:5)
  expect_equal(p_y_alias, p_c_exact, tolerance = 1e-15)

  # 2. Mean matches fine trapezoidal integral of survival on [L_k, U_k]
  m_draws <- stats::predict(fit, newdata = nd[1:3, ], type = "mean", summary = FALSE, draw_ids = 1:4)
  L_k <- fit$knot_spec$boundary[1L]
  U_k <- fit$knot_spec$boundary[2L]
  grid_y <- seq(L_k, U_k, length.out = 801L)
  dy <- grid_y[2L] - grid_y[1L]
  w_trap <- c(0.5, rep(1.0, length(grid_y) - 2L), 0.5) * dy
  S_arr <- stats::predict(fit, newdata = nd[1:3, ], type = "survival", cutoff = grid_y,
                          summary = FALSE, draw_ids = 1:4)
  for (s in 1:4) {
    m_trap <- L_k + as.numeric(S_arr[s, , ] %*% w_trap)
    expect_equal(m_draws[s, ], m_trap, tolerance = 1e-4)
  }

  # 3. Quantile inversion F(Q(p)) == p per draw & multi-prob summary data.frame
  q_draws <- stats::predict(fit, newdata = nd[1:4, ], type = "quantile", probs = 0.5,
                            summary = FALSE, draw_ids = 1:3)
  expect_identical(dim(q_draws), c(3L, 4L))
  for (i in 1:4) {
    if (is.finite(q_draws[1L, i])) {
      f_q <- stats::predict(fit, newdata = nd[i, , drop = FALSE], type = "cdf",
                            cutoff = q_draws[1L, i], summary = FALSE, draw_ids = 1L)
      expect_equal(as.numeric(f_q), 0.5, tolerance = 1e-8)
    }
  }
  q_multi_sum <- stats::predict(fit, newdata = nd[1:4, ], type = "quantile",
                                probs = c(0.25, 0.5, 0.75), summary = TRUE, ndraws = 40L)
  expect_true(is.data.frame(q_multi_sum))
  expect_identical(nrow(q_multi_sum), 12L)
  expect_true(all(c("rowid", "prob", "Estimate", "Est.Error", "Q2.5", "Q97.5") %in% names(q_multi_sum)))

  # 4. Multi-cutoff summary data.frame & 3D raw array + monotonicity
  cuts <- c(124, 130, 136)
  mc_arr <- stats::predict(fit, newdata = nd[1:5, ], type = "cdf", cutoff = cuts,
                           summary = FALSE, ndraws = 30L)
  expect_identical(dim(mc_arr), c(30L, 5L, 3L))
  expect_true(all(mc_arr[, , 1L] <= mc_arr[, , 2L] + 1e-12))
  expect_true(all(mc_arr[, , 2L] <= mc_arr[, , 3L] + 1e-12))
  mc_df <- stats::predict(fit, newdata = nd[1:5, ], type = "cdf", cutoff = cuts,
                          summary = TRUE, prob = 0.8, ndraws = 30L)
  expect_true(is.data.frame(mc_df))
  expect_identical(nrow(mc_df), 15L)
  expect_true(all(c("rowid", "cutoff", "Estimate", "Est.Error", "Q10", "Q90") %in% names(mc_df)))

  # 5. re_form = NULL vs re_form = NA and unseen group level
  nd_unseen <- nd[1:4, ]
  nd_unseen$site <- factor("S_UNSEEN", levels = c(levels(dat$site), "S_UNSEEN"))
  lp_cond <- stats::predict(fit, newdata = nd[1:4, ], type = "lp", re_form = NULL, summary = FALSE, draw_ids = 1:5)
  lp_marg <- stats::predict(fit, newdata = nd[1:4, ], type = "lp", re_form = NA, summary = FALSE, draw_ids = 1:5)
  lp_unseen <- stats::predict(fit, newdata = nd_unseen, type = "lp", re_form = NULL, summary = FALSE, draw_ids = 1:5)
  expect_equal(lp_unseen, lp_marg, tolerance = 1e-12)
  expect_false(isTRUE(all.equal(lp_cond, lp_marg)))

  # 6. NA rows in newdata are handled cleanly without crashing
  nd_na <- nd[1:4, ]
  nd_na$x0[2L] <- NA_real_
  nd_na$trt[4L] <- NA_real_
  p_na <- stats::predict(fit, newdata = nd_na, type = "cdf", summary = TRUE, ndraws = 30L)
  expect_identical(nrow(p_na), 4L)
  expect_true(all(is.finite(p_na[c(1L, 3L), "Estimate"])))
  expect_true(all(is.na(p_na[c(2L, 4L), "Estimate"])))

  # 7. Window guards (and fitted() fallback when cutoff = NULL)
  fit_win <- suppressWarnings(bcppo(
    y ~ trt + x0,
    data = dat,
    cutoff = NULL,
    window = c(122, 138),
    df = 5L,
    chains = 2L, iter_warmup = 200L, iter_sampling = 200L,
    parallel_chains = 1L, seed = 612L
  ))
  expect_error(stats::predict(fit_win, type = "mean"), "window")
  expect_warning(
    p_win_out <- stats::predict(fit_win, newdata = nd[1:4, ], type = "cdf",
                                cutoff = c(115, 130, 145), summary = FALSE, ndraws = 20L),
    "outside the fitted window"
  )
  expect_true(all(is.na(p_win_out[, , 1L])))
  expect_true(all(is.finite(p_win_out[, , 2L])))
  expect_true(all(is.na(p_win_out[, , 3L])))
  expect_warning(
    q_win_out <- stats::predict(fit_win, newdata = nd[1:3, ], type = "quantile",
                                probs = 0.0005, summary = FALSE, ndraws = 10L),
    "outside"
  )
  expect_true(all(is.na(q_win_out)))
  # fitted() on windowed model with cutoff = NULL falls back to lp
  expect_equal(
    stats::fitted(fit_win, ndraws = 20L),
    stats::predict(fit_win, type = "lp", ndraws = 20L),
    tolerance = 1e-13
  )
})

test_that("bcppo_log_lik() works on training data, newdata, re_form = NA, and loo::loo()", {
  skip_if_no_stanli()

  dat <- make_bcppo_methods_data(n = 150L, seed = 604L)
  fit <- suppressWarnings(bcppo(
    y ~ trt + x0 + (1 | site),
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 613L
  ))

  ll_train <- bcppo_log_lik(fit)
  expect_identical(dim(ll_train), c(500L, nrow(dat)))
  expect_true(all(is.finite(ll_train)))
  expect_identical(attr(ll_train, "active_idx"), seq_len(nrow(dat)))

  # newdata + NA response row + re_form = NA + ndraws
  nd <- dat[1:10, ]
  nd$y[3L] <- NA_real_
  ll_new <- bcppo_log_lik(fit, newdata = nd, re_form = NA, ndraws = 40L)
  expect_identical(dim(ll_new), c(40L, 10L))
  expect_true(all(is.na(ll_new[, 3L])))
  expect_true(all(is.finite(ll_new[, -3L])))

  # loo::loo() integration
  skip_if_not_installed("loo")
  loo_res <- suppressWarnings(loo::loo(ll_train))
  expect_s3_class(loo_res, "psis_loo")
  expect_true(is.finite(loo_res$estimates["elpd_loo", "Estimate"]))
})

test_that("insight, posterior, and marginaleffects integrations work natively on bcppo", {
  skip_if_no_stanli()

  dat <- make_bcppo_methods_data(n = 160L, seed = 605L)
  fit <- suppressWarnings(bcppo(
    y ~ trt + x0 + strata + (1 | site),
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 614L
  ))

  # 1. insight contract
  if (requireNamespace("insight", quietly = TRUE)) {
    ff <- insight::find_formula(fit)
    expect_true(all(c("conditional", "non_po") %in% names(ff)))
    expect_setequal(insight::find_predictors(fit, flatten = TRUE), c("trt", "x0", "strata", "site"))
    expect_identical(insight::find_response(fit), "y")
    expect_identical(nrow(insight::get_data(fit)), nrow(dat))
    expect_length(insight::get_response(fit), nrow(dat))
    expect_equal(insight::get_varcov(fit), stats::vcov(fit))
    expect_null(insight::get_statistic(fit))
    expect_identical(insight::n_obs(fit), nrow(dat))

    gp_draws <- insight::get_parameters(fit)
    expect_true(is.data.frame(gp_draws))
    expect_identical(dim(gp_draws), c(500L, fit$P))
    gp_fix <- insight::get_parameters(fit, effects = "fixed", summary = TRUE)
    expect_identical(nrow(gp_fix), fit$P_param)
    gp_re <- insight::get_parameters(fit, effects = "random")
    expect_identical(ncol(gp_re), nlevels(dat$site))

    mi <- insight::model_info(fit)
    expect_true(isTRUE(mi$is_bayesian))
    expect_true(isTRUE(mi$is_ordinal))
    expect_true(isTRUE(mi$is_cumulative))
    expect_true(isTRUE(mi$is_mixed))
    expect_false(isTRUE(mi$is_censored))
  }

  # 2. posterior::as_draws_* contract
  if (requireNamespace("posterior", quietly = TRUE)) {
    da <- posterior::as_draws_array(fit)
    da_no_tau <- posterior::as_draws_array(fit, include_tau = FALSE)
    dm <- posterior::as_draws_matrix(fit)
    dd <- posterior::as_draws_df(fit)
    d0 <- posterior::as_draws(fit)

    expect_s3_class(da, "draws_array")
    expect_s3_class(dm, "draws_matrix")
    expect_s3_class(dd, "draws_df")
    expect_s3_class(d0, "draws_array")
    expect_identical(posterior::nvariables(da_no_tau), fit$P)
    expect_identical(posterior::nvariables(da), fit$P + length(fit$sp_names))
    expect_true(all(paste0("tau:", fit$sp_names) %in% posterior::variables(da)))
    expect_identical(posterior::ndraws(dm), 500L)
    expect_identical(posterior::nchains(da), 2L)
    ps <- posterior::summarise_draws(da_no_tau, "mean", "rhat")
    expect_identical(nrow(ps), fit$P)
  }

  # 3. marginaleffects Bayesian posterior-draws contract
  skip_if_not_installed("marginaleffects")

  # avg_predictions()
  ap <- marginaleffects::avg_predictions(fit, by = "trt")
  expect_identical(nrow(ap), 2L)
  expect_true(all(is.finite(ap$estimate) & is.finite(ap$conf.low) & is.finite(ap$conf.high)))
  expect_true(all(ap$conf.low < ap$conf.high))
  ap_draws <- marginaleffects::posterior_draws(ap)
  expect_identical(nrow(ap_draws), 2L * 500L)
  expect_true(all(is.finite(ap_draws$draw)))

  # avg_comparisons() RD, RR (ratioavg), OR (lnoravg)
  ac_rd <- marginaleffects::avg_comparisons(fit, variables = "trt")
  ac_rr <- marginaleffects::avg_comparisons(fit, variables = "trt", comparison = "ratioavg")
  ac_or <- marginaleffects::avg_comparisons(fit, variables = "trt", comparison = "lnoravg")

  for (ac in list(ac_rd, ac_rr, ac_or)) {
    expect_identical(nrow(ac), 1L)
    expect_true(is.finite(ac$estimate) && is.finite(ac$conf.low) && is.finite(ac$conf.high))
    expect_lt(ac$conf.low, ac$conf.high)
  }

  # posterior_draws() on RD matches reported median & CrI
  rd_draws <- marginaleffects::posterior_draws(ac_rd)
  expect_identical(nrow(rd_draws), 500L)
  expect_equal(stats::median(rd_draws$draw), ac_rd$estimate, tolerance = 1e-10)
  expect_lt(ac_rd$estimate, 0.0) # positive trt shift lowers P(Y <= 130)

  # Subgroup by + multi-cutoff avg_predictions()
  ac_by <- marginaleffects::avg_comparisons(fit, variables = "trt", by = "strata")
  expect_identical(nrow(ac_by), 2L)
  expect_true(all(is.finite(ac_by$conf.low) & ac_by$conf.low < ac_by$conf.high))

  ap_multi <- suppressWarnings(
    marginaleffects::avg_predictions(fit, by = "trt", cutoff = c(125, 130, 135))
  )
  expect_identical(nrow(ap_multi), 6L)
  expect_true(all(is.finite(ap_multi$estimate)))

  # Censored response (cppo_cens) works seamlessly with marginaleffects on bcppo
  dat_c <- dat
  is_rc <- dat_c$y > 138
  dat_c$y_rc <- cens_y(ifelse(is_rc, 138, dat_c$y), ifelse(is_rc, Inf, dat_c$y))
  fit_rc <- suppressWarnings(bcppo(
    y_rc ~ trt + x0,
    data = dat_c,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 200L, iter_sampling = 200L,
    parallel_chains = 1L, seed = 615L
  ))
  ac_rc <- marginaleffects::avg_comparisons(fit_rc, variables = "trt")
  expect_true(is.finite(ac_rc$estimate) && is.finite(ac_rc$conf.low) && ac_rc$conf.low < ac_rc$conf.high)
})
