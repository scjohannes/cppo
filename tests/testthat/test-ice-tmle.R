make_ice_trial <- function(n = 300L, seed = 201L) {
  set.seed(seed)
  trt <- rep(c(0, 1), length.out = n)
  x0 <- stats::rnorm(n)
  y_lat <- 132 - 5.0 * trt + 3.0 * x0 + stats::rnorm(n, sd = 7.0)

  # LTFU indicator depending only on (trt, x0)
  p_ltfu <- stats::plogis(-1.8 + 0.4 * trt + 0.5 * x0)
  d_ltfu <- stats::rbinom(n, 1L, p_ltfu)
  y_obs_ltfu <- ifelse(d_ltfu == 1L, NA_real_, y_lat)

  # Dependent AE indicator depending on (y_lat, trt, x0)
  p_ae <- stats::plogis(-2.0 + 0.3 * trt + 0.08 * (y_lat - 130) + 0.3 * x0)
  d_ae <- stats::rbinom(n, 1L, p_ae)

  data.frame(
    trt = trt,
    trt_f = factor(trt, levels = c(0, 1), labels = c("ctrl", "act")),
    x0 = x0,
    y = y_lat,
    y_obs_ltfu = y_obs_ltfu,
    d_ltfu = d_ltfu,
    d_ae = d_ae
  )
}

test_that("two_part_responder(type = 'ltfu') matches exact factorization and joint delta method", {
  dat <- make_ice_trial(300L, seed = 201L)
  ice_fit <- stats::glm(d_ltfu ~ trt + x0, family = stats::binomial(), data = dat)
  cont_fit <- cppo(
    y_obs_ltfu ~ trt + x0,
    non_po = ~ trt,
    data = dat[dat$d_ltfu == 0L, ],
    cutoff = 130,
    df = 6L,
    non_po_sp = 2.0
  )

  tp <- two_part_responder(ice_fit, cont_fit, cutoff = 130, type = "ltfu")
  expect_s3_class(tp, "two_part_responder")
  expect_identical(stats::nobs(tp), nrow(dat))

  # Exact factorization check
  p_tp <- stats::predict(tp, newdata = dat)
  p_manual <- (1.0 - stats::predict(ice_fit, newdata = dat, type = "response")) *
    stats::predict(cont_fit, newdata = dat, type = "cdf", cutoff = 130)
  expect_equal(p_tp, as.numeric(p_manual), tolerance = 1e-12)

  # Exact block-diagonal joint vcov
  V_tp <- stats::vcov(tp)
  p1 <- length(stats::coef(ice_fit))
  p2 <- length(stats::coef(cont_fit))
  expect_equal(dim(V_tp), c(p1 + p2, p1 + p2))
  expect_equal(V_tp[seq_len(p1), seq_len(p1)], unname(stats::vcov(ice_fit)),
    ignore_attr = TRUE, tolerance = 1e-14)
  expect_equal(V_tp[(p1 + 1L):(p1 + p2), (p1 + 1L):(p1 + p2)],
    unname(stats::vcov(cont_fit)), ignore_attr = TRUE, tolerance = 1e-14)
  expect_equal(V_tp[seq_len(p1), (p1 + 1L):(p1 + p2)],
    matrix(0.0, p1, p2), ignore_attr = TRUE, tolerance = 1e-15)

  expect_output(print(tp), "Two-Part Composite Responder")
  expect_output(print(summary(tp)), "ICE model coefficients")

  skip_if_not_installed("marginaleffects")
  skip_if_not_installed("numDeriv")

  ac <- marginaleffects::avg_comparisons(tp, variables = "trt")
  d1 <- dat
  d1$trt <- 1
  d0 <- dat
  d0$trt <- 0
  fn_rd <- function(th) {
    tp_tmp <- marginaleffects::set_coef(tp, th)
    mean(stats::predict(tp_tmp, newdata = d1)) -
      mean(stats::predict(tp_tmp, newdata = d0))
  }
  g_rd <- numDeriv::grad(fn_rd, stats::coef(tp))
  se_hand <- sqrt(drop(t(g_rd) %*% stats::vcov(tp) %*% g_rd))
  expect_equal(ac$estimate, fn_rd(stats::coef(tp)), tolerance = 1e-8)
  expect_equal(ac$std.error, se_hand, tolerance = 1e-5)
})

test_that("two_part_responder(type = 'dependent_ae') integrates accurately and works with marginaleffects", {
  dat <- make_ice_trial(300L, seed = 202L)
  cont_fit <- cppo(
    y ~ trt + x0,
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 6L,
    non_po_sp = 2.0
  )

  # 1. Identity check: when ICE model has zero dependence on y, dependent_ae == ltfu
  ice_indep <- stats::glm(d_ae ~ trt + x0, family = stats::binomial(), data = dat)
  # (fitting cont_fit to everyone is only right for "ltfu" under this independence)
  expect_warning(
    tp_ltfu <- two_part_responder(ice_indep, cont_fit, cutoff = 130, type = "ltfu"),
    "without the event"
  )
  tp_ae_const <- two_part_responder(
    ice_indep, cont_fit,
    cutoff = 130, type = "dependent_ae", y_var = "y", n_quad = 24L
  )
  expect_equal(
    stats::predict(tp_ae_const, newdata = dat[1:20, ]),
    stats::predict(tp_ltfu, newdata = dat[1:20, ]),
    tolerance = 1e-7
  )

  # 2. True y-dependent AE model vs adaptive stats::integrate()
  ice_dep <- stats::glm(d_ae ~ trt + x0 + y, family = stats::binomial(), data = dat)
  tp_ae <- two_part_responder(ice_dep, cont_fit, cutoff = 130, type = "dependent_ae", n_quad = 24L)
  expect_identical(tp_ae$y_var, "y")

  tp_ae_48 <- two_part_responder(ice_dep, cont_fit, cutoff = 130, type = "dependent_ae", n_quad = 48L)
  p24 <- stats::predict(tp_ae, newdata = dat[1:15, ])
  p48 <- stats::predict(tp_ae_48, newdata = dat[1:15, ])
  expect_equal(p24, p48, tolerance = 1e-6)

  # Verify against stats::integrate() on 3 individual rows
  ks <- cont_fit$knot_spec
  L_k <- ks$boundary[1L]
  for (i in 1:3) {
    row_i <- dat[i, , drop = FALSE]
    des_i <- cppo:::cppo_predict_design(cont_fit, row_i)
    el_i <- cppo:::cppo_eval_lp_W(cont_fit, des_i$X_lp, des_i$Z)
    integrand <- function(yv) {
      ev <- cppo:::cppo_eval_ispline(yv, ks)
      H <- el_i$lp[1L] + as.numeric(ev$It %*% t(el_i$W))
      hp <- as.numeric(ev$M %*% t(el_i$W))
      f_y <- stats::plogis(H) * stats::plogis(-H) * hp
      nd <- row_i[rep(1L, length(yv)), , drop = FALSE]
      nd$y <- yv
      p0 <- 1.0 - as.numeric(stats::predict(ice_dep, newdata = nd, type = "response"))
      p0 * f_y
    }
    F_L <- stats::predict(cont_fit, newdata = row_i, type = "cdf", cutoff = L_k)
    nd_L <- row_i
    nd_L$y <- L_k
    p0_L <- 1.0 - as.numeric(stats::predict(ice_dep, newdata = nd_L, type = "response"))
    ref_val <- p0_L * F_L + stats::integrate(integrand, lower = L_k, upper = 130, rel.tol = 1e-9)$value
    expect_equal(p24[i], ref_val, tolerance = 1e-5)
  }

  skip_if_not_installed("marginaleffects")
  skip_if_not_installed("numDeriv")

  ac_ae <- marginaleffects::avg_comparisons(tp_ae, variables = "trt")
  d1 <- dat
  d1$trt <- 1
  d0 <- dat
  d0$trt <- 0
  fn_ae <- function(th) {
    tp_tmp <- marginaleffects::set_coef(tp_ae, th)
    mean(stats::predict(tp_tmp, newdata = d1)) -
      mean(stats::predict(tp_tmp, newdata = d0))
  }
  g_ae <- numDeriv::grad(fn_ae, stats::coef(tp_ae))
  se_ae_hand <- sqrt(drop(t(g_ae) %*% stats::vcov(tp_ae) %*% g_ae))
  expect_equal(ac_ae$estimate, fn_ae(stats::coef(tp_ae)), tolerance = 1e-8)
  expect_equal(ac_ae$std.error, se_ae_hand, tolerance = 1e-5)
})

test_that("tmle_responder solves EIF score equation on cppo and two_part_responder fits", {
  dat <- make_ice_trial(320L, seed = 203L)

  # 1. TMLE on cppo (numeric trt and factor trt, RCT and fitted ps_fit)
  fit_cppo <- cppo(y ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, df = 6L, non_po_sp = 2.0)
  tm_rct <- tmle_responder(fit_cppo, trt = "trt", cutoff = 130)
  expect_s3_class(tm_rct, "tmle_responder")
  expect_lt(abs(tm_rct$eif_score_mean), 1e-10)
  expect_equal(
    tm_rct$ci_upper - tm_rct$rd_tmle,
    stats::qnorm(0.975) * tm_rct$se_tmle,
    tolerance = 1e-12
  )
  expect_equal(tm_rct$diff_vs_plugin, tm_rct$rd_tmle - tm_rct$rd_plugin, tolerance = 1e-14)
  expect_output(print(tm_rct), "continuous-Y borrowing")

  # With fitted propensity score
  ps_fit <- stats::glm(trt ~ x0, family = stats::binomial(), data = dat)
  tm_ps <- tmle_responder(fit_cppo, trt = "trt", cutoff = 130, ps_fit = ps_fit)
  expect_lt(abs(tm_ps$eif_score_mean), 1e-10)
  expect_identical(tm_ps$ps_source, "ps_fit")

  # With factor treatment
  fit_f <- cppo(y ~ trt_f + x0, data = dat, cutoff = 130, df = 6L)
  tm_f <- tmle_responder(fit_f, trt = "trt_f", cutoff = 130)
  expect_lt(abs(tm_f$eif_score_mean), 1e-10)
  expect_equal(tm_f$rd_tmle, tm_rct$rd_tmle, tolerance = 0.05)

  # 2. TMLE on two_part_responder (LTFU where y_obs_ltfu is NA when d_ltfu == 1!)
  ice_fit <- stats::glm(d_ltfu ~ trt + x0, family = stats::binomial(), data = dat)
  cont_fit <- cppo(
    y_obs_ltfu ~ trt + x0,
    data = dat[dat$d_ltfu == 0L, ],
    cutoff = 130,
    df = 6L
  )
  tp_ltfu <- two_part_responder(ice_fit, cont_fit, cutoff = 130, type = "ltfu")
  tm_ltfu <- tmle_responder(tp_ltfu, trt = "trt", cutoff = 130)
  expect_lt(abs(tm_ltfu$eif_score_mean), 1e-10)
  expect_true(is.finite(tm_ltfu$rd_tmle) && is.finite(tm_ltfu$se_tmle) && tm_ltfu$se_tmle > 0)

  # 3. TMLE on two_part_responder (dependent_ae)
  ice_ae <- stats::glm(d_ae ~ trt + x0 + y, family = stats::binomial(), data = dat)
  tp_ae <- two_part_responder(ice_ae, fit_cppo, cutoff = 130, type = "dependent_ae")
  tm_ae <- tmle_responder(tp_ae, trt = "trt", cutoff = 130)
  expect_lt(abs(tm_ae$eif_score_mean), 1e-10)
  expect_true(is.finite(tm_ae$rd_tmle) && is.finite(tm_ae$se_tmle) && tm_ae$se_tmle > 0)
})
