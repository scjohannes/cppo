make_sim_trial <- function(n = 240L, seed = 42L) {
  set.seed(seed)
  trt <- rep(c(0, 1), length.out = n)
  x0 <- stats::rnorm(n, mean = 0, sd = 1)
  age <- stats::runif(n, 30, 80)
  strata <- factor(rep(c("A", "B"), each = n / 2L))
  cluster_id <- rep(seq_len(20L), length.out = n)
  mu <- 132 - 4.5 * trt + 3.0 * x0 + 2.0 * sin((age - 55) / 10) +
    ifelse(strata == "B", 2.0, 0.0)
  sd_y <- ifelse(trt == 1, 8.0, 6.0)
  y <- stats::rnorm(n, mean = mu, sd = sd_y)
  data.frame(
    y = y,
    trt = trt,
    trt_f = factor(trt, levels = c(0, 1), labels = c("ctrl", "act")),
    x0 = x0,
    age = age,
    strata = strata,
    cluster_id = cluster_id
  )
}

test_that("cppo_control validates arguments and returns cppo_control object", {
  ctrl <- cppo_control()
  expect_s3_class(ctrl, "cppo_control")
  expect_identical(ctrl$n_threads, 1L)
  expect_identical(ctrl$max_iter, 200L)
  expect_equal(ctrl$penalty_ratio, 1.0)

  expect_error(cppo_control(penalty_ratio = -1), "non-negative")
  expect_error(cppo_control(max_iter = 0), "positive integer")
  expect_error(cppo_control(tol = 0), "positive number")
  expect_error(cppo_control(sp_min = -0.1), "positive number")
  expect_error(cppo_control(n_threads = 0), "positive integer")
})

test_that("s() is never exported and AST parser handles valid and invalid smooths", {
  expect_false("s" %in% getNamespaceExports("cppo"))

  dat <- make_sim_trial(120L, seed = 101L)
  expect_error(
    cppo(y ~ trt * s(age), data = dat, cutoff = 130),
    "additive terms"
  )
  expect_error(
    cppo(y ~ trt - s(age), data = dat, cutoff = 130),
    "Cannot subtract"
  )
  expect_error(
    cppo(y ~ 0 + trt + x0, data = dat, cutoff = 130),
    "intercept"
  )
})

test_that("cppo fits strict PO, fixed non_po_sp, REML, 1D s(), and 2D non_po s()", {
  dat <- make_sim_trial(240L, seed = 102L)

  # 1. Strict PO
  fit_po <- cppo(y ~ trt + x0 + strata, data = dat, cutoff = 130, df = 6L)
  expect_s3_class(fit_po, "cppo")
  expect_true(fit_po$converged)
  expect_identical(fit_po$K_npo, 0L)
  expect_identical(fit_po$vcov_type, "model")
  expect_equal(stats::vcov(fit_po), stats::vcov(fit_po, type = "model"))

  # 2. Fixed non_po_sp
  fit_fix <- cppo(
    y ~ trt + x0,
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 6L,
    non_po_sp = 2.0
  )
  expect_true(fit_fix$converged)
  expect_identical(fit_fix$vcov_type, "model")
  expect_equal(unname(fit_fix$lambdas), 2.0)

  # 3. REML non_po (mixed fixed + REML via named non_po_sp)
  fit_reml <- cppo(
    y ~ trt + x0,
    non_po = ~ trt + x0,
    data = dat,
    cutoff = 130,
    df = 6L,
    non_po_sp = c(trt = NA, x0 = 3.0)
  )
  expect_true(fit_reml$converged)
  expect_identical(fit_reml$vcov_type, "unconditional")
  expect_equal(unname(fit_reml$lambdas["npo:x0"]), 3.0)
  expect_equal(stats::vcov(fit_reml), stats::vcov(fit_reml, type = "unconditional"))
  # Wood unconditional variance should be >= model variance on diagonal
  expect_true(all(diag(stats::vcov(fit_reml, "unconditional")) >=
    diag(stats::vcov(fit_reml, "model")) - 1e-10))

  # 4. 1D smooth in main formula (without exporting s())
  fit_1d <- cppo(
    y ~ trt + s(age, k = 7),
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 6L
  )
  expect_true(fit_1d$converged)
  expect_true("age" %in% colnames(stats::model.frame(fit_1d)))
  expect_equal(
    stats::predict(fit_1d, newdata = dat, type = "cdf"),
    stats::predict(fit_1d, type = "cdf"),
    tolerance = 1e-12
  )

  # 5. 2D tensor-product non_po = ~ trt + s(x0, k = 6)
  fit_2d <- cppo(
    y ~ trt + s(x0, k = 6),
    non_po = ~ trt + s(x0, k = 6),
    data = dat,
    cutoff = 130,
    df = 6L
  )
  expect_true(fit_2d$converged)
  expect_true("x0" %in% colnames(stats::model.frame(fit_2d)))
  expect_true(all(c("npo:trt", "npo:s(x0):y", "npo:s(x0):x") %in% names(fit_2d$lambdas)))
  p_2d <- stats::predict(fit_2d, newdata = dat[1:10, ], type = "cdf")
  expect_length(p_2d, 10L)
  expect_true(all(is.finite(p_2d) & p_2d > 0 & p_2d < 1))
  expect_equal(
    stats::predict(fit_2d, newdata = dat, type = "cdf"),
    stats::predict(fit_2d, type = "cdf"),
    tolerance = 1e-12
  )
  V_2d <- stats::vcov(fit_2d)
  expect_true(all(is.finite(V_2d)))
  expect_true(min(eigen(V_2d, symmetric = TRUE, only.values = TRUE)$values) >= -1e-10)
})

test_that("predict() targets, window guards, and standard S3 generics work cleanly", {
  dat <- make_sim_trial(200L, seed = 103L)
  fit <- cppo(y ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, df = 6L, non_po_sp = 2.0)

  # cdf, survival, prob, lp
  p_cdf <- stats::predict(fit, type = "cdf")
  p_surv <- stats::predict(fit, type = "survival")
  p_prob <- stats::predict(fit, type = "prob")
  p_lp <- stats::predict(fit, type = "lp")
  expect_length(p_cdf, nrow(dat))
  expect_equal(p_cdf + p_surv, rep(1.0, nrow(dat)), tolerance = 1e-14)
  expect_equal(p_cdf, p_prob, tolerance = 1e-14)
  expect_length(p_lp, nrow(dat))

  # Vector cutoff returns named matrix
  p_mat <- stats::predict(fit, newdata = dat[1:5, ], type = "cdf", cutoff = c(125, 130, 135))
  expect_true(is.matrix(p_mat))
  expect_equal(dim(p_mat), c(5L, 3L))
  expect_true(all(p_mat[, 1L] <= p_mat[, 2L] & p_mat[, 2L] <= p_mat[, 3L]))

  # Quantile inversion accuracy < 1e-9
  q50 <- stats::predict(fit, newdata = dat[1:15, ], type = "quantile", probs = 0.5)
  f_at_q50 <- vapply(seq_len(15L), function(i) {
    stats::predict(fit, newdata = dat[i, , drop = FALSE], type = "cdf", cutoff = q50[i])
  }, numeric(1L))
  expect_equal(f_at_q50, rep(0.5, 15L), tolerance = 1e-9)

  # Multi-prob quantile matrix
  q_mat <- stats::predict(fit, newdata = dat[1:6, ], type = "quantile", probs = c(0.25, 0.5, 0.75))
  expect_true(is.matrix(q_mat))
  expect_equal(dim(q_mat), c(6L, 3L))
  expect_true(all(q_mat[, 1L] <= q_mat[, 2L] & q_mat[, 2L] <= q_mat[, 3L]))

  # Domain mean matches fine trapezoidal integration of (1 - F(y)) on [L_k, U_k]
  m_hat <- stats::predict(fit, newdata = dat[1:5, ], type = "mean")
  L_k <- fit$knot_spec$boundary[1L]
  U_k <- fit$knot_spec$boundary[2L]
  grid_y <- seq(L_k, U_k, length.out = 4001L)
  dy <- grid_y[2L] - grid_y[1L]
  S_grid <- stats::predict(fit, newdata = dat[1:5, ], type = "survival", cutoff = grid_y)
  w_trap <- c(0.5, rep(1.0, length(grid_y) - 2L), 0.5) * dy
  m_trap <- L_k + as.numeric(S_grid %*% w_trap)
  expect_equal(m_hat, m_trap, tolerance = 1e-6)

  # Window guards
  fit_win <- cppo(
    y ~ trt + x0,
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    window = c(120, 140),
    df = 6L,
    non_po_sp = 2.0
  )
  expect_error(stats::predict(fit_win, type = "mean"), "window")
  expect_warning(
    p_out <- stats::predict(fit_win, newdata = dat[1:5, ], type = "cdf", cutoff = c(115, 130, 145)),
    "outside the fitted window"
  )
  expect_true(all(is.na(p_out[, 1L])))
  expect_true(all(is.finite(p_out[, 2L])))
  expect_true(all(is.na(p_out[, 3L])))
  expect_warning(
    q_out <- stats::predict(fit_win, newdata = dat[1:5, ], type = "quantile", probs = 0.001),
    "outside"
  )
  expect_true(all(is.na(q_out)))

  # vcov variants all symmetric and PSD
  for (vt in c("model", "unconditional", "HC0", "HC1")) {
    V <- stats::vcov(fit, type = vt)
    expect_equal(V, t(V), tolerance = 1e-13)
    expect_true(min(eigen(V, symmetric = TRUE, only.values = TRUE)$values) >= -1e-12)
  }
  V_cl1 <- stats::vcov(fit, type = "cluster", cluster = ~cluster_id)
  V_cl2 <- stats::vcov(fit, cluster = dat$cluster_id)
  V_cl3 <- stats::vcov(fit, cluster = "cluster_id")
  expect_equal(V_cl1, V_cl2, tolerance = 1e-14)
  expect_equal(V_cl1, V_cl3, tolerance = 1e-14)
  expect_true(min(eigen(V_cl1, symmetric = TRUE, only.values = TRUE)$values) >= -1e-12)

  # Standard generics
  expect_s3_class(stats::logLik(fit), "logLik")
  expect_true(is.finite(stats::AIC(fit)))
  expect_identical(stats::nobs(fit), nrow(dat))
  expect_true(stats::df.residual(fit) > 0)
  expect_identical(stats::formula(fit), y ~ trt + x0)
  expect_s3_class(stats::terms(fit), "terms")
  expect_equal(stats::fitted(fit), p_cdf, tolerance = 1e-14)
  expect_output(print(fit), "Continuous Partial Proportional Odds")
  s_fit <- summary(fit)
  expect_s3_class(s_fit, "summary.cppo")
  expect_output(print(s_fit), "Linear predictor coefficients")
})

test_that("insight and marginaleffects integration matches hand-computed delta-method SEs", {
  skip_if_not_installed("insight")
  skip_if_not_installed("marginaleffects")
  skip_if_not_installed("numDeriv")

  dat <- make_sim_trial(240L, seed = 104L)
  fit <- cppo(
    y ~ trt + x0 + strata,
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 6L
  )

  # insight contract
  expect_true("conditional" %in% names(insight::find_formula(fit)))
  expect_setequal(insight::find_predictors(fit, flatten = TRUE), c("trt", "x0", "strata"))
  expect_identical(insight::find_response(fit), "y")
  expect_equal(nrow(insight::get_data(fit)), nrow(dat))
  expect_equal(nrow(insight::get_parameters(fit)), length(stats::coef(fit)))
  expect_equal(insight::get_varcov(fit), stats::vcov(fit))
  mi <- insight::model_info(fit)
  expect_true(isTRUE(mi$is_cumulative))

  # Hand-computed analytic/FD delta-method helper
  d1 <- dat
  d1$trt <- 1
  d0 <- dat
  d0$trt <- 0
  th_hat <- stats::coef(fit)

  fn_rd <- function(th) {
    f_tmp <- marginaleffects::set_coef(fit, th)
    mean(stats::predict(f_tmp, newdata = d1, type = "cdf")) -
      mean(stats::predict(f_tmp, newdata = d0, type = "cdf"))
  }
  fn_rr <- function(th) {
    f_tmp <- marginaleffects::set_coef(fit, th)
    mean(stats::predict(f_tmp, newdata = d1, type = "cdf")) /
      mean(stats::predict(f_tmp, newdata = d0, type = "cdf"))
  }
  fn_lnor <- function(th) {
    f_tmp <- marginaleffects::set_coef(fit, th)
    p1 <- mean(stats::predict(f_tmp, newdata = d1, type = "cdf"))
    p0 <- mean(stats::predict(f_tmp, newdata = d0, type = "cdf"))
    log((p1 / (1 - p1)) / (p0 / (1 - p0)))
  }

  g_rd <- numDeriv::grad(fn_rd, th_hat)
  se_rd_hand <- sqrt(drop(t(g_rd) %*% stats::vcov(fit) %*% g_rd))
  se_rd_hc1_hand <- sqrt(drop(t(g_rd) %*% stats::vcov(fit, type = "HC1") %*% g_rd))
  se_rd_cl_hand <- sqrt(drop(t(g_rd) %*% stats::vcov(fit, type = "cluster", cluster = ~cluster_id) %*% g_rd))

  # 1. avg_predictions
  ap <- marginaleffects::avg_predictions(fit, by = "trt")
  expect_equal(nrow(ap), 2L)
  expect_true(all(is.finite(ap$estimate) & is.finite(ap$std.error) & ap$std.error > 0))

  # 2. avg_comparisons RD (default unconditional vcov)
  ac_rd <- marginaleffects::avg_comparisons(fit, variables = "trt")
  expect_equal(ac_rd$estimate, fn_rd(th_hat), tolerance = 1e-8)
  expect_equal(ac_rd$std.error, se_rd_hand, tolerance = 1e-5)

  # 3. avg_comparisons with vcov = "HC1"
  ac_hc1 <- marginaleffects::avg_comparisons(fit, variables = "trt", vcov = "HC1")
  expect_equal(ac_hc1$std.error, se_rd_hc1_hand, tolerance = 1e-5)

  # 4. avg_comparisons with vcov = ~cluster_id
  ac_cl <- marginaleffects::avg_comparisons(fit, variables = "trt", vcov = ~cluster_id)
  expect_equal(ac_cl$std.error, se_rd_cl_hand, tolerance = 1e-5)

  # 5. avg_comparisons RR (comparison = "ratioavg") and OR (comparison = "lnoravg")
  ac_rr <- marginaleffects::avg_comparisons(fit, variables = "trt", comparison = "ratioavg")
  g_rr <- numDeriv::grad(fn_rr, th_hat)
  se_rr_hand <- sqrt(drop(t(g_rr) %*% stats::vcov(fit) %*% g_rr))
  expect_equal(ac_rr$estimate, fn_rr(th_hat), tolerance = 1e-8)
  expect_equal(ac_rr$std.error, se_rr_hand, tolerance = 1e-5)

  ac_lnor <- marginaleffects::avg_comparisons(fit, variables = "trt", comparison = "lnoravg")
  g_lnor <- numDeriv::grad(fn_lnor, th_hat)
  se_lnor_hand <- sqrt(drop(t(g_lnor) %*% stats::vcov(fit) %*% g_lnor))
  expect_equal(ac_lnor$estimate, fn_lnor(th_hat), tolerance = 1e-8)
  expect_equal(ac_lnor$std.error, se_lnor_hand, tolerance = 1e-5)

  # 6. Subgroup `by`
  ac_by <- marginaleffects::avg_comparisons(fit, variables = "trt", by = "strata")
  expect_equal(nrow(ac_by), 2L)
  expect_true(all(is.finite(ac_by$std.error) & ac_by$std.error > 0))

  # 7. Simulation-based inference on unconstrained theta (never crosses CDFs!)
  set.seed(2026L)
  ac_sim <- marginaleffects::inferences(ac_rd, method = "simulation", R = 200)
  expect_true(is.finite(ac_sim$conf.low) && is.finite(ac_sim$conf.high))
  expect_lt(ac_sim$conf.low, ac_sim$conf.high)

  # 8. 2D tensor-product non_po = ~ trt + s(x0, k = 6) with marginaleffects
  fit_2d <- cppo(
    y ~ trt + s(x0, k = 6),
    non_po = ~ trt + s(x0, k = 6),
    data = dat,
    cutoff = 130,
    df = 6L
  )
  ac_2d <- marginaleffects::avg_comparisons(fit_2d, variables = "trt")
  expect_true(is.finite(ac_2d$estimate) && is.finite(ac_2d$std.error) && ac_2d$std.error > 0)

  # 9. Censored response column (cppo_cens) in data works with marginaleffects
  dat_c <- dat
  is_rc <- dat_c$y > 138
  dat_c$y_rc <- cens_y(ifelse(is_rc, 138, dat_c$y), ifelse(is_rc, Inf, dat_c$y))
  fit_rc <- cppo(y_rc ~ trt + x0, data = dat_c, cutoff = 130, df = 6L)
  ac_rc <- marginaleffects::avg_comparisons(fit_rc, variables = "trt")
  expect_true(is.finite(ac_rc$estimate) && is.finite(ac_rc$std.error) && ac_rc$std.error > 0)
})
