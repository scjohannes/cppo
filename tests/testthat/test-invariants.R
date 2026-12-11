test_that("cross-product hard invariants hold across PO, non-PO, smooth, RE, and windowed models", {
  dat <- grid_cached("inv_dat", grid_make_data(220L, seed = 711L))

  fits <- list(
    po = cppo(y ~ trt + x0, data = dat, cutoff = 130, df = 6L),
    npo_fixed = cppo(y_nonpo ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, df = 6L, non_po_sp = 2.0),
    npo_reml = cppo(y_nonpo ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, df = 6L),
    smooth_1d = cppo(y ~ trt + s(age, k = 6), data = dat, cutoff = 130, df = 6L),
    re_1 = cppo(y ~ trt + x0 + (1 | site), data = dat, cutoff = 130, df = 6L),
    windowed = cppo(y_nonpo ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, window = c(120, 140), df = 6L, non_po_sp = 2.0)
  )

  if (!grid_on_cran()) {
    fits$npo_2d <- cppo(y_nonpo ~ trt + s(x0, k = 5), non_po = ~ trt + s(x0, k = 5), data = dat, cutoff = 130, df = 6L)
  }

  cut_grid <- c(122, 126, 130, 134, 138)
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    expect_true(fit$converged, info = nm)

    # 1. Replay invariance: predict(fit, newdata = dat, type = "lp") == fit$lp
    expect_equal(
      stats::predict(fit, newdata = dat, type = "lp"),
      fit$lp,
      tolerance = 1e-11,
      info = paste(nm, "replay lp")
    )

    # 2. CDF bounds, monotonicity in y, and survival complement
    F_mat <- stats::predict(fit, newdata = dat[1:25, ], type = "cdf", cutoff = cut_grid)
    S_mat <- stats::predict(fit, newdata = dat[1:25, ], type = "survival", cutoff = cut_grid)
    expect_true(all(F_mat >= 0 & F_mat <= 1), info = nm)
    expect_true(all(apply(F_mat, 1L, function(r) all(diff(r) >= -1e-12))), info = nm)
    expect_equal(F_mat + S_mat, matrix(1.0, nrow(F_mat), ncol(F_mat)),
      ignore_attr = TRUE, tolerance = 1e-13, info = nm)

    # 3. Quantile inversion F(Q(p)) == p
    q50 <- stats::predict(fit, newdata = dat[1:10, ], type = "quantile", probs = 0.5)
    ok_q <- is.finite(q50)
    if (any(ok_q)) {
      f_q <- vapply(which(ok_q), function(i) {
        stats::predict(fit, newdata = dat[i, , drop = FALSE], type = "cdf", cutoff = q50[i])
      }, numeric(1L))
      expect_equal(f_q, rep(0.5, sum(ok_q)), tolerance = 1e-9, info = nm)
    }

    # 4. EDF bounds and symmetric PSD covariances
    expect_true(fit$edf > 0 && fit$edf <= fit$P + 1e-6, info = nm)
    for (vt in c("model", "unconditional", "HC0", "HC1")) {
      V <- stats::vcov(fit, type = vt)
      expect_equal(V, t(V), tolerance = 1e-12, info = paste(nm, vt))
      expect_true(min(eigen(V, symmetric = TRUE, only.values = TRUE)$values) >= -1e-10,
        info = paste(nm, vt))
    }
  }
})

test_that("unit/scale invariance holds for continuous covariates in formula and non_po", {
  dat <- grid_cached("inv_dat", grid_make_data(220L, seed = 711L))
  dat_sc <- dat
  dat_sc$x0 <- dat$x0 * 1000.0

  fit1 <- cppo(y_nonpo ~ trt + x0, non_po = ~ trt + x0, data = dat, cutoff = 130, df = 6L, non_po_sp = 2.0)
  fit2 <- cppo(y_nonpo ~ trt + x0, non_po = ~ trt + x0, data = dat_sc, cutoff = 130, df = 6L, non_po_sp = 2.0)

  expect_equal(fit1$loglik, fit2$loglik, tolerance = 1e-7)
  expect_equal(fit1$edf, fit2$edf, tolerance = 1e-6)
  expect_equal(stats::predict(fit1), stats::predict(fit2), tolerance = 1e-7)
  expect_equal(unname(stats::coef(fit1)["x0"]), unname(stats::coef(fit2)["x0"] * 1000.0), tolerance = 1e-6)
  expect_equal(
    unname(sqrt(diag(stats::vcov(fit1, "model"))["x0"])),
    unname(sqrt(diag(stats::vcov(fit2, "model"))["x0"]) * 1000.0),
    tolerance = 1e-6
  )
  expect_equal(
    unname(sqrt(diag(stats::vcov(fit1, "HC1"))["x0"])),
    unname(sqrt(diag(stats::vcov(fit2, "HC1"))["x0"]) * 1000.0),
    tolerance = 1e-6
  )
  expect_equal(
    unname(sqrt(diag(stats::vcov(fit1, cluster = ~site))["trt"])),
    unname(sqrt(diag(stats::vcov(fit2, cluster = ~site))["trt"])),
    tolerance = 1e-6
  )
})

test_that("zero-weight exclusion invariance holds for coef, logLik, model vcov, and clustered robust vcov", {
  dat <- grid_cached("inv_dat", grid_make_data(180L, seed = 712L))
  dat$w <- 1.0

  # Append 20 extra rows with weight = 0 (including an unseen cluster and extreme y/x0!)
  extra <- dat[1:20, ]
  extra$y_nonpo <- extra$y_nonpo + 500
  extra$x0 <- extra$x0 + 50
  extra$site <- factor("S_ZERO", levels = c(levels(dat$site), "S_ZERO"))
  extra$w <- 0.0
  dat_base <- dat
  dat_base$site <- factor(dat_base$site, levels = levels(extra$site))
  dat_zero <- rbind(dat_base, extra)

  fit_base <- cppo(y_nonpo ~ trt + x0, non_po = ~ trt + x0, data = dat_base, weights = w, cutoff = 130, df = 6L, non_po_sp = 2.0)
  fit_zero <- cppo(y_nonpo ~ trt + x0, non_po = ~ trt + x0, data = dat_zero, weights = w, cutoff = 130, df = 6L, non_po_sp = 2.0)

  expect_identical(stats::nobs(fit_base), stats::nobs(fit_zero))
  expect_equal(stats::coef(fit_base), stats::coef(fit_zero), tolerance = 1e-10)
  expect_equal(fit_base$loglik, fit_zero$loglik, tolerance = 1e-10)
  expect_equal(stats::vcov(fit_base, "model"), stats::vcov(fit_zero, "model"), tolerance = 1e-10)
  expect_equal(stats::vcov(fit_base, "HC0"), stats::vcov(fit_zero, "HC0"), tolerance = 1e-10)
  expect_equal(stats::vcov(fit_base, "HC1"), stats::vcov(fit_zero, "HC1"), tolerance = 1e-10)
  expect_equal(
    stats::vcov(fit_base, cluster = ~site),
    stats::vcov(fit_zero, cluster = ~site),
    tolerance = 1e-10
  )
})

test_that("route equivalences hold: huge non_po_sp -> PO, cens_y == numeric == Surv, re() == (1|g)", {
  dat <- grid_cached("inv_dat", grid_make_data(200L, seed = 713L))

  # 1. Huge non_po_sp -> strict PO
  fit_po <- cppo(y ~ trt + x0, data = dat, cutoff = 130, df = 6L)
  fit_big_sp <- cppo(y ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, df = 6L, non_po_sp = 1e8)
  expect_equal(fit_po$loglik, fit_big_sp$loglik, tolerance = 1e-5)
  expect_equal(
    stats::coef(fit_po)[c("(Intercept)", "trt", "x0")],
    stats::coef(fit_big_sp)[c("(Intercept)", "trt", "x0")],
    tolerance = 1e-4
  )
  expect_equal(stats::predict(fit_po), stats::predict(fit_big_sp), tolerance = 1e-5)

  # 2. cens_y(y, y) == numeric y
  dat$yc <- cens_y(dat$y, dat$y)
  fit_cy <- cppo(yc ~ trt + x0, data = dat, cutoff = 130, df = 6L)
  expect_equal(stats::coef(fit_po), stats::coef(fit_cy), tolerance = 1e-11)
  expect_equal(fit_po$loglik, fit_cy$loglik, tolerance = 1e-11)

  # 3. survival::Surv right-censoring == cens_y right-censoring
  if (requireNamespace("survival", quietly = TRUE)) {
    ev <- as.integer(dat$y <= 140)
    y_rc <- pmin(dat$y, 140)
    dat$y_surv <- survival::Surv(y_rc, ev)
    dat$y_cens_rc <- cens_y(y_rc, ifelse(ev == 1L, y_rc, Inf))
    fit_s <- cppo(y_surv ~ trt + x0, data = dat, cutoff = 130, df = 6L)
    fit_c <- cppo(y_cens_rc ~ trt + x0, data = dat, cutoff = 130, df = 6L)
    expect_equal(stats::coef(fit_s), stats::coef(fit_c), tolerance = 1e-10)
    expect_equal(fit_s$loglik, fit_c$loglik, tolerance = 1e-10)
    expect_lte(fit_s$loglik, 0.0)
  }

  # 4. re(site) == (1 | site)
  fit_bar <- cppo(y ~ trt + x0 + (1 | site), data = dat, cutoff = 130, df = 6L)
  fit_re <- cppo(y ~ trt + x0 + re(site), data = dat, cutoff = 130, df = 6L)
  expect_equal(stats::coef(fit_bar), stats::coef(fit_re), tolerance = 1e-10)
  expect_equal(fit_bar$re_sd, fit_re$re_sd, tolerance = 1e-10)
  expect_equal(cppo_ranef(fit_bar), cppo_ranef(fit_re), tolerance = 1e-10)
})

test_that("Gaussian random intercepts support nested (1 | a/b), ranef, and re_form = NA", {
  dat <- grid_cached("inv_dat", grid_make_data(220L, seed = 714L))

  # Reject random slopes clearly
  expect_error(cppo(y ~ trt + (trt | site), data = dat, cutoff = 130), "random slopes")
  expect_error(cppo(y ~ trt, non_po = ~ (1 | site), data = dat, cutoff = 130), "main `formula`")

  # Nested random intercepts (1 | site/ward)
  fit_nest <- cppo(y ~ trt + x0 + (1 | site/ward), data = dat, cutoff = 130, df = 6L)
  expect_true(fit_nest$converged)
  re_obj <- cppo_ranef(fit_nest)
  expect_named(re_obj, c("site", "site:ward"))
  expect_true(all(attr(re_obj, "sd") > 0))
  # KKT condition enforces sum(u_hat) ~ 0 for each random intercept group
  expect_lt(abs(sum(re_obj$site)), 1e-6)
  expect_output(print(fit_nest), "Random effects")
  expect_output(print(summary(fit_nest)), "Random effects")

  # Prediction with re_form = NULL vs re_form = NA and unseen grouping level
  nd_seen <- dat[1:5, ]
  nd_unseen <- nd_seen
  nd_unseen$site <- factor("S_NEW", levels = c(levels(dat$site), "S_NEW"))
  p_cond <- stats::predict(fit_nest, newdata = nd_seen, type = "lp", re_form = NULL)
  p_marg <- stats::predict(fit_nest, newdata = nd_seen, type = "lp", re_form = NA)
  p_unseen <- stats::predict(fit_nest, newdata = nd_unseen, type = "lp", re_form = NULL)
  expect_equal(p_unseen, p_marg, tolerance = 1e-12)
  expect_false(isTRUE(all.equal(p_cond, p_marg)))
})

test_that("multi-way clustered vcov and penalized score adjustment work cleanly", {
  dat <- grid_cached("inv_dat", grid_make_data(240L, seed = 715L))
  fit <- cppo(y_nonpo ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, df = 6L, non_po_sp = 2.0)

  # Penalized score adjustment: colSums(score_mat) == penalty_grad at optimum
  expect_equal(
    unname(colSums(fit$score_mat)),
    unname(fit$penalty_grad),
    tolerance = 1e-5
  )

  # 2-way Cameron-Gelbach-Miller clustering via formula, char vector, and list
  V_f <- stats::vcov(fit, cluster = ~ site + physician)
  V_c <- stats::vcov(fit, cluster = c("site", "physician"))
  V_l <- stats::vcov(fit, cluster = list(dat$site, dat$physician))
  expect_equal(V_f, V_c, tolerance = 1e-14)
  expect_equal(V_f, V_l, tolerance = 1e-14)
  expect_equal(V_f, t(V_f), tolerance = 1e-13)
  expect_true(min(eigen(V_f, symmetric = TRUE, only.values = TRUE)$values) >= -1e-12)

  # Multi-way HC1
  V_2w_hc1 <- stats::vcov(fit, type = "HC1", cluster = ~ site + physician, fix = TRUE)
  expect_true(min(eigen(V_2w_hc1, symmetric = TRUE, only.values = TRUE)$values) >= -1e-12)

  # marginaleffects with multi-way cluster formula
  skip_if_not_installed("marginaleffects")
  ac_2w <- marginaleffects::avg_comparisons(fit, variables = "trt", vcov = ~ site + physician)
  expect_true(is.finite(ac_2w$std.error) && ac_2w$std.error > 0)
})

test_that("reverse-coded rms::orm sign convention holds for coef, ranef, lp, and intercept", {
  set.seed(905L)
  G <- 12L
  m <- 20L
  n <- G * m
  site <- factor(rep(paste0("G", seq_len(G)), each = m))
  u_true <- seq(-1.5, 1.5, length.out = G)
  trt <- rep(c(0, 1), length.out = n)
  x0 <- stats::rnorm(n)
  # Positive location shift in trt (+1.8) and u_true, negative shift in x0 (-1.2)
  y <- 130 + 5.0 * (1.8 * trt - 1.2 * x0 + u_true[as.integer(site)] + stats::rlogis(n))
  dat <- data.frame(y = y, trt = trt, x0 = x0, site = site)

  fit_po <- cppo(y ~ trt + x0, data = dat, cutoff = 130, df = 6L)
  fit_npo <- cppo(y ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, df = 6L, non_po_sp = 2.0)
  fit_re <- cppo(y ~ trt + x0 + (1 | site), data = dat, cutoff = 130, df = 6L)

  # 1. Positive location shift in y yields positive slope coef(fit)
  expect_gt(unname(stats::coef(fit_po)["trt"]), 0.5)
  expect_lt(unname(stats::coef(fit_po)["x0"]), -0.5)
  expect_gt(unname(stats::coef(fit_npo)["trt"]), 0.5)
  expect_lt(unname(stats::coef(fit_npo)["x0"]), -0.5)
  expect_gt(unname(stats::coef(fit_re)["trt"]), 0.5)
  expect_lt(unname(stats::coef(fit_re)["x0"]), -0.5)

  # Positive group shift in y yields positive cppo_ranef()
  re_hat <- cppo_ranef(fit_re)$site
  expect_gt(stats::cor(re_hat, u_true), 0.7)
  expect_gt(mean(re_hat[u_true > 0.5]), 0.0)
  expect_lt(mean(re_hat[u_true < -0.5]), 0.0)

  # 2. predict(fit, type = "lp") == qlogis(survival at anchor) == -qlogis(cdf at anchor)
  for (fit in list(fit_po, fit_npo, fit_re)) {
    y0 <- fit$knot_spec$anchor
    lp <- stats::predict(fit, newdata = dat, type = "lp")
    surv_y0 <- stats::predict(fit, newdata = dat, type = "survival", cutoff = y0)
    cdf_y0 <- stats::predict(fit, newdata = dat, type = "cdf", cutoff = y0)
    expect_equal(lp, stats::qlogis(surv_y0), tolerance = 1e-11)
    expect_equal(lp, -stats::qlogis(cdf_y0), tolerance = 1e-11)
  }

  # 3. Intercept coef(fit)[1] == qlogis(P(Y >= y_0 | x = 0))
  nd0 <- data.frame(trt = 0, x0 = 0, site = dat$site[1L])
  for (fit in list(fit_po, fit_npo)) {
    y0 <- fit$knot_spec$anchor
    p_exc0 <- stats::predict(fit, newdata = nd0, type = "survival", cutoff = y0)
    expect_equal(unname(stats::coef(fit)[1L]), stats::qlogis(p_exc0), tolerance = 1e-12)
  }
  p_exc0_re <- stats::predict(
    fit_re, newdata = nd0, type = "survival", cutoff = fit_re$knot_spec$anchor, re_form = NA
  )
  expect_equal(unname(stats::coef(fit_re)[1L]), stats::qlogis(p_exc0_re), tolerance = 1e-12)

  # Ground-truth check on intercept sign: when 75% of Y >= y_0, intercept ~ qlogis(0.75) > 0
  dat_int <- data.frame(y = seq(1, 200, length.out = 200L))
  fit_int <- cppo(y ~ 1, data = dat_int, cutoff = 50.5, df = 6L)
  p_exc_int <- stats::predict(fit_int, newdata = dat_int[1L, , drop = FALSE],
                              type = "survival", cutoff = fit_int$knot_spec$anchor)
  expect_equal(unname(stats::coef(fit_int)[1L]), stats::qlogis(p_exc_int), tolerance = 1e-12)
  expect_equal(unname(stats::coef(fit_int)[1L]), stats::qlogis(0.75), tolerance = 0.15)
  expect_gt(unname(stats::coef(fit_int)[1L]), 0.5)
})
