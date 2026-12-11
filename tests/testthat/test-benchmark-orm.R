# Benchmark grid comparing strict-PO cppo against rms::orm (8.2.1) and mostr (0.2.1)
# SIGN CONVENTION:
#   Both rms::orm and cppo use reverse-coded exceedance proportional odds:
#     rms::orm: logit P(Y >= y) = alpha_y + X beta_orm
#     cppo:     logit P(Y >= y) = X beta_cppo - h0(y)
# Therefore compare directly (same sign):
#   coef(cppo)[x]   vs  coef(orm)[x]
#   SE(cppo)[x]     vs  SE(orm)[x]
#   |z|(cppo)[x]    vs  |z|(orm)[x]
#   p_val(cppo)[x]  vs  p_val(orm)[x]
#   F_cppo(c)       vs  1 - P_orm(Y >= c)

test_that("strict-PO cppo closely matches rms::orm on continuous logistic shift (df = 8 and df = 12)", {
  skip_if_not_installed("rms")

  dat <- grid_cached("orm_dat", grid_make_data(300L, seed = 801L))
  fit_orm <- rms::orm(y ~ trt + x0, data = dat, x = TRUE, y = TRUE)
  b_orm <- stats::coef(fit_orm)[c("trt", "x0")]
  se_orm <- sqrt(diag(stats::vcov(fit_orm))[c("trt", "x0")])
  z_orm <- abs(b_orm / se_orm)
  p_orm <- 2.0 * stats::pnorm(-z_orm)

  dfs <- if (grid_on_cran()) 8L else c(8L, 12L)
  for (d in dfs) {
    fit_cppo <- cppo(y ~ trt + x0, data = dat, cutoff = 130, df = d)
    expect_true(fit_cppo$converged)

    b_cppo <- stats::coef(fit_cppo)[c("trt", "x0")]
    se_cppo <- sqrt(diag(stats::vcov(fit_cppo, type = "model"))[c("trt", "x0")])
    z_cppo <- abs(b_cppo / se_cppo)
    p_cppo <- 2.0 * stats::pnorm(-z_cppo)

    expect_equal(unname(b_cppo), unname(b_orm), tolerance = 0.05, info = paste("df =", d))
    expect_equal(unname(se_cppo), unname(se_orm), tolerance = 0.04, info = paste("df =", d))
    expect_equal(unname(z_cppo), unname(z_orm), tolerance = 0.25, info = paste("df =", d))
    expect_equal(unname(p_cppo), unname(p_orm), tolerance = 0.03, info = paste("df =", d))

    # Compare predicted CDF at cutoff = 130 against 1 - P_orm(Y >= 130)
    exc_fun <- rms::ExProb(fit_orm)
    lp_orm <- as.numeric(stats::predict(fit_orm, type = "lp"))
    p_exc_130 <- as.numeric(exc_fun(lp_orm, y = 130))
    cdf_orm_130 <- 1.0 - p_exc_130
    cdf_cppo_130 <- stats::predict(fit_cppo, type = "cdf", cutoff = 130)
    expect_lt(max(abs(cdf_cppo_130 - cdf_orm_130)), 0.05)
  }
})

test_that("strict-PO cppo matches rms::orm on discrete/tied outcomes and weighted fits", {
  skip_if_not_installed("rms")

  dat <- grid_cached("orm_dat", grid_make_data(300L, seed = 801L))

  # 1. Discrete / tied outcomes (K = 12 levels)
  fit_orm_d <- rms::orm(y_disc ~ trt + x0, data = dat, x = TRUE, y = TRUE)
  fit_cppo_d <- cppo(y_disc ~ trt + x0, data = dat, cutoff = 130, df = 10L)
  expect_true(fit_cppo_d$converged)
  expect_equal(
    unname(stats::coef(fit_cppo_d)[c("trt", "x0")]),
    unname(stats::coef(fit_orm_d)[c("trt", "x0")]),
    tolerance = 0.12
  )
  expect_equal(
    unname(sqrt(diag(stats::vcov(fit_cppo_d, "model"))[c("trt", "x0")])),
    unname(sqrt(diag(stats::vcov(fit_orm_d))[c("trt", "x0")])),
    tolerance = 0.06
  )

  # 2. Case-weighted fit
  if (!grid_on_cran()) {
    fit_orm_w <- suppressWarnings(rms::orm(y ~ trt + x0, data = dat, weights = w_case, x = TRUE, y = TRUE))
    fit_cppo_w <- cppo(y ~ trt + x0, data = dat, weights = w_case, cutoff = 130, df = 8L)
    expect_true(fit_cppo_w$converged)
    expect_equal(
      unname(stats::coef(fit_cppo_w)[c("trt", "x0")]),
      unname(stats::coef(fit_orm_w)[c("trt", "x0")]),
      tolerance = 0.08
    )
    expect_equal(
      unname(sqrt(diag(stats::vcov(fit_cppo_w, "model"))[c("trt", "x0")])),
      unname(sqrt(diag(stats::vcov(fit_orm_w))[c("trt", "x0")])),
      tolerance = 0.06
    )
  }
})

test_that("clustered robust vcov in cppo closely matches mostr::get_vcov_robust on rms::orm", {
  skip_if_not_installed("rms")
  skip_if_not_installed("mostr")

  dat <- grid_cached("orm_dat", grid_make_data(300L, seed = 801L))
  # Use y_disc so rms::orm's rounded yunique matches exact observed levels inside mostr
  fit_orm <- rms::orm(y_disc ~ trt + x0, data = dat, x = TRUE, y = TRUE)
  fit_cppo <- cppo(y_disc ~ trt + x0, data = dat, cutoff = 130, df = 10L)

  get_vcov_robust <- getExportedValue("mostr", "get_vcov_robust")
  V_mostr <- get_vcov_robust(fit_orm, cluster = dat$site, type = "HC0", cadjust = TRUE)
  V_cppo <- stats::vcov(fit_cppo, cluster = ~site, type = "HC0", cadjust = TRUE)

  se_mostr <- sqrt(diag(V_mostr)[c("trt", "x0")])
  se_cppo <- sqrt(diag(V_cppo)[c("trt", "x0")])
  expect_equal(unname(se_cppo), unname(se_mostr), tolerance = 0.08)
})

test_that("Gaussian random intercept cppo(y ~ trt + x0 + (1 | site)) matches rms::orm(cluster(site))", {
  skip_if_not_installed("rms")
  skip_on_cran()

  # Generate clean clustered data with G = 20 clusters of size 15 (n = 300)
  set.seed(802L)
  G <- 20L
  m <- 15L
  n <- G * m
  site <- factor(rep(paste0("G", seq_len(G)), each = m))
  u_true <- stats::rnorm(G, sd = 0.8)
  trt <- rep(c(0, 1), length.out = n)
  x0 <- stats::rnorm(n)
  lp <- 0.9 * trt - 0.6 * x0 + u_true[as.integer(site)]
  y <- 130 + 6.0 * (stats::rlogis(n) - lp)
  dat_re <- data.frame(y = y, trt = trt, x0 = x0, site = site)

  fit_cppo <- cppo(y ~ trt + x0 + (1 | site), data = dat_re, cutoff = 130, df = 8L)
  expect_true(fit_cppo$converged)

  # rms::orm resolves cluster() from the formula environment (provided by survival/rms)
  cluster <- survival::cluster
  fit_orm <- rms::orm(y ~ trt + x0 + cluster(site), data = dat_re, x = TRUE, y = TRUE)

  b_cppo <- stats::coef(fit_cppo)[c("trt", "x0")]
  b_orm <- stats::coef(fit_orm)[c("trt", "x0")]
  se_cppo <- sqrt(diag(stats::vcov(fit_cppo, type = "unconditional"))[c("trt", "x0")])
  se_orm <- sqrt(diag(stats::vcov(fit_orm))[c("trt", "x0")])

  expect_equal(unname(b_cppo), unname(b_orm), tolerance = 0.05)
  expect_equal(unname(se_cppo), unname(se_orm), tolerance = 0.04)

  if (!is.null(fit_orm$sigma) && is.numeric(fit_orm$sigma)) {
    sig_orm <- as.numeric(fit_orm$sigma[1L])
    sig_cppo <- unname(fit_cppo$re_sd[["site"]])
    expect_equal(sig_cppo, sig_orm, tolerance = 0.08)
  }
})
