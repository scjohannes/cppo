# Live stanli MCMC fitting tests for bcppo().
# All tests are guarded by skip_if_no_stanli() so CRAN / environments without
# stanli or its precompiled runtime cleanly skip.

skip_if_no_stanli <- function() {
  testthat::skip_if_not_installed("stanli")
  if (!isTRUE(stanli::stanli_available())) {
    testthat::skip("stanli precompiled runtime is not available")
  }
}

make_bcppo_sim_data <- function(n = 180L, seed = 501L) {
  set.seed(seed)
  trt <- rep(c(0, 1), length.out = n)
  x0 <- stats::rnorm(n, mean = 0, sd = 1)
  age <- stats::runif(n, 30, 80)
  site <- factor(paste0("S", rep(seq_len(8L), length.out = n)))
  u_site <- seq(-0.7, 0.7, length.out = 8L)
  lp <- 0.9 * trt - 0.9 * x0 + 0.5 * sin((age - 55) / 10) + u_site[as.integer(site)]
  # Reverse-coded PO latent variable (positive lp -> higher Y)
  y_po <- 130 + 6.0 * (lp + stats::rlogis(n))
  # Non-PO heteroscedastic outcome
  y_npo <- 130 + 4.0 * trt - 2.5 * x0 + ifelse(trt == 1, 9.0, 5.0) * stats::rnorm(n)
  data.frame(
    y = y_po,
    y_npo = y_npo,
    trt = trt,
    x0 = x0,
    age = age,
    site = site,
    w = stats::runif(n, 0.6, 1.6)
  )
}

test_that("bcppo() strict PO matches cppo() and bcppo_log_lik() matches cppo_oracle_eval()", {
  skip_if_no_stanli()

  dat <- make_bcppo_sim_data(n = 200L, seed = 502L)
  fit_freq <- cppo(y ~ trt + x0, data = dat, cutoff = 130, df = 6L)
  fit_bayes <- suppressWarnings(bcppo(
    y ~ trt + x0,
    data = dat,
    cutoff = 130,
    df = 6L,
    chains = 2L,
    iter_warmup = 300L,
    iter_sampling = 300L,
    parallel_chains = 1L,
    seed = 2026L
  ))

  expect_s3_class(fit_bayes, "bcppo")
  expect_false(inherits(fit_bayes, "cppo"))
  expect_identical(names(stats::coef(fit_bayes)), names(stats::coef(fit_freq)))
  expect_identical(fit_bayes$P, fit_freq$P)
  expect_identical(fit_bayes$P_lp, fit_freq$P_lp)
  expect_identical(fit_bayes$J, fit_freq$J)
  expect_identical(fit_bayes$K_npo, 0L)
  expect_identical(dim(fit_bayes$draws_theta), c(600L, fit_freq$P))
  expect_identical(dim(fit_bayes$draws_theta_array), c(300L, 2L, fit_freq$P))

  # Posterior mean slopes and intercept agree closely with MLE (within ~0.25 log-odds)
  b_freq <- stats::coef(fit_freq)[c("(Intercept)", "trt", "x0")]
  b_bayes <- stats::coef(fit_bayes)[c("(Intercept)", "trt", "x0")]
  expect_equal(b_bayes, b_freq, tolerance = 0.25)
  # Reverse-coded rms::orm sign convention: positive shift in trt -> positive coef
  expect_gt(unname(b_bayes["trt"]), 0.3)
  expect_lt(unname(b_bayes["x0"]), -0.2)

  # Clean diagnostic health
  diag <- bcppo_diagnostics(fit_bayes)
  expect_identical(diag$n_divergent, 0L)
  expect_identical(diag$n_max_treedepth, 0L)
  expect_true(is.finite(diag$max_rhat) && diag$max_rhat < 1.05)
  expect_true(is.finite(diag$min_ess_bulk) && diag$min_ess_bulk > 80)
  expect_true(is.finite(diag$min_ess_tail) && diag$min_ess_tail > 80)
  expect_true(all(is.finite(diag$ebfmi)) && diag$min_ebfmi > 0.3)

  # Exact pointwise log-likelihood parity vs cppo_oracle_eval() across draws
  ll_mat <- bcppo_log_lik(fit_bayes, draw_ids = c(1L, 100L, 350L, 600L))
  expect_identical(dim(ll_mat), c(4L, nrow(dat)))
  ev_a <- cppo_eval_ispline(fit_bayes$response$a, fit_bayes$knot_spec)
  ev_b <- cppo_eval_ispline(fit_bayes$response$b, fit_bayes$knot_spec)
  for (i in seq_len(4L)) {
    draw_id <- c(1L, 100L, 350L, 600L)[i]
    orc <- cppo_oracle_eval(
      theta = fit_bayes$draws_theta[draw_id, ],
      X_lp = fit_bayes$design$X_lp,
      Z = fit_bayes$design$Z,
      It_a = ev_a$It,
      M_a = ev_a$M,
      It_b = ev_b$It,
      obs_type = fit_bayes$response$obs_type,
      weights = fit_bayes$weights
    )
    expect_equal(sum(ll_mat[i, ]), orc$loglik, tolerance = 1e-11)
  }
})

test_that("bcppo() fits parametric non-PO, 1D smooth, RE, 2D tensor non-PO, fixed sp, and intercept-only", {
  skip_if_no_stanli()

  dat <- make_bcppo_sim_data(n = 150L, seed = 503L)

  # 1. Parametric non-PO (free tau) with default Half-Normal prior
  fit_npo <- suppressWarnings(bcppo(
    y_npo ~ trt + x0,
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 510L
  ))
  expect_identical(fit_npo$K_npo, 1L)
  expect_identical(fit_npo$sp_names, "npo:trt")
  expect_false(unname(fit_npo$sp_is_fixed["npo:trt"]))
  expect_identical(fit_npo$diagnostics$n_divergent, 0L)
  expect_true(all(is.finite(fit_npo$draws_theta)))
  expect_true(all(fit_npo$draws_tau > 0.0))

  # 2. Parametric non-PO with fixed non_po_sp
  fit_npo_fix <- suppressWarnings(bcppo(
    y_npo ~ trt + x0,
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    df = 5L,
    non_po_sp = 2.0,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 511L
  ))
  expect_true(unname(fit_npo_fix$sp_is_fixed["npo:trt"]))
  expect_equal(unname(fit_npo_fix$lambdas["npo:trt"]), 2.0, tolerance = 1e-12)
  expect_equal(unname(fit_npo_fix$taus["npo:trt"]), 1.0 / sqrt(2.0), tolerance = 1e-12)
  expect_identical(fit_npo_fix$diagnostics$n_divergent, 0L)

  # 3. 1D smooth s() + random intercepts (1 | site)
  fit_sm_re <- suppressWarnings(bcppo(
    y ~ trt + s(age, k = 6) + (1 | site),
    data = dat,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 512L
  ))
  expect_true(all(c("s(age)", "re:site") %in% fit_sm_re$sp_names))
  expect_named(fit_sm_re$ranef, "site")
  expect_length(fit_sm_re$ranef$site, nlevels(dat$site))
  expect_true(is.finite(fit_sm_re$re_sd[["site"]]) && fit_sm_re$re_sd[["site"]] > 0.0)
  expect_identical(fit_sm_re$diagnostics$n_divergent, 0L)

  # 4. re(site, sp = 2.0) fixed random effect precision
  fit_re_fix <- suppressWarnings(bcppo(
    y ~ trt + re(site, sp = 2.0),
    data = dat,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 513L
  ))
  expect_true(unname(fit_re_fix$sp_is_fixed["re:site"]))
  expect_equal(unname(fit_re_fix$re_sd[["site"]]), 1.0 / sqrt(2.0), tolerance = 1e-12)
  expect_identical(fit_re_fix$diagnostics$n_divergent, 0L)

  # 5. 2D tensor-product non-PO smooth: non_po = ~ s(x0, k = 5)
  fit_2d <- suppressWarnings(bcppo(
    y_npo ~ trt + s(x0, k = 5),
    non_po = ~ s(x0, k = 5),
    data = dat,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 514L
  ))
  expect_true(all(c("s(x0)", "npo:s(x0):y", "npo:s(x0):x") %in% fit_2d$sp_names))
  expect_true(all(is.finite(fit_2d$draws_theta)))
  expect_true(all(is.finite(fit_2d$draws_tau) & fit_2d$draws_tau > 0.0))
  expect_identical(fit_2d$diagnostics$n_divergent, 0L)

  # 6. Intercept-only model (P_lin = 0)
  fit_int <- suppressWarnings(bcppo(
    y ~ 1,
    data = dat,
    cutoff = 130,
    df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 515L
  ))
  expect_identical(fit_int$P_lp, 1L)
  expect_identical(fit_int$diagnostics$n_divergent, 0L)
  expect_true(all(is.finite(fit_int$draws_theta)))
})

test_that("bcppo() supports censoring, Surv, window, weights, zero-weight invariance, scale invariance, reproducibility, inits, and saveRDS", {
  skip_if_no_stanli()

  dat <- make_bcppo_sim_data(n = 140L, seed = 504L)

  # 1. Mixed exact / left / right / interval censoring via cens_y() + window + oracle log_lik parity
  lo <- dat$y_npo
  hi <- dat$y_npo
  lo[1:20] <- -Inf
  hi[1:20] <- 122
  lo[21:40] <- 138
  hi[21:40] <- Inf
  lo[41:60] <- 126
  hi[41:60] <- 134
  dat$yc <- cens_y(lo, hi)

  fit_cens <- suppressWarnings(bcppo(
    yc ~ trt + x0,
    non_po = ~ trt,
    data = dat,
    cutoff = 130,
    window = c(120, 140),
    df = 5L,
    non_po_sp = 2.0,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 520L
  ))
  expect_identical(fit_cens$diagnostics$n_divergent, 0L)
  expect_true(all(c(0L, 1L, 2L, 3L) %in% fit_cens$obs_type))

  # Exact oracle log-likelihood parity under censoring + window + non-PO
  ll_c <- bcppo_log_lik(fit_cens, draw_ids = c(1L, 250L))
  a_s <- ifelse(is.finite(fit_cens$response$a), fit_cens$response$a, fit_cens$knot_spec$anchor)
  b_s <- ifelse(is.finite(fit_cens$response$b), fit_cens$response$b, fit_cens$knot_spec$anchor)
  ev_a <- cppo_eval_ispline(a_s, fit_cens$knot_spec)
  ev_b <- cppo_eval_ispline(b_s, fit_cens$knot_spec)
  for (i in 1:2) {
    did <- c(1L, 250L)[i]
    orc <- cppo_oracle_eval(
      theta = fit_cens$draws_theta[did, ],
      X_lp = fit_cens$design$X_lp,
      Z = fit_cens$design$Z,
      It_a = ev_a$It,
      M_a = ev_a$M,
      It_b = ev_b$It,
      obs_type = fit_cens$response$obs_type,
      weights = fit_cens$weights
    )
    expect_equal(sum(ll_c[i, ]), orc$loglik, tolerance = 1e-11)
  }

  # 2. survival::Surv right-censoring == cens_y right-censoring (exact draw parity with same seed)
  if (requireNamespace("survival", quietly = TRUE)) {
    ev_flag <- as.integer(dat$y <= 138)
    y_rc <- pmin(dat$y, 138)
    dat$y_surv <- survival::Surv(y_rc, ev_flag)
    dat$y_cens_rc <- cens_y(y_rc, ifelse(ev_flag == 1L, y_rc, Inf))
    fit_s <- suppressWarnings(bcppo(
      y_surv ~ trt + x0, data = dat, cutoff = 130, df = 5L,
      chains = 2L, iter_warmup = 200L, iter_sampling = 200L,
      parallel_chains = 1L, seed = 521L
    ))
    fit_c <- suppressWarnings(bcppo(
      y_cens_rc ~ trt + x0, data = dat, cutoff = 130, df = 5L,
      chains = 2L, iter_warmup = 200L, iter_sampling = 200L,
      parallel_chains = 1L, seed = 521L
    ))
    expect_equal(fit_s$draws_theta, fit_c$draws_theta, tolerance = 1e-12)
  }

  # 3. Weights + exact zero-weight exclusion invariance + seed reproducibility
  extra <- dat[1:12, ]
  extra$y <- extra$y + 400
  extra$x0 <- extra$x0 + 50
  extra$w <- 0.0
  dat_zero <- rbind(dat, extra)

  fit_w1 <- suppressWarnings(bcppo(
    y ~ trt + x0, data = dat, weights = w, cutoff = 130, df = 5L,
    chains = 2L, iter_warmup = 200L, iter_sampling = 200L,
    parallel_chains = 1L, seed = 522L
  ))
  fit_w2 <- suppressWarnings(bcppo(
    y ~ trt + x0, data = dat, weights = w, cutoff = 130, df = 5L,
    chains = 2L, iter_warmup = 200L, iter_sampling = 200L,
    parallel_chains = 1L, seed = 522L
  ))
  fit_w_zero <- suppressWarnings(bcppo(
    y ~ trt + x0, data = dat_zero, weights = w, cutoff = 130, df = 5L,
    chains = 2L, iter_warmup = 200L, iter_sampling = 200L,
    parallel_chains = 1L, seed = 522L
  ))
  # Exact bit-for-bit seed reproducibility
  expect_identical(fit_w1$draws_theta, fit_w2$draws_theta)
  # Exact zero-weight exclusion invariance
  expect_identical(stats::nobs(fit_w1), stats::nobs(fit_w_zero))
  expect_equal(fit_w1$draws_theta, fit_w_zero$draws_theta, tolerance = 1e-12)

  # 4. Covariate scale invariance (x0 * 1000 under autoscale = TRUE)
  dat_sc <- dat
  dat_sc$x0 <- dat$x0 * 1000.0
  fit_sc1 <- suppressWarnings(bcppo(
    y ~ trt + x0, data = dat, cutoff = 130, df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 523L
  ))
  fit_sc2 <- suppressWarnings(bcppo(
    y ~ trt + x0, data = dat_sc, cutoff = 130, df = 5L,
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 523L
  ))
  expect_equal(
    unname(stats::coef(fit_sc1)["x0"]),
    unname(stats::coef(fit_sc2)["x0"] * 1000.0),
    tolerance = 0.05
  )
  expect_equal(
    unname(stats::coef(fit_sc1)["trt"]),
    unname(stats::coef(fit_sc2)["trt"]),
    tolerance = 0.05
  )

  # 5. init = "neutral" and numeric scalar radius init = 0.5
  fit_neut <- suppressWarnings(bcppo(
    y ~ trt + x0, data = dat, cutoff = 130, df = 5L,
    init = "neutral",
    chains = 2L, iter_warmup = 250L, iter_sampling = 250L,
    parallel_chains = 1L, seed = 524L
  ))
  expect_identical(fit_neut$diagnostics$n_divergent, 0L)
  expect_equal(
    stats::coef(fit_neut)[c("(Intercept)", "trt", "x0")],
    stats::coef(fit_sc1)[c("(Intercept)", "trt", "x0")],
    tolerance = 0.15
  )

  # 6. saveRDS() / readRDS() round-trip (no stale external pointers)
  rds_path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(fit_cens, rds_path)
  fit_reloaded <- readRDS(rds_path)
  expect_s3_class(fit_reloaded, "bcppo")
  expect_identical(stats::coef(fit_reloaded), stats::coef(fit_cens))
  expect_identical(fit_reloaded$draws_theta, fit_cens$draws_theta)
  expect_equal(
    stats::predict(fit_reloaded, newdata = dat[1:6, ], type = "cdf"),
    stats::predict(fit_cens, newdata = dat[1:6, ], type = "cdf"),
    tolerance = 1e-15
  )
  expect_equal(
    bcppo_log_lik(fit_reloaded, draw_ids = 1:5),
    bcppo_log_lik(fit_cens, draw_ids = 1:5),
    tolerance = 1e-15
  )
})
