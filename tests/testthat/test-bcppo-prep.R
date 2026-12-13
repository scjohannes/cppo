# Pure-R unit tests for R/bcppo-priors.R, R/bcppo-stan.R guards, and R/bcppo.R
# validation helpers. Never requires stanli and always runs.

make_bcppo_prep_data <- function(n = 80L, seed = 401L) {
  set.seed(seed)
  trt <- rep(c(0, 1), length.out = n)
  x0 <- stats::rnorm(n, mean = 2.0, sd = 3.0)
  age <- stats::runif(n, 30, 80)
  site <- factor(paste0("S", rep(seq_len(5L), length.out = n)))
  ward <- factor(paste0("W", rep(seq_len(3L), each = ceiling(n / 3L))[seq_len(n)]))
  y <- 130 - 4.0 * trt + 1.5 * x0 + 2.0 * sin((age - 55) / 10) +
    stats::rnorm(n, sd = ifelse(trt == 1, 7.0, 5.0))
  data.frame(
    y = y,
    trt = trt,
    x0 = x0,
    age = age,
    site = site,
    ward = ward,
    w = stats::runif(n, 0.5, 1.5)
  )
}

build_bcppo_prep_bundle <- function(
  formula,
  data,
  non_po = NULL,
  cutoff = 130,
  window = NULL,
  df = 5L,
  weights = NULL,
  non_po_sp = NULL,
  penalty_ratio = 1.0,
  priors = bcppo_priors()
) {
  mf_call <- call("model.frame", data = data)
  w_expr <- substitute(weights)
  if (!is.null(w_expr)) {
    mf_call$weights <- w_expr
  }
  des <- cppo_build_design(
    formula = formula,
    data = data,
    non_po = non_po,
    mf_call = mf_call,
    parent_env = environment(),
    na.action = stats::na.omit
  )
  rep_idx <- des$rep_idx
  resp <- cppo_parse_response(des$y_raw, window = window)
  knot_spec <- cppo_make_knots(
    y_lo = resp$a[rep_idx],
    y_hi = resp$b[rep_idx],
    obs_type = resp$obs_type[rep_idx],
    df = df,
    cutoff = cutoff,
    window = window
  )
  a_safe <- ifelse(is.finite(resp$a), resp$a, knot_spec$anchor)
  b_safe <- ifelse(is.finite(resp$b), resp$b, knot_spec$anchor)
  eval_a <- cppo_eval_ispline(a_safe, knot_spec)
  eval_b <- cppo_eval_ispline(b_safe, knot_spec)

  prep <- bcppo_prepare_stan_data(
    des = des,
    resp = resp,
    knot_spec = knot_spec,
    It_a = eval_a$It,
    M_a = eval_a$M,
    It_b = eval_b$It,
    non_po_sp = non_po_sp,
    penalty_ratio = penalty_ratio,
    priors = priors
  )
  list(
    des = des,
    resp = resp,
    knot_spec = knot_spec,
    It_a = eval_a$It,
    M_a = eval_a$M,
    It_b = eval_b$It,
    prep = prep
  )
}

test_that("bcppo_priors() validates inputs, sets defaults, and prints cleanly", {
  p <- bcppo_priors()
  expect_s3_class(p, "bcppo_priors")
  expect_identical(p$intercept_sd, 5.0)
  expect_identical(p$intercept_mean, 0.0)
  expect_identical(p$beta_sd, 2.5)
  expect_identical(p$beta_mean, 0.0)
  expect_null(p$beta_prior)
  expect_null(p$eta_mean)
  expect_identical(p$eta_sd, 2.5)
  expect_identical(unname(p$smooth_sd), 1.5)
  expect_identical(p$smooth_df, 3.0)
  expect_identical(unname(p$re_sd), 1.0)
  expect_identical(p$re_df, 3.0)
  expect_identical(unname(p$npo_sd), 1.0)
  expect_true(is.infinite(p$npo_df))
  expect_true(p$autoscale)

  out_def <- capture.output(ret <- print(p))
  expect_identical(ret, p)
  expect_true(any(grepl("bcppo prior specification", out_def)))
  expect_true(any(grepl("autoscaled", out_def)))
  expect_true(any(grepl("Half-Normal", out_def)))
  expect_true(any(grepl("Half-Student-t", out_def)))

  # All supported beta_prior formats + named scale vectors + raw scale print
  p2 <- bcppo_priors(
    intercept_mean = -0.5,
    intercept_sd = 3.0,
    beta_mean = 0.1,
    beta_sd = 1.5,
    beta_prior = list(
      trt = 0.8,
      x0 = c(-0.2, 0.4),
      z = list(mean = 0.5, sd = 1.2),
      z_no_mean = list(sd = 0.9)
    ),
    eta_mean = 0.0,
    eta_sd = 2.0,
    smooth_sd = c("s(age)" = 1.2),
    smooth_df = Inf,
    re_sd = c(site = 0.7),
    re_df = 5.0,
    npo_sd = c(trt = 0.5, "s(x0):y" = 0.4),
    npo_df = 4.0,
    autoscale = FALSE
  )
  expect_equal(p2$beta_prior$trt, c(mean = 0.0, sd = 0.8))
  expect_equal(p2$beta_prior$x0, c(mean = -0.2, sd = 0.4))
  expect_equal(p2$beta_prior$z, c(mean = 0.5, sd = 1.2))
  expect_equal(p2$beta_prior$z_no_mean, c(mean = 0.0, sd = 0.9))
  out_p2 <- capture.output(print(p2))
  expect_true(any(grepl("raw scale", out_p2)))
  expect_true(any(grepl("Slope overrides", out_p2)))

  # Named numeric vector beta_prior
  p_vec <- bcppo_priors(beta_prior = c(trt = 1.2, x0 = 0.5))
  expect_equal(p_vec$beta_prior$trt, c(mean = 0.0, sd = 1.2))
  expect_equal(p_vec$beta_prior$x0, c(mean = 0.0, sd = 0.5))

  # Validation errors
  expect_error(bcppo_priors(intercept_sd = 0), "positive")
  expect_error(bcppo_priors(intercept_sd = -1), "positive")
  expect_error(bcppo_priors(intercept_mean = NA), "finite")
  expect_error(bcppo_priors(beta_sd = Inf), "positive")
  expect_error(bcppo_priors(beta_mean = Inf), "finite")
  expect_error(bcppo_priors(beta_prior = list()), "named")
  expect_error(bcppo_priors(beta_prior = c(1.0, 2.0)), "unique non-empty names")
  expect_error(bcppo_priors(beta_prior = list(a = 1, a = 2)), "unique non-empty names")
  expect_error(bcppo_priors(beta_prior = list(a = list(mean = 0))), "\\$sd")
  expect_error(bcppo_priors(beta_prior = list(a = c(1, 2, 3))), "invalid entry")
  expect_error(bcppo_priors(eta_mean = c(1, NA)), "finite")
  expect_error(bcppo_priors(eta_sd = c(1, 0)), "positive")
  expect_error(bcppo_priors(smooth_sd = c(1, 2)), "named numeric vector")
  expect_error(bcppo_priors(smooth_sd = c(a = 1, a = 2)), "unique|duplicate")
  expect_error(bcppo_priors(smooth_df = 0.5), ">= 1")
  expect_error(bcppo_priors(re_df = NA), ">= 1")
  expect_error(bcppo_priors(npo_sd = -0.2), "positive")
  expect_error(bcppo_priors(autoscale = NA), "TRUE")
})

test_that("bcppo_resolve_priors() autoscales continuous covariates and respects overrides", {
  set.seed(402L)
  n <- 60L
  x_bin <- rep(c(0, 1), length.out = n)
  x_cont <- stats::rnorm(n, mean = 10, sd = 4.5)
  X_cov <- cbind(trt = x_bin, x0 = x_cont)

  pr_auto <- bcppo_resolve_priors(
    priors = bcppo_priors(beta_sd = 2.5, beta_mean = 0.2, autoscale = TRUE),
    X_cov_active = X_cov,
    cov_names = c("trt", "x0"),
    sm_null_names = "s(age).null1",
    J = 6L,
    sm_labels = "s(age)",
    re_labels = "site",
    npo_p_labels = "trt",
    npo_2d_labels = "s(x0)"
  )
  # Binary {0,1} stays unscaled; continuous divided by sd; smooth nullspace stays beta_sd
  expect_equal(pr_auto$beta_sd[1L], 2.5, tolerance = 1e-12)
  expect_equal(pr_auto$beta_sd[2L], 2.5 / stats::sd(x_cont), tolerance = 1e-12)
  expect_equal(pr_auto$beta_sd[3L], 2.5, tolerance = 1e-12)
  expect_equal(pr_auto$beta_mean, rep(0.2, 3L))
  expect_equal(pr_auto$eta_mean, rep(log(8.0 / 6.0), 6L))
  expect_equal(pr_auto$eta_sd, rep(2.5, 6L))
  expect_identical(pr_auto$npo_df, 0.0) # Inf mapped to 0.0 for Stan
  expect_identical(pr_auto$sm_df, 3.0)

  # autoscale = FALSE leaves continuous unscaled
  pr_raw <- bcppo_resolve_priors(
    priors = bcppo_priors(beta_sd = 2.5, autoscale = FALSE),
    X_cov_active = X_cov,
    cov_names = c("trt", "x0"),
    sm_null_names = character(0L),
    J = 5L,
    sm_labels = character(0L),
    re_labels = character(0L),
    npo_p_labels = character(0L),
    npo_2d_labels = character(0L)
  )
  expect_equal(pr_raw$beta_sd, c(2.5, 2.5))

  # Explicit beta_prior override is NOT autoscaled; named term scales & warnings
  expect_warning(
    pr_ovr <- bcppo_resolve_priors(
      priors = bcppo_priors(
        beta_prior = list(x0 = c(-0.3, 0.7), ghost = 1.0),
        eta_mean = seq(-1, 1, length.out = 5L),
        eta_sd = rep(1.5, 5L),
        smooth_sd = c("s(age)" = 0.8),
        re_sd = c("re:site" = 0.6),
        npo_sd = c("npo:trt" = 0.5, "s(x0):y" = 0.4, "npo:s(x0):x" = 0.9)
      ),
      X_cov_active = X_cov,
      cov_names = c("trt", "x0"),
      sm_null_names = character(0L),
      J = 5L,
      sm_labels = "s(age)",
      re_labels = "site",
      npo_p_labels = "trt",
      npo_2d_labels = "s(x0)"
    ),
    "Unknown coefficient"
  )
  expect_equal(pr_ovr$beta_mean[2L], -0.3)
  expect_equal(pr_ovr$beta_sd[2L], 0.7)
  expect_equal(pr_ovr$sm_sd, 0.8)
  expect_equal(pr_ovr$re_sd, 0.6)
  expect_equal(pr_ovr$npo_p_sd, 0.5)
  expect_equal(pr_ovr$npo_2dy_sd, 0.4)
  expect_equal(pr_ovr$npo_2dx_sd, 0.9)

  # Wrong eta_mean / eta_sd vector length errors
  expect_error(
    bcppo_resolve_priors(
      priors = bcppo_priors(eta_mean = c(0, 1)),
      X_cov_active = X_cov, cov_names = c("trt", "x0"), sm_null_names = character(0L),
      J = 5L, sm_labels = character(0L), re_labels = character(0L),
      npo_p_labels = character(0L), npo_2d_labels = character(0L)
    ),
    "length 1 or J"
  )
  expect_error(
    bcppo_resolve_priors(
      priors = bcppo_priors(eta_sd = c(1, 2)),
      X_cov_active = X_cov, cov_names = c("trt", "x0"), sm_null_names = character(0L),
      J = 5L, sm_labels = character(0L), re_labels = character(0L),
      npo_p_labels = character(0L), npo_2d_labels = character(0L)
    ),
    "length 1 or J"
  )
})

test_that("bcppo_prepare_stan_data() partitions censoring, window, weights, and zero-weight rows exactly", {
  dat <- make_bcppo_prep_data(n = 60L, seed = 403L)
  # Construct exact (0), left (1), right (2), interval (3), and uninformative (4)
  lo <- dat$y
  hi <- dat$y
  lo[1:10] <- -Inf
  hi[1:10] <- 122
  lo[11:20] <- 138
  hi[11:20] <- Inf
  lo[21:30] <- 125
  hi[21:30] <- 135
  lo[31:35] <- -Inf
  hi[31:35] <- Inf
  dat$yc <- cens_y(lo, hi)

  b <- build_bcppo_prep_bundle(yc ~ trt + x0, data = dat, cutoff = 130, df = 5L)
  sd_data <- b$prep$stan_data
  expect_identical(sd_data$N0, 25L)
  expect_identical(sd_data$N1, 10L)
  expect_identical(sd_data$N2, 10L)
  expect_identical(sd_data$N3, 10L)
  expect_identical(sd_data$has_weights, 0L)
  expect_identical(nrow(sd_data$It_a0), 25L)
  expect_identical(nrow(sd_data$It_b1), 10L)
  expect_identical(nrow(sd_data$It_a2), 10L)
  expect_identical(nrow(sd_data$It_diff3), 10L)
  expect_true(all(sd_data$It_diff3 >= 0.0))
  expect_equal(sd_data$It_diff3, pmax(sd_data$It_b3 - sd_data$It_a3, 0.0), tolerance = 1e-15)

  # Window clamping turns tails into left/right/uninformative cleanly
  b_win <- build_bcppo_prep_bundle(y ~ trt + x0, data = dat, cutoff = 130, window = c(123, 137), df = 5L)
  expect_true(b_win$prep$stan_data$N1 > 0L)
  expect_true(b_win$prep$stan_data$N2 > 0L)
  expect_identical(
    b_win$prep$stan_data$N0 + b_win$prep$stan_data$N1 +
      b_win$prep$stan_data$N2 + b_win$prep$stan_data$N3,
    b_win$prep$transforms$N
  )

  # Weighted + zero-weight exclusion invariance
  dat_base <- dat
  dat_base$wt <- dat$w
  extra <- dat_base[1:8, ]
  extra$y <- extra$y + 500
  extra$x0 <- extra$x0 + 100
  extra$wt <- 0.0
  dat_zero <- rbind(dat_base, extra)

  b_base <- build_bcppo_prep_bundle(y ~ trt + x0, non_po = ~ trt + x0, data = dat_base, weights = wt, df = 5L)
  b_zero <- build_bcppo_prep_bundle(y ~ trt + x0, non_po = ~ trt + x0, data = dat_zero, weights = wt, df = 5L)
  expect_identical(b_base$prep$stan_data$has_weights, 1L)
  expect_equal(b_base$prep$stan_data, b_zero$prep$stan_data, tolerance = 1e-14)
  expect_equal(b_base$prep$transforms$x_lin_bar, b_zero$prep$transforms$x_lin_bar, tolerance = 1e-14)

  # All zero-weight rows -> clear error in bcppo_prepare_stan_data()
  des_zero <- b$des
  des_zero$weights[] <- 0.0
  expect_error(
    bcppo_prepare_stan_data(
      des = des_zero, resp = b$resp, knot_spec = b$knot_spec,
      It_a = b$It_a, M_a = b$M_a, It_b = b$It_b
    ),
    "No informative positive-weight observations"
  )
})

test_that("bcppo_prepare_stan_data() handles QR, rank-deficient fallback, P_lin = 0, smooths, RE, and 2D non_po", {
  dat <- make_bcppo_prep_data(n = 80L, seed = 404L)

  # 1. Intercept-only (P_lin = 0)
  b0 <- build_bcppo_prep_bundle(y ~ 1, data = dat, cutoff = 130, df = 5L)
  expect_identical(b0$prep$stan_data$P_lin, 0L)
  expect_identical(b0$prep$stan_data$use_qr, 0L)
  expect_identical(dim(b0$prep$stan_data$X_lin), c(80L, 0L))
  expect_identical(dim(b0$prep$stan_data$R_ast_inv), c(0L, 0L))

  # 2. Full-rank QR (use_qr = 1L)
  b_qr <- build_bcppo_prep_bundle(y ~ trt + x0, data = dat, cutoff = 130, df = 5L)
  expect_identical(b_qr$prep$stan_data$use_qr, 1L)
  Q_ast <- b_qr$prep$stan_data$X_lin
  expect_equal(crossprod(Q_ast) / (nrow(dat) - 1.0), diag(2L), tolerance = 1e-12)
  # Q_ast %*% R_ast == X_lin_c
  X_c <- scale(cbind(dat$trt, dat$x0), center = TRUE, scale = FALSE)
  expect_equal(Q_ast %*% b_qr$prep$transforms$R_ast, unname(X_c), ignore_attr = TRUE, tolerance = 1e-12)

  # 3. Rank-deficient collinear covariate triggers safe fallback (use_qr = 0L)
  dat_col <- dat
  dat_col$x_dup <- dat$x0 * 2.0
  # Manually construct a collinear X_lin_c by injecting duplicate column
  b_rd <- build_bcppo_prep_bundle(y ~ trt + x0, data = dat, cutoff = 130, df = 5L)
  des_dup <- b_rd$des
  des_dup$X_lp <- cbind(des_dup$X_lp, x_dup = des_dup$X_lp[, "x0"])
  prep_rd <- bcppo_prepare_stan_data(
    des = des_dup,
    resp = b_rd$resp,
    knot_spec = b_rd$knot_spec,
    It_a = b_rd$It_a,
    M_a = b_rd$M_a,
    It_b = b_rd$It_b
  )
  expect_identical(prep_rd$stan_data$use_qr, 0L)
  expect_equal(prep_rd$stan_data$R_ast_inv, diag(3L))

  # 4. Full combined model with free + fixed sp across 1D smooth, RE, parametric & 2D non-PO
  b_all <- build_bcppo_prep_bundle(
    y ~ trt + x0 + s(age, k = 6) + s(x0, k = 5, sp = 4.0) + (1 | site) + re(ward, sp = 2.0),
    non_po = ~ trt + s(age, k = 5),
    data = dat,
    cutoff = 130,
    df = 5L,
    non_po_sp = c(3.0, NA, 5.0)
  )
  sd_a <- b_all$prep$stan_data
  tr_a <- b_all$prep$transforms

  # Integer storage modes on all int fields
  int_fields <- c(
    "N0", "N1", "N2", "N3", "J", "has_weights", "P_lin", "use_qr",
    "M_sm", "M_sm_free", "P_sm_pen", "sm_pen_block", "sm_free_idx",
    "M_re", "M_re_free", "P_re_tot", "re_obs_idx", "re_level_block", "re_free_idx",
    "M_npo_p", "M_npo_p_free", "K_npo_p", "npo_p_col_block", "npo_p_free_idx",
    "M_npo_2d", "M_npo_2d_y_free", "M_npo_2d_x_free", "K_npo_2d",
    "npo_2d_col_block", "npo_2d_y_free_idx", "npo_2d_x_free_idx"
  )
  for (f in int_fields) {
    expect_type(sd_a[[f]], "integer")
  }

  expect_identical(sd_a$M_sm, 2L)
  expect_identical(sd_a$M_sm_free, 1L)
  expect_equal(sd_a$sm_free_idx, c(1L, 0L))
  expect_equal(sd_a$sm_tau_fixed[2L], 1.0 / sqrt(4.0))

  expect_identical(sd_a$M_re, 2L)
  expect_identical(sd_a$M_re_free, 1L)
  expect_equal(sd_a$re_free_idx, c(1L, 0L))
  expect_equal(sd_a$re_tau_fixed[2L], 1.0 / sqrt(2.0))

  expect_identical(sd_a$M_npo_p, 1L)
  expect_identical(sd_a$M_npo_p_free, 0L)
  expect_equal(sd_a$npo_p_tau_fixed, 1.0 / sqrt(3.0))

  expect_identical(sd_a$M_npo_2d, 1L)
  expect_identical(sd_a$M_npo_2d_y_free, 1L)
  expect_identical(sd_a$M_npo_2d_x_free, 0L)
  expect_equal(sd_a$npo_2d_tau_x_fixed, 1.0 / sqrt(5.0))

  # Spectral whitening check: L_y_inv_T^T %*% L_y_inv_T == S_y^{-1}
  S_y <- cppo_nonpo_penalty(J = sd_a$J, penalty_ratio = 1.0, n_cols = 1L)$S
  expect_equal(crossprod(sd_a$L_y_inv_T), solve(S_y), tolerance = 1e-12)
  expect_equal(
    tr_a$sp_names,
    c("s(age)", "s(x0)", "re:site", "re:ward", "npo:trt", "npo:s(age):y", "npo:s(age):x")
  )
  expect_equal(
    unname(tr_a$sp_is_fixed),
    c(FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE)
  )
})

test_that("bcppo_make_inits() builds reproducible warm-start, neutral, and custom inits without mutating RNG", {
  dat <- make_bcppo_prep_data(n = 80L, seed = 405L)
  b <- build_bcppo_prep_bundle(
    y ~ trt + x0 + s(age, k = 6) + (1 | site),
    non_po = ~ trt + s(x0, k = 5),
    data = dat,
    cutoff = 130,
    df = 5L
  )

  set.seed(999L)
  rng_before <- .Random.seed
  inits_cppo_1 <- bcppo_make_inits(
    init = "cppo", chains = 2L, seed = 123L, prep = b$prep,
    des = b$des, resp = b$resp, knot_spec = b$knot_spec,
    It_a = b$It_a, M_a = b$M_a, It_b = b$It_b
  )
  expect_identical(.Random.seed, rng_before)

  inits_cppo_2 <- bcppo_make_inits(
    init = "cppo", chains = 2L, seed = 123L, prep = b$prep,
    des = b$des, resp = b$resp, knot_spec = b$knot_spec,
    It_a = b$It_a, M_a = b$M_a, It_b = b$It_b
  )
  expect_identical(inits_cppo_1, inits_cppo_2)
  expect_length(inits_cppo_1, 2L)
  expect_false(isTRUE(all.equal(inits_cppo_1[[1L]]$beta0_c, inits_cppo_1[[2L]]$beta0_c)))
  for (ch in 1:2) {
    for (el in inits_cppo_1[[ch]]) {
      expect_true(all(is.finite(el)))
    }
    expect_true(all(inits_cppo_1[[ch]]$tau_sm_free >= 0.05))
    expect_true(all(inits_cppo_1[[ch]]$tau_re_free >= 0.05))
    expect_true(all(inits_cppo_1[[ch]]$tau_npo_p_free >= 0.05))
    expect_true(all(inits_cppo_1[[ch]]$tau_npo_2d_y_free >= 0.05))
    expect_true(all(inits_cppo_1[[ch]]$tau_npo_2d_x_free >= 0.05))
  }

  # Neutral inits
  inits_neut <- bcppo_make_inits(
    init = "neutral", chains = 2L, seed = 123L, prep = b$prep,
    des = b$des, resp = b$resp, knot_spec = b$knot_spec
  )
  expect_length(inits_neut, 2L)
  expect_true(all(is.finite(inits_neut[[1L]]$eta_raw)))

  # Passthroughs and error handling
  expect_identical(bcppo_make_inits(0.5, 2L, 1L, b$prep), 0.5)
  expect_null(bcppo_make_inits(NULL, 2L, 1L, b$prep))
  custom_l <- list(beta0_c = 0.0)
  expect_identical(bcppo_make_inits(custom_l, 2L, 1L, b$prep), custom_l)
  custom_f <- function() list(beta0_c = 0.0)
  expect_identical(bcppo_make_inits(custom_f, 2L, 1L, b$prep), custom_f)
  expect_error(bcppo_make_inits("invalid_mode", 2L, 1L, b$prep))
  expect_error(bcppo_make_inits(TRUE, 2L, 1L, b$prep))
})

test_that("bcppo_reconstruct_draws() matches Stan whitened LP and log_W identically", {
  dat <- make_bcppo_prep_data(n = 75L, seed = 406L)
  b <- build_bcppo_prep_bundle(
    y ~ trt + x0 + s(age, k = 6) + s(x0, k = 5, sp = 4.0) + (1 | site),
    non_po = ~ trt + s(age, k = 5),
    data = dat,
    cutoff = 130,
    df = 5L,
    non_po_sp = c(NA, NA, 3.0)
  )
  sd_data <- b$prep$stan_data
  tr <- b$prep$transforms
  J <- sd_data$J
  N <- tr$N

  # Synthesize a 3D [iter, chain, raw_var] array matching inst/stan/bcppo.stan parameters
  n_iter <- 4L
  n_chains <- 2L
  S <- n_iter * n_chains
  set.seed(407L)

  make_vec_cols <- function(prefix, k, pos = FALSE) {
    if (k == 0L) return(list(mat = matrix(0.0, S, 0L), nms = character(0L)))
    vals <- if (pos) stats::runif(S * k, 0.2, 1.5) else stats::rnorm(S * k, 0, 0.6)
    list(mat = matrix(vals, nrow = S, ncol = k), nms = paste0(prefix, "[", seq_len(k), "]"))
  }
  make_mat_cols <- function(prefix, nr, nc) {
    if (nr == 0L || nc == 0L) return(list(mat = matrix(0.0, S, 0L), nms = character(0L)))
    # Stan column-major order: [1,1], [2,1], ..., [nr, nc]
    nms <- as.character(outer(seq_len(nr), seq_len(nc), function(i, j) paste0(prefix, "[", i, ",", j, "]")))
    mat <- matrix(stats::rnorm(S * nr * nc, 0, 0.5), nrow = S, ncol = nr * nc)
    list(mat = mat, nms = nms)
  }

  parts <- list(
    list(mat = matrix(stats::rnorm(S), nrow = S, ncol = 1L), nms = "beta0_c"),
    make_vec_cols("theta_lin", sd_data$P_lin),
    make_vec_cols("eta_raw", J),
    make_vec_cols("tau_sm_free", sd_data$M_sm_free, pos = TRUE),
    make_vec_cols("z_sm", sd_data$P_sm_pen),
    make_vec_cols("tau_re_free", sd_data$M_re_free, pos = TRUE),
    make_vec_cols("z_re", sd_data$P_re_tot),
    make_vec_cols("tau_npo_p_free", sd_data$M_npo_p_free, pos = TRUE),
    make_mat_cols("z_npo_p", sd_data$K_npo_p, J),
    make_vec_cols("tau_npo_2d_y_free", sd_data$M_npo_2d_y_free, pos = TRUE),
    make_vec_cols("tau_npo_2d_x_free", sd_data$M_npo_2d_x_free, pos = TRUE),
    make_mat_cols("z_npo_2d", sd_data$K_npo_2d, J)
  )
  raw_mat <- do.call(cbind, lapply(parts, `[[`, "mat"))
  raw_nms <- unlist(lapply(parts, `[[`, "nms"), use.names = FALSE)
  raw_arr <- array(
    raw_mat,
    dim = c(n_iter, n_chains, length(raw_nms)),
    dimnames = list(iteration = NULL, chain = NULL, variable = raw_nms)
  )

  rec <- bcppo_reconstruct_draws(raw_arr, b$prep)
  expect_identical(dim(rec$draws_theta), c(S, tr$P))
  expect_identical(colnames(rec$draws_theta), tr$theta_names)
  expect_identical(dim(rec$draws_theta_array), c(n_iter, n_chains, tr$P))
  expect_identical(colnames(rec$draws_tau), tr$sp_names)
  expect_equal(rec$draws_lambda, 1.0 / rec$draws_tau^2, tolerance = 1e-14)
  # Fixed tau columns must stay exact
  expect_equal(unname(rec$draws_tau[, "s(x0)"]), rep(1.0 / sqrt(4.0), S), tolerance = 1e-15)
  expect_equal(unname(rec$draws_tau[, "npo:s(age):x"]), rep(1.0 / sqrt(3.0), S), tolerance = 1e-15)

  # Exact mathematical round-trip: compare Stan whitened LP & log_W against
  # reconstructed theta evaluated on original design matrices X_lp and Z!
  X_act <- b$des$X_lp[tr$active_idx, , drop = FALSE]
  Z_act <- b$des$Z[tr$active_idx, , drop = FALSE]

  for (s in seq_len(S)) {
    th_s <- rec$draws_theta[s, ]
    lp_orig <- as.numeric(X_act %*% th_s[seq_len(tr$P_lp)])

    # Stan-side LP calculation directly from raw_mat[s, ]
    get_v <- function(nm) unname(raw_mat[s, match(nm, raw_nms)])
    beta0_c_s <- get_v("beta0_c")
    theta_lin_s <- get_v(paste0("theta_lin[", seq_len(sd_data$P_lin), "]"))
    tau_sm_s <- c(get_v("tau_sm_free[1]"), sd_data$sm_tau_fixed[2L])
    z_sm_s <- get_v(paste0("z_sm[", seq_len(sd_data$P_sm_pen), "]"))
    tau_re_s <- get_v("tau_re_free[1]")
    z_re_s <- get_v(paste0("z_re[", seq_len(sd_data$P_re_tot), "]"))

    lp_stan <- rep(beta0_c_s, N) +
      as.numeric(sd_data$X_lin %*% theta_lin_s) +
      as.numeric(sd_data$X_sm_pen %*% (tau_sm_s[sd_data$sm_pen_block] * z_sm_s)) +
      (tau_re_s * z_re_s)[sd_data$re_obs_idx[1L, ]]

    expect_equal(lp_orig, lp_stan, tolerance = 1e-12)

    # Original-space log_W = eta + Z * D
    eta_orig <- th_s[(tr$P_lp + 1L):(tr$P_lp + J)]
    D_orig <- matrix(th_s[(tr$P_lp + J + 1L):tr$P], nrow = tr$K_npo, ncol = J, byrow = TRUE)
    log_W_orig <- sweep(Z_act %*% D_orig, 2L, eta_orig, "+")

    # Stan-side log_W calculation directly from raw_mat[s, ]
    eta_stan <- sd_data$prior_eta_mean + sd_data$prior_eta_sd * get_v(paste0("eta_raw[", seq_len(J), "]"))
    tau_p_s <- get_v("tau_npo_p_free[1]")
    z_p_s <- matrix(0.0, nrow = sd_data$K_npo_p, ncol = J)
    for (k in seq_len(sd_data$K_npo_p)) {
      z_p_s[k, ] <- get_v(paste0("z_npo_p[", k, ",", seq_len(J), "]"))
    }
    D_p_stan <- (tau_p_s * z_p_s) %*% sd_data$L_y_inv_T

    ty_s <- get_v("tau_npo_2d_y_free[1]")
    tx_s <- sd_data$npo_2d_tau_x_fixed[1L]
    z_2d_s <- matrix(0.0, nrow = sd_data$K_npo_2d, ncol = J)
    scaled_2d <- matrix(0.0, nrow = sd_data$K_npo_2d, ncol = J)
    for (k in seq_len(sd_data$K_npo_2d)) {
      z_2d_s[k, ] <- get_v(paste0("z_npo_2d[", k, ",", seq_len(J), "]"))
      if (sd_data$sqrt_ev_x_2d[k] == 0.0) {
        scaled_2d[k, ] <- z_2d_s[k, ] * (ty_s / sd_data$sqrt_ev_y)
      } else {
        scaled_2d[k, ] <- z_2d_s[k, ] * (ty_s * tx_s) /
          sqrt((tx_s * sd_data$sqrt_ev_y)^2 + (ty_s * sd_data$sqrt_ev_x_2d[k])^2)
      }
    }
    D_2d_star_stan <- scaled_2d %*% sd_data$U_y_T

    log_W_stan <- sweep(
      sd_data$Z_p %*% D_p_stan + sd_data$Z_2d_star %*% D_2d_star_stan,
      2L, eta_stan, "+"
    )
    expect_equal(log_W_orig, log_W_stan, tolerance = 1e-12)
  }

  # Error on bad dimensions or missing column
  expect_error(bcppo_reconstruct_draws(matrix(1, 2, 2), b$prep), "3D numeric array")
  expect_error(bcppo_reconstruct_draws(raw_arr[, , -1L, drop = FALSE], b$prep), "Missing expected Stan parameter")
})

test_that("bcppo_check_stanli(), bcppo() pre-checks, and pure-R split-Rhat fallback handle errors cleanly", {
  # Mock stanli unavailable -> actionable runtime error message
  if (requireNamespace("stanli", quietly = TRUE)) {
    testthat::local_mocked_bindings(
      stanli_available = function() FALSE,
      .package = "stanli"
    )
    expect_error(bcppo_check_stanli(), "stanli_install")
  } else {
    expect_error(bcppo_check_stanli(), "install\\.packages")
  }

  # bcppo() argument validation runs before stanli check
  dat <- make_bcppo_prep_data(n = 30L, seed = 408L)
  expect_error(bcppo(y ~ trt, data = dat, priors = "bad"), "bcppo_priors")
  expect_error(bcppo(y ~ trt, data = dat, cutoff = c(120, 130)), "single finite numeric")
  expect_error(bcppo(y ~ trt, data = dat, window = c(140, 120)), "L < U")
  expect_error(bcppo(y ~ trt, data = dat, df = 2L), ">= 3")
  expect_error(bcppo(y ~ trt, data = dat, knots = c(120, NA)), "finite numeric")
  expect_error(bcppo(y ~ trt, data = dat, penalty_ratio = -1), "non-negative")

  # Pure-R fallback split-Rhat / ESS helper
  set.seed(409L)
  good_chains <- matrix(stats::rnorm(400L), nrow = 200L, ncol = 2L)
  diag_good <- bcppo_split_rhat_ess_1d(good_chains)
  expect_true(is.finite(diag_good[["rhat"]]) && diag_good[["rhat"]] < 1.05)
  expect_true(is.finite(diag_good[["ess_bulk"]]) && diag_good[["ess_bulk"]] > 50)

  const_chains <- matrix(1.0, nrow = 20L, ncol = 2L)
  diag_const <- bcppo_split_rhat_ess_1d(const_chains)
  expect_true(all(is.na(diag_const)))
})
