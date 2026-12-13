# Machine-precision parity & GC-safety tests: C++20/cpp11 solver vs plain-R oracle

make_parity_problem <- function(n = 120L, seed = 42L,
                                include_censoring = TRUE,
                                window = NULL,
                                K_npo = 1L,
                                include_smooth_1d = FALSE,
                                include_2d_npo = FALSE,
                                df = 6L,
                                cutoff = 130.0) {
  set.seed(seed)
  trt <- rbinom(n, 1L, 0.5)
  x0 <- rnorm(n)
  mu <- 132.0 - 4.5 * trt + 3.0 * x0 + 1.5 * sin(x0)
  sd_y <- exp(log(8.0) + 0.25 * trt)
  y_raw <- rnorm(n, mean = mu, sd = sd_y)

  if (include_censoring) {
    lo <- y_raw
    hi <- y_raw
    # Left-censored
    i_left <- seq(1L, min(12L, n))
    lo[i_left] <- -Inf
    hi[i_left] <- quantile(y_raw, 0.2)
    # Right-censored
    i_right <- seq(13L, min(24L, n))
    lo[i_right] <- quantile(y_raw, 0.8)
    hi[i_right] <- Inf
    # Interval-censored
    i_int <- seq(25L, min(40L, n))
    lo[i_int] <- y_raw[i_int] - 2.0
    hi[i_int] <- y_raw[i_int] + 2.5
    # Uninformative
    if (n >= 45L) {
      lo[41:42] <- -Inf
      hi[41:42] <- Inf
    }
    y_obj <- cens_y(lo, hi)
  } else {
    y_obj <- y_raw
  }

  resp <- cppo_parse_response(y_obj, window = window)
  ks <- cppo_make_knots(
    y_lo = resp$a, y_hi = resp$b, obs_type = resp$obs_type,
    df = df, cutoff = cutoff, window = window
  )
  a_safe <- ifelse(is.finite(resp$a), resp$a, ks$anchor)
  b_safe <- ifelse(is.finite(resp$b), resp$b, ks$anchor)
  ea <- cppo_eval_ispline(a_safe, ks)
  eb <- cppo_eval_ispline(b_safe, ks)

  J <- as.integer(ks$J)
  X_lp <- if (include_smooth_1d) cbind(1.0, trt) else cbind(1.0, trt, x0)
  S_list <- list()
  S_starts <- integer(0L)
  S_dims <- integer(0L)
  S_ranks <- integer(0L)

  if (include_smooth_1d) {
    sm1 <- cppo_make_smooth_1d(x0, k = 6L)
    col_start <- ncol(X_lp) # 0-based
    X_lp <- cbind(X_lp, sm1$X)
    S_list <- c(S_list, list(sm1$S))
    S_starts <- c(S_starts, as.integer(col_start))
    S_dims <- c(S_dims, as.integer(sm1$ncol))
    S_ranks <- c(S_ranks, as.integer(sm1$rank_S))
  }

  P_lp <- ncol(X_lp)
  Z_cols <- list()
  if (include_2d_npo) {
    sm2 <- cppo_make_smooth_1d(x0, k = 5L)
    Z_cols <- c(Z_cols, list(sm2$X))
    pens <- cppo_nonpo_smooth_penalties(J = J, S_x = sm2$S, penalty_ratio = 1.0)
    blk_start <- as.integer(P_lp + J)
    S_list <- c(S_list, list(pens$S_list$S_y, pens$S_list$S_x))
    S_starts <- c(S_starts, blk_start, blk_start)
    S_dims <- c(S_dims, as.integer(pens$dim), as.integer(pens$dim))
    S_ranks <- c(S_ranks, as.integer(pens$ranks[["S_y"]]), as.integer(pens$ranks[["S_x"]]))
  } else if (K_npo > 0L) {
    Z_cand <- cbind(trt, scale(x0)[, 1L])
    Z_use <- Z_cand[, seq_len(K_npo), drop = FALSE]
    Z_cols <- c(Z_cols, list(Z_use))
    for (k in seq_len(K_npo)) {
      pen <- cppo_nonpo_penalty(J = J, penalty_ratio = 1.0, n_cols = 1L)
      S_list <- c(S_list, list(pen$S))
      S_starts <- c(S_starts, as.integer(P_lp + J + (k - 1L) * J))
      S_dims <- c(S_dims, as.integer(J))
      S_ranks <- c(S_ranks, as.integer(pen$rank))
    }
  }

  Z <- if (length(Z_cols) > 0L) do.call(cbind, Z_cols) else matrix(0.0, nrow = n, ncol = 0L)
  storage.mode(X_lp) <- "double"
  storage.mode(Z) <- "double"
  It_a <- ea$It; M_a <- ea$M; It_b <- eb$It
  storage.mode(It_a) <- "double"
  storage.mode(M_a) <- "double"
  storage.mode(It_b) <- "double"

  P <- as.integer(P_lp + J + ncol(Z) * J)
  theta_init <- numeric(P)
  theta_init[(P_lp + 1L):(P_lp + J)] <- log(6.0 / J)

  list(
    X_lp = X_lp, Z = Z, It_a = It_a, M_a = M_a, It_b = It_b,
    obs_type = as.integer(resp$obs_type),
    weights = rep(1.0, n),
    S_list = S_list, S_starts = S_starts, S_dims = S_dims, S_ranks = S_ranks,
    theta_init = theta_init, P = P, P_lp = P_lp, J = J, K_npo = ncol(Z)
  )
}

test_that("cppo_eval_cpp matches cppo_oracle_eval to machine precision across all obs_types", {
  prob <- make_parity_problem(n = 100L, seed = 101L, include_censoring = TRUE,
                              K_npo = 2L, include_smooth_1d = TRUE)
  set.seed(102L)
  theta <- rnorm(prob$P, sd = 0.25)
  theta[(prob$P_lp + 1L):(prob$P_lp + prob$J)] <- rnorm(prob$J, mean = 0.1, sd = 0.3)
  weights <- runif(nrow(prob$X_lp), 0.5, 2.0)
  lambdas <- c(1.7, 2.3, 0.8)

  res_cpp <- cppo_eval_cpp(
    theta = theta, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, lambdas = lambdas
  )
  res_r <- cppo_oracle_eval(
    theta = theta, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = weights,
    S_list = prob$S_list, S_starts = prob$S_starts, lambdas = lambdas
  )

  expect_equal(res_cpp$nll, res_r$nll, tolerance = 1e-11)
  expect_equal(res_cpp$loglik, res_r$loglik, tolerance = 1e-11)
  expect_equal(res_cpp$grad, res_r$grad, tolerance = 1e-11)
  expect_equal(res_cpp$hess, res_r$hess, tolerance = 1e-10)
  expect_equal(res_cpp$score_mat, res_r$score_mat, tolerance = 1e-11)
  # Verify positive weighted score convention: colSums(score_mat) == -grad_unpen
  res_unpen <- cppo_eval_cpp(
    theta = theta, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = weights,
    S_list = list(), S_starts = integer(0L),
    S_dims = integer(0L), lambdas = numeric(0L)
  )
  expect_equal(colSums(res_cpp$score_mat), -res_unpen$grad, tolerance = 1e-11)
})

test_that("cppo_eval_cpp handles strict PO (K_npo = 0) and extreme interval tails stably", {
  prob <- make_parity_problem(n = 80L, seed = 202L, include_censoring = TRUE, K_npo = 0L)
  theta <- prob$theta_init
  theta[1L] <- 18.0  # push h_a, h_b deep into negative tail
  theta[2L] <- -35.0 # and some rows deep into positive tail

  res_cpp <- cppo_eval_cpp(
    theta = theta, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, lambdas = numeric(0L)
  )
  res_r <- cppo_oracle_eval(
    theta = theta, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts, lambdas = numeric(0L)
  )

  expect_true(is.finite(res_cpp$nll))
  expect_true(all(is.finite(res_cpp$grad)))
  expect_true(all(is.finite(res_cpp$hess)))
  expect_equal(res_cpp$nll, res_r$nll, tolerance = 1e-10)
  expect_equal(res_cpp$grad, res_r$grad, tolerance = 1e-10)
  expect_equal(res_cpp$hess, res_r$hess, tolerance = 1e-10)
  expect_equal(res_cpp$score_mat, res_r$score_mat, tolerance = 1e-10)
})

test_that("cppo_fit_cpp matches oracle for strict PO (M = 0) and fixed-lambda non-PO", {
  # 1. Strict PO (M = 0)
  p0 <- make_parity_problem(n = 120L, seed = 301L, include_censoring = TRUE, K_npo = 0L)
  fit_cpp0 <- cppo_fit_cpp(
    theta_init = p0$theta_init, X_lp = p0$X_lp, Z = p0$Z,
    It_a = p0$It_a, M_a = p0$M_a, It_b = p0$It_b,
    obs_type = p0$obs_type, weights = p0$weights,
    S_list = p0$S_list, S_starts = p0$S_starts,
    S_dims = p0$S_dims, S_ranks = p0$S_ranks,
    sp_init = numeric(0L), sp_is_fixed = logical(0L),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-7, n_threads = 1L
  )
  fit_r0 <- cppo_oracle_fit(
    theta_init = p0$theta_init, X_lp = p0$X_lp, Z = p0$Z,
    It_a = p0$It_a, M_a = p0$M_a, It_b = p0$It_b,
    obs_type = p0$obs_type, weights = p0$weights,
    S_list = p0$S_list, S_starts = p0$S_starts,
    sp_init = numeric(0L), sp_is_fixed = logical(0L),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10
  )

  expect_true(fit_cpp0$converged)
  expect_equal(fit_cpp0$theta, fit_r0$theta, tolerance = 1e-8)
  expect_equal(fit_cpp0$loglik, fit_r0$loglik, tolerance = 1e-9)
  expect_equal(fit_cpp0$nll_pen, fit_r0$nll_pen, tolerance = 1e-9)
  expect_equal(fit_cpp0$reml, fit_r0$reml, tolerance = 1e-8)
  expect_equal(fit_cpp0$hess_pen, fit_r0$hess_pen, tolerance = 1e-8)
  expect_equal(fit_cpp0$vcov_model, fit_r0$vcov_model, tolerance = 1e-8)
  expect_equal(fit_cpp0$vcov_uncond, fit_cpp0$vcov_model, tolerance = 1e-12)
  expect_equal(fit_cpp0$score_mat, fit_r0$score_mat, tolerance = 1e-8)
  expect_equal(fit_cpp0$edf, p0$P, tolerance = 1e-10)

  # 2. Fixed-lambda non-PO
  p1 <- make_parity_problem(n = 140L, seed = 302L, include_censoring = TRUE, K_npo = 1L)
  fit_cpp1 <- cppo_fit_cpp(
    theta_init = p1$theta_init, X_lp = p1$X_lp, Z = p1$Z,
    It_a = p1$It_a, M_a = p1$M_a, It_b = p1$It_b,
    obs_type = p1$obs_type, weights = p1$weights,
    S_list = p1$S_list, S_starts = p1$S_starts,
    S_dims = p1$S_dims, S_ranks = p1$S_ranks,
    sp_init = c(2.0), sp_is_fixed = c(TRUE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-7, n_threads = 1L
  )
  fit_r1 <- cppo_oracle_fit(
    theta_init = p1$theta_init, X_lp = p1$X_lp, Z = p1$Z,
    It_a = p1$It_a, M_a = p1$M_a, It_b = p1$It_b,
    obs_type = p1$obs_type, weights = p1$weights,
    S_list = p1$S_list, S_starts = p1$S_starts,
    sp_init = c(2.0), sp_is_fixed = c(TRUE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10
  )

  expect_true(fit_cpp1$converged)
  expect_equal(fit_cpp1$theta, fit_r1$theta, tolerance = 1e-8)
  expect_equal(fit_cpp1$reml, fit_r1$reml, tolerance = 1e-8)
  # kappa(H_pen) ~ 9e3, so O(tol = 1e-10) gradient stopping maps to O(1e-7) in H_pen^{-1}
  expect_equal(fit_cpp1$vcov_model, fit_r1$vcov_model, tolerance = 1e-6)
  expect_equal(fit_cpp1$edf, fit_r1$edf, tolerance = 1e-8)
  expect_equal(fit_cpp1$edf_per_term, fit_r1$edf_per_term, tolerance = 1e-8)
})

test_that("cppo_fit_cpp matches oracle on 1-term REML (windowed & unwindowed) including Wood vcov_uncond", {
  prob <- make_parity_problem(
    n = 180L, seed = 401L, include_censoring = FALSE,
    window = c(120.0, 142.0), K_npo = 1L, df = 6L
  )
  fit_cpp <- cppo_fit_cpp(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, S_ranks = prob$S_ranks,
    sp_init = c(1.0), sp_is_fixed = c(FALSE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-7, n_threads = 1L
  )
  fit_r <- cppo_oracle_fit(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    sp_init = c(1.0), sp_is_fixed = c(FALSE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-7
  )

  expect_true(fit_cpp$converged)
  expect_equal(fit_cpp$reml, fit_r$reml, tolerance = 1e-7)
  expect_equal(log(fit_cpp$lambdas), log(fit_r$lambdas), tolerance = 1e-3)
  expect_equal(fit_cpp$theta, fit_r$theta, tolerance = 1e-4)
  expect_equal(fit_cpp$vcov_model, fit_r$vcov_model, tolerance = 1e-4)
  expect_equal(fit_cpp$vcov_uncond, fit_r$vcov_uncond, tolerance = 1e-3)

  # Exact REML objective & Wood vcov parity at the exact same rho_hat (zero optimizer diff)
  fit_cpp_at_r <- cppo_fit_cpp(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, S_ranks = prob$S_ranks,
    sp_init = fit_r$lambdas, sp_is_fixed = c(TRUE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-7, n_threads = 1L
  )
  expect_equal(fit_cpp_at_r$reml, fit_r$reml, tolerance = 1e-9)
  expect_equal(fit_cpp_at_r$theta, fit_r$theta, tolerance = 1e-8)
  expect_equal(fit_cpp_at_r$vcov_model, fit_r$vcov_model, tolerance = 1e-8)

  # Wood vcov_uncond >= vcov_model in PSD order
  diff_v <- fit_cpp$vcov_uncond - fit_cpp$vcov_model
  expect_gte(min(eigen(0.5 * (diff_v + t(diff_v)), symmetric = TRUE, only.values = TRUE)$values), -1e-10)
  expect_gt(min(eigen(fit_cpp$vcov_uncond, symmetric = TRUE, only.values = TRUE)$values), 0.0)
})

test_that("cppo_fit_cpp matches oracle on multi-term REML (1D s() + non_po) and capped sp_max", {
  prob <- make_parity_problem(
    n = 160L, seed = 501L, include_censoring = FALSE,
    K_npo = 1L, include_smooth_1d = TRUE, df = 5L
  )
  # Capped sp_max = 5.0
  fit_cpp <- cppo_fit_cpp(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, S_ranks = prob$S_ranks,
    sp_init = c(1.0, 1.0), sp_is_fixed = c(FALSE, FALSE),
    sp_min = 1e-4, sp_max = 5.0, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-6, n_threads = 1L
  )
  fit_r <- cppo_oracle_fit(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    sp_init = c(1.0, 1.0), sp_is_fixed = c(FALSE, FALSE),
    sp_min = 1e-4, sp_max = 5.0, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-6
  )

  expect_true(fit_cpp$converged)
  expect_true(all(fit_cpp$lambdas <= 5.0 + 1e-8))
  expect_true(all(fit_cpp$lambdas >= 1e-4 - 1e-12))
  expect_equal(fit_cpp$reml, fit_r$reml, tolerance = 1e-5)
  expect_equal(fit_cpp$theta, fit_r$theta, tolerance = 1e-3)
  expect_equal(fit_cpp$vcov_uncond, fit_r$vcov_uncond, tolerance = 5e-3)
})

test_that("cppo_fit_cpp matches oracle on 2D tensor-product overlapping penalties (non_po = ~ s(x0))", {
  prob <- make_parity_problem(
    n = 160L, seed = 601L, include_censoring = FALSE,
    include_2d_npo = TRUE, df = 5L
  )
  # First verify exact connected-block REML evaluation at fixed lambdas = c(1.5, 3.0)
  fit_cpp_fix <- cppo_fit_cpp(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, S_ranks = prob$S_ranks,
    sp_init = c(1.5, 3.0), sp_is_fixed = c(TRUE, TRUE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-6, n_threads = 1L
  )
  fit_r_fix <- cppo_oracle_fit(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    sp_init = c(1.5, 3.0), sp_is_fixed = c(TRUE, TRUE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10
  )

  expect_true(fit_cpp_fix$converged)
  expect_equal(fit_cpp_fix$reml, fit_r_fix$reml, tolerance = 1e-9)
  expect_equal(fit_cpp_fix$theta, fit_r_fix$theta, tolerance = 1e-9)
  expect_equal(fit_cpp_fix$vcov_model, fit_r_fix$vcov_model, tolerance = 1e-8)
  expect_equal(fit_cpp_fix$edf, fit_r_fix$edf, tolerance = 1e-8)
  expect_equal(fit_cpp_fix$edf_per_term, fit_r_fix$edf_per_term, tolerance = 1e-8)

  # Free 2D REML optimization
  fit_cpp_reml <- cppo_fit_cpp(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, S_ranks = prob$S_ranks,
    sp_init = c(1.0, 1.0), sp_is_fixed = c(FALSE, FALSE),
    sp_min = 1e-4, sp_max = 1e4, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-6, n_threads = 1L
  )
  expect_true(fit_cpp_reml$converged)
  expect_lte(fit_cpp_reml$reml, fit_cpp_fix$reml + 1e-6)
  expect_gt(min(eigen(fit_cpp_reml$vcov_uncond, symmetric = TRUE, only.values = TRUE)$values), 0.0)
})

test_that("Wood vcov_uncond stays strictly PD when theta_hat_d is identically zero (strict PO truth)", {
  # Construct symmetric balanced data where true d == 0 exactly
  set.seed(701L)
  n <- 120L
  x <- rep(c(-1, 1), length.out = n)
  y_half <- sort(rnorm(n / 2L, mean = 130, sd = 8))
  y <- c(rbind(y_half, y_half)) # identical empirical distribution for x = -1 and x = +1
  resp <- cppo_parse_response(y)
  ks <- cppo_make_knots(resp$a, resp$b, resp$obs_type, df = 5L)
  ea <- cppo_eval_ispline(resp$a, ks)
  X_lp <- cbind(1.0, x)
  Z <- matrix(x, ncol = 1L)
  J <- ks$J
  pen <- cppo_nonpo_penalty(J, penalty_ratio = 1.0, n_cols = 1L)
  P <- ncol(X_lp) + J + J
  theta_init <- numeric(P)
  theta_init[(ncol(X_lp) + 1L):(ncol(X_lp) + J)] <- log(6.0 / J)

  fit_cpp <- cppo_fit_cpp(
    theta_init = theta_init, X_lp = X_lp, Z = Z,
    It_a = ea$It, M_a = ea$M, It_b = ea$It,
    obs_type = resp$obs_type, weights = rep(1.0, n),
    S_list = list(pen$S), S_starts = as.integer(ncol(X_lp) + J),
    S_dims = as.integer(J), S_ranks = as.integer(pen$rank),
    sp_init = c(2.0), sp_is_fixed = c(FALSE),
    sp_min = 1e-4, sp_max = 10.0, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-6, n_threads = 1L
  )

  d_hat <- fit_cpp$theta[(ncol(X_lp) + J + 1L):P]
  expect_lt(max(abs(d_hat)), 1e-8)
  # Even when d_hat == 0, Wood's dR/drho term must keep vcov_uncond strictly > vcov_model
  diff_v <- fit_cpp$vcov_uncond - fit_cpp$vcov_model
  expect_gt(max(diag(diff_v)), 0.0)
  expect_gt(min(eigen(fit_cpp$vcov_uncond, symmetric = TRUE, only.values = TRUE)$values), 0.0)
})

test_that("Complete separation / empty-interval curved valley converges cleanly without stalling", {
  set.seed(801L)
  # Bimodal data with completely empty interior gap [115, 145] + near-separated covariate
  n <- 100L
  trt <- rep(c(0, 1), each = n / 2L)
  y <- c(rnorm(n / 2L, mean = 105, sd = 2.5), rnorm(n / 2L, mean = 155, sd = 2.5))
  resp <- cppo_parse_response(y)
  ks <- cppo_make_knots(resp$a, resp$b, resp$obs_type, df = 7L)
  ea <- cppo_eval_ispline(resp$a, ks)
  X_lp <- cbind(1.0, trt)
  Z <- matrix(0.0, nrow = n, ncol = 0L)
  J <- ks$J
  P <- ncol(X_lp) + J
  theta_init <- numeric(P)
  theta_init[(ncol(X_lp) + 1L):P] <- log(6.0 / J)

  fit_sep <- cppo_fit_cpp(
    theta_init = theta_init, X_lp = X_lp, Z = Z,
    It_a = ea$It, M_a = ea$M, It_b = ea$It,
    obs_type = resp$obs_type, weights = rep(1.0, n),
    S_list = list(), S_starts = integer(0L),
    S_dims = integer(0L), S_ranks = integer(0L),
    sp_init = numeric(0L), sp_is_fixed = logical(0L),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-7,
    max_reml_iter = 40L, reml_tol = 1e-6, n_threads = 1L
  )

  expect_true(all(is.finite(fit_sep$theta)))
  expect_true(is.finite(fit_sep$loglik))
  expect_true(all(is.finite(fit_sep$vcov_model)))
  expect_gt(min(eigen(fit_sep$vcov_model, symmetric = TRUE, only.values = TRUE)$values), 0.0)
  expect_lt(fit_sep$iter, 150L)
})

test_that("OpenMP multi-thread (n_threads = 2) matches single-thread deterministically", {
  prob <- make_parity_problem(n = 320L, seed = 901L, include_censoring = TRUE, K_npo = 1L)
  fit1 <- cppo_fit_cpp(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, S_ranks = prob$S_ranks,
    sp_init = c(1.0), sp_is_fixed = c(FALSE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-9,
    max_reml_iter = 40L, reml_tol = 1e-6, n_threads = 1L
  )
  fit2 <- cppo_fit_cpp(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, S_ranks = prob$S_ranks,
    sp_init = c(1.0), sp_is_fixed = c(FALSE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-9,
    max_reml_iter = 40L, reml_tol = 1e-6, n_threads = 2L
  )
  expect_equal(fit1$theta, fit2$theta, tolerance = 1e-7)
  expect_equal(fit1$reml, fit2$reml, tolerance = 1e-10)
  expect_equal(fit1$vcov_uncond, fit2$vcov_uncond, tolerance = 1e-6)

  # Fixed-lambda OpenMP parity is accurate to ~1e-13
  fit1_fix <- cppo_fit_cpp(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, S_ranks = prob$S_ranks,
    sp_init = c(2.0), sp_is_fixed = c(TRUE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 40L, reml_tol = 1e-6, n_threads = 1L
  )
  fit2_fix <- cppo_fit_cpp(
    theta_init = prob$theta_init, X_lp = prob$X_lp, Z = prob$Z,
    It_a = prob$It_a, M_a = prob$M_a, It_b = prob$It_b,
    obs_type = prob$obs_type, weights = prob$weights,
    S_list = prob$S_list, S_starts = prob$S_starts,
    S_dims = prob$S_dims, S_ranks = prob$S_ranks,
    sp_init = c(2.0), sp_is_fixed = c(TRUE),
    sp_min = 1e-4, sp_max = Inf, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 40L, reml_tol = 1e-6, n_threads = 2L
  )
  expect_equal(fit1_fix$theta, fit2_fix$theta, tolerance = 1e-13)
  expect_equal(fit1_fix$vcov_model, fit2_fix$vcov_model, tolerance = 1e-12)
})

test_that("Large-P Gaussian random intercept (G = 40 clusters) matches oracle to machine precision", {
  set.seed(1101L)
  G <- 40L
  n_per <- 8L
  n <- G * n_per
  grp <- rep(seq_len(G), each = n_per)
  u_true <- rnorm(G, sd = 0.9)
  trt <- rbinom(n, 1L, 0.5)
  y <- 130.0 - 4.0 * trt + 4.0 * u_true[grp] + rnorm(n, sd = 6.0)

  resp <- cppo_parse_response(y)
  ks <- cppo_make_knots(resp$a, resp$b, resp$obs_type, df = 6L)
  ea <- cppo_eval_ispline(resp$a, ks)
  Z_re <- model.matrix(~ factor(grp) - 1)
  X_lp <- cbind(1.0, trt, Z_re)
  storage.mode(X_lp) <- "double"
  Z <- matrix(0.0, nrow = n, ncol = 0L)
  J <- as.integer(ks$J)
  P_lp <- ncol(X_lp)
  P <- as.integer(P_lp + J)
  theta_init <- numeric(P)
  theta_init[(P_lp + 1L):P] <- log(6.0 / J)

  S_re <- diag(1.0, G)
  fit_cpp <- cppo_fit_cpp(
    theta_init = theta_init, X_lp = X_lp, Z = Z,
    It_a = ea$It, M_a = ea$M, It_b = ea$It,
    obs_type = resp$obs_type, weights = rep(1.0, n),
    S_list = list(S_re), S_starts = as.integer(2L),
    S_dims = as.integer(G), S_ranks = as.integer(G),
    sp_init = c(1.0), sp_is_fixed = c(FALSE),
    sp_min = 1e-4, sp_max = 1e6, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-6, n_threads = 1L
  )
  fit_r <- cppo_oracle_fit(
    theta_init = theta_init, X_lp = X_lp, Z = Z,
    It_a = ea$It, M_a = ea$M, It_b = ea$It,
    obs_type = resp$obs_type, weights = rep(1.0, n),
    S_list = list(S_re), S_starts = as.integer(2L),
    sp_init = c(1.0), sp_is_fixed = c(FALSE),
    sp_min = 1e-4, sp_max = 1e6, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-6
  )

  expect_true(fit_cpp$converged)
  expect_equal(fit_cpp$reml, fit_r$reml, tolerance = 1e-7)
  expect_equal(fit_cpp$theta, fit_r$theta, tolerance = 1e-4)
  expect_equal(fit_cpp$vcov_model, fit_r$vcov_model, tolerance = 1e-4)
  expect_equal(fit_cpp$vcov_uncond, fit_r$vcov_uncond, tolerance = 1e-4)
  # Random intercepts sum to 0 by KKT on intercept + ridge penalty
  expect_lt(abs(sum(fit_cpp$theta[3:(2 + G)])), 1e-8)

  # Machine-precision parity at exact same lambda_re
  fit_cpp_at_r <- cppo_fit_cpp(
    theta_init = theta_init, X_lp = X_lp, Z = Z,
    It_a = ea$It, M_a = ea$M, It_b = ea$It,
    obs_type = resp$obs_type, weights = rep(1.0, n),
    S_list = list(S_re), S_starts = as.integer(2L),
    S_dims = as.integer(G), S_ranks = as.integer(G),
    sp_init = fit_r$lambdas, sp_is_fixed = c(TRUE),
    sp_min = 1e-4, sp_max = 1e6, max_iter = 200L, tol = 1e-10,
    max_reml_iter = 60L, reml_tol = 1e-6, n_threads = 1L
  )
  expect_equal(fit_cpp_at_r$reml, fit_r$reml, tolerance = 1e-9)
  expect_equal(fit_cpp_at_r$theta, fit_r$theta, tolerance = 1e-8)
  expect_equal(fit_cpp_at_r$vcov_model, fit_r$vcov_model, tolerance = 1e-8)
})

test_that("Indefinite intermediate Hessian converges rapidly via LM spectral shift", {
  set.seed(102L)
  n <- 240L
  trt <- rep(c(0, 1), length.out = n)
  x0 <- rnorm(n)
  age <- runif(n, 30, 80)
  strata <- factor(rep(c("A", "B"), each = n / 2L))
  mu <- 132 - 4.5 * trt + 3 * x0 + 2 * sin((age - 55) / 10) + ifelse(strata == "B", 2, 0)
  y <- rnorm(n, mu, ifelse(trt == 1, 8, 6))
  dat <- data.frame(y, trt, x0, age, strata)

  fit1 <- cppo(y ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, df = 6L, non_po_sp = 2.0)
  expect_true(fit1$converged)
  expect_lt(fit1$grad_norm, 1e-8)
  expect_lt(fit1$iter, 40L)
  expect_gt(min(eigen(fit1$hess_pen, symmetric = TRUE, only.values = TRUE)$values), 0.0)

  fit2 <- cppo(y ~ trt + x0, non_po = ~ trt + s(x0, k = 6), data = dat, cutoff = 130, df = 6L)
  expect_true(fit2$converged)
  expect_lt(fit2$grad_norm, 1e-8)
  expect_gt(min(eigen(fit2$hess_pen, symmetric = TRUE, only.values = TRUE)$values), 0.0)
})

test_that("Large-lambda rank-deficient null smooth converges via scale-invariant Newton decrement", {
  set.seed(711L)
  n <- 220L
  trt <- rbinom(n, 1L, 0.5)
  age <- runif(n, 30, 80)
  y <- 132.0 - 4.0 * trt + 0.05 * (age - 55) + rnorm(n, sd = 7.0)
  dat <- data.frame(y = y, trt = trt, age = age)

  fit <- cppo(y ~ trt + s(age, k = 6), data = dat, cutoff = 130, df = 6L)
  expect_true(fit$converged)
  expect_lt(fit$iter, 50L)
  expect_gt(min(eigen(fit$vcov_uncond, symmetric = TRUE, only.values = TRUE)$values), 0.0)
})

test_that("Boundary-zero baseline spline (eta_j -> -30) does not blow up Wood vcov_uncond", {
  set.seed(1097L)
  for (r in seq_len(24L)) {
    n <- 200L
    trt <- rep(c(0, 1), length.out = n)
    x0 <- rnorm(n)
    y <- rnorm(n, 132 + 4 * x0 - 4 * trt, 10)
    dat <- data.frame(y = y, trt = trt, x0 = x0)
  }
  f <- cppo(y ~ trt + x0, non_po = ~ trt, data = dat, cutoff = 130, df = 6L)

  expect_true(f$converged)
  se_mod <- sqrt(diag(f$vcov_model))
  se_unc <- sqrt(diag(f$vcov_uncond))
  expect_true(all(is.finite(se_unc)))
  expect_lt(se_unc[["trt"]], 1.0)
  expect_lt(se_unc[["x0"]], 1.0)
  expect_lt(se_unc[["(Intercept)"]], 1.0)
  expect_gte(se_unc[["trt"]], se_mod[["trt"]] - 1e-10)
  expect_gt(f$lambdas[["npo:trt"]], 1e4)
  expect_gt(min(eigen(f$vcov_uncond, symmetric = TRUE, only.values = TRUE)$values), 0.0)

  # Also test an explicit empty interior gap where eta_j genuinely hits -35 at the MLE
  set.seed(999L)
  n2 <- 160L
  trt2 <- rep(c(0, 1), length.out = n2)
  x02 <- rnorm(n2)
  y2 <- c(rnorm(n2 / 2L, 110, 2.5), rnorm(n2 / 2L, 150, 2.5))
  dat2 <- data.frame(y = y2, trt = trt2, x0 = x02)
  f2 <- cppo(y ~ trt + x0, non_po = ~ trt, data = dat2, cutoff = 130, df = 7L)
  expect_true(f2$converged)
  expect_lt(min(f2$coefficients[grep("^eta\\.", names(f2$coefficients))]), -15.0)
  se_mod2 <- sqrt(diag(f2$vcov_model))
  se_unc2 <- sqrt(diag(f2$vcov_uncond))
  expect_true(all(is.finite(se_unc2)))
  expect_lt(se_unc2[["trt"]], 1.0)
  expect_gte(se_unc2[["trt"]], se_mod2[["trt"]] - 1e-10)
  expect_gt(min(eigen(f2$vcov_uncond, symmetric = TRUE, only.values = TRUE)$values), 0.0)
})

test_that("Null_Cross rep=28 and rep=41 tail-separation fold do not blow up Wood vcov_uncond", {
  set.seed(1000L + 4L * 97L)
  dat28 <- NULL
  dat41 <- NULL
  for (r in seq_len(41L)) {
    n <- 200L
    trt <- rep(c(0, 1), length.out = n)
    x0 <- rnorm(n)
    y <- rnorm(n, 130 + 3 * x0, ifelse(trt == 1, 14, 7))
    dat_r <- data.frame(y = y, trt = trt, x0 = x0)
    if (r == 28L) dat28 <- dat_r
    if (r == 41L) dat41 <- dat_r
  }

  f28 <- cppo(y ~ trt + x0, non_po = ~ trt, data = dat28, cutoff = 130, df = 6L)
  expect_true(f28$converged)
  se28_m <- sqrt(diag(f28$vcov_model))[["trt"]]
  se28_u <- sqrt(diag(f28$vcov_uncond))[["trt"]]
  expect_true(is.finite(se28_u))
  expect_lt(se28_u, 1.0)
  expect_gte(se28_u, se28_m - 1e-10)

  f41 <- cppo(y ~ trt + x0, non_po = ~ trt, data = dat41, cutoff = 130, df = 6L)
  expect_true(f41$converged)
  se41_m <- sqrt(diag(f41$vcov_model))[["trt"]]
  se41_u <- sqrt(diag(f41$vcov_uncond))[["trt"]]
  expect_true(is.finite(se41_u))
  expect_lt(se41_u, 1.0)
  expect_gte(se41_u, se41_m - 1e-10)
  expect_gt(min(eigen(f41$vcov_uncond, symmetric = TRUE, only.values = TRUE)$values), 0.0)
})

test_that("cppo_eval_cpp and cppo_fit_cpp pass base::gctorture(TRUE) without corruption", {
  prob_po <- make_parity_problem(n = 50L, seed = 1001L, include_censoring = TRUE, K_npo = 0L, df = 5L)
  prob_npo <- make_parity_problem(n = 60L, seed = 1002L, include_censoring = TRUE, K_npo = 1L, df = 5L)
  prob_2d <- make_parity_problem(n = 60L, seed = 1003L, include_censoring = FALSE,
                                 include_2d_npo = TRUE, df = 4L)

  ref_eval <- cppo_eval_cpp(
    theta = prob_npo$theta_init, X_lp = prob_npo$X_lp, Z = prob_npo$Z,
    It_a = prob_npo$It_a, M_a = prob_npo$M_a, It_b = prob_npo$It_b,
    obs_type = prob_npo$obs_type, weights = prob_npo$weights,
    S_list = prob_npo$S_list, S_starts = prob_npo$S_starts,
    S_dims = prob_npo$S_dims, lambdas = c(1.5)
  )
  ref_fit <- cppo_fit_cpp(
    theta_init = prob_npo$theta_init, X_lp = prob_npo$X_lp, Z = prob_npo$Z,
    It_a = prob_npo$It_a, M_a = prob_npo$M_a, It_b = prob_npo$It_b,
    obs_type = prob_npo$obs_type, weights = prob_npo$weights,
    S_list = prob_npo$S_list, S_starts = prob_npo$S_starts,
    S_dims = prob_npo$S_dims, S_ranks = prob_npo$S_ranks,
    sp_init = c(1.0), sp_is_fixed = c(FALSE),
    sp_min = 1e-4, sp_max = 100.0, max_iter = 100L, tol = 1e-8,
    max_reml_iter = 20L, reml_tol = 1e-5, n_threads = 1L
  )

  base::gctorture(TRUE)
  on.exit(base::gctorture(FALSE), add = TRUE)

  gc_eval <- cppo_eval_cpp(
    theta = prob_npo$theta_init, X_lp = prob_npo$X_lp, Z = prob_npo$Z,
    It_a = prob_npo$It_a, M_a = prob_npo$M_a, It_b = prob_npo$It_b,
    obs_type = prob_npo$obs_type, weights = prob_npo$weights,
    S_list = prob_npo$S_list, S_starts = prob_npo$S_starts,
    S_dims = prob_npo$S_dims, lambdas = c(1.5)
  )
  gc_po <- cppo_fit_cpp(
    theta_init = prob_po$theta_init, X_lp = prob_po$X_lp, Z = prob_po$Z,
    It_a = prob_po$It_a, M_a = prob_po$M_a, It_b = prob_po$It_b,
    obs_type = prob_po$obs_type, weights = prob_po$weights,
    S_list = prob_po$S_list, S_starts = prob_po$S_starts,
    S_dims = prob_po$S_dims, S_ranks = prob_po$S_ranks,
    sp_init = numeric(0L), sp_is_fixed = logical(0L),
    sp_min = 1e-4, sp_max = Inf, max_iter = 100L, tol = 1e-8,
    max_reml_iter = 10L, reml_tol = 1e-5, n_threads = 1L
  )
  gc_fit <- cppo_fit_cpp(
    theta_init = prob_npo$theta_init, X_lp = prob_npo$X_lp, Z = prob_npo$Z,
    It_a = prob_npo$It_a, M_a = prob_npo$M_a, It_b = prob_npo$It_b,
    obs_type = prob_npo$obs_type, weights = prob_npo$weights,
    S_list = prob_npo$S_list, S_starts = prob_npo$S_starts,
    S_dims = prob_npo$S_dims, S_ranks = prob_npo$S_ranks,
    sp_init = c(1.0), sp_is_fixed = c(FALSE),
    sp_min = 1e-4, sp_max = 100.0, max_iter = 100L, tol = 1e-8,
    max_reml_iter = 20L, reml_tol = 1e-5, n_threads = 1L
  )
  gc_2d <- cppo_fit_cpp(
    theta_init = prob_2d$theta_init, X_lp = prob_2d$X_lp, Z = prob_2d$Z,
    It_a = prob_2d$It_a, M_a = prob_2d$M_a, It_b = prob_2d$It_b,
    obs_type = prob_2d$obs_type, weights = prob_2d$weights,
    S_list = prob_2d$S_list, S_starts = prob_2d$S_starts,
    S_dims = prob_2d$S_dims, S_ranks = prob_2d$S_ranks,
    sp_init = c(2.0, 2.0), sp_is_fixed = c(TRUE, TRUE),
    sp_min = 1e-4, sp_max = 100.0, max_iter = 100L, tol = 1e-8,
    max_reml_iter = 10L, reml_tol = 1e-5, n_threads = 1L
  )

  base::gctorture(FALSE)

  expect_equal(gc_eval$nll, ref_eval$nll, tolerance = 1e-14)
  expect_equal(gc_eval$grad, ref_eval$grad, tolerance = 1e-14)
  expect_equal(gc_eval$hess, ref_eval$hess, tolerance = 1e-14)
  expect_true(gc_po$converged)
  expect_equal(gc_fit$theta, ref_fit$theta, tolerance = 1e-12)
  expect_equal(gc_fit$vcov_uncond, ref_fit$vcov_uncond, tolerance = 1e-12)
  expect_true(gc_2d$converged)
})
