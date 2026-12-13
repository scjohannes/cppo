# Unit tests for R/oracle.R (analytic grad/Hessian, scores, REML, 2D overlapping
# penalties, Wood 2016 unconditional covariance, and Gram-form robust covariance)

# Helper: numerical gradient / Hessian via numDeriv (with central-FD fallback)
oracle_num_grad <- function(fn, x, eps = 1e-6) {
  if (requireNamespace("numDeriv", quietly = TRUE)) {
    numDeriv::grad(fn, x, method.args = list(d = 1e-3, r = 2L))
  } else {
    g <- numeric(length(x))
    for (i in seq_along(x)) {
      xp <- x; xm <- x
      xp[i] <- xp[i] + eps
      xm[i] <- xm[i] - eps
      g[i] <- (fn(xp) - fn(xm)) / (2.0 * eps)
    }
    g
  }
}

oracle_num_hess_from_grad <- function(gfn, x, eps = 1e-6) {
  if (requireNamespace("numDeriv", quietly = TRUE)) {
    H <- numDeriv::jacobian(gfn, x, method.args = list(d = 1e-3, r = 2L))
  } else {
    p <- length(x)
    H <- matrix(0.0, p, p)
    for (i in seq_len(p)) {
      xp <- x; xm <- x
      xp[i] <- xp[i] + eps
      xm[i] <- xm[i] - eps
      H[, i] <- (gfn(xp) - gfn(xm)) / (2.0 * eps)
    }
  }
  0.5 * (H + t(H))
}

oracle_num_hess_direct <- function(fn, x, eps = 1e-4) {
  if (requireNamespace("numDeriv", quietly = TRUE)) {
    numDeriv::hessian(fn, x, method.args = list(d = 5e-3, r = 2L))
  } else {
    p <- length(x)
    H <- matrix(0.0, p, p)
    f0 <- fn(x)
    for (i in seq_len(p)) {
      xp <- x; xm <- x
      xp[i] <- xp[i] + eps; xm[i] <- xm[i] - eps
      H[i, i] <- (fn(xp) - 2.0 * f0 + fn(xm)) / (eps * eps)
      if (i < p) {
        for (j in seq.int(i + 1L, p)) {
          xpp <- x; xpp[i] <- xpp[i] + eps; xpp[j] <- xpp[j] + eps
          xpm <- x; xpm[i] <- xpm[i] + eps; xpm[j] <- xpm[j] - eps
          xmp <- x; xmp[i] <- xmp[i] - eps; xmp[j] <- xmp[j] + eps
          xmm <- x; xmm[i] <- xmm[i] - eps; xmm[j] <- xmm[j] - eps
          hij <- (fn(xpp) - fn(xpm) - fn(xmp) + fn(xmm)) / (4.0 * eps * eps)
          H[i, j] <- hij
          H[j, i] <- hij
        }
      }
    }
    H
  }
}

test_that("oracle analytic gradient, Hessian, and score_mat match finite differences across all 5 obs_types", {
  set.seed(2026)
  n <- 80L
  x1 <- rnorm(n)
  trt <- rbinom(n, 1L, 0.5)
  z1 <- trt - mean(trt)
  z2 <- scale(x1)[, 1L]
  age <- runif(n, 20, 80)
  sm_age <- cppo_make_smooth_1d(age, k = 6L)

  X_lp <- cbind(1.0, trt, x1, sm_age$X)
  P_lp <- ncol(X_lp)
  Z <- cbind(z1, z2)
  K_npo <- ncol(Z)

  y_true <- 130 + 5 * x1 - 4 * trt + rnorm(n, 0, 8)
  # Construct all 5 observation types
  a <- y_true
  b <- y_true
  obs_type <- rep(0L, n)

  # Left-censored
  a[1:12] <- -Inf; b[1:12] <- 120; obs_type[1:12] <- 1L
  # Right-censored
  a[13:24] <- 140; b[13:24] <- Inf; obs_type[13:24] <- 2L
  # Interval-censored
  a[25:38] <- 122; b[25:38] <- 136; obs_type[25:38] <- 3L
  # Uninformative
  a[39:42] <- -Inf; b[39:42] <- Inf; obs_type[39:42] <- 4L

  ks <- cppo_make_knots(a, b, obs_type, df = 6L, cutoff = 130)
  J <- ks$J
  ea <- cppo_eval_ispline(a, ks)
  eb <- cppo_eval_ispline(b, ks)

  weights <- runif(n, 0.5, 2.5)

  # Penalties: 1D smooth on age + 2 separate non-PO penalties on z1 and z2
  p_z1 <- cppo_nonpo_penalty(J, penalty_ratio = 1.0, n_cols = 1L)
  p_z2 <- cppo_nonpo_penalty(J, penalty_ratio = 2.0, n_cols = 1L)
  S_list <- list(sm_age$S, p_z1$S, p_z2$S)
  # 0-based starts: sm_age starts at col 3 (0-based), z1 at P_lp + J, z2 at P_lp + 2*J
  S_starts <- as.integer(c(3L, P_lp + J, P_lp + 2L * J))
  lambdas <- c(1.7, 2.5, 0.8)

  P <- P_lp + J + K_npo * J
  theta <- c(
    rnorm(P_lp, 0, 0.3),
    log(rep(0.8, J)) + rnorm(J, 0, 0.2),
    rnorm(K_npo * J, 0, 0.15)
  )

  res <- cppo_oracle_eval(
    theta, X_lp, Z, ea$It, ea$M, eb$It, obs_type,
    weights = weights, S_list = S_list, S_starts = S_starts, lambdas = lambdas
  )

  nll_fn <- function(th) {
    cppo_oracle_eval(
      th, X_lp, Z, ea$It, ea$M, eb$It, obs_type,
      weights = weights, S_list = S_list, S_starts = S_starts, lambdas = lambdas
    )$nll
  }
  grad_fn <- function(th) {
    cppo_oracle_eval(
      th, X_lp, Z, ea$It, ea$M, eb$It, obs_type,
      weights = weights, S_list = S_list, S_starts = S_starts, lambdas = lambdas
    )$grad
  }

  g_fd <- oracle_num_grad(nll_fn, theta)
  H_fd <- oracle_num_hess_from_grad(grad_fn, theta)

  expect_lt(max(abs(res$grad - g_fd)), 1e-7)
  expect_lt(max(abs(res$hess - H_fd)), 1e-7)
  expect_equal(res$hess, t(res$hess), tolerance = 1e-14)

  # Score matrix check: colSums(score_mat) == -grad_unpen and row-wise match
  res_unpen <- cppo_oracle_eval(
    theta, X_lp, Z, ea$It, ea$M, eb$It, obs_type, weights = weights
  )
  expect_lt(max(abs(colSums(res$score_mat) + res_unpen$grad)), 1e-12)
  expect_lt(max(abs(res$score_mat[39:42, ])), 1e-15) # uninformative obs have 0 score

  # Spot-check individual observation score rows (types 0, 1, 2, 3)
  for (i in c(50L, 5L, 18L, 30L)) {
    ll_i_fn <- function(th) {
      w_one <- numeric(n); w_one[i] <- weights[i]
      cppo_oracle_eval(
        th, X_lp, Z, ea$It, ea$M, eb$It, obs_type, weights = w_one
      )$loglik
    }
    expect_lt(max(abs(res$score_mat[i, ] - oracle_num_grad(ll_i_fn, theta))), 1e-7)
  }
})

test_that("oracle handles strict PO (K_npo = 0) and extreme-tail interval censoring stably", {
  set.seed(11)
  n <- 30L
  X_lp <- cbind(1.0, rnorm(n))
  Z <- matrix(0.0, nrow = n, ncol = 0L)
  y <- seq(0, 10, length.out = n)
  ks <- cppo_make_knots(y, y, rep(0L, n), df = 5L)
  J <- ks$J
  ea <- cppo_eval_ispline(y, ks)
  eb <- cppo_eval_ispline(y, ks)
  obs_type <- rep(0L, n)

  theta <- c(0.2, -0.4, log(rep(1.0, J)))
  res <- cppo_oracle_eval(theta, X_lp, Z, ea$It, ea$M, eb$It, obs_type)
  nll_fn <- function(th) cppo_oracle_eval(th, X_lp, Z, ea$It, ea$M, eb$It, obs_type)$nll
  grad_fn <- function(th) cppo_oracle_eval(th, X_lp, Z, ea$It, ea$M, eb$It, obs_type)$grad

  expect_lt(max(abs(res$grad - oracle_num_grad(nll_fn, theta))), 1e-7)
  expect_lt(max(abs(res$hess - oracle_num_hess_from_grad(grad_fn, theta))), 1e-7)

  # Extreme-tail interval censoring stability (h_a = 80, h_b = 81; h_a = -81, h_b = -80; tiny delta)
  expect_true(is.finite(cppo_log_diff_expit(80, 81)))
  expect_true(is.finite(cppo_log_diff_expit(-81, -80)))
  expect_true(is.finite(cppo_log_diff_expit(0, 1e-10)))
  expect_equal(cppo_log_diff_expit(80, 81), -80 + log(1 - exp(-1)), tolerance = 1e-12)
  expect_equal(cppo_log_diff_expit(-81, -80), -80 + log(1 - exp(-1)), tolerance = 1e-12)

  # Verify derivative accuracy in extreme-tail interval regime
  X_ext <- matrix(c(1, 1), nrow = 2L, ncol = 1L)
  It_a_ext <- matrix(c(0.0, 0.0), nrow = 2L, ncol = 1L)
  It_b_ext <- matrix(c(1.0, 1.0), nrow = 2L, ncol = 1L)
  M_a_ext <- matrix(c(1.0, 1.0), nrow = 2L, ncol = 1L)
  # Shift beta so h_a = -50, h_b = -49 for obs 1 and h_a = 51, h_b = 52 for obs 2
  X_ext2 <- matrix(c(50.0, -51.0), nrow = 2L, ncol = 1L)
  th_ext <- c(1.0, 0.0) # beta = 1, eta = 0 => w = 1, h_a = c(-50, 51), h_b = c(-49, 52)
  res_ext <- cppo_oracle_eval(th_ext, X_ext2, NULL, It_a_ext, M_a_ext, It_b_ext, c(3L, 3L))
  expect_true(is.finite(res_ext$nll))
  fn_ext <- function(th) cppo_oracle_eval(th, X_ext2, NULL, It_a_ext, M_a_ext, It_b_ext, c(3L, 3L))$nll
  gfn_ext <- function(th) cppo_oracle_eval(th, X_ext2, NULL, It_a_ext, M_a_ext, It_b_ext, c(3L, 3L))$grad
  expect_lt(max(abs(res_ext$grad - oracle_num_grad(fn_ext, th_ext))), 1e-7)
  expect_lt(max(abs(res_ext$hess - oracle_num_hess_from_grad(gfn_ext, th_ext))), 1e-7)
})

test_that("2D overlapping-penalty non_po = ~ s(x0, k = 6) computes exact connected-block REML, grad, Hessian, and fit", {
  set.seed(303)
  n <- 90L
  x0 <- runif(n, -2, 2)
  trt <- rbinom(n, 1L, 0.5)
  # Heteroscedastic / non-PO DGP varying smoothly in x0
  sd_i <- 6.0 * exp(0.25 * sin(x0))
  y <- 130 + 3 * x0 - 4 * trt + rnorm(n, 0, sd_i)
  obs_type <- rep(0L, n)

  ks <- cppo_make_knots(y, y, obs_type, df = 5L, cutoff = 130)
  J <- ks$J
  eb <- cppo_eval_ispline(y, ks)

  sm_x0 <- cppo_make_smooth_1d(x0, k = 6L)
  K <- sm_x0$ncol # 5
  pen2d <- cppo_nonpo_smooth_penalties(J = J, S_x = sm_x0$S, penalty_ratio = 1.0)

  X_lp <- cbind(1.0, trt, sm_x0$X)
  P_lp <- ncol(X_lp)
  Z <- sm_x0$X # K columns

  # Three penalties:
  # 1) 1D smooth in X_lp at 0-based start 2L
  # 2) S_y_block on d at 0-based start P_lp + J
  # 3) S_x_block on SAME slice d at 0-based start P_lp + J (OVERLAPPING!)
  S_list <- list(sm_x0$S, pen2d$S_list$S_y, pen2d$S_list$S_x)
  S_starts <- as.integer(c(2L, P_lp + J, P_lp + J))
  lambdas <- c(1.2, 3.0, 0.9)

  # 1. Verify connected-block log|S_total|_+ matches exact Kronecker eigenvalue sum
  ld_conn <- cppo_oracle_logdet_S(S_list, S_starts, lambdas)
  ev_lp <- eigen(lambdas[1L] * sm_x0$S, symmetric = TRUE, only.values = TRUE)$values
  ld_lp <- sum(log(ev_lp[ev_lp > 1e-12 * max(ev_lp)]))
  ev_y <- eigen(cppo_nonpo_penalty(J, 1.0, 1L)$S, symmetric = TRUE, only.values = TRUE)$values
  ev_x <- eigen(sm_x0$S, symmetric = TRUE, only.values = TRUE)$values
  ld_2d_exact <- sum(log(as.numeric(outer(lambdas[3L] * ev_x, lambdas[2L] * ev_y, "+"))))
  expect_equal(ld_conn, ld_lp + ld_2d_exact, tolerance = 1e-11)

  # Verify disjoint formula would be strictly wrong for overlapping slices
  ev_sx_b <- eigen(pen2d$S_list$S_x, symmetric = TRUE, only.values = TRUE)$values
  ld_wrong_disjoint <- ld_lp +
    (K * J * log(lambdas[2L]) + as.numeric(determinant(pen2d$S_list$S_y, logarithm = TRUE)$modulus)) +
    (sum(ev_sx_b > 1e-12 * max(ev_sx_b)) * log(lambdas[3L]) + sum(log(ev_sx_b[ev_sx_b > 1e-12 * max(ev_sx_b)])))
  expect_gt(abs(ld_conn - ld_wrong_disjoint), 1.0)

  # 2. Verify analytic grad & Hessian with overlapping penalties
  P <- P_lp + J + K * J
  theta0 <- c(rep(0.0, P_lp), rep(log(0.5), J), rep(0.0, K * J))
  theta_test <- theta0 + rnorm(P, 0, 0.1)
  ev_res <- cppo_oracle_eval(
    theta_test, X_lp, Z, eb$It, eb$M, eb$It, obs_type,
    S_list = S_list, S_starts = S_starts, lambdas = lambdas
  )
  fn_2d <- function(th) {
    cppo_oracle_eval(
      th, X_lp, Z, eb$It, eb$M, eb$It, obs_type,
      S_list = S_list, S_starts = S_starts, lambdas = lambdas
    )$nll
  }
  gfn_2d <- function(th) {
    cppo_oracle_eval(
      th, X_lp, Z, eb$It, eb$M, eb$It, obs_type,
      S_list = S_list, S_starts = S_starts, lambdas = lambdas
    )$grad
  }
  g_num_2d <- oracle_num_grad(fn_2d, theta_test)
  expect_lt(max(abs(ev_res$grad - g_num_2d)) / max(1.0, max(abs(ev_res$grad))), 1e-8)
  expect_lt(max(abs(ev_res$grad - g_num_2d)), 5e-7)
  expect_lt(max(abs(ev_res$hess - oracle_num_hess_from_grad(gfn_2d, theta_test))), 1e-7)

  # 3. Full Laplace-REML fit with 2D overlapping penalties + Wood unconditional vcov
  fit2d <- cppo_oracle_fit(
    theta_init = theta0, X_lp = X_lp, Z = Z,
    It_a = eb$It, M_a = eb$M, It_b = eb$It, obs_type = obs_type,
    S_list = S_list, S_starts = S_starts,
    sp_init = c(1.0, 2.0, 2.0),
    sp_is_fixed = c(FALSE, FALSE, FALSE),
    sp_min = 1e-3, sp_max = 1e4, max_reml_iter = 10L
  )
  expect_true(fit2d$converged)
  d_sc_2d <- sqrt(pmax(abs(diag(fit2d$hess_pen)), 1.0))
  expect_lt(max(abs(cppo_oracle_eval(fit2d$theta, X_lp, Z, eb$It, eb$M, eb$It, obs_type,
                                     S_list = S_list, S_starts = S_starts,
                                     lambdas = fit2d$lambdas)$grad) / d_sc_2d), 1e-6)
  expect_true(is.finite(fit2d$reml))
  live2d <- diag(fit2d$hess_pen) > 1e-6
  expect_true(all(eigen(stats::cov2cor(fit2d$vcov_model), symmetric = TRUE, only.values = TRUE)$values > 0))
  expect_true(all(eigen(fit2d$vcov_model[live2d, live2d], symmetric = TRUE, only.values = TRUE)$values > 0))
  expect_true(all(eigen(stats::cov2cor(fit2d$vcov_uncond), symmetric = TRUE, only.values = TRUE)$values > 0))
  expect_true(all(eigen(fit2d$vcov_uncond[live2d, live2d], symmetric = TRUE, only.values = TRUE)$values > 0))
  # Unconditional variance dominates conditional model variance
  diff_ev <- eigen((fit2d$vcov_uncond - fit2d$vcov_model)[live2d, live2d],
                   symmetric = TRUE, only.values = TRUE)$values
  expect_true(all(diff_ev >= -1e-10))
})

test_that("Laplace-REML fit, Wood (2016) vcov_uncond (including null PO), and Gram-form sandwiches work accurately", {
  set.seed(505)
  n <- 150L
  trt <- rbinom(n, 1L, 0.5)
  x1 <- rnorm(n)
  # Pure PO Gaussian shift DGP (so true d == 0, testing Wood dR/drho term!)
  y <- 130 - 5 * trt + 4 * x1 + rnorm(n, 0, 10)
  obs_type <- rep(0L, n)

  ks <- cppo_make_knots(y, y, obs_type, df = 6L, cutoff = 130)
  J <- ks$J
  eb <- cppo_eval_ispline(y, ks)

  X_lp <- cbind(1.0, trt, x1)
  P_lp <- ncol(X_lp)
  Z <- matrix(trt - mean(trt), ncol = 1L)
  p_npo <- cppo_nonpo_penalty(J, penalty_ratio = 1.0, n_cols = 1L)

  S_list <- list(p_npo$S)
  S_starts <- as.integer(P_lp + J)
  theta0 <- c(0.0, 0.0, 0.0, rep(log(0.5), J), rep(0.0, J))
  cluster_id <- rep(seq_len(30L), each = 5L)

  fit <- cppo_oracle_fit(
    theta_init = theta0, X_lp = X_lp, Z = Z,
    It_a = eb$It, M_a = eb$M, It_b = eb$It, obs_type = obs_type,
    S_list = S_list, S_starts = S_starts,
    sp_init = 2.0, sp_is_fixed = FALSE,
    sp_min = 1e-3, sp_max = 1e5,
    cluster = cluster_id
  )

  expect_true(fit$converged)
  expect_lt(fit$grad_norm, 1e-8)

  # Check IFT J_theta matches finite-difference d(theta_hat)/d(rho) on all live (identified) parameters
  rho_hat <- log(fit$lambdas[1L])
  eps <- 1e-4
  sp_p <- cppo_oracle_reml(rho_hat + eps, fit$theta, X_lp, Z, eb$It, eb$M, eb$It,
                           obs_type, S_list = S_list, S_starts = S_starts, tol = 1e-11)
  sp_m <- cppo_oracle_reml(rho_hat - eps, fit$theta, X_lp, Z, eb$It, eb$M, eb$It,
                           obs_type, S_list = S_list, S_starts = S_starts, tol = 1e-11)
  J_fd <- (sp_p$theta - sp_m$theta) / (2.0 * eps)
  live <- diag(fit$hess_pen) > 1e-6
  expect_gt(sum(live), length(fit$theta) - 2L)
  expect_lt(max(abs(as.numeric(fit$J_theta)[live] - J_fd[live])), 1e-5)

  # Wood unconditional vcov is strictly PD and dominates vcov_model
  expect_true(all(eigen(fit$vcov_uncond, symmetric = TRUE, only.values = TRUE)$values > 0))
  diff_v <- fit$vcov_uncond - fit$vcov_model
  expect_true(all(eigen(diff_v[live, live], symmetric = TRUE, only.values = TRUE)$values >= -1e-10))
  expect_true(all(eigen(diff_v, symmetric = TRUE, only.values = TRUE)$values >= -1e-12 * max(abs(fit$vcov_model))))
  expect_gt(sum(diag(diff_v[live, live])), 0.0)

  # Exact Gram-form HC0, HC1, and cluster covariances
  V_b <- fit$vcov_model
  S_mat <- fit$score_mat
  hc0_direct <- V_b %*% crossprod(S_mat) %*% V_b
  expect_lt(max(abs(fit$vcov_hc0 - hc0_direct)), 1e-12)
  expect_equal(fit$vcov_hc1, (n / (n - fit$edf)) * fit$vcov_hc0, tolerance = 1e-13)
  expect_true(all(eigen(fit$vcov_hc0, symmetric = TRUE, only.values = TRUE)$values >= -1e-12))
  expect_true(all(eigen(fit$vcov_cluster, symmetric = TRUE, only.values = TRUE)$values >= -1e-12))

  S_g <- rowsum(S_mat, cluster_id, reorder = FALSE)
  cl_direct <- (30.0 / 29.0) * (V_b %*% crossprod(S_g) %*% V_b)
  expect_lt(max(abs(fit$vcov_cluster - cl_direct)), 1e-12)

  # Zero-weight exclusion invariance & penalized score centering check
  S_pad <- rbind(S_mat, matrix(999.0, nrow = 2L, ncol = ncol(S_mat)))
  w_pad <- c(rep(1.0, n), 0.0, 0.0)
  hc0_pad <- cppo_oracle_vcov_robust(V_b, S_pad, type = "HC0", weights = w_pad)
  expect_lt(max(abs(hc0_pad - fit$vcov_hc0)), 1e-12)

  pen_g <- rep(0.0, length(fit$theta))
  idx_d <- (P_lp + J + 1L):length(fit$theta)
  pen_g[idx_d] <- fit$lambdas[1L] * as.numeric(p_npo$S %*% fit$theta[idx_d])
  hc0_adj <- cppo_oracle_vcov_robust(V_b, S_mat, type = "HC0", penalty_grad = pen_g)
  expect_true(all(eigen(hc0_adj, symmetric = TRUE, only.values = TRUE)$values >= -1e-12))
})

test_that("oracle supports Gaussian random intercepts via Laplace-REML ridge penalty", {
  set.seed(808)
  G <- 12L
  m_per_g <- 12L
  n <- G * m_per_g
  grp <- factor(rep(seq_len(G), each = m_per_g))
  u_true <- rnorm(G, 0, 1.0)
  u_true <- u_true - mean(u_true)
  x1 <- rnorm(n)
  # Logistic latent shift DGP with cluster random intercept
  y <- 50 + 2 * x1 + 3 * u_true[grp] + rlogis(n, 0, 1.5)
  obs_type <- rep(0L, n)

  ks <- cppo_make_knots(y, y, obs_type, df = 5L)
  J <- ks$J
  eb <- cppo_eval_ispline(y, ks)

  Z_re <- stats::model.matrix(~ grp - 1)
  X_lp <- cbind(1.0, x1, Z_re)
  P_lp <- ncol(X_lp)
  Z_empty <- matrix(0.0, nrow = n, ncol = 0L)

  re_pen <- cppo_re_penalty(G)
  expect_equal(re_pen$rank, G)
  expect_equal(re_pen$log_det_S, 0.0)

  # 0-based start for Z_re is 2L (after intercept and x1)
  theta0 <- c(0.0, 0.0, rep(0.0, G), rep(log(0.5), J))
  fit_re <- cppo_oracle_fit(
    theta_init = theta0, X_lp = X_lp, Z = Z_empty,
    It_a = eb$It, M_a = eb$M, It_b = eb$It, obs_type = obs_type,
    S_list = list(re_pen$S), S_starts = 2L,
    sp_init = 1.0, sp_is_fixed = FALSE,
    sp_min = 1e-3, sp_max = 1e4
  )

  expect_true(fit_re$converged)
  expect_lt(fit_re$grad_norm, 1e-7)
  u_hat <- fit_re$theta[3:(2 + G)]
  # KKT condition on intercept + ridge penalty implies sum(u_hat) == 0
  expect_lt(abs(sum(u_hat)), 1e-7)
  # Estimated random effect SD = 1 / sqrt(lambda_re) is positive and correlated with u_true
  sigma_hat <- 1.0 / sqrt(fit_re$lambdas[1L])
  expect_gt(sigma_hat, 0.2)
  expect_gt(stats::cor(u_hat, u_true), 0.7)
})

test_that("oracle Wood vcov_uncond remains well-conditioned when a baseline spline hits zero boundary (rep=24 regression)", {
  set.seed(1097L)
  for (r in seq_len(24L)) {
    n <- 200L
    trt <- rep(c(0, 1), length.out = n)
    x0 <- rnorm(n)
    y <- rnorm(n, 132 + 4 * x0 - 4 * trt, 10)
  }
  obs_type <- rep(0L, n)
  ks <- cppo_make_knots(y, y, obs_type, df = 6L, cutoff = 130)
  J <- ks$J
  eb <- cppo_eval_ispline(y, ks)
  X_lp <- cbind(1.0, trt, x0)
  P_lp <- ncol(X_lp)
  Z <- matrix((trt - mean(trt)) / stats::sd(trt), ncol = 1L)
  p_npo <- cppo_nonpo_penalty(J, penalty_ratio = 1.0, n_cols = 1L)
  theta0 <- c(0.0, 0.0, 0.0, rep(log(0.5), J), rep(0.0, J))

  fit <- expect_no_warning(cppo_oracle_fit(
    theta_init = theta0, X_lp = X_lp, Z = Z,
    It_a = eb$It, M_a = eb$M, It_b = eb$It, obs_type = obs_type,
    S_list = list(p_npo$S), S_starts = as.integer(P_lp + J),
    sp_init = 2.0, sp_is_fixed = FALSE, sp_min = 1e-4, sp_max = 1e8
  ))

  expect_true(fit$converged)
  se_m <- sqrt(diag(fit$vcov_model)[1:3])
  se_u <- sqrt(diag(fit$vcov_uncond)[1:3])
  expect_true(all(is.finite(se_m) & se_m > 0.05 & se_m < 1.0))
  expect_true(all(is.finite(se_u) & se_u > 0.05 & se_u < 1.0))
  expect_true(all(se_u >= se_m - 1e-10))
})

test_that("oracle Wood vcov_uncond stays bounded near tail-separation fold (Null_Cross rep=41 regression)", {
  set.seed(1000L + 4L * 97L)
  for (r in seq_len(41L)) {
    n <- 200L
    trt <- rep(c(0, 1), length.out = n)
    x0 <- rnorm(n)
    y <- rnorm(n, 130 + 3 * x0, ifelse(trt == 1, 14, 7))
  }
  obs_type <- rep(0L, n)
  ks <- cppo_make_knots(y, y, obs_type, df = 6L, cutoff = 130)
  J <- ks$J
  eb <- cppo_eval_ispline(y, ks)
  X_lp <- cbind(1.0, trt, x0)
  P_lp <- ncol(X_lp)
  Z <- matrix((trt - mean(trt)) / stats::sd(trt), ncol = 1L)
  p_npo <- cppo_nonpo_penalty(J, penalty_ratio = 1.0, n_cols = 1L)
  theta0 <- c(0.0, 0.0, 0.0, rep(log(0.5), J), rep(0.0, J))

  fit <- expect_no_warning(cppo_oracle_fit(
    theta_init = theta0, X_lp = X_lp, Z = Z,
    It_a = eb$It, M_a = eb$M, It_b = eb$It, obs_type = obs_type,
    S_list = list(p_npo$S), S_starts = as.integer(P_lp + J),
    sp_init = 2.0, sp_is_fixed = FALSE, sp_min = 1e-4, sp_max = 1e8
  ))

  expect_true(fit$converged)
  se_m <- sqrt(diag(fit$vcov_model)[1:3])
  se_u <- sqrt(diag(fit$vcov_uncond)[1:3])
  expect_true(all(is.finite(se_m) & se_m > 0.05 & se_m < 1.0))
  expect_true(all(is.finite(se_u) & se_u > 0.05 & se_u < 1.0))
  expect_true(all(se_u >= se_m - 1e-10))
})
