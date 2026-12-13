# Plain-R Reference Oracle for CPPO Likelihood, Analytic Derivatives,
# Laplace-REML, Wood (2016) Unconditional Covariance, and Robust Sandwiches

# ---- Numerical helpers ----

#' Numerically stable log(expit(h))
#' @keywords internal
#' @noRd
cppo_log_expit <- function(h) {
  ifelse(h >= 0.0, -log1p(exp(-h)), h - log1p(exp(h)))
}

#' Numerically stable log(1 - expit(h))
#' @keywords internal
#' @noRd
cppo_log_1m_expit <- function(h) {
  ifelse(h >= 0.0, -h - log1p(exp(-h)), -log1p(exp(h)))
}

#' Numerically stable log(expit(hb) - expit(ha)) for hb > ha
#'
#' Uses the exact identity:
#'   F(hb) - F(ha) = F(hb) * (1 - F(ha)) * (1 - exp(-(hb - ha)))
#' which avoids catastrophic cancellation in both extreme tails and narrow intervals.
#'
#' @keywords internal
#' @noRd
cppo_log_diff_expit <- function(ha, hb) {
  delta <- hb - ha
  out <- rep(-Inf, length(delta))
  pos <- is.finite(delta) & (delta > 0.0)
  if (any(pos)) {
    dp <- delta[pos]
    out[pos] <- cppo_log_expit(hb[pos]) + cppo_log_1m_expit(ha[pos]) + log(-expm1(-dp))
  }
  out
}

#' Numerically stable q = 1 / expm1(delta) and q * (1 + q) for delta > 0
#' @keywords internal
#' @noRd
cppo_interval_q <- function(delta) {
  q <- ifelse(delta > 35.0, exp(-delta), 1.0 / expm1(delta))
  q1q <- q * (1.0 + q)
  list(q = q, q1q = q1q)
}

#' Scale-invariant correlation-matrix spectral floor for inverse and log-determinant
#'
#' Scales symmetric matrix H using signed diagonal threshold
#' \code{d[i] = sqrt(H[i,i])} if \code{H[i,i] >= corr_ev_floor} else \code{1.0},
#' eigendecomposes \code{C = D^{-1} H D^{-1}}, floors eigenvalues at
#' \code{corr_ev_floor}, and returns \code{H_floored^{-1}}, \code{log|H_floored|},
#' and the active-subspace pseudoinverse \code{inv_active} (zeroing boundary-degenerate
#' eigenmodes with \code{ev < active_ev_floor}).
#'
#' @keywords internal
#' @noRd
cppo_spectral_inv_logdet <- function(H, corr_ev_floor = 1e-12,
                                     active_ev_floor = 1e-8,
                                     eta_idx = integer(0)) {
  H <- 0.5 * (H + t(H))
  P <- nrow(H)
  if (P == 0L) {
    return(list(inv = matrix(0.0, 0L, 0L), inv_active = matrix(0.0, 0L, 0L),
                logdet = 0.0, min_corr_ev = Inf, floored = FALSE))
  }

  diag_h <- diag(H)
  d <- sqrt(ifelse(diag_h >= corr_ev_floor, diag_h, 1.0))
  inv_d <- 1.0 / d
  C <- (H * inv_d) * rep(inv_d, each = P)
  C <- 0.5 * (C + t(C))

  eig <- eigen(C, symmetric = TRUE)
  ev <- eig$values
  Q <- eig$vectors
  ev_fl <- pmax(ev, corr_ev_floor)

  logdet <- 2.0 * sum(log(d)) + sum(log(ev_fl))
  C_inv <- Q %*% ((1.0 / ev_fl) * t(Q))
  H_inv <- (C_inv * inv_d) * rep(inv_d, each = P)
  H_inv <- 0.5 * (H_inv + t(H_inv))

  # Active-subspace pseudoinverse: drops boundary-collapsed eta_j
  # (H_jj < 1e-8 * max(1, max_eta_diag)) and degenerate eigenmodes
  # (H_jj < corr_ev_floor or corr_eval < active_ev_floor) so Wood (2016)
  # J_theta and dR/drho cannot amplify boundary zero-weight noise.
  active_coord <- diag_h >= corr_ev_floor
  if (length(eta_idx) > 0L) {
    max_eta_d <- max(c(1.0, diag_h[eta_idx]), na.rm = TRUE)
    active_coord[eta_idx] <- active_coord[eta_idx] &
      (diag_h[eta_idx] >= active_ev_floor * max_eta_d)
  }
  H_inv_act <- matrix(0.0, nrow = P, ncol = P)
  act_idx <- which(active_coord)
  if (length(act_idx) > 0L) {
    H_sub <- H[act_idx, act_idx, drop = FALSE]
    d_sub <- sqrt(diag(H_sub))
    inv_d_sub <- 1.0 / d_sub
    C_sub <- (H_sub * inv_d_sub) * rep(inv_d_sub, each = length(act_idx))
    C_sub <- 0.5 * (C_sub + t(C_sub))
    eig_sub <- eigen(C_sub, symmetric = TRUE)
    inv_ev_sub <- ifelse(eig_sub$values >= active_ev_floor, 1.0 / eig_sub$values, 0.0)
    C_inv_sub <- eig_sub$vectors %*% (inv_ev_sub * t(eig_sub$vectors))
    H_inv_sub <- (C_inv_sub * inv_d_sub) * rep(inv_d_sub, each = length(act_idx))
    H_inv_act[act_idx, act_idx] <- 0.5 * (H_inv_sub + t(H_inv_sub))
  }

  list(
    inv = H_inv,
    inv_active = H_inv_act,
    logdet = logdet,
    min_corr_ev = min(ev),
    floored = any(ev < corr_ev_floor)
  )
}

#' Symmetric positive-semidefinite matrix square root
#' @keywords internal
#' @noRd
cppo_sym_sqrt <- function(V) {
  V <- 0.5 * (V + t(V))
  eig <- eigen(V, symmetric = TRUE)
  ev_s <- sqrt(pmax(eig$values, 0.0))
  R <- eig$vectors %*% (ev_s * t(eig$vectors))
  0.5 * (R + t(R))
}

#' Compute log|S_total(rho)|_+ by connected overlapping penalty blocks
#'
#' Groups penalties whose contiguous slices [S_starts[m], S_starts[m] + nrow(S_list[[m]]))
#' overlap into connected blocks, forms S_block = sum_{m in block} lambdas[m] * S_m,
#' and sums log(ev) over positive eigenvalues ev > 1e-12 * max(ev).
#' For disjoint blocks, this equals sum_m (rank(S_m) * log(lambdas[m]) + log|S_m|_+).
#'
#' @param S_list List of symmetric PSD penalty matrices.
#' @param S_starts 0-based integer vector of starting parameter indices.
#' @param lambdas Numeric vector of positive smoothing parameters.
#'
#' @return Numeric scalar log pseudo-determinant of S_total.
#' @keywords internal
#' @noRd
cppo_oracle_logdet_S <- function(S_list, S_starts, lambdas) {
  M <- length(S_list)
  if (M == 0L) return(0.0)

  starts <- as.integer(S_starts)
  dims <- vapply(S_list, nrow, integer(1L))
  ends <- starts + dims

  ord <- order(starts, ends)
  total_logdet <- 0.0

  pos <- 1L
  while (pos <= M) {
    comp_idx <- ord[pos]
    comp_start <- starts[comp_idx]
    comp_end <- ends[comp_idx]
    members <- comp_idx
    pos <- pos + 1L

    while (pos <= M && starts[ord[pos]] < comp_end) {
      m_next <- ord[pos]
      members <- c(members, m_next)
      if (ends[m_next] > comp_end) comp_end <- ends[m_next]
      pos <- pos + 1L
    }

    comp_dim <- comp_end - comp_start
    S_block <- matrix(0.0, nrow = comp_dim, ncol = comp_dim)
    for (m in members) {
      rel <- (starts[m] - comp_start) + seq_len(dims[m])
      S_block[rel, rel] <- S_block[rel, rel] + as.numeric(lambdas[m]) * S_list[[m]]
    }
    S_block <- 0.5 * (S_block + t(S_block))
    ev <- eigen(S_block, symmetric = TRUE, only.values = TRUE)$values
    max_ev <- max(ev)
    if (is.finite(max_ev) && max_ev > 0.0) {
      ev_pos <- ev[ev > 1e-12 * max_ev]
      if (length(ev_pos) > 0L) {
        total_logdet <- total_logdet + sum(log(ev_pos))
      }
    }
  }

  total_logdet
}

# ---- Core likelihood, exact analytic gradient, exact analytic Hessian, and score_mat ----

#' Plain-R reference evaluator for CPPO objective, analytic gradient, Hessian, and scores
#'
#' Matches the exact unified parameter layout:
#'   \code{theta = [beta_lp (P_lp), eta (J), d (K_npo * J)]}
#' with 0-based \code{S_starts} and positive weighted log-likelihood scores
#' \code{score_mat[i, ] = weights[i] * d(ll_i)/d(theta)}.
#'
#' @param theta Numeric parameter vector of length \code{P = P_lp + J + K_npo * J}.
#' @param X_lp Numeric design matrix (\code{n x P_lp}).
#' @param Z Numeric non-PO design matrix (\code{n x K_npo}); may be \code{NULL} or 0-col.
#' @param It_a Numeric matrix (\code{n x J}) of centered I-spline basis at lower bound \code{a}.
#' @param M_a Numeric matrix (\code{n x J}) of M-spline derivative basis at \code{a}.
#' @param It_b Numeric matrix (\code{n x J}) of centered I-spline basis at upper bound \code{b}.
#' @param obs_type Integer vector of length \code{n} in \code{0..4}.
#' @param weights Numeric vector of length \code{n} (defaults to all 1s).
#' @param S_list List of symmetric PSD penalty matrices.
#' @param S_starts 0-based integer vector of starting indices for each penalty in \code{S_list}.
#' @param lambdas Numeric vector of smoothing parameters (same length as \code{S_list}).
#'
#' @return A list with \code{nll} (penalized negative log-likelihood), \code{loglik}
#'   (unpenalized weighted log-likelihood), \code{grad} (gradient of \code{nll}),
#'   \code{hess} (exact Hessian of \code{nll}), \code{score_mat} (\code{n x P}
#'   per-observation weighted log-likelihood score matrix), \code{h_a}, \code{hp_a}, \code{h_b}.
#' @keywords internal
#' @noRd
cppo_oracle_eval <- function(theta, X_lp, Z, It_a, M_a, It_b, obs_type,
                             weights = NULL, S_list = list(),
                             S_starts = integer(0), lambdas = numeric(0)) {
  theta <- as.numeric(theta)
  X_lp <- as.matrix(X_lp)
  n <- nrow(X_lp)
  P_lp <- ncol(X_lp)
  It_a <- as.matrix(It_a)
  M_a <- as.matrix(M_a)
  It_b <- as.matrix(It_b)
  J <- ncol(It_a)
  obs_type <- as.integer(obs_type)

  if (is.null(Z) || ncol(as.matrix(Z)) == 0L) {
    Z <- matrix(0.0, nrow = n, ncol = 0L)
  } else {
    Z <- as.matrix(Z)
  }
  K_npo <- ncol(Z)

  if (is.null(weights)) {
    weights <- rep(1.0, n)
  } else {
    weights <- as.numeric(weights)
  }

  P <- P_lp + J + K_npo * J
  if (length(theta) != P) {
    stop("Length of `theta` (", length(theta), ") does not match P = ", P, ".", call. = FALSE)
  }

  beta <- if (P_lp > 0L) theta[seq_len(P_lp)] else numeric(0)
  eta <- theta[P_lp + seq_len(J)]

  if (K_npo > 0L) {
    d_mat <- matrix(theta[(P_lp + J + 1L):P], nrow = K_npo, ncol = J, byrow = TRUE)
    psi <- Z %*% d_mat + rep(eta, each = n)
  } else {
    psi <- matrix(rep(eta, each = n), nrow = n, ncol = J)
  }

  # Safe exponent clamp (never activates in normal interior regimes)
  psi_clamped <- pmin(pmax(psi, -50.0), 50.0)
  w <- exp(psi_clamped)

  # Clean unused basis entries so 0 * Inf/NA cannot occur
  use_a <- obs_type %in% c(0L, 2L, 3L)
  use_p <- obs_type == 0L
  use_b <- obs_type %in% c(1L, 3L)

  It_a_c <- It_a
  M_a_c <- M_a
  It_b_c <- It_b
  if (any(!use_a)) It_a_c[!use_a, ] <- 0.0
  if (any(!use_p)) M_a_c[!use_p, ] <- 0.0
  if (any(!use_b)) It_b_c[!use_b, ] <- 0.0

  lp <- if (P_lp > 0L) as.numeric(X_lp %*% beta) else rep(0.0, n)
  w_It_a <- w * It_a_c
  w_M_a <- w * M_a_c
  w_It_b <- w * It_b_c

  h_a <- -lp + rowSums(w_It_a)
  hp_a <- rowSums(w_M_a)
  h_b <- -lp + rowSums(w_It_b)

  # Per-observation negative log-likelihood phi_i = -ll_i and derivatives w.r.t. (h_a, hp_a, h_b)
  ll_i <- numeric(n)
  g_a <- numeric(n)
  g_p <- numeric(n)
  g_b <- numeric(n)
  H_aa <- numeric(n)
  H_bb <- numeric(n)
  H_ab <- numeric(n)
  H_pp <- numeric(n)

  # Type 0: exact
  idx0 <- which(obs_type == 0L)
  if (length(idx0) > 0L) {
    ha0 <- h_a[idx0]
    hp0 <- hp_a[idx0]
    if (any(!is.finite(hp0) | hp0 <= 0.0)) {
      return(list(
        nll = Inf, loglik = -Inf,
        grad = rep(NA_real_, P), hess = matrix(NA_real_, P, P),
        score_mat = matrix(NA_real_, n, P),
        h_a = h_a, hp_a = hp_a, h_b = h_b
      ))
    }
    F0 <- stats::plogis(ha0)
    ll_i[idx0] <- cppo_log_expit(ha0) + cppo_log_1m_expit(ha0) + log(hp0)
    g_a[idx0] <- 2.0 * F0 - 1.0
    H_aa[idx0] <- 2.0 * F0 * (1.0 - F0)
    g_p[idx0] <- -1.0 / hp0
    H_pp[idx0] <- 1.0 / (hp0 * hp0)
  }

  # Type 1: left-censored at b
  idx1 <- which(obs_type == 1L)
  if (length(idx1) > 0L) {
    hb1 <- h_b[idx1]
    F1 <- stats::plogis(hb1)
    ll_i[idx1] <- cppo_log_expit(hb1)
    g_b[idx1] <- F1 - 1.0
    H_bb[idx1] <- F1 * (1.0 - F1)
  }

  # Type 2: right-censored at a
  idx2 <- which(obs_type == 2L)
  if (length(idx2) > 0L) {
    ha2 <- h_a[idx2]
    F2 <- stats::plogis(ha2)
    ll_i[idx2] <- cppo_log_1m_expit(ha2)
    g_a[idx2] <- F2
    H_aa[idx2] <- F2 * (1.0 - F2)
  }

  # Type 3: interval-censored [a, b]
  idx3 <- which(obs_type == 3L)
  if (length(idx3) > 0L) {
    ha3 <- h_a[idx3]
    hb3 <- h_b[idx3]
    delta3 <- hb3 - ha3
    if (any(!is.finite(delta3) | delta3 <= 0.0)) {
      return(list(
        nll = Inf, loglik = -Inf,
        grad = rep(NA_real_, P), hess = matrix(NA_real_, P, P),
        score_mat = matrix(NA_real_, n, P),
        h_a = h_a, hp_a = hp_a, h_b = h_b
      ))
    }
    Fa3 <- stats::plogis(ha3)
    Fb3 <- stats::plogis(hb3)
    qres <- cppo_interval_q(delta3)
    ll_i[idx3] <- cppo_log_diff_expit(ha3, hb3)
    g_a[idx3] <- Fa3 + qres$q
    g_b[idx3] <- Fb3 - 1.0 - qres$q
    H_aa[idx3] <- Fa3 * (1.0 - Fa3) + qres$q1q
    H_bb[idx3] <- Fb3 * (1.0 - Fb3) + qres$q1q
    H_ab[idx3] <- -qres$q1q
  }

  # Type 4: uninformative (all contributions remain 0)

  loglik <- sum(weights * ll_i)
  nll_data <- -loglik

  # Build gradient Jacobian matrices V_a, V_p, V_b (each n x P)
  V_a <- matrix(0.0, nrow = n, ncol = P)
  V_p <- matrix(0.0, nrow = n, ncol = P)
  V_b <- matrix(0.0, nrow = n, ncol = P)

  if (P_lp > 0L) {
    V_a[use_a, seq_len(P_lp)] <- -X_lp[use_a, , drop = FALSE]
    V_b[use_b, seq_len(P_lp)] <- -X_lp[use_b, , drop = FALSE]
  }
  eta_cols <- P_lp + seq_len(J)
  V_a[, eta_cols] <- w_It_a
  V_p[, eta_cols] <- w_M_a
  V_b[, eta_cols] <- w_It_b

  if (K_npo > 0L) {
    for (k in seq_len(K_npo)) {
      d_cols <- P_lp + J + (k - 1L) * J + seq_len(J)
      zk <- Z[, k]
      V_a[, d_cols] <- zk * w_It_a
      V_p[, d_cols] <- zk * w_M_a
      V_b[, d_cols] <- zk * w_It_b
    }
  }

  # Weighted positive log-likelihood scores: score_mat[i, ] = weights[i] * d(ll_i)/d(theta)
  score_mat <- -(weights * g_a) * V_a - (weights * g_p) * V_p - (weights * g_b) * V_b
  grad <- -colSums(score_mat)

  # Exact first-order chain-rule Hessian
  hess <- crossprod(V_a, (weights * H_aa) * V_a) +
          crossprod(V_b, (weights * H_bb) * V_b) +
          crossprod(V_p, (weights * H_pp) * V_p)
  if (any(H_ab != 0.0)) {
    H_ab_mat <- crossprod(V_a, (weights * H_ab) * V_b)
    hess <- hess + H_ab_mat + t(H_ab_mat)
  }

  # Exact second-order curvature Hessian from w_ij = exp(eta_j + sum_k Z_ik d_{k,j})
  # C_mat[i, j] = weights[i] * w[i, j] * (g_a * It_a + g_p * M_a + g_b * It_b)
  C_mat <- weights * (g_a * w_It_a + g_p * w_M_a + g_b * w_It_b)
  Z_tilde <- if (K_npo > 0L) cbind(1.0, Z) else matrix(1.0, nrow = n, ncol = 1L)

  for (j in seq_len(J)) {
    idx_j <- if (K_npo > 0L) {
      c(P_lp + j, P_lp + J + (seq_len(K_npo) - 1L) * J + j)
    } else {
      P_lp + j
    }
    hess[idx_j, idx_j] <- hess[idx_j, idx_j] + crossprod(Z_tilde, C_mat[, j] * Z_tilde)
  }

  # Quadratic penalty contributions
  pen_val <- 0.0
  M_pen <- length(S_list)
  if (M_pen > 0L) {
    S_starts <- as.integer(S_starts)
    lambdas <- as.numeric(lambdas)
    for (m in seq_len(M_pen)) {
      S_m <- S_list[[m]]
      d_m <- nrow(S_m)
      idx_m <- S_starts[m] + seq_len(d_m)
      lam_m <- lambdas[m]
      th_m <- theta[idx_m]
      S_th <- as.numeric(S_m %*% th_m)
      pen_val <- pen_val + 0.5 * lam_m * sum(th_m * S_th)
      grad[idx_m] <- grad[idx_m] + lam_m * S_th
      hess[idx_m, idx_m] <- hess[idx_m, idx_m] + lam_m * S_m
    }
  }

  hess <- 0.5 * (hess + t(hess))
  nll <- nll_data + pen_val

  list(
    nll = nll,
    loglik = loglik,
    grad = grad,
    hess = hess,
    score_mat = score_mat,
    h_a = h_a,
    hp_a = hp_a,
    h_b = h_b
  )
}

# ---- Inner damped Newton-Raphson solver ----

#' Inner damped Newton-Raphson solver for fixed smoothing parameters
#' @keywords internal
#' @noRd
cppo_oracle_inner_solve <- function(theta_init, X_lp, Z, It_a, M_a, It_b,
                                    obs_type, weights, S_list, S_starts,
                                    lambdas, max_iter = 200L, tol = 1e-9,
                                    corr_ev_floor = 1e-12) {
  theta <- as.numeric(theta_init)
  P <- length(theta)
  P_lp <- ncol(as.matrix(X_lp))
  J <- ncol(as.matrix(It_a))
  eta_idx <- P_lp + seq_len(J)

  ev <- cppo_oracle_eval(
    theta, X_lp, Z, It_a, M_a, It_b, obs_type,
    weights, S_list, S_starts, lambdas
  )
  converged <- FALSE
  iter <- 0L

  for (it in seq_len(max_iter)) {
    iter <- it
    grad_inf <- max(abs(ev$grad))
    if (is.finite(grad_inf) && grad_inf < tol) {
      converged <- TRUE
      break
    }

    # Modified Newton step with Greenstadt / Nocedal-Wright spectral modification
    # in correlation space when H is genuinely indefinite (min_ev < -1e-8),
    # preserving exact corr_ev_floor for PSD / near-singular Hessians.
    H_sym <- 0.5 * (ev$hess + t(ev$hess))
    diag_sc <- diag(H_sym)
    d_sc <- sqrt(ifelse(diag_sc >= corr_ev_floor, diag_sc, 1.0))
    inv_d <- 1.0 / d_sc
    C_mat <- (H_sym * inv_d) * rep(inv_d, each = P)
    C_mat <- 0.5 * (C_mat + t(C_mat))
    eig_c <- eigen(C_mat, symmetric = TRUE)
    ev_c <- eig_c$values
    Q_c <- eig_c$vectors
    g_sc <- ev$grad * inv_d
    Qt_g <- as.numeric(crossprod(Q_c, g_sc))

    min_ev_c <- min(ev_c)
    if (min_ev_c < -1e-8) {
      ev_mod <- pmax(abs(ev_c), 1e-3)
    } else {
      ev_mod <- pmax(ev_c, corr_ev_floor)
    }
    step_sc <- -as.numeric(Q_c %*% (Qt_g / ev_mod))
    step <- step_sc * inv_d

    # Scale-invariant Newton decrement convergence check (critical when lambda ~ 1e5..1e8
    # causes float64 rounding in lambda * S * theta to floor raw ||grad||_inf above tol)
    g_dot_s <- sum(ev$grad * step)
    rel_grad <- max(abs(ev$grad) / pmax(1.0, abs(diag_sc) * (1.0 + abs(theta))))
    newton_dec <- sqrt(max(0.0, -g_dot_s))
    nll_gap <- 0.5 * max(0.0, -g_dot_s)
    if (min_ev_c > -1e-8 && is.finite(newton_dec) &&
        ((rel_grad < tol && newton_dec < tol && max(abs(step)) < tol) ||
         (it > 1L && (grad_inf < tol || rel_grad < tol) &&
          max(abs(step)) < tol &&
          nll_gap <= max(tol * tol, 1e-14 * (1.0 + abs(ev$nll)))))) {
      converged <- TRUE
      break
    }

    # Ensure sufficient descent angle
    g_norm <- sqrt(sum(ev$grad^2))
    s_norm <- sqrt(sum(step^2))
    if (!is.finite(g_dot_s) || g_dot_s >= -1e-10 * g_norm * s_norm) {
      tau <- max(1e-2 - min_ev_c, 1e-2)
      for (k in seq_len(10L)) {
        step_sc <- -as.numeric(Q_c %*% (Qt_g / (ev_c + tau)))
        step <- step_sc * inv_d
        g_dot_s <- sum(ev$grad * step)
        s_norm <- sqrt(sum(step^2))
        if (is.finite(g_dot_s) && g_dot_s < -1e-10 * g_norm * s_norm) break
        tau <- tau * 10.0
      }
    }

    # Cap extreme single-step jumps
    max_step <- max(abs(step))
    if (is.finite(max_step) && max_step > 10.0) {
      step <- step * (10.0 / max_step)
      g_dot_s <- sum(ev$grad * step)
    }

    # Backtracking line search with optional linear-spacing retraction on eta
    alpha <- 1.0
    accepted <- FALSE
    ev_new <- NULL
    theta_new <- theta

    for (ls in seq_len(40L)) {
      cand <- theta + alpha * step
      # Exact linear-spacing retraction on eta for curved separation valleys
      d_eta <- alpha * step[eta_idx]
      use_retr <- (d_eta > -0.5) & (abs(d_eta) > 0.25)
      if (any(use_retr)) {
        cand[eta_idx[use_retr]] <- theta[eta_idx[use_retr]] + log1p(d_eta[use_retr])
      }

      ev_try <- cppo_oracle_eval(
        cand, X_lp, Z, It_a, M_a, It_b, obs_type,
        weights, S_list, S_starts, lambdas
      )
      if (is.finite(ev_try$nll) && ev_try$nll <= ev$nll + 1e-4 * alpha * g_dot_s) {
        theta_new <- cand
        ev_new <- ev_try
        accepted <- TRUE
        break
      }
      # Also try plain step if retraction was used
      if (any(use_retr)) {
        cand_plain <- theta + alpha * step
        ev_plain <- cppo_oracle_eval(
          cand_plain, X_lp, Z, It_a, M_a, It_b, obs_type,
          weights, S_list, S_starts, lambdas
        )
        if (is.finite(ev_plain$nll) && ev_plain$nll <= ev$nll + 1e-4 * alpha * g_dot_s) {
          theta_new <- cand_plain
          ev_new <- ev_plain
          accepted <- TRUE
          break
        }
      }
      alpha <- alpha * 0.5
    }

    if (!accepted) {
      # Flat-step convergence check
      if (min_ev_c > -1e-8 && (grad_inf < max(tol * 100.0, 1e-6) ||
                                (rel_grad < max(tol * 100.0, 1e-6) && newton_dec < max(tol * 10.0, 1e-7)))) {
        converged <- TRUE
      }
      break
    }

    step_norm <- max(abs(theta_new - theta))
    nll_diff <- abs(ev$nll - ev_new$nll)
    theta <- theta_new
    ev <- ev_new

    rel_grad_new <- max(abs(ev$grad) / pmax(1.0, abs(diag(ev$hess)) * (1.0 + abs(theta))))
    if (max(abs(ev$grad)) < tol ||
        (step_norm < tol * 0.1 && nll_diff < tol * 0.01 * (1.0 + abs(ev$nll)) &&
         rel_grad_new < max(tol * 10.0, 1e-7))) {
      converged <- TRUE
      break
    }
  }

  inv_res <- cppo_spectral_inv_logdet(
    ev$hess, corr_ev_floor = corr_ev_floor, eta_idx = eta_idx
  )

  list(
    theta = theta,
    eval = ev,
    inv_res = inv_res,
    converged = converged,
    iter = as.integer(iter)
  )
}

# ---- Laplace-REML objective ----

#' Evaluate plain-R Laplace-REML criterion at log-smoothing-parameter vector rho
#'
#' Computes:
#'   \code{V_reml(rho) = nll_pen(theta_hat, rho) + 0.5 * log|H_pen(theta_hat, rho)| - 0.5 * log|S_total(rho)|_+}
#' with connected-block eigendecomposition for \code{log|S_total(rho)|_+} so
#' overlapping penalties (e.g., 2D \code{non_po = ~ s(x0)}) are handled exactly.
#'
#' @param rho Numeric vector of free log-smoothing parameters.
#' @param theta_init Starting \code{theta} vector for inner Newton solve.
#' @param X_lp,Z,It_a,M_a,It_b,obs_type,weights,S_list,S_starts Model inputs.
#' @param sp_is_fixed Logical vector of length \code{length(S_list)} indicating
#'   which smoothing parameters are held fixed.
#' @param sp_fixed_vals Numeric vector of length \code{length(S_list)} supplying
#'   fixed lambda values (used where \code{sp_is_fixed} is \code{TRUE}).
#' @param max_iter,tol,corr_ev_floor Inner solver controls.
#'
#' @return A list with \code{reml}, \code{theta}, \code{eval}, \code{inv_res},
#'   \code{lambdas}, \code{logdet_H}, \code{logdet_S}, \code{converged}, \code{iter}.
#' @keywords internal
#' @noRd
cppo_oracle_reml <- function(rho, theta_init, X_lp, Z, It_a, M_a, It_b,
                             obs_type, weights = NULL, S_list = list(),
                             S_starts = integer(0),
                             sp_is_fixed = rep(FALSE, length(S_list)),
                             sp_fixed_vals = rep(1.0, length(S_list)),
                             max_iter = 200L, tol = 1e-9,
                             corr_ev_floor = 1e-12) {
  M <- length(S_list)
  lambdas <- numeric(M)
  if (M > 0L) {
    sp_is_fixed <- as.logical(sp_is_fixed)
    free_idx <- which(!sp_is_fixed)
    fixed_idx <- which(sp_is_fixed)
    if (length(rho) != length(free_idx)) {
      stop("Length of `rho` (", length(rho), ") does not match number of free penalties (",
           length(free_idx), ").", call. = FALSE)
    }
    if (length(free_idx) > 0L) lambdas[free_idx] <- exp(as.numeric(rho))
    if (length(fixed_idx) > 0L) lambdas[fixed_idx] <- as.numeric(sp_fixed_vals[fixed_idx])
  }

  sol <- cppo_oracle_inner_solve(
    theta_init = theta_init, X_lp = X_lp, Z = Z,
    It_a = It_a, M_a = M_a, It_b = It_b,
    obs_type = obs_type, weights = weights,
    S_list = S_list, S_starts = S_starts, lambdas = lambdas,
    max_iter = max_iter, tol = tol, corr_ev_floor = corr_ev_floor
  )

  logdet_H <- sol$inv_res$logdet
  logdet_S <- cppo_oracle_logdet_S(S_list, S_starts, lambdas)
  reml <- sol$eval$nll + 0.5 * logdet_H - 0.5 * logdet_S

  list(
    reml = reml,
    theta = sol$theta,
    eval = sol$eval,
    inv_res = sol$inv_res,
    lambdas = lambdas,
    logdet_H = logdet_H,
    logdet_S = logdet_S,
    converged = sol$converged,
    iter = sol$iter
  )
}

# ---- Robust Gram-form sandwich covariance ----

#' Exact PSD Gram-form robust covariance (HC0, HC1, cluster)
#'
#' Computes \code{V_rob = scale * sum_g (V_b s_g)(V_b s_g)^T} in exact Gram form
#' so positive semidefiniteness is guaranteed numerically. Supports optional
#' zero-weight exclusion (\code{weights > 0}) and penalized score centering
#' (\code{penalty_grad / G} subtracted per represented sandwich unit).
#'
#' @param vcov_model Conditional model covariance \code{V_b = H_pen^{-1}} (\code{P x P}).
#' @param score_mat Per-observation weighted log-likelihood score matrix (\code{n x P}).
#' @param type One of \code{"HC0"}, \code{"HC1"}, or \code{"cluster"}.
#' @param edf Effective degrees of freedom (used for \code{HC1} factor \code{n / (n - edf)}).
#' @param cluster Optional vector of cluster IDs of length \code{n} (required if
#'   \code{type == "cluster"}).
#' @param weights Optional numeric weight vector of length \code{n}; rows with
#'   \code{weights <= 0} are excluded before forming sandwich units.
#' @param penalty_grad Optional numeric vector of length \code{P} equal to
#'   \code{S_total(lambda) \%*\% theta_hat}; when supplied, \code{penalty_grad / G}
#'   is subtracted from each represented sandwich unit before forming the Gram product.
#'
#' @return Symmetric PSD \code{P x P} covariance matrix.
#' @keywords internal
#' @noRd
cppo_oracle_vcov_robust <- function(vcov_model, score_mat,
                                    type = c("HC0", "HC1", "cluster"),
                                    edf = ncol(vcov_model),
                                    cluster = NULL,
                                    weights = NULL,
                                    penalty_grad = NULL) {
  type <- match.arg(type)
  vcov_model <- 0.5 * (as.matrix(vcov_model) + t(as.matrix(vcov_model)))
  score_mat <- as.matrix(score_mat)
  n <- nrow(score_mat)

  if (!is.null(weights)) {
    keep <- as.numeric(weights) > 0.0
    score_mat <- score_mat[keep, , drop = FALSE]
    if (!is.null(cluster)) cluster <- cluster[keep]
    n <- nrow(score_mat)
  }

  if (type == "cluster") {
    if (is.null(cluster)) {
      stop("`cluster` must be supplied when `type = 'cluster'`.", call. = FALSE)
    }
    if (length(cluster) != n) {
      stop("`cluster` must have length equal to nrow(score_mat) (", n, ").", call. = FALSE)
    }
    if (any(is.na(cluster))) {
      stop("`cluster` cannot contain missing values.", call. = FALSE)
    }
    U <- rowsum(score_mat, group = cluster, reorder = FALSE)
    G <- nrow(U)
    if (G < 2L) {
      stop("At least 2 clusters are required for clustered covariance.", call. = FALSE)
    }
    if (!is.null(penalty_grad)) {
      U <- sweep(U, 2L, as.numeric(penalty_grad) / G, "-")
    }
    A_g <- U %*% vcov_model
    V <- (G / (G - 1.0)) * crossprod(A_g)
  } else {
    U <- score_mat
    if (!is.null(penalty_grad) && n > 0L) {
      U <- sweep(U, 2L, as.numeric(penalty_grad) / n, "-")
    }
    A <- U %*% vcov_model
    scale_fac <- if (type == "HC1") n / max(n - as.numeric(edf), 1.0) else 1.0
    V <- scale_fac * crossprod(A)
  }

  0.5 * (V + t(V))
}

# ---- Full plain-R REML fit + Wood (2016) unconditional covariance ----

#' Full plain-R reference CPPO fit with Laplace-REML and Wood (2016) covariance
#'
#' Optimizes free log-smoothing parameters via Laplace-REML, computes
#' \code{vcov_model}, Wood (2016) \code{vcov_uncond} (including the symmetric
#' matrix-square-root derivative term \code{dR/d(rho)} so covariance remains
#' strictly PD even when \code{theta_hat_d == 0}), effective degrees of freedom,
#' and exact Gram-form robust covariances.
#'
#' @keywords internal
#' @noRd
cppo_oracle_fit <- function(theta_init, X_lp, Z, It_a, M_a, It_b, obs_type,
                            weights = NULL, S_list = list(),
                            S_starts = integer(0),
                            sp_init = rep(1.0, length(S_list)),
                            sp_is_fixed = rep(FALSE, length(S_list)),
                            sp_min = 1e-4, sp_max = 1e8,
                            max_iter = 200L, tol = 1e-9,
                            max_reml_iter = 60L, reml_tol = 1e-6,
                            corr_ev_floor = 1e-12,
                            cluster = NULL) {
  X_lp <- as.matrix(X_lp)
  n <- nrow(X_lp)
  P <- length(theta_init)
  M <- length(S_list)
  if (is.null(weights)) weights <- rep(1.0, n)

  sp_is_fixed <- if (M > 0L) as.logical(sp_is_fixed) else logical(0)
  sp_init <- if (M > 0L) as.numeric(sp_init) else numeric(0)
  free_idx <- which(!sp_is_fixed)
  n_free <- length(free_idx)

  rho_min <- log(max(as.numeric(sp_min), 1e-12))
  rho_max <- if (is.finite(sp_max)) log(as.numeric(sp_max)) else log(1e8)

  # Environment for warm-starting inner solves from best-so-far REML point
  state <- new.env(parent = emptyenv())
  state$theta <- as.numeric(theta_init)
  state$best_reml <- Inf
  state$reml_evals <- 0L

  eval_reml_fn <- function(rho_vec) {
    state$reml_evals <- state$reml_evals + 1L
    # Keep warm-start eta above -8 so a prior trial rho cannot trap Newton in
    # a flat/concave exp(-20) tail if the new rho has an interior minimum.
    th_start <- state$theta
    P_lp_loc <- ncol(X_lp)
    J_loc <- ncol(as.matrix(It_a))
    eta_loc <- P_lp_loc + seq_len(J_loc)
    th_start[eta_loc] <- pmax(th_start[eta_loc], -8.0)

    res <- cppo_oracle_reml(
      rho = rho_vec, theta_init = th_start,
      X_lp = X_lp, Z = Z, It_a = It_a, M_a = M_a, It_b = It_b,
      obs_type = obs_type, weights = weights,
      S_list = S_list, S_starts = S_starts,
      sp_is_fixed = sp_is_fixed, sp_fixed_vals = sp_init,
      max_iter = max_iter, tol = tol, corr_ev_floor = corr_ev_floor
    )
    if (isTRUE(res$converged) && is.finite(res$reml) && res$reml < state$best_reml) {
      state$best_reml <- res$reml
      state$theta <- res$theta
    }
    res$reml
  }

  reml_iter <- 0L
  if (n_free == 0L) {
    rho_hat <- numeric(0)
  } else if (n_free == 1L) {
    opt <- stats::optimize(
      f = eval_reml_fn,
      interval = c(rho_min, rho_max),
      tol = reml_tol
    )
    rho_hat <- opt$minimum
    # Also check endpoints to avoid missing boundary optima
    v_min <- eval_reml_fn(rho_min)
    v_max <- eval_reml_fn(rho_max)
    if (v_min < opt$objective) {
      rho_hat <- rho_min
      opt$objective <- v_min
    }
    if (v_max < opt$objective) {
      rho_hat <- rho_max
    }
    reml_iter <- state$reml_evals
  } else {
    rho_start <- pmin(pmax(log(pmax(sp_init[free_idx], sp_min)), rho_min), rho_max)
    opt <- stats::optim(
      par = rho_start,
      fn = eval_reml_fn,
      method = "L-BFGS-B",
      lower = rep(rho_min, n_free),
      upper = rep(rho_max, n_free),
      control = list(
        maxit = max_reml_iter,
        factr = max(reml_tol / .Machine$double.eps, 1e4)
      )
    )
    rho_hat <- opt$par
    reml_iter <- state$reml_evals
  }

  # Final tight inner solve at rho_hat
  final_res <- cppo_oracle_reml(
    rho = rho_hat, theta_init = state$theta,
    X_lp = X_lp, Z = Z, It_a = It_a, M_a = M_a, It_b = It_b,
    obs_type = obs_type, weights = weights,
    S_list = S_list, S_starts = S_starts,
    sp_is_fixed = sp_is_fixed, sp_fixed_vals = sp_init,
    max_iter = max_iter, tol = min(tol, 1e-10),
    corr_ev_floor = corr_ev_floor
  )

  theta_hat <- final_res$theta
  lambdas_hat <- final_res$lambdas
  hess_pen <- final_res$eval$hess
  vcov_model <- final_res$inv_res$inv

  # Build total penalty matrix for EDF calculation
  S_total <- matrix(0.0, nrow = P, ncol = P)
  if (M > 0L) {
    S_starts_int <- as.integer(S_starts)
    for (m in seq_len(M)) {
      d_m <- nrow(S_list[[m]])
      idx_m <- S_starts_int[m] + seq_len(d_m)
      S_total[idx_m, idx_m] <- S_total[idx_m, idx_m] + lambdas_hat[m] * S_list[[m]]
    }
  }
  H_unpen <- hess_pen - S_total
  F_mat <- vcov_model %*% H_unpen
  edf <- sum(diag(F_mat))
  edf_per_term <- if (M > 0L) {
    vapply(seq_len(M), function(m) {
      d_m <- nrow(S_list[[m]])
      idx_m <- as.integer(S_starts[m]) + seq_len(d_m)
      sum(diag(F_mat[idx_m, idx_m, drop = FALSE]))
    }, numeric(1L))
  } else {
    numeric(0)
  }

  # Wood (2016) unconditional covariance (when any free smoothing parameters exist)
  vcov_uncond <- vcov_model
  V_rho <- matrix(0.0, nrow = n_free, ncol = n_free)
  J_theta <- matrix(0.0, nrow = P, ncol = n_free)

  if (n_free > 0L) {
    # 1. Exact IFT Jacobian J_theta = d(theta_hat)/d(rho) = -V_act (lambda_m S_m theta_hat)
    # Using active-subspace pseudoinverse V_act zeroes degenerate boundary modes
    # (identical to vcov_model on interior well-conditioned fits).
    V_act <- final_res$inv_res$inv_active
    S_starts_int <- as.integer(S_starts)
    for (a in seq_len(n_free)) {
      m <- free_idx[a]
      d_m <- nrow(S_list[[m]])
      idx_m <- S_starts_int[m] + seq_len(d_m)
      g_m <- numeric(P)
      g_m[idx_m] <- lambdas_hat[m] * as.numeric(S_list[[m]] %*% theta_hat[idx_m])
      J_theta[, a] <- -as.numeric(V_act %*% g_m)
    }

    # 2. Central-FD Hessian of REML w.r.t. free rho
    solve_at_rho <- function(r_vec) {
      cppo_oracle_reml(
        rho = r_vec, theta_init = theta_hat,
        X_lp = X_lp, Z = Z, It_a = It_a, M_a = M_a, It_b = It_b,
        obs_type = obs_type, weights = weights,
        S_list = S_list, S_starts = S_starts,
        sp_is_fixed = sp_is_fixed, sp_fixed_vals = sp_init,
        max_iter = max_iter, tol = min(tol, 1e-10),
        corr_ev_floor = corr_ev_floor
      )
    }

    # Optimal step ~1e-2 for 2nd-order scalar central FD of inner-optimized REML
    # (prevents O(eps_inner / h^2) cancellation noise across BLAS/platforms).
    eps_h <- 1e-2
    f0 <- final_res$reml
    H_rho <- matrix(0.0, nrow = n_free, ncol = n_free)

    # Cache +/- single perturbations (reused for diagonal Hessian and dR/drho)
    sol_plus <- vector("list", n_free)
    sol_minus <- vector("list", n_free)
    step_p <- numeric(n_free)
    step_m <- numeric(n_free)

    for (a in seq_len(n_free)) {
      rp <- rho_hat
      rm <- rho_hat
      hp <- eps_h
      hm <- eps_h
      rp[a] <- rho_hat[a] + hp
      rm[a] <- rho_hat[a] - hm
      sol_plus[[a]] <- solve_at_rho(rp)
      sol_minus[[a]] <- solve_at_rho(rm)
      step_p[a] <- hp
      step_m[a] <- hm
      H_rho[a, a] <- (sol_plus[[a]]$reml - 2.0 * f0 + sol_minus[[a]]$reml) / (eps_h * eps_h)
    }

    if (n_free > 1L) {
      for (a in seq_len(n_free - 1L)) {
        for (b in seq.int(a + 1L, n_free)) {
          rpp <- rho_hat; rpp[a] <- rpp[a] + eps_h; rpp[b] <- rpp[b] + eps_h
          rpm <- rho_hat; rpm[a] <- rpm[a] + eps_h; rpm[b] <- rpm[b] - eps_h
          rmp <- rho_hat; rmp[a] <- rmp[a] - eps_h; rmp[b] <- rmp[b] + eps_h
          rmm <- rho_hat; rmm[a] <- rmm[a] - eps_h; rmm[b] <- rmm[b] - eps_h
          hab <- (solve_at_rho(rpp)$reml - solve_at_rho(rpm)$reml -
                  solve_at_rho(rmp)$reml + solve_at_rho(rmm)$reml) / (4.0 * eps_h * eps_h)
          H_rho[a, b] <- hab
          H_rho[b, a] <- hab
        }
      }
    }

    H_rho <- 0.5 * (H_rho + t(H_rho))
    eig_r <- eigen(H_rho, symmetric = TRUE)
    # Wood (2016, Sec. 2.1) regularized inverse of REML Hessian: floor at 0.04
    # (caps Var(rho) <= 25, i.e., sd(rho) <= 5 on log-lambda scale along flat directions)
    ev_r_fl <- pmax(eig_r$values, 0.04)
    V_rho <- eig_r$vectors %*% ((1.0 / ev_r_fl) * t(eig_r$vectors))
    V_rho <- 0.5 * (V_rho + t(V_rho))

    # 3. Symmetric square root derivative dR/d(rho_a) via Wood (2016) fixed
    # active-subspace Sylvester identity using exact penalty derivative
    # dH_a = lambda_m * S_m (satisfies 0 <= V^{1/2}(lambda_m S_m)V^{1/2} <= I,
    # exact at null d == 0 where J_a == 0, and immune to 3rd-derivative fold blowups).
    eig_va <- eigen(V_act, symmetric = TRUE)
    mu_va <- eig_va$values
    Q_va <- eig_va$vectors
    max_mu <- max(mu_va, 0.0)
    act_mask <- mu_va > (1e-12 * max(max_mu, 1.0))
    sqrt_mu <- sqrt(pmax(mu_va, 0.0))
    denom_sylv <- outer(sqrt_mu, sqrt_mu, "+")

    dR_list <- vector("list", n_free)
    for (a in seq_len(n_free)) {
      m <- free_idx[a]
      d_m <- nrow(S_list[[m]])
      idx_m <- S_starts_int[m] + seq_len(d_m)
      dH_a <- matrix(0.0, nrow = P, ncol = P)
      dH_a[idx_m, idx_m] <- lambdas_hat[m] * S_list[[m]]
      dV_a <- -V_act %*% dH_a %*% V_act
      dV_a <- 0.5 * (dV_a + t(dV_a))
      M_eig <- crossprod(Q_va, dV_a %*% Q_va)
      S_eig <- matrix(0.0, nrow = P, ncol = P)
      if (any(act_mask)) {
        S_eig[act_mask, act_mask] <- M_eig[act_mask, act_mask, drop = FALSE] /
          denom_sylv[act_mask, act_mask, drop = FALSE]
      }
      dR_a <- Q_va %*% S_eig %*% t(Q_va)
      dR_list[[a]] <- 0.5 * (dR_a + t(dR_a))
    }

    # Combine V_uncond = V_model + J_theta V_rho J_theta^T + sum_{a,b} V_rho[a,b] dR_a dR_b
    # Compute V_R in exact PSD Gram form via eigen-factor of V_rho
    eig_vr <- eigen(V_rho, symmetric = TRUE)
    L_vr <- eig_vr$vectors %*% diag(sqrt(pmax(eig_vr$values, 0.0)), nrow = n_free, ncol = n_free)

    V_R <- matrix(0.0, nrow = P, ncol = P)
    for (c_idx in seq_len(n_free)) {
      M_c <- matrix(0.0, nrow = P, ncol = P)
      for (a in seq_len(n_free)) {
        M_c <- M_c + L_vr[a, c_idx] * dR_list[[a]]
      }
      V_R <- V_R + crossprod(M_c)
    }

    V_J <- J_theta %*% V_rho %*% t(J_theta)
    vcov_uncond <- vcov_model + V_J + V_R
    vcov_uncond <- 0.5 * (vcov_uncond + t(vcov_uncond))
  }

  vcov_hc0 <- cppo_oracle_vcov_robust(vcov_model, final_res$eval$score_mat, type = "HC0", edf = edf)
  vcov_hc1 <- cppo_oracle_vcov_robust(vcov_model, final_res$eval$score_mat, type = "HC1", edf = edf)
  vcov_cluster <- if (!is.null(cluster)) {
    cppo_oracle_vcov_robust(vcov_model, final_res$eval$score_mat, type = "cluster",
                            edf = edf, cluster = cluster)
  } else {
    NULL
  }

  list(
    theta = theta_hat,
    loglik = final_res$eval$loglik,
    nll_pen = final_res$eval$nll,
    grad_norm = max(abs(final_res$eval$grad)),
    hess_pen = hess_pen,
    vcov_model = vcov_model,
    vcov_uncond = vcov_uncond,
    vcov_hc0 = vcov_hc0,
    vcov_hc1 = vcov_hc1,
    vcov_cluster = vcov_cluster,
    V_rho = V_rho,
    J_theta = J_theta,
    score_mat = final_res$eval$score_mat,
    lambdas = lambdas_hat,
    edf = edf,
    edf_per_term = edf_per_term,
    reml = final_res$reml,
    converged = final_res$converged,
    iter = final_res$iter,
    reml_iter = as.integer(reml_iter)
  )
}
