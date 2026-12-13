// Unified, vectorized, zero-funnel Bayesian CPPO model for the stanli backend.
//
// Parameterization:
//   - Reverse-coded cumulative logit link (matching cppo() / rms::orm):
//       F(y | x, z) = inv_logit(h(y)),  S(y | x, z) = inv_logit(-h(y))
//       h(y)  = -lp + sum_j w_j(z) * (I_j(y) - I_j(y0))
//       h'(y) =       sum_j w_j(z) * M_j(y) > 0
//       w_j(z) = exp(eta_j + sum_k Z_{ik} * d_{k,j})
//   - Active observations (weights > 0, obs_type != 4) are pre-partitioned in R
//     into 4 contiguous blocks: [exact (N0); left (N1); right (N2); interval (N3)].
//   - Parametric + 1D smooth nullspace block uses centered thin QR (when use_qr == 1)
//     with priors placed on the original-scale beta_lin = R_ast_inv * theta_lin.
//   - Non-PO models use an exact unit-Jacobian centered baseline parameterization:
//       eta_c = prior_eta_mean + prior_eta_sd .* eta_raw
//       log_W = eta_c + Z_p_c * D_p + Z_2d_star_c * D_2d_star
//       eta   = eta_c - D_p' * z_p_bar - D_2d_star' * z_2d_star_bar
//     with the prior placed on original eta (100% identical target posterior,
//     eliminating eta-D posterior correlation for diag_e mass-matrix adaptation).
//   - When K_npo > 0 and active rows have U_npo <= 32 unique Z rows (use_unique_z == 1),
//     each obs block is sub-sorted by unique-Z group u = 1..U_npo and evaluated via
//     per-group BLAS gemv with W_u (U_npo x J) instead of an N x J exp/rows_dot_product.
//   - 1D smooths, random intercepts, parametric non-PO, and 2D tensor non-PO use
//     non-centered spectral whitening (exact simultaneous diagonalization for 2D).
//   - Prior df convention: df > 0 -> Half-Student-t(df, 0, sd); df <= 0 -> Half-Normal(0, sd).
//   - generated quantities is intentionally empty; parameter back-transforms and
//     on-demand pointwise log_lik are computed in R.

data {
  // Active observation block sizes (N = N0 + N1 + N2 + N3 >= 1)
  int<lower=0> N0;
  int<lower=0> N1;
  int<lower=0> N2;
  int<lower=0> N3;
  int<lower=1> J;

  // I-spline / M-spline basis blocks (pre-partitioned by obs_type;
  // when use_unique_z == 1, sub-sorted within each block by unique-Z group u = 1..U_npo)
  matrix[N0, J] It_a0;
  matrix[N0, J] M_a0;
  matrix[N1, J] It_b1;
  matrix[N2, J] It_a2;
  matrix[N3, J] It_a3;
  matrix[N3, J] It_b3;
  matrix[N3, J] It_diff3;  // precomputed pmax(It_b3 - It_a3, 0) for zero-cancellation

  // Observation weights (active rows in [0; 1; 2; 3] order)
  int<lower=0, upper=1> has_weights;
  vector<lower=0>[N0 + N1 + N2 + N3] weights;

  // Centered intercept prior
  real prior_intercept_mean;
  real<lower=0> prior_intercept_sd;

  // Linear predictor block: [X_cov, X_sm_null] (centered; Q_ast if use_qr == 1)
  int<lower=0> P_lin;
  int<lower=0, upper=1> use_qr;
  matrix[N0 + N1 + N2 + N3, P_lin] X_lin;
  matrix[P_lin, P_lin] R_ast_inv;
  vector[P_lin] prior_beta_mean;
  vector<lower=0>[P_lin] prior_beta_sd;

  // Baseline I-spline log-slopes eta prior (applied on original uncentered eta)
  vector[J] prior_eta_mean;
  vector<lower=0>[J] prior_eta_sd;

  // 1D main smooths (penalized range-space whitened columns)
  int<lower=0> M_sm;
  int<lower=0> M_sm_free;
  int<lower=0> P_sm_pen;
  matrix[N0 + N1 + N2 + N3, P_sm_pen] X_sm_pen;
  array[P_sm_pen] int<lower=1> sm_pen_block;
  array[M_sm] int<lower=0> sm_free_idx;
  vector<lower=0>[M_sm] sm_tau_fixed;
  vector<lower=0>[M_sm_free] prior_sm_sd;
  vector<lower=0>[M_sm_free] prior_sm_df;

  // Random intercepts (flattened across all grouping factors)
  int<lower=0> M_re;
  int<lower=0> M_re_free;
  int<lower=0> P_re_tot;
  array[M_re, N0 + N1 + N2 + N3] int<lower=1> re_obs_idx;
  array[P_re_tot] int<lower=1> re_level_block;
  array[M_re] int<lower=0> re_free_idx;
  vector<lower=0>[M_re] re_tau_fixed;
  vector<lower=0>[M_re_free] prior_re_sd;
  vector<lower=0>[M_re_free] prior_re_df;

  // Unique-Z block-gemv fast path controls (for non-PO when U_npo <= 32)
  // N_z_full = N when (K_npo_p + K_npo_2d > 0 && use_unique_z == 0), else 0.
  int<lower=0, upper=1> use_unique_z;
  int<lower=0> U_npo;
  int<lower=0> N_z_full;
  // 1-based slice bounds within each obs block (start = 1, end = 0 when empty)
  array[U_npo] int<lower=1> u0_start;
  array[U_npo] int<lower=0> u0_end;
  array[U_npo] int<lower=1> u1_start;
  array[U_npo] int<lower=0> u1_end;
  array[U_npo] int<lower=1> u2_start;
  array[U_npo] int<lower=0> u2_end;
  array[U_npo] int<lower=1> u3_start;
  array[U_npo] int<lower=0> u3_end;

  // Parametric non-PO block (centered Z_p_c / Z_p_u + active column means z_p_bar)
  int<lower=0> M_npo_p;
  int<lower=0> M_npo_p_free;
  int<lower=0> K_npo_p;
  matrix[N_z_full, K_npo_p] Z_p;
  matrix[U_npo, K_npo_p] Z_p_u;
  vector[K_npo_p] z_p_bar;
  array[K_npo_p] int<lower=1> npo_p_col_block;
  matrix[J, J] L_y_inv_T;
  array[M_npo_p] int<lower=0> npo_p_free_idx;
  vector<lower=0>[M_npo_p] npo_p_tau_fixed;
  vector<lower=0>[M_npo_p_free] prior_npo_p_sd;
  vector<lower=0>[M_npo_p_free] prior_npo_p_df;

  // 2D tensor-product non-PO block (centered Z_2d_star_c / Z_2d_star_u + z_2d_star_bar)
  int<lower=0> M_npo_2d;
  int<lower=0> M_npo_2d_y_free;
  int<lower=0> M_npo_2d_x_free;
  int<lower=0> K_npo_2d;
  matrix[N_z_full, K_npo_2d] Z_2d_star;
  matrix[U_npo, K_npo_2d] Z_2d_star_u;
  vector[K_npo_2d] z_2d_star_bar;
  array[K_npo_2d] int<lower=1> npo_2d_col_block;
  vector<lower=0>[K_npo_2d] sqrt_ev_x_2d;
  vector<lower=0>[J] sqrt_ev_y;
  matrix[J, J] U_y_T;
  array[M_npo_2d] int<lower=0> npo_2d_y_free_idx;
  array[M_npo_2d] int<lower=0> npo_2d_x_free_idx;
  vector<lower=0>[M_npo_2d] npo_2d_tau_y_fixed;
  vector<lower=0>[M_npo_2d] npo_2d_tau_x_fixed;
  vector<lower=0>[M_npo_2d_y_free] prior_npo_2d_y_sd;
  vector<lower=0>[M_npo_2d_y_free] prior_npo_2d_y_df;
  vector<lower=0>[M_npo_2d_x_free] prior_npo_2d_x_sd;
  vector<lower=0>[M_npo_2d_x_free] prior_npo_2d_x_df;
}

transformed data {
  int N = N0 + N1 + N2 + N3;
  int has_npo = (K_npo_p > 0 || K_npo_2d > 0) ? 1 : 0;

  int i0_start = 1;
  int i0_end = N0;
  int i1_start = N0 + 1;
  int i1_end = N0 + N1;
  int i2_start = N0 + N1 + 1;
  int i2_end = N0 + N1 + N2;
  int i3_start = N0 + N1 + N2 + 1;
  int i3_end = N;

  vector[J] inv_sqrt_ev_y = inv(sqrt_ev_y);
}

parameters {
  real beta0_c;
  vector[P_lin] theta_lin;
  vector[J] eta_raw;

  vector<lower=0>[M_sm_free] tau_sm_free;
  vector[P_sm_pen] z_sm;

  vector<lower=0>[M_re_free] tau_re_free;
  vector[P_re_tot] z_re;

  vector<lower=0>[M_npo_p_free] tau_npo_p_free;
  matrix[K_npo_p, J] z_npo_p;

  vector<lower=0>[M_npo_2d_y_free] tau_npo_2d_y_free;
  vector<lower=0>[M_npo_2d_x_free] tau_npo_2d_x_free;
  matrix[K_npo_2d, J] z_npo_2d;
}

model {
  // 1. Linear predictor
  beta0_c ~ normal(prior_intercept_mean, prior_intercept_sd);
  vector[N] lp = rep_vector(beta0_c, N);

  if (P_lin > 0) {
    vector[P_lin] beta_lin = use_qr ? (R_ast_inv * theta_lin) : theta_lin;
    beta_lin ~ normal(prior_beta_mean, prior_beta_sd);
    lp += X_lin * theta_lin;
  }

  // 2. 1D main smooths (non-centered spectral range space)
  if (P_sm_pen > 0) {
    z_sm ~ std_normal();
    for (b in 1:M_sm_free) {
      if (prior_sm_df[b] > 0) {
        tau_sm_free[b] ~ student_t(prior_sm_df[b], 0, prior_sm_sd[b]);
      } else {
        tau_sm_free[b] ~ normal(0, prior_sm_sd[b]);
      }
    }
    vector[M_sm] tau_sm;
    for (b in 1:M_sm) {
      tau_sm[b] = (sm_free_idx[b] > 0) ? tau_sm_free[sm_free_idx[b]] : sm_tau_fixed[b];
    }
    lp += X_sm_pen * (tau_sm[sm_pen_block] .* z_sm);
  }

  // 3. Random intercepts (O(N) indexed non-centered)
  if (P_re_tot > 0) {
    z_re ~ std_normal();
    for (b in 1:M_re_free) {
      if (prior_re_df[b] > 0) {
        tau_re_free[b] ~ student_t(prior_re_df[b], 0, prior_re_sd[b]);
      } else {
        tau_re_free[b] ~ normal(0, prior_re_sd[b]);
      }
    }
    vector[M_re] tau_re;
    for (b in 1:M_re) {
      tau_re[b] = (re_free_idx[b] > 0) ? tau_re_free[re_free_idx[b]] : re_tau_fixed[b];
    }
    vector[P_re_tot] u_re = tau_re[re_level_block] .* z_re;
    for (r in 1:M_re) {
      lp += u_re[re_obs_idx[r]];
    }
  }

  // 4. Centered baseline I-spline log-slopes eta_c
  vector[J] eta_c = prior_eta_mean + prior_eta_sd .* eta_raw;

  // 5. Log-likelihood: strict PO fast path vs unique-Z gemv vs full vectorized non-PO
  if (has_npo == 0) {
    eta_raw ~ std_normal();
    vector[J] w = exp(eta_c);

    if (N0 > 0) {
      vector[N0] h0 = -lp[i0_start:i0_end] + It_a0 * w;
      vector[N0] hp0 = M_a0 * w;
      vector[N0] ll0 = log_inv_logit(h0) + log_inv_logit(-h0) + log(hp0);
      target += has_weights ? dot_product(weights[i0_start:i0_end], ll0) : sum(ll0);
    }
    if (N1 > 0) {
      vector[N1] h1 = -lp[i1_start:i1_end] + It_b1 * w;
      vector[N1] ll1 = log_inv_logit(h1);
      target += has_weights ? dot_product(weights[i1_start:i1_end], ll1) : sum(ll1);
    }
    if (N2 > 0) {
      vector[N2] h2 = -lp[i2_start:i2_end] + It_a2 * w;
      vector[N2] ll2 = log_inv_logit(-h2);
      target += has_weights ? dot_product(weights[i2_start:i2_end], ll2) : sum(ll2);
    }
    if (N3 > 0) {
      vector[N3] lp3 = lp[i3_start:i3_end];
      vector[N3] h_a3 = -lp3 + It_a3 * w;
      vector[N3] h_b3 = -lp3 + It_b3 * w;
      vector[N3] delta3 = It_diff3 * w;
      vector[N3] ll3 = log_inv_logit(h_b3) + log_inv_logit(-h_a3) + log1m_exp(-delta3);
      target += has_weights ? dot_product(weights[i3_start:i3_end], ll3) : sum(ll3);
    }
  } else {
    // 5a. Compute whitened non-PO coefficient matrices D_p and D_2d_star
    matrix[K_npo_p, J] D_p;
    matrix[K_npo_2d, J] D_2d_star;
    vector[J] eta = eta_c;

    if (K_npo_p > 0) {
      to_vector(z_npo_p) ~ std_normal();
      for (b in 1:M_npo_p_free) {
        if (prior_npo_p_df[b] > 0) {
          tau_npo_p_free[b] ~ student_t(prior_npo_p_df[b], 0, prior_npo_p_sd[b]);
        } else {
          tau_npo_p_free[b] ~ normal(0, prior_npo_p_sd[b]);
        }
      }
      vector[M_npo_p] tau_npo_p;
      for (b in 1:M_npo_p) {
        tau_npo_p[b] = (npo_p_free_idx[b] > 0) ? tau_npo_p_free[npo_p_free_idx[b]] : npo_p_tau_fixed[b];
      }
      D_p = diag_pre_multiply(tau_npo_p[npo_p_col_block], z_npo_p) * L_y_inv_T;
      eta -= D_p' * z_p_bar;
    }

    if (K_npo_2d > 0) {
      to_vector(z_npo_2d) ~ std_normal();
      for (b in 1:M_npo_2d_y_free) {
        if (prior_npo_2d_y_df[b] > 0) {
          tau_npo_2d_y_free[b] ~ student_t(prior_npo_2d_y_df[b], 0, prior_npo_2d_y_sd[b]);
        } else {
          tau_npo_2d_y_free[b] ~ normal(0, prior_npo_2d_y_sd[b]);
        }
      }
      for (b in 1:M_npo_2d_x_free) {
        if (prior_npo_2d_x_df[b] > 0) {
          tau_npo_2d_x_free[b] ~ student_t(prior_npo_2d_x_df[b], 0, prior_npo_2d_x_sd[b]);
        } else {
          tau_npo_2d_x_free[b] ~ normal(0, prior_npo_2d_x_sd[b]);
        }
      }
      vector[M_npo_2d] tau_npo_2d_y;
      vector[M_npo_2d] tau_npo_2d_x;
      for (b in 1:M_npo_2d) {
        tau_npo_2d_y[b] = (npo_2d_y_free_idx[b] > 0) ? tau_npo_2d_y_free[npo_2d_y_free_idx[b]] : npo_2d_tau_y_fixed[b];
        tau_npo_2d_x[b] = (npo_2d_x_free_idx[b] > 0) ? tau_npo_2d_x_free[npo_2d_x_free_idx[b]] : npo_2d_tau_x_fixed[b];
      }
      matrix[K_npo_2d, J] sd_2d;
      for (k in 1:K_npo_2d) {
        int b = npo_2d_col_block[k];
        real ty = tau_npo_2d_y[b];
        if (sqrt_ev_x_2d[k] == 0) {
          sd_2d[k] = (ty * inv_sqrt_ev_y)';
        } else {
          real tx = tau_npo_2d_x[b];
          real a = ty * sqrt_ev_x_2d[k];
          real ty_tx = ty * tx;
          for (j in 1:J) {
            sd_2d[k, j] = ty_tx / hypot(tx * sqrt_ev_y[j], a);
          }
        }
      }
      D_2d_star = (sd_2d .* z_npo_2d) * U_y_T;
      eta -= D_2d_star' * z_2d_star_bar;
    }

    // Prior on exact original uncentered eta (unit lower-triangular Jacobian = 1)
    eta ~ normal(prior_eta_mean, prior_eta_sd);

    // 5b. Unique-Z block-gemv fast path vs full N x J vectorized path
    if (use_unique_z == 1) {
      matrix[U_npo, J] log_W_u = rep_matrix(eta_c', U_npo);
      if (K_npo_p > 0) {
        log_W_u += Z_p_u * D_p;
      }
      if (K_npo_2d > 0) {
        log_W_u += Z_2d_star_u * D_2d_star;
      }
      matrix[U_npo, J] W_u = exp(log_W_u);

      if (N0 > 0) {
        vector[N0] lp0 = lp[i0_start:i0_end];
        vector[N0] wt0 = weights[i0_start:i0_end];
        for (u in 1:U_npo) {
          int s = u0_start[u];
          int e = u0_end[u];
          if (e >= s) {
            vector[J] wu = W_u[u]';
            vector[e - s + 1] h0 = -lp0[s:e] + It_a0[s:e] * wu;
            vector[e - s + 1] hp0 = M_a0[s:e] * wu;
            vector[e - s + 1] ll0 = log_inv_logit(h0) + log_inv_logit(-h0) + log(hp0);
            target += has_weights ? dot_product(wt0[s:e], ll0) : sum(ll0);
          }
        }
      }
      if (N1 > 0) {
        vector[N1] lp1 = lp[i1_start:i1_end];
        vector[N1] wt1 = weights[i1_start:i1_end];
        for (u in 1:U_npo) {
          int s = u1_start[u];
          int e = u1_end[u];
          if (e >= s) {
            vector[J] wu = W_u[u]';
            vector[e - s + 1] h1 = -lp1[s:e] + It_b1[s:e] * wu;
            vector[e - s + 1] ll1 = log_inv_logit(h1);
            target += has_weights ? dot_product(wt1[s:e], ll1) : sum(ll1);
          }
        }
      }
      if (N2 > 0) {
        vector[N2] lp2 = lp[i2_start:i2_end];
        vector[N2] wt2 = weights[i2_start:i2_end];
        for (u in 1:U_npo) {
          int s = u2_start[u];
          int e = u2_end[u];
          if (e >= s) {
            vector[J] wu = W_u[u]';
            vector[e - s + 1] h2 = -lp2[s:e] + It_a2[s:e] * wu;
            vector[e - s + 1] ll2 = log_inv_logit(-h2);
            target += has_weights ? dot_product(wt2[s:e], ll2) : sum(ll2);
          }
        }
      }
      if (N3 > 0) {
        vector[N3] lp3 = lp[i3_start:i3_end];
        vector[N3] wt3 = weights[i3_start:i3_end];
        for (u in 1:U_npo) {
          int s = u3_start[u];
          int e = u3_end[u];
          if (e >= s) {
            vector[J] wu = W_u[u]';
            vector[e - s + 1] h_a3 = -lp3[s:e] + It_a3[s:e] * wu;
            vector[e - s + 1] h_b3 = -lp3[s:e] + It_b3[s:e] * wu;
            vector[e - s + 1] delta3 = It_diff3[s:e] * wu;
            vector[e - s + 1] ll3 = log_inv_logit(h_b3) + log_inv_logit(-h_a3) + log1m_exp(-delta3);
            target += has_weights ? dot_product(wt3[s:e], ll3) : sum(ll3);
          }
        }
      }
    } else {
      matrix[N, J] log_W = rep_matrix(eta_c', N);
      if (K_npo_p > 0) {
        log_W += Z_p * D_p;
      }
      if (K_npo_2d > 0) {
        log_W += Z_2d_star * D_2d_star;
      }
      matrix[N, J] W = exp(log_W);

      if (N0 > 0) {
        matrix[N0, J] W0 = W[i0_start:i0_end];
        vector[N0] h0 = -lp[i0_start:i0_end] + rows_dot_product(W0, It_a0);
        vector[N0] hp0 = rows_dot_product(W0, M_a0);
        vector[N0] ll0 = log_inv_logit(h0) + log_inv_logit(-h0) + log(hp0);
        target += has_weights ? dot_product(weights[i0_start:i0_end], ll0) : sum(ll0);
      }
      if (N1 > 0) {
        vector[N1] h1 = -lp[i1_start:i1_end] + rows_dot_product(W[i1_start:i1_end], It_b1);
        vector[N1] ll1 = log_inv_logit(h1);
        target += has_weights ? dot_product(weights[i1_start:i1_end], ll1) : sum(ll1);
      }
      if (N2 > 0) {
        vector[N2] h2 = -lp[i2_start:i2_end] + rows_dot_product(W[i2_start:i2_end], It_a2);
        vector[N2] ll2 = log_inv_logit(-h2);
        target += has_weights ? dot_product(weights[i2_start:i2_end], ll2) : sum(ll2);
      }
      if (N3 > 0) {
        vector[N3] lp3 = lp[i3_start:i3_end];
        matrix[N3, J] W3 = W[i3_start:i3_end];
        vector[N3] h_a3 = -lp3 + rows_dot_product(W3, It_a3);
        vector[N3] h_b3 = -lp3 + rows_dot_product(W3, It_b3);
        vector[N3] delta3 = rows_dot_product(W3, It_diff3);
        vector[N3] ll3 = log_inv_logit(h_b3) + log_inv_logit(-h_a3) + log1m_exp(-delta3);
        target += has_weights ? dot_product(weights[i3_start:i3_end], ll3) : sum(ll3);
      }
    }
  }
}
