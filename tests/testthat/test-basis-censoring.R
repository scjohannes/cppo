# Unit tests for R/basis.R, R/censoring.R, and R/penalty.R

test_that("cubic I-splines satisfy dI/dy == M to < 1e-10, monotonicity, and bounds", {
  set.seed(101)
  y_sim <- rnorm(200, mean = 130, sd = 12)
  obs_type <- rep(0L, length(y_sim))

  for (df_val in c(3L, 5L, 8L, 12L)) {
    ks <- cppo_make_knots(y_sim, y_sim, obs_type, df = df_val, cutoff = 130)
    expect_equal(ks$J, length(ks$interior) + 3L)
    if (df_val > 3L) {
      expect_equal(ks$J, df_val)
    }
    expect_true(any(abs(ks$interior - 130) < 1e-12))
    expect_equal(ks$anchor, 130)

    L <- ks$boundary[1L]
    U <- ks$boundary[2L]

    # Dense interior grid for exact derivative check
    grid <- seq(L + 1e-4 * (U - L), U - 1e-4 * (U - L), length.out = 60L)
    ev <- cppo_eval_ispline(grid, ks)
    expect_equal(dim(ev$I), c(length(grid), ks$J))
    expect_equal(dim(ev$It), c(length(grid), ks$J))
    expect_equal(dim(ev$M), c(length(grid), ks$J))

    # Derivative check via central Richardson extrapolation (exact on cubic pieces)
    h <- 1e-4 * (U - L)
    # Keep stencil strictly inside knot intervals by checking min knot spacing
    u_k <- c(L, ks$interior, U)
    min_gap <- min(diff(u_k))
    h <- min(h, 0.2 * min_gap)
    # Exclude grid points within h of an interior knot where 3rd derivative jumps
    if (length(ks$interior) > 0L) {
      near_k <- vapply(grid, function(g) any(abs(g - ks$interior) <= 1.1 * h), logical(1L))
      grid_chk <- grid[!near_k]
    } else {
      grid_chk <- grid
    }
    ev_chk <- cppo_eval_ispline(grid_chk, ks)
    ev_p1 <- cppo_eval_ispline(grid_chk + h, ks)$I
    ev_m1 <- cppo_eval_ispline(grid_chk - h, ks)$I
    ev_p2 <- cppo_eval_ispline(grid_chk + 0.5 * h, ks)$I
    ev_m2 <- cppo_eval_ispline(grid_chk - 0.5 * h, ks)$I
    d1 <- (ev_p1 - ev_m1) / (2.0 * h)
    d2 <- (ev_p2 - ev_m2) / h
    d_rich <- (4.0 * d2 - d1) / 3.0

    expect_lt(max(abs(ev_chk$M - d_rich)), 1e-10)

    # Non-negativity, [0, 1] bounds, monotonicity, and column ordering
    expect_true(all(ev$M >= 0.0))
    expect_true(all(ev$I >= 0.0 & ev$I <= 1.0))
    for (j in seq_len(ks$J)) {
      expect_true(all(diff(ev$I[, j]) >= -1e-14))
    }
    if (ks$J > 1L) {
      for (j in seq_len(ks$J - 1L)) {
        expect_true(all(ev$I[, j] >= ev$I[, j + 1L] - 1e-14))
      }
    }

    # Exact linear representation: w_j = (t_{j+3} - t_j) / 3 gives I %*% w = y - L, M %*% w = 1
    w_lin <- (ks$knots_b3[seq_len(ks$J) + 3L] - ks$knots_b3[seq_len(ks$J)]) / 3.0
    expect_lt(max(abs(as.numeric(ev$I %*% w_lin) - (grid - L))), 1e-12)
    expect_lt(max(abs(as.numeric(ev$M %*% w_lin) - 1.0)), 1e-12)

    # Endpoints and outside boundary
    pts_ext <- c(-Inf, L - 5.0, L, ks$anchor, U, U + 5.0, Inf, NA_real_)
    ev_ext <- cppo_eval_ispline(pts_ext, ks)
    expect_equal(ev_ext$I[1L, ], rep(0.0, ks$J))
    expect_equal(ev_ext$I[2L, ], rep(0.0, ks$J))
    expect_equal(ev_ext$I[3L, ], rep(0.0, ks$J))
    expect_lt(max(abs(ev_ext$It[4L, ])), 1e-15)
    expect_equal(ev_ext$I[5L, ], rep(1.0, ks$J))
    expect_equal(ev_ext$I[6L, ], rep(1.0, ks$J))
    expect_equal(ev_ext$I[7L, ], rep(1.0, ks$J))
    expect_true(all(is.na(ev_ext$I[8L, ])))
    expect_true(all(is.na(ev_ext$M[8L, ])))

    # Positive derivative at exact boundary knots L and U
    expect_gt(sum(ev_ext$M[3L, ]), 0.0)
    expect_gt(sum(ev_ext$M[5L, ]), 0.0)
    expect_equal(ev_ext$M[2L, ], rep(0.0, ks$J))
    expect_equal(ev_ext$M[6L, ], rep(0.0, ks$J))
    expect_equal(ev_ext$out_of_range, c(TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE))
  }
})

test_that("each M-spline integrates to 1 over [L, U] and linear tail extrapolation is C1", {
  y_sim <- seq(0, 10, length.out = 100)
  ks <- cppo_make_knots(y_sim, y_sim, rep(0L, 100L), df = 7L, cutoff = 4.2)
  L <- ks$boundary[1L]
  U <- ks$boundary[2L]

  for (j in seq_len(ks$J)) {
    val <- stats::integrate(
      function(x) cppo_eval_ispline(x, ks)$M[, j],
      lower = L, upper = U, subdivisions = 200L, rel.tol = 1e-10
    )$value
    expect_equal(val, 1.0, tolerance = 1e-8)
  }

  # Linear tail extrapolation maintains dI/dy == M outside [L, U]
  y_out <- c(L - 2.0, L - 0.1, U + 0.1, U + 2.0)
  h <- 1e-4
  ev_c <- cppo_eval_ispline(y_out, ks, extrapolate = TRUE)
  ev_p <- cppo_eval_ispline(y_out + h, ks, extrapolate = TRUE)
  ev_m <- cppo_eval_ispline(y_out - h, ks, extrapolate = TRUE)
  expect_lt(max(abs(ev_c$M - (ev_p$I - ev_m$I) / (2.0 * h))), 1e-10)
})

test_that("cppo_make_knots respects window, cutoff, explicit knots, and edge cases", {
  y <- c(100, 115, 122, 128, 133, 138, 145, 160)
  ot <- rep(0L, length(y))

  # Window fixes boundary knots; cutoff inside window is pinned
  ks_w <- cppo_make_knots(y, y, ot, df = 6L, cutoff = 130, window = c(120, 140))
  expect_equal(ks_w$boundary, c(120, 140))
  expect_true(any(abs(ks_w$interior - 130) < 1e-12))
  expect_equal(ks_w$anchor, 130)

  # Cutoff outside window is NOT pinned inside (L, U)
  ks_out <- cppo_make_knots(y, y, ot, df = 6L, cutoff = 150, window = c(120, 140))
  expect_true(all(ks_out$interior > 120 & ks_out$interior < 140))
  expect_true(ks_out$anchor >= 120 && ks_out$anchor <= 140)

  # Explicit interior knots
  ks_exp <- cppo_make_knots(y, y, ot, knots = c(125, 135), cutoff = 130, window = c(120, 140))
  expect_equal(ks_exp$interior, c(125, 130, 135))
  expect_equal(ks_exp$J, 6L)

  # Constant data safe fallback
  ks_const <- cppo_make_knots(rep(5, 10), rep(5, 10), rep(0L, 10L), df = 4L)
  expect_lt(ks_const$boundary[1L], 5)
  expect_gt(ks_const$boundary[2L], 5)
})

test_that("1D penalized cubic B-spline smooth enforces sum-to-zero and exact prediction", {
  set.seed(42)
  x <- runif(150, -2, 5)
  spec <- cppo_make_smooth_1d(x, k = 8L)

  expect_equal(ncol(spec$X), 7L)
  expect_equal(nrow(spec$X), length(x))
  expect_equal(dim(spec$S), c(7L, 7L))
  expect_equal(spec$rank_S, 6L)

  # Orthogonal to intercept (sum-to-zero)
  expect_lt(max(abs(colMeans(spec$X))), 1e-12)

  # Normalized symmetric PSD penalty
  expect_equal(spec$S, t(spec$S), tolerance = 1e-14)
  expect_equal(mean(diag(spec$S)), 1.0, tolerance = 1e-12)
  ev <- eigen(spec$S, symmetric = TRUE, only.values = TRUE)$values
  expect_true(all(ev >= -1e-12))
  expect_equal(sum(ev > 1e-10), 6L)

  # Linear trend lies in the nullspace of S
  xc <- x - mean(x)
  coef_lin <- qr.solve(spec$X, xc)
  expect_lt(max(abs(as.numeric(spec$X %*% coef_lin) - xc)), 1e-11)
  expect_lt(as.numeric(t(coef_lin) %*% spec$S %*% coef_lin), 1e-11)

  # Prediction matches training basis identically and extrapolates linearly
  X_pred <- cppo_eval_smooth_1d(x, spec)
  expect_lt(max(abs(X_pred - spec$X)), 1e-14)

  x_ext <- c(-4.0, -3.0, 6.0, 7.0)
  X_ext <- cppo_eval_smooth_1d(x_ext, spec)
  expect_equal(dim(X_ext), c(4L, 7L))
  expect_true(all(is.finite(X_ext)))
  # Linear function extrapolation remains exact outside training range
  expect_lt(max(abs(as.numeric(X_ext %*% coef_lin) - (x_ext - mean(x)))), 1e-11)
})

test_that("cens_y constructor, validation, S3 methods, and model.frame work cleanly", {
  y <- cens_y(c(110, -Inf, 140, 120, -Inf, NA), c(110, 100, Inf, 130, Inf, NA))
  expect_s3_class(y, "cppo_cens")
  expect_equal(length(y), 6L)
  expect_equal(is.na(y), c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_equal(dim(as.matrix(y)), c(6L, 2L))

  # Subsetting preserves class on 1D and drops to vector/matrix on 2D
  y_sub <- y[1:3]
  expect_s3_class(y_sub, "cppo_cens")
  expect_equal(length(y_sub), 3L)
  expect_equal(unname(y[1, 1]), 110)

  # Combining
  y2 <- c(y_sub, c(125, 135))
  expect_s3_class(y2, "cppo_cens")
  expect_equal(length(y2), 5L)
  expect_equal(as.matrix(y2)[4:5, 1L], c(125, 135))
  expect_equal(as.matrix(y2)[4:5, 2L], c(125, 135))

  # Formatting & printing
  fmt <- format(y)
  expect_equal(fmt[c(1, 2, 3, 4, 5, 6)],
               c("110", "<=100", ">=140", "[120, 130]", "(-Inf, Inf)", "NA"))
  expect_output(print(y), "<=100")

  # Scalar recycling
  y_lc <- cens_y(-Inf, c(10, 20))
  expect_equal(as.matrix(y_lc)[, 1L], c(-Inf, -Inf))
  expect_equal(as.matrix(y_lc)[, 2L], c(10, 20))

  # data.frame and model.frame with na.omit
  df <- data.frame(y = y, x = 1:6)
  expect_s3_class(df$y, "cppo_cens")
  mf <- stats::model.frame(y ~ x, data = df, na.action = stats::na.omit)
  expect_equal(nrow(mf), 5L)
  resp <- stats::model.response(mf)
  expect_s3_class(resp, "cppo_cens")
  expect_equal(length(resp), 5L)

  # data.table conversion does not recurse infinitely (regression for marginaleffects)
  if (requireNamespace("data.table", quietly = TRUE)) {
    dt <- data.table::as.data.table(df)
    expect_equal(nrow(dt), 6L)
    expect_true(all(c("y.lower", "y.upper", "x") %in% names(dt)))
  }

  # Validation errors
  expect_error(cens_y(c(10, 20), c(5, 25)), "lower <= upper")
  expect_error(cens_y(c(10, NA), c(10, 20)), "both be NA")
  expect_error(cens_y(-Inf, -Inf), "Degenerate")
  expect_error(cens_y(Inf, Inf), "Degenerate")
  expect_error(cens_y(1:3, 1:2), "same length")
})

test_that("cppo_parse_response handles numeric, cens_y, Surv, Ocens, and all window clamping edges", {
  # Exact numeric without window
  p0 <- cppo_parse_response(c(110, 120, 130))
  expect_equal(p0$obs_type, c(0L, 0L, 0L))
  expect_equal(p0$a, c(110, 120, 130))
  expect_equal(p0$b, c(110, 120, 130))

  # Window clamping on EVERY interval edge case with window = c(120, 140)
  lo <- c(
    110, 120, 130, 140, 150,                  # exact: <L, ==L, mid, ==U, >U
    -Inf, -Inf, -Inf, -Inf, -Inf,             # left: <L, ==L, mid, ==U, >U
    110, 120, 130, 140, 150,                  # right: <L, ==L, mid, ==U, >U
    100, 100, 100, 125, 130, 140, 145, 100, 120, # interval cases
    -Inf, NA_real_                            # uninformative, missing
  )
  hi <- c(
    110, 120, 130, 140, 150,
    110, 120, 130, 140, 150,
    Inf, Inf, Inf, Inf, Inf,
    115, 120, 130, 135, 150, 150, 160, 160, 140,
    Inf, NA_real_
  )
  y_c <- cens_y(lo, hi)
  pw <- cppo_parse_response(y_c, window = c(120, 140))

  exp_type <- c(
    1L, 0L, 0L, 0L, 2L,
    1L, 1L, 1L, 1L, 4L,
    4L, 2L, 2L, 2L, 2L,
    1L, 1L, 1L, 3L, 2L, 2L, 2L, 4L, 3L,
    4L, NA_integer_
  )
  exp_a <- c(
    -Inf, 120, 130, 140, 140,
    -Inf, -Inf, -Inf, -Inf, -Inf,
    -Inf, 120, 130, 140, 140,
    -Inf, -Inf, -Inf, 125, 130, 140, 140, -Inf, 120,
    -Inf, NA_real_
  )
  exp_b <- c(
    120, 120, 130, 140, Inf,
    120, 120, 130, 140, Inf,
    Inf, Inf, Inf, Inf, Inf,
    120, 120, 130, 135, Inf, Inf, Inf, Inf, 140,
    Inf, NA_real_
  )

  expect_equal(pw$obs_type, exp_type)
  expect_equal(pw$a, exp_a)
  expect_equal(pw$b, exp_b)

  # Mock rms::Ocens
  oc <- structure(cbind(c(110, -Inf, 140), c(110, 100, Inf)), class = "Ocens")
  poc <- cppo_parse_response(oc)
  expect_equal(poc$obs_type, c(0L, 1L, 2L))
  expect_equal(poc$a, c(110, -Inf, 140))
  expect_equal(poc$b, c(110, 100, Inf))

  # survival::Surv types: right, left, interval, interval2
  if (requireNamespace("survival", quietly = TRUE)) {
    sr <- survival::Surv(c(10, 20), c(1, 0), type = "right")
    pr <- cppo_parse_response(sr)
    expect_equal(pr$obs_type, c(0L, 2L))
    expect_equal(pr$a, c(10, 20))
    expect_equal(pr$b, c(10, Inf))

    sl <- survival::Surv(c(10, 20), c(1, 0), type = "left")
    pl <- cppo_parse_response(sl)
    expect_equal(pl$obs_type, c(0L, 1L))
    expect_equal(pl$a, c(10, -Inf))
    expect_equal(pl$b, c(10, 20))

    si <- survival::Surv(c(10, 20, 30, 40), c(10, NA, NA, 50), c(1, 0, 2, 3), type = "interval")
    pi <- cppo_parse_response(si)
    expect_equal(pi$obs_type, c(0L, 2L, 1L, 3L))
    expect_equal(pi$a, c(10, 20, -Inf, 40))
    expect_equal(pi$b, c(10, Inf, 30, 50))

    si2 <- survival::Surv(c(10, 20, NA, 40), c(10, NA, 30, 50), type = "interval2")
    pi2 <- cppo_parse_response(si2)
    expect_equal(pi2$obs_type, c(0L, 2L, 1L, 3L))
    expect_equal(pi2$a, c(10, 20, -Inf, 40))
    expect_equal(pi2$b, c(10, Inf, 30, 50))
  }
})

test_that("cppo_nonpo_penalty and cppo_nonpo_smooth_penalties satisfy scale, rank, and commutation invariants", {
  p1 <- cppo_nonpo_penalty(J = 8L, penalty_ratio = 1.0, n_cols = 1L)
  expect_equal(dim(p1$S), c(8L, 8L))
  expect_equal(p1$rank, 8L)
  expect_equal(mean(diag(p1$S)), 1.0, tolerance = 1e-14)
  expect_equal(sum(diag(p1$S)), 8.0, tolerance = 1e-13)
  expect_true(all(eigen(p1$S, symmetric = TRUE, only.values = TRUE)$values > 0))

  # Scale invariance across penalty_ratio
  p_r5 <- cppo_nonpo_penalty(J = 8L, penalty_ratio = 5.0, n_cols = 1L)
  expect_equal(mean(diag(p_r5$S)), 1.0, tolerance = 1e-14)

  # penalty_ratio = 0 -> identity
  p_r0 <- cppo_nonpo_penalty(J = 5L, penalty_ratio = 0.0, n_cols = 1L)
  expect_equal(p_r0$S, diag(5L), tolerance = 1e-14)

  # Multi-column Kronecker expansion
  p3 <- cppo_nonpo_penalty(J = 6L, penalty_ratio = 1.5, n_cols = 3L)
  expect_equal(dim(p3$S), c(18L, 18L))
  expect_equal(p3$rank, 18L)
  expect_equal(mean(diag(p3$S)), 1.0, tolerance = 1e-14)
  expect_equal(p3$S[1:6, 7:12], matrix(0.0, 6L, 6L))

  # 2D tensor-product non-PO penalties
  set.seed(7)
  x0 <- runif(100, 0, 10)
  sx <- cppo_make_smooth_1d(x0, k = 6L)
  p2d <- cppo_nonpo_smooth_penalties(J = 7L, S_x = sx$S, penalty_ratio = 1.0)
  K <- sx$ncol
  J <- 7L
  expect_equal(p2d$dim, K * J)
  expect_equal(dim(p2d$S_list$S_y), c(K * J, K * J))
  expect_equal(dim(p2d$S_list$S_x), c(K * J, K * J))
  expect_equal(unname(p2d$ranks), c(K * J, sx$rank_S * J))

  # Exact commutation of S_y and S_x
  comm <- p2d$S_list$S_y %*% p2d$S_list$S_x - p2d$S_list$S_x %*% p2d$S_list$S_y
  expect_lt(max(abs(comm)), 1e-13)

  # Exact Kronecker spectrum check
  ev_y <- eigen(cppo_nonpo_penalty(J, 1.0, 1L)$S, symmetric = TRUE, only.values = TRUE)$values
  ev_x <- eigen(sx$S, symmetric = TRUE, only.values = TRUE)$values
  lam_y <- 2.3
  lam_x <- 0.7
  ev_comb <- sort(eigen(lam_y * p2d$S_list$S_y + lam_x * p2d$S_list$S_x,
                        symmetric = TRUE, only.values = TRUE)$values)
  ev_kron <- sort(as.numeric(outer(lam_x * ev_x, lam_y * ev_y, "+")))
  expect_lt(max(abs(ev_comb - ev_kron)), 1e-12)
})
