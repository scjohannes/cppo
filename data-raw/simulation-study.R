# Simulation study behind vignette("simulation-study").
#
# Writes vignettes/simulation-results.rds, a list of summary tables:
#   $main              bias, precision, mean squared error, coverage and rejection rates,
#                      six scenarios (logistic errors, varying odds ratios)
#   $distribution      homoscedastic Gaussian vs. right-skewed (log-normal) outcomes
#   $efficiency        empirical vs. theoretical efficiency gain, by cutoff position
#   $composite         composite endpoints with rescue medication / hypoglycaemia
#   $composite_augbin  augmented binary (Wason & Seaman 2013) on the composite scenarios
#
# Run from the package root with cppo installed:
#   Rscript data-raw/simulation-study.R [replicates] [cores] [--extend]
# The two scenarios without an effect at the cutoff use five times as many replicates,
# because their rejection rate is the type I error rate.
# With 2000 replicates a full run takes about 2 hours on 18 cores.
# Passing --extend reuses the existing glm/cppo rows from vignettes/simulation-results.rds
# (which are bit-for-bit identical on the same seeds), computes augmented binary on the
# exact same simulated trials, and runs the $distribution study from scratch.

args <- commandArgs(trailingOnly = TRUE)
extend_mode <- "--extend" %in% args
pos_args <- args[!startsWith(args, "--")]
B <- if (length(pos_args) >= 1) as.integer(pos_args[1]) else 2000L
cores <- if (length(pos_args) >= 2) as.integer(pos_args[2]) else max(1L, parallel::detectCores() - 4L)
extra_lib <- Sys.getenv("CPPO_SIM_LIB")
if (nzchar(extra_lib)) .libPaths(c(extra_lib, .libPaths()))

cutoff <- 7
win <- c(6.5, 8) # keeps roughly the middle half of the control arm

# ---- Data-generating models ------------------------------------------------
# Control outcome: logistic errors, one prognostic covariate. Proportional odds
# holds exactly in scenario "po"; the others transform the drug arm only.

gen_trial <- function(n, scenario) {
  x <- rnorm(n)
  drug <- sample(rep(0:1, length.out = n))
  y <- potential(x, rlogis(n), drug, scenario)
  data.frame(x = x, arm = factor(drug, 0:1, c("control", "drug")), y = y)
}

potential <- function(x, e, drug, scenario) {
  drug <- rep_len(drug, length(x))
  y0 <- 7.6 + 0.55 * (e + 0.9 * x)
  y1 <- switch(scenario,
    # constant odds ratio of exp(0.7)
    po = y0 - 0.55 * 0.7,
    # nothing below 6.2, stronger and stronger pull-down above it
    increasing = ifelse(y0 > 6.2, 6.2 + 0.72 * (y0 - 6.2), y0),
    # constant odds ratio up to 8.2, but severe patients above that get worse
    tail = {
      s <- y0 - 0.55 * 0.7
      ifelse(s > 8.2, 8.2 + 2.5 * (s - 8.2), s)
    },
    # spread shrinks around the cutoff: P(Y <= 7) is identical in both arms
    null_spread = cutoff + 0.65 * (y0 - cutoff),
    # sharp null: no effect on anyone
    sharp_null = y0,
    # odds ratio of exp(0.7) up to the cutoff, fading to 1 between 7 and 8.5
    fading = {
      a <- 0.55 * 0.7
      ifelse(y0 <= 7 + a, y0 - a, ifelse(y0 < 8.5, (y0 - a * 8.5 / 1.5) / (1 - a / 1.5), y0))
    }
  )
  ifelse(drug == 1, y1, y0)
}

true_rd <- function(scenario, N = 4e6) {
  set.seed(99)
  x <- rnorm(N)
  e <- rlogis(N)
  mean(potential(x, e, 1, scenario) <= cutoff) -
    mean(potential(x, e, 0, scenario) <= cutoff)
}

# Outcome-shape scenarios: homoscedastic Gaussian shift vs. its monotone
# log-normal transformation (same ~30% control rate and +13.3 pp true RD).
gen_dist_trial <- function(n, scenario) {
  x <- rnorm(n)
  drug <- sample(rep(0:1, length.out = n))
  yg <- 7.6 + 0.5 * x - 0.4 * drug + rnorm(n)
  y <- if (scenario == "gaussian") yg else exp(yg - 7)
  data.frame(x = x, arm = factor(drug, 0:1, c("control", "drug")), y = y)
}

dist_cutoff <- function(scenario) {
  if (scenario == "gaussian") 7 else 1
}

true_dist_rd <- function(N = 4e6) {
  set.seed(97)
  x <- rnorm(N)
  e <- rnorm(N)
  y0 <- 7.6 + 0.5 * x + e
  y1 <- y0 - 0.4
  mean(y1 <= 7) - mean(y0 <= 7)
}

# ---- Augmented Binary method (Wason & Seaman 2013) -------------------------
# Parametric normal linear model for the continuous outcome with delta-method
# standard errors over the joint parameter vector (gamma, log sigma), where
# Var(gamma) = sigma^2 (X'X)^-1 and Var(log sigma) = 1 / (2 (n - p)) are
# independent under normality. For composite endpoints, pairs a logistic
# regression for the failure indicator with the normal linear model (either
# conditioning on non-failures or integrating over Y via Gauss-Legendre
# quadrature when the event depends on Y).

gl_rule <- function(n = 48L) {
  i <- seq_len(n - 1L)
  b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1L)] <- b
  J[cbind(i + 1L, i)] <- b
  eg <- eigen(J, symmetric = TRUE)
  ord <- order(eg$values)
  list(x = eg$values[ord], w = 2 * eg$vectors[1L, ord]^2)
}

GL48 <- gl_rule(48L)

augbin_rd <- function(formula, data, cutoff, method = "augbin",
                      arm_var = "arm", levels = c("control", "drug")) {
  fit <- lm(formula, data = data)
  gamma <- coef(fit)
  X <- model.matrix(fit)
  n <- nrow(X)
  p <- ncol(X)
  df_res <- n - p
  sigma <- sqrt(sum(residuals(fit)^2) / df_res)
  V_gamma <- sigma^2 * chol2inv(fit$qr$qr[seq_len(p), seq_len(p), drop = FALSE])
  V_eta <- 1 / (2 * df_res)

  tt <- delete.response(terms(fit))
  d0 <- d1 <- data
  d0[[arm_var]] <- factor(levels[1L], levels = levels)
  d1[[arm_var]] <- factor(levels[2L], levels = levels)
  X0 <- model.matrix(tt, d0)
  X1 <- model.matrix(tt, d1)

  z0 <- as.vector((cutoff - X0 %*% gamma) / sigma)
  z1 <- as.vector((cutoff - X1 %*% gamma) / sigma)

  est <- mean(pnorm(z1) - pnorm(z0))

  d0_phi <- dnorm(z0)
  d1_phi <- dnorm(z1)
  g_gamma <- colMeans((-d1_phi / sigma) * X1 + (d0_phi / sigma) * X0)
  g_eta <- mean(-d1_phi * z1 + d0_phi * z0)

  var_est <- as.numeric(crossprod(g_gamma, V_gamma %*% g_gamma)) + g_eta^2 * V_eta
  data.frame(method = method, est = est, se = sqrt(var_est), warned = FALSE)
}

augbin_comp_ltfu <- function(ice_formula, cont_formula, data, ice_var, cutoff,
                             method = "augbin", arm_var = "arm",
                             levels = c("control", "drug")) {
  g_fit <- glm(ice_formula, family = binomial, data = data)
  c_data <- data[data[[ice_var]] == 0, , drop = FALSE]
  c_fit <- lm(cont_formula, data = c_data)

  alpha <- coef(g_fit)
  V_alpha <- vcov(g_fit)
  gamma <- coef(c_fit)
  X_c <- model.matrix(c_fit)
  n_c <- nrow(X_c)
  p_c <- ncol(X_c)
  df_c <- n_c - p_c
  sigma <- sqrt(sum(residuals(c_fit)^2) / df_c)
  V_gamma <- sigma^2 * chol2inv(c_fit$qr$qr[seq_len(p_c), seq_len(p_c), drop = FALSE])
  V_eta <- 1 / (2 * df_c)

  d0 <- d1 <- data
  d0[[arm_var]] <- factor(levels[1L], levels = levels)
  d1[[arm_var]] <- factor(levels[2L], levels = levels)

  W0 <- model.matrix(delete.response(terms(g_fit)), d0)
  W1 <- model.matrix(delete.response(terms(g_fit)), d1)
  X0 <- model.matrix(delete.response(terms(c_fit)), d0)
  X1 <- model.matrix(delete.response(terms(c_fit)), d1)

  q0 <- plogis(-as.vector(W0 %*% alpha))
  q1 <- plogis(-as.vector(W1 %*% alpha))
  z0 <- as.vector((cutoff - X0 %*% gamma) / sigma)
  z1 <- as.vector((cutoff - X1 %*% gamma) / sigma)
  p0 <- pnorm(z0)
  p1 <- pnorm(z1)

  est <- mean(q1 * p1 - q0 * p0)

  g_alpha <- colMeans((-q1 * (1 - q1) * p1) * W1 + (q0 * (1 - q0) * p0) * W0)
  d0_phi <- dnorm(z0)
  d1_phi <- dnorm(z1)
  g_gamma <- colMeans((-q1 * d1_phi / sigma) * X1 + (q0 * d0_phi / sigma) * X0)
  g_eta <- mean(-q1 * d1_phi * z1 + q0 * d0_phi * z0)

  var_est <- as.numeric(crossprod(g_alpha, V_alpha %*% g_alpha)) +
    as.numeric(crossprod(g_gamma, V_gamma %*% g_gamma)) +
    g_eta^2 * V_eta
  data.frame(method = method, est = est, se = sqrt(var_est), warned = FALSE)
}

augbin_comp_dep <- function(ice_formula, cont_formula, data, y_var, cutoff,
                            method = "augbin", arm_var = "arm",
                            levels = c("control", "drug"), gl = GL48) {
  g_fit <- glm(ice_formula, family = binomial, data = data)
  c_fit <- lm(cont_formula, data = data)

  alpha <- coef(g_fit)
  V_alpha <- vcov(g_fit)
  gamma <- coef(c_fit)
  X_c <- model.matrix(c_fit)
  n_c <- nrow(X_c)
  p_c <- ncol(X_c)
  df_c <- n_c - p_c
  sigma <- sqrt(sum(residuals(c_fit)^2) / df_c)
  V_gamma <- sigma^2 * chol2inv(c_fit$qr$qr[seq_len(p_c), seq_len(p_c), drop = FALSE])
  V_eta <- 1 / (2 * df_c)

  y_idx <- which(names(alpha) == y_var)
  alpha_y <- alpha[y_idx]

  d0 <- d1 <- data
  d0[[arm_var]] <- factor(levels[1L], levels = levels)
  d1[[arm_var]] <- factor(levels[2L], levels = levels)
  d0[[y_var]] <- 0
  d1[[y_var]] <- 0

  W0_base <- model.matrix(delete.response(terms(g_fit)), d0)
  W1_base <- model.matrix(delete.response(terms(g_fit)), d1)
  X0 <- model.matrix(delete.response(terms(c_fit)), d0)
  X1 <- model.matrix(delete.response(terms(c_fit)), d1)

  eval_arm <- function(W_base, X) {
    mu <- as.vector(X %*% gamma)
    lp_base <- as.vector(W_base %*% alpha)
    z <- (cutoff - mu) / sigma
    lo <- pmin(-10, z - 10)
    hi <- z
    half <- (hi - lo) / 2
    mid <- (hi + lo) / 2
    u <- outer(mid, rep(1, length(gl$x))) + outer(half, gl$x)
    wt <- outer(half, gl$w) * dnorm(u)
    y_mat <- mu + sigma * u
    q_mat <- plogis(-(lp_base + alpha_y * y_mat))

    prob <- rowSums(wt * q_mat)
    dq <- -q_mat * (1 - q_mat) * wt
    sum_dq <- rowSums(dq)
    sum_dq_y <- rowSums(dq * y_mat)
    g_alpha_mat <- W_base * sum_dq
    g_alpha_mat[, y_idx] <- sum_dq_y

    d_mu <- rowSums(wt * q_mat * (u / sigma))
    g_gamma_mat <- X * d_mu
    g_eta_vec <- rowSums(wt * q_mat * (u^2 - 1))

    list(
      prob = mean(prob),
      g_alpha = colMeans(g_alpha_mat),
      g_gamma = colMeans(g_gamma_mat),
      g_eta = mean(g_eta_vec)
    )
  }

  r1 <- eval_arm(W1_base, X1)
  r0 <- eval_arm(W0_base, X0)

  est <- r1$prob - r0$prob
  g_alpha <- r1$g_alpha - r0$g_alpha
  g_gamma <- r1$g_gamma - r0$g_gamma
  g_eta <- r1$g_eta - r0$g_eta

  var_est <- as.numeric(crossprod(g_alpha, V_alpha %*% g_alpha)) +
    as.numeric(crossprod(g_gamma, V_gamma %*% g_gamma)) +
    g_eta^2 * V_eta
  data.frame(method = method, est = est, se = sqrt(var_est), warned = FALSE)
}

# ---- One replicate of the main study ---------------------------------------

# Fit as the documentation advises: default df = 8, and if cppo() reports that it
# did not converge, refit with a smaller basis. `warned` records the first attempt.
fit_cppo <- function(...) {
  for (df in c(8L, 6L, 5L, 4L)) {
    f <- withCallingHandlers(
      cppo(..., df = df),
      warning = function(w) {
        if (grepl("converge", conditionMessage(w))) invokeRestart("muffleWarning")
      }
    )
    if (f$converged) break
  }
  f$warned <- df != 8L
  f
}

was_warned <- function(m) {
  if (inherits(m, "two_part_responder")) m <- m$cont_fit
  isTRUE(m$warned)
}

rd_row <- function(method, m) {
  a <- marginaleffects::avg_comparisons(m, variables = "arm")
  data.frame(method = method, est = a$estimate, se = a$std.error, warned = was_warned(m))
}

one_main <- function(seed, n, scenario) {
  set.seed(seed)
  d <- gen_trial(n, scenario)
  d$resp <- as.integer(d$y <= cutoff)
  rbind(
    rd_row("glm", glm(resp ~ arm + x, family = binomial, data = d)),
    augbin_rd(y ~ arm + x, data = d, cutoff = cutoff),
    rd_row("po", fit_cppo(y ~ arm + x, data = d, cutoff = cutoff)),
    rd_row("po_window", fit_cppo(y ~ arm + x, data = d, cutoff = cutoff, window = win)),
    rd_row("npo_reml", fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cutoff)),
    rd_row("npo_fixed", fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cutoff, non_po_sp = 2)),
    rd_row("npo_window", fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cutoff, window = win))
  )
}

one_main_augbin <- function(seed, n, scenario) {
  set.seed(seed)
  d <- gen_trial(n, scenario)
  augbin_rd(y ~ arm + x, data = d, cutoff = cutoff)
}

one_dist <- function(seed, n, scenario) {
  set.seed(seed)
  d <- gen_dist_trial(n, scenario)
  cut <- dist_cutoff(scenario)
  d$resp <- as.integer(d$y <= cut)
  rbind(
    rd_row("glm", glm(resp ~ arm + x, family = binomial, data = d)),
    augbin_rd(y ~ arm + x, data = d, cutoff = cut),
    rd_row("po", fit_cppo(y ~ arm + x, data = d, cutoff = cut)),
    rd_row("npo_reml", fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cut)),
    rd_row("npo_fixed", fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cut, non_po_sp = 2))
  )
}

# ---- Efficiency as a function of where the cutoff sits ----------------------
# No covariates, small effect, proportional odds true. Theory (Whitehead 1993):
# information on the log odds ratio is proportional to 1 - sum(p_k^3).

one_eff <- function(seed, n, p) {
  set.seed(seed)
  drug <- rep(0:1, length.out = n)
  y <- rlogis(n) - 0.2 * drug
  # place cutoff and window at quantiles of the (approximate) pooled distribution
  q <- function(u) qlogis(u, location = -0.1)
  d <- data.frame(y = y, arm = factor(drug, 0:1, c("control", "drug")))
  d$resp <- as.integer(d$y <= q(p))
  lo <- max(p - 0.25, 0.02)
  hi <- min(p + 0.25, 0.98)
  g <- glm(resp ~ arm, family = binomial, data = d)
  full <- fit_cppo(y ~ arm, data = d, cutoff = q(p))
  wind <- fit_cppo(y ~ arm, data = d, cutoff = q(p), window = c(q(lo), q(hi)))
  ab <- augbin_rd(y ~ arm, data = d, cutoff = q(p))$est
  rd <- function(m, ...) diff(predict(m, newdata = data.frame(arm = factor(c("control", "drug"))), ...))
  data.frame(
    p = p, lo = lo, hi = hi,
    glm = rd(g, type = "response"), full = rd(full), window = rd(wind), augbin = ab
  )
}

one_eff_augbin <- function(seed, n, p) {
  set.seed(seed)
  drug <- rep(0:1, length.out = n)
  y <- rlogis(n) - 0.2 * drug
  q <- function(u) qlogis(u, location = -0.1)
  d <- data.frame(y = y, arm = factor(drug, 0:1, c("control", "drug")))
  d$resp <- as.integer(d$y <= q(p))
  g <- glm(resp ~ arm, family = binomial, data = d)
  ab <- augbin_rd(y ~ arm, data = d, cutoff = q(p))$est
  rd <- function(m, ...) diff(predict(m, newdata = data.frame(arm = factor(c("control", "drug"))), ...))
  data.frame(glm = rd(g, type = "response"), augbin = ab)
}

# ---- Composite endpoints ----------------------------------------------------
# rescue: depends on arm and x; outcome after rescue is not used.
# hypo:   depends on the outcome itself (low values) and arm.

one_comp <- function(seed, n) {
  set.seed(seed)
  d <- gen_trial(n, "po")
  drug <- as.numeric(d$arm == "drug")
  d$rescue <- rbinom(n, 1, plogis(-1.6 - 0.9 * drug + 0.6 * d$x))
  d$hypo <- rbinom(n, 1, plogis(-2.2 + 0.8 * drug - 1.5 * (d$y - 7)))
  d$ok_r <- as.integer(d$y <= cutoff & d$rescue == 0)
  d$ok_h <- as.integer(d$y <= cutoff & d$hypo == 0)

  g_r <- glm(rescue ~ arm + x, family = binomial, data = d)
  c_r <- fit_cppo(y ~ arm + x, data = d[d$rescue == 0, ], cutoff = cutoff)
  tp_r <- two_part_responder(g_r, c_r)

  g_h <- glm(hypo ~ arm + x + y, family = binomial, data = d)
  c_h <- fit_cppo(y ~ arm + x, data = d, cutoff = cutoff)
  tp_h <- two_part_responder(g_h, c_h, type = "dependent_ae", y_var = "y")
  c_h0 <- fit_cppo(y ~ arm + x, data = d[d$hypo == 0, ], cutoff = cutoff)
  g_h0 <- glm(hypo ~ arm + x, family = binomial, data = d)

  rbind(
    cbind(event = "rescue", rbind(
      rd_row("glm", glm(ok_r ~ arm + x, family = binomial, data = d)),
      augbin_comp_ltfu(rescue ~ arm + x, y ~ arm + x, d, "rescue", cutoff),
      rd_row("two_part", tp_r),
      rd_row("drop_events", c_r)
    )),
    cbind(event = "hypo", rbind(
      rd_row("glm", glm(ok_h ~ arm + x, family = binomial, data = d)),
      augbin_comp_dep(hypo ~ arm + x + y, y ~ arm + x, d, "y", cutoff),
      rd_row("two_part", tp_h),
      rd_row("two_part_ltfu", two_part_responder(g_h0, c_h0)),
      # wrong on purpose, hence the warning
      rd_row("multiply_rates", suppressWarnings(two_part_responder(g_h0, c_h))),
      rd_row("drop_events", c_h0)
    ))
  )
}

one_comp_augbin <- function(seed, n) {
  set.seed(seed)
  d <- gen_trial(n, "po")
  drug <- as.numeric(d$arm == "drug")
  d$rescue <- rbinom(n, 1, plogis(-1.6 - 0.9 * drug + 0.6 * d$x))
  d$hypo <- rbinom(n, 1, plogis(-2.2 + 0.8 * drug - 1.5 * (d$y - 7)))
  rbind(
    cbind(event = "rescue", augbin_comp_ltfu(rescue ~ arm + x, y ~ arm + x, d, "rescue", cutoff)),
    cbind(event = "hypo", augbin_comp_dep(hypo ~ arm + x + y, y ~ arm + x, d, "y", cutoff))
  )
}

true_comp <- function(N = 4e6) {
  set.seed(98)
  x <- rnorm(N)
  e <- rlogis(N)
  f <- function(drug) {
    y <- potential(x, e, drug, "po")
    c(
      rescue = mean((y <= cutoff) * plogis(-(-1.6 - 0.9 * drug + 0.6 * x))),
      hypo = mean((y <= cutoff) * plogis(-(-2.2 + 0.8 * drug - 1.5 * (y - 7))))
    )
  }
  f(1) - f(0)
}

# ---- Run --------------------------------------------------------------------

summarise_rd <- function(r, truth) {
  ok <- is.finite(r$est) & is.finite(r$se)
  r <- r[ok, ]
  data.frame(
    reps = nrow(r),
    truth = truth,
    bias = mean(r$est) - truth,
    emp_sd = sd(r$est),
    mean_se = sqrt(mean(r$se^2)),
    rmse = sqrt(mean((r$est - truth)^2)),
    coverage = mean(abs(r$est - truth) <= qnorm(0.975) * r$se),
    reject = mean(abs(r$est) > qnorm(0.975) * r$se),
    warned = mean(r$warned)
  )
}

existing <- if (extend_mode && file.exists("vignettes/simulation-results.rds")) {
  old <- readRDS("vignettes/simulation-results.rds")
  stopifnot(identical(old$B, B), identical(old$cutoff, cutoff), identical(old$window, win))
  old
} else {
  NULL
}

cl <- parallel::makePSOCKcluster(cores)
invisible(parallel::clusterCall(cl, function(p) {
  .libPaths(p)
  library(cppo)
  NULL
}, .libPaths()))
parallel::clusterExport(cl, ls(envir = globalenv()))
t0 <- Sys.time()

grid <- expand.grid(
  scenario = c("po", "increasing", "tail", "null_spread"),
  n = c(200L, 500L),
  stringsAsFactors = FALSE
)
# appended, so that the seeds of the first eight rows stay the same
grid <- rbind(grid, data.frame(scenario = rep(c("fading", "sharp_null"), each = 2), n = c(200L, 500L)))
reps_of <- ifelse(grid$scenario %in% c("null_spread", "sharp_null"), 5L * B, B)

if (!is.null(existing)) {
  old_main <- existing$main[existing$main$method != "augbin", , drop = FALSE]
  main <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i, ]
    base <- old_main[old_main$scenario == g$scenario & old_main$n == g$n, , drop = FALSE]
    tr <- base$truth[1L]
    reps <- do.call(rbind, parallel::parLapplyLB(
      cl, i * 1e5 + seq_len(reps_of[i]), one_main_augbin, n = g$n, scenario = g$scenario, chunk.size = 100
    ))
    ab <- cbind(g, method = "augbin", summarise_rd(reps, tr), row.names = NULL)
    ab$rel_eff <- base$emp_sd[base$method == "glm"]^2 / ab$emp_sd^2
    # Place augbin right after glm to match full-run row order
    res <- rbind(base[base$method == "glm", ], ab, base[base$method != "glm", ])
    rownames(res) <- NULL
    message(format(Sys.time() - t0), "  main (augbin) ", i, "/", nrow(grid))
    res
  }))
} else {
  main <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i, ]
    reps <- do.call(rbind, parallel::parLapplyLB(
      cl, i * 1e5 + seq_len(reps_of[i]), one_main, n = g$n, scenario = g$scenario, chunk.size = 10
    ))
    tr <- true_rd(g$scenario)
    res <- do.call(rbind, lapply(unique(reps$method), function(m) {
      cbind(g, method = m, summarise_rd(reps[reps$method == m, ], tr), row.names = NULL)
    }))
    res$rel_eff <- res$emp_sd[res$method == "glm"]^2 / res$emp_sd^2
    message(format(Sys.time() - t0), "  main ", i, "/", nrow(grid))
    res
  }))
}

# Outcome-shape study: Gaussian shift vs. right-skewed (log-normal) shift
dist_grid <- expand.grid(
  scenario = c("gaussian", "skewed"),
  n = c(200L, 500L),
  stringsAsFactors = FALSE
)
tr_dist <- true_dist_rd()
distribution <- do.call(rbind, lapply(seq_len(nrow(dist_grid)), function(i) {
  g <- dist_grid[i, ]
  reps <- do.call(rbind, parallel::parLapplyLB(
    cl, 11e6 + i * 1e5 + seq_len(B), one_dist, n = g$n, scenario = g$scenario, chunk.size = 10
  ))
  res <- do.call(rbind, lapply(unique(reps$method), function(m) {
    cbind(g, method = m, summarise_rd(reps[reps$method == m, ], tr_dist), row.names = NULL)
  }))
  res$rel_eff <- res$emp_sd[res$method == "glm"]^2 / res$emp_sd^2
  message(format(Sys.time() - t0), "  distribution ", i, "/", nrow(dist_grid))
  res
}))

ps <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 0.9)
if (!is.null(existing)) {
  eff <- existing$efficiency
  eff$emp_augbin <- vapply(seq_along(ps), function(i) {
    reps <- do.call(rbind, parallel::parLapplyLB(
      cl, 5e6 + i * 1e5 + seq_len(B), one_eff_augbin, n = 400L, p = ps[i], chunk.size = 100
    ))
    var(reps$glm) / var(reps$augbin)
  }, numeric(1))
  eff <- eff[, c("p", "lo", "hi", "emp_full", "emp_window", "emp_augbin", "theory_full", "theory_window")]
} else {
  eff <- do.call(rbind, lapply(seq_along(ps), function(i) {
    reps <- do.call(rbind, parallel::parLapplyLB(
      cl, 5e6 + i * 1e5 + seq_len(B), one_eff, n = 400L, p = ps[i], chunk.size = 25
    ))
    p <- ps[i]
    lo <- reps$lo[1]
    hi <- reps$hi[1]
    data.frame(
      p = p, lo = lo, hi = hi,
      emp_full = var(reps$glm) / var(reps$full),
      emp_window = var(reps$glm) / var(reps$window),
      emp_augbin = var(reps$glm) / var(reps$augbin),
      theory_full = 1 / (3 * p * (1 - p)),
      theory_window = (1 - lo^3 - (1 - hi)^3) / (3 * p * (1 - p))
    )
  }))
}
message(format(Sys.time() - t0), "  efficiency")

if (!is.null(existing)) {
  comp <- existing$composite[existing$composite$method != "augbin", , drop = FALSE]
  reps <- do.call(rbind, parallel::parLapplyLB(
    cl, 9e6 + seq_len(B), one_comp_augbin, n = 500L, chunk.size = 50
  ))
  comp_augbin <- do.call(rbind, lapply(split(reps, reps$event), function(r) {
    ev <- r$event[1L]
    glm_row <- comp[comp$event == ev & comp$method == "glm", , drop = FALSE]
    res <- cbind(event = ev, n = 500L, method = "augbin",
      summarise_rd(r, glm_row$truth), row.names = NULL)
    res$rel_eff <- glm_row$emp_sd^2 / res$emp_sd^2
    res
  }))
  rownames(comp_augbin) <- NULL
} else {
  reps <- do.call(rbind, parallel::parLapplyLB(
    cl, 9e6 + seq_len(B), one_comp, n = 500L, chunk.size = 10
  ))
  tr <- true_comp()
  comp_all <- do.call(rbind, lapply(split(reps, reps$event), function(r) {
    res <- do.call(rbind, lapply(unique(r$method), function(m) {
      cbind(event = r$event[1], n = 500L, method = m,
        summarise_rd(r[r$method == m, ], tr[[r$event[1]]]), row.names = NULL)
    }))
    res$rel_eff <- res$emp_sd[res$method == "glm"]^2 / res$emp_sd^2
    res
  }))
  rownames(comp_all) <- NULL
  comp <- comp_all[comp_all$method != "augbin", , drop = FALSE]
  comp_augbin <- comp_all[comp_all$method == "augbin", , drop = FALSE]
  rownames(comp) <- NULL
  rownames(comp_augbin) <- NULL
}
message(format(Sys.time() - t0), "  composite")
parallel::stopCluster(cl)

saveRDS(
  list(
    main = main,
    distribution = distribution,
    efficiency = eff,
    composite = comp,
    composite_augbin = comp_augbin,
    B = B,
    cutoff = cutoff,
    window = win,
    cppo = as.character(packageVersion("cppo"))
  ),
  "vignettes/simulation-results.rds",
  version = 3
)
