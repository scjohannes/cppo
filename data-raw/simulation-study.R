# Simulation study behind vignette("simulation-study").
#
# Writes vignettes/simulation-results.rds, a list of three small summary tables:
#   $main        bias, precision, mean squared error, coverage and rejection rates,
#                six scenarios
#   $efficiency  empirical vs. theoretical efficiency gain, by cutoff position
#   $composite   composite endpoints with rescue medication / hypoglycaemia
#
# Run from the package root with cppo installed:
#   Rscript data-raw/simulation-study.R [replicates] [cores]
# The two scenarios without an effect at the cutoff use five times as many replicates,
# because their rejection rate is the type I error rate.
# With 2000 replicates this takes about 2 hours on 18 cores.

args <- commandArgs(trailingOnly = TRUE)
B <- if (length(args) >= 1) as.integer(args[1]) else 2000L
cores <- if (length(args) >= 2) as.integer(args[2]) else max(1L, parallel::detectCores() - 4L)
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
    rd_row("po", fit_cppo(y ~ arm + x, data = d, cutoff = cutoff)),
    rd_row("po_window", fit_cppo(y ~ arm + x, data = d, cutoff = cutoff, window = win)),
    rd_row("npo_reml", fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cutoff)),
    rd_row("npo_fixed", fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cutoff, non_po_sp = 2)),
    rd_row("npo_window", fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cutoff, window = win))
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
  rd <- function(m, ...) diff(predict(m, newdata = data.frame(arm = factor(c("control", "drug"))), ...))
  data.frame(
    p = p, lo = lo, hi = hi,
    glm = rd(g, type = "response"), full = rd(full), window = rd(wind)
  )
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

  out <- rbind(
    cbind(event = "rescue", rbind(
      rd_row("glm", glm(ok_r ~ arm + x, family = binomial, data = d)),
      rd_row("two_part", tp_r),
      rd_row("drop_events", c_r)
    )),
    cbind(event = "hypo", rbind(
      rd_row("glm", glm(ok_h ~ arm + x, family = binomial, data = d)),
      rd_row("two_part", tp_h),
      rd_row("two_part_ltfu", two_part_responder(g_h0, c_h0)),
      # wrong on purpose, hence the warning
      rd_row("multiply_rates", suppressWarnings(two_part_responder(g_h0, c_h))),
      rd_row("drop_events", c_h0)
    ))
  )
  out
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

ps <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 0.9)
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
    theory_full = 1 / (3 * p * (1 - p)),
    theory_window = (1 - lo^3 - (1 - hi)^3) / (3 * p * (1 - p))
  )
}))
message(format(Sys.time() - t0), "  efficiency")

reps <- do.call(rbind, parallel::parLapplyLB(
  cl, 9e6 + seq_len(B), one_comp, n = 500L, chunk.size = 10
))
tr <- true_comp()
comp <- do.call(rbind, lapply(split(reps, reps$event), function(r) {
  res <- do.call(rbind, lapply(unique(r$method), function(m) {
    cbind(event = r$event[1], n = 500L, method = m,
      summarise_rd(r[r$method == m, ], tr[[r$event[1]]]), row.names = NULL)
  }))
  res$rel_eff <- res$emp_sd[res$method == "glm"]^2 / res$emp_sd^2
  res
}))
rownames(comp) <- NULL
message(format(Sys.time() - t0), "  composite")
parallel::stopCluster(cl)

saveRDS(
  list(main = main, efficiency = eff, composite = comp, B = B,
    cutoff = cutoff, window = win, cppo = as.character(packageVersion("cppo"))),
  "vignettes/simulation-results.rds", version = 3
)
