# Odds ratio curves estimated in the simulation study, for vignette("simulation-study").
#
# For the trials of data-raw/simulation-study.R (same scenarios and seeds), estimates the
# odds ratio of drug vs control at a grid of cutoffs with each method:
#   glm         a separate logistic regression at each cutoff
#   po, ...     the cppo models of the main study, from predictions for two patients
#               who differ only in arm
# Writes vignettes/simulation-curves.rds with, for every scenario, sample size and method,
# the average log odds ratio over all trials and the curves of the first `keep` trials.
#
# Run from the package root with cppo installed:
#   Rscript data-raw/simulation-curves.R [replicates] [cores]

args <- commandArgs(trailingOnly = TRUE)
B <- if (length(args) >= 1) as.integer(args[1]) else 1000L
cores <- if (length(args) >= 2) as.integer(args[2]) else max(1L, parallel::detectCores() - 2L)
keep <- 40L

# data-generating model, cutoff, window and fit_cppo() from the main study
main_exprs <- parse("data-raw/simulation-study.R")
wanted <- c("cutoff", "win", "gen_trial", "potential", "fit_cppo")
for (e in main_exprs) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
      as.character(e[[2]]) %in% wanted) {
    eval(e)
  }
}

grid_cut <- seq(5.5, 10, by = 0.25)

curve_glm <- function(d) {
  vapply(grid_cut, function(k) {
    d$below <- d$y <= k
    tab <- table(d$arm, d$below)
    if (ncol(tab) < 2 || min(tab) < 3) return(NA_real_)
    m <- suppressWarnings(glm(below ~ arm + x, family = binomial, data = d))
    b <- coef(m)[["armdrug"]]
    if (!m$converged || abs(b) > 6) NA_real_ else b
  }, numeric(1))
}

curve_cppo <- function(fit) {
  two <- data.frame(arm = factor(c("control", "drug"), c("control", "drug")), x = 0)
  p <- suppressWarnings(predict(fit, newdata = two, cutoff = grid_cut))
  lo <- qlogis(p)
  out <- lo[2, ] - lo[1, ]
  out[!is.finite(out)] <- NA_real_
  as.vector(out)
}

one_curves <- function(seed, n, scenario) {
  set.seed(seed)
  d <- gen_trial(n, scenario)
  fits <- list(
    po = fit_cppo(y ~ arm + x, data = d, cutoff = cutoff),
    po_window = fit_cppo(y ~ arm + x, data = d, cutoff = cutoff, window = win),
    npo_reml = fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cutoff),
    npo_fixed = fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cutoff, non_po_sp = 2),
    npo_window = fit_cppo(y ~ arm + x, non_po = ~arm, data = d, cutoff = cutoff, window = win)
  )
  rbind(glm = curve_glm(d), t(vapply(fits, curve_cppo, numeric(length(grid_cut)))))
}

cl <- parallel::makePSOCKcluster(cores)
invisible(parallel::clusterCall(cl, function(p) {
  .libPaths(p)
  suppressMessages(library(cppo))
  NULL
}, .libPaths()))
parallel::clusterExport(cl, c("cutoff", "win", "gen_trial", "potential", "fit_cppo", "grid_cut",
  "curve_glm", "curve_cppo", "one_curves"))

# same order and seeds as the main study
grid <- expand.grid(
  scenario = c("po", "increasing", "tail", "null_spread"),
  n = c(200L, 500L),
  stringsAsFactors = FALSE
)
grid <- rbind(grid, data.frame(scenario = rep(c("fading", "sharp_null"), each = 2), n = c(200L, 500L)))

t0 <- Sys.time()
cells <- lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  reps <- parallel::parLapplyLB(cl, i * 1e5 + seq_len(B), one_curves, n = g$n, scenario = g$scenario,
    chunk.size = 5)
  arr <- simplify2array(reps) # method x cutoff x trial
  message(format(Sys.time() - t0), "  curves ", i, "/", nrow(grid))
  list(
    scenario = g$scenario, n = g$n,
    mean = apply(arr, c(1, 2), mean, na.rm = TRUE),
    available = apply(arr, c(1, 2), function(v) mean(is.finite(v))),
    trials = round(arr[, , seq_len(min(keep, B)), drop = FALSE], 3)
  )
})
parallel::stopCluster(cl)

saveRDS(list(cutoffs = grid_cut, B = B, keep = keep, cells = cells), "vignettes/simulation-curves.rds",
  version = 3)
