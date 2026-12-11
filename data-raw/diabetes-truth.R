# True values for the example data, used in vignette("varying-odds-ratios").
#
# Writes vignettes/diabetes-truth.rds. The quantities are computed from two million
# patients drawn from the model in data-raw/diabetes_trial.R:
#   $glucose_or   odds ratio of glucose at or below each cutoff, drug vs control,
#                 from a logistic regression adjusted for baseline (the quantity that
#                 a logistic regression in the trial estimates)
#   $glucose_cdf  share of patients at or below each glucose value, by arm
#
# Run from the package root: Rscript data-raw/diabetes-truth.R

# function definitions only; the rest of that script simulates and saves the trial
for (e in parse("data-raw/diabetes_trial.R")) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
      identical(e[[3]][[1]], as.name("function"))) {
    eval(e)
  }
}

set.seed(7)
pop <- simulate_trial(n_sites = 4000, per_site = 500)

cutoffs <- seq(5.8, 10.2, by = 0.1)
glucose_or <- data.frame(
  cutoff = cutoffs,
  or = vapply(cutoffs, function(k) {
    m <- glm(I(glucose <= k) ~ arm + baseline, family = binomial, data = pop)
    exp(coef(m)[["armdrug"]])
  }, numeric(1))
)

values <- seq(4.5, 15, by = 0.05)
glucose_cdf <- do.call(rbind, lapply(levels(pop$arm), function(a) {
  g <- sort(pop$glucose[pop$arm == a])
  data.frame(arm = a, glucose = values, share = findInterval(values, g) / length(g))
}))

saveRDS(list(glucose_or = glucose_or, glucose_cdf = glucose_cdf), "vignettes/diabetes-truth.rds", version = 3)
