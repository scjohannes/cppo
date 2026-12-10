# Simulated trial used throughout the documentation. See ?diabetes_trial.
#
# The trial is fictional. Each outcome is built to raise one analysis problem:
#   hba1c    roughly constant odds ratio across cutoffs (about 1.8)
#   glucose  drug only acts on high values, so the odds ratio grows with the cutoff
#   uacr     strongly skewed, reported as text with detection limits
#   rescue   intercurrent event that depends on arm and baseline HbA1c
#   hypo     adverse event that becomes more likely the lower HbA1c is

draw_patients <- function(n_sites, per_site) {
  site <- rep(seq_len(n_sites), each = per_site)
  # 1:1 randomisation within site (sites alternate who gets the odd patient)
  arm <- unlist(lapply(seq_len(n_sites), function(i) {
    arms <- if (i %% 2) c("control", "drug") else c("drug", "control")
    sample(rep(arms, length.out = per_site))
  }))
  n <- length(site)
  data.frame(
    site = factor(sprintf("S%02d", site)),
    arm = factor(arm, levels = c("control", "drug")),
    age = round(pmin(pmax(rnorm(n, 59, 10), 30), 84)),
    baseline = round(pmin(7 + rgamma(n, shape = 2.2, scale = 0.55), 12), 2)
  )
}

# Younger patients are harder to control; the effect levels off around 60
age_effect <- function(age) 1.1 * plogis((age - 52) / 4) - 0.75

draw_outcomes <- function(d, site_effect) {
  n <- nrow(d)
  drug <- as.numeric(d$arm == "drug")
  u <- site_effect[as.integer(d$site)]
  b <- d$baseline - 8.2

  # HbA1c: log odds of being below any cutoff shift by 0.75 on drug
  lp <- 0.75 * drug - 0.95 * b + age_effect(d$age) + u
  hba1c <- 5 + exp(log(2.65) + 0.19 * (rlogis(n) - lp))
  rescue <- rbinom(n, 1, plogis(-1.9 - 0.9 * drug + 0.8 * b))
  hba1c <- ifelse(rescue == 1, 5 + 0.85 * (hba1c - 5), hba1c)
  hypo <- rbinom(n, 1, plogis(-2.5 + 0.8 * drug - 1.5 * (hba1c - 7)))

  # Fasting glucose: values below 6.2 are untouched, higher ones are pulled down
  # (logistic errors, truncated so that nobody gets an impossible reading)
  e <- qlogis(runif(n, 0.01, 0.99))
  glucose <- 3.9 + exp(log(4.3) + 0.23 * (e + 0.7 * b - 0.6 * u))
  glucose <- ifelse(drug == 1 & glucose > 6.2, 6.2 + 0.62 * (glucose - 6.2), glucose)

  # Urine albumin-to-creatinine ratio, reported only between 5 and 300 mg/g
  ratio <- exp(log(24) - 0.30 * drug + 0.25 * b + 0.65 * rlogis(n))
  uacr <- ifelse(ratio < 5, "<5", ifelse(ratio > 300, ">300", sprintf("%.1f", ratio)))

  d$hba1c <- round(hba1c, 2)
  d$glucose <- round(glucose, 2)
  d$uacr <- uacr
  d$rescue <- rescue
  d$hypo <- hypo
  d
}

simulate_trial <- function(n_sites = 20, per_site = 25, site_sd = 0.35) {
  d <- draw_patients(n_sites, per_site)
  draw_outcomes(d, rnorm(n_sites, sd = site_sd))
}

# Seed picked so that the estimates land near the true values given in
# ?diabetes_trial: a typical trial, not an unusually flattering one.
set.seed(14)
diabetes_trial <- simulate_trial()

dir.create("data", showWarnings = FALSE)
save(diabetes_trial, file = "data/diabetes_trial.rda", compress = "xz", version = 3)
