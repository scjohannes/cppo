# Get started with cppo

`cppo` fits continuous partial proportional odds models for continuous
or censored clinical outcomes. Instead of dichotomizing a biomarker at a
threshold before fitting a model, you fit one cumulative-link model
directly to the continuous outcome and then read off the summaries that
clinicians and regulators care about:

- **responder probabilities** at any threshold, such as
  $`P(Y \le 130)`$;
- **treatment comparisons** (risk differences, risk ratios, odds ratios)
  with confidence intervals via `marginaleffects`;
- **continuous summaries** such as conditional means and quantiles; and
- **flexible extensions** including penalized non-proportional odds,
  smooth covariate effects, multi-way clustered standard errors, and
  Gaussian random intercepts.

This article walks through a realistic multi-center clinical trial
analysis from start to finish. At the end, a short list of questions
points to the articles that cover the mathematical details, censoring
windows, and intercurrent events.

## The data

Consider a randomized trial of a blood-pressure-lowering therapy across
12 clinical sites (`n = 360` patients). The outcome is Week-12 systolic
blood pressure (`y`, in mmHg), and a patient is classified as a clinical
responder when `y <= 130`. Baseline covariates include a standardized
severity score (`x0`), patient age (`age`), and enrolling site (`site`).

In the simulated trial below, treatment lowers average SBP and tightens
its spread slightly (a mild departure from proportional odds), older
patients have higher SBP with a nonlinear curve, and sites differ in
their baseline averages.

``` r

library(cppo)

set.seed(2026)
n <- 360
n_sites <- 12
site_eff <- rnorm(n_sites, mean = 0, sd = 2.8)

trial <- data.frame(
  site = factor(paste0("S", sprintf("%02d", sample(seq_len(n_sites), n, replace = TRUE)))),
  trt  = rbinom(n, 1, 0.5),
  x0   = rnorm(n),
  age  = runif(n, min = 35, max = 80)
)

age_s <- (trial$age - 55) / 15
mu_y  <- 135 - 5.5 * trial$trt + 5.0 * trial$x0 + 4.5 * plogis(2.2 * age_s) +
  site_eff[as.integer(trial$site)]
sd_y  <- ifelse(trial$trt == 1, 9.5, 12.5) + 2.0 * pmax(0, age_s)
trial$y <- mu_y + rnorm(n, mean = 0, sd = sd_y)

head(trial, 5)
#>   site trt          x0      age        y
#> 1  S02   1  0.76889336 70.20490 120.1791
#> 2  S02   0  2.11461189 70.62509 140.4201
#> 3  S05   0  0.04478098 41.24861 137.2049
#> 4  S12   0  0.94724107 75.95777 155.1432
#> 5  S08   0 -2.12450871 73.03472 129.4964
```

## Fit a proportional odds model

Start with
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md). Setting
`cutoff = 130` pins an interior spline knot at the clinical threshold,
centers the intercept there, and tells
[`predict()`](https://rdrr.io/r/stats/predict.html) to return responder
probabilities $`P(Y \le 130)`$ by default.

``` r

fit_po <- cppo(y ~ trt + x0, data = trial, cutoff = 130)
summary(fit_po)
#> Continuous Partial Proportional Odds (cppo) Model Summary
#> Formula: y ~ trt + x0
#> Cutoff:  130
#> 
#> Linear predictor coefficients (vcov = 'model'):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -0.95987    0.15354  -6.252 4.06e-10 ***
#> trt          1.05217    0.19021   5.532 3.17e-08 ***
#> x0          -0.74600    0.09883  -7.549 4.40e-14 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Obs: 360 | Basis J: 8 | EDF: 11.0000 | LogLik: -1418.9172 | Converged: TRUE
```

In `cppo`, higher values of the linear predictor correspond to a
**higher** cumulative probability $`F(y) = P(Y \le y)`$. Here the
positive `trt` coefficient means treated patients have higher odds of
achieving lower SBP.

Individual log-odds coefficients are rarely the final reporting target.
From the same fit, [`predict()`](https://rdrr.io/r/stats/predict.html)
computes conditional responder probabilities, expected SBP, and
conditional medians or quartiles without refitting:

``` r

profiles <- data.frame(trt = c(0, 1), x0 = c(0, 0))
cbind(
  profiles,
  p_resp_130 = round(predict(fit_po, newdata = profiles, type = "cdf", cutoff = 130), 3),
  mean_sbp   = round(predict(fit_po, newdata = profiles, type = "mean"), 1),
  median_sbp = round(predict(fit_po, newdata = profiles, type = "quantile", probs = 0.5), 1)
)
#>   trt x0 p_resp_130 mean_sbp median_sbp
#> 1   0  0      0.277    136.6      136.9
#> 2   1  0      0.523    129.1      129.3
```

## Marginal responder probabilities and treatment comparisons

`cppo` integrates directly with `marginaleffects`. To ask *“what
responder rate would we observe if every patient received control
vs. treatment?”*, use
[`avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
and
[`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html).
Both average predictions over the observed covariate distribution
(g-computation) and propagate parameter uncertainty automatically via
the delta method.

``` r

library(marginaleffects)

# Marginal responder rate P(Y <= 130) in each arm
avg_predictions(fit_po, variables = "trt")
#> 
#>  trt Estimate Std. Error    z Pr(>|z|)     S 2.5 % 97.5 %
#>    0    0.293     0.0290 10.1   <0.001  77.0 0.236  0.350
#>    1    0.515     0.0302 17.0   <0.001 213.5 0.456  0.574
#> 
#> Type: response

# Marginal responder Risk Difference (RD)
avg_comparisons(fit_po, variables = "trt")
#> 
#>  Estimate Std. Error   z Pr(>|z|)    S 2.5 % 97.5 %
#>     0.222      0.039 5.7   <0.001 26.3 0.146  0.299
#> 
#> Term: trt
#> Type: response
#> Comparison: 1 - 0

# Marginal responder Risk Ratio (RR)
avg_comparisons(fit_po, variables = "trt", comparison = "ratioavg")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S 2.5 % 97.5 %
#>      1.76       0.19 9.24   <0.001 65.1  1.39   2.13
#> 
#> Term: trt
#> Type: response
#> Comparison: mean(1) / mean(0)
```

## Relaxing proportional odds with `non_po`

A strict proportional odds model assumes the treatment log-odds ratio is
identical at every SBP value. When treatment also changes outcome
variability or acts differently in the tails, pass `non_po = ~ trt`.

By default (`non_po_sp = NULL`),
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
estimates the non-PO smoothing parameter via Laplace restricted maximum
likelihood (REML) and defaults
[`vcov()`](https://rdrr.io/r/stats/vcov.html) to Wood (2016)
unconditional standard errors so smoothing-parameter uncertainty is
reflected in confidence intervals. For pre-specified Phase III
statistical analysis plans (SAPs) where data-driven tuning is
undesirable, you can instead fix the smoothing parameter directly with
`non_po_sp = 2.0`:

``` r

# Data-adaptive Laplace-REML (Wood 2016 unconditional SEs by default)
fit_reml <- cppo(y ~ trt + x0, non_po = ~ trt, data = trial, cutoff = 130)

# Pre-specified fixed Phase III SAP penalty
fit_sap <- cppo(
  y ~ trt + x0,
  non_po = ~ trt,
  data = trial,
  cutoff = 130,
  non_po_sp = 2.0
)

c(
  reml_lambda = unname(fit_reml$lambdas),
  reml_edf    = round(fit_reml$edf, 2),
  sap_edf     = round(fit_sap$edf, 2)
)
#> reml_lambda    reml_edf     sap_edf 
#>    8.286817   13.430000   15.000000
```

Comparing the marginal responder risk difference across all three models
is a single loop over
[`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html):

``` r

models <- list(
  "Strict PO"              = fit_po,
  "Non-PO (Laplace-REML)"  = fit_reml,
  "Non-PO (Fixed SAP=2.0)" = fit_sap
)

do.call(rbind, lapply(models, function(m) {
  ac <- avg_comparisons(m, variables = "trt")
  data.frame(
    Estimate = round(ac$estimate, 4),
    SE       = round(ac$std.error, 4),
    CI_low   = round(ac$conf.low, 4),
    CI_high  = round(ac$conf.high, 4),
    EDF      = round(m$edf, 2)
  )
}))
#>                        Estimate     SE CI_low CI_high   EDF
#> Strict PO                0.2222 0.0390 0.1458  0.2987 11.00
#> Non-PO (Laplace-REML)    0.2059 0.0431 0.1215  0.2904 13.43
#> Non-PO (Fixed SAP=2.0)   0.2057 0.0443 0.1188  0.2926 15.00
```

## Smooth covariate effects and 2D non-PO surfaces

Nonlinear covariate effects use bare `s(var, k = ...)` syntax inside
either `formula` or `non_po` (parsed directly from the formula without
exporting `s()`, so [`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html)
is never masked):

- `y ~ trt + x0 + s(age, k = 8)` lets age shift SBP nonlinearly while
  keeping a constant proportional odds effect across SBP levels.
- `non_po = ~ trt + s(age, k = 6)` allows the effect of age to vary
  smoothly in **both** age and SBP via a 2D tensor-product smooth.

``` r

fit_1d <- cppo(y ~ trt + x0 + s(age, k = 6), data = trial, cutoff = 130)

fit_2d <- cppo(
  y ~ trt + x0 + s(age, k = 6),
  non_po = ~ trt + s(age, k = 6),
  data = trial,
  cutoff = 130
)

data.frame(
  Model  = c("Strict PO", "1D s(age)", "2D non_po = ~ trt + s(age)"),
  EDF    = round(c(fit_po$edf, fit_1d$edf, fit_2d$edf), 2),
  LogLik = round(c(fit_po$loglik, fit_1d$loglik, fit_2d$loglik), 2)
)
#>                        Model   EDF   LogLik
#> 1                  Strict PO 11.00 -1418.92
#> 2                  1D s(age) 13.45 -1414.21
#> 3 2D non_po = ~ trt + s(age) 17.14 -1407.05
```

## Multi-center clustering: clustered SEs and random intercepts

When patients are enrolled across clinical sites (or measured
repeatedly), `cppo` offers two complementary approaches:

1.  **Cluster-robust standard errors** keep the marginal working model
    and adjust the variance-covariance matrix for within-site
    correlation via `vcov(fit, cluster = ~ site)` (multi-way formulas
    such as `~ site + physician` are also supported). Pass
    `vcov = ~ site` straight into
    [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html).
2.  **Gaussian random intercepts** model site-to-site heterogeneity
    explicitly with lme4-style `(1 | site)` (or `re(site)`), estimating
    the random-effect standard deviation $`\hat{\sigma}_{\text{site}}`$
    via Laplace-REML.

``` r

# 1. Cluster-robust SEs on the working model
se_model   <- sqrt(vcov(fit_reml, type = "unconditional")["trt", "trt"])
se_hc1     <- sqrt(vcov(fit_reml, type = "HC1")["trt", "trt"])
se_cluster <- sqrt(vcov(fit_reml, cluster = ~ site)["trt", "trt"])
round(c(unconditional = se_model, HC1 = se_hc1, cluster_site = se_cluster), 4)
#> unconditional           HC1  cluster_site 
#>        0.2082        0.2071        0.2086
```

``` r

# Cluster-robust marginal responder Risk Difference
avg_comparisons(fit_reml, variables = "trt", vcov = ~ site)
#> 
#>  Estimate Std. Error   z Pr(>|z|)    S 2.5 % 97.5 %
#>     0.206     0.0429 4.8   <0.001 19.3 0.122   0.29
#> 
#> Term: trt
#> Type: response
#> Comparison: 1 - 0
```

``` r

# 2. Explicit Gaussian random intercept by site
fit_re <- cppo(y ~ trt + x0 + (1 | site), data = trial, cutoff = 130)
summary(fit_re)
#> Continuous Partial Proportional Odds (cppo) Model Summary
#> Formula: y ~ trt + x0 + (1 | site)
#> Cutoff:  130
#> 
#> Linear predictor coefficients (vcov = 'unconditional'):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -0.9873     0.1799  -5.489 4.04e-08 ***
#> trt           1.0882     0.1934   5.627 1.84e-08 ***
#> x0           -0.7408     0.0998  -7.423 1.15e-13 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Random effects (Gaussian intercepts):
#>  Group Levels     SD   EDF
#>   site     12 0.2851 4.851
#> 
#> Smoothing parameters:
#>         lambda fixed   edf
#> re:site   12.3 FALSE 4.851
#> 
#> Obs: 360 | Basis J: 8 | EDF: 15.8513 | LogLik: -1412.1401 | Converged: TRUE

# Estimated site-level random intercepts (first 6 sites)
head(round(cppo_ranef(fit_re)$site, 3))
#>    S01    S02    S03    S04    S05    S06 
#> -0.150  0.008 -0.119 -0.321  0.055  0.433

# Population-level prediction (re_form = NA sets site random effects to 0)
nd_pop <- data.frame(trt = c(0, 1), x0 = c(0, 0), site = factor("S01", levels = levels(trial$site)))
cbind(
  trt = c(0, 1),
  site_S01   = round(predict(fit_re, newdata = nd_pop, type = "cdf", cutoff = 130), 3),
  pop_level  = round(predict(fit_re, newdata = nd_pop, type = "cdf", cutoff = 130, re_form = NA), 3)
)
#>      trt site_S01 pop_level
#> [1,]   0    0.243     0.271
#> [2,]   1    0.488     0.525
```

## Where to go next

- **How are the monotone splines, non-PO penalties, and 2D tensor
  smooths constructed?** Read the [Model Parameterization, Penalties,
  and 2D Tensor
  Splines](https://scjohannes.github.io/cppo/articles/model-parameterization.md)
  article for the mathematical formulation and interactive visual
  explanations of $`d_1 \dots d_8`$, Ridge + Roughness springs, and 3D
  effect surfaces.
- **How do I handle assay detection limits, interval censoring, or
  protect my responder estimand from extreme tail outliers?** Read
  [Censoring & Local Borrowing Windows Around Clinical
  Cutoffs](https://scjohannes.github.io/cppo/articles/window-censoring.md)
  to see how
  [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md),
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html), and
  `window = c(L, U)` work and how much effective sample size (ESS)
  continuous borrowing gains over binary
  [`glm()`](https://rdrr.io/r/stats/glm.html).
- **What if patients discontinue treatment, drop out, or experience
  adverse events that disqualify them as responders?** Read [Handling
  Intercurrent Events (ICEs): Bias, Censoring, Two-Part Models, and
  TMLE](https://scjohannes.github.io/cppo/articles/intercurrent-events.md)
  for composite censoring,
  [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md),
  and
  [`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
  sensitivity checks.
