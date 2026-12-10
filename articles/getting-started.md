# Get Started: From Logistic Regression to cppo

If you have ever run a logistic regression in R
(`glm(..., family = binomial)`), you already know everything you need to
start using `cppo`.

This guide walks through a complete applied clinical trial analysis from
start to finish in plain language. You can run every step right away
without diving into spline algebra; technical notes are gathered in a
dedicated section at the end, and the full mathematics lives in [Under
the Hood: Math, Splines, Penalties, and 2D
Smooths](https://scjohannes.github.io/cppo/articles/model-parameterization.md).

## The idea: from one logistic regression to every cutoff at once

Suppose you run a randomized clinical trial of a blood-pressure-lowering
drug. Every patient has a continuous Week-12 systolic blood pressure
measurement (`y`, in mmHg), and the clinical goal is a **responder
endpoint**: reaching `y <= 130 mmHg`.

Normally, an analyst turns `y` into a `0/1` yes-or-no variable
(`resp = y <= 130`) and fits a standard logistic regression:

``` math
\operatorname{logit}\, P(Y \le 130 \mid x) = \alpha + \beta_1\,\text{trt} + \beta_2\,x_0.
```

That works, and the output is easy to explain. **The catch** is that
converting `y` into `0/1` throws away how close or far each patient was
from `130`: a patient at `129 mmHg` and a patient at `98 mmHg` are both
coded as `1`, while `131 mmHg` and `175 mmHg` are both coded as `0`.
Throwing away that distance information leads to wider confidence
intervals and less statistical power.

Now imagine asking the *same* logistic regression question not just at
`130`, but at **every possible blood pressure cutoff $`y`$
simultaneously**:

``` math
\operatorname{logit}\, P(Y \le y \mid x) = \alpha(y) + \beta_1\,\text{trt} + \beta_2\,x_0.
```

Instead of a single intercept $`\alpha`$ for one threshold, there is a
smooth rising curve $`\alpha(y)`$ across all thresholds $`y`$, while the
treatment effect $`\beta_1`$ and baseline covariate effect $`\beta_2`$
borrow information across the entire continuous scale.

Statisticians call this a **continuous proportional odds model**:

- **“Continuous”** because `y` stays continuous rather than being
  collapsed into `0/1`.
- **“Proportional odds”** simply means the treatment odds ratio
  $`\exp(\beta_1)`$ is assumed to be the same at every cutoff $`y`$.
- **“Partial proportional odds”** (`non_po = ~ trt`) relaxes that
  assumption so the treatment odds ratio can change smoothly across
  $`y`$ — for example, if the drug also narrows the spread of blood
  pressures or works differently in severe cases.

### Visual intuition: what binary `glm()` sees vs. what `cppo()` sees

Use the toggle and cutoff slider below to compare a single binary
logistic regression against `cppo`, and switch between a **Constant Odds
Ratio** and a **Varying Odds Ratio** (when the drug also narrows
blood-pressure spread).

Interactive Intuition · Logistic Regression vs. cppo

Binary logistic regression sees only left vs. right of the cutoff; cppo
uses every value

Slide the clinical cutoff and toggle between **Binary glm()** (collapses
data to 0/1) and **Continuous cppo()** (fits the full responder
probability curve across all cutoffs at once).

Binary glm() at 1 cutoff

Continuous cppo() (all cutoffs)

Constant OR (Strict PO)

Varying OR (non_po = ~ trt)

Cutoff: 130 mmHg

**1. What the model sees in the data**exact continuous BP

![](data:image/svg+xml;base64,PHN2ZyBpZD0idmktZG90cyIgdmlld2JveD0iMCAwIDM0MCAyMTUiIGNsYXNzPSJjcHBvLXN2ZyI+PC9zdmc+)

**2. Responder probability P(Y ≤ cutoff)**OR = 2.4

![](data:image/svg+xml;base64,PHN2ZyBpZD0idmktY3VydmUiIHZpZXdib3g9IjAgMCAzNDAgMjE1IiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)

## Example study: a multi-center blood pressure trial

Let’s simulate a realistic randomized clinical trial across 12 hospitals
(`n = 360` patients):

- `y`: Week-12 systolic blood pressure (mmHg). Clinical responder
  target: `y <= 130`.
- `resp`: the `0/1` responder indicator (`as.integer(y <= 130)`) you
  would feed to [`glm()`](https://rdrr.io/r/stats/glm.html).
- `trt`: treatment arm (`1` = new drug, `0` = control).
- `x0`: standardized baseline severity score (higher = sicker at
  baseline).
- `age`: patient age in years (nonlinear relationship with blood
  pressure).
- `site`: enrolling hospital (`S01` through `S12`).

In this trial, the drug lowers average blood pressure *and* slightly
narrows its spread (so the odds ratio varies mildly across cutoffs),
older patients have higher blood pressure along a curved trend, and
hospitals vary slightly in baseline blood pressure.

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
trial$y    <- mu_y + rnorm(n, mean = 0, sd = sd_y)
trial$resp <- as.integer(trial$y <= 130)

head(trial, 5)
#>   site trt          x0      age        y resp
#> 1  S02   1  0.76889336 70.20490 120.1791    1
#> 2  S02   0  2.11461189 70.62509 140.4201    0
#> 3  S05   0  0.04478098 41.24861 137.2049    0
#> 4  S12   0  0.94724107 75.95777 155.1432    0
#> 5  S08   0 -2.12450871 73.03472 129.4964    1
```

## Step 1: Fit your first `cppo` model (and compare with `glm`)

Compare a standard logistic regression on `resp` with a continuous
proportional odds model on `y`:

``` r

# Standard logistic regression (only knows whether y <= 130)
fit_glm <- glm(resp ~ trt + x0, data = trial, family = binomial())

# Continuous proportional odds model (uses exact values of y)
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

Three practical points for reading the output:

1.  **Same sign convention as `glm(y <= 130 ~ ...)`**: A **positive**
    coefficient means **higher odds of achieving $`Y \le y`$** (lower
    blood pressure = more responders). Here `trt > 0` means the drug
    increases the odds of reaching the target, and `x0 < 0` means sicker
    baseline patients have lower odds of reaching the target.
2.  **What `cutoff = 130` does**: It tells
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) that
    `130` is your primary clinical threshold, so the `(Intercept)` is
    the baseline log-odds right at `y <= 130`, extra flexibility is
    anchored at `130`, and
    [`predict()`](https://rdrr.io/r/stats/predict.html) returns
    $`P(Y \le 130)`$ by default.
3.  **Why the standard error shrinks**: Compare the `trt` log-odds
    estimate and its standard error between binary
    [`glm()`](https://rdrr.io/r/stats/glm.html) and
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md):

``` r

glm_trt <- summary(fit_glm)$coefficients["trt", c("Estimate", "Std. Error")]
po_trt  <- c(
  Estimate     = unname(coef(fit_po)["trt"]),
  `Std. Error` = sqrt(vcov(fit_po)["trt", "trt"])
)
round(rbind("Binary glm(resp ~ trt + x0)" = glm_trt, "Continuous cppo(y ~ trt + x0)" = po_trt), 4)
#>                               Estimate Std. Error
#> Binary glm(resp ~ trt + x0)     0.8555     0.2335
#> Continuous cppo(y ~ trt + x0)   1.0522     0.1902
```

Notice how
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) cuts the
standard error substantially while answering the same clinical question
— because it did not throw away how close or far each patient was from
`130`.

## Step 2: Predictions clinicians actually use

Log-odds coefficients are rarely what you put in a clinical table or
paper. From the **same single model**,
[`predict()`](https://rdrr.io/r/stats/predict.html) computes responder
probabilities at `130` (or any other cutoff!), expected average blood
pressure, and predicted medians — all without refitting:

``` r

profiles <- data.frame(trt = c(0, 1), x0 = c(0, 0))
cbind(
  profiles,
  p_resp_130 = round(predict(fit_po, newdata = profiles, type = "cdf", cutoff = 130), 3),
  p_resp_120 = round(predict(fit_po, newdata = profiles, type = "cdf", cutoff = 120), 3),
  mean_sbp   = round(predict(fit_po, newdata = profiles, type = "mean"), 1),
  median_sbp = round(predict(fit_po, newdata = profiles, type = "quantile", probs = 0.5), 1)
)
#>   trt x0 p_resp_130 p_resp_120 mean_sbp median_sbp
#> 1   0  0      0.277      0.097    136.6      136.9
#> 2   1  0      0.523      0.236    129.1      129.3
```

(In [`predict()`](https://rdrr.io/r/stats/predict.html), `type = "cdf"`
stands for *cumulative distribution function*, which is simply
$`P(Y \le \text{cutoff})`$ — the responder probability.)

## Step 3: Overall treatment comparisons (Risk Difference & Risk Ratio)

In the table above, we predicted for a single patient with average
baseline severity (`x0 = 0`). Usually in a study you want the
**population-level** question: *“What overall responder percentage would
we see if every patient in the trial received the drug vs. if every
patient received control?”*

`cppo` integrates directly with the `marginaleffects` package to compute
those standardized (g-computation) responder rates, the **Risk
Difference (RD)**, and the **Risk Ratio (RR)** — complete with
confidence intervals:

``` r

library(marginaleffects)

# Overall responder rate P(Y <= 130) in each arm
avg_predictions(fit_po, variables = "trt")
#> 
#>  trt Estimate Std. Error    z Pr(>|z|)     S 2.5 % 97.5 %
#>    0    0.293     0.0290 10.1   <0.001  77.0 0.236  0.350
#>    1    0.515     0.0302 17.0   <0.001 213.5 0.456  0.574
#> 
#> Type: response

# Overall responder Risk Difference (Drug - Control)
avg_comparisons(fit_po, variables = "trt")
#> 
#>  Estimate Std. Error   z Pr(>|z|)    S 2.5 % 97.5 %
#>     0.222      0.039 5.7   <0.001 26.3 0.146  0.299
#> 
#> Term: trt
#> Type: response
#> Comparison: 1 - 0

# Overall responder Risk Ratio (Drug / Control)
avg_comparisons(fit_po, variables = "trt", comparison = "ratioavg")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S 2.5 % 97.5 %
#>      1.76       0.19 9.24   <0.001 65.1  1.39   2.13
#> 
#> Term: trt
#> Type: response
#> Comparison: mean(1) / mean(0)
```

## Step 4: What if the treatment odds ratio varies across cutoffs? (`non_po`)

Our first model (`fit_po`) assumed that the drug’s odds ratio is
identical at every blood pressure level. What if the drug also narrows
the spread of blood pressures (as in our simulated trial!), or works
better around `130 mmHg` than at `165 mmHg`?

You can relax the constant-odds-ratio assumption for `trt` with a single
extra argument: **`non_po = ~ trt`**.

Instead of fitting an unpenalized, overly wiggly curve, `cppo` smoothly
shrinks unnecessary wiggle back toward a constant odds ratio. You have
two choices for how much shrinkage to apply:

1.  **Automatic (default, `non_po_sp = NULL`)**: `cppo` estimates the
    right amount of flexibility from the data and automatically adjusts
    standard errors to reflect that data-driven step.
2.  **Pre-specified (`non_po_sp = 2.0`)**: For confirmatory clinical
    trials with a pre-specified Statistical Analysis Plan (SAP), you can
    lock in a fixed moderate penalty ahead of time.

``` r

# Option A: Automatic data-adaptive smoothing (default)
fit_reml <- cppo(y ~ trt + x0, non_po = ~ trt, data = trial, cutoff = 130)

# Option B: Pre-specified fixed penalty for a locked trial SAP
fit_sap <- cppo(
  y ~ trt + x0,
  non_po = ~ trt,
  data = trial,
  cutoff = 130,
  non_po_sp = 2.0
)

c(
  auto_penalty = round(unname(fit_reml$lambdas), 3),
  auto_edf     = round(fit_reml$edf, 2),
  sap_edf      = round(fit_sap$edf, 2)
)
#> auto_penalty     auto_edf      sap_edf 
#>        8.287       13.430       15.000
```

Let’s compare the estimated responder Risk Difference and its standard
error across binary [`glm()`](https://rdrr.io/r/stats/glm.html) and all
three `cppo` models:

``` r

models <- list(
  "Binary GLM (y <= 130)"  = fit_glm,
  "Strict PO (cppo)"       = fit_po,
  "Non-PO (Automatic)"     = fit_reml,
  "Non-PO (Fixed SAP=2.0)" = fit_sap
)

do.call(rbind, lapply(models, function(m) {
  ac <- avg_comparisons(m, variables = "trt")
  edf_val <- if (inherits(m, "cppo")) round(m$edf, 2) else length(coef(m))
  data.frame(
    Estimate = round(ac$estimate, 4),
    SE       = round(ac$std.error, 4),
    CI_low   = round(ac$conf.low, 4),
    CI_high  = round(ac$conf.high, 4),
    EDF      = edf_val
  )
}))
#>                        Estimate     SE CI_low CI_high   EDF
#> Binary GLM (y <= 130)    0.1816 0.0483 0.0869  0.2763  3.00
#> Strict PO (cppo)         0.2222 0.0390 0.1458  0.2987 11.00
#> Non-PO (Automatic)       0.2059 0.0431 0.1215  0.2904 13.43
#> Non-PO (Fixed SAP=2.0)   0.2057 0.0443 0.1188  0.2926 15.00
```

All three `cppo` models deliver noticeably tighter confidence intervals
than binary [`glm()`](https://rdrr.io/r/stats/glm.html), and
`non_po = ~ trt` protects against bias whenever the treatment effect
changes across the blood-pressure scale.

## Step 5: Adding curved covariate effects (`s(age)`)

Sometimes a baseline covariate like `age` does not affect the outcome in
a straight line. Just like in generalized additive models (`mgcv`), you
can write `s(age, k = 6)` directly inside the formula:

- `y ~ trt + x0 + s(age, k = 6)` fits a smooth curve for age (still
  assuming age’s odds ratio is constant across blood pressure cutoffs).
- Adding `s(age, k = 6)` inside `non_po = ~ trt + s(age, k = 6)` lets
  the effect of age bend smoothly across **both** age and blood pressure
  (a 2D surface).

``` r

fit_1d <- cppo(y ~ trt + x0 + s(age, k = 6), data = trial, cutoff = 130)

fit_2d <- cppo(
  y ~ trt + x0 + s(age, k = 6),
  non_po = ~ trt + s(age, k = 6),
  data = trial,
  cutoff = 130
)

data.frame(
  Model  = c("Strict PO", "Curved age: s(age)", "2D age & BP: non_po = ~ trt + s(age)"),
  EDF    = round(c(fit_po$edf, fit_1d$edf, fit_2d$edf), 2),
  LogLik = round(c(fit_po$loglik, fit_1d$loglik, fit_2d$loglik), 2)
)
#>                                  Model   EDF   LogLik
#> 1                            Strict PO 11.00 -1418.92
#> 2                   Curved age: s(age) 13.45 -1414.21
#> 3 2D age & BP: non_po = ~ trt + s(age) 17.14 -1407.05
```

*(Note: `cppo` parses `s()` straight from the formula without exporting
a function named `s()`, so it never conflicts with
[`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html).)*

## Step 6: Multi-center studies (clustered SEs vs. site random intercepts)

In multi-center trials or repeated-measures studies, patients from the
same hospital (`site`) tend to be slightly more alike than patients from
different hospitals. `cppo` supports the two standard ways applied
researchers handle clustering:

1.  **Cluster-robust standard errors**: Keep the same model, and simply
    adjust the standard errors for within-site correlation by passing
    `cluster = ~ site` to [`vcov()`](https://rdrr.io/r/stats/vcov.html)
    (or `vcov = ~ site` directly to
    [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)).
    Multi-way clustering such as `~ site + physician` also works.
2.  **Site random intercepts**: Explicitly model site-to-site
    differences with lme4-style `(1 | site)` (or `re(site)`), inspect
    site estimates with
    [`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md),
    and predict either for a specific hospital or for an average
    (“population-level”) hospital using `re_form = NA`.

``` r

# 1. Compare standard, robust (HC1), and site-clustered SEs for trt
se_default <- sqrt(vcov(fit_reml)["trt", "trt"])
se_hc1     <- sqrt(vcov(fit_reml, type = "HC1")["trt", "trt"])
se_cluster <- sqrt(vcov(fit_reml, cluster = ~ site)["trt", "trt"])
round(c(default_uncond = se_default, robust_HC1 = se_hc1, cluster_site = se_cluster), 4)
#> default_uncond     robust_HC1   cluster_site 
#>         0.2082         0.2071         0.2086
```

``` r

# Cluster-robust Risk Difference in one line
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

# 2. Explicit Gaussian random intercept by hospital site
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

# Predict for Site S01 vs. a typical/population-level site (re_form = NA)
nd_pop <- data.frame(
  trt  = c(0, 1),
  x0   = c(0, 0),
  site = factor("S01", levels = levels(trial$site))
)
cbind(
  trt       = c(0, 1),
  site_S01  = round(predict(fit_re, newdata = nd_pop, type = "cdf", cutoff = 130), 3),
  pop_level = round(predict(fit_re, newdata = nd_pop, type = "cdf", cutoff = 130, re_form = NA), 3)
)
#>      trt site_S01 pop_level
#> [1,]   0    0.243     0.271
#> [2,]   1    0.488     0.525
```

------------------------------------------------------------------------

## Under the hood: technical notes for this workflow

Everything above is enough to run day-to-day applied analyses. If you
want to know what `cppo` is doing behind the scenes, here is a brief
technical roadmap (full derivations appear in [Under the Hood: Math,
Splines, Penalties, and 2D
Smooths](https://scjohannes.github.io/cppo/articles/model-parameterization.md)):

- **Why `cppo` uses positive slope multipliers (avoiding intersecting
  linear predictors)**: Classic partial proportional odds models add an
  unconstrained adjustment $`z^\top \gamma(y)`$ to the baseline curve
  $`\alpha(y)`$. For some patient profiles or during standard-error
  perturbations, two thresholds’ linear predictors can **intersect**
  ($`h(y_2 \mid x) < h(y_1 \mid x)`$ even though $`y_2 > y_1`$),
  predicting impossible negative probabilities between $`y_1`$ and
  $`y_2`$. `cppo` avoids intersecting linear predictors completely by
  building the baseline from monotone cubic **I-splines** (Ramsay 1988)
  and scaling each local slope by a strictly positive multiplier
  $`w_j(z) = \exp(\eta_j + \sum_k Z_{ik} d_{k,j}) > 0`$. Because every
  local slope stays strictly positive, $`h(y \mid x, z)`$ always rises
  with $`y`$ for every patient and every parameter value (while still
  allowing Treatment and Control curves to cross each other freely when
  treatment changes spread!).
- **Cutoff anchoring**: When `cutoff = 130` is supplied, `cppo` places
  an interior knot at `130` and subtracts the basis evaluated at `130`,
  $`\tilde{I}_j(y) = I_j(y) - I_j(130)`$, so $`\tilde{I}_j(130) = 0`$
  and the linear predictor $`x^\top \beta`$ equals the exact log-odds at
  `130`.
- **Automatic smoothness (`lambdas`) and `EDF`**: When
  `non_po_sp = NULL` (or when `s()` / `(1 | site)` terms are present),
  `cppo` chooses smoothing parameters $`\lambda`$ by **Laplace
  restricted maximum likelihood (REML)**. `EDF` (*effective degrees of
  freedom*) summarizes how many parameters the model effectively used
  after penalization — lower EDF means stronger shrinkage toward strict
  proportional odds or a straight line.
- **Standard errors in [`vcov()`](https://rdrr.io/r/stats/vcov.html)**:
  - When any smoothing parameter is estimated by REML,
    [`vcov()`](https://rdrr.io/r/stats/vcov.html) defaults to
    `type = "unconditional"` (Wood 2016), which adds the uncertainty in
    estimating $`\hat{\lambda}`$ onto the usual inverse-Hessian variance
    (`type = "model"`).
  - When all penalties are fixed (or for strict PO),
    [`vcov()`](https://rdrr.io/r/stats/vcov.html) defaults to
    `type = "model"`.
  - `"HC0"`, `"HC1"`, and `cluster = ~ ...` compute sandwich covariance
    matrices with an exact analytic penalized-score adjustment so
    penalization does not artificially inflate robust SEs.
- **Random intercepts**: `(1 | site)` uses the exact Laplace-REML
  equivalence between Gaussian random intercepts with variance
  $`\sigma_{\text{site}}^2`$ and a ridge penalty
  $`\lambda_{\text{re}} = \sigma_{\text{site}}^{-2}`$ on site
  indicators.

## Where to go next

- **Do you have lab detection limits, range-binned measurements, or
  worry about extreme outliers distorting your cutoff?** Read [Detection
  Limits & Focusing Around Your
  Cutoff](https://scjohannes.github.io/cppo/articles/window-censoring.md)
  to learn about
  [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md),
  `window = c(L, U)`, and how much sample size `cppo` saves over binary
  [`glm()`](https://rdrr.io/r/stats/glm.html).
- **Do patients drop out, take rescue medication, or experience side
  effects that disqualify them as responders?** Read [Dropouts, Adverse
  Events, and Composite
  Responders](https://scjohannes.github.io/cppo/articles/intercurrent-events.md)
  for right-censoring,
  [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md),
  and the
  [`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
  robustness check.
- **Want the full mathematical details and interactive spline/penalty
  visuals?** Read [Under the Hood: Math, Splines, Penalties, and 2D
  Smooths](https://scjohannes.github.io/cppo/articles/model-parameterization.md).
