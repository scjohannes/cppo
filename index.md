# cppo

> **Important Notice — Vibe-Coded Software**
>
> This R package was developed through AI-assisted (“vibe-coded”)
> engineering. While it includes an independent plain-R mathematical
> oracle, extensive numerical parity tests, invariant matrices, and
> CRAN-style checks, **you should independently review, audit, and
> validate all code and statistical outputs before relying on `cppo` in
> regulated clinical submissions or high-stakes analyses.**

## Why `cppo`?

In applied research and clinical trials, we often measure a **continuous
outcome** (like systolic blood pressure, a lab biomarker, or a pain
score), but report a **responder analysis** at a meaningful threshold —
for example, *“what percentage of patients achieved systolic blood
pressure $`\le 130\text{ mmHg}`$?”*

The standard approach is to turn the continuous measurement into a `0/1`
indicator (`y <= 130`) and fit a **logistic regression**:

``` math
\operatorname{logit}\, P(Y \le 130 \mid x) = \alpha + \beta_1\,\text{trt} + \beta_2\,x_0.
```

That works, but dichotomizing throws away how far above or below 130
each patient actually is: a patient at `129 mmHg` and a patient at
`95 mmHg` look identical to [`glm()`](https://rdrr.io/r/stats/glm.html).
Throwing away that ordering information produces wider confidence
intervals and lower statistical power.

**`cppo` generalizes logistic regression so it runs at every possible
cutoff $`y`$ at the same time:**

``` math
\operatorname{logit}\, P(Y \le y \mid x) = \alpha(y) + \beta_1\,\text{trt} + \beta_2\,x_0.
```

Here $`\alpha(y)`$ is a smooth, strictly increasing curve across cutoffs
$`y`$ (so probabilities always increase smoothly from 0 to 1 and never
cross backward). From a single
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fit, you
get:

- **Sharper responder estimates at your cutoff** (`cutoff = 130`) —
  often with **30%–70% more effective sample size** than binary logistic
  regression, without assuming the data follow a bell curve (Normal
  distribution).
- **Direct responder comparisons** — risk differences (RD), risk ratios
  (RR), and odds ratios (OR) with confidence intervals via
  `marginaleffects`.
- **Flexible odds ratios when needed** — if a treatment’s odds ratio is
  *not* constant across cutoffs (for example, it also narrows the spread
  of outcomes or works differently in severe cases), adding
  `non_po = ~ trt` lets the odds ratio vary smoothly across $`y`$ while
  guarding against overfitting.
- **Full-distribution summaries** — conditional means, medians,
  quantiles, and responder probabilities at any other cutoff, all from
  the same model.

## Installation

``` r

# Install from GitHub
remotes::install_github("scjohannes/cppo")
```

## Quick Start: From `glm()` to `cppo()`

If you know how to fit a logistic regression in R, you already know most
of the [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
syntax:

``` r

library(cppo)

set.seed(42)
n <- 300
df <- data.frame(
  trt  = rbinom(n, 1, 0.5),
  x0   = rnorm(n),
  site = factor(sample(paste0("S", 1:10), n, replace = TRUE))
)
df$y    <- 132 - 4 * df$trt + 5 * df$x0 + rnorm(n, sd = 8)
df$resp <- as.integer(df$y <= 130)

# Familiar binary logistic regression (only uses whether y <= 130)
fit_glm <- glm(resp ~ trt + x0, data = df, family = binomial())

# 1. Continuous proportional odds model using all continuous values of y
fit_po <- cppo(y ~ trt + x0, data = df, cutoff = 130)

# 2. Allow the treatment odds ratio to vary across y (partial proportional odds)
fit_npo <- cppo(y ~ trt + x0, non_po = ~ trt, data = df, cutoff = 130)

# 3. Borrow continuous information only inside a local window around 130
#    (protects the cutoff from extreme outliers or strange tails)
fit_win <- cppo(
  y ~ trt + x0,
  non_po = ~ trt,
  data = df,
  cutoff = 130,
  window = c(120, 140)
)

# 4. Population-level responder Risk Difference at y <= 130
if (requireNamespace("marginaleffects", quietly = TRUE)) {
  marginaleffects::avg_comparisons(fit_npo, variables = "trt")
}
```

> **Sign convention matches logistic regression on `y <= cutoff`:** a
> positive coefficient means **higher odds of achieving $`Y \le y`$**
> (for example, lower blood pressure and a higher responder rate).

## What `cppo` Can Do

- **Constant or varying odds ratios**: Start with a constant odds ratio
  across all cutoffs (`non_po = NULL`, strict proportional odds), or let
  selected variables vary smoothly across $`y`$ (`non_po = ~ trt`).
  Smoothness is chosen automatically by Laplace-REML with
  uncertainty-adjusted standard errors, or fixed in advance for
  pre-specified clinical trial plans (`non_po_sp = 2.0`).
- **Protect your cutoff from extreme tails**: `window = c(L, U)` uses
  exact values inside `[L, U]` and treats measurements outside the
  window simply as `<= L` or `>= U`, shielding your cutoff estimate from
  extreme tail behavior.
- **Detection limits and binned measurements**: Natively handles exact,
  below-limit (left-censored), above-limit (right-censored), and range
  (interval-censored) outcomes via
  [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md),
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html), or
  [`rms::Ocens()`](https://rdrr.io/pkg/rms/man/Ocens.html).
- **Curved covariate effects**: Add nonlinear covariate curves with
  `s(age, k = 6)` in the main formula — or inside `non_po` for a smooth
  2D surface across both covariate and outcome — without masking
  [`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html).
- **Multi-center and clustered studies**: Account for study sites or
  repeated measurements using cluster-robust standard errors
  (`vcov(fit, cluster = ~ site)`) or Gaussian random intercepts
  (`y ~ trt + x0 + (1 | site)`).
- **Dropouts and disqualifying side effects**: Combine a continuous
  `cppo` model with a dropout or adverse-event model via
  [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md),
  and double-check bias at your cutoff with
  [`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md).
- **Native `marginaleffects` and `insight` support**: Compute marginal
  responder rates, risk differences, risk ratios, and odds ratios with
  `avg_predictions()` and `avg_comparisons()`.

## Learning Path (Articles)

The guides start from plain logistic regression and gradually introduce
more advanced topics and mathematical details:

1.  **Get Started: From Logistic Regression to `cppo`**
    ([`vignette("getting-started")`](https://scjohannes.github.io/cppo/articles/getting-started.md))
    — Start here. Walks through a complete applied analysis from
    [`glm()`](https://rdrr.io/r/stats/glm.html) to
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md),
    responder comparisons, flexible odds ratios, smooth curves, and
    multi-center sites.
2.  **Detection Limits & Focusing Around Your Cutoff**
    ([`vignette("window-censoring")`](https://scjohannes.github.io/cppo/articles/window-censoring.md))
    — How to handle censored/binned lab values, protect your cutoff with
    `window = c(L, U)`, and quantify precision gains over binary
    [`glm()`](https://rdrr.io/r/stats/glm.html).
3.  **Dropouts, Adverse Events, and Composite Responders**
    ([`vignette("intercurrent-events")`](https://scjohannes.github.io/cppo/articles/intercurrent-events.md))
    — How to avoid bias when dropouts or side effects count as
    non-response, using right-censoring,
    [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md),
    and
    [`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md).
4.  **Under the Hood: Math, Splines, Penalties, and 2D Smooths**
    ([`vignette("model-parameterization")`](https://scjohannes.github.io/cppo/articles/model-parameterization.md))
    — The full mathematical formulation with interactive visuals
    covering monotone I-splines, Ridge + Roughness penalties,
    Laplace-REML, Wood (2016) standard errors, and 2D tensor smooths.

## License

MIT License (see `LICENSE`).
