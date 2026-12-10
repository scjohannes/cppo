# cppo

> **Important Notice — Vibe-Coded Software**
>
> This R package was developed through AI-assisted (“vibe-coded”)
> engineering. While it includes an independent plain-R mathematical
> oracle, extensive numerical parity tests, invariant matrices, and
> CRAN-style checks, **you should independently review, audit, and
> validate all code and statistical outputs before relying on `cppo` in
> regulated clinical submissions or high-stakes analyses.**

## Overview

`cppo` fits **continuous cumulative-link partial proportional odds
models** using monotone cubic I-spline baselines and penalized
non-proportional odds deviations estimated via Laplace restricted
maximum likelihood (REML) in C++20 (`cpp11`).

The conditional cumulative distribution function (CDF) is modeled as:

``` math
F(y \mid x, z) = P(Y \le y \mid x, z) = \operatorname{expit}\!\left(x_{\text{lp}}^\top \beta + \sum_{j=1}^J w_j(z)\,\tilde{I}_j(y)\right), \qquad w_j(z) = \exp\!\left(\eta_j + \sum_{k=1}^{K_{\text{npo}}} Z_{ik}\, d_{k,j}\right) > 0.
```

Because $`w_j(z) > 0`$ for every unconstrained parameter vector
$`\theta = (\beta, \eta, d) \in \mathbb{R}^P`$, predicted CDFs are
**structurally non-crossing** everywhere, including during
finite-difference Jacobian evaluation and simulation-based inference.

### Key Features

- **Strict PO to Penalized Partial PO**: Smoothly bridges strict
  proportional odds (`non_po = NULL`), data-adaptive Laplace-REML
  penalized non-PO with Wood
  2016. unconditional covariance (`non_po = ~ trt`), and pre-specified
        fixed shrinkage (`non_po_sp = 2.0`).
- **1D & 2D Tensor-Product Smooths**: Supports 1D additive smooths
  `s(age)` in the main formula and 2D anisotropic tensor-product non-PO
  smooths `non_po = ~ s(age, k = 6)` without exporting or masking
  [`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html).
- **Gaussian Random Intercepts**: Supports `(1 | site)` and `re(site)`
  via exact Laplace-REML equivalence
  ($`\lambda_{\text{re}} = \sigma^{-2}`$).
- **General Censoring & Local Borrowing Windows**: Handles exact, left-,
  right-, and interval-censored outcomes
  ([`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md),
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html),
  [`rms::Ocens()`](https://rdrr.io/pkg/rms/man/Ocens.html)) plus
  `window = c(L, U)` tail-censoring to borrow continuous information
  locally around a clinical cutoff without tail leakage.
- **Intercurrent Events & Sensitivity Checks**: Provides
  [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  (for LTFU and dependent-AE composite responder estimands) and
  [`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
  (one-step logistic fluctuation sensitivity check).
- **Native Ecosystem Integration**: Works directly with
  `marginaleffects` (`avg_predictions()`, `avg_comparisons()` for
  RD/RR/OR, `inferences()`) and `insight`, plus penalized-score-adjusted
  single- and multi-way cluster-robust
  [`vcov()`](https://rdrr.io/r/stats/vcov.html).

## Installation

``` r

# Install from GitHub
remotes::install_github("scjohannes/cppo")
```

## Quick Start

``` r

library(cppo)

set.seed(42)
n <- 300
df <- data.frame(
  trt = rbinom(n, 1, 0.5),
  x0 = rnorm(n),
  site = factor(sample(paste0("S", 1:10), n, replace = TRUE))
)
df$y <- 132 - 4 * df$trt + 5 * df$x0 + rnorm(n, sd = 8)

# 1. Strict proportional odds model at clinical cutoff y = 130
fit_po <- cppo(y ~ trt + x0, data = df, cutoff = 130)

# 2. Penalized partial proportional odds with Laplace-REML + Wood (2016) SEs
fit_npo <- cppo(y ~ trt + x0, non_po = ~ trt, data = df, cutoff = 130)

# 3. Local borrowing window around cutoff c = 130
fit_win <- cppo(
  y ~ trt + x0,
  non_po = ~ trt,
  data = df,
  cutoff = 130,
  window = c(120, 140)
)

# 4. Marginal risk difference at y = 130 via marginaleffects
if (requireNamespace("marginaleffects", quietly = TRUE)) {
  marginaleffects::avg_comparisons(fit_npo, variables = "trt")
}
```

## Articles

- **Getting Started with `cppo`**
  ([`vignette("getting-started")`](https://scjohannes.github.io/cppo/articles/getting-started.md))
- **Model Parameterization, Penalties & 2D Tensor Splines**
  ([`vignette("model-parameterization")`](https://scjohannes.github.io/cppo/articles/model-parameterization.md))
- **Censoring & Local Borrowing Windows Around Clinical Cutoffs**
  ([`vignette("window-censoring")`](https://scjohannes.github.io/cppo/articles/window-censoring.md))
- **Handling Intercurrent Events (ICEs), Augmented Binary & TMLE**
  ([`vignette("intercurrent-events")`](https://scjohannes.github.io/cppo/articles/intercurrent-events.md))

## License

MIT License (see `LICENSE`).
