# Fit a Continuous Partial Proportional Odds (CPPO) Model

Fits a continuous partial proportional odds (CPPO) semiparametric CDF
model using monotone cubic I-splines, exact censoring/windowing
likelihoods, Laplace-REML smoothing parameter selection, and Wood (2016)
unconditional variance estimation.

## Usage

``` r
cppo(
  formula,
  data = NULL,
  non_po = NULL,
  cutoff = NULL,
  window = NULL,
  df = 8L,
  knots = NULL,
  non_po_sp = NULL,
  sp_max = Inf,
  weights = NULL,
  subset = NULL,
  na.action = stats::na.omit,
  control = cppo_control()
)
```

## Arguments

- formula:

  A two-sided model formula (e.g., `y ~ trt + x0`,
  `y ~ trt + s(age, k = 8)`, or `y ~ trt + x0 + (1 | site)`). Bare
  `s(var, k = 8L, sp = NULL)` smooth calls and Gaussian random
  intercepts `(1 | g)` (including nested `(1 | a/b)`) or
  `re(g, sp = NULL)` are parsed directly from the formula AST without
  exporting `s()` or `re()`. The response may be numeric,
  [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md),
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html), or
  [`rms::Ocens`](https://rdrr.io/pkg/rms/man/Ocens.html).

- data:

  Optional data frame containing variables referenced in `formula`,
  `non_po`, `weights`, and `subset`.

- non_po:

  Optional one-sided formula specifying covariates whose effects may
  depart from proportional odds (e.g., `~ trt` or
  `~ trt + s(x0, k = 6)`). When `NULL`, a strict proportional odds model
  is fit.

- cutoff:

  Optional numeric scalar outcome threshold. When supplied, an interior
  spline knot is pinned at `cutoff`, the spline anchor is centered at
  `cutoff`, and `predict(fit)` defaults to evaluating
  `F(cutoff | x, z)`.

- window:

  Optional length-2 numeric vector `c(L, U)` with `L < U`. Applies exact
  tail-censoring outside `[L, U]` and places boundary knots at `L` and
  `U` so tail deviations cannot leak into the targeted window.

- df:

  Positive integer target degrees of freedom for the baseline monotone
  cubic I-spline basis. Defaults to `8L`.

- knots:

  Optional numeric vector of explicit interior knots.

- non_po_sp:

  Optional smoothing parameter specification for `non_po` terms: `NULL`
  (default) estimates all smoothing parameters via Laplace-REML; a
  positive scalar fixes a shared smoothing parameter across `non_po`
  terms; or a named/positional numeric vector specifies per-term values
  (with `NA` indicating REML estimation).

- sp_max:

  Positive numeric upper bound on smoothing parameters (may be `Inf`,
  the default).

- weights:

  Optional non-negative observation weights (evaluated in `data`).

- subset:

  Optional subsetting expression (evaluated in `data`).

- na.action:

  Function handling missing values. Defaults to
  [`stats::na.omit`](https://rdrr.io/r/stats/na.fail.html).

- control:

  A
  [`cppo_control()`](https://scjohannes.github.io/cppo/reference/cppo_control.md)
  list.

## Value

An S3 object of class `"cppo"` supporting
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`nobs()`](https://rdrr.io/r/stats/nobs.html),
[`df.residual()`](https://rdrr.io/r/stats/df.residual.html),
[`formula()`](https://rdrr.io/r/stats/formula.html),
[`terms()`](https://rdrr.io/r/stats/terms.html),
[`model.frame()`](https://rdrr.io/r/stats/model.frame.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md),
and native `insight` / `marginaleffects` integration.

## Details

The conditional cumulative distribution function is modeled as \$\$F(y
\mid x, z) = P(Y \le y \mid x, z) = \operatorname{expit}\\\left(
x\_{\mathrm{lp}}^\top \beta + \sum\_{j=1}^J w_j(z)\\\tilde{I}\_j(y)
\right),\$\$ where \\w_j(z) = \exp(\eta_j + \sum_k Z\_{ik} d\_{k,j}) \>
0\\ guarantees strict monotonicity of the conditional CDF for all
covariate values and all parameter vectors \\\theta\\.
