# Posterior predictions from a Bayesian bcppo model

Computes posterior predictive summaries or raw posterior draws for
response probabilities (`"cdf"` / `"prob"` / `"response"`), exceedance
probabilities (`"survival"`), conditional densities (`"density"`),
conditional means (`"mean"`), quantiles (`"quantile"`), or exceedance
linear predictors (`"lp"`).

## Usage

``` r
# S3 method for class 'bcppo'
predict(
  object,
  newdata = NULL,
  type = c("cdf", "survival", "mean", "quantile", "prob", "lp", "response", "density"),
  cutoff = object$cutoff,
  probs = 0.5,
  re_form = NULL,
  summary = TRUE,
  prob = 0.95,
  ndraws = NULL,
  draw_ids = NULL,
  ...
)
```

## Arguments

- object:

  A fitted
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  model.

- newdata:

  Optional data frame for prediction. Defaults to training data.

- type:

  Target quantity: `"cdf"` (or `"prob"`, `"response"`), `"survival"`,
  `"density"`, `"mean"`, `"quantile"`, or `"lp"`.

- cutoff:

  One or more cutoffs (for `"cdf"`, `"survival"`, `"density"`). Defaults
  to `object$cutoff`.

- probs:

  One or more probabilities in `(0, 1)` (for `type = "quantile"`).

- re_form:

  For random-intercept models: `NULL` (default) includes posterior
  random intercepts for known groups and `0` for unseen groups; `NA`
  sets all random intercepts to `0`.

- summary:

  Logical; if `TRUE` (default), returns posterior summaries (`Estimate`,
  `Est.Error`, and equal-tailed credible interval bounds). If `FALSE`,
  returns raw posterior draws (`ndraws x nrow(newdata)` matrix, or
  `ndraws x nrow(newdata) x n_targets` array for vector `cutoff` or
  multiple `probs`).

- prob:

  Credible interval probability when `summary = TRUE` (default `0.95`).

- ndraws:

  Optional positive integer number of draws to subsample evenly across
  chains.

- draw_ids:

  Optional integer vector of specific draw indices.

- ...:

  Additional arguments (supports `y` as an alias for `cutoff` when
  `cutoff` is not explicitly supplied).

## Value

When `summary = TRUE`, a numeric matrix (`nrow(newdata) x 4`) for scalar
targets, or a data frame with columns `rowid`, `cutoff`/`prob`,
`Estimate`, `Est.Error`, and credible interval bounds for multi-valued
targets. When `summary = FALSE`, a matrix or 3D array of posterior
draws.

## Details

For population-averaged risk differences, risk ratios, and odds ratios
with Bayesian credible intervals, use
[`marginaleffects::avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
and
[`marginaleffects::avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html).
