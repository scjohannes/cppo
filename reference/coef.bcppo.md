# Coefficients of a Bayesian bcppo model

Returns the posterior point estimates (mean by default, or median) for
all model parameters in the same unconstrained order and naming as
[`coef.cppo()`](https://scjohannes.github.io/cppo/reference/coef.cppo.md),
or a posterior summary matrix when `summary = TRUE`.

## Usage

``` r
# S3 method for class 'bcppo'
coef(object, type = c("mean", "median"), summary = FALSE, prob = 0.95, ...)
```

## Arguments

- object:

  A fitted
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  model.

- type:

  Posterior center to return when `summary = FALSE`: `"mean"` (default)
  or `"median"`.

- summary:

  Logical; if `FALSE` (default), returns a named numeric vector matching
  [`coef.cppo()`](https://scjohannes.github.io/cppo/reference/coef.cppo.md).
  If `TRUE`, returns a matrix with columns `Estimate`, `Est.Error`, and
  equal-tailed credible interval bounds for `prob`.

- prob:

  Credible interval probability when `summary = TRUE` (default `0.95`).

- ...:

  Not used.

## Value

A named numeric vector (when `summary = FALSE`) or a numeric matrix
(when `summary = TRUE`).
