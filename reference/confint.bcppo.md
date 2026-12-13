# Posterior credible intervals for a bcppo model

Computes equal-tailed posterior credible intervals for model parameters.

## Usage

``` r
# S3 method for class 'bcppo'
confint(object, parm, level = 0.95, ...)
```

## Arguments

- object:

  A fitted
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  model.

- parm:

  Optional character vector of parameter names or integer vector of
  indices. Defaults to all parameters.

- level:

  Credible interval level strictly in `(0, 1)` (default `0.95`).

- ...:

  Not used.

## Value

A two-column numeric matrix with equal-tailed posterior credible
interval bounds.
