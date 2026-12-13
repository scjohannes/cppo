# Posterior covariance matrix of a bcppo model

Returns the sample posterior covariance matrix across MCMC draws for the
full unconstrained parameter vector.

## Usage

``` r
# S3 method for class 'bcppo'
vcov(object, ...)
```

## Arguments

- object:

  A fitted
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  model.

- ...:

  Not used.

## Value

A symmetric positive-semidefinite matrix with one row and column per
parameter.
