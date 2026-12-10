# Control parameters for cppo model fitting

Creates a control list governing the non-proportional-odds penalty
shape, Newton-Raphson optimization, Laplace-REML smoothing parameter
estimation, and threading for
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).

## Usage

``` r
cppo_control(
  penalty_ratio = 1,
  max_iter = 200L,
  tol = 1e-08,
  max_reml_iter = 60L,
  reml_tol = 1e-06,
  sp_min = 1e-04,
  n_threads = 1L
)
```

## Arguments

- penalty_ratio:

  Non-negative numeric scalar controlling the weight of the
  first-difference smoothness penalty relative to the ridge shrinkage
  penalty in non-proportional-odds terms
  (`S = I + penalty_ratio * D1^T D1`). Defaults to `1.0`.

- max_iter:

  Positive integer maximum number of inner Newton-Raphson iterations per
  REML evaluation. Defaults to `200L`.

- tol:

  Positive numeric convergence tolerance for inner Newton-Raphson
  (maximum absolute gradient / step criterion). Defaults to `1e-8`.

- max_reml_iter:

  Positive integer maximum number of outer Laplace-REML iterations.
  Defaults to `60L`.

- reml_tol:

  Positive numeric convergence tolerance for outer Laplace-REML
  optimization. Defaults to `1e-6`.

- sp_min:

  Positive numeric lower bound on smoothing parameters. Defaults to
  `1e-4`.

- n_threads:

  Positive integer number of OpenMP threads. Defaults to `1L`.

## Value

An object of class `"cppo_control"` (a named list).
