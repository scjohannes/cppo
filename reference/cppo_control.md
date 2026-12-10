# Numerical settings for cppo()

You should rarely need these. If a model does not converge, a smaller
`df` in [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
is a better first step than changing the settings here.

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

  How strongly the penalty on `non_po` terms discourages jagged changes
  across cutoffs, relative to how strongly it pulls toward proportional
  odds. 0 turns the smoothness part off.

- max_iter:

  Maximum number of Newton iterations for each set of smoothing
  parameters.

- tol:

  Convergence tolerance for the Newton iterations.

- max_reml_iter:

  Maximum number of iterations when estimating smoothing parameters.

- reml_tol:

  Convergence tolerance when estimating smoothing parameters.

- sp_min:

  Lower limit for estimated smoothing parameters.

- n_threads:

  Number of threads. Only useful for very large data.

## Value

A list of class `cppo_control`, to be passed to the `control` argument
of [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).

## See also

[`vignette("penalties-and-inference")`](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md)

## Examples

``` r
cppo(
  glucose ~ arm + baseline,
  non_po = ~ arm,
  data = diabetes_trial,
  cutoff = 7,
  control = cppo_control(penalty_ratio = 5)
)
#> Continuous Partial Proportional Odds (cppo) Model
#> Formula: glucose ~ arm + baseline
#> Non-PO:  ~arm
#> Obs: 500 | Basis J: 8 | EDF: 13.1792 | LogLik: -848.2264
#> Cutoff:  7
#> Smoothing parameters (REML):
#> npo:arm 
#> 33.4288 
#> Linear predictor coefficients:
#> (Intercept)     armdrug    baseline 
#>      4.6349      0.7292     -0.7530 
```
