# Compute pointwise log-likelihood matrix for a bcppo model

Computes the `S x N` pointwise log-likelihood matrix across posterior
draws (for use with
[`loo::loo()`](https://mc-stan.org/loo/reference/loo.html),
[`loo::waic()`](https://mc-stan.org/loo/reference/waic.html), or
held-out ELPD evaluation). Handles exact, left-, right-, and
interval-censored outcomes, `window` tail-censoring, and observation
weights identically to
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)'s Stan
likelihood.

## Usage

``` r
bcppo_log_lik(
  object,
  newdata = NULL,
  re_form = NULL,
  ndraws = NULL,
  draw_ids = NULL
)
```

## Arguments

- object:

  A fitted
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  object.

- newdata:

  Optional data frame containing covariates and the outcome variable(s)
  referenced in `formula`. If `NULL` (default), evaluates on the
  informative positive-weight training observations.

- re_form:

  Optional random-effect control passed to design evaluation (`NULL`
  includes random intercepts; `NA` zeros them out).

- ndraws:

  Optional positive integer number of posterior draws to subsample.

- draw_ids:

  Optional integer vector of 1-based draw indices to evaluate.

## Value

A numeric matrix of dimension `S x N` (draws by observations) with
attribute `"active_idx"` recording the row indices evaluated.

## See also

[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
