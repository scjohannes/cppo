# Fit a Bayesian continuous partial proportional odds model

`bcppo()` is the Bayesian counterpart to
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md). It fits
the exact same continuous cumulative-link partial proportional odds
model (cubic monotone I-spline baseline, parametric and 2D
tensor-product `non_po` deviations, 1D `s()` additive smooths, Gaussian
random intercepts `(1 | g)` / `re(g)`, exact/left/right/interval
censoring, and `window` tail-censoring) via Hamiltonian Monte Carlo
(NUTS) using the `stanli` backend.

## Usage

``` r
bcppo(
  formula,
  data = NULL,
  non_po = NULL,
  cutoff = NULL,
  window = NULL,
  df = 8L,
  knots = NULL,
  non_po_sp = NULL,
  weights = NULL,
  subset = NULL,
  na.action = stats::na.omit,
  penalty_ratio = 1,
  priors = bcppo_priors(),
  chains = 4L,
  parallel_chains = NULL,
  iter_warmup = 1000L,
  iter_sampling = 1000L,
  adapt_delta = 0.9,
  max_treedepth = 10L,
  init = c("cppo", "neutral"),
  seed = NULL,
  refresh = 0L,
  ...
)
```

## Arguments

- formula:

  The outcome and covariates, as in `y ~ arm + age`. Besides ordinary
  terms you can use:

  - `s(age)` or `s(age, k = 6)` for a smooth, possibly curved effect.
    `k` limits its flexibility (default 8, at least 4).

  - `(1 | site)` for a random intercept, and `(1 | hospital/ward)` for
    nested ones. Random slopes are not supported.

  The outcome must be numeric, or a
  [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md)
  object if some values are censored.
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) and
  [`rms::Ocens()`](https://rdrr.io/pkg/rms/man/Ocens.html) objects also
  work.

- data:

  A data frame.

- non_po:

  A one-sided formula with the variables whose odds ratio may change
  with the cutoff, such as `~ arm`. These variables should normally also
  appear in `formula`. The amount of change is penalized, so the model
  stays close to proportional odds unless the data suggest otherwise.

- cutoff:

  The cutoff of interest on the scale of the outcome. It becomes the
  default for predictions and makes coefficients refer to this point. It
  should lie inside the range of the data. You can still ask for other
  cutoffs after fitting.

- window:

  Two numbers, `c(lower, upper)`, on either side of `cutoff`. Outcomes
  outside the window are only used as "below `lower`" or "above
  `upper`". This protects the result at the cutoff from odd values far
  away, at some cost in precision.

- df:

  Number of basis functions for the shape of the outcome distribution,
  at least 3. The default of 8 suits most data. Try 6 or 5 if the model
  does not converge.

- knots:

  Interior knots of the spline, to replace the automatic choice based on
  `df`. Rarely needed.

- non_po_sp:

  Optional fixed smoothing parameters for `non_po` terms, using the same
  syntax as
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).
  `NULL` (default) places hierarchical half-Normal / half-Student-t
  priors on the non-PO deviation SDs `tau = 1 / sqrt(lambda)`. Positive
  numeric values fix `tau = 1 / sqrt(sp)`.

- weights:

  Optional non-negative case weights, a column of `data`.

- subset:

  Optional condition that selects rows of `data`.

- na.action:

  What to do with missing values. By default, incomplete rows are
  dropped.

- penalty_ratio:

  Non-negative scalar controlling the ratio of first-difference
  roughness penalty to ridge shrinkage in the `non_po` prior precision
  matrix `S_y`. Default `1.0`.

- priors:

  Prior specification created by
  [`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md).

- chains:

  Number of Markov chains. Default `4L`.

- parallel_chains:

  Number of chains to run in parallel. `NULL` (default) runs all
  `chains` in parallel via `stanli`'s in-process threads.

- iter_warmup:

  Number of warmup iterations per chain. Default `1000L`.

- iter_sampling:

  Number of post-warmup sampling iterations per chain. Default `1000L`.

- adapt_delta:

  Target Metropolis acceptance rate in `(0, 1)`. Default `0.9`. Increase
  to `0.95` or `0.99` if divergent transitions occur.

- max_treedepth:

  Maximum NUTS tree depth. Default `10L`.

- init:

  Initialization strategy: `"cppo"` (default) warm-starts chains with
  small reproducible jitter around a fast capped
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fit;
  `"neutral"` uses a safe analytic neutral start; or pass a numeric init
  radius, constrained list (or list of `chains` lists), or function.

- seed:

  Optional non-negative integer RNG seed for reproducible MCMC sampling
  and initialization.

- refresh:

  Progress reporting frequency in iterations (`0L`, the default,
  suppresses progress output).

- ...:

  Additional arguments passed to `bcppo_stan_sample()` /
  [`stanli::sample_model()`](https://rdrr.io/pkg/stanli/man/sample_model.html)
  (such as `metric = "dense_e"`, `thin`, `show_messages`, `fast_math`).

## Value

An object of class `"bcppo"` containing posterior draws (`draws_theta`,
`draws_theta_array`, `draws_tau`, `draws_lambda`), posterior summaries
(`coefficients`, `vcov`, `summary_theta`, `summary_tau`, `ranef`,
`re_sd`), and MCMC diagnostics (`diagnostics`, `timing`). Works natively
with [`predict()`](https://rdrr.io/r/stats/predict.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md),
[`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md),
[`bcppo_log_lik()`](https://scjohannes.github.io/cppo/reference/bcppo_log_lik.md),
`posterior`, `insight`, and `marginaleffects` (returning posterior
credible intervals and draws for marginal RD, RR, and OR).

## Details

To maximize NUTS sampling speed and minimize divergent transitions,
`bcppo()` uses a centered scaled thin QR decomposition for parametric
slopes and smooth nullspaces, non-centered spectral whitening for 1D
smooths and parametric `non_po` terms, exact simultaneous
diagonalization for 2D tensor-product `non_po` smooths, \$O(N)\$ indexed
non-centered random intercepts, pre-partitioned vectorized likelihoods,
and fast warm-start initialization from
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).

## See also

[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md),
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md),
[`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md),
[`bcppo_log_lik()`](https://scjohannes.github.io/cppo/reference/bcppo_log_lik.md)

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- bcppo(
  hba1c ~ arm + baseline,
  data = diabetes_trial,
  cutoff = 7,
  chains = 2,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 1
)
summary(fit)
bcppo_diagnostics(fit)
if (requireNamespace("marginaleffects", quietly = TRUE)) {
  marginaleffects::avg_comparisons(fit, variables = "arm")
}
} # }
```
