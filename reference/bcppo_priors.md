# Prior specification for bcppo()

Configures weakly informative or domain-specific priors for
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md). All
default scales live on the dimensionless log-odds / log-slope scale and
are invariant to rescaling continuous covariates when
`autoscale = TRUE`.

## Usage

``` r
bcppo_priors(
  intercept_sd = 5,
  intercept_mean = 0,
  beta_sd = 2.5,
  beta_mean = 0,
  beta_prior = NULL,
  eta_mean = NULL,
  eta_sd = 2.5,
  smooth_sd = 1.5,
  smooth_df = 3,
  re_sd = 1,
  re_df = 3,
  npo_sd = 1,
  npo_df = Inf,
  autoscale = TRUE
)
```

## Arguments

- intercept_sd:

  Positive scalar prior SD for the centered intercept (log-odds of
  exceedance at the anchor cutoff and mean covariate profile). Default
  `5.0`.

- intercept_mean:

  Finite scalar prior mean for the centered intercept. Default `0.0`.

- beta_sd:

  Positive scalar default prior SD for parametric linear predictor
  slopes (and unpenalized linear-trend modes of 1D smooths). When
  `autoscale = TRUE`, divided by `sd(x)` for continuous covariates and
  left unscaled (`1`) for binary `0/1` indicators. Default `2.5`.

- beta_mean:

  Finite scalar default prior mean for parametric slopes. Default `0.0`.

- beta_prior:

  Optional named list or named numeric vector of explicit original-scale
  prior overrides for specific parametric coefficients (matching
  `colnames(X_param)` excluding `(Intercept)`). Each entry may be either
  a single positive number (overriding `sd` with mean `0`), a length-2
  numeric vector `c(mean, sd)`, or `list(mean = ..., sd = ...)`.
  Overrides are NOT autoscaled.

- eta_mean:

  Optional numeric scalar or length-`J` vector giving the prior mean for
  baseline I-spline log-slopes `eta`. `NULL` (default) uses
  `log(8.0 / J)`, which is invariant to outcome scale.

- eta_sd:

  Positive scalar (or length-`J` vector) prior SD for baseline I-spline
  log-slopes `eta`. Default `2.5`.

- smooth_sd:

  Positive scalar (or named numeric vector keyed by smooth label, e.g.
  `"s(age)"`) scale of the half-Student-t / half-Normal prior on 1D main
  smooth standard deviations `tau = 1 / sqrt(lambda)`. Default `1.5`.

- smooth_df:

  Degrees of freedom for the half-Student-t prior on 1D smooth SDs.
  `Inf` uses a half-Normal prior; finite values `>= 1` use a
  half-Student-t prior. Default `3.0`.

- re_sd:

  Positive scalar (or named numeric vector keyed by grouping label, e.g.
  `"site"`) scale of the half-Student-t / half-Normal prior on
  random-intercept standard deviations. Default `1.0`.

- re_df:

  Degrees of freedom for the random-intercept SD prior (`Inf` for
  half-Normal, finite `>= 1` for half-Student-t). Default `3.0`.

- npo_sd:

  Positive scalar (or named numeric vector keyed by `non_po` term label)
  scale of the prior on non-proportional-odds deviation SDs
  `tau = 1 / sqrt(lambda)`. Default `1.0`.

- npo_df:

  Degrees of freedom for the non-PO SD prior (`Inf`, the default, uses a
  half-Normal prior to prevent extreme `exp(Z * d)` excursions).

- autoscale:

  Logical; if `TRUE` (default), `beta_sd` is divided by the sample SD of
  each continuous covariate on active observations (leaving binary `0/1`
  indicators unscaled). Explicit `beta_prior` entries are never
  autoscaled.

## Value

An object of class `bcppo_priors` for the `priors` argument of
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md).

## See also

[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
