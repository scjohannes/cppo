# Predict from a fitted cppo model

Computes conditional CDF, survival probability, domain expectation,
conditional quantiles, or linear predictor values from a fitted `"cppo"`
object without refitting.

## Usage

``` r
# S3 method for class 'cppo'
predict(
  object,
  newdata = NULL,
  type = c("cdf", "survival", "mean", "quantile", "prob", "lp", "response"),
  cutoff = object$cutoff,
  probs = 0.5,
  re_form = NULL,
  ...
)
```

## Arguments

- object:

  A `"cppo"` object.

- newdata:

  Optional data frame for prediction. When `NULL`, uses the training
  design matrices.

- type:

  Prediction target: `"cdf"` (default; `"prob"` and `"response"` are
  aliases), `"survival"`, `"mean"`, `"quantile"`, or `"lp"`.

- cutoff:

  Numeric scalar or vector of outcome thresholds for `"cdf"`,
  `"survival"`, or `"prob"`. Defaults to `object$cutoff`.

- probs:

  Numeric scalar or vector of probabilities in `(0, 1)` for
  `type = "quantile"`. Defaults to `0.5`.

- re_form:

  Optional random-effects prediction mode: `NULL` (default) includes
  estimated random intercepts for known grouping levels (and `0` for
  unseen levels); `NA` sets all random intercepts to `0`
  (population-level conditional on \\u = 0\\).

- ...:

  Unused.

## Value

A plain numeric vector of length `nrow(newdata)` for scalar targets, or
a named numeric matrix when multiple `cutoff` or `probs` values are
supplied.
