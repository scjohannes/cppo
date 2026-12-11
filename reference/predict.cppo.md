# Predictions from a cppo model

Predicts response probabilities, means or quantiles for individual
patients. For averages over a study population and comparisons between
groups, use
[`marginaleffects::avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
and
[`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html),
which call this function and add confidence intervals.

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

  A fitted
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) model.

- newdata:

  A data frame with the patients to predict for. By default, the data
  used to fit the model.

- type:

  What to predict:

  - `"cdf"` (also `"prob"` or `"response"`): the probability of an
    outcome at or below `cutoff`.

  - `"survival"`: the probability of an outcome above `cutoff`.

  - `"quantile"`: the value below which a fraction `probs` of outcomes
    falls. The default is the median.

  - `"mean"`: the mean outcome.

  - `"lp"`: the exceedance linear predictor at the anchor/cutoff (larger
    values mean higher outcomes, matching
    [`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html)), for technical
    use.

- cutoff:

  One or more cutoffs. By default, the one used in fitting.

- probs:

  One or more probabilities between 0 and 1, for `type = "quantile"`.

- re_form:

  For models with random intercepts. `NULL` uses the estimated effect of
  each group, and zero for groups not seen before. `NA` uses zero for
  all groups.

- ...:

  Not used.

## Value

A numeric vector with one prediction per row, or a matrix with one
column per cutoff or probability if several were requested.

## Details

The model knows nothing about the outcome outside the range it was
observed in.

- Probabilities stay constant beyond the smallest and largest observed
  value or detection limit, and there is a warning. Outside a `window`
  they are `NA`.

- Quantiles that fall outside the range are `NA`.

- Means count outcomes beyond a detection limit as being at the limit.
  They are not available for models with a `window`.

## Examples

``` r
fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
patients <- data.frame(arm = c("control", "drug"), baseline = 8)

predict(fit, patients) # chance of 7.0 or lower
#> [1] 0.2317832 0.3830020
predict(fit, patients, cutoff = c(6.5, 7, 8))
#>           y=6.5     y=7.0     y=8.0
#> [1,] 0.05432738 0.2317832 0.6999667
#> [2,] 0.10570112 0.3830020 0.8275815
predict(fit, patients, type = "mean")
#> [1] 7.705923 7.357620
predict(fit, patients, type = "quantile", probs = c(0.25, 0.5, 0.75))
#>         q0.25    q0.50    q0.75
#> [1,] 7.033497 7.534345 8.158087
#> [2,] 6.815832 7.180204 7.730973
```
