# Response rates for composite endpoints

Use this when success means reaching the cutoff *without* some event,
such as rescue medication, dropout or a side effect. The function
combines a model for the event with a
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) model
for the outcome. The result works with
[`marginaleffects::avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
and
[`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html).

## Usage

``` r
two_part_responder(
  ice_fit,
  cont_fit,
  cutoff = cont_fit$cutoff,
  type = c("ltfu", "dependent_ae"),
  y_var = NULL,
  n_quad = 24L
)
```

## Arguments

- ice_fit:

  A binary regression for the event in all patients, with the event
  coded as 1. Usually `glm(event ~ arm + baseline, family = binomial)`.
  (ICE stands for *intercurrent event*.)

- cont_fit:

  A [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
  model for the outcome.

- cutoff:

  Success requires an outcome at or below this value. By default, the
  cutoff of `cont_fit`.

- type:

  How to combine the models, see above. Always set it explicitly. The
  function stops or warns if the models clearly do not fit the type, but
  it cannot catch every mistake.

- y_var:

  For `type = "dependent_ae"`, the name of the outcome variable in
  `ice_fit`. Found automatically if `ice_fit` and `cont_fit` use the
  same name.

- n_quad:

  For `type = "dependent_ae"`, the number of points for numerical
  integration.

## Value

An object of class `two_part_responder`, with methods for
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html) and
[`summary()`](https://rdrr.io/r/base/summary.html).

## Details

There are two ways to combine the models:

- `type = "ltfu"`: for events after which the outcome is missing or no
  longer relevant, such as rescue medication or dropout. Fit `cont_fit`
  to the patients **without** the event.

- `type = "dependent_ae"`: for events that are related to the outcome
  itself, such as hypoglycemia when blood sugar gets too low. The
  outcome must be known for everyone. Fit `cont_fit` to **all** patients
  and include the outcome as a predictor in `ice_fit`.

With event \\D\\ and outcome \\Y\\, the success probability is computed
as \$\$P(D = 0 \mid x)\\ P(Y \le c \mid D = 0, x)\$\$ for `"ltfu"` and
as \$\$\int\_{-\infty}^c P(D = 0 \mid Y = y, x)\\ dF(y \mid x)\$\$ for
`"dependent_ae"`.

If success means being *above* a cutoff, reverse the sign of the outcome
in both models and use the negative cutoff.

## Limitations

- Clustered standard errors, with `vcov = ~site` in
  [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html),
  need an `ice_fit` from [`glm()`](https://rdrr.io/r/stats/glm.html) and
  the cluster variable in the data of both models.

- Avoid `type = "dependent_ae"` with a `cont_fit` that uses a `window`.

## See also

[`vignette("composite-endpoints")`](https://scjohannes.github.io/cppo/articles/composite-endpoints.md)
for a worked example,
[`vignette("intercurrent-events")`](https://scjohannes.github.io/cppo/articles/intercurrent-events.md)
for an illustrated explanation,
[`vignette("composite-theory")`](https://scjohannes.github.io/cppo/articles/composite-theory.md)
for derivations.

## Examples

``` r
# Success: HbA1c of 7.0 or lower without rescue medication
event <- glm(rescue ~ arm + baseline, family = binomial, data = diabetes_trial)
outcome <- cppo(
  hba1c ~ arm + baseline,
  data = subset(diabetes_trial, rescue == 0),
  cutoff = 7
)
success <- two_part_responder(event, outcome, type = "ltfu")

if (requireNamespace("marginaleffects", quietly = TRUE)) {
  marginaleffects::avg_comparisons(success, variables = "arm")
}
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.124     0.0291 4.25   <0.001 15.5 0.0666  0.181
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
#> 

# Success: HbA1c of 7.0 or lower without hypoglycemia
event <- glm(hypo ~ arm + baseline + hba1c, family = binomial, data = diabetes_trial)
outcome <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
success <- two_part_responder(event, outcome, type = "dependent_ae")

if (requireNamespace("marginaleffects", quietly = TRUE)) {
  marginaleffects::avg_comparisons(success, variables = "arm")
}
#> 
#>  Estimate Std. Error    z Pr(>|z|)   S  2.5 % 97.5 %
#>    0.0736     0.0281 2.62  0.00874 6.8 0.0186  0.129
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
#> 
```
