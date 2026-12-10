# Check a risk difference against the observed responders

Compares the risk difference from a
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) or
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
model with one that is corrected to fit the observed yes/no responses.
If the two differ by much more than chance would explain, the model is
probably wrong at the cutoff.

## Usage

``` r
tmle_responder(
  object,
  trt,
  cutoff = object$cutoff,
  data = NULL,
  ice_var = NULL,
  ps_fit = NULL
)
```

## Arguments

- object:

  A fitted
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) or
  [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  model.

- trt:

  Name of the treatment variable, which must have two values. The second
  level is compared with the first.

- cutoff:

  The cutoff. By default, the one used in `object`.

- data:

  The data to use. By default, the data `object` was fitted to.

- ice_var:

  Name of the event variable (1 = event) for composite endpoints. Found
  automatically for
  [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  models.

- ps_fit:

  For observational studies, a model for the probability of treatment
  given covariates, such as `glm(treated ~ age, family = binomial)`. Not
  needed in randomized trials with a constant allocation ratio.

## Value

An object of class `tmle_responder`. Its most useful elements are
`rd_tmle`, `se_tmle`, `ci_lower` and `ci_upper` (the corrected risk
difference with its 95% confidence interval), `rd_plugin` (the estimate
from `object`) and `diff_vs_plugin` (corrected minus original).

## Details

The corrected estimate does not rely on proportional odds. In exchange,
it loses the precision gained from the measured values and is about as
precise as a logistic regression. Treat it as a check and not as a
replacement.

The method is targeted maximum likelihood estimation (TMLE, van der Laan
and Rubin 2006) with one logistic update per treatment arm. In a
randomized trial without missing outcomes, the corrected estimate is
consistent even if `object` is misspecified. Its standard error assumes
independent patients. With `ps_fit`, it is consistent if either `object`
or `ps_fit` is correct.

As a rough guide to the size of chance differences, the standard error
of the difference is about `sqrt(se_tmle^2 - se_model^2)`, where
`se_model` comes from
[`marginaleffects::avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html).

Every patient must be known to be a responder or not. The function stops
if a censored outcome could lie on either side of the cutoff.

## References

van der Laan MJ, Rubin D (2006). Targeted maximum likelihood learning.
*International Journal of Biostatistics* 2(1).
[doi:10.2202/1557-4679.1043](https://doi.org/10.2202/1557-4679.1043)

## See also

[`vignette("composite-endpoints")`](https://scjohannes.github.io/cppo/articles/composite-endpoints.md),
[`vignette("composite-theory")`](https://scjohannes.github.io/cppo/articles/composite-theory.md)

## Examples

``` r
# One odds ratio fits HbA1c well ...
fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
tmle_responder(fit, trt = "arm")
#> TMLE Responder Sensitivity Check (1-step logistic fluctuation)
#> Treatment: arm (drug vs control) | Cutoff: 7 | n: 500 | PS: empirical (RCT)
#> 
#>          Estimator P(S=1|A=1) P(S=1|A=0)     RD      SE  CI_low CI_high
#>  TMLE (fluctuated)     0.3628     0.2405 0.1223 0.03954 0.04481  0.1998
#>     Plug-in g-comp     0.3668     0.2270 0.1399      NA      NA      NA
#> 
#> Difference (TMLE - plug-in): -0.0175 | EIF score residual: 9.92e-18
#> Note: TMLE uses only responder status at cutoff = 7, so it lacks the precision from continuous-Y borrowing.
#> A gap well beyond sampling noise suggests that the model is biased there.

# ... but not fasting glucose, where the gap is larger
fit <- cppo(glucose ~ arm + baseline, data = diabetes_trial, cutoff = 7)
tmle_responder(fit, trt = "arm")
#> TMLE Responder Sensitivity Check (1-step logistic fluctuation)
#> Treatment: arm (drug vs control) | Cutoff: 7 | n: 500 | PS: empirical (RCT)
#> 
#>          Estimator P(S=1|A=1) P(S=1|A=0)     RD      SE  CI_low CI_high
#>  TMLE (fluctuated)     0.3310     0.1964 0.1346 0.03828 0.05959  0.2096
#>     Plug-in g-comp     0.3478     0.1676 0.1802      NA      NA      NA
#> 
#> Difference (TMLE - plug-in): -0.0456 | EIF score residual: 4.29e-16
#> Note: TMLE uses only responder status at cutoff = 7, so it lacks the precision from continuous-Y borrowing.
#> A gap well beyond sampling noise suggests that the model is biased there.
```
