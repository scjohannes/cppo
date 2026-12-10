# Composite endpoints

In many trials, reaching the target is not enough. A patient whose HbA1c
fell below 7.0% because a second drug was added has not succeeded on the
study drug. Neither has one who got there at the price of repeated
hypoglycemia. So success is defined as *on target and without the
event*.

The usual analysis codes this as yes or no and runs a logistic
regression. That is valid, but it discards the measured values again.
Here you will combine a model for the event with a `cppo` model for the
measurement and get the success rate from both.

The page assumes you have read [Get started with
cppo](https://scjohannes.github.io/cppo/articles/cppo.md).

## First, what kind of event is it?

There are two ways to put the models together. Which one to use depends
on a question about your event:

> **Is the measurement still meaningful in patients who had the event?**

|  | Example | Approach |
|----|----|----|
| **No.** After the event the value is missing, or no longer reflects the study drug. | Rescue medication, dropout, death | `"ltfu"`: model the measurement in patients *without* the event |
| **Yes.** Everybody is measured, and the value means the same with or without the event. | Hypoglycemia when lowering blood sugar, bleeding when thinning blood | `"dependent_ae"`: model the measurement in *everybody*, and the event given the measurement |

The argument values are short for “loss to follow-up” and “dependent
adverse event”. Do not read too much into the names. The question above
is what counts.

**Always write out `type`, and check which patients went into each
model.** The function cannot tell whether they match your event. A
mismatch gives a wrong result without a warning.

## Rescue medication

``` r

library(cppo)
library(marginaleffects)

with(diabetes_trial, tapply(rescue, arm, mean))
#> control    drug 
#>   0.152   0.096
```

More patients needed rescue medication on control than on the drug.
Success means an HbA1c of 7.0% or lower *and* no rescue medication. It
takes two things to succeed:

1.  avoid rescue medication, and
2.  having avoided it, reach the target.

Each step gets its own model. The first is an ordinary logistic
regression in all patients, with the event coded as 1. The second is a
`cppo` model in the patients who did not have the event:

``` r

event_model <- glm(rescue ~ arm + baseline, family = binomial, data = diabetes_trial)

outcome_model <- cppo(
  hba1c ~ arm + baseline,
  data = subset(diabetes_trial, rescue == 0),
  cutoff = 7
)
```

[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
puts them together. For each patient it multiplies the two
probabilities:

``` r

success <- two_part_responder(event_model, outcome_model, type = "ltfu")

avg_predictions(success, variables = "arm")
#> 
#>      arm Estimate Std. Error     z Pr(>|z|)     S 2.5 % 97.5 %
#>  control    0.202     0.0207  9.74   <0.001  72.1 0.161  0.242
#>  drug       0.325     0.0249 13.07   <0.001 127.3 0.277  0.374
#> 
#> Type: response
avg_comparisons(success, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.124     0.0291 4.25   <0.001 15.5 0.0666  0.181
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The result covers **all 500 randomized patients**, even though the
second model saw only those without rescue medication. The uncertainty
of both models is included.

For comparison, logistic regression on the yes/no endpoint:

``` r

diabetes_trial$success <- with(diabetes_trial, as.integer(hba1c <= 7 & rescue == 0))

avg_comparisons(
  glm(success ~ arm + baseline, family = binomial, data = diabetes_trial),
  variables = "arm"
)
#> 
#>  Estimate Std. Error   z Pr(>|z|)   S  2.5 % 97.5 %
#>     0.103      0.038 2.7  0.00687 7.2 0.0283  0.177
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

Both answer the same question. The standard error is 2.9 points instead
of 3.8.

**Do not stop at the second model.** On its own, `outcome_model`
compares patients who did well enough to avoid rescue medication. That
is no longer a randomized comparison, and it ignores the patients the
drug kept off rescue medication.

### Dropout

If leaving the study counts as failure, the same recipe applies. The
outcome of those who left can be missing, because it is never used. With
`trial` standing for your own data:

``` r

trial$failed <- as.integer(trial$rescue == 1 | is.na(trial$hba1c))

event_model <- glm(failed ~ arm + baseline, family = binomial, data = trial)
outcome_model <- cppo(hba1c ~ arm + baseline, data = subset(trial, failed == 0), cutoff = 7)

success <- two_part_responder(event_model, outcome_model, type = "ltfu")
avg_comparisons(success, variables = "arm")
```

As the first line shows, several events can be merged into one. And note
what this does: it *defines* dropouts as failures. If you wonder how
they would have fared had they stayed, that is a question about missing
data, and a different one.

## Hypoglycemia

Now define success as an HbA1c of 7.0% or lower without a hypoglycemic
event. This is a different kind of problem:

``` r

# How often did the event occur, below and above the target?
with(diabetes_trial, tapply(hypo, list(arm = arm, on_target = hba1c <= 7), mean))
#>          on_target
#> arm         FALSE    TRUE
#>   control 0.04211 0.08333
#>   drug    0.05660 0.28571
```

The event is more common in patients who reach the target, above all on
the drug. And the drug brings more patients to the target. Benefit and
harm are tied together, and the analysis has to respect that.

HbA1c was measured in everyone and means the same with or without the
event. So the `cppo` model uses all patients, and the event model
includes HbA1c as a predictor:

``` r

event_model <- glm(hypo ~ arm + baseline + hba1c, family = binomial, data = diabetes_trial)
outcome_model <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)

success <- two_part_responder(event_model, outcome_model, type = "dependent_ae")

avg_comparisons(success, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)   S  2.5 % 97.5 %
#>    0.0736     0.0281 2.62  0.00874 6.8 0.0186  0.129
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

For each patient, the function goes through all HbA1c values up to 7.0,
takes the chance of no event at each, and averages them according to how
likely each value is.

Without the safety requirement, the drug’s advantage was 14.0 points.
With it, 7.4 points remain. Had we ignored the link and simply
multiplied the chance of reaching the target by the overall chance of no
event, we would have got 9.5 points, because that calculation spreads
the events evenly over patients when they are in fact concentrated among
those on target.

### How much depends on the models?

More than with rescue medication. The table above suggests that HbA1c
matters more for the event on the drug than on control. Here is a model
that allows for this, and the logistic regression on the yes/no
endpoint:

``` r

event_model_2 <- glm(hypo ~ arm * hba1c + baseline, family = binomial, data = diabetes_trial)
success_2 <- two_part_responder(event_model_2, outcome_model, type = "dependent_ae")
avg_comparisons(success_2, variables = "arm")
#> 
#>  Estimate Std. Error z Pr(>|z|)   S   2.5 % 97.5 %
#>    0.0585     0.0293 2   0.0459 4.4 0.00107  0.116
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control

diabetes_trial$safe_success <- with(diabetes_trial, as.integer(hba1c <= 7 & hypo == 0))
avg_comparisons(
  glm(safe_success ~ arm + baseline, family = binomial, data = diabetes_trial),
  variables = "arm"
)
#> 
#>  Estimate Std. Error    z Pr(>|z|)   S   2.5 % 97.5 %
#>    0.0387     0.0375 1.03    0.302 1.7 -0.0348  0.112
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The estimates are 7.4, 5.8 and 3.9 points. The first two intervals
exclude zero, the second only just, and the third does not. A reader of
your paper should see all three. Which one is the main result, including
the exact event model, has to be settled in the protocol.

## Check against the observed successes

Both approaches rely on models. The observed yes/no successes do not, so
they make a useful cross-check.
[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
takes the model-based estimate and corrects it until it agrees with the
observed success rate in each arm:

``` r

check <- tmle_responder(success, trt = "arm")
check
#> TMLE Responder Sensitivity Check (1-step logistic fluctuation)
#> Treatment: arm (drug vs control) | Cutoff: 7 | n: 500 | PS: empirical (RCT)
#> 
#>          Estimator P(S=1|A=1) P(S=1|A=0)     RD     SE  CI_low CI_high
#>  TMLE (fluctuated)      0.259      0.221 0.0383 0.0376 -0.0353   0.112
#>     Plug-in g-comp      0.269      0.195 0.0736     NA      NA      NA
#> 
#> Difference (TMLE - plug-in): -0.035 | EIF score residual: -1.29e-15
#> Note: TMLE uses only responder status at cutoff = 7, so it lacks the precision from continuous-Y borrowing.
#> A gap well beyond sampling noise suggests that the model is biased there.
```

The first row is the corrected estimate and the second the model-based
one from before. `RD` is the risk difference, and `A=1` stands for the
drug. You can ignore the rest of the output.

The corrected estimate is about as imprecise as logistic regression, so
it is not a replacement. What matters is the gap between the two: -3.5
points here. Is that a lot? As a rough yardstick, the gap has a standard
error of

``` r

main <- avg_comparisons(success, variables = "arm")
sqrt(check$se_tmle^2 - main$std.error^2)
#> [1] 0.02497
```

So this gap is about 1.4 times its standard error, which chance can
easily produce. Twice or more would be a reason to go back to the
models. In these simulated data, the true difference is 6.3 points,
between the two estimates and closer to the model-based one.

**A smaller gap does not prove the models right.** With a few hundred
patients, the check can miss errors of several points. For
[glucose](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md),
where we know that the default model is wrong, the gap is 4.6 points but
only 1.7 standard errors. So also ask whether the gap would matter
clinically.

## Choosing the analysis

- **Settle the definition first.** Which events count as failure is a
  clinical decision that belongs in the protocol. In the language of the
  ICH E9(R1) guideline on estimands, this page is about the *composite
  strategy* for intercurrent events.
- **If both approaches are possible**, because everyone was measured and
  the values remain meaningful, both estimate the same quantity, and
  each is valid if its own two models fit. `"dependent_ae"` uses more
  data. `"ltfu"` needs no model of how the event depends on the
  measurement.
- **If the event is rare**, keep the event model small. A common rule is
  to have at least ten events per coefficient.
- **If only one or two patients had the event**, use the logistic
  regression on the yes/no endpoint, or a simple comparison of
  proportions.

## Good to know

- The combined model works with
  [`avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
  and
  [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html),
  including risk ratios and subgroups.
- `non_po` works in the outcome model for both types. `window` works
  with `"ltfu"`. Avoid it with `"dependent_ae"`, where the model needs
  to know the actual low values.
- **If success means being *above* a cutoff**, reverse the sign first.
  Create `neg_y <- -y`, use it in both models, and set `cutoff = -c`.
- Standard errors that allow for patients being clustered within
  hospitals are not available for combined models. Asking
  [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
  for `vcov = ~site` currently returns the ordinary standard errors
  *without a warning*.
- Derivations are in [Composite endpoints:
  theory](https://scjohannes.github.io/cppo/articles/composite-theory.md).
