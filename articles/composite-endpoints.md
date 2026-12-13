# Composite endpoints

In many trials, reaching the target is not enough. A patient whose HbA1c
fell below 7.0% because a second drug was added has not succeeded on the
study drug. Neither has one who got there at the price of repeated
hypoglycemia. So success is defined as *on target and without the
event*.

The usual analysis codes this as yes or no and runs a logistic
regression. That is valid, but it discards the measured values again.
Here you will combine a model for the event with a
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) or
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) model
for the measurement and get the success rate from both.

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
model.** The function stops or warns if the models clearly do not fit
the type, but it cannot catch every mistake.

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

### Bayesian composite analysis with `bcppo()`

For a Bayesian composite analysis, fit
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) to the
conditional continuous outcome (in patients without rescue) and combine
its posterior draws with a conjugate Beta posterior for the probability
of avoiding rescue in each arm.

``` r

no_rescue <- subset(diabetes_trial, rescue == 0)

outcome_model_b <- bcppo(
  hba1c ~ arm + baseline,
  data = no_rescue,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 7
)

# Posterior draws of P(HbA1c <= 7 | no rescue, arm, baseline) averaged over patients
# without rescue under each treatment assignment
d_ctrl <- transform(no_rescue, arm = factor("control", levels = levels(arm)))
d_drug <- transform(no_rescue, arm = factor("drug", levels = levels(arm)))

p_cond_ctrl <- rowMeans(predict(outcome_model_b, newdata = d_ctrl, type = "cdf", summary = FALSE))
p_cond_drug <- rowMeans(predict(outcome_model_b, newdata = d_drug, type = "cdf", summary = FALSE))

# Conjugate Beta(1, 1) posterior for P(no rescue | arm)
S <- length(p_cond_ctrl)
n_ctrl <- sum(diabetes_trial$arm == "control")
nr_ctrl <- sum(diabetes_trial$arm == "control" & diabetes_trial$rescue == 0)
n_drug <- sum(diabetes_trial$arm == "drug")
nr_drug <- sum(diabetes_trial$arm == "drug" & diabetes_trial$rescue == 0)

set.seed(7)
p_no_rescue_ctrl <- rbeta(S, 1 + nr_ctrl, 1 + n_ctrl - nr_ctrl)
p_no_rescue_drug <- rbeta(S, 1 + nr_drug, 1 + n_drug - nr_drug)

# Full Bayesian composite response probabilities and risk difference
p_comp_ctrl <- p_no_rescue_ctrl * p_cond_ctrl
p_comp_drug <- p_no_rescue_drug * p_cond_drug
rd_comp <- p_comp_drug - p_comp_ctrl

rbind(
  control = c(mean = mean(p_comp_ctrl), quantile(p_comp_ctrl, c(0.025, 0.975))),
  drug    = c(mean = mean(p_comp_drug), quantile(p_comp_drug, c(0.025, 0.975))),
  diff    = c(mean = mean(rd_comp),     quantile(rd_comp,     c(0.025, 0.975)))
)
#>           mean    2.5%  97.5%
#> control 0.1996 0.16092 0.2416
#> drug    0.3271 0.28146 0.3768
#> diff    0.1275 0.07348 0.1805
mean(rd_comp > 0)
#> [1] 1
```

Because every posterior draw multiplies a draw of
$`P(\text{no rescue} \mid \text{arm})`$ by a draw of
$`P(\text{HbA1c} \le 7 \mid \text{no rescue}, \text{arm})`$, the
uncertainty from both components propagates directly into the composite
risk difference and its 95% credible interval. The estimate and interval
closely track
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
above. If the event rate depends strongly on covariates (or for a
`"dependent_ae"` event), you can replace the Beta draws with posterior
probability draws from a Bayesian logistic regression and multiply the
patient-level draw matrices draw by draw.

#### Customizing priors for the composite analysis

Both pieces of the Bayesian composite analysis accept explicit priors.
Pass
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)
to [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) for
the continuous outcome component—for example, a skeptical prior on the
treatment log-odds ratio (`armdrug ~ Normal(0, 1)`) and tighter baseline
spline scale—and adjust the Beta prior counts for the rescue-free rate
(for instance, `Beta(8, 2)`, centered at 80% rescue-free with the weight
of 10 patients):

``` r

priors_comp <- bcppo_priors(
  beta_prior = list(armdrug = c(0, 1.0)),
  eta_sd = 1.5
)

outcome_model_b2 <- bcppo(
  hba1c ~ arm + baseline,
  data = no_rescue,
  cutoff = 7,
  priors = priors_comp,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 7
)

p_cond_ctrl2 <- rowMeans(predict(outcome_model_b2, newdata = d_ctrl, type = "cdf", summary = FALSE))
p_cond_drug2 <- rowMeans(predict(outcome_model_b2, newdata = d_drug, type = "cdf", summary = FALSE))

set.seed(7)
p_nr_ctrl2 <- rbeta(S, 8 + nr_ctrl, 2 + n_ctrl - nr_ctrl)
p_nr_drug2 <- rbeta(S, 8 + nr_drug, 2 + n_drug - nr_drug)

rd_comp2 <- p_nr_drug2 * p_cond_drug2 - p_nr_ctrl2 * p_cond_ctrl2
c(mean = mean(rd_comp2), quantile(rd_comp2, c(0.025, 0.975)))
#>    mean    2.5%   97.5% 
#> 0.12372 0.06882 0.18128
```

See [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)
for the full list of
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)
options.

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

Both approaches rely on models. The logistic regression on the yes/no
endpoint relies on much less: in a randomized trial, its estimate is
right on average in large samples even if its model is not. That makes
it a good check.

For hypoglycemia, the two-part model gave 7.4 points and the logistic
regression 3.9, a gap of 3.5 points. Is that a lot? As a rough
yardstick, the gap has a standard error of

``` r

two_part <- avg_comparisons(success, variables = "arm")
logistic <- avg_comparisons(
  glm(safe_success ~ arm + baseline, family = binomial, data = diabetes_trial),
  variables = "arm"
)
sqrt(logistic$std.error^2 - two_part$std.error^2)
#> [1] 0.02494
```

So this gap is about 1.4 times its standard error, which chance can
easily produce. Twice or more would be a reason to go back to the
models. In these simulated data, the true difference is 6.3 points,
between the two estimates and closer to the two-part model.

**A small gap does not prove the models right.** With a few hundred
patients, the check can miss errors of several points. For
[glucose](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md),
where we know that the default model is wrong, the gap is 4.6 points but
only 1.8 standard errors. So also ask whether the gap would matter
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
- To allow for patients being clustered within hospitals, use
  `avg_comparisons(success, variables = "arm", vcov = ~site)`, as for a
  single model. The event model has to be a
  [`glm()`](https://rdrr.io/r/stats/glm.html), and the hospital has to
  be a column in the data of both models.
- [Intercurrent events in
  pictures](https://scjohannes.github.io/cppo/articles/intercurrent-events.md)
  shows how the two models are combined and why the result is unbiased.
- Derivations are in [Composite endpoints:
  theory](https://scjohannes.github.io/cppo/articles/composite-theory.md).
