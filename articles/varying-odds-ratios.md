# When the effect differs across cutoffs

By default, `cppo` describes a treatment effect with one odds ratio that
applies at every cutoff. That is often reasonable, and it is where the
extra precision comes from. But some treatments do not work that way. A
drug may bring down very high values and leave near-normal ones alone.
Then the odds ratio depends on where you draw the line, and a model that
insists on a single number can give a precise, wrong answer.

This page shows how to notice the problem and two ways to deal with it.
It assumes you have read [Get started with
cppo](https://scjohannes.github.io/cppo/articles/cppo.md).

## An outcome that breaks the assumption

The example trial also measured fasting glucose, with a target of 7.0
mmol/L or lower.

``` r

library(cppo)
library(marginaleffects)
library(ggplot2)
```

![Observed percentage of patients at or below each fasting glucose
cutoff, by arm. The two curves coincide below about 6.2 mmol/L and
separate more and more above it, with the drug curve
higher.](varying-odds-ratios_files/figure-html/ecdf-1.png)

The gap is small at low cutoffs and wide at high ones. We simulated the
drug to lower high glucose and to leave low glucose alone. The picture
alone cannot show that, because such curves always meet at 0% and at
100%. The check further down can.

Here is what logistic regression and the default `cppo` model make of
it:

``` r

diabetes_trial$responder <- as.integer(diabetes_trial$glucose <= 7)

fit_glm <- glm(responder ~ arm + baseline, family = binomial, data = diabetes_trial)
fit_po <- cppo(glucose ~ arm + baseline, data = diabetes_trial, cutoff = 7)

avg_comparisons(fit_glm, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.135      0.038 3.54   <0.001 11.3 0.0601  0.209
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
avg_comparisons(fit_po, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S 2.5 % 97.5 %
#>      0.18     0.0277 6.51   <0.001 33.6 0.126  0.235
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The two disagree: 13.5 against 18.0 percentage points. The `cppo`
interval is narrower, as before, but narrow is only useful if it is in
the right place. Because these data are simulated, we know the true
difference is about 12 points. The default model overshoots.

The reason is how the drug works. It has a large effect at high cutoffs.
A model with one odds ratio averages over all cutoffs, and so it carries
some of that large effect down to 7.0, where the real one is smaller.

## See it before you trust it

Run a logistic regression at several cutoffs and compare the odds
ratios. This is the same check as in the introduction, wrapped in a
function you can reuse:

``` r

or_by_cutoff <- function(outcome, cutoffs, data) {
  rows <- lapply(cutoffs, function(k) {
    data$below <- data[[outcome]] <= k
    m <- glm(below ~ arm + baseline, family = binomial, data = data)
    est <- coef(summary(m))["armdrug", ]
    data.frame(
      cutoff = k,
      or = exp(est[1]),
      low = exp(est[1] - 1.96 * est[2]),
      high = exp(est[1] + 1.96 * est[2])
    )
  })
  do.call(rbind, rows)
}

ors <- or_by_cutoff("glucose", c(6, 6.5, 7, 8, 9, 10), diabetes_trial)
```

``` r

p_or <- ggplot(ors, aes(cutoff, or)) +
  geom_pointrange(aes(ymin = low, ymax = high)) +
  scale_y_log10(breaks = c(0.5, 1, 2, 5, 10)) +
  labs(x = "Cutoff (fasting glucose, mmol/L)", y = "Odds ratio, drug vs control")
p_or +
  geom_hline(yintercept = exp(coef(fit_po)["armdrug"]), color = "#257de0", linewidth = 1) +
  labs(subtitle = "Points: separate logistic regressions. Line: cppo with one odds ratio.")
```

![Odds ratios for drug versus control from logistic regressions at six
glucose cutoffs. They rise steadily from around 1 at the lowest cutoffs
to about 6 at a cutoff of 10. The single cppo odds ratio is a horizontal
line that passes above the points on the left and below those on the
right.](varying-odds-ratios_files/figure-html/check-plot-1.png)

On the HbA1c outcome, the points scattered around the line. Here they
climb. Look for a trend rather than for single points off the line:
neighboring points are based on mostly the same patients, so they move
together, and the ones at the ends are always noisy.

## Let the odds ratio vary

Name the treatment in `non_po` (“not proportional odds”) and its odds
ratio is allowed to change smoothly with the cutoff:

``` r

fit_npo <- cppo(
  glucose ~ arm + baseline,
  non_po = ~arm,
  data = diabetes_trial,
  cutoff = 7
)

avg_comparisons(fit_npo, variables = "arm")
#> 
#>  Estimate Std. Error   z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.134     0.0342 3.9   <0.001 13.4 0.0665  0.201
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The estimate is now 13.4 points, next to the logistic regression. Its
standard error is 3.4, between that of the default model (2.8) and that
of logistic regression (3.8). That is the trade: more flexibility, less
borrowing between cutoffs, less of a gain in precision.

Keep the variable in the main formula as well. `non_po` adds flexibility
on top of it.

You can draw the odds ratio the model has learned. Predict the chance of
being below each cutoff for two otherwise identical patients, and
compare the odds:

``` r

grid <- seq(5.8, 10.2, by = 0.05)
two <- data.frame(arm = c("control", "drug"), baseline = 8)
log_odds <- qlogis(predict(fit_npo, newdata = two, cutoff = grid))

curve <- data.frame(cutoff = grid, or = exp(log_odds[2, ] - log_odds[1, ]))

p_or + geom_line(data = curve, color = "#257de0", linewidth = 1)
```

![The odds ratio fitted by cppo with non_po, as a curve over glucose
cutoffs. It rises smoothly from about 1.5 near 6 mmol/L to about 5 near
10, close to the points from the separate logistic
regressions.](varying-odds-ratios_files/figure-html/or-curve-1.png)

The curve follows the trend in the points without chasing each one. It
puts the odds ratio at 2.1 at the target and at 5.3 at 10 mmol/L.

### How flexible is it?

The model starts from a single odds ratio and pays a penalty for
departing from it. The size of the penalty is estimated from the data.
With a clear trend, the penalty is small and the curve bends. With no
trend, the penalty becomes so large that the curve is flat, and you get
the default model back. That is what happened with HbA1c in the
introduction.

This has a consequence worth knowing. **A flat curve does not show that
the odds ratio is constant.** It may only mean there was too little data
to tell, above all in a small study. The estimate is then pulled toward
that of the default model, and its confidence interval can be too
narrow.

If you would rather guarantee some flexibility, fix the penalty yourself
with `non_po_sp`:

``` r

fit_fixed <- cppo(
  glucose ~ arm + baseline,
  non_po = ~arm,
  non_po_sp = 2,
  data = diabetes_trial,
  cutoff = 7
)

avg_comparisons(fit_fixed, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.126     0.0352 3.58   <0.001 11.5 0.0571  0.195
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

Small values mean more flexibility. With a value around 2, the model
hardly resists a change in the odds ratio, while its curve is still kept
smooth. You are unlikely to miss a departure, but you also keep less of
the gain in precision. The value does not depend on the units of the
outcome. Why 2 is a weak penalty is explained in [Penalties and
inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md).

## Look only near the target

The second approach is to ignore what happens far away. A `window` keeps
exact values inside a range around the target. Beyond it, the model only
uses the fact that a patient was below or above the range.

It helps when the trouble is confined to a tail. To show this, go back
to HbA1c, where one odds ratio works well, and spoil it. Suppose the
drug had badly harmed the sickest patients, adding 3 points to every
HbA1c above 8 in the drug arm. Nobody crosses the target of 7.0 because
of this, so the effect *at the target* is untouched.

``` r

spoiled <- diabetes_trial
harmed <- spoiled$arm == "drug" & spoiled$hba1c > 8
spoiled$hba1c[harmed] <- spoiled$hba1c[harmed] + 3

rd <- function(data, ...) {
  fit <- cppo(hba1c ~ arm + baseline, data = data, cutoff = 7, ...)
  avg_comparisons(fit, variables = "arm")$estimate
}

data.frame(
  data = c("original", "tail spoiled"),
  full_range = c(rd(diabetes_trial), rd(spoiled)),
  window = c(rd(diabetes_trial, window = c(6, 8)), rd(spoiled, window = c(6, 8)))
)
#>           data full_range window
#> 1     original    0.13985 0.1395
#> 2 tail spoiled    0.08485 0.1395
```

The default model is thrown off by something that happened far from the
target. The model with a window does not move at all, because a patient
above 8 counts as “above 8” whether the value is 9 or 12.

**That is right for the question about the target, and only for that.**
Harm in the sickest patients is a finding in itself. Always look at the
whole distribution in each arm, and report what you see.

A window is not a cure for everything:

- **It does not help if the odds ratio changes inside the window.** For
  glucose it changes right through the target, and a window of 6 to 8
  still gives 16.4 points. That calls for `non_po`.
- **It costs precision**, because exact values outside the window are no
  longer used.
- **It cannot answer questions about cutoffs outside the window.** These
  return `NA`, and means are not available.

Choose the window on clinical grounds and wide enough to hold a good
share of the patients, say half or more. You can combine it with
`non_po`.

## Which one should I use?

| Situation | Use | What you get |
|:---|:---|:---|
| You have good reason to expect a similar odds ratio throughout | the default | Most precise, but biased if you are wrong |
| You are unsure, or the effect plausibly depends on severity | `non_po = ~arm` | Good precision, adapts to the data, but can stay too close to one odds ratio |
| The result has to hold up, as in a confirmatory trial | `non_po = ~arm, non_po_sp = 2` | Some precision, little bias |
| You only distrust values far from the target | `window = c(lower, upper)` | Good precision if the window is wide |
| You want no assumption about other cutoffs at all | logistic regression | Least precise |

In a trial, **decide before you see the outcome data** and write the
choice into the protocol. Picking whichever model gives the more
convincing result makes the confidence interval meaningless, and so does
testing for proportional odds first and choosing the model on the basis
of the test. Small studies have little chance of detecting a violation
that matters.

For a confirmatory trial, the cautious choice is logistic regression as
the main analysis, with `cppo` in support. If `cppo` is to be the main
analysis, we suggest `non_po = ~arm, non_po_sp = 2`. In our [simulation
study](https://scjohannes.github.io/cppo/articles/simulation-study.md)
it was the only `cppo` model with reliable confidence intervals in every
scenario, and it was still more precise than logistic regression.

Always report the logistic regression as well. If the two results differ
by [more than chance would
explain](https://scjohannes.github.io/cppo/articles/planning-and-reporting.html#the-result-differs-a-lot-from-logistic-regression),
find out why before you believe the narrower one.

## Good to know

- `non_po` accepts any covariate, not only treatment:
  `non_po = ~ arm + baseline`.
- With `non_po`, the coefficient `armdrug` in
  [`summary()`](https://rdrr.io/r/base/summary.html) is the log odds
  ratio *at the cutoff*, not an overall effect.
- Do not use [`AIC()`](https://rdrr.io/r/stats/AIC.html) to choose
  between one odds ratio and `non_po`. It favors `non_po` too often.
- How the penalty works, with an interactive illustration: [Penalties
  and
  inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md).
