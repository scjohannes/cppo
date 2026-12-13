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
cutoff, by arm, with the true curves as dashed lines. The two curves
coincide below about 6.2 mmol/L and separate more and more above it,
with the drug curve higher. The observed curves follow the true ones
closely.](varying-odds-ratios_files/figure-html/ecdf-1.png)

The gap is small at low cutoffs and wide at high ones. We simulated the
drug to lower high glucose and to leave low glucose alone. The picture
alone cannot show that, because such curves always meet at 0% and at
100%. The check further down can.

Here is what logistic regression and the default
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) models
make of it:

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

``` r

fit_po_b <- bcppo(
  glucose ~ arm + baseline,
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 10
)

avg_comparisons(fit_po_b, variables = "arm")
#> 
#>  Estimate 2.5 % 97.5 %
#>     0.179 0.123  0.233
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The two disagree: 13.5 against 18.0 percentage points (and Bayesian
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) with a
single odds ratio agrees with
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md), because
both share the same proportional odds assumption). The proportional odds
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
  geom_hline(yintercept = exp(-coef(fit_po)["armdrug"]), color = "#257de0", linewidth = 1) +
  labs(subtitle = "Points: separate logistic regressions. Line: cppo with one odds ratio.")
```

![Odds ratios for drug versus control from logistic regressions at six
glucose cutoffs. They rise steadily from around 1 at the lowest cutoffs
to about 6 at a cutoff of 10. The single cppo odds ratio is a horizontal
line that passes above the points on the left and below those on the
right. A dashed line shows the true odds ratio: 1 up to 6.2, then rising
to about 5 at 10. The points scatter around
it.](varying-odds-ratios_files/figure-html/check-plot-1.png)

The dashed line is the true odds ratio, which we know because the data
are simulated. The drug leaves glucose below 6.2 alone and shrinks the
distance above 6.2 by 38%. So the true odds ratio is 1 up to 6.2, and
from there it rises, to 1.9 at the target and 4.7 at 10 mmol/L.

On the HbA1c outcome, the points scattered around the line. Here they
climb. Look for a trend rather than for single points off the line:
neighboring points are based on mostly the same patients, so they move
together, and the ones at the ends are always noisy.

## Let the odds ratio vary

Name the treatment in `non_po` (“not proportional odds”) and its odds
ratio is allowed to change smoothly with the cutoff. The same argument
works in both
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md):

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

``` r

fit_npo_b <- bcppo(
  glucose ~ arm + baseline,
  non_po = ~arm,
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 11
)
#> Warning: `bcppo()` encountered 1 divergent transition(s) after warmup. Consider
#> increasing `adapt_delta` (e.g., `adapt_delta = 0.95` or `0.99`) or reducing `df`.

avg_comparisons(fit_npo_b, variables = "arm")
#> 
#>  Estimate 2.5 % 97.5 %
#>     0.132 0.062  0.201
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The frequentist estimate is now 13.4 points, next to the logistic
regression, and the Bayesian posterior estimate and 95% credible
interval agree closely while also propagating uncertainty in how much
the odds ratio varies across cutoffs. The frequentist standard error is
3.4, between that of the default model (2.8) and that of logistic
regression (3.8). That is the trade: more flexibility, less borrowing
between cutoffs, less of a gain in precision.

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
10, close to the points from the separate logistic regressions and close
to the dashed true
curve.](varying-odds-ratios_files/figure-html/or-curve-figure-1.png)

The curve follows the trend in the points without chasing each one. It
puts the odds ratio at 2.1 at the target and at 5.3 at 10 mmol/L, where
the true values are 1.9 and 4.7. Below 6.2, it does not quite come down
to the true value of 1. The penalty pulls the curve toward a single odds
ratio, and with few patients below 6.2 there is little to pull against.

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
with `non_po_sp` — in either
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) or
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md):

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

``` r

fit_fixed_b <- bcppo(
  glucose ~ arm + baseline,
  non_po = ~arm,
  non_po_sp = 2,
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 12
)

avg_comparisons(fit_fixed_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.126 0.0587  0.193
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

### Controlling non-PO shrinkage with priors

When `non_po_sp` is left at `NULL`,
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
estimates the non-PO deviation scale $`\tau = 1 / \sqrt{\lambda}`$ from
the data under a hierarchical prior controlled by
`bcppo_priors(npo_sd = ..., npo_df = ...)`:

- **Default (`npo_sd = 1.0, npo_df = Inf`)**: a half-Normal(0, 1) prior
  on $`\tau`$. It allows substantial departures from proportional odds
  when the data support them while reining in extreme excursions in
  sparse tails.
- **Tighter `npo_sd` (e.g., `0.1`)**: expresses stronger prior belief in
  proportional odds, pulling $`\tau`$ toward zero and shifting the risk
  difference closer to the strict proportional odds fit.
- **Larger `npo_sd` or finite `npo_df` (e.g.,
  `npo_sd = 1.5, npo_df = 3`)**: a heavier-tailed half-Student-t prior
  that permits sharper changes in the odds ratio across cutoffs.

Compare these prior choices on fasting glucose:

``` r

fit_npo_tight <- bcppo(
  glucose ~ arm + baseline,
  non_po = ~arm,
  data = diabetes_trial,
  cutoff = 7,
  priors = bcppo_priors(npo_sd = 0.1),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 13
)

fit_npo_loose <- bcppo(
  glucose ~ arm + baseline,
  non_po = ~arm,
  data = diabetes_trial,
  cutoff = 7,
  priors = bcppo_priors(npo_sd = 1.5, npo_df = 3),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  adapt_delta = 0.95,
  seed = 14
)

bayes_row <- function(label, fit) {
  a <- avg_comparisons(fit, variables = "arm")
  tau_val <- if (length(fit$taus) > 0) sprintf("%.2f", fit$taus[1]) else "0 (PO)"
  data.frame(
    Specification = label,
    RD = paste(pp(a$estimate), "points"),
    CrI = paste(pp(a$conf.low), "to", pp(a$conf.high)),
    Tau = tau_val
  )
}

knitr::kable(
  rbind(
    bayes_row("Strict PO (no non_po)", fit_po_b),
    bayes_row("Tight prior: npo_sd = 0.1", fit_npo_tight),
    bayes_row("Default prior: npo_sd = 1.0", fit_npo_b),
    bayes_row("Heavy-tailed: npo_sd = 1.5, npo_df = 3", fit_npo_loose),
    bayes_row("Fixed weak penalty: non_po_sp = 2", fit_fixed_b)
  ),
  col.names = c("Bayesian specification", "Risk difference", "95% CrI", "Mean tau")
)
```

| Bayesian specification | Risk difference | 95% CrI | Mean tau |
|:---|:---|:---|:---|
| Strict PO (no non_po) | 17.9 points | 12.3 to 23.3 | 0 (PO) |
| Tight prior: npo_sd = 0.1 | 14.6 points | 8.0 to 20.7 | 0.16 |
| Default prior: npo_sd = 1.0 | 13.2 points | 6.2 to 20.1 | 0.38 |
| Heavy-tailed: npo_sd = 1.5, npo_df = 3 | 13.2 points | 6.8 to 19.8 | 0.38 |
| Fixed weak penalty: non_po_sp = 2 | 12.6 points | 5.9 to 19.3 | 0.71 |

Tightening `npo_sd` shrinks $`\tau`$ and pulls the estimate partway back
toward strict proportional odds; the default `npo_sd = 1.0` and
heavier-tailed `npo_df = 3` priors let the data bend the odds-ratio
curve freely toward the true effect of 12 points. See [Bayesian model
and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)
([`vignette("bayesian-model")`](https://scjohannes.github.io/cppo/articles/bayesian-model.md))
for the exact penalty and prior parameterization.

## Look only near the target

The second approach is to ignore what happens far away. A `window` keeps
exact values inside a range around the target. Beyond it, the model only
uses the fact that a patient was below or above the range.

### What the model sees

It helps when the trouble is confined to a tail. To show this, go back
to HbA1c, where one odds ratio works well, and spoil it. Suppose the
drug had badly harmed the sickest patients, adding 3 points to every
HbA1c above 8 in the drug arm. Nobody crosses the target of 7.0 because
of this, so the effect *at the target* is untouched.

``` r

spoiled <- diabetes_trial
harmed <- spoiled$arm == "drug" & spoiled$hba1c > 8
spoiled$hba1c[harmed] <- spoiled$hba1c[harmed] + 3
```

Here is every patient, before and after, as the model sees them with and
without a window from 6 to 8:

![Dot plots of HbA1c by arm in four panels: original and spoiled data,
each with exact values and with a window from 6 to 8. In the spoiled
data the drug patients above 8 move far to the right, up to about 15.
With the window, all patients above 8 are stacked at the right edge of
the shaded window and all patients below 6 at its left edge, so the
original and spoiled data look the
same.](varying-odds-ratios_files/figure-html/window-strip-1.png)

With exact values, the harm is plain to see. With the window, every
patient above 8 sits at the edge, and the two data sets look alike. The
estimates agree with this:

``` r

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
above 8 counts as “above 8” whether the value is 9 or 12. The true
difference is 12.8 points.

[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
behaves the exact same way with `window = c(6, 8)`:

``` r

fit_win_orig_b <- bcppo(
  hba1c ~ arm + baseline,
  data = diabetes_trial,
  cutoff = 7,
  window = c(6, 8),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 15
)

fit_win_spoiled_b <- bcppo(
  hba1c ~ arm + baseline,
  data = spoiled,
  cutoff = 7,
  window = c(6, 8),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 15
)

avg_comparisons(fit_win_orig_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.139 0.0805  0.202
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
avg_comparisons(fit_win_spoiled_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.139 0.0805  0.202
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

**That is right for the question about the target, and only for that.**
Harm in the sickest patients is a finding in itself. Always look at the
whole distribution in each arm, and report what you see.

### Where the window ends matters

The window protects only against what happens outside it. Here the lower
end stays at 6 and the upper end moves from 7.5 to 10:

![Estimated risk difference with 95 percent confidence interval against
the upper end of the window, for the original and the spoiled data. For
the original data the estimates stay between 13.6 and 14.1 points. For
the spoiled data they are the same while the window ends at 8 or lower,
then fall to about 9 points as the window reaches 10, close to the 8.5
points without a window. A dashed line marks the truth at 12.8
points.](varying-odds-ratios_files/figure-html/window-sweep-1.png)

While the window ends at 8 or lower, the harm does not reach the model.
Once the window reaches into the harmed range, the estimate slides
toward the one without a window. So the window has to end before the
trouble starts. You cannot know where that is from the data at hand,
which is why the window has to be chosen in advance, on clinical
grounds.

### A window cannot fix a change at the target

For glucose, the odds ratio changes right through the target. A narrower
window reduces the problem only slowly, and makes the estimate less
precise:

![Estimated risk difference for glucose with 95 percent confidence
intervals, for four windows from none to 6.5 to 7.5, with one odds ratio
and with non_po. With one odds ratio, the estimate falls from 18 to 15
points as the window narrows, still above the truth of 12. With non_po
it stays near 14 points. The intervals widen as the window
narrows.](varying-odds-ratios_files/figure-html/window-glucose-1.png)

With one odds ratio, the estimate falls from 18.0 to 15.0 points as the
window narrows, still above the true 12.0. Its standard error rises from
2.8 to 3.2 points. With `non_po`, the estimate stays between 13.4 and
14.5 points with any of these windows.

### What else to know

- **It costs precision**, because exact values outside the window are no
  longer used.
- **It cannot answer questions about cutoffs outside the window.** These
  return `NA`, with a warning, and means are not available:

``` r

fit_win <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7, window = c(6, 8))
predict(fit_win, newdata = diabetes_trial[1, ], cutoff = c(6.5, 7, 9))
#> Warning: Requested `cutoff` value(s) outside the fitted window [6, 8] are
#> unidentified and returned as NA.
#>       y=6.5  y=7.0 y=9.0
#> [1,] 0.0531 0.2325    NA
```

- **Choose the window on clinical grounds** and wide enough to hold a
  good share of the patients, say half or more.
- **You can combine it with `non_po`**, for trouble both near and far
  from the target.

## Which one should I use?

| Situation | Use | What you get |
|:---|:---|:---|
| You have good reason to expect a similar odds ratio throughout | the default | Most precise, but biased if you are wrong |
| You are unsure, or the effect plausibly depends on severity | `non_po = ~arm` | Good precision, adapts to the data, but can stay too close to one odds ratio |
| You want little bias whatever the odds ratio does | `non_po = ~arm, non_po_sp = 2` | Some precision, little bias |
| You only distrust values far from the target | `window = c(lower, upper)` | Good precision if the window is wide |
| You want no assumption about other cutoffs at all | logistic regression | Least precise |

In a trial, **decide before you see the outcome data** and write the
choice into the protocol. Picking whichever model gives the more
convincing result makes the confidence interval meaningless, and so does
testing for proportional odds first and choosing the model on the basis
of the test. Small studies have little chance of detecting a violation
that matters.

In our [simulation
study](https://scjohannes.github.io/cppo/articles/simulation-study.md),
`non_po = ~arm, non_po_sp = 2` was the only `cppo` model with reliable
confidence intervals in every scenario, and it was still more precise
than logistic regression.

Always report the logistic regression as well. If the two results differ
by [more than chance would
explain](https://scjohannes.github.io/cppo/articles/planning-and-reporting.html#the-result-differs-a-lot-from-logistic-regression),
find out why before you believe the narrower one.

## Good to know

- `non_po` accepts any covariate: `non_po = ~ arm + baseline`.
- With `non_po`, the coefficient `armdrug` in
  [`summary()`](https://rdrr.io/r/base/summary.html) is the log odds
  ratio (for higher values) *at the cutoff*.
- Do not use [`AIC()`](https://rdrr.io/r/stats/AIC.html) to choose
  between one odds ratio and `non_po`. It favors `non_po` too often.
- `non_po`, `non_po_sp`, and `window` all work identically in
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md);
  prior shrinkage on `non_po` terms is controlled via
  `bcppo_priors(npo_sd = ..., npo_df = ...)`, documented in [Bayesian
  model and
  sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md).
- How the penalty works, with an interactive illustration: [Penalties
  and
  inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md).
