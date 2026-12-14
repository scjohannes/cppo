# Detection limits, ranges and rounding

Laboratory results are not always numbers. An analyzer that cannot
measure below 5 reports “\<5”. A questionnaire offers “10 to 20”. A
device rounds to the nearest whole number.

Such results contain information. “\<5” tells you a good deal,
especially if your target is 30. Statisticians call them *censored*.
This page shows how to pass them to `cppo` exactly as they are. It
assumes you have read [Get started with
cppo](https://scjohannes.github.io/cppo/articles/cppo.md).

## A result with detection limits

The example trial measured the urine albumin-to-creatinine ratio (UACR),
a marker of kidney damage. The target is 30 mg/g or lower. The analyzer
works between 5 and 300, so the column arrives as text:

``` r

library(cppo)
library(marginaleffects)
library(ggplot2)

head(diabetes_trial$uacr, 12)
#>  [1] "<5"    "26.9"  "39.8"  "24.3"  "141.3" "21.7"  "23.9"  "25.4"  "23.7"  "10.9" 
#> [11] "82.4"  "15.6"
```

55 patients are below the lower limit and 8 above the upper one.

`cppo` describes each result by the lowest and the highest value it
could stand for:

| Result            | Lower  | Upper |
|-------------------|--------|-------|
| 23.4              | 23.4   | 23.4  |
| \<5               | `-Inf` | 5     |
| \>300             | 300    | `Inf` |
| between 10 and 20 | 10     | 20    |

So we need two columns. One line turns the text into numbers, with `NA`
for anything that is not one. The other two fill in the limits:

``` r

trial <- diabetes_trial
value <- suppressWarnings(as.numeric(trial$uacr))

trial$lower <- ifelse(trial$uacr == "<5", -Inf, ifelse(trial$uacr == ">300", 300, value))
trial$upper <- ifelse(trial$uacr == "<5", 5, ifelse(trial$uacr == ">300", Inf, value))

head(trial[c("uacr", "lower", "upper")], 12)
#>     uacr lower upper
#> 1     <5  -Inf   5.0
#> 2   26.9  26.9  26.9
#> 3   39.8  39.8  39.8
#> 4   24.3  24.3  24.3
#> 5  141.3 141.3 141.3
#> 6   21.7  21.7  21.7
#> 7   23.9  23.9  23.9
#> 8   25.4  25.4  25.4
#> 9   23.7  23.7  23.7
#> 10  10.9  10.9  10.9
#> 11  82.4  82.4  82.4
#> 12  15.6  15.6  15.6
```

Wrap the two columns in
[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) and
use them as the outcome. Everything else stays the same, in both
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md):

``` r

fit <- cppo(cens_y(lower, upper) ~ arm + baseline, data = trial, cutoff = 30)

avg_comparisons(fit, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)   S  2.5 % 97.5 %
#>    0.0898     0.0339 2.65  0.00804 7.0 0.0234  0.156
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

``` r

fit_b <- bcppo(
  cens_y(lower, upper) ~ arm + baseline,
  data = trial,
  cutoff = 30,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 20
)

avg_comparisons(fit_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>    0.0885 0.0239  0.156
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

Both models use the exact same censoring likelihood and produce closely
matching estimates and intervals. Arm-specific response rates follow
with
[`avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html):

``` r

avg_predictions(fit, variables = "arm")
#> 
#>      arm Estimate Std. Error    z Pr(>|z|)     S 2.5 % 97.5 %
#>  control    0.605     0.0267 22.7   <0.001 375.4 0.553  0.657
#>  drug       0.695     0.0247 28.2   <0.001 577.7 0.647  0.743
#> 
#> Type: response
```

``` r

avg_predictions(fit_b, variables = "arm")
#> 
#>      arm Estimate 2.5 % 97.5 %
#>  control    0.604 0.554  0.654
#>  drug       0.695 0.644  0.739
#> 
#> Type: response
```

UACR is strongly skewed, yet we did not take logarithms. There is no
need. `cppo` and `bcppo` work out the shape of the distribution by
themselves, and the response rates would be practically the same on the
log scale.

## Checking the fit under detection limits

Even when some results are `<5` or `>300`, we still know whether each
patient is at or below any cutoff *between* 5 and 300: every `<5` is
below it and every `>300` is above it. That gives two direct graphical
checks.

**1. Censored ECDF versus fitted distribution.** For every cutoff
$`c \in [5, 300]`$, `mean(upper <= c)` is the exact empirical proportion
at or below $`c`$. Comparing it with the average predicted CDF from
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) checks
both the overall shape and the shares at the two detection limits:

``` r

grid_u <- exp(seq(log(5), log(300), length.out = 200))

emp_u <- do.call(rbind, lapply(levels(trial$arm), function(a) {
  sub <- trial[trial$arm == a, ]
  pts <- sort(unique(c(5, sub$upper[is.finite(sub$upper) & sub$upper >= 5 & sub$upper <= 300], 300)))
  data.frame(
    arm = a,
    uacr = pts,
    cdf = vapply(pts, function(k) mean(sub$upper <= k), numeric(1))
  )
}))

pred_u <- do.call(rbind, lapply(levels(trial$arm), function(a) {
  sub <- trial[trial$arm == a, ]
  data.frame(
    arm = a,
    uacr = grid_u,
    cdf = colMeans(predict(fit, newdata = sub, type = "cdf", cutoff = grid_u))
  )
}))

ggplot() +
  annotate("rect", xmin = 3.2, xmax = 5, ymin = 0, ymax = 1, fill = "#eeeeee") +
  annotate("rect", xmin = 300, xmax = 480, ymin = 0, ymax = 1, fill = "#eeeeee") +
  geom_vline(xintercept = c(5, 300), linetype = 3, color = "#999999") +
  geom_vline(xintercept = 30, linetype = 2, color = "#555555") +
  geom_step(data = emp_u, aes(uacr, cdf, color = arm), linewidth = 0.6, alpha = 0.55) +
  geom_line(data = pred_u, aes(uacr, cdf, color = arm), linewidth = 1.0) +
  annotate("text", x = 4.0, y = 0.92, label = "<5\ncensored", size = 3.1, color = "#666666") +
  annotate("text", x = 380, y = 0.12, label = ">300\ncensored", size = 3.1, color = "#666666") +
  annotate("text", x = 33, y = 0.04, label = "target", hjust = 0, size = 3.3, color = "#555555") +
  scale_x_log10(breaks = c(5, 10, 30, 100, 300)) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
  scale_color_manual(values = arm_colors) +
  coord_cartesian(xlim = c(3.2, 480), ylim = c(0, 1), expand = FALSE) +
  labs(
    x = "UACR (mg/g, log scale)",
    y = "Patients at or below cutoff",
    subtitle = "Faint steps: observed censored ECDF. Bold curves: cppo marginal CDF."
  )
```

![Line and step chart comparing observed and fitted cumulative
distributions of UACR on a log scale from 5 to 300 mg/g for control and
drug arms. Shaded gray regions mark the censored zones below 5 and above
300, and a vertical dashed line marks the target of 30. For both arms,
the smooth fitted cppo curves closely follow the empirical step curves
across the entire measurable range, including matching the observed
shares below 5 (around 10% control, 12% drug) and above 300 (around 2%
and 1%).](detection-limits_files/figure-html/uacr-ecdf-1.png)

The fitted curves track the empirical distribution across two orders of
magnitude, including the floor mass at 5 and the ceiling mass at 300. If
patients have different or overlapping limits (for example, from
laboratories with different assays),
`survival::survfit(Surv(lower, upper, type = "interval2") ~ arm)`
computes the nonparametric empirical curve directly.

**2. Proportional odds check under censoring.** Because `upper <= k` is
observed for every cutoff $`k`$ in `[5, 300]`, the same
odds-ratio-by-cutoff check from [When the effect differs across
cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md)
works right up to both detection limits:

``` r

cutoffs_u <- c(5, 10, 20, 30, 60, 100, 300)
ors_u <- do.call(rbind, lapply(cutoffs_u, function(k) {
  d <- trial
  d$below <- d$upper <= k
  m <- glm(below ~ arm + baseline, family = binomial, data = d)
  est <- coef(summary(m))["armdrug", ]
  data.frame(
    cutoff = k,
    or = exp(est[1]),
    low = exp(est[1] - 1.96 * est[2]),
    high = exp(est[1] + 1.96 * est[2])
  )
}))

ggplot(ors_u, aes(cutoff, or)) +
  geom_hline(yintercept = 1, linetype = 3, color = "#999999") +
  geom_hline(yintercept = exp(-coef(fit)[["armdrug"]]), color = "#257de0", linewidth = 1) +
  geom_pointrange(aes(ymin = low, ymax = high)) +
  scale_x_log10(breaks = cutoffs_u) +
  scale_y_log10(breaks = c(0.5, 1, 2, 4, 8)) +
  labs(
    x = "UACR cutoff (mg/g, log scale)",
    y = "Odds ratio, drug vs control",
    subtitle = "Points: separate logistic regressions (UACR <= cutoff). Blue line: cppo."
  )
```

![Point-range chart of logistic regression odds ratios for drug versus
control across seven UACR cutoffs from 5 to 300 mg/g on a log scale,
with a horizontal blue line for the single cppo odds ratio of about 1.5.
All seven confidence intervals overlap the horizontal line, with no
systematic trend across cutoffs, supporting the proportional odds
assumption across the measurable range including both detection
limits.](detection-limits_files/figure-html/uacr-or-check-1.png)

The confidence intervals scatter around the `cppo` odds ratio across the
entire measurable range, including at `5` and `300`, with no clear
trend.

## Why not just plug in a number?

Two shortcuts are common: replace “\<5” by a number such as 2.5, or drop
those patients. Compare them with the proper analysis:

``` r

rd <- function(fit) {
  a <- avg_comparisons(fit, variables = "arm")
  p <- avg_predictions(fit, variables = "arm")
  data.frame(control = p$estimate[1], drug = p$estimate[2],
             difference = a$estimate, se = a$std.error)
}

trial$plugged <- ifelse(trial$uacr == "<5", 2.5, ifelse(trial$uacr == ">300", 600, value))
measured <- subset(trial, is.finite(lower) & is.finite(upper))

rbind(
  "as censored" = rd(fit),
  "plug in 2.5 and 600" = rd(cppo(plugged ~ arm + baseline, data = trial, cutoff = 30)),
  "drop them" = rd(cppo(lower ~ arm + baseline, data = measured, cutoff = 30))
)
#>                     control  drug difference      se
#> as censored          0.6052 0.695    0.08982 0.03389
#> plug in 2.5 and 600  0.6119 0.701    0.08906 0.03360
#> drop them            0.5615 0.666    0.10446 0.03771
```

**Dropping patients is the real mistake.** Most of those we dropped had
reached the target, so the estimated response rate falls by 3 to 4
points in both arms. If a drug moved many patients below the detection
limit, dropping them would hide its best results.

**Plugging in a number does little harm here**, because the target is
far from either limit and the model cares mostly about the *order* of
the values. In general, it can do more. The closer the target is to the
limit, and the more patients are beyond it, the more the invented value
matters. It matters most for means, where 600 and 1200 are very
different guesses. Plotting the full fitted distributions makes both
failure modes clear:

![Faceted line and step chart with two panels, one for control and one
for drug, plotting cumulative UACR distributions on a log scale from 2.5
to 600 mg/g. Shaded gray regions mark below 5 and above 300, and a
dashed line marks the target at 30. The solid blue censored cppo curve
matches the gray observed ECDF across 5 to 300 and stops at the limits.
The dotted red curve from dropping censored patients collapses toward 0
at 5 and lies well below the observed curve across the lower half of the
range. The dashed amber curve from plugging in 2.5 and 600 invents a
tail outside the limits and slightly overshoots near 5 and
300.](detection-limits_files/figure-html/shortcuts-plot-1.png)

Dropping censored patients pulls the curve down across the entire lower
half of the scale, while plugging in arbitrary values fabricates a
distribution below 5 and above 300 and slightly distorts the curve near
the limits. Since the proper analysis takes two extra lines, there is
little reason to take the risk.

## What you can and cannot ask

Below 5 and above 300 the data only say how many patients there are. The
model cannot say where they lie either.

- **Response rates** are fine for any cutoff from 5 to 300. Beyond the
  limits the curve is flat: if you ask for the chance of being below 4,
  you get the answer for 5 and a warning. Do not use such a result.
- **Medians and other percentiles** are available if they fall in the
  measurable range. Otherwise you get `NA` and a warning:

``` r

patient <- data.frame(arm = c("control", "drug"), baseline = 8)
predict(fit, newdata = patient, type = "quantile", probs = c(0.05, 0.5))
#>      q0.05 q0.50
#> [1,]    NA 21.88
#> [2,]    NA 16.69
```

``` r

predict(fit_b, newdata = patient, type = "quantile", probs = c(0.05, 0.5))
#>   rowid prob Estimate Est.Error  Q2.5 Q97.5
#> 1     1 0.05       NA        NA    NA    NA
#> 2     2 0.05       NA        NA    NA    NA
#> 3     1 0.50    21.91     1.725 18.75 25.27
#> 4     2 0.50    16.78     1.241 14.64 19.57
```

- **Means** count everyone beyond a limit as being *at* the limit. The
  result is the mean of a UACR that is capped at 5 and 300. Say so if
  you report it, or prefer the median.

## Ranges

Ranges work in the same way. Suppose HbA1c had only been recorded in
bands: 6.0 or lower, above 6.0 to 6.5, and so on.

``` r

breaks <- c(-Inf, 6, 6.5, 7, 7.5, 8, 9, 10, Inf)
band <- findInterval(trial$hba1c, breaks, left.open = TRUE)
trial$band_lower <- breaks[band]
trial$band_upper <- breaks[band + 1]

fit_bands <- cppo(cens_y(band_lower, band_upper) ~ arm + baseline, data = trial, cutoff = 7)
rd(fit_bands)
#>   control   drug difference      se
#> 1   0.226 0.3735     0.1475 0.03106
rd(cppo(hba1c ~ arm + baseline, data = trial, cutoff = 7))
#>   control   drug difference      se
#> 1   0.227 0.3668     0.1399 0.03015
```

The Bayesian model handles interval-censored bands directly as well
(here tightening `eta_sd = 1.5` keeps the baseline spline well-behaved
across the coarse intervals, as explained under [Setting priors under
censoring](#setting-priors-under-censoring)):

``` r

fit_bands_b <- bcppo(
  cens_y(band_lower, band_upper) ~ arm + baseline,
  data = trial,
  cutoff = 7,
  priors = bcppo_priors(eta_sd = 1.5),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 21
)

avg_comparisons(fit_bands_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.146 0.0929  0.206
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The second frequentist result uses the exact values. Very little is lost
by having only the bands, as long as the target is one of the band
limits. To check a banded fit against the data, plot the exact empirical
shares at the band boundaries (and the rectangular “step boxes” between
boundaries where the true ECDF must lie) alongside the fitted curve:

![Faceted line and point chart with two panels for control and drug arms
showing HbA1c cumulative distributions from 5.5 to 10.5%. Light gray
step-box rectangles mark the empirical bounds inside each HbA1c band and
black points mark the exact observed shares at the band boundaries (6,
6.5, 7, 7.5, 8, 9, and 10%). In both arms, the solid curve from the
banded cppo fit passes directly through the observed boundary points and
closely matches the dashed curve fitted to the exact unbanded HbA1c
values.](detection-limits_files/figure-html/bands-plot-1.png)

Even with only eight coarse bands, the interval-censored fit threads
straight through every observed boundary share and stays almost on top
of the curve fitted to exact values. You can mix exact values, ranges
and detection limits freely in the same column.

## Tail censoring with window

You can also apply censoring on purpose with `window = c(lower, upper)`,
keeping exact values inside the window and treating values outside it as
left- or right-censored. This combines cleanly with
[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) in
both [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md):

``` r

fit_win <- cppo(
  cens_y(lower, upper) ~ arm + baseline,
  data = trial,
  cutoff = 30,
  window = c(10, 100)
)

avg_comparisons(fit_win, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)   S  2.5 % 97.5 %
#>    0.0929     0.0341 2.73  0.00636 7.3 0.0262   0.16
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

``` r

fit_win_b <- bcppo(
  cens_y(lower, upper) ~ arm + baseline,
  data = trial,
  cutoff = 30,
  window = c(10, 100),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 22
)

avg_comparisons(fit_win_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.093 0.0277  0.154
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

## Setting priors under censoring

When many observations are censored — whether by wide detection limits,
coarse bands, or a narrow `window` — the data contain less information
about the tails of the distribution. Two
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)
arguments are especially useful in this setting:

- **`eta_sd`** (default `2.5`): controls the prior spread on the
  baseline I-spline log-slopes $`\eta`$. Lowering `eta_sd` (for example
  to `1.5`) gently regularizes spline basis weights in sparsely observed
  regions, preventing tail drift and improving MCMC mixing without
  constraining the curve where data are dense.
- **`beta_prior`**: places an explicit log-odds prior on specific
  regression coefficients (never autoscaled). When heavy censoring
  reduces effective sample size, a weakly informative or sceptical prior
  on `armdrug` (such as `c(armdrug = 0.5)`, i.e., `Normal(0, 0.5)` on
  the log odds ratio) stabilizes the treatment estimate.

Compare the windowed UACR fit with default priors against one with
tighter baseline and treatment priors:

``` r

fit_win_prior <- bcppo(
  cens_y(lower, upper) ~ arm + baseline,
  data = trial,
  cutoff = 30,
  window = c(10, 100),
  priors = bcppo_priors(
    eta_sd = 1.5,
    beta_prior = c(armdrug = 0.5)
  ),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 23
)

avg_comparisons(fit_win_prior, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.085 0.0239  0.147
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
bcppo_diagnostics(fit_win_prior)
#> bcppo MCMC Diagnostics
#>   Chains: 4 | Warmup: 500 | Sampling: 500 (2000 total draws)
#>   Divergences:   0 (per chain: 0, 0, 0, 0)
#>   Max treedepth: 0 hits at depth 10
#>   E-BFMI:        min = 0.955 (per chain: 1.112, 0.955, 1.119, 1.037)
#>   Max R-hat:     1.007 | Min ESS bulk: 1357.3 | Min ESS tail: 1040.6
#>   Step size:     0.336, 0.259, 0.323, 0.373 | Metric: diag_e
#>   Wall time:     0.62s (warmup max 0.33s, sampling max 0.29s)
```

With heavy tail censoring, the tighter prior pulls the risk difference
modestly toward zero, narrows the credible interval, and samples cleanly
with zero divergences. For the full prior and likelihood formulation
under censoring, see [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)
([`vignette("bayesian-model")`](https://scjohannes.github.io/cppo/articles/bayesian-model.md)).

## Rounded values

Almost every measurement is rounded. With many distinct values, such as
HbA1c with two decimals, you can forget about it. Two situations need
care.

**The target itself is a possible value.** If HbA1c is reported to one
decimal, a patient at 7.04 is recorded as 7.0 and counts as having
reached the target. In terms of the true value, “7.0 or lower” has
become “below 7.05”. Tell the model so by putting the cutoff halfway to
the next possible value:

``` r

trial$one_decimal <- round(trial$hba1c, 1)

with(trial, tapply(one_decimal <= 7, arm, mean)) # observed
#> control    drug 
#>   0.260   0.388

rd(cppo(one_decimal ~ arm + baseline, data = trial, cutoff = 7))
#>   control   drug difference      se
#> 1  0.2254 0.3637     0.1383 0.03003
rd(cppo(one_decimal ~ arm + baseline, data = trial, cutoff = 7.05))
#>   control   drug difference     se
#> 1  0.2503 0.3953      0.145 0.0314
```

The second model answers the question as patients were actually
classified.

**The rounding is coarse.** With whole numbers, most patients share a
handful of values. Treating these as exact no longer works. Give the
model the range that each number stands for:

``` r

trial$whole <- round(trial$hba1c)

with(trial, tapply(whole <= 7, arm, mean)) # observed
#> control    drug 
#>   0.468   0.640

fit_whole_exact <- cppo(whole ~ arm + baseline, data = trial, cutoff = 7.5)
fit_whole_int <- cppo(cens_y(whole - 0.5, whole + 0.5) ~ arm + baseline, data = trial, cutoff = 7.5)

rd(fit_whole_exact)
#>   control   drug difference     se
#> 1  0.4357 0.5711     0.1354 0.0346
rd(fit_whole_int)
#>   control   drug difference      se
#> 1  0.4651 0.6412     0.1761 0.03777
```

The first model misses the observed response rates badly. The second one
reproduces them. Plotting both fits across all half-integer thresholds
shows why: treating whole numbers as exact forces the spline to bunch up
around each integer and miss the half-integer boundaries, whereas
passing each integer as a ±0.5 interval recovers the observed shares and
matches the unrounded data:

![Faceted line and point chart with two panels for control and drug arms
showing HbA1c cumulative distributions from 5.5 to 10.5%. Black points
mark the observed proportions of rounded whole-number HbA1c values at
the true classification boundaries (5.5, 6.5, 7.5, 8.5, and 9.5%), with
a vertical dashed line at 7.5. In both arms, the dashed red curve
treating whole numbers as exact bunches up around the integers and
misses the observed points at 6.5, 7.5, and 8.5%, especially in the drug
arm, while the solid blue curve using half-unit intervals passes through
the points and closely tracks the dotted reference curve from unrounded
HbA1c.](detection-limits_files/figure-html/round0-plot-1.png)

As a rule of thumb, use ranges when there are fewer than about 20
distinct values. When there are only a handful, an ordinal model such as
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) is the more natural
choice.

Rounding the other way, always down or always up, needs a different
range. Age in completed years, for example, runs from `age` to
`age + 1`.

## Missing outcomes are something else

[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) is
for outcomes about which you know *something*. A patient who never came
back is missing.
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) drop
patients with missing values without a message, as
[`glm()`](https://rdrr.io/r/stats/glm.html) does. Compare `nobs(fit)`
with the number of patients you randomized, and plan for missing data as
you would for any other analysis.

If dropout counts as treatment failure in your study, it is part of the
endpoint. See [Composite
endpoints](https://scjohannes.github.io/cppo/articles/composite-endpoints.md).

There is also one assumption. The limits must belong to the measurement.
A fixed detection limit satisfies this. So do limits that differ between
laboratories. A measurement that was *stopped early because the patient
was doing badly* does not.

## Good to know

- If the column already exists as a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) or
  [`rms::Ocens()`](https://rdrr.io/pkg/rms/man/Ocens.html) object, you
  can use it directly as the outcome.
- Different limits for different patients are fine. Each row has its own
  `lower` and `upper`.
- `window`, described in [When the effect differs across
  cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.html#look-only-near-the-target),
  applies the same idea on purpose: it treats values far from the target
  as censored.
- The likelihood for each type of result is given in [Model and
  likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md),
  and the matching Bayesian formulation is in [Bayesian model and
  sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md).
