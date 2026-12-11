# Get started with cppo

Many studies measure a number but report a percentage. Blood sugar is
measured in decimals, and the paper says how many patients reached the
target. Pain is scored from 0 to 100, and the paper says how many
improved “enough”.

**If you can, analyze the number itself**, for example by comparing
means. That is often the better choice. It uses all of the information,
and it does not depend on a cutoff. Many cutoffs are not well justified:
little separates a patient just below the line from one just above it.

But sometimes you need the percentage, or really want it. The yes/no
endpoint may be firmly established in your field. Or clinicians may ask
how many more patients reach the target, because that is how they think
about a treatment. The usual analysis then turns the number into yes or
no and fits a logistic regression, which throws away much of what was
measured.

`cppo` is for this situation. It estimates the same percentages from the
number itself, which usually gives a more precise result.

This page walks through one complete analysis. If you can fit a logistic
regression in R, you can follow it.

## The example trial

The package includes `diabetes_trial`, a simulated trial with 500
patients randomized to a new drug or control. We will use it throughout
the documentation.

``` r

library(cppo)
library(marginaleffects)
library(ggplot2)

head(diabetes_trial)
#>   site     arm age baseline hba1c glucose  uacr rescue hypo
#> 1  S01 control  73     7.99  6.49    5.88    <5      0    0
#> 2  S01 control  56     7.62  7.67    6.26  26.9      1    0
#> 3  S01 control  55     7.63  7.53    7.79  39.8      0    0
#> 4  S01    drug  70     9.67  6.46    7.49  24.3      0    0
#> 5  S01 control  51    12.00  9.95    9.26 141.3      0    0
#> 6  S01    drug  58     7.44  6.84    7.38  21.7      0    0
```

For now we need three columns:

- `hba1c`: HbA1c after 24 weeks, in percent. This measures average blood
  sugar over recent months. Lower is better.
- `arm`: `control` or `drug`.
- `baseline`: HbA1c before treatment started.

The clinical target is an HbA1c of 7.0% or lower. **How many more
patients reach the target on the drug than on control?**

## The usual analysis

We label each patient as a responder or not, fit a logistic regression
adjusted for baseline, and ask for the difference in response rates:

``` r

diabetes_trial$responder <- as.integer(diabetes_trial$hba1c <= 7)

fit_glm <- glm(responder ~ arm + baseline, family = binomial, data = diabetes_trial)

avg_comparisons(fit_glm, variables = "arm")
#> 
#>  Estimate Std. Error   z Pr(>|z|)   S  2.5 % 97.5 %
#>     0.122     0.0395 3.1  0.00196 9.0 0.0449    0.2
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

[`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
comes from the [marginaleffects](https://marginaleffects.com) package.
It predicts every patient’s chance of response twice, once as if they
had received the drug and once as if they had received control, and
averages the differences. The result is a **risk difference**: 12.2
percentage points more responders on the drug (95% CI 4.5 to 20.0).

Nothing is wrong with this analysis. But look at what the model was
given:

![Two panels showing the same 500 patients. Top: HbA1c as measured,
spread from about 6 to 13 percent with a vertical line at the target of
7. Bottom: the same patients after the yes/no split, collapsed onto two
points, responder and
non-responder.](cppo_files/figure-html/what-glm-sees-1.png)

One patient at 7.1 just missed the target; another at 11 was nowhere
near it. To the logistic regression they are the same. Discarding that
distinction is what makes the confidence interval wider than it needs to
be.

## The same analysis with cppo

Use the measured value as the outcome, and tell
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) where
the target is:

``` r

fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)

avg_comparisons(fit, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>      0.14     0.0302 4.64   <0.001 18.1 0.0808  0.199
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

(These values have two decimals. If yours are rounded to one, a 7.0
stands for anything up to 7.05, and the cutoff should be 7.05. See
[Rounded
values](https://scjohannes.github.io/cppo/articles/detection-limits.html#rounded-values).)

The question has not changed. This is still the difference in the
percentage of patients at or below 7.0%. But the estimate is more
precise:

| Analysis            | Risk difference | 95% CI      | Standard error |
|:--------------------|:----------------|:------------|:---------------|
| Logistic regression | 12.2 points     | 4.5 to 20.0 | 3.9            |
| cppo                | 14.0 points     | 8.1 to 19.9 | 3.0            |

To get this precision from logistic regression, the trial would have
needed about 70% more patients. The gain varies from study to study;
[How much does cppo gain, and when does it
fail?](https://scjohannes.github.io/cppo/articles/simulation-study.md)
shows what to expect.

For the response rate in each arm, use
[`avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html):

``` r

avg_predictions(fit, variables = "arm")
#> 
#>      arm Estimate Std. Error    z Pr(>|z|)     S 2.5 % 97.5 %
#>  control    0.227     0.0215 10.6   <0.001  84.2 0.185  0.269
#>  drug       0.367     0.0259 14.2   <0.001 149.1 0.316  0.418
#> 
#> Type: response
```

## How it works

Logistic regression models the chance of being at or below *one* cutoff.
You could repeat it at 6.5, at 7.0, at 7.5 and so on. `cppo` does this
for every cutoff in a single model:

![Percentage of patients at or below each HbA1c cutoff, by arm. Smooth
fitted curves follow the stepped observed percentages closely. The drug
curve lies above the control curve throughout, and a dashed line marks
the 7 percent target.](cppo_files/figure-html/curves-1.png)

The height of each curve at the dashed line is that arm’s response rate,
and the gap between the curves is the risk difference. Patients far from
the target still help to pin down the curves, and through them the gap
at 7.0.

Two things make this work:

- **The shape of the curve is learned from the data.** There is no
  assumption that the outcome follows a normal distribution, and skewed
  outcomes need no transformation.
- **The drug’s effect is summarized by one odds ratio that applies at
  every cutoff.** This is the *proportional odds* assumption. It is
  where the extra precision comes from, so it deserves a check. The same
  is assumed for baseline, which matters less when comparing randomized
  arms.

## Check the assumption

If one odds ratio really applies everywhere, separate logistic
regressions at different cutoffs should all estimate roughly the same
number. So run them and look:

``` r

cutoffs <- c(6.5, 7, 7.5, 8, 9)

by_cutoff <- lapply(cutoffs, function(k) {
  m <- glm(I(hba1c <= k) ~ arm + baseline, family = binomial, data = diabetes_trial)
  est <- coef(summary(m))["armdrug", ]
  data.frame(
    cutoff = k,
    or = exp(est[1]),
    low = exp(est[1] - 1.96 * est[2]),
    high = exp(est[1] + 1.96 * est[2])
  )
})

ggplot(do.call(rbind, by_cutoff), aes(cutoff, or)) +
  geom_hline(yintercept = exp(-coef(fit)["armdrug"]), color = "#257de0", linewidth = 1) +
  geom_pointrange(aes(ymin = low, ymax = high)) +
  scale_y_log10() +
  labs(x = "Cutoff (HbA1c, %)", y = "Odds ratio, drug vs control",
    subtitle = "Points: separate logistic regressions. Line: cppo.")
```

![Odds ratios for drug versus control from logistic regressions at five
HbA1c cutoffs between 6.5 and 9. All lie between 1.8 and 2.7 with wide,
overlapping confidence intervals, and all intervals include the single
cppo odds ratio of about 2.1, drawn as a horizontal
line.](cppo_files/figure-html/check-po-1.png)

The points scatter around the line with no trend, so a single odds ratio
is a fair summary. If they climbed or fell steadily, it would not be.

You can also let the odds ratio change with the cutoff by adding one
argument:

``` r

fit_flexible <- cppo(
  hba1c ~ arm + baseline,
  non_po = ~arm,
  data = diabetes_trial,
  cutoff = 7
)

avg_comparisons(fit_flexible, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>      0.14     0.0302 4.64   <0.001 18.1 0.0808  0.199
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The model estimates from the data how much the odds ratio should vary.
Here it found no reason for any variation and returned the same answer
as before. It does not always.

**In a trial, choose between the two models in the protocol, before you
see the data.** Which one to plan for is discussed under [Which one
should I
use?](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.html#which-one-should-i-use)
[When the effect differs across
cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md)
shows an outcome where the simple model gets it wrong.

## Read the model output

You can report the risk difference without ever looking at the
coefficients. If you do look, they read like those of a logistic
regression for “at or above the cutoff”:

``` r

summary(fit)
#> Continuous Partial Proportional Odds (cppo) Model Summary
#> Formula: hba1c ~ arm + baseline
#> Cutoff:  7
#> 
#> Linear predictor coefficients (vcov = 'model'):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -5.2734     0.7945   -6.64  3.2e-11 ***
#> armdrug      -0.7214     0.1573   -4.59  4.5e-06 ***
#> baseline      0.8090     0.0982    8.24  < 2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Obs: 500 | Basis J: 8 | EDF: 11.000 | LogLik: -613.207 | Converged: TRUE
```

- `armdrug` is the log odds ratio. Exponentiated, it says the odds of
  being at or above any given cutoff are 0.49 times as high on the drug
  (equivalently, 2.1 times as high for being at or below it).
- **A positive coefficient means higher values are more likely**,
  matching [`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) and
  [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html). Here
  `armdrug` is negative, which is good news because lower HbA1c is
  better. For an outcome where higher is better, a positive coefficient
  is good news.
- `Converged: TRUE` is what you want to see. If
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) warns
  that it did not converge, do not use the results until you have read
  [what to do about
  it](https://scjohannes.github.io/cppo/articles/planning-and-reporting.html#when-something-looks-wrong).

## Ask other questions of the same model

The model describes the whole distribution, so you can ask for other
summaries without fitting anything new. For example, mean HbA1c in each
arm:

``` r

avg_predictions(fit, variables = "arm", type = "mean")
#> 
#>      arm Estimate Std. Error   z Pr(>|z|)   S 2.5 % 97.5 %
#>  control     7.80     0.0615 127   <0.001 Inf  7.68   7.92
#>  drug        7.44     0.0529 141   <0.001 Inf  7.34   7.55
#> 
#> Type: mean
```

Some other common requests:

``` r

# Risk ratio
avg_comparisons(fit, variables = "arm", comparison = "lnratioavg", transform = exp)

# Difference in means, and in medians at a given baseline
avg_comparisons(fit, variables = "arm", type = "mean")
comparisons(fit, variables = "arm", type = "quantile", newdata = datagrid(baseline = 8))

# Outcomes where higher is better: the chance of being ABOVE the cutoff
avg_comparisons(fit, variables = "arm", type = "survival")
```

You can also move the target, for example because a reader asks about
6.5% or 8%:

``` r

suppressWarnings(
  avg_comparisons(fit, variables = "arm", cutoff = c(6.5, 7, 8))
)
#> 
#>  Group Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>  y=6.5   0.0509     0.0124 4.11   <0.001 14.6 0.0266 0.0752
#>  y=7.0   0.1399     0.0302 4.64   <0.001 18.1 0.0808 0.1990
#>  y=8.0   0.1283     0.0279 4.59   <0.001 17.8 0.0736 0.1831
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

([`suppressWarnings()`](https://rdrr.io/r/base/warning.html) silences a
note that `marginaleffects` does not recognize the `cutoff` argument. It
is passed on to `cppo` correctly.)

The odds ratio is the same at every cutoff, but the risk difference is
not. It is largest near the middle of the distribution, where many
patients are close enough to the cutoff for the drug to carry them
across.

## Report the result

> At 24 weeks, an estimated 36.7% of patients on the drug and 22.7% on
> control had an HbA1c of 7.0% or lower, a difference of 14.0 percentage
> points (95% CI 8.1 to 19.9). Estimates are from a proportional odds
> model for continuous HbA1c, adjusted for baseline HbA1c and averaged
> over the trial population.

[Planning and
reporting](https://scjohannes.github.io/cppo/articles/planning-and-reporting.md)
has template text for protocols and methods sections.

## When not to use cppo

- **You do not need a cutoff.** Compare means instead, for example with
  a linear regression adjusted for baseline.
- **The outcome is not continuous**, or takes only a handful of values,
  such as a 0–4 symptom scale. Use an ordinal model instead, for example
  [`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) or
  [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html).
- **You have a single group and no covariates.** There is then nothing
  to borrow from, and the simple percentage is as good.
- **You do not want to rely on any assumption about other cutoffs.** Use
  logistic regression at your cutoff, and perhaps `cppo` as a supporting
  analysis.

## Where to go next

| Your situation | Read |
|----|----|
| The drug may work better at some levels of the outcome than at others | [When the effect differs across cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md) |
| Some results are reported as “\<5”, “\>300” or a range | [Detection limits, ranges and rounding](https://scjohannes.github.io/cppo/articles/detection-limits.md) |
| Dropout, rescue medication or side effects count as failure | [Composite endpoints](https://scjohannes.github.io/cppo/articles/composite-endpoints.md) |
| Several hospitals, or covariates with curved effects | [Covariates and study sites](https://scjohannes.github.io/cppo/articles/covariates-and-sites.md) |
| You are writing the protocol or the paper | [Planning and reporting](https://scjohannes.github.io/cppo/articles/planning-and-reporting.md) |
| You want to know exactly what is being estimated | [cppo for statisticians](https://scjohannes.github.io/cppo/articles/statistical-overview.md) |
