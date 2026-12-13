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
number itself, which usually gives a more precise result. You can fit
the model with penalized likelihood
([`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)) or in
a Bayesian framework
([`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md));
both share the same model, formula syntax, and downstream workflow.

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

To fit the exact same model in a Bayesian framework, swap
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) for
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
(powered by Hamiltonian Monte Carlo via `stanli`). The formula,
`cutoff`, and `marginaleffects` calls stay identical:

``` r

fit_b <- bcppo(
  hba1c ~ arm + baseline,
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 1
)

avg_comparisons(fit_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.139 0.0843  0.197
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
percentage of patients at or below 7.0%. Both
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) give
essentially the same answer, and both are much more precise than
logistic regression:

| Analysis            | Risk difference | 95% CI / CrI | SE / Posterior SD |
|:--------------------|:----------------|:-------------|:------------------|
| Logistic regression | 12.2 points     | 4.5 to 20.0  | 3.9               |
| cppo (frequentist)  | 14.0 points     | 8.1 to 19.9  | 3.0               |
| bcppo (Bayesian)    | 13.9 points     | 8.4 to 19.7  | 3.0               |

To get this precision from logistic regression, the trial would have
needed about 70% more patients. The gain varies from study to study;
[How much does cppo gain, and when does it
fail?](https://scjohannes.github.io/cppo/articles/simulation-study.md)
shows what to expect.

For the response rate in each arm, use
[`avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
on either model:

``` r

avg_predictions(fit, variables = "arm")
#> 
#>      arm Estimate Std. Error    z Pr(>|z|)     S 2.5 % 97.5 %
#>  control    0.227     0.0215 10.6   <0.001  84.2 0.185  0.269
#>  drug       0.367     0.0259 14.2   <0.001 149.1 0.316  0.418
#> 
#> Type: response
```

``` r

avg_predictions(fit_b, variables = "arm")
#> 
#>      arm Estimate 2.5 % 97.5 %
#>  control    0.228 0.188  0.270
#>  drug       0.369 0.317  0.417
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
argument, in both
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md):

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

``` r

fit_flexible_b <- bcppo(
  hba1c ~ arm + baseline,
  non_po = ~arm,
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 2
)
#> Warning: `bcppo()` chains may not have fully converged (max R-hat = 1.016).
#> Consider increasing `iter_warmup` and `iter_sampling`.

avg_comparisons(fit_flexible_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.137 0.0759  0.199
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

Both models estimate from the data how much the odds ratio should vary.
Here they found little reason for variation and returned nearly the same
answer as before. They do not always.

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

The Bayesian summary reports the same parameters with posterior means
(`Estimate`), posterior standard deviations (`Est.Error`), 95% credible
intervals, and MCMC convergence diagnostics (`Rhat`, `Bulk_ESS`,
`Tail_ESS`):

``` r

summary(fit_b)
#> Bayesian Continuous Partial Proportional Odds (bcppo) Model Summary
#> Formula: hba1c ~ arm + baseline
#> Cutoff:  7
#> 
#> Linear predictor coefficients:
#>             Estimate Est.Error l-95% CI u-95% CI  Rhat Bulk_ESS Tail_ESS
#> (Intercept)   -5.263     0.810   -6.911   -3.669 1.001     2245     1444
#> armdrug       -0.722     0.157   -1.026   -0.425 1.003     2214     1334
#> baseline       0.808     0.101    0.611    1.007 1.001     2165     1400
#> 
#> MCMC Diagnostics:
#>   Chains: 4 | Warmup: 500 | Sampling: 500 | Total draws: 2000
#>   Divergences: 0 | Max treedepth hits: 0 | Min E-BFMI: 0.827
#>   Max Rhat: 1.008 | Min Bulk ESS: 828 | Min Tail ESS: 740
#>   Timing: 1.59s total
#> Obs: 500 | Basis J: 8 | Non-PO cols: 0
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
- For [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md),
  `Converged: TRUE` is what you want to see. If
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) warns
  that it did not converge, do not use the results until you have read
  [what to do about
  it](https://scjohannes.github.io/cppo/articles/planning-and-reporting.html#when-something-looks-wrong).

## Setting priors

By default,
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) uses
weakly informative priors designed to keep inference stable without
imposing strong assumptions on the treatment effect. Inspect the
defaults with
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md):

``` r

bcppo_priors()
#> bcppo prior specification:
#>   Centered intercept : Normal(0, 5)
#>   Parametric slopes  : Normal(0, 2.5) [autoscaled]
#>   Baseline eta       : Normal(log(8/J), 2.5)
#>   1D smooth SD (tau) : Half-Student-t(df = 3)(0, 1.5)
#>   Random effect SD   : Half-Student-t(df = 3)(0, 1)
#>   Non-PO SD (tau)    : Half-Normal(0, 1)
```

A few practical points make it easy to customize priors when you need
to:

- **Covariate units are handled automatically (`autoscale = TRUE`).**
  The default slope SD (`beta_sd = 2.5`) is divided by the sample
  standard deviation of each continuous covariate (such as `baseline`),
  while binary `0/1` indicators (such as `armdrug`) stay unscaled on the
  log-odds scale. Rescaling a continuous covariate from mg/dL to mmol/L
  does not change the prior.
- **Override individual coefficients with `beta_prior`.** Entries in
  `beta_prior` are always on the original log-odds scale (never
  autoscaled). Pass a single positive SD for a sceptical zero-centered
  prior, or `c(mean, sd)` inside a named list for an informative prior
  centered away from zero.
- **Adjust curve and flexibility scales with `eta_sd` and `npo_sd`.**
  Tightening `eta_sd` (default `2.5`) regularizes the monotone baseline
  spline when data are sparse or heavily censored; tightening `npo_sd`
  (default `1.0`) pulls a `non_po` model closer to proportional odds
  (see [When the effect differs across
  cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md)).

For example, suppose a protocol specifies a sceptical prior on the
treatment log odds ratio — `Normal(0, 0.35)`, which puts 95% prior
probability on odds ratios between about 0.5 and 2.0 — together with a
slightly tighter baseline prior (`eta_sd = 1.5`):

``` r

sceptical_priors <- bcppo_priors(
  beta_prior = c(armdrug = 0.35),
  eta_sd = 1.5
)
sceptical_priors
#> bcppo prior specification:
#>   Centered intercept : Normal(0, 5)
#>   Parametric slopes  : Normal(0, 2.5) [autoscaled]
#>   Slope overrides    : armdrug ~ Normal(0, 0.35)
#>   Baseline eta       : Normal(log(8/J), 1.5)
#>   1D smooth SD (tau) : Half-Student-t(df = 3)(0, 1.5)
#>   Random effect SD   : Half-Student-t(df = 3)(0, 1)
#>   Non-PO SD (tau)    : Half-Normal(0, 1)

fit_sceptical <- bcppo(
  hba1c ~ arm + baseline,
  data = diabetes_trial,
  cutoff = 7,
  priors = sceptical_priors,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 3
)

avg_comparisons(fit_sceptical, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.116 0.0655  0.169
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

To center an informative prior away from zero — for instance
`Normal(-0.5, 0.3)`, reflecting prior evidence of an odds ratio around
1.65 for reaching target — pass a named list entry
`list(armdrug = c(-0.5, 0.3))`:

``` r

fit_informative <- bcppo(
  hba1c ~ arm + baseline,
  data = diabetes_trial,
  cutoff = 7,
  priors = bcppo_priors(beta_prior = list(armdrug = c(-0.5, 0.3))),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 4
)

avg_comparisons(fit_informative, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.131 0.0811  0.183
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

Always check sampler health on a
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) fit
with
[`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md):

``` r

bcppo_diagnostics(fit_b)
#> bcppo MCMC Diagnostics
#>   Chains: 4 | Warmup: 500 | Sampling: 500 (2000 total draws)
#>   Divergences:   0 (per chain: 0, 0, 0, 0)
#>   Max treedepth: 0 hits at depth 10
#>   E-BFMI:        min = 0.827 (per chain: 1.003, 0.999, 0.941, 0.827)
#>   Max R-hat:     1.008 | Min ESS bulk: 827.7 | Min ESS tail: 740.2
#>   Step size:     0.179, 0.161, 0.155, 0.164 | Metric: diag_e
#>   Wall time:     1.59s (warmup max 0.88s, sampling max 0.73s)
```

Look for `0` divergent transitions, `0` max treedepth hits, E-BFMI above
`0.3`, max `R-hat` at or below `1.01`, and healthy bulk and tail
effective sample sizes. If divergences occur, refitting with
`adapt_delta = 0.95` usually resolves them. For the full mathematical
specification of the priors, QR/spectral parameterization, and NUTS
implementation, see [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)
([`vignette("bayesian-model")`](https://scjohannes.github.io/cppo/articles/bayesian-model.md)).

## Ask other questions of the same model

The model describes the whole distribution, so you can ask for other
summaries without fitting anything new. For example, mean HbA1c in each
arm from both
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md):

``` r

avg_predictions(fit, variables = "arm", type = "mean")
#> 
#>      arm Estimate Std. Error   z Pr(>|z|)   S 2.5 % 97.5 %
#>  control     7.80     0.0615 127   <0.001 Inf  7.68   7.92
#>  drug        7.44     0.0529 141   <0.001 Inf  7.34   7.55
#> 
#> Type: mean
```

``` r

avg_predictions(fit_b, variables = "arm", type = "mean")
#> 
#>      arm Estimate 2.5 % 97.5 %
#>  control     7.80  7.69   7.94
#>  drug        7.45  7.35   7.56
#> 
#> Type: mean
```

Risk ratios and marginal odds ratios work the same way for both models:

``` r

# Risk ratio (frequentist)
avg_comparisons(fit, variables = "arm", comparison = "lnratioavg", transform = exp)
#> 
#>  Estimate Pr(>|z|)    S 2.5 % 97.5 %
#>      1.62   <0.001 17.3  1.31   1.99
#> 
#> Term: arm
#> Type: response
#> Comparison: ln(mean(drug) / mean(control))

# Marginal odds ratio (frequentist)
avg_comparisons(fit, variables = "arm", comparison = "lnoravg", transform = exp)
#> 
#>  Estimate Pr(>|z|)    S 2.5 % 97.5 %
#>      1.97   <0.001 17.8  1.48   2.64
#> 
#> Term: arm
#> Type: response
#> Comparison: ln(odds(drug) / odds(control))
```

``` r

# Risk ratio (Bayesian)
avg_comparisons(fit_b, variables = "arm", comparison = "lnratioavg", transform = exp)
#> 
#>  Estimate 2.5 % 97.5 %
#>      1.61  1.32   1.99
#> 
#> Term: arm
#> Type: response
#> Comparison: ln(mean(drug) / mean(control))

# Marginal odds ratio (Bayesian)
avg_comparisons(fit_b, variables = "arm", comparison = "lnoravg", transform = exp)
#> 
#>  Estimate 2.5 % 97.5 %
#>      1.96   1.5   2.62
#> 
#> Term: arm
#> Type: response
#> Comparison: ln(odds(drug) / odds(control))
```

Some other common requests:

``` r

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

``` r

suppressWarnings(
  avg_comparisons(fit_b, variables = "arm", cutoff = c(6.5, 7, 8))
)
#> 
#>  Group Estimate  2.5 % 97.5 %
#>  y=6.5   0.0511 0.0288 0.0766
#>  y=7.0   0.1392 0.0843 0.1965
#>  y=8.0   0.1273 0.0765 0.1819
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

For a Bayesian
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) fit,
report the posterior estimate and 95% credible interval in the same way.
[Planning and
reporting](https://scjohannes.github.io/cppo/articles/planning-and-reporting.md)
has template text for both frequentist and Bayesian protocols and
methods sections.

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
| You want to know the Bayesian priors and sampling details | [Bayesian model and sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md) |
| You want to know exactly what is being estimated | [cppo for statisticians](https://scjohannes.github.io/cppo/articles/statistical-overview.md) |
