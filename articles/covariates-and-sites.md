# Covariates and study sites

The first page adjusted for one covariate, baseline HbA1c. This one
covers what usually comes next: more covariates, covariates whose effect
is not a straight line, subgroups, and patients grouped in hospitals.

``` r

library(cppo)
library(marginaleffects)
library(ggplot2)
```

## Adjusting for covariates

Covariates go into the formula as in
[`glm()`](https://rdrr.io/r/stats/glm.html). In a randomized trial the
arms are already comparable, so why bother? Because a covariate that
predicts the outcome explains part of the variation, and that sharpens
the comparison:

``` r

unadjusted <- cppo(hba1c ~ arm, data = diabetes_trial, cutoff = 7)
adjusted <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)

avg_comparisons(unadjusted, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.139     0.0322 4.31   <0.001 15.9 0.0756  0.202
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
avg_comparisons(adjusted, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>      0.14     0.0302 4.64   <0.001 18.1 0.0808  0.199
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

Both estimate the same quantity, the difference in response rates if
everyone in the trial had received one treatment or the other.
Adjustment does not change the question. Choose the covariates in
advance. The baseline value of the outcome is nearly always the best
candidate.

In an observational study, covariates have a more serious job: they have
to remove confounding. `cppo` can adjust for the confounders you give
it, but as with any regression it cannot help with those you did not
measure.

## Curved effects

A plain covariate has a straight-line effect on the log odds. If you
expect a curve, wrap the covariate in `s()`, for “smooth”:

``` r

fit_age <- cppo(hba1c ~ arm + baseline + s(age), data = diabetes_trial, cutoff = 7)

avg_comparisons(fit_age, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.142     0.0298 4.76   <0.001 19.0 0.0834    0.2
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The same formula works with
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md), which
places a hierarchical prior on the curve’s wiggliness and averages over
its uncertainty rather than fixing it at a single REML estimate:

``` r

fit_age_b <- bcppo(
  hba1c ~ arm + baseline + s(age),
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 2
)
#> Warning: `bcppo()` chains may not have fully converged (max R-hat = 1.016).
#> Consider increasing `iter_warmup` and `iter_sampling`.

avg_comparisons(fit_age_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.142 0.0879  0.197
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

You do not choose the shape. The model picks it from the data, with a
preference for straight lines when there is little evidence of anything
else. (If you know `mgcv`, this is the same idea and notation. You do
not need to load `mgcv`.)

Plot the predictions to see what it found:

``` r

grid <- datagrid(model = fit_age, age = 35:80, arm = c("control", "drug"), baseline = 8)
by_age <- predictions(fit_age, newdata = grid)

ggplot(by_age, aes(age, estimate, color = arm, fill = arm)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = c(control = "#f47230", drug = "#257de0"),
    aesthetics = c("color", "fill")
  ) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
  labs(x = "Age (years)", y = "Chance of reaching the target",
    subtitle = "For a patient with a baseline HbA1c of 8%")
```

![Predicted chance of reaching the HbA1c target by age, for both arms.
Both curves rise with age from 40 to about 60 and then level off, with
the drug curve higher
throughout.](covariates-and-sites_files/figure-html/smooth-plot-1.png)

Older patients reach the target more often, but beyond 60 or so age
makes little difference.

`s(age, k = 5)` limits how wiggly the curve can be. The default of 8 is
enough for most covariates. Reduce it if a covariate has few distinct
values.

## Subgroups

Does the drug work better in patients with milder disease? First split
the patients, then let the treatment effect differ with an interaction:

``` r

diabetes_trial$severity <- ifelse(diabetes_trial$baseline > 8, "severe", "mild")

fit_sub <- cppo(hba1c ~ arm * severity + baseline, data = diabetes_trial, cutoff = 7)

avg_comparisons(fit_sub, variables = "arm", by = "severity")
#> 
#>  severity Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>    mild      0.176     0.0495 3.56  < 0.001 11.4 0.0791  0.273
#>    severe    0.103     0.0347 2.96  0.00304  8.4 0.0348  0.171
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The difference looks larger in mild patients. But a larger estimate in
one group does not show that the groups differ. Test that directly:

``` r

avg_comparisons(fit_sub, variables = "arm", by = "severity", hypothesis = ~pairwise)
#> 
#>         Hypothesis Estimate Std. Error     z Pr(>|z|)   S  2.5 % 97.5 %
#>  (severe) - (mild)  -0.0733     0.0604 -1.21    0.225 2.2 -0.192 0.0451
#> 
#> Type: response
```

The data do not settle it. The interval for the difference between the
groups runs from -19.2 to 4.5 points.

(We split baseline to keep the example simple. A model with
`arm * baseline` uses the measured values and is the better choice for a
real analysis.)

Notice also that the two groups could have the *same* odds ratio and
still differ in their risk differences, because few severe patients are
near the target to begin with. If your question is whether the drug’s
relative effect changes, look at the interaction in `summary(fit_sub)`.
If it is how many more patients benefit, look at the risk differences.

## Patients in the same hospital

The trial has 20 hospitals with 25 patients each. Patients in the same
hospital tend to have similar results, because of local practice or the
population served. There are two ways to deal with this.

### Give each hospital its own level

Add `(1 | site)` to the formula. Each hospital may then be somewhat
better or worse than average:

``` r

fit_site <- cppo(hba1c ~ arm + baseline + (1 | site), data = diabetes_trial, cutoff = 7)

avg_comparisons(fit_site, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.142     0.0298 4.77   <0.001 19.1 0.0838  0.201
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

With [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md),
`(1 | site)` fits the same random intercepts and gives a full posterior
for both the treatment comparison and the hospital-to-hospital
variation:

``` r

fit_site_b <- bcppo(
  hba1c ~ arm + baseline + (1 | site),
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 103
)

avg_comparisons(fit_site_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>      0.14 0.0798  0.203
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

This is a *random intercept*, as in `lme4`. It is a good choice when
patients are randomized within hospitals, since differences between
hospitals then no longer blur the treatment comparison.
[`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md)
returns the estimated hospital effects and their standard deviation,
which is 0.31 on the log odds scale. In a hospital one standard
deviation better than average, the odds of success are about 1.4 times
those in an average hospital.

On a `bcppo` fit,
[`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md)
returns posterior means, standard deviations, and 95% credible intervals
for both the hospital SD (`"sd_summary"`) and each individual hospital
effect, making it easy to compare with the frequentist estimate:

``` r

# Frequentist hospital SD vs Bayesian posterior summary
c(frequentist = attr(cppo_ranef(fit_site), "sd")[["site"]])
#> frequentist 
#>      0.3053
attr(cppo_ranef(fit_site_b), "sd_summary")
#>      Estimate Est.Error    Q2.5  Q97.5
#> site   0.3152    0.1282 0.05858 0.5911

# First few hospital intercepts (frequentist vs Bayesian posterior)
head(cppo_ranef(fit_site)$site)
#>      S01      S02      S03      S04      S05      S06 
#> -0.29109 -0.15272  0.23247  0.32016 -0.02421  0.14466
head(cppo_ranef(fit_site_b)$site)
#>     Estimate Est.Error    Q2.5  Q97.5
#> S01 -0.29159    0.2608 -0.8471 0.1500
#> S02 -0.14895    0.2485 -0.6695 0.3014
#> S03  0.22253    0.2549 -0.2208 0.7789
#> S04  0.31972    0.2671 -0.1092 0.8975
#> S05 -0.02105    0.2239 -0.5009 0.4328
#> S06  0.14043    0.2384 -0.3131 0.6593
```

Nested groups, such as wards within hospitals, are written
`(1 | hospital/ward)`. Only intercepts are supported. A treatment effect
that varies between hospitals, `(arm | site)`, is not.

### Or correct the standard errors

Keep the simple model and ask for standard errors that allow for
similarity within hospitals:

``` r

avg_comparisons(adjusted, variables = "arm", vcov = ~site)
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>      0.14     0.0274 5.11   <0.001 21.6 0.0862  0.194
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The estimate is the same as before. Only the uncertainty changes. This
is the usual choice when whole hospitals were randomized, or when the
same patient contributes several measurements. (Cluster-robust
`vcov = ~site` applies to
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fits;
with [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md),
account for hospitals directly with `(1 | site)`.)

It needs enough groups. With fewer than about 30 or 40, these standard
errors are unreliable and tend to be too small. The 20 hospitals here
are on the low side, and the fact that the standard error shrank is no
reason to prefer it.

### Which one?

| Situation | Use |
|----|----|
| Patients randomized within hospitals | Random intercept |
| Whole hospitals randomized, many of them | Corrected standard errors |
| Whole hospitals randomized, few of them | Random intercept, with caution. Talk to a statistician |
| Several measurements per patient | Corrected standard errors, `vcov = ~patient` |

## Setting priors for smooths and study sites

When you use
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md),
smooth terms `s()` and random intercepts `(1 | site)` each have a
standard deviation parameter $`\tau`$ that controls how much the curve
can bend or how much hospitals can differ on the log-odds scale. By
default,
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)
places weakly informative Half-Student-$`t`$ priors on both:

- **Smooths:** `smooth_sd = 1.5`, `smooth_df = 3` (allows a substantial
  curve while shrinking unnecessary wiggles toward a straight line).
- **Study sites:** `re_sd = 1.0`, `re_df = 3` (expects most hospitals to
  lie within a factor of roughly $`\exp(1) \approx 2.7`$ in odds from an
  average hospital, with heavier tails in case a few sites stand out).

When a trial has few hospitals or you expect only modest curvature,
tighter priors help stabilize the scale estimates. Setting
`smooth_df = Inf` or `re_df = Inf` switches from a Half-Student-$`t`$
prior to a lighter-tailed Half-Normal prior:

``` r

priors_tight <- bcppo_priors(
  smooth_sd = 0.5, smooth_df = Inf,
  re_sd = 0.5, re_df = 3
)
priors_tight
#> bcppo prior specification:
#>   Centered intercept : Normal(0, 5)
#>   Parametric slopes  : Normal(0, 2.5) [autoscaled]
#>   Baseline eta       : Normal(log(8/J), 2.5)
#>   1D smooth SD (tau) : Half-Normal(0, 0.5)
#>   Random effect SD   : Half-Student-t(df = 3)(0, 0.5)
#>   Non-PO SD (tau)    : Half-Normal(0, 1)

fit_prior_b <- bcppo(
  hba1c ~ arm + baseline + s(age) + (1 | site),
  data = diabetes_trial,
  cutoff = 7,
  priors = priors_tight,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 4
)
#> Warning: `bcppo()` chains may not have fully converged (max R-hat = 1.012).
#> Consider increasing `iter_warmup` and `iter_sampling`.

avg_comparisons(fit_prior_b, variables = "arm")
#> 
#>  Estimate 2.5 % 97.5 %
#>     0.143 0.084  0.199
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
attr(cppo_ranef(fit_prior_b), "sd_summary")
#>      Estimate Est.Error    Q2.5  Q97.5
#> site   0.2996    0.1269 0.05103 0.5692
```

If a model has several smooths or grouping factors, pass named vectors
to set scales term by term, such as `smooth_sd = c("s(age)" = 0.5)` or
`re_sd = c(site = 0.5)`.

You can also fix a smooth’s penalty directly inside the formula with
`sp`, just as in
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md). In
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md), a
fixed `sp` fixes the smooth scale at $`\tau = 1 / \sqrt{\text{sp}}`$
instead of estimating it:

``` r

fit_fixsp_b <- bcppo(
  hba1c ~ arm + baseline + s(age, sp = 10) + (1 | site),
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 5
)

avg_comparisons(fit_fixsp_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.142 0.0845    0.2
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

For the full prior hierarchy and parameterization, see [Bayesian model
and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md).

## Putting it together

``` r

fit_all <- cppo(
  hba1c ~ arm + baseline + s(age) + (1 | site),
  non_po = ~arm,
  data = diabetes_trial,
  cutoff = 7
)

avg_comparisons(fit_all, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.144     0.0294 4.89   <0.001 19.9 0.0862  0.202
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

And the same combined model with
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md):

``` r

fit_all_b <- bcppo(
  hba1c ~ arm + baseline + s(age) + (1 | site),
  non_po = ~arm,
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 6
)

avg_comparisons(fit_all_b, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.141 0.0801  0.202
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

Compared with the unadjusted model, the standard error has fallen from
3.22 to 2.94 points. Most of that comes from the baseline value. The
rest is worth having, but do not expect miracles from piling on
covariates.

## Good to know

- Do not use [`AIC()`](https://rdrr.io/r/stats/AIC.html) to decide
  whether you need a smooth or hospital effects. It favors the more
  complex model. Choose them from what you know about the study, before
  seeing the results.
- Predictions for a hospital that was not in the data use an average
  hospital. To predict for an average hospital on purpose, use
  `predict(fit, newdata, re_form = NA)`.
- The *effect of a covariate* can also vary across cutoffs:
  `non_po = ~ arm + baseline`. With `non_po = ~ s(baseline)` it can be
  curved as well. This needs a lot of data.
- Rows with missing covariates are dropped. In a trial, it is better to
  impute missing baseline values than to lose randomized patients.
