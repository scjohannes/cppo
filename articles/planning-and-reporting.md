# Planning and reporting

This page is a set of building blocks for a study that uses `cppo`. It
assumes you have read [Get started with
cppo](https://scjohannes.github.io/cppo/articles/cppo.md).

``` r

library(cppo)
library(marginaleffects)
```

## Decide before you see the data

Write these down in the protocol or analysis plan:

1.  **Why a target, and why this one.** If nothing speaks for a yes/no
    endpoint, compare means instead. If something does, say what it is
    and where the cutoff comes from.
2.  **The outcome and the target**, for example HbA1c at 24 weeks, 7.0%
    or lower. If values are reported to one decimal, the cutoff for the
    model is 7.05
    ([why](https://scjohannes.github.io/cppo/articles/detection-limits.html#rounded-values)).
3.  **The result to report.** Usually the difference in response rates
    with a 95% confidence interval
    ([`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)) or
    a 95% credible interval and posterior probability of benefit
    ([`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)).
4.  **The covariates.** At least the baseline value of the outcome, plus
    anything used to stratify the randomization.
5.  **Whether the treatment effect may vary across cutoffs** (`non_po`),
    and whether to use a window. See [Which one should I
    use?](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.html#which-one-should-i-use)
6.  **What counts as failure**: dropout, rescue medication, side
    effects. See [Composite
    endpoints](https://scjohannes.github.io/cppo/articles/composite-endpoints.md).
7.  **Missing outcomes** that do not count as failure: how many you
    expect, and how you will handle them. By default,
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
    leaves these patients out.
8.  **Sensitivity analyses.** Always include the logistic regression at
    the target.
9.  **Estimation engine and convergence plan.** For
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md),
    specify a fallback if optimization does not converge (for example:
    refit with `df` of 6, then 5, then 4, then fall back on the logistic
    regression). For
    [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md),
    pre-specify the priors
    ([`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)),
    the MCMC settings (`chains`, `iter_warmup`, `iter_sampling`,
    `seed`), any clinically meaningful threshold used for posterior
    probabilities (such as $`\Pr(\text{RD} > 0)`$ or
    $`\Pr(\text{RD} > 0.05)`$), and a sampling fallback (for example,
    raising `adapt_delta` to `0.95` or `0.99` if divergent transitions
    occur).

## Sample size

**The cautious way** is to plan the study for the logistic regression.
If one odds ratio applies at all cutoffs, `cppo` then has power to
spare. Otherwise, the study is still large enough for the logistic
regression, but `cppo` may have less power: when the drug works mainly
around the target, the model dilutes the effect with the smaller effects
elsewhere. If that is plausible, check it by simulation, as shown below.

**If you want to count on the gain**, there is a simple rule. Let $`p`$
be the proportion of all patients, both arms together, who reach the
target. Calculate the sample size for a comparison of two proportions
and multiply by

``` math
 3 \times p \times (1 - p). 
```

Suppose you expect 25% of patients to reach the target on control and
37% on the drug, so $`p = 0.31`$:

``` r

n_binary <- power.prop.test(p1 = 0.25, p2 = 0.37, power = 0.9)$n
p <- (0.25 + 0.37) / 2

# Patients per arm
c(logistic = ceiling(n_binary), cppo_one_odds_ratio = ceiling(n_binary * 3 * p * (1 - p)))
#>            logistic cppo_one_odds_ratio 
#>                 311                 199
```

The saving is smallest, 25%, when half of the patients reach the target.
It grows as the target gets harder or easier to reach. It rests on these
conditions:

- **One odds ratio applies at all cutoffs, and the analysis assumes
  so.** Do not use the smaller number if you plan to use `non_po`;
  simulate instead. To match the default model in our simulations,
  logistic regression would have needed 64% more patients. To match the
  model with `non_po_sp = 2`, it would have needed 23% more.
- The outcome is continuous, with few ties.
- The effect is moderate. For very large effects the rule is inaccurate.

Covariates that predict the outcome well increase the saving further.

**For anything more complicated, simulate.** First write a function that
creates a trial as you expect it to turn out, and check with a very
large trial that the response rates are what you had in mind:

``` r

make_trial <- function(n_per_arm) {
  arm <- rep(c("control", "drug"), each = n_per_arm)
  baseline <- rnorm(2 * n_per_arm, mean = 8.2, sd = 0.8)
  hba1c <- 7.62 +                     # average on control
    0.5 * (baseline - 8.2) -          # half of a higher baseline remains
    0.33 * (arm == "drug") +          # the drug lowers the average by 0.33
    0.5 * rlogis(2 * n_per_arm)       # random variation
  data.frame(arm, baseline, hba1c)
}

set.seed(1)
with(make_trial(100000), tapply(hba1c <= 7, arm, mean))
#> control    drug 
#>  0.2508  0.3746
```

Then analyze many such trials as planned. The share of significant
results is the power:

``` r

one_p_value <- function(n_per_arm) {
  fit <- cppo(
    hba1c ~ arm + baseline, non_po = ~arm, non_po_sp = 2,
    data = make_trial(n_per_arm), cutoff = 7
  )
  avg_comparisons(fit, variables = "arm")$p.value
}

p_values <- replicate(1000, one_p_value(n_per_arm = 250))
mean(p_values < 0.05)
```

Also simulate trials that break the assumption: one in which the drug
works only near the target, and one in which it has no effect at the
target but does something elsewhere. They tell you how much power you
could lose, and how often your analysis would claim an effect that is
not there.

## Text for the protocol

Adapt the parts in brackets.

### Frequentist protocol text (`cppo()`)

> The primary endpoint is the proportion of patients with \[HbA1c ≤
> 7.0%\] at \[week 24\]. The proportions will be estimated with a
> cumulative logit model for the continuous outcome, as implemented in
> the R package cppo \[version\]. The model includes treatment,
> \[baseline HbA1c and the stratification factors\]. The outcome
> distribution is represented by a monotone spline with 8 basis
> functions and a knot at \[7.0%; 7.05% if values are reported to one
> decimal\]. The treatment effect is allowed to vary across the outcome
> range, with a weak penalty toward a constant odds ratio (smoothing
> parameter fixed at 2). The treatment effect will be reported as the
> difference in the proportion of patients at or below \[7.0%\],
> standardized to the covariate distribution of the trial population,
> with a 95% confidence interval from the delta method.
>
> If the model does not converge, the number of basis functions will be
> reduced to 6, 5 and 4 in turn. If none of these models converges, the
> logistic regression below will be used instead.
>
> As a sensitivity analysis, the same difference will be estimated with
> a logistic regression for HbA1c ≤ 7.0% with the same covariates.
> \[Describe the handling of missing outcomes.\]

This describes `cppo(..., non_po = ~arm, non_po_sp = 2)`. If the penalty
is to be estimated, write “with a penalty toward a constant odds ratio
whose size is estimated by restricted maximum likelihood”. For the model
with a single odds ratio, replace the sentence about variation by: “The
treatment odds ratio is assumed constant across the outcome range
(proportional odds).”

For a composite endpoint with events after which the outcome is not
used, add:

> Patients who \[receive rescue medication or discontinue the study\]
> are counted as non-responders. The probability of this event will be
> modeled by logistic regression with the same covariates in all
> randomized patients, and the outcome by the model above in patients
> without the event. The response probability is the product of the
> probability of no event and the probability of reaching the target
> given no event.

For an event after which the outcome is still used, such as
hypoglycemia, add this instead:

> Patients with \[hypoglycemia\] are counted as non-responders. The
> probability of this event will be modeled by logistic regression with
> treatment, the same covariates and \[HbA1c at week 24\]. The response
> probability is obtained by averaging the probability of no event over
> the modeled distribution of \[HbA1c\] up to \[7.0%\].

### Bayesian protocol text (`bcppo()`) and pre-specifying priors

For a Bayesian analysis with
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md), write
the exact
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)
call into the statistical analysis plan (SAP) before unblinding. The
default priors are weakly informative and autoscaled to covariate units;
you can also specify explicit original-scale priors on key parameters
(such as a skeptical prior on the treatment log-odds ratio) and set the
non-proportional-odds scale `npo_sd`:

``` r

sap_priors <- bcppo_priors(
  beta_prior = list(armdrug = c(0, 1.0)),  # skeptical prior: 95% of prior mass within OR 0.14 to 7.1
  npo_sd = 0.7                             # pulls smoothly toward proportional odds
)
sap_priors
#> bcppo prior specification:
#>   Centered intercept : Normal(0, 5)
#>   Parametric slopes  : Normal(0, 2.5) [autoscaled]
#>   Slope overrides    : armdrug ~ Normal(0, 1)
#>   Baseline eta       : Normal(log(8/J), 2.5)
#>   1D smooth SD (tau) : Half-Student-t(df = 3)(0, 1.5)
#>   Random effect SD   : Half-Student-t(df = 3)(0, 1)
#>   Non-PO SD (tau)    : Half-Normal(0, 0.7)
```

Adapt this text for a Bayesian SAP:

> The primary endpoint will be analyzed with a Bayesian continuous
> partial proportional odds model implemented in
> [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) (R
> package cppo \[version\], `stanli` backend). The model includes
> treatment and \[baseline HbA1c\], with an 8-basis monotone cubic
> I-spline baseline having a knot at \[7.0%\] and treatment effect
> allowed to vary across cutoffs (`non_po = ~ arm`). Weakly informative
> priors from
> [`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)
> will be used \[state any custom overrides, e.g., `Normal(0, 1)` on the
> treatment log-odds ratio and `Half-Normal(0, 0.7)` on the
> non-proportional-odds scale\]. Posterior inference will use
> Hamiltonian Monte Carlo (4 chains, \[1000\] warmup and \[1000\]
> sampling iterations per chain, fixed seed). Convergence will be
> verified with
> [`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md)
> (0 divergent transitions, $`\hat{R} \le 1.01`$, bulk and tail ESS
> $`\ge 400`$); if divergences occur, `adapt_delta` will be increased to
> `0.95` and `0.99` in turn. Treatment effects will be summarized as
> standardized response rates, the risk difference with its 95%
> equal-tailed credible interval, and the posterior probability of
> benefit $`\Pr(\text{RD} > 0)`$ \[and $`\Pr(\text{RD} > 0.05)`$\].

See [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)
([`vignette("bayesian-model")`](https://scjohannes.github.io/cppo/articles/bayesian-model.md))
for the full generative model and prior reference.

What the terms mean:

- **Cumulative logit model:** a logistic regression for “at or below the
  cutoff”, for all cutoffs at once.
- **Monotone spline with a knot:** a flexible curve that can only go up,
  made of pieces that join at the knots. It describes how the percentage
  of patients at or below a cutoff rises with the cutoff.
- **Penalty, smoothing parameter:** how strongly the model resists
  letting the odds ratio vary. 2 is weak.
- **Restricted maximum likelihood:** the method that decides from the
  data how much the odds ratio may vary.
- **Standardized:** predicted for every patient under both treatments,
  then averaged. This is what
  [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
  does.
- **Delta method:** the usual way to get a standard error for a quantity
  calculated from a model.

## Text for the paper

**Methods.** Use the protocol text in the past tense.

### Frequentist results (`cppo()`)

**Results.**

> At 24 weeks, 91 of 250 patients (36.4%) on the drug and 60 of 250
> (24.0%) on control had an HbA1c of 7.0% or lower. The model-based
> response rates were 36.4% and 22.8%, a difference of 13.6 percentage
> points (95% CI 6.5 to 20.6). Logistic regression gave a difference of
> 12.2 points (95% CI 4.5 to 20.0).

Give the raw counts, the model-based estimates and the logistic
regression. Readers can then see that the model agrees with the data and
what it adds.

### Bayesian results (`bcppo()`) and posterior probabilities

With [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md),
[`avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
and
[`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
return posterior medians and 95% credible intervals directly from the
MCMC draws. Use
[`marginaleffects::posterior_draws()`](https://rdrr.io/pkg/marginaleffects/man/posterior_draws.html)
to compute direct posterior probabilities of any clinically relevant
risk difference:

``` r

fit_b <- bcppo(
  hba1c ~ arm + baseline,
  non_po = ~arm,
  non_po_sp = 2,
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 8
)

avg_predictions(fit_b, variables = "arm")
#> 
#>      arm Estimate 2.5 % 97.5 %
#>  control    0.230 0.186  0.276
#>  drug       0.365 0.311  0.415
#> 
#> Type: response
cmp_b <- avg_comparisons(fit_b, variables = "arm")
cmp_b
#> 
#>  Estimate  2.5 % 97.5 %
#>     0.135 0.0637  0.202
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control

# Posterior probabilities of clinically relevant benefit
rd_draws <- posterior_draws(cmp_b)$draw
c(
  "Pr(RD > 0)"    = mean(rd_draws > 0),
  "Pr(RD > 0.05)" = mean(rd_draws > 0.05),
  "Pr(RD > 0.10)" = mean(rd_draws > 0.10)
)
#>    Pr(RD > 0) Pr(RD > 0.05) Pr(RD > 0.10) 
#>        1.0000        0.9935        0.8415
```

In the Results section, pair the raw counts with the posterior response
rates, the risk difference and its 95% credible interval, and the
pre-specified posterior probability of clinical benefit (for example:
*“The Bayesian model estimated a risk difference of 13.6 percentage
points (95% CrI 6.7 to 20.4), with posterior probability \>0.99 of a
positive effect and 0.99 of a benefit exceeding 5 percentage points”*),
alongside the frequentist logistic regression check.

**Figure.** The percentage of patients at or below each cutoff, by arm,
observed and fitted, shows the result at the target and at all others.
The code is short:

``` r

library(ggplot2)

fit <- cppo(
  hba1c ~ arm + baseline, non_po = ~arm, non_po_sp = 2,
  data = diabetes_trial, cutoff = 7
)
grid <- seq(6, 11, by = 0.05)

fitted_curve <- function(a) {
  everyone <- transform(diabetes_trial, arm = factor(a, levels = levels(arm)))
  data.frame(arm = a, cutoff = grid, p = colMeans(predict(fit, everyone, cutoff = grid)))
}
curves <- rbind(fitted_curve("control"), fitted_curve("drug"))

ggplot(curves, aes(cutoff, p, color = arm)) +
  stat_ecdf(data = diabetes_trial, aes(x = hba1c, y = NULL), alpha = 0.4) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = 7, linetype = 2) +
  scale_color_manual(values = c(control = "#f47230", drug = "#257de0")) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
  coord_cartesian(xlim = c(6, 11)) +
  labs(x = "HbA1c at 24 weeks (%)", y = "Patients at or below")
```

![Percentage of patients at or below each HbA1c cutoff by arm, with
smooth fitted curves over stepped observed
percentages.](planning-and-reporting_files/figure-html/figure-1.png)

## Questions from reviewers

**“Why a cutoff at all?”** A fair question. Give your reason, for
example that the endpoint is established in the field and lets readers
compare trials. Then report the difference in means as well. The same
model provides it, with
`avg_comparisons(fit, variables = "arm", type = "mean")`, unless you
used a `window`.

**“The endpoint is binary. Why is the analysis not?”** The endpoint is a
statement about a measured quantity. Both analyses estimate the same
difference in proportions. The model uses the measured values to
estimate it more precisely. That dichotomizing costs information has
long been known ([Altman and Royston
2006](https://doi.org/10.1136/bmj.332.7549.1080)).

**“Isn’t this just a way to get a smaller p-value?”** It would be if the
method had been chosen after seeing the results. That is why it belongs
in the protocol. If one odds ratio applies at all cutoffs, its false
positive rate is close to 5%. With `non_po`, it stayed close to 5% in
our
[simulations](https://scjohannes.github.io/cppo/articles/simulation-study.md),
even when the odds ratio varied.

**“What if proportional odds does not hold?”** With `non_po = ~arm` and
a weak penalty, the model adapts. It can still be pulled a little toward
a single odds ratio. That is why the logistic regression, which does not
need the assumption, is reported alongside.

**“Why do the model-based percentages differ from the raw ones?”** They
are adjusted for covariates and smoothed using neighboring values.
Differences of one or two points are normal. Larger ones deserve a
closer look.

**“Can I see the odds ratio?”** Yes, but say which one. The coefficient
is an odds ratio *for patients with the same covariates*, and it is not
comparable between models with different covariates. See [The
estimand](https://scjohannes.github.io/cppo/articles/statistical-overview.html#the-estimand).

## When something looks wrong

### `cppo()` says it did not converge

The message includes a number called `grad_norm`. If it is tiny, such as
`3e-08`, the model has converged for practical purposes and just missed
a very strict criterion. If it is larger than about `1e-06`, do not use
the results: the estimate may look fine while the standard error is far
off. In both cases, refit with a smaller `df`:

``` r

cppo(hba1c ~ arm + baseline, non_po = ~arm, data = diabetes_trial, cutoff = 7, df = 6)
```

Go down to 5 or 4 if needed. In our simulations, this first happened in
about 4% of fits with `non_po` and an estimated penalty. If it persists,
check for a covariate that separates the outcome completely, for a tiny
group, or for an outcome with few distinct values.

### Checking a Bayesian fit (`bcppo_diagnostics()`)

Before reporting any
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
result, inspect the NUTS diagnostics:

``` r

bcppo_diagnostics(fit_b)
#> bcppo MCMC Diagnostics
#>   Chains: 4 | Warmup: 500 | Sampling: 500 (2000 total draws)
#>   Divergences:   0 (per chain: 0, 0, 0, 0)
#>   Max treedepth: 0 hits at depth 10
#>   E-BFMI:        min = 0.950 (per chain: 0.950, 0.997, 1.001, 1.042)
#>   Max R-hat:     1.008 | Min ESS bulk: 675.5 | Min ESS tail: 782.3
#>   Step size:     0.122, 0.117, 0.099, 0.141 | Metric: diag_e
#>   Wall time:     2.25s (warmup max 1.34s, sampling max 0.91s)
```

Use this reporting checklist:

- **Divergent transitions:** should be `0`. If any occur after warmup,
  refit with `adapt_delta = 0.95` (or `0.99`), tighten weakly identified
  smooth/non-PO prior scales in
  [`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md),
  or reduce `df`.
- **Max treedepth hits:** should be `0`. If transitions saturate the
  tree depth, raise `max_treedepth` (for example, `max_treedepth = 12`).
- **$`\hat{R}`$ and effective sample size:** aim for `Max R-hat <= 1.01`
  and both bulk and tail ESS of at least `400` so that 95% credible
  intervals are stable. If either is short, increase `iter_warmup` and
  `iter_sampling`.
- **E-BFMI:** should be at least `0.3` across all chains. Lower values
  point to slow tail exploration; stronger regularization or simpler
  `non_po` terms usually resolve it.

### The result differs a lot from logistic regression

First check the basics: the same patients, the same covariates, the same
direction (at or *below* the cutoff), and no values exactly at the
cutoff that are treated differently because of
[rounding](https://scjohannes.github.io/cppo/articles/detection-limits.html#rounded-values).

Then suspect proportional odds. Plot the odds ratios [by
cutoff](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.html#see-it-before-you-trust-it)
and try `non_po = ~arm`.

Some difference is expected, since the two use different information. As
a rough yardstick, the difference has a standard error of
`sqrt(se_glm^2 - se_cppo^2)`. More than twice that is a warning sign.
Less does not prove the model right, as [this
example](https://scjohannes.github.io/cppo/articles/composite-endpoints.html#check-against-the-observed-successes)
shows.

### The coefficient has the “wrong” sign

Positive means *higher* values are more likely, matching
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) and
[`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html). A logistic
regression for `y <= cutoff` has the opposite sign.

### The standard error is no smaller than with logistic regression

With `non_po`, the gain can be small, particularly when the odds ratio
does vary. With a narrow window, little information is left. And when
about half of the patients reach the target, a standard error about 13%
smaller is all to expect, unless the covariates predict the outcome
well.

### I get `NA`

You asked about a cutoff outside the `window`, or a percentile beyond a
detection limit. The data do not contain the answer.

### `marginaleffects` warns about the argument `cutoff`

The warning says that the argument is not known to be supported. It is,
and you can ignore it.

### It is slow

Most [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
models fit in well under a second. Smooth terms inside `non_po` and
random intercepts with hundreds of groups take longer, because the
number of parameters grows quickly. For
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md), the
Stan program compiles once per R session and is cached; after that, most
models sample in a few seconds across parallel chains.

## Cite the package

``` r

citation("cppo")
```

Give the version number as well. The package is young, and details may
change.
