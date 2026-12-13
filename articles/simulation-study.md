# How much does cppo gain, and when does it fail?

Real data never tell you whether an estimate was right. Simulated data
do. We created thousands of trials in which the true effect is known,
analyzed each with several methods, and counted how often and by how
much they missed.

**In short**, with 500 patients:

- **When one odds ratio applies at every cutoff**, the default `cppo`
  model had a mean squared error 39% lower than logistic regression.
  That is worth 64% more patients.
- **When that is wrong, the default model can fail badly.** In scenario
  D, the drug moves nobody across the target, and the model found a
  significant effect in 83% of trials. It should be 5%.
- **`non_po = ~arm` is much safer and can still fail.** Its type I error
  rate was close to 5%. But when the effect fades just above the target
  (E), its mean squared error was 20% *higher* than that of logistic
  regression, and confidence intervals contained the truth in 88% of
  trials instead of 95%.
- **With a fixed, weak penalty (`non_po_sp = 2`), results were reliable
  in all six scenarios.** The mean squared error was 11% to 20% lower
  than with logistic regression.
- **The augmented binary method** (Wason and Seaman 2013) achieved the
  lowest mean squared error under an exact homoscedastic normal shift
  (41% below logistic regression), where `cppo` came close (34% lower).
  When normality or equal variance failed — under right skewness,
  heavy-tail harm (C), heteroscedasticity (D), or varying effects (B, E)
  — its bias grew and 95% interval coverage dropped as low as 21%.
- **A window helps when the trouble is in the tails.** Near the target,
  it makes little difference.

## The estimand

Let $`A`$ be the randomized treatment (1 for the drug, 0 for control),
$`L`$ the baseline covariate and $`Y`$ the continuous outcome, where
lower is better. $`Y^{a}`$ is the outcome a patient would have under
treatment $`a`$ (Hernán and Robins 2020). With the target $`c = 7`$, the
estimand is the causal risk difference

``` math
\psi = \Pr[Y^{a=1} \le c] - \Pr[Y^{a=0} \le c].
```

In words: the percentage of patients who would reach the target if
everyone got the drug, minus the percentage if everyone got control. The
probabilities refer to the population from which the patients in each
trial are drawn. The estimand is marginal over $`L`$ and free of any
model.

**Identification.** Treatment is randomized, so the arms are
exchangeable, overall and for patients with the same baseline:
$`Y^{a} \perp\!\!\!\perp A`$ and $`Y^{a} \perp\!\!\!\perp A \mid L`$.
Positivity holds as well. With consistency ($`Y = Y^{a}`$ for patients
with $`A = a`$), standardization gives

``` math
\Pr[Y^{a} \le c] = \int \Pr[Y \le c \mid A = a, L = l] \, dF_L(l).
```

**Estimation.** Every method here estimates this same quantity. Each
fits a model for $`\Pr[Y \le c \mid A, L]`$ and averages its predictions
over the $`n`$ patients in the trial:

``` math
\hat\psi = \frac{1}{n} \sum_{i=1}^{n} \left\{ \widehat{\Pr}[Y \le c \mid A = 1, L = L_i] -
\widehat{\Pr}[Y \le c \mid A = 0, L = L_i] \right\}.
```

Only the model differs. Logistic regression uses $`I(Y \le c)`$, the
augmented binary method fits a parametric normal linear model to $`Y`$,
and `cppo` fits a semiparametric cumulative logit model to $`Y`$.

**The null hypothesis** tested is $`\psi = 0`$. Two sharp null
hypotheses, which are about every patient $`i`$, imply it:

- **At the target:** $`I(Y_i^{a=1} \le c) = I(Y_i^{a=0} \le c)`$. The
  drug may change the outcome, but it moves nobody across the target.
- **For the whole outcome:** $`Y_i^{a=1} = Y_i^{a=0}`$. The drug does
  nothing to anyone.

The second implies the first. The difference matters for any method that
uses the whole outcome.

## The simulated trials

Each trial has two arms, one baseline covariate that predicts the
outcome, and a target of 7. About 28% of control patients reach it.
There are six main scenarios (with logistic outcome errors), which
differ in what the drug does:

![True odds ratio of drug versus control at every cutoff, in six panels.
A: constant at about 2. B: rising from 1 below 6.2 to high values. C:
constant up to 8.2, then falling below 1. D: below 1 to the left of the
target, exactly 1 at the target and above 1 to the right. E: constant at
2 up to the target, then falling to 1 at 8.5. F: 1
everywhere.](simulation-study_files/figure-html/scenarios-1.png)

- **A. Constant odds ratio.** The ideal case for `cppo`.
- **B. Odds ratio grows.** The drug pulls down high values and leaves
  low ones alone, as with glucose in [When the effect differs across
  cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md).
- **C. Harm in severe cases.** A constant odds ratio for most patients,
  but those with high values get worse.
- **D. No effect at the target.** The drug pulls all outcomes toward 7,
  from both sides, but moves nobody across. The sharp null hypothesis
  holds at the target only.
- **E. Effect fades above the target.** The drug helps patients who are
  close to the target and does nothing for those far above it.
- **F. No effect at all.** The sharp null hypothesis holds for the whole
  outcome.

The methods compared on the exact same simulated trials:

- **Logistic regression** ([`glm()`](https://rdrr.io/r/stats/glm.html))
  on reaching the target, standardized with
  [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html).
- **Augmented binary** (Wason and Seaman 2013): fits a parametric normal
  linear model $`Y \mid A, L \sim \mathcal{N}(x^\top \gamma, \sigma^2)`$
  by ordinary least squares, estimates
  $`\Pr[Y \le c \mid A, L] = \Phi((c - x^\top \hat\gamma) / \hat\sigma)`$,
  and standardizes over the sample with delta-method standard errors
  across $`(\hat\gamma, \log\hat\sigma)`$ (using
  $`\widehat{\mathrm{Var}}(\hat\gamma) = \hat\sigma^2 (X^\top X)^{-1}`$
  and $`\widehat{\mathrm{Var}}(\log\hat\sigma) = \frac{1}{2(n - p)}`$,
  independent under normality).
- **cppo, one odds ratio:** the default
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fit.
- **cppo, non_po:** `non_po = ~arm`, with the penalty estimated.
- **cppo, non_po, fixed penalty:** the same with `non_po_sp = 2`.
- The `cppo` models with one odds ratio and with an estimated penalty
  also with a **window** from 6.5 to 8, which keeps the exact values of
  50% to 60% of patients.

All adjust for baseline. There were 2,000 trials per scenario and sample
size, and 10,000 in D and F, where we estimate the type I error rate.
The true $`\psi`$ comes from both potential outcomes of 4 million
simulated patients. A further pair of scenarios below compares an exact
homoscedastic normal shift against its right-skewed (log-normal)
transformation.

We judge the methods by

- **bias**, $`E[\hat\psi] - \psi`$, and the **standard deviation** of
  $`\hat\psi`$,
- **mean squared error**, $`E[(\hat\psi - \psi)^2]`$, which combines the
  two,
- the **type I error rate**, the probability of $`p < 0.05`$ when
  $`\psi = 0`$,
- the **coverage** of 95% confidence intervals.

## Bias and precision

![Estimates of each method in six scenarios, shown as average error with
a bar covering the middle 95 percent of trials. Logistic regression is
centered on zero with the widest bars. Augmented binary and cppo with
one odds ratio have the shortest bars, but both are shifted in scenarios
B, C, D and E; augmented binary is especially far off in scenario C.
cppo with non_po is close to zero except in E, where it is shifted to
the left unless the penalty is
fixed.](simulation-study_files/figure-html/main-figure-1.png)

**When a constant shift holds (A and F)**, every continuous-outcome
method is much more precise than logistic regression. In A, `cppo` is
unbiased and allowing the odds ratio to vary costs little: the gain in
precision is worth 56% more patients instead of 64%. Augmented binary
matches that precision (67% more patients), with a modest -0.7-point
bias because logistic errors have slightly heavier tails than a normal
distribution. Under the global null (F), all methods are unbiased.

**When the effect varies across cutoffs or variance shifts (B and D)**,
both `cppo` with one odds ratio and augmented binary are precise and
wrong. Single-odds-ratio `cppo` is off by 5.0 points in B and by 8.0
points in D; augmented binary is off by 4.4 points in B and 7.7 points
in D. Both assume a single shift across the whole distribution and carry
effects from other parts of the scale over to the target. A window does
not repair this for `cppo`, since the odds ratio also changes inside the
window.

**When the problem is far from the target (C)**, the difference between
rank-based and normal models is stark. `cppo` with one odds ratio is off
by 1.9 points, and a window removes the bias entirely (+0.1 points).
Augmented binary is off by 7.4 points — more than half of the true
13.5-point benefit — and its power drops to 52% (against 93% for
logistic regression), because ordinary least squares mean and variance
estimates are heavily pulled by the severe upper-tail patients in the
drug arm.

**When the effect sits at the target and fades above it (E)**, both
parametric and proportional-odds pooling pull the estimate down.
Augmented binary loses 6.2 of 13.5 points and finds an effect in only
71% of trials. With one odds ratio, `cppo` loses 5.4 points (76% against
92% for logistic regression). With `non_po`, 2.4 points are lost because
the gradual bend is hard to detect reliably, so the estimated penalty
stays strong and pulls toward a single odds ratio.

**In the other scenarios, `non_po` has little bias**: at most 0.6 points
with 500 patients and 1.1 points with 200.

**With the penalty fixed at 2**, the pull is always weak. The bias is at
most 1.1 points anywhere, including E. The price is a smaller gain when
one odds ratio does apply, worth 23% more patients in A.

### The odds ratios behind the estimates

Each logistic and `cppo` model also implies an odds ratio at every
cutoff, and the risk difference at the target follows from it. Click
through the methods to see how much of the true curve each one finds in
the six scenarios:

What does each method find?

The odds ratio of drug versus control at every cutoff, as each method
estimates it, in all six scenarios. Dashed: the truth. Thick: the
average over all simulated trials (on the log scale). Thin: individual
trials. The vertical line marks the target of 7.

With 500 patients, the figure shows where the bias in the table above
comes from:

- **One odds ratio** draws a flat line, a compromise between all
  cutoffs. In D it puts the odds ratio at the target at 1.59 on average,
  where the truth is 1.
- **`non_po`** follows the true curve on average near the target in B, C
  and D, and flattens it toward the ends, where few patients are. In E,
  it rounds off the bend at the target: the average odds ratio there is
  1.80, where the truth is 2.01. That is its bias in E.
- **With the fixed penalty**, the average follows the bend more closely,
  at 1.94. The curves of single trials vary more.
- **Logistic regression** is right on average wherever it gives an
  estimate, but single trials scatter widely, and near the ends many
  trials give no estimate at all.

With 200 patients, the estimated penalty pulls harder toward a single
odds ratio. In B, the average odds ratio of `non_po` at a cutoff of 10
is 8.75, against 10.24 with 500 patients and a true 14.69.

## Mean squared error

A biased but precise estimate can be closer to the truth than an
unbiased and noisy one. The mean squared error (MSE) weighs the two: it
is the squared bias plus the variance.

![Mean squared error of each method in six scenarios with 500 patients,
split into variance and squared bias. Augmented binary and cppo with one
odds ratio have the lowest error in A and F but a much larger one than
logistic regression in B, D and E, and augmented binary also has more
than four times the error of logistic regression in C, most of it
squared bias. cppo with non_po and a fixed penalty is below logistic
regression in every
scenario.](simulation-study_files/figure-html/mse-figure-1.png)

- **One odds ratio** has the smallest MSE when its assumption holds:
  0.61 times that of logistic regression in A and 0.52 times in F. When
  the assumption fails near the target, bias dominates, and the MSE is
  up to 5.0 times as large.
- **Augmented binary** behaves similarly in A (0.63 times logistic
  regression) and F (0.53 times), but is hit hard whenever normality or
  equal variance breaks down: its MSE rises to 1.75 times logistic
  regression in B, 4.15 times in C, 4.73 times in D, and 2.98 times in
  E.
- **`non_po` with an estimated penalty** has a lower MSE than logistic
  regression in every scenario except E. There it is 1.20 times as
  large.
- **`non_po` with the fixed penalty** has a lower MSE than logistic
  regression in every scenario, at 0.80 to 0.89 times.

**Bias counts for more as trials get larger**, because the variance
shrinks and the bias need not. In E, the relative MSE of `non_po` with
an estimated penalty is 0.96 with 200 patients and 1.20 with 500.

## Type I error

When $`\psi = 0`$, only 5% of trials should come out significant. The
table shows how many did:

| Method | D, 200 patients | D, 500 patients | F, 200 patients | F, 500 patients |
|:---|---:|---:|---:|---:|
| Logistic regression | 5.4% | 5.2% | 5.3% | 5.1% |
| Augmented binary | 42.4% | 79.5% | 5.1% | 4.8% |
| cppo, one odds ratio | 46.8% | 83.5% | 5.4% | 4.8% |
| cppo, one odds ratio, window | 35.6% | 69.3% | 5.4% | 5.0% |
| cppo, non_po | 6.2% | 5.0% | 5.0% | 4.3% |
| cppo, non_po, window | 6.4% | 5.4% | 4.9% | 4.6% |
| cppo, non_po, fixed penalty | 4.8% | 4.8% | 4.6% | 4.6% |

With 10,000 trials, a rate of 5% is estimated to within about ±0.4
points.

**When the drug does nothing at all (F)**, one odds ratio of 1 applies
at every cutoff and the arms share the same symmetric distribution. All
methods keep the type I error rate close to 5%, between 4.3% and 5.4%.

**When the drug only does nothing at the target (D)**, neither `cppo`
with one odds ratio nor augmented binary is a valid test of
$`\psi = 0`$. Both pick up the change in spread and mean away from the
target and report a false effect at the target — 83.5% of 500-patient
trials for single-odds-ratio `cppo` and 79.5% for augmented binary —
more often the larger the trial. With a window, the same happens. Models
with `non_po` adapt. With the fixed penalty, the rate is 4.8% with 200
patients and 4.8% with 500. With an estimated penalty, it is slightly
too high with 200 patients (6.2%) and 5.0% with 500.

So if you want to test for an effect *at the target*, use a model that
lets the odds ratio vary. A significant result from a constant-shift
model — whether proportional odds or normal linear — only shows that the
drug does something somewhere in the outcome range.

## Confidence intervals

A 95% confidence interval should contain the truth in 95% of trials.

![Coverage of 95 percent confidence intervals by method and scenario,
for 200 and 500 patients. Logistic regression is near 95 percent
everywhere. Augmented binary and cppo with one odds ratio fall far below
in scenarios B, D and E, and augmented binary also collapses in scenario
C. cppo with non_po is near 95 percent except in
E.](simulation-study_files/figure-html/coverage-figure-1.png)

With one odds ratio, `cppo` intervals are reliable in A and F. In B they
contain the truth in only 60% of trials with 500 patients, in D in 17%,
and in E in 57%. Augmented binary shows the same pattern and
additionally collapses in C: with 500 patients, coverage is 69% in B,
30% in C, 21% in D, and 44% in E (93% in A due to the slight
logistic-versus-normal tail mismatch). **More patients make it worse:**
the interval gets narrower around the wrong value.

With `non_po`, coverage is between 93.8% and 95.7% in all scenarios but
E. In E it is 91% with 200 patients and 88% with 500. With the fixed
penalty, it is never below 94.0%.

### All numbers

500 patients

|     | Method                       | Bias |  SD | Mean SE | RMSE | 95% CI covers | p \< 0.05 |
|:----|:-----------------------------|-----:|----:|--------:|-----:|--------------:|----------:|
| A   | Logistic regression          |  0.0 | 4.0 |     3.9 |  4.0 |         94.7% |       93% |
|     | Augmented binary             | -0.7 | 3.1 |     3.0 |  3.2 |         93.1% |       99% |
|     | cppo, one odds ratio         |  0.0 | 3.1 |     3.0 |  3.1 |         94.0% |       99% |
|     | cppo, one odds ratio, window |  0.0 | 3.2 |     3.1 |  3.2 |         94.6% |       99% |
|     | cppo, non_po                 |  0.0 | 3.2 |     3.2 |  3.2 |         94.4% |       99% |
|     | cppo, non_po, window         |  0.0 | 3.3 |     3.3 |  3.3 |         94.8% |       98% |
|     | cppo, non_po, fixed penalty  |  0.0 | 3.6 |     3.6 |  3.6 |         94.8% |       96% |
| B   | Logistic regression          | +0.1 | 4.0 |     3.9 |  4.0 |         94.0% |       80% |
|     | Augmented binary             | +4.4 | 2.9 |     2.9 |  5.2 |         68.7% |      100% |
|     | cppo, one odds ratio         | +5.0 | 2.9 |     2.9 |  5.8 |         59.9% |      100% |
|     | cppo, one odds ratio, window | +4.4 | 3.0 |     3.0 |  5.3 |         68.5% |      100% |
|     | cppo, non_po                 | +0.6 | 3.4 |     3.5 |  3.5 |         95.0% |       90% |
|     | cppo, non_po, window         | +0.8 | 3.5 |     3.5 |  3.6 |         95.0% |       90% |
|     | cppo, non_po, fixed penalty  | +0.1 | 3.5 |     3.6 |  3.5 |         94.8% |       86% |
| C   | Logistic regression          |  0.0 | 3.9 |     3.9 |  3.9 |         94.5% |       93% |
|     | Augmented binary             | -7.4 | 3.1 |     3.0 |  8.0 |         29.8% |       52% |
|     | cppo, one odds ratio         | -1.9 | 3.0 |     3.0 |  3.6 |         90.7% |       97% |
|     | cppo, one odds ratio, window | +0.1 | 3.0 |     3.1 |  3.0 |         95.0% |       99% |
|     | cppo, non_po                 | +0.1 | 3.4 |     3.6 |  3.4 |         95.2% |       97% |
|     | cppo, non_po, window         |  0.0 | 3.2 |     3.3 |  3.2 |         95.3% |       98% |
|     | cppo, non_po, fixed penalty  | +0.1 | 3.5 |     3.6 |  3.5 |         95.2% |       97% |
| D   | Logistic regression          | +0.1 | 3.8 |     3.7 |  3.8 |         94.8% |        5% |
|     | Augmented binary             | +7.7 | 2.7 |     2.8 |  8.2 |         20.5% |       79% |
|     | cppo, one odds ratio         | +8.0 | 2.7 |     2.7 |  8.4 |         16.5% |       83% |
|     | cppo, one odds ratio, window | +6.9 | 2.8 |     2.8 |  7.4 |         30.7% |       69% |
|     | cppo, non_po                 | +0.5 | 3.3 |     3.5 |  3.4 |         95.0% |        5% |
|     | cppo, non_po, window         | +0.7 | 3.4 |     3.4 |  3.5 |         94.6% |        5% |
|     | cppo, non_po, fixed penalty  | +0.2 | 3.4 |     3.4 |  3.4 |         95.2% |        5% |
| E   | Logistic regression          | -0.1 | 4.0 |     3.9 |  4.0 |         94.2% |       92% |
|     | Augmented binary             | -6.2 | 3.0 |     2.9 |  6.9 |         43.5% |       71% |
|     | cppo, one odds ratio         | -5.4 | 3.2 |     3.0 |  6.2 |         57.0% |       76% |
|     | cppo, one odds ratio, window | -4.3 | 3.3 |     3.2 |  5.4 |         71.5% |       83% |
|     | cppo, non_po                 | -2.4 | 3.7 |     3.6 |  4.4 |         87.5% |       88% |
|     | cppo, non_po, window         | -2.0 | 3.8 |     3.6 |  4.2 |         89.8% |       89% |
|     | cppo, non_po, fixed penalty  | -0.9 | 3.7 |     3.6 |  3.8 |         94.0% |       93% |
| F   | Logistic regression          |  0.0 | 3.8 |     3.7 |  3.8 |         94.9% |        5% |
|     | Augmented binary             |  0.0 | 2.7 |     2.8 |  2.7 |         95.2% |        5% |
|     | cppo, one odds ratio         |  0.0 | 2.7 |     2.7 |  2.7 |         95.2% |        5% |
|     | cppo, one odds ratio, window |  0.0 | 2.8 |     2.9 |  2.8 |         95.0% |        5% |
|     | cppo, non_po                 |  0.0 | 2.9 |     2.9 |  2.9 |         95.7% |        4% |
|     | cppo, non_po, window         |  0.0 | 3.0 |     3.1 |  3.0 |         95.4% |        5% |
|     | cppo, non_po, fixed penalty  |  0.0 | 3.4 |     3.4 |  3.4 |         95.4% |        5% |

200 patients

|     | Method                       | Bias |  SD | Mean SE | RMSE | 95% CI covers | p \< 0.05 |
|:----|:-----------------------------|-----:|----:|--------:|-----:|--------------:|----------:|
| A   | Logistic regression          |  0.0 | 6.1 |     6.2 |  6.1 |         95.0% |       59% |
|     | Augmented binary             | -0.7 | 4.7 |     4.7 |  4.8 |         94.5% |       78% |
|     | cppo, one odds ratio         | +0.1 | 4.8 |     4.8 |  4.8 |         95.0% |       81% |
|     | cppo, one odds ratio, window |  0.0 | 4.9 |     4.9 |  4.9 |         94.5% |       79% |
|     | cppo, non_po                 | +0.1 | 4.9 |     5.0 |  4.9 |         95.4% |       77% |
|     | cppo, non_po, window         |  0.0 | 5.1 |     5.2 |  5.1 |         95.0% |       75% |
|     | cppo, non_po, fixed penalty  |  0.0 | 5.3 |     5.5 |  5.3 |         95.5% |       69% |
| B   | Logistic regression          |  0.0 | 6.1 |     6.1 |  6.1 |         95.2% |       42% |
|     | Augmented binary             | +4.2 | 4.4 |     4.7 |  6.1 |         86.0% |       90% |
|     | cppo, one odds ratio         | +4.9 | 4.5 |     4.6 |  6.7 |         81.4% |       92% |
|     | cppo, one odds ratio, window | +4.3 | 4.7 |     4.7 |  6.4 |         85.4% |       88% |
|     | cppo, non_po                 | +1.1 | 5.3 |     5.4 |  5.4 |         94.3% |       60% |
|     | cppo, non_po, window         | +1.3 | 5.3 |     5.5 |  5.5 |         94.8% |       61% |
|     | cppo, non_po, fixed penalty  | +0.2 | 5.4 |     5.5 |  5.4 |         95.0% |       52% |
| C   | Logistic regression          | -0.1 | 6.2 |     6.2 |  6.2 |         94.4% |       58% |
|     | Augmented binary             | -7.3 | 5.1 |     4.8 |  8.9 |         65.5% |       28% |
|     | cppo, one odds ratio         | -1.8 | 5.0 |     4.8 |  5.3 |         92.1% |       67% |
|     | cppo, one odds ratio, window |  0.0 | 5.0 |     4.9 |  5.0 |         94.5% |       79% |
|     | cppo, non_po                 | -0.1 | 5.3 |     5.5 |  5.3 |         95.7% |       71% |
|     | cppo, non_po, window         |  0.0 | 5.1 |     5.2 |  5.1 |         95.3% |       75% |
|     | cppo, non_po, fixed penalty  |  0.0 | 5.5 |     5.6 |  5.5 |         95.5% |       69% |
| D   | Logistic regression          |  0.0 | 6.0 |     5.9 |  6.0 |         94.6% |        5% |
|     | Augmented binary             | +7.7 | 4.3 |     4.4 |  8.8 |         57.6% |       42% |
|     | cppo, one odds ratio         | +7.9 | 4.3 |     4.3 |  9.0 |         53.2% |       47% |
|     | cppo, one odds ratio, window | +6.8 | 4.4 |     4.4 |  8.1 |         64.4% |       36% |
|     | cppo, non_po                 | +1.1 | 5.3 |     5.4 |  5.4 |         93.8% |        6% |
|     | cppo, non_po, window         | +1.5 | 5.4 |     5.4 |  5.6 |         93.6% |        6% |
|     | cppo, non_po, fixed penalty  | +0.4 | 5.2 |     5.3 |  5.2 |         95.2% |        5% |
| E   | Logistic regression          | +0.2 | 6.1 |     6.2 |  6.1 |         95.2% |       60% |
|     | Augmented binary             | -6.2 | 4.6 |     4.6 |  7.7 |         74.1% |       36% |
|     | cppo, one odds ratio         | -5.2 | 4.8 |     4.8 |  7.1 |         81.0% |       41% |
|     | cppo, one odds ratio, window | -4.1 | 4.9 |     5.0 |  6.4 |         87.1% |       47% |
|     | cppo, non_po                 | -2.8 | 5.3 |     5.4 |  6.0 |         91.5% |       49% |
|     | cppo, non_po, window         | -2.3 | 5.3 |     5.5 |  5.8 |         92.8% |       53% |
|     | cppo, non_po, fixed penalty  | -1.1 | 5.3 |     5.6 |  5.4 |         95.2% |       61% |
| F   | Logistic regression          | +0.1 | 5.9 |     5.9 |  5.9 |         94.7% |        5% |
|     | Augmented binary             | +0.1 | 4.4 |     4.4 |  4.4 |         95.0% |        5% |
|     | cppo, one odds ratio         | +0.1 | 4.4 |     4.3 |  4.4 |         94.6% |        5% |
|     | cppo, one odds ratio, window | +0.1 | 4.6 |     4.5 |  4.6 |         94.6% |        5% |
|     | cppo, non_po                 | +0.1 | 4.6 |     4.7 |  4.6 |         95.0% |        5% |
|     | cppo, non_po, window         | +0.1 | 4.8 |     4.9 |  4.8 |         95.1% |        5% |
|     | cppo, non_po, fixed penalty  | +0.1 | 5.2 |     5.3 |  5.2 |         95.4% |        5% |

Bias, SD (the standard deviation of the estimates), mean SE and RMSE
(the square root of the MSE) are in percentage points. The true
differences are 13.5 (A), 10.8 (B), 13.5 (C), 13.5 (E) and 0 (D and F)
points. With 2,000 trials, a true coverage of 95% is estimated to within
about ±1 point.

## Outcome shape: normal versus skewed

The six scenarios above all used logistic errors, where `cppo` has the
right link function. To test the parametric assumption of the augmented
binary method on its home ground — and when the outcome distribution is
skewed — we simulated 2,000 trials under two further distributions:

- **Normal shift.** $`Y = 7.6 - 0.4 A + 0.5 L + \varepsilon`$ with
  $`\varepsilon \sim \mathcal{N}(0, 1)`$ and target $`c = 7`$ (about 30%
  control response rate, true risk difference 13.3 points). Here the
  augmented binary model is the exact parametric maximum likelihood
  estimator.
- **Right-skewed (log-normal).** $`Y = \exp(Y_{\text{normal}} - 7)`$
  with target $`c = 1`$. This is a strictly increasing transformation of
  the normal scenario — identical control rate and true risk difference
  — resembling skewed biomarkers such as urine albumin.

![Average error and range of 95 percent of trials under a normal shift
and a right-skewed log-normal outcome with 500 patients. Under a normal
shift, augmented binary is centered on zero with the shortest bar, and
cppo is almost as narrow. Under the right-skewed transformation, cppo
and logistic regression are unchanged, while augmented binary shifts
sharply to the
left.](simulation-study_files/figure-html/dist-figure-1.png)

| Outcome | Method | Bias | SD | RMSE | Rel. MSE | 95% CI covers | p \< 0.05 |
|:---|:---|---:|---:|---:|---:|---:|---:|
| Normal shift | Logistic regression | 0.0 | 3.8 | 3.8 | 1.00 | 96.2% | 92% |
|  | Augmented binary | -0.1 | 2.9 | 2.9 | 0.59 | 96.0% | 100% |
|  | cppo, one odds ratio | +0.3 | 3.1 | 3.1 | 0.66 | 95.0% | 100% |
|  | cppo, non_po | +0.2 | 3.1 | 3.2 | 0.69 | 95.5% | 99% |
|  | cppo, non_po, fixed penalty | -0.1 | 3.5 | 3.5 | 0.84 | 95.8% | 96% |
| Right-skewed (log-normal) | Logistic regression | 0.0 | 4.0 | 4.0 | 1.00 | 94.5% | 91% |
|  | Augmented binary | -4.0 | 3.0 | 5.0 | 1.56 | 77.0% | 86% |
|  | cppo, one odds ratio | +0.3 | 3.1 | 3.1 | 0.61 | 95.5% | 99% |
|  | cppo, non_po | +0.1 | 3.2 | 3.2 | 0.65 | 95.9% | 99% |
|  | cppo, non_po, fixed penalty | -0.1 | 3.6 | 3.6 | 0.82 | 95.0% | 95% |

200 patients

| Outcome | Method | Bias | SD | RMSE | Rel. MSE | 95% CI covers | p \< 0.05 |
|:---|:---|---:|---:|---:|---:|---:|---:|
| Normal shift | Logistic regression | 0.0 | 6.2 | 6.2 | 1.00 | 95.5% | 56% |
|  | Augmented binary | 0.0 | 4.7 | 4.7 | 0.57 | 95.2% | 81% |
|  | cppo, one odds ratio | +0.5 | 4.9 | 5.0 | 0.64 | 95.0% | 80% |
|  | cppo, non_po | +0.3 | 5.1 | 5.1 | 0.68 | 95.8% | 75% |
|  | cppo, non_po, fixed penalty | 0.0 | 5.6 | 5.6 | 0.81 | 95.7% | 66% |
| Right-skewed (log-normal) | Logistic regression | +0.2 | 6.3 | 6.3 | 1.00 | 95.2% | 57% |
|  | Augmented binary | -3.8 | 4.6 | 6.0 | 0.89 | 88.6% | 52% |
|  | cppo, one odds ratio | +0.4 | 5.1 | 5.1 | 0.65 | 94.0% | 80% |
|  | cppo, non_po | +0.2 | 5.2 | 5.2 | 0.68 | 94.4% | 75% |
|  | cppo, non_po, fixed penalty | 0.0 | 5.6 | 5.6 | 0.80 | 95.2% | 65% |

**Under an exact homoscedastic normal shift**, augmented binary is the
gold standard: unbiased, 96.0% coverage, and a mean squared error 41%
lower than logistic regression (70% worth of extra patients). Without
assuming normality, `cppo` with one odds ratio comes close (34% lower
MSE, 95.0% coverage), with only a +0.3-point bias from fitting a logit
link to a probit shift — which `non_po` with a fixed penalty removes
(-0.1 points).

**Under the right-skewed transformation**, `cppo` and logistic
regression are virtually unchanged, because the monotone spline
$`\alpha(y)`$ adapts automatically to the shape of the outcome
distribution. Augmented binary on the raw scale loses 4.0 points of
bias, its MSE climbs to 1.56 times that of logistic regression, and 95%
interval coverage drops to 77.0% with 500 patients (88.6% with 200). If
the right normalizing transformation is known before seeing the data
(here $`\log Y`$), applying augmented binary on the transformed scale
recovers the normal-shift row; `cppo` attains near-optimal precision
without requiring the analyst to pick a transformation, and still adapts
via `non_po` when treatment effects vary across cutoffs (where no single
transformation yields a homoscedastic normal shift).

## The gain depends on the target

How much there is to gain depends on how many patients reach the target.
Theory predicts the gain when one odds ratio applies (see [cppo for
statisticians](https://scjohannes.github.io/cppo/articles/statistical-overview.html#where-the-efficiency-comes-from)).
The simulations agree:

![Extra patients that logistic regression would need to match cppo, by
the percentage of patients at or below the cutoff. Curves from theory
are lowest, at 33 percent, in the middle, and rise steeply toward 10 and
90 percent. Simulated points lie close to the curves. The window curve
is slightly
lower.](simulation-study_files/figure-html/efficiency-figure-1.png)

The gain is smallest in the middle, where a yes/no split loses least,
and large for targets that few or nearly all patients reach. The window
costs little in the middle and more at the ends, where fewer exact
values remain.

## Composite endpoints

Finally, trials with 500 patients in which success also requires the
absence of an event, as in [Composite
endpoints](https://scjohannes.github.io/cppo/articles/composite-endpoints.md).
Rescue medication depends on treatment and baseline. Hypoglycemia
depends on treatment and on the outcome itself. One odds ratio holds for
the outcome (with logistic errors). Alongside
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md),
we evaluate the two-component augmented binary estimator of Wason and
Seaman (2013), pairing the same logistic event model with a normal
linear model for the continuous outcome (fitted among patients without
rescue for the rescue endpoint, and integrated over $`Y \le c`$ via
Gauss–Legendre quadrature for hypoglycemia).

| Event             | Method                         | Bias |  SD | RMSE | 95% CI covers |
|:------------------|:-------------------------------|-----:|----:|-----:|--------------:|
| Rescue medication | Logistic regression on success |  0.0 | 3.8 |  3.8 |         94.3% |
|                   | Augmented binary               | -0.5 | 3.0 |  3.0 |         94.9% |
|                   | Two-part model, matching type  | +0.1 | 3.0 |  3.0 |         95.0% |
|                   | Drop patients with the event   | -0.8 | 3.3 |  3.4 |         94.3% |
| Hypoglycemia      | Logistic regression on success | -0.1 | 3.7 |  3.7 |         94.2% |
|                   | Augmented binary               | -1.1 | 2.7 |  2.9 |         92.0% |
|                   | Two-part model, matching type  |  0.0 | 2.7 |  2.7 |         94.9% |
|                   | Two-part model, `"ltfu"`       | +0.5 | 2.8 |  2.8 |         93.2% |
|                   | Multiply overall rates         | +3.1 | 2.4 |  3.9 |         84.5% |
|                   | Drop patients with the event   | +6.5 | 3.1 |  7.2 |         41.9% |

The two-part `cppo` model is unbiased when its type matches the event,
and more precise than logistic regression on the composite.

For **rescue medication**, the augmented binary estimator matches the
two-part `cppo` model in precision (SD 3.0 points, coverage 94.9%), with
a small -0.5-point bias from the logistic outcome tails.

For **hypoglycemia**, which is related to low values of the outcome, the
shortcuts fail. Multiplying the overall rates ignores that low values
and hypoglycemia go together, and is off by 3.1 points. Dropping the
patients with an event answers a different question and is off by 6.5
points. The `cppo` model of type `"ltfu"`, which is meant for events
after which the outcome is not used, is only slightly off here.
Integrating the logistic event model over the normal outcome density in
the augmented binary estimator reduces the error compared with the
shortcuts, but amplifies the normal-versus-logistic tail mismatch below
the cutoff, leaving a bias of -1.1 points (coverage 92.0%).

## Convergence

In 3.5% of fits with `non_po` and an estimated penalty,
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) warned
that it had not converged. We then refitted with `df` of 6, 5 and 4
until it did, as the documentation recommends, and used that result. For
the default model this happened in 0.0% of fits.

## Limits of this study

- Outcomes in the six main scenarios had logistic errors and one
  covariate with a constant odds ratio; the outcome-shape study added
  normal and log-normal errors, while other shapes (such as bimodal
  outcomes) and covariates that violate proportional odds were not
  studied.
- The scenarios were chosen to show strengths and weaknesses. In
  practice, some are more likely than others. There will be others in
  which the fixed penalty does worse than here.
- Only frequentist
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fits
  were evaluated across the thousands of simulated trials; Bayesian
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) fits
  share the same likelihood and departure penalty structure while
  integrating over the smoothing scale rather than fixing it at the REML
  mode (see [Bayesian model and
  sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)).
- The authors of the package ran the study. The code is in
  [`data-raw/simulation-study.R`](https://github.com/scjohannes/cppo/blob/main/data-raw/simulation-study.R),
  and the curves in the interactive figure come from
  [`data-raw/simulation-curves.R`](https://github.com/scjohannes/cppo/blob/main/data-raw/simulation-curves.R).
  You can change the scenarios and run it yourself.

## References

Hernán MA, Robins JM (2020). *Causal Inference: What If*. Boca Raton:
Chapman & Hall/CRC.

Wason JMS, Seaman SR (2013). Using continuous data on tumour
measurements to improve inference in phase II cancer studies.
*Statistics in Medicine* 32:4639–4650.
[doi:10.1002/sim.5867](https://doi.org/10.1002/sim.5867)
