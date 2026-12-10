# How much does cppo gain, and when does it fail?

Real data never tell you whether an estimate was right. Simulated data
do. We created thousands of trials in which the true effect is known,
analyzed each with several methods, and counted how often and by how
much they missed.

**In short**, with 500 patients:

- **When one odds ratio applies at every cutoff**, the default `cppo`
  model was worth 64% more patients than logistic regression. Its
  estimates were unbiased.
- **When that is wrong, the default model can fail badly.** In the worst
  scenario, the drug had no effect at the target, and the model found a
  significant one in 84% of trials. It should be 5%.
- **`non_po = ~arm` is much safer, but not always safe enough.**
  Confidence intervals were reliable in four of five scenarios. In the
  fifth, where the effect fades just above the target, they contained
  the truth in 88% of trials instead of 95%.
- **With a fixed, weak penalty (`non_po_sp = 2`), intervals were
  reliable in all five scenarios.** That model was still worth 20% to
  26% more patients.
- **A window helps when the trouble is in the tails**, and not when it
  is near the target.

## The simulated trials

Each trial has two arms, one baseline covariate that predicts the
outcome, and a target of 7. About 28% of control patients reach it.
There are five scenarios, which differ in what the drug does:

![True odds ratio of drug versus control at every cutoff, in five
panels. A: constant at about 2. B: rising from 1 below 6.2 to high
values. C: constant up to 8.2, then falling below 1. D: below 1 to the
left of the target, exactly 1 at the target and above 1 to the right. E:
constant at 2 up to the target, then falling to 1 at
8.5.](simulation-study_files/figure-html/scenarios-1.png)

- **A. Constant odds ratio.** The ideal case for `cppo`.
- **B. Odds ratio grows.** The drug pulls down high values and leaves
  low ones alone, as with glucose in [When the effect differs across
  cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md).
- **C. Harm in severe cases.** A constant odds ratio for most patients,
  but those with high values get worse.
- **D. No effect at the target.** The drug makes outcomes less variable
  around 7. Equally many patients reach the target in both arms, so any
  claim of an effect there is false.
- **E. Effect fades above the target.** The drug helps patients who are
  close to the target and does nothing for those far above it.

The methods:

- **Logistic regression** on reaching the target, standardized with
  [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html).
- **cppo, one odds ratio:** the default.
- **cppo, non_po:** `non_po = ~arm`, with the penalty estimated.
- **cppo, non_po, fixed penalty:** the same with `non_po_sp = 2`.
- The first two also with a **window** from 6.5 to 8, which keeps the
  exact values of 50% to 60% of patients.
- **TMLE:** the corrected estimate from
  [`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md).

All adjust for baseline and estimate the same difference in response
rates. There were 2,000 trials per scenario and sample size.

## Precision and bias

![Estimates of each method in five scenarios, shown as average error
with a bar covering the middle 95 percent of trials. Logistic regression
and TMLE are centered on zero with the widest bars. cppo with one odds
ratio has the shortest bars but is shifted in scenarios B, C, D and E.
cppo with non_po is close to zero except in E, where it is shifted to
the left unless the penalty is
fixed.](simulation-study_files/figure-html/main-figure-1.png)

**When the assumption holds (A)**, all methods are right on average, and
every `cppo` model is more precise than logistic regression. Allowing
the odds ratio to vary costs little: the gain is 56% instead of 64%.

**When it does not (B and D)**, the model with one odds ratio is precise
and wrong. It is off by 5.0 points in B and by 8.0 points in D, because
it carries effects from other cutoffs over to the target. A window does
not repair this, since the odds ratio also changes inside the window.

**When the problem is far from the target (C)**, the model with one odds
ratio is off by 1.9 points. Here the window does its job and removes the
bias.

**When the effect sits at the target and fades above it (E)**, all
`cppo` models make it look smaller than it is. With one odds ratio, 5.4
of 13.5 points are lost, and the model finds an effect less often than
logistic regression (76% against 92% of trials). With `non_po`, 2.4
points are lost. The change in the odds ratio is too gradual to be
detected reliably, so the penalty stays strong and pulls toward a single
odds ratio.

**In the other scenarios, `non_po` has little bias**: at most 0.6 points
with 500 patients and 1.1 points with 200.

**With the penalty fixed at 2**, the pull is always weak. The bias is at
most 1.1 points anywhere, including E. The price is a smaller gain when
one odds ratio does apply: 23%.

**TMLE** gives nearly the same results as logistic regression. It is a
check on the model and not a way to gain precision.

## Confidence intervals and false positives

A 95% confidence interval should contain the truth in 95% of trials. And
in scenario D, where the drug does nothing at the target, only 5% of
trials should come out significant.

![Coverage of 95 percent confidence intervals by method and scenario,
for 200 and 500 patients. Logistic regression and TMLE are near 95
percent everywhere. cppo with one odds ratio falls far below in
scenarios B, D and E. cppo with non_po is near 95 percent except in
E.](simulation-study_files/figure-html/coverage-figure-1.png)

With one odds ratio, intervals are reliable in A. In B they contain the
truth in only 60% of trials with 500 patients, in D in 16%, and in E in
57%. **More patients make it worse:** the interval gets narrower around
the wrong value.

With `non_po`, coverage is between 94.0% and 95.7% in A to D. In E it is
91% with 200 patients and 88% with 500. With the fixed penalty, it is
never below 94.0%. In D, `non_po` gives 4.9% false positives with 500
patients and 6.0% with 200.

### All numbers

500 patients

|     | Method                       | Bias |  SD | Mean SE | RMSE | 95% CI covers | p \< 0.05 |
|:----|:-----------------------------|-----:|----:|--------:|-----:|--------------:|----------:|
| A   | Logistic regression          |  0.0 | 4.0 |     3.9 |  4.0 |         94.7% |       93% |
|     | TMLE                         |  0.0 | 4.0 |     3.9 |  4.0 |         94.8% |       93% |
|     | cppo, one odds ratio         |  0.0 | 3.1 |     3.0 |  3.1 |         94.0% |       99% |
|     | cppo, one odds ratio, window |  0.0 | 3.2 |     3.1 |  3.2 |         94.6% |       99% |
|     | cppo, non_po                 |  0.0 | 3.2 |     3.2 |  3.2 |         94.4% |       99% |
|     | cppo, non_po, window         |  0.0 | 3.3 |     3.3 |  3.3 |         94.8% |       98% |
|     | cppo, non_po, fixed penalty  |  0.0 | 3.6 |     3.6 |  3.6 |         94.8% |       96% |
| B   | Logistic regression          | +0.1 | 4.0 |     3.9 |  4.0 |         94.0% |       80% |
|     | TMLE                         | +0.1 | 4.0 |     3.9 |  4.0 |         94.3% |       80% |
|     | cppo, one odds ratio         | +5.0 | 2.9 |     2.9 |  5.8 |         59.9% |      100% |
|     | cppo, one odds ratio, window | +4.4 | 3.0 |     3.0 |  5.3 |         68.5% |      100% |
|     | cppo, non_po                 | +0.6 | 3.4 |     3.5 |  3.5 |         95.0% |       90% |
|     | cppo, non_po, window         | +0.8 | 3.5 |     3.5 |  3.6 |         95.0% |       90% |
|     | cppo, non_po, fixed penalty  | +0.1 | 3.5 |     3.6 |  3.5 |         94.8% |       86% |
| C   | Logistic regression          |  0.0 | 3.9 |     3.9 |  3.9 |         94.5% |       93% |
|     | TMLE                         |  0.0 | 3.9 |     3.9 |  3.9 |         94.5% |       93% |
|     | cppo, one odds ratio         | -1.9 | 3.0 |     3.0 |  3.6 |         90.7% |       97% |
|     | cppo, one odds ratio, window | +0.1 | 3.0 |     3.1 |  3.0 |         95.0% |       99% |
|     | cppo, non_po                 | +0.1 | 3.4 |     3.6 |  3.4 |         95.2% |       97% |
|     | cppo, non_po, window         |  0.0 | 3.2 |     3.3 |  3.2 |         95.3% |       98% |
|     | cppo, non_po, fixed penalty  | +0.1 | 3.5 |     3.6 |  3.5 |         95.2% |       97% |
| D   | Logistic regression          | +0.1 | 3.7 |     3.7 |  3.7 |         95.2% |        5% |
|     | TMLE                         | +0.1 | 3.7 |     3.7 |  3.7 |         95.3% |        5% |
|     | cppo, one odds ratio         | +8.0 | 2.7 |     2.7 |  8.4 |         16.2% |       84% |
|     | cppo, one odds ratio, window | +6.9 | 2.8 |     2.8 |  7.5 |         30.0% |       70% |
|     | cppo, non_po                 | +0.5 | 3.3 |     3.4 |  3.3 |         95.1% |        5% |
|     | cppo, non_po, window         | +0.7 | 3.4 |     3.4 |  3.5 |         94.8% |        5% |
|     | cppo, non_po, fixed penalty  | +0.2 | 3.4 |     3.4 |  3.4 |         95.5% |        4% |
| E   | Logistic regression          | -0.1 | 4.0 |     3.9 |  4.0 |         94.2% |       92% |
|     | TMLE                         | -0.1 | 4.0 |     3.9 |  4.0 |         94.2% |       92% |
|     | cppo, one odds ratio         | -5.4 | 3.2 |     3.0 |  6.2 |         57.0% |       76% |
|     | cppo, one odds ratio, window | -4.3 | 3.3 |     3.2 |  5.4 |         71.5% |       83% |
|     | cppo, non_po                 | -2.4 | 3.7 |     3.6 |  4.4 |         87.5% |       88% |
|     | cppo, non_po, window         | -2.0 | 3.8 |     3.6 |  4.2 |         89.8% |       89% |
|     | cppo, non_po, fixed penalty  | -0.9 | 3.7 |     3.6 |  3.8 |         94.0% |       93% |

200 patients

|     | Method                       | Bias |  SD | Mean SE | RMSE | 95% CI covers | p \< 0.05 |
|:----|:-----------------------------|-----:|----:|--------:|-----:|--------------:|----------:|
| A   | Logistic regression          |  0.0 | 6.1 |     6.2 |  6.1 |         95.0% |       59% |
|     | TMLE                         |  0.0 | 6.1 |     6.2 |  6.1 |         95.3% |       59% |
|     | cppo, one odds ratio         | +0.1 | 4.8 |     4.8 |  4.8 |         95.0% |       81% |
|     | cppo, one odds ratio, window |  0.0 | 4.9 |     4.9 |  4.9 |         94.5% |       79% |
|     | cppo, non_po                 | +0.1 | 4.9 |     5.0 |  4.9 |         95.4% |       77% |
|     | cppo, non_po, window         |  0.0 | 5.1 |     5.2 |  5.1 |         95.0% |       75% |
|     | cppo, non_po, fixed penalty  |  0.0 | 5.3 |     5.5 |  5.3 |         95.5% |       69% |
| B   | Logistic regression          |  0.0 | 6.1 |     6.1 |  6.1 |         95.2% |       42% |
|     | TMLE                         |  0.0 | 6.1 |     6.1 |  6.1 |         95.3% |       42% |
|     | cppo, one odds ratio         | +4.9 | 4.5 |     4.6 |  6.7 |         81.4% |       92% |
|     | cppo, one odds ratio, window | +4.3 | 4.7 |     4.7 |  6.4 |         85.4% |       88% |
|     | cppo, non_po                 | +1.1 | 5.3 |     5.4 |  5.4 |         94.3% |       60% |
|     | cppo, non_po, window         | +1.3 | 5.3 |     5.5 |  5.5 |         94.8% |       61% |
|     | cppo, non_po, fixed penalty  | +0.2 | 5.4 |     5.5 |  5.4 |         95.0% |       52% |
| C   | Logistic regression          | -0.1 | 6.2 |     6.2 |  6.2 |         94.4% |       58% |
|     | TMLE                         | -0.1 | 6.2 |     6.2 |  6.2 |         94.5% |       58% |
|     | cppo, one odds ratio         | -1.8 | 5.0 |     4.8 |  5.3 |         92.1% |       67% |
|     | cppo, one odds ratio, window |  0.0 | 5.0 |     4.9 |  5.0 |         94.5% |       79% |
|     | cppo, non_po                 | -0.1 | 5.3 |     5.5 |  5.3 |         95.7% |       71% |
|     | cppo, non_po, window         |  0.0 | 5.1 |     5.2 |  5.1 |         95.3% |       75% |
|     | cppo, non_po, fixed penalty  |  0.0 | 5.5 |     5.6 |  5.5 |         95.5% |       69% |
| D   | Logistic regression          |  0.0 | 6.0 |     5.9 |  6.0 |         94.3% |        6% |
|     | TMLE                         |  0.0 | 6.0 |     5.9 |  6.0 |         94.3% |        6% |
|     | cppo, one odds ratio         | +7.9 | 4.3 |     4.3 |  9.0 |         53.8% |       46% |
|     | cppo, one odds ratio, window | +6.8 | 4.4 |     4.4 |  8.1 |         65.4% |       35% |
|     | cppo, non_po                 | +1.1 | 5.3 |     5.3 |  5.4 |         94.0% |        6% |
|     | cppo, non_po, window         | +1.5 | 5.3 |     5.4 |  5.5 |         94.5% |        6% |
|     | cppo, non_po, fixed penalty  | +0.3 | 5.2 |     5.3 |  5.2 |         95.0% |        5% |
| E   | Logistic regression          | +0.2 | 6.1 |     6.2 |  6.1 |         95.2% |       60% |
|     | TMLE                         | +0.2 | 6.1 |     6.2 |  6.1 |         95.5% |       59% |
|     | cppo, one odds ratio         | -5.2 | 4.8 |     4.8 |  7.1 |         81.0% |       41% |
|     | cppo, one odds ratio, window | -4.1 | 4.9 |     5.0 |  6.4 |         87.1% |       47% |
|     | cppo, non_po                 | -2.8 | 5.3 |     5.4 |  6.0 |         91.5% |       49% |
|     | cppo, non_po, window         | -2.3 | 5.3 |     5.5 |  5.8 |         92.8% |       53% |
|     | cppo, non_po, fixed penalty  | -1.1 | 5.3 |     5.6 |  5.4 |         95.2% |       61% |

Bias, SD (the standard deviation of the estimates), mean SE and RMSE are
in percentage points. The true differences are 13.5 (A), 10.8 (B), 13.5
(C), 0.0 (D) and 13.5 (E) points. With 2,000 trials, a true coverage of
95% is estimated to within about ±1 point.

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
the outcome.

| Event             | Method                         | Bias |  SD | 95% CI covers |
|:------------------|:-------------------------------|-----:|----:|--------------:|
| Rescue medication | Logistic regression on success |  0.0 | 3.8 |         94.3% |
|                   | TMLE                           |  0.0 | 3.8 |         94.7% |
|                   | Two-part model, matching type  | +0.1 | 3.0 |         95.0% |
|                   | Drop patients with the event   | -0.8 | 3.3 |         94.3% |
| Hypoglycemia      | Logistic regression on success | -0.1 | 3.7 |         94.2% |
|                   | TMLE                           | -0.1 | 3.7 |         94.3% |
|                   | Two-part model, matching type  |  0.0 | 2.7 |         94.9% |
|                   | Two-part model, `"ltfu"`       | +0.5 | 2.8 |         93.2% |
|                   | Multiply overall rates         | +3.1 | 2.4 |         84.5% |
|                   | Drop patients with the event   | +6.5 | 3.1 |         41.9% |

The two-part model is unbiased when its type matches the event, and more
precise than logistic regression on the composite.

For hypoglycemia, which is related to the outcome, the shortcuts fail.
Multiplying the overall rates ignores that low values and hypoglycemia
go together, and is off by 3.1 points. Dropping the patients with an
event answers a different question and is off by 6.5 points. The model
of type `"ltfu"`, which is meant for events after which the outcome is
not used, is only slightly off here.

## Convergence

In 3.6% of fits with `non_po` and an estimated penalty,
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) warned
that it had not converged. We then refitted with `df` of 6, 5 and 4
until it did, as the documentation recommends, and used that result. For
the default model this happened in 0.0% of fits.

## Limits of this study

- Outcomes were continuous, with logistic errors and one covariate with
  a constant odds ratio. Covariates that violate proportional odds were
  not studied.
- The five scenarios were chosen to show strengths and weaknesses and
  not because they are equally likely. There will be others in which the
  fixed penalty does worse than here.
- The authors of the package ran the study. The code is in
  [`data-raw/simulation-study.R`](https://github.com/scjohannes/cppo/blob/main/data-raw/simulation-study.R).
  You can change the scenarios and run it yourself.
