# The parameterization in pictures

This article explains in pictures how `cppo` describes an outcome and a
treatment effect that varies. The formulas are in [Model and
likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md).

**In short:**

- The traditional model has one intercept per threshold. `cppo` has a
  starting point and the *gaps* between thresholds. Under proportional
  odds, this is the same model.
- The traditional way to relax proportional odds *adds* something to the
  linear predictor at a threshold. If it is too large, linear predictors
  cross, and some probabilities become negative.
- `cppo` *multiplies the gaps* instead. A gap can become small, but
  never negative, so nothing can cross.

## The traditional model: one intercept per threshold

Start with an outcome in five ordered categories, 1 (best) to 5 (worst).
Between them are four thresholds, $`k = 2, 3, 4, 5`$. Matching
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html), the proportional
odds model has one linear predictor for the odds of being in category
$`k`$ or worse:

``` math
\operatorname{logit} P(Y \ge k \mid x) = \alpha_k + \beta x, \qquad \alpha_2 > \alpha_3 > \alpha_4 > \alpha_5 .
```

Here $`x`$ is 0 for control and 1 for the drug; because lower categories
are better, a helpful drug has $`\beta < 0`$ and lowers the probability
of worse categories. Think of the linear predictors in one arm as the
rungs of a ladder:

![Two ladders with four rungs each, numbered 2 at the top to 5 at the
bottom. The rungs are the linear predictors at the four thresholds. The
ladder of the drug arm is the control ladder moved down by beta, with
the same distances between the rungs. Four parallel dashed lines connect
the rungs.](parameterization_files/figure-html/ladder-po-1.png)

**Proportional odds means that the drug moves the whole ladder** by
$`\beta`$, without changing the distances between rungs. The dashed
lines are parallel. This is why the assumption is also called *parallel
lines*.

**The rungs must stay in order** (top to bottom). The probability of a
category is the difference between two neighboring thresholds,

``` math
P(Y = k) = P(Y \ge k) - P(Y \ge k + 1),
```

with $`P(Y \ge 1) = 1`$ and $`P(Y \ge 6) = 0`$, so if rung 3 were above
rung 2, category 2 would have a negative probability.

## The same model, written with gaps

Instead of four heights, we can describe the ladder by the height of the
top rung ($`\alpha_2`$) and the three downward gaps. To make sure that
the gaps are positive, we write each as an exponential:

``` math
\alpha_k = \alpha_2 - \sum_{j=3}^{k} e^{\eta_j} .
```

![The control ladder twice. On the left, four arrows from zero to each
rung show the four intercepts. On the right, one arrow from zero to the
top rung is followed by three downward stacked arrows for the gaps
between the
rungs.](parameterization_files/figure-html/ladder-gaps-1.png)

Both versions have four parameters and can describe exactly the same
ladders. But the left version needs the rule that the $`\alpha_k`$ stay
in order. The right version needs no rule: whatever the values of
$`\eta_j`$, the gaps $`e^{\eta_j}`$ are positive.

## Relaxing proportional odds by adding

Now suppose the drug works differently at threshold 3. The traditional
*partial proportional odds* model (Peterson and Harrell 1990) adds a
deviation $`\gamma_k`$ to the linear predictor:

``` math
\operatorname{logit} P(Y \ge k \mid x) = \alpha_k + (\beta + \gamma_k)\, x .
```

This moves a single rung in the drug arm. If it moves too far, it passes
its neighbor. Here, $`\gamma_3 = 1.1`$:

![Three pairs of ladders. Left, proportional odds: the drug ladder is
the control ladder moved down. Middle, a deviation is added to rung 3 of
the drug arm: rung 3 is now above rung 2, and the dashed lines of
thresholds 2 and 3 cross. Right, the gap between rungs 2 and 3 is
multiplied by a small factor: rung 3 is just below rung 2, and rungs 4
and 5 have moved up with
it.](parameterization_files/figure-html/ladder-cross-1.png)

In the middle panel, rung 3 is above rung 2. The model now claims that
59.9% of patients on the drug are in category 2 or worse, but 66.8% are
in category 3 or worse. Category 2 would have a probability of −7.0%:

![Probabilities of the five categories in the drug arm. When a deviation
is added to rung 3, category 2 has a negative probability. When gap 3 is
shrunk, category 2 has a small positive
probability.](parameterization_files/figure-html/bars-1.png)

To prevent this, the software has to check that every pair of neighbors
is in order, in every arm and for every patient, while it searches for
the estimates. Some programs do not check.

## Relaxing proportional odds by stretching the gaps

`cppo` leaves the rungs alone and lets the drug change the *gaps*:

``` math
\text{gap}_j(x) = e^{\eta_j + d_j x} = e^{\eta_j} \times e^{d_j x} .
```

The drug multiplies gap $`j`$ by $`e^{d_j}`$:

- $`d_j = 0`$: the gap is the same in both arms. If all $`d_j`$ are
  zero, we are back at proportional odds.
- $`d_j > 0`$: the gap is wider on the drug.
- $`d_j < 0`$: the gap is narrower on the drug. Even at $`d_j = -5`$, it
  is still 0.7% of the original gap.

In the right panels above, gap 3 is multiplied by 0.2. Category 2
becomes rare, but its probability stays positive. Rungs 4 and 5 move up
as well, because they hang below gap 3.

Try to break both models:

Try to make the rungs cross

Both models start from the same two ladders. The left slider adds to
rung 3 in the drug arm. The right slider multiplies gap 3, the distance
between rungs 2 and 3. Schematic example.

**Add to rung 3**

![](data:image/svg+xml;base64,PHN2ZyBpZD0idmwtYWRkLWxhZCIgdmlld2JveD0iMCAwIDMwMCAyMzAiIGNsYXNzPSJjcHBvLXN2ZyIgcm9sZT0iaW1nIiBhcmlhLWxhYmVsPSJMYWRkZXJzLCBkZXZpYXRpb24gYWRkZWQgdG8gcnVuZyAzIj48L3N2Zz4=)![](data:image/svg+xml;base64,PHN2ZyBpZD0idmwtYWRkLWJhciIgdmlld2JveD0iMCAwIDMwMCAxNDAiIGNsYXNzPSJjcHBvLXN2ZyIgc3R5bGU9Im1hcmdpbi10b3A6OHB4OyIgcm9sZT0iaW1nIiBhcmlhLWxhYmVsPSJDYXRlZ29yeSBwcm9iYWJpbGl0aWVzLCBkZXZpYXRpb24gYWRkZWQgdG8gcnVuZyAzIj48L3N2Zz4=)

**Multiply gap 3 (cppo)**

![](data:image/svg+xml;base64,PHN2ZyBpZD0idmwtbXVsLWxhZCIgdmlld2JveD0iMCAwIDMwMCAyMzAiIGNsYXNzPSJjcHBvLXN2ZyIgcm9sZT0iaW1nIiBhcmlhLWxhYmVsPSJMYWRkZXJzLCBnYXAgMyBtdWx0aXBsaWVkIj48L3N2Zz4=)![](data:image/svg+xml;base64,PHN2ZyBpZD0idmwtbXVsLWJhciIgdmlld2JveD0iMCAwIDMwMCAxNDAiIGNsYXNzPSJjcHBvLXN2ZyIgc3R5bGU9Im1hcmdpbi10b3A6OHB4OyIgcm9sZT0iaW1nIiBhcmlhLWxhYmVsPSJDYXRlZ29yeSBwcm9iYWJpbGl0aWVzLCBnYXAgMyBtdWx0aXBsaWVkIj48L3N2Zz4=)

## With a continuous covariate, added deviations always cross somewhere

With two arms, crossing is only a risk. With a continuous covariate such
as age, it is a certainty. Each threshold has its own line
$`\alpha_k + (\beta + \gamma_k) x`$. Lines that are not parallel meet
somewhere:

![Linear predictors of four thresholds against a continuous covariate.
Left, proportional odds: four parallel lines. Middle, a deviation is
added to the slope of threshold 3: its line crosses that of threshold 2
at the right, and the region beyond is marked as impossible. It also
approaches threshold 4 at the left. Right, the gaps are multiplied: the
curve of threshold 3 approaches that of threshold 2 but never reaches
it.](parameterization_files/figure-html/lines-1.png)

In the middle panel, thresholds 2 and 3 meet at $`x = 2`$. Beyond that
point the model is impossible. If no patient in the data is there, the
fit may look fine, and a prediction for a new patient may not be.

The right panel starts with the same gaps at $`x = 0`$, and they change
at the same rate there. Near $`x = 0`$, the two models are almost the
same. But where the middle panel heads for a collision, the curves on
the right only come closer together. **The gaps shrink by a
percentage.** Halving a number again and again never makes it zero.

The same property has a downside. Gaps that widen also do so by a
percentage, so far from the data they can become very large, as between
thresholds 3 and 4 on the right of the panel. Do not extrapolate either
model. The penalty in
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) (or the
corresponding prior in
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)) keeps
the $`d_j`$ small unless the data clearly support more.

## Both can describe the same two arms

Have we given anything up? For a comparison of two arms, no. Every
*valid* set of added deviations has an exact counterpart. The gap above
rung $`k`$ on the drug is $`e^{\eta_k} - (\gamma_k - \gamma_{k-1})`$ in
one model and $`e^{\eta_k + d_k}`$ in the other, so

``` math
d_k = \log\left(1 - \frac{\gamma_k - \gamma_{k-1}}{e^{\eta_k}}\right), \qquad \gamma_2 = 0 .
```

The logarithm exists exactly if the gap is positive, that is, if the
rungs are in order. Here is what it takes to move only rung 3:

| Added to rung 3 ($`\gamma_3`$) | Gap 3 on the drug | $`d_3`$ | $`d_4`$ | P(category 2) |
|---:|---:|---:|---:|---:|
| −0.50 | 1.30 | 0.49 | −0.49 | 31.0% |
| 0.40 | 0.40 | −0.69 | 0.27 | 9.9% |
| 0.70 | 0.10 | −2.08 | 0.43 | 2.4% |
| 0.79 | 0.01 | −4.38 | 0.47 | 0.2% |
| 1.10 | −0.30 | does not exist | 0.61 | −7.0% |

As rung 3 approaches rung 2, $`d_3`$ runs off toward $`-\infty`$. The
impossible model in the last row has no counterpart. **So for two arms,
gaps can express the same models, minus the impossible ones.** For a
continuous outcome, this holds as far as the spline described below is
flexible enough.

Two things do differ:

- **What counts as simple.** Moving one rung takes one $`\gamma`$ but
  two $`d`$’s, because the gaps on both sides change. Changing one gap
  takes one $`d`$ but several $`\gamma`$’s, because all rungs below
  move. This matters once [a
  penalty](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md)
  (or
  [prior](https://scjohannes.github.io/cppo/articles/bayesian-model.md))
  pulls the deviations toward zero.
- **Continuous covariates.** The log odds ratio at a threshold is no
  longer a straight line in $`x`$, as the right panel above shows. This
  is the price for never crossing.

## The ladder starts at the cutoff

So far, the top rung was the starting point. `cppo` starts at your
`cutoff` and stacks the gaps upward and downward from there. The main
coefficient $`\beta`$ is then the log odds ratio ($`Y \ge c`$) *at the
cutoff*, whatever the deviations are. Each deviation only affects the
odds ratios on the far side of its gap:

![Log odds ratio for Y at or above each of seven thresholds, with the
cutoff at threshold 4. Left: all deviations are zero, and the log odds
ratio is minus 0.8 everywhere. Middle: the gap between thresholds 5 and
6 is wider on the drug, and the log odds ratio is lower at thresholds 6
and 7 only. Right: the gap between thresholds 2 and 3 is wider on the
drug, and the log odds ratio is higher at thresholds 1 and 2 only. At
the cutoff it is always minus
0.8.](parameterization_files/figure-html/anchor-1.png)

## From rungs to a smooth curve

A continuous outcome has a threshold at every value, so the ladder has
very many rungs. `cppo` replaces them by a smooth decreasing curve
$`H(y) = \operatorname{logit} P(Y \ge y)`$, and the gaps by a few
*ramps*. Each ramp $`I_j(y)`$ climbs from 0 to 1 over its own part of
the outcome range and stays there. Its weight $`e^{\eta_j}`$ is how much
it subtracts from the curve:

``` math
H(y \mid x) = \text{start} + \beta x - \sum_j e^{\eta_j + d_j x}\, \{I_j(y) - I_j(c)\} .
```

This is the same construction as before: a positive amount subtracted
for each part of the range, multiplied by $`e^{d_j}`$ on the drug. Here
it is for glucose in the example trial, with `non_po = ~arm`. Each band
is one ramp, stacked downward from the lowest value, which gives the
same curve as starting at the cutoff:

![Stacked bands for control and drug over glucose from 5 to 14. Each
band is one ramp multiplied by its weight and subtracted downward, and
the lower edge of the stack is the fitted curve H(y). All bands have
positive height, so both curves only decrease. The curve is lower on the
drug.](parameterization_files/figure-html/stack-1.png)

Each band has a positive height everywhere, in both arms. So subtracting
them can only go down, and $`P(Y \ge y)`$ can only decrease with $`y`$.
On the drug, the bands are thicker or thinner by the factors
$`e^{d_j}`$.

Adding a deviation *curve* $`\gamma(y)`$ to the linear predictor instead
has the same problem as adding to a rung. Where $`\gamma(y)`$ rises
faster than $`\alpha(y)`$ falls, $`P(Y \ge y)`$ goes up, and the density
is negative:

![Four panels for a schematic outcome. Top row, linear predictor: with
an added deviation, the drug curve rises in the middle; with multiplied
slopes, it flattens there but keeps decreasing. Bottom row, density in
the drug arm: with the added deviation it is negative where the curve
rises; with multiplied slopes it is close to zero but
positive.](parameterization_files/figure-html/curve-cross-1.png)

## Summary

|  | Traditional | `cppo` |
|:---|:---|:---|
| Baseline | Ordered intercepts $`\alpha_k`$ | A start at the cutoff and positive gaps $`e^{\eta_j}`$ |
| Proportional odds | The ladder moves by $`\beta`$ | The same |
| A deviation | Is *added* to a linear predictor | *Multiplies* a gap |
| No deviation | $`\gamma_k = 0`$ | $`d_j = 0`$ |
| Can predictors cross? | Yes, unless prevented | No |
| Meaning of $`\beta`$ | Log odds ratio ($`Y \ge k`$) at thresholds without a deviation | Log odds ratio ($`Y \ge c`$) at the cutoff |
| Log odds ratio, continuous covariate | Linear in $`x`$ | Not linear in $`x`$ |

In practice, you need not interpret the $`d_j`$ one by one. Plot the
odds ratio by cutoff, as in [When the effect differs across
cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md).
How strongly the $`d_j`$ are pulled toward zero is explained in
[Penalties and
inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md)
for [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)
for [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md).

## Reference

Peterson B, Harrell FE (1990). Partial proportional odds models for
ordinal response variables. *Journal of the Royal Statistical Society:
Series C* 39:205–217.
[doi:10.2307/2347760](https://doi.org/10.2307/2347760)
