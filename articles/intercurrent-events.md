# Intercurrent events in pictures

An intercurrent event is something that happens after randomization and
changes what the outcome means, such as rescue medication, dropout or a
serious side effect. In a composite endpoint, the event counts as
failure. A patient succeeds by reaching the target *without* the event.

This article shows how
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
estimates the success rate. For a worked analysis, see [Composite
endpoints](https://scjohannes.github.io/cppo/articles/composite-endpoints.md).
For the formulas, see [Composite endpoints:
theory](https://scjohannes.github.io/cppo/articles/composite-theory.md).

**In short:**

- A success rate is an **area** in a square. One side is the chance of
  avoiding the event, the other the chance of reaching the target.
- If the outcome is only used in patients without the event (`"ltfu"`),
  the area is a rectangle: **multiply** two probabilities.
- If the event depends on the outcome itself (`"dependent_ae"`), the
  area has a curved top: cut it into thin slices and **add them up**.
- Both calculations are exact rules of probability. If the two models
  are right, the estimate is unbiased in large samples.

## The estimand

Let $`A`$ be the randomized treatment, $`L`$ the baseline covariates,
$`Y`$ the continuous outcome and $`D`$ the event (1 if it occurs).
$`Y^a`$ and $`D^a`$ are what would happen to a patient under treatment
$`a`$. With the target $`c`$, the estimand is

``` math
\psi = \Pr[Y^{a=1} \le c,\ D^{a=1} = 0] - \Pr[Y^{a=0} \le c,\ D^{a=0} = 0],
```

the difference in the percentage of *all* randomized patients who reach
the target without the event. A patient with the event has failed
whatever the outcome would have been, so nobody has to guess the
outcomes of patients who dropped out.

A logistic regression can estimate $`\psi`$ from the yes/no successes.
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
estimates the same quantity from two models and uses the measured values
of $`Y`$.

## Method 1: multiply

Take rescue medication in the example trial. After rescue medication,
HbA1c reflects a second drug, so it is only used in patients without the
event. To succeed, a patient has to pass two gates:

1.  avoid rescue medication, and
2.  having avoided it, reach an HbA1c of 7.0 or lower.

Draw all patients of one arm as a square. The width of the left column
is the share without the event. Its dark part is the share of *those*
patients who reach the target:

![One square per arm. The left column is the share of patients without
rescue medication, 85 percent on control and 90 percent on the drug. Its
dark lower part is the share of these patients on target, 26 percent on
control and 36 percent on the drug. The dark area is the success rate,
22 percent on control and 32 percent on the
drug.](intercurrent-events_files/figure-html/mosaic-1.png)

The success rate is the dark area, **width times height**:

``` math
\underbrace{\Pr[Y \le c,\ D = 0 \mid A, L]}_{\text{success}} =
\underbrace{\Pr[D = 0 \mid A, L]}_{\text{width: event model}} \times
\underbrace{\Pr[Y \le c \mid D = 0, A, L]}_{\text{height: cppo model}} .
```

This is the multiplication rule of probability, and it always holds. The
height refers to patients without the event, so the `cppo` model has to
be fitted to exactly these patients.

### Every patient has a rectangle

The models give each patient an individual width and height, depending
on baseline. Here are three patients, under both treatments:

![Six unit squares: three patients with a baseline HbA1c of 7.2, 8.2 and
10, each under control and drug. Each contains a rectangle. Its width is
the modeled chance of no event and its height the chance of reaching the
target. The rectangles get narrower and lower with a higher baseline,
and are larger on the
drug.](intercurrent-events_files/figure-html/patients-1.png)

Then the function averages the areas of all 500 patients, once with
everybody on the drug and once with everybody on control, and takes the
difference. The result is 32.5% on the drug, 20.2% on control, and a
difference of 12.4 points.

**The order matters: multiply first, then average.** Patients with a
high baseline have both a narrow and a low rectangle. Multiplying the
*average* width by the *average* height misses this link. On control, it
would give 19.4% where the correct value is 20.2%.

### Does it matter that patients without the event are a selected group?

They are selected, and the selection differs between the arms. If the
drug keeps sicker patients off rescue medication, these patients stay in
the drug column and lower its height. Comparing only the heights would
then be unfair to the drug, because the two columns contain different
kinds of patients.

The area repairs this. The same patients who lower the height also make
the column wider. Within one arm, width times height equals the success
rate *whoever* is in the column. The arms are then compared by their
areas, which refer to everyone who was randomized.

## Method 2: add up slices

Hypoglycemia is different. It becomes more likely the lower HbA1c is,
HbA1c is measured in everyone, and it means the same with or without the
event. Here we can use the outcomes of all patients, and let the event
depend on the outcome:

``` math
\Pr[Y \le c,\ D = 0 \mid A, L] = \int_{-\infty}^{c} \underbrace{\Pr[D = 0 \mid Y = y, A, L]}_{\text{event model}}\;
\underbrace{f(y \mid A, L)}_{\text{cppo model}}\, dy .
```

In words: for each possible outcome up to the target, take how likely it
is, multiply by the chance of no event at that outcome, and add
everything up. For a patient with a baseline of 8:

![Three rows of panels for a patient with baseline 8, under control and
drug. Top: the density of HbA1c from the cppo model, with the area up to
7 shaded. Middle: the chance of no hypoglycemia, which rises with HbA1c
and is lower on the drug. Bottom: the density up to 7 divided into a
large blue part without the event and a smaller red part with the
event.](intercurrent-events_files/figure-html/pieces-1.png)

The drug brings more probability below the target, and more of it is
lost to the event.

### The same square, with a curved top

We can draw this in the square from method 1. Line up the patients from
the lowest to the highest outcome along the bottom. The height is the
chance of no event, which now changes from left to right:

![One square per arm. Patients are ordered by outcome from left to
right, and the curve shows their chance of no event, which is lowest at
the left and rises to nearly 1 at the right. The area under the curve up
to the share of patients on target is the success rate. A dashed
horizontal line marks the average chance of no event. The region between
this line and the curve, left of the target, is shaded red. It is the
error made if the average is
used.](intercurrent-events_files/figure-html/square-1.png)

Success is the area under the curve to the left of the target. If the
event had nothing to do with the outcome, the curve would be flat, the
area would be a rectangle, and both methods would coincide.

### What goes wrong if the link is ignored

Multiplying the share on target by the *average* chance of no event
replaces the curve by the dashed line. That adds the red region. Success
is overestimated, because the patients on target have the event more
often than the others. The region is larger on the drug, so the error
remains in the difference between the arms. Change the strength of the
link to see it grow:

How strongly does the event depend on the outcome?

Overall, 20% of patients have the event, wherever the slider is. It only
changes *who* has it: at the left end, the event strikes at random, and
at the right end, it mostly strikes patients with low outcomes.
Schematic example.

Strength of the link Patients on target

![](data:image/svg+xml;base64,PHN2ZyBpZD0idmstc3EiIHZpZXdib3g9IjAgMCA0MjAgMzAwIiBjbGFzcz0iY3Bwby1zdmciIHJvbGU9ImltZyIgYXJpYS1sYWJlbD0iQ2hhbmNlIG9mIG5vIGV2ZW50IGJ5IG91dGNvbWUgcmFuayI+PC9zdmc+)![](data:image/svg+xml;base64,PHN2ZyBpZD0idmstYmFyIiB2aWV3Ym94PSIwIDAgMzAwIDMwMCIgY2xhc3M9ImNwcG8tc3ZnIiByb2xlPSJpbWciIGFyaWEtbGFiZWw9IlN1Y2Nlc3MgcmF0ZSB3aXRoIGFuZCB3aXRob3V0IHRoZSBsaW5rIj48L3N2Zz4=)

## The quadrature: which slices?

The area under a curved top has no simple formula, so it has to be
computed numerically. The idea is to cut it into slices, treat each as a
rectangle, and add them up. A rule of this kind is called a
*quadrature*. Each rule has **nodes** $`y_q`$, where the curve is
evaluated, and **weights** $`w_q`$, the widths of the slices:

``` math
\int_{\ell}^{c} \Pr[D = 0 \mid y]\, f(y)\, dy \approx \sum_{q} w_q \Pr[D = 0 \mid y_q]\, f(y_q) .
```

The obvious rule uses slices of equal width. `cppo` uses the
*Gauss-Legendre* rule, which chooses the positions of the nodes and the
widths of the slices together, so that errors cancel as well as
possible. With $`m`$ nodes, it is exact for every polynomial of degree
up to $`2m - 1`$. Here are both with eight slices, for the patient above
on the drug:

![The curve of density times chance of no event between the lowest
outcome and the target of 7, covered by eight bars. Left: bars of equal
width. Right: Gauss-Legendre bars, narrow near the ends of each of the
two intervals between knots and wide in the middle. A dot marks the node
of each bar. The Gauss-Legendre error is about a hundred times
smaller.](intercurrent-events_files/figure-html/quadrature-1.png)

**Each interval between knots gets its own rule.** The spline is a
different polynomial on each side of a knot, so the curve has a hidden
seam there. A Gauss-Legendre rule laid across the seam loses much of its
advantage. Laid between the seams, it only meets smooth pieces, and the
error drops extremely fast:

![Error of three rules against the number of nodes, on a logarithmic
scale. With equal slices, the error falls slowly and is still about 0.01
percentage points at 24 nodes. One Gauss-Legendre rule over the whole
range does somewhat better. With Gauss-Legendre between knots, the error
falls in a nearly straight line and reaches the limit of computer
arithmetic at about 24
nodes.](intercurrent-events_files/figure-html/convergence-1.png)

With the default `n_quad = 24`, the error here is at the limit of
computer arithmetic, so there is rarely a reason to change it. The
function always uses at least six nodes between two knots.

With very few nodes, either rule can come out ahead, depending on where
the target cuts the curve. With more nodes, Gauss-Legendre pulls away
quickly. Try it with a schematic curve:

How many slices are enough?

Both rules evaluate the curve at the same number of nodes (dots). The
bars show the area that each node stands for. Move the target to change
the area that is needed. Schematic example.

Nodes Target

**Equal slices**

![](data:image/svg+xml;base64,PHN2ZyBpZD0idnEtczEiIHZpZXdib3g9IjAgMCAzMDAgMjEwIiBjbGFzcz0iY3Bwby1zdmciIHJvbGU9ImltZyIgYXJpYS1sYWJlbD0iRXF1YWwgc2xpY2VzIj48L3N2Zz4=)

**Gauss-Legendre**

![](data:image/svg+xml;base64,PHN2ZyBpZD0idnEtczIiIHZpZXdib3g9IjAgMCAzMDAgMjEwIiBjbGFzcz0iY3Bwby1zdmciIHJvbGU9ImltZyIgYXJpYS1sYWJlbD0iR2F1c3MtTGVnZW5kcmUgc2xpY2VzIj48L3N2Zz4=)

**Below the smallest observation**, the spline says nothing about where
outcomes lie. The model assigns a small probability to that region, here
0.3%, and the function gives it the event risk at the smallest
observation. With a `window`, or with many values below a detection
limit, this probability can be large, and the event risk of all these
patients is then only a guess. Avoid combining them with
`"dependent_ae"`.

**For the whole trial**, the calculation is repeated for each patient
and treatment. With 24 nodes and 500 patients, that makes 12,000
evaluations per arm, which takes a fraction of a second.

## Why the result is unbiased

The argument has four steps:

| Step | Statement | What it needs |
|:---|:---|:---|
| 1\. From the estimand to the data | $`\Pr[Y^a \le c, D^a = 0] = E\{\Pr[Y \le c, D = 0 \mid A = a, L]\}`$ | Randomization, and knowing for every patient whether they succeeded |
| 2\. Split the success probability | Width times height, or the sum of the slices | Nothing. These are rules of probability |
| 3\. Estimate the parts | Event model and `cppo` model | Both models are right, each for the patients it describes |
| 4\. Put the parts together | Multiply or integrate, then average over all patients | A negligible quadrature error |

Step 2 is the key. Splitting a probability involves no approximation, so
no bias can enter there. Steps 1 and 4 hold by design. **Everything
depends on step 3.** If both models are right, their estimates approach
the true parts as the trial grows, and so does anything computed from
them. In small trials, a little bias can remain, as with any logistic
regression.

Simulated trials confirm this. Each row summarizes 2,000 trials with 500
patients, in which the true difference is known:

![Average error and range of 95 percent of trials by method. For rescue
medication, logistic regression and the two-part model are centered on
zero, and the two-part model has a shorter bar. For hypoglycemia,
logistic regression and the two-part model with matching type are
centered on zero, the ltfu type is slightly off, ignoring the link is
off by about 3 points, and dropping patients with the event by more than
6 points.](intercurrent-events_files/figure-html/unbiased-1.png)

With the matching type, the average error is 0.06 points for rescue
medication and −0.01 points for hypoglycemia. Ignoring the link is off
by 3.1 points. Dropping patients with the event is off by 6.5 points for
hypoglycemia, because it compares only the heights of the columns.

The row `"ltfu"` for hypoglycemia shows what step 3 means. Multiplying
is still a valid way to split the probability. But hypoglycemia removes
mostly patients with low HbA1c, and more of them on the drug. Among the
remaining patients, one odds ratio no longer fits every cutoff, and the
average error is 0.5 points.

### What can still go wrong

- **The outcome model is wrong.** If the effect of treatment varies
  across cutoffs, use `non_po`, as for any `cppo` model ([When the
  effect differs across
  cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md)).
- **The event model is wrong.** With `"dependent_ae"`, the shape of the
  curve matters. If the link with the outcome differs between the arms,
  include an interaction.
- **The type does not match the models.** With `"ltfu"`, the `cppo`
  model must be fitted to patients without the event. With
  `"dependent_ae"`, it needs everyone.
- **Success is unknown for some patients.** If the outcome of a patient
  without the event is missing, so is their success. This is a missing
  data problem, which splitting the probability cannot solve.

In a randomized trial, the logistic regression on the yes/no successes
avoids the first three problems. Compare the two results, as described
under [Check against the observed
successes](https://scjohannes.github.io/cppo/articles/composite-endpoints.html#check-against-the-observed-successes).

## Where the uncertainty comes from

Both models are estimated, and both contribute to the standard error.
The likelihood of the data splits in the same way as the success
probability: one factor contains only the parameters of the event model,
the other only those of the outcome model. The two sets of estimates are
therefore uncorrelated in large samples, and their contributions to the
variance add up:

``` math
\operatorname{Var}(\hat\psi) \approx \text{part from the event model} + \text{part from the outcome model} .
```

In the example trial, the event model contributes 5% of the variance for
rescue medication and 31% for hypoglycemia, where it also has to
describe the link with the outcome. If patients are grouped in
hospitals, events and outcomes in the same hospital are related.
`vcov = ~site` then also accounts for the correlation between the two
models.

**The gain in precision** over the logistic regression comes from the
outcome model, which uses the measured values.

## Summary

|  | `"ltfu"` | `"dependent_ae"` |
|:---|:---|:---|
| Typical event | Rescue medication, dropout, death | Side effect related to the outcome |
| Event model | Event given treatment and baseline | Event given treatment, baseline *and outcome* |
| `cppo` model fitted to | Patients without the event | All patients |
| Combination | Multiply | Integrate up to the cutoff |
| Picture | Rectangle | Area under a curve |
| Computation | Exact | Gauss-Legendre quadrature between knots |
