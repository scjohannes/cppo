# Composite endpoints: theory

This article gives the derivations behind [Composite
endpoints](https://scjohannes.github.io/cppo/articles/composite-endpoints.md).
For an illustrated explanation, see [Intercurrent events in
pictures](https://scjohannes.github.io/cppo/articles/intercurrent-events.md).

## Setup

Let $`A`$ be the treatment, $`X`$ baseline covariates, $`Y`$ the
continuous outcome and $`D`$ the indicator of an event that counts as
failure ($`D = 1`$). Success is $`S = \mathbb 1(Y \le c,\ D = 0)`$. The
target is the marginal success rate under each treatment,

``` math
\psi_a = E_X\{P(S = 1 \mid A = a, X)\},
```

and contrasts of $`\psi_1`$ and $`\psi_0`$. In a randomized trial,
$`\psi_a`$ is the success rate if everyone were assigned to $`a`$. This
is the composite strategy of ICH E9(R1). No outcome needs to be imagined
for patients with the event, because they have failed by definition.

Logistic regression models $`P(S = 1 \mid A, X)`$ directly and ignores
by how much $`Y`$ missed or met $`c`$.
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
builds the same probability from two models.

## Two factorizations

**`type = "ltfu"`** conditions the outcome on the absence of the event:

``` math
P(S = 1 \mid a, x) = P(D = 0 \mid a, x)\; F(c \mid D = 0, a, x).
```

The first factor comes from a binary model fitted to everyone, the
second from
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fitted
to those with $`D = 0`$. Outcomes after the event are not used and may
be missing.

**`type = "dependent_ae"`** conditions the event on the outcome:

``` math
P(S = 1 \mid a, x) = \int_{-\infty}^{c} P(D = 0 \mid Y = y, a, x)\; dF(y \mid a, x).
```

Here [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) is
fitted to everyone, and the binary model has $`Y`$ among its predictors.
The outcome must be observed, and meaningful, whether or not the event
occurred.

Both are identities. If $`Y`$ is observed for all, they describe the
same number, and with saturated models they would give the same
estimate. They differ in what is being modeled:

|  | `"ltfu"` | `"dependent_ae"` |
|:---|:---|:---|
| `cppo` model applies to | patients without the event | all patients |
| Event model | $`D \mid A, X`$ | $`D \mid Y, A, X`$ |
| Data on $`Y`$ used from | patients without the event | all patients |
| Sensitive to | outcome model in a selected group | shape of the dependence on $`Y`$ |

The two outcome models cannot in general both satisfy proportional odds.
If the event depends on $`Y`$, removing patients with the event distorts
the distribution of $`Y`$, and it distorts it differently in each arm.

In the first factorization, selection on $`D = 0`$ causes no bias for
$`\psi_a`$. The conditional distribution $`F(\cdot \mid D = 0, a, x)`$
has no causal interpretation of its own and needs none, because it only
serves as an ingredient.

### What goes wrong when the dependence is ignored

Multiplying the two marginal probabilities gives

``` math
P(D = 0 \mid a, x)\,F(c \mid a, x) = P(S = 1 \mid a, x) -
\operatorname{Cov}\{\mathbb 1(Y \le c),\, \mathbb 1(D = 0) \mid a, x\}.
```

When low outcomes and events go together, as with hypoglycemia, the
covariance is negative and success is overestimated. The error is
usually larger in the arm with more events, so it does not cancel in the
difference.

## Computation

**Integral.** Between the lower boundary knot $`\ell`$ and the cutoff,
the density is available in closed form, $`f = F(1 - F)(-H')`$. The
integral is computed by Gauss-Legendre quadrature on each interval
between knots, where the density is smooth, with at least `n_quad` nodes
in total. The probability below $`\ell`$ is treated as a point mass at
$`\ell`$:

``` math
P(D = 0 \mid Y = \ell, a, x)\,F(\ell \mid a, x) +
\int_{\ell}^{c} P(D = 0 \mid Y = y, a, x)\, f(y \mid a, x)\,dy .
```

Without censoring, $`\ell`$ is the smallest observation and the first
term is negligible. With a `window` or a detection limit it may not be.
All patients below the limit are then assigned the event risk of a
patient *at* the limit, which is wrong if the risk keeps changing below
it. For this reason a `window` should not be combined with this type.

**Covariance.** In both factorizations the likelihood splits into one
factor for each model with no shared parameters. The information matrix
is block diagonal, and so is the matrix returned by
[`vcov()`](https://rdrr.io/r/stats/vcov.html). Marginal effects and
their standard errors follow by the delta method.

For `type = "HC0"` or `"HC1"`, each block is replaced by its sandwich
version and the blocks between the models are left at zero. That is
justified if the models are correct. If they are not, which is the usual
reason for a sandwich, these matrices are only partly robust.

With `cluster = ~site`, the blocks between the models are included,
since events and outcomes in the same cluster are correlated. Let
$`\psi_{g}`$ and $`\phi_{g}`$ be the sums of the scores of the event
model and the outcome model over cluster $`g`$, with $`\phi_g`$ adjusted
for the penalty, and zero for a cluster without patients in that model.
With $`A_\alpha`$ and $`A_\theta`$ the model-based covariance matrices,
the estimate is

``` math
\frac{G}{G-1} \sum_{g=1}^G u_g u_g^\top,
\qquad
u_g = \begin{pmatrix} A_\alpha \psi_g \\ A_\theta \phi_g \end{pmatrix},
```

the sandwich for the two sets of estimating equations taken together. It
needs a [`glm()`](https://rdrr.io/r/stats/glm.html) as event model.

## An alternative: censoring at the cutoff

There is a shortcut that needs a single model. A patient with the event
has failed, so treat their outcome as “somewhere above $`c`$”:

``` r

library(cppo)
library(marginaleffects)

d <- diabetes_trial
d$lower <- ifelse(d$rescue == 1, 7, d$hba1c)
d$upper <- ifelse(d$rescue == 1, Inf, d$hba1c)

fit_cens <- cppo(cens_y(lower, upper) ~ arm + baseline, data = d, cutoff = 7)
avg_comparisons(fit_cens, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>     0.123     0.0293 4.21   <0.001 15.3 0.0659  0.181
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

The two-part model gives 12.4 points (SE 2.9), much the same.

This uses the machinery for censoring to define a new outcome $`Y^\ast`$
that equals $`Y`$ without the event and is worse than $`c`$ with it.
Because it is a standard censored model via
[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md), it
works identically with either
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) or
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
(whereas
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
pairs an event model with a
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fit).
The model assumes proportional odds for $`Y^\ast`$, that is, *one* odds
ratio for the effect on the measurement and on the event together. The
two-part model lets these effects differ. When the treatment acts on
them in opposite directions, as with hypoglycemia, use the two-part
model.

## Comparison with logistic regression

The natural check is a logistic regression of $`S`$ on treatment and
baseline covariates, standardized over the covariates. Let
$`\hat Q(a, x)`$ be its fitted success probabilities. With an intercept
and a treatment term, its score equations force

``` math
\sum_{i : A_i = a} \{S_i - \hat Q(a, X_i)\} = 0 \qquad \text{for } a = 0, 1,
```

so predicted and observed numbers of successes agree in each arm. In a
randomized trial, the standardized estimate
$`\hat\psi^\ast = n^{-1}\sum_i \{\hat Q(1, X_i) - \hat Q(0, X_i)\}`$ is
therefore consistent for $`\psi_1 - \psi_0`$ even if the logistic model
is wrong (Rosenblum and van der Laan 2010), provided that $`S`$ is known
for every patient. In an observational study this protection is lost,
and the model has to be right.

Models from
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
do not satisfy this equation at the cutoff. They gain precision by using
the measured values, at the price of relying on the model.

If the `cppo`-based model is correct, its estimate $`\hat\psi`$ is the
more efficient one, and by the argument of Hausman (1978)

``` math
\operatorname{Var}(\hat\psi^\ast - \hat\psi) \approx
\operatorname{Var}(\hat\psi^\ast) - \operatorname{Var}(\hat\psi).
```

This gives the yardstick used in the applied guide. It is approximate,
and the difference of two estimated variances can be unstable or even
negative. The check also has limited power. With a standard error of 2.5
points for the difference, a bias of 3 points will be missed more often
than it is found. So choose the model on its merits beforehand.

## Relation to other work

Wason and Seaman (2013) introduced the *augmented binary method*, which
models a continuous component together with other failure criteria to
sharpen the analysis of a composite responder endpoint. McMenamin and
colleagues (2021) extended the idea to several components through latent
variables. Both assume normally distributed outcomes or errors.
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
follows the same logic with a semiparametric outcome model and a single
event.

## References

Hausman JA (1978). Specification tests in econometrics. *Econometrica*
46:1251–1271. [doi:10.2307/1913827](https://doi.org/10.2307/1913827)

International Council for Harmonisation (2019). *ICH E9(R1): Addendum on
estimands and sensitivity analysis in clinical trials*.

McMenamin M, Barrett JK, Berglind A, Wason JMS (2021). Employing a
latent variable framework to improve efficiency in composite endpoint
analysis. *Statistical Methods in Medical Research* 30:702–716.
[doi:10.1177/0962280220970986](https://doi.org/10.1177/0962280220970986)

Rosenblum M, van der Laan MJ (2010). Simple, efficient estimators of
treatment effects in randomized trials using generalized linear models
to leverage baseline variables. *International Journal of Biostatistics*
6(1).
[doi:10.2202/1557-4679.1138](https://doi.org/10.2202/1557-4679.1138)

Wason JMS, Seaman SR (2013). Using continuous data on tumour
measurements to improve inference in phase II cancer studies.
*Statistics in Medicine* 32:4639–4650.
[doi:10.1002/sim.5867](https://doi.org/10.1002/sim.5867)
