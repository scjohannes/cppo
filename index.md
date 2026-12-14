# cppo

**When you need to report how many patients reach a target: estimate it
from what you measured instead of a yes or no.**

Many studies measure a number and report a percentage: the share of
patients with an HbA1c of 7.0% or lower, a blood pressure below 130, a
pain score under 4.

If you can, analyze the measurement itself, for example by comparing
means. That is often the better choice, and many cutoffs are not well
justified. But sometimes a yes/no endpoint is firmly established, or
clinicians want to know how many more patients reach the target. The
usual analysis then turns each measurement into yes or no and fits a
logistic regression. That treats a patient who just missed the target
like one who was nowhere near it.

![Top: the HbA1c of 500 patients by treatment arm. Bottom: the same
patients reduced to responder or
non-responder.](reference/figures/README-measured.png)

Top: the HbA1c of 500 patients by treatment arm. Bottom: the same
patients reduced to responder or non-responder.

`cppo` is for this situation. It estimates the same percentages from the
measurements themselves, which usually gives a more precise result.
There is no need to assume a normal distribution or to transform skewed
outcomes. Every model can be fitted either by penalized likelihood
([`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md),
Laplace REML) or by full Bayesian Hamiltonian Monte Carlo
([`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md), via
`stanli`), using the same formula syntax and `marginaleffects` workflow.

## Example

If you can fit a logistic regression in R, you can use `cppo`. The
package includes a simulated trial with 500 patients. How many more
reach the target on the drug?

``` r

library(cppo)
library(marginaleffects)

# Usual: yes/no outcome
fit_glm <- glm(hba1c <= 7 ~ arm + baseline, family = binomial, data = diabetes_trial)
avg_comparisons(fit_glm, variables = "arm")

# Frequentist cppo: measured outcome, with the target as cutoff
fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
avg_comparisons(fit, variables = "arm")

# Bayesian bcppo: same formula, full posterior via Hamiltonian Monte Carlo
fit_b <- bcppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7, seed = 1)
avg_comparisons(fit_b, variables = "arm")
```

|                      | More patients at target on the drug | 95% interval |
|----------------------|-------------------------------------|--------------|
| Logistic regression  | 12.2 percentage points              | 4.5 to 20.0  |
| `cppo` (frequentist) | 14.0 percentage points              | 8.1 to 19.9  |
| `bcppo` (Bayesian)   | 14.0 percentage points              | 7.9 to 20.1  |

**The extra precision has a price.** It comes from assuming that the
drug has the same odds ratio at every cutoff (*proportional odds*). If
that is wrong, the estimate can be biased. The documentation shows how
to check the assumption and how to relax it.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("scjohannes/cppo")
install.packages(c("marginaleffects", "ggplot2")) # used in the guides
```

The package contains C++ code. On Windows you need
[Rtools](https://cran.r-project.org/bin/windows/Rtools/), and on macOS
the Xcode command line tools.

To run Bayesian models with
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md), also
install `stanli` and download its precompiled runtime once:

``` r

install.packages("stanli", repos = "https://seantalts.r-universe.dev")
stanli::stanli_install()
```

## What it handles

| Your situation | In `cppo` | Guide |
|----|----|----|
| A target on a continuous outcome | `cppo(y ~ arm + baseline, cutoff = 7)` or `bcppo(...)` | [Get started](https://scjohannes.github.io/cppo/articles/cppo.html) |
| The effect may differ between mild and severe cases | `non_po = ~arm` | [When the effect differs across cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.html) |
| Results such as “\<5” or “10 to 20” | `cens_y(lower, upper) ~ ...` | [Detection limits, ranges and rounding](https://scjohannes.github.io/cppo/articles/detection-limits.html) |
| Rescue medication, dropout or side effects count as failure | [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md) | [Composite endpoints](https://scjohannes.github.io/cppo/articles/composite-endpoints.html) |
| Several hospitals, curved covariate effects, subgroups | Random intercepts, `s(age)` | [Covariates and study sites](https://scjohannes.github.io/cppo/articles/covariates-and-sites.html) |
| Writing the protocol or the paper |  | [Planning and reporting](https://scjohannes.github.io/cppo/articles/planning-and-reporting.html) |

**For statisticians:** [cppo for
statisticians](https://scjohannes.github.io/cppo/articles/statistical-overview.html)
covers the estimand, the model, efficiency, assumptions and related
methods. [The parameterization in
pictures](https://scjohannes.github.io/cppo/articles/parameterization.html)
shows how effects can vary without predictors that cross. [Intercurrent
events in
pictures](https://scjohannes.github.io/cppo/articles/intercurrent-events.html)
shows how composite endpoints are estimated from two models. A
[simulation
study](https://scjohannes.github.io/cppo/articles/simulation-study.html)
shows how much there is to gain and when the method fails.

**Technical documentation:** [model and
likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.html),
[penalties and
inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.html),
[composite endpoints:
theory](https://scjohannes.github.io/cppo/articles/composite-theory.html),
[Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.html).

## Inspiration and references

`cppo` builds on ideas, methods, and interfaces pioneered by several R
packages and foundational papers:

- **[`rms`](https://CRAN.R-project.org/package=rms)** (Frank E. Harrell
  Jr.) — continuous cumulative-link proportional odds modeling (`orm()`)
  and sign parameterization, partial proportional odds (Peterson &
  Harrell 1990), semiparametric cumulative probability models for
  continuous outcomes (Liu, Shepherd, Li & Harrell 2017), and
  *Regression Modeling Strategies* (Harrell 2015).
- **[`rmsb`](https://CRAN.R-project.org/package=rmsb)** (Frank E.
  Harrell Jr.) — Bayesian constrained partial proportional odds modeling
  (`blrm()`).
- **[`Hmisc`](https://CRAN.R-project.org/package=Hmisc)** (Frank E.
  Harrell Jr.) — the `Ocens()` censored continuous and ordinal outcome
  interface, supported directly by
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md).
- **[`tram`](https://CRAN.R-project.org/package=tram) &
  [`mlt`](https://CRAN.R-project.org/package=mlt)** (Torsten Hothorn,
  Lisa Möst & Peter Bühlmann) — Most Likely Transformations (Hothorn,
  Möst & Bühlmann 2018) and continuous outcome logistic regression
  (`Colr()`).
- **[`mgcv`](https://CRAN.R-project.org/package=mgcv)** (Simon N. Wood)
  — penalized regression splines, Laplace REML smoothing parameter
  selection (Wood 2011), and unconditional covariance estimation
  accounting for smoothing-parameter uncertainty (Wood, Pya & Säfken
  2016).
- **Monotone I-splines** — Ramsay (1988), used to guarantee monotone
  cumulative logits for both the baseline and non-proportional odds
  departures.
- **[`stanli`](https://github.com/seantalts/stanli) & Stan** — Sean
  Talts’s Stan Language Interpreter (`stanli`), which powers
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  without requiring local C++ compilation, and Stan (Carpenter et
  al. 2017).
- **[`marginaleffects`](https://CRAN.R-project.org/package=marginaleffects)
  & [`insight`](https://CRAN.R-project.org/package=insight)** —
  standardized marginal predictions, risk differences, risk ratios, and
  odds ratios (Arel-Bundock, Greifer & Heiss 2024; Lüdecke, Waggoner &
  Makowski 2019).

### References

- Arel-Bundock V, Greifer N, Heiss A (2024). How to interpret
  statistical models using `marginaleffects` for R and Python. *Journal
  of Statistical Software* 111(9):1–32.
  [doi:10.18637/jss.v111.i09](https://doi.org/10.18637/jss.v111.i09)
- Carpenter B, Gelman A, Hoffman MD, Lee D, Goodrich B, Betancourt M,
  Brubaker M, Guo J, Li P, Riddell A (2017). Stan: A probabilistic
  programming language. *Journal of Statistical Software* 76(1):1–32.
  [doi:10.18637/jss.v076.i01](https://doi.org/10.18637/jss.v076.i01)
- Harrell FE Jr (2015). *Regression Modeling Strategies: With
  Applications to Linear Models, Logistic and Ordinal Regression, and
  Survival Analysis* (2nd ed.). Springer.
  [doi:10.1007/978-3-319-19425-7](https://doi.org/10.1007/978-3-319-19425-7)
- Hothorn T, Möst L, Bühlmann P (2018). Most likely transformations.
  *Scandinavian Journal of Statistics* 45(1):110–134.
  [doi:10.1111/sjos.12291](https://doi.org/10.1111/sjos.12291)
- Liu Q, Shepherd BE, Li C, Harrell FE (2017). Modeling continuous
  response variables using ordinal regression. *Statistics in Medicine*
  36(27):4316–4335.
  [doi:10.1002/sim.7433](https://doi.org/10.1002/sim.7433)
- Lüdecke D, Waggoner P, Makowski D (2019). `insight`: A unified
  interface to access information from model objects in R. *Journal of
  Open Source Software* 4(38):1412.
  [doi:10.21105/joss.01412](https://doi.org/10.21105/joss.01412)
- Peterson B, Harrell FE (1990). Partial proportional odds models for
  ordinal response variables. *Journal of the Royal Statistical Society:
  Series C (Applied Statistics)* 39(2):205–217.
  [doi:10.2307/2347760](https://doi.org/10.2307/2347760)
- Ramsay JO (1988). Monotone regression splines in action. *Statistical
  Science* 3(4):425–441.
  [doi:10.1214/ss/1177012761](https://doi.org/10.1214/ss/1177012761)
- Wood SN (2011). Fast stable restricted maximum likelihood and marginal
  likelihood estimation of semiparametric generalized linear models.
  *Journal of the Royal Statistical Society: Series B* 73(1):3–36.
  [doi:10.1111/j.1467-9868.2010.00749.x](https://doi.org/10.1111/j.1467-9868.2010.00749.x)
- Wood SN, Pya N, Säfken B (2016). Smoothing parameter and model
  selection for general smooth models. *Journal of the American
  Statistical Association* 111(516):1548–1563.
  [doi:10.1080/01621459.2016.1180986](https://doi.org/10.1080/01621459.2016.1180986)

## Status

`cppo` is new and was vibe-coded, that is, written with extensive help
from AI. Its numerical core is tested against a separate implementation
in plain R and against
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html).

Please report problems at <https://github.com/scjohannes/cppo/issues>.

## License

MIT
