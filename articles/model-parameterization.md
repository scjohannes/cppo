# Under the Hood: Math, Splines, Penalties, and 2D Smooths

You do not need to read this article to run applied analyses with `cppo`
— start with [Get Started: From Logistic Regression to
`cppo`](https://scjohannes.github.io/cppo/articles/getting-started.md)
if you have not already.

Read this article when you want to open the hood as an applied
researcher or statistician: **how** `cppo` parameterizes continuous
cumulative probabilities so different cutoffs’ linear predictors can
**never intersect**, **why** its non-proportional odds penalty combines
two kinds of springs, **how** Laplace-REML and Wood (2016) standard
errors work, and **what** a 2D smooth (`non_po = ~ s(age)`) actually
looks like.

------------------------------------------------------------------------

## 1. The parameterization — and why we avoid intersecting linear predictors

### Starting from logistic regression

In standard logistic regression at a single cutoff $`c`$, you model one
linear predictor:
``` math
\operatorname{logit}\, P(Y \le c \mid x) = \alpha_c + x^\top \beta.
```

To model the whole continuous distribution at once, we replace the
single intercept $`\alpha_c`$ with a continuous function of the
threshold $`y`$, giving a cumulative linear predictor
$`h(y \mid x, z)`$:
``` math
F(y \mid x, z) = P(Y \le y \mid x, z) = \operatorname{expit}\!\big(h(y \mid x, z)\big) = \frac{1}{1 + \exp\!\big(-h(y \mid x, z)\big)}.
```

### The trap in classic partial proportional odds: intersecting linear predictors

Now suppose you want the effect of a covariate $`z`$ (like treatment or
age) to vary across cutoffs $`y`$ (non-proportional odds). The textbook
way to write a partial proportional odds model is **additive**:
``` math
h_{\text{additive}}(y \mid x, z) = \alpha(y) + x^\top \beta + z^\top \gamma(y).
```

That looks harmless — until you notice a fatal flaw for applied work.
For any patient with covariates $`(x, z)`$, the probability of being
below `140 mmHg` **must** be at least as large as the probability of
being below `130 mmHg`:
``` math
y_1 < y_2 \quad \Longrightarrow \quad h(y_1 \mid x, z) < h(y_2 \mid x, z).
```

In an additive model, the extra term $`z^\top \gamma(y)`$ is
unconstrained. If $`z^\top \gamma(y)`$ drops faster than $`\alpha(y)`$
rises — either for a patient with a large covariate value $`z`$, or when
an inference algorithm nudges parameters slightly to compute standard
errors — the linear predictors for two thresholds **intersect**:
$`h(y_2 \mid x, z) < h(y_1 \mid x, z)`$ even though $`y_2 > y_1`$!

Intersecting linear predictors break an applied analysis in three
painful ways:

1.  **Impossible negative probabilities**: The model predicts
    $`P(y_1 < Y \le y_2 \mid x, z) = F(y_2) - F(y_1) < 0`$ (and a
    negative probability density $`f(y) < 0`$, where $`\log f(y)`$ is
    undefined!).
2.  **Fragile optimization and out-of-sample prediction**: A fit that
    happens to stay monotone on the training rows can still cross
    backward for a new patient in `predict(newdata)`.
3.  **Broken delta-method and simulation confidence intervals**:
    Packages like `marginaleffects` compute standard errors by
    perturbing parameters slightly (finite-difference Jacobians) or
    drawing multivariate normal parameter simulations. Under additive
    non-PO, a small parameter nudge near a flat region can cross two
    cutoffs and blow up the variance calculation.

> **Important distinction:** Avoiding intersecting linear predictors
> does **not** stop the **Drug** curve and the **Control** curve from
> crossing each other! If a drug tightens the spread of blood pressure,
> the Drug CDF *should* cross the Control CDF cleanly. What must never
> cross are **two cutoffs for the same patient** — each patient’s own
> curve $`F(y \mid x, z)`$ must always climb uphill as $`y`$ increases.

### `cppo`’s solution: strictly positive local slope multipliers

Instead of *adding* an unconstrained function $`z^\top \gamma(y)`$ that
can turn the slope negative, `cppo` builds $`h(y \mid x, z)`$ out of
smooth, strictly uphill building blocks — Ramsay (1988) monotone cubic
**I-splines** $`I_1(y), \dots, I_J(y) \in [0, 1]`$ (whose derivatives
are the non-negative cubic M-splines $`M_j(y) = dI_j / dy \ge 0`$) — and
**stretches or compresses** each local slope by an exponentiated (always
positive!) multiplier:

``` math
h(y \mid x, z) = x_{\mathrm{lp}}^\top \beta + \sum_{j=1}^J w_j(z)\,\tilde{I}_j(y), \qquad w_j(z) = \exp\!\left(\eta_j + \sum_{k=1}^{K_{\mathrm{npo}}} Z_{ik}\, d_{k,j}\right) > 0.
```

Why this parameterization is so clean for both applied work and
computation:

1.  **Structurally impossible for linear predictors to intersect**:
    Because $`w_j(z) = \exp(\dots) > 0`$ and $`M_j(y) \ge 0`$, the slope
    along $`y`$ is
    ``` math
    h'(y \mid x, z) = \frac{\partial}{\partial y} h(y \mid x, z) = \sum_{j=1}^J w_j(z)\, M_j(y) > 0
    ```
    for **every** covariate profile $`(x, z)`$ and **every**
    unconstrained parameter vector
    $`\theta = (\beta_{\mathrm{lp}}, \eta, d) \in \mathbb{R}^P`$. No
    constraints, no boundary crashes, and 100% safe finite-difference
    Jacobians and simulation draws in `marginaleffects`.
2.  **Direct interpretation at your clinical cutoff**: Setting
    `cutoff = y_0` pins an interior knot at $`y_0`$ and centers the
    basis as $`\tilde{I}_j(y) = I_j(y) - I_j(y_0)`$. Because
    $`\tilde{I}_j(y_0) = 0`$, the linear predictor
    $`x_{\mathrm{lp}}^\top \beta`$ equals the **exact log-odds at
    `cutoff`** — just like standard logistic regression at
    `y <= cutoff`!
3.  **Strict proportional odds is the exact zero point**: Setting all
    $`d_{k,j} = 0`$ makes $`w_j(z) = \exp(\eta_j)`$ independent of
    $`z`$, collapsing the model cleanly to strict proportional odds with
    a flat $`\log\mathrm{OR}(y) \equiv \beta_k`$.

### Interactive view: how local slope multipliers bend the treatment effect safely

Pick a clinical scenario preset below — or **drag any blue dot up/down**
— to see how changing local slopes $`d_1, \dots, d_8`$ reshapes the Drug
curve and the treatment log-odds ratio while keeping both probability
curves strictly uphill (never intersecting backward).

Interactive Parameterization · Non-Intersecting Linear Predictors

Positive slope multipliers let the treatment effect bend freely without
ever crossing backward

Control climbs along the baseline curve with slope `e`^(`η`_(`j`)); Drug
climbs with slope `e`^(`η`_(`j`)` + d`_(`j`))` > 0`. Drag any dot in
Panel 1 to make the Drug curve steeper (up) or flatter (down) in that BP
band.

Constant OR (Strict PO)

Tighter Spread on Drug

Severe High-BP Tail

Noisy Overfit Zigzag

**1. Drag slopes d₁…d₈**up = steeper

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjEtZCIgdmlld2JveD0iMCAwIDMwMCAyMjAiIGNsYXNzPSJjcHBvLXN2ZyI+PC9zdmc+)

**2. Responder curves P(Y ≤ y)**always uphill

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjEtY2RmIiB2aWV3Ym94PSIwIDAgMzAwIDIyMCIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

**3. Treatment log-OR(y)**flat = constant OR

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjEtbG9yIiB2aWV3Ym94PSIwIDAgMzAwIDIyMCIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

------------------------------------------------------------------------

## 2. Preventing overfitting: Ridge + Roughness penalties

Giving a treatment variable $`J = 8`$ completely unconstrained local
slopes $`d_1, \dots, d_8`$ would invite overfitting to random noise in
the tails. `cppo` therefore adds a full-rank quadratic penalty
$`\frac{1}{2}\lambda\, d^\top S(\kappa)\, d`$ to the negative
log-likelihood:

``` math
S_{\mathrm{raw}}(\kappa) = I_J + \kappa\, D_1^\top D_1, \qquad S(\kappa) = \frac{J}{\operatorname{tr}(S_{\mathrm{raw}})}\, S_{\mathrm{raw}}(\kappa),
```

where $`\kappa = \texttt{control\$penalty\_ratio}`$ (default `1.0`) and
$`D_1`$ is the $`(J - 1) \times J`$ first-difference matrix. Normalizing
$`\frac{1}{J}\operatorname{tr}(S) = 1`$ keeps the meaning of a fixed
penalty (such as `non_po_sp = 2.0`) comparable even if you change `df`
or $`\kappa`$.

Why combine **both** penalties instead of just one?

- **Blue Ridge springs ($`I_J`$)** pull every $`d_j`$ toward $`0`$
  (constant odds ratio / strict PO). Without Ridge, a uniform variance
  shift ($`d_1 = \dots = d_J = c`$) has zero differences ($`D_1 d = 0`$)
  and would never be shrunk toward PO at all.
- **Orange Roughness springs ($`\kappa D_1^\top D_1`$)** pull
  neighboring slopes together. Without Roughness, pure Ridge penalizes a
  real smooth tilt just as heavily as an erratic alternating zigzag!

### Interactive view: how the two springs smooth noise while keeping real shifts

Drag the hollow unpenalized estimates, move the shrinkage ($`\lambda`$)
and smoothness-ratio ($`\kappa`$) sliders, and look below at how the
penalty splits any curve into 8 orthogonal wave patterns (eigenmodes)
with stiffness
$`\mu_m = 1 + \kappa \cdot 4\sin^2\!\big(\pi(m - 1)/(2J)\big)`$.

Interactive Regularization · Penalty Matrix S(κ)

Blue springs shrink toward constant OR; orange springs iron out random
wiggles

Hollow rings show noisy unpenalized estimates; solid dots show the
penalized fit `d̂`. **Blue Ridge springs** pull every slope toward 0
(strict PO); **Orange Roughness springs** pull neighboring slopes
together.

Real Spread Shift (keep)

Pure Noise Zigzag (flatten)

Real Trend + Noise (smooth)

κ = 0 (Ridge only)

κ = 1 (Default balanced)

κ = 50 (Strong smoothing)

Shrinkage strength **λ** 2.0 Smoothness ratio **κ** 1.0

**Spring equilibrium (drag hollow rings!)**Blue = Ridge, Orange = Smooth

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjItc3ByaW5ncyIgdmlld2JveD0iMCAwIDQ2MCAyNDUiIGNsYXNzPSJjcHBvLXN2ZyI+PC9zdmc+)

**Implied treatment log-OR(y)**dashed = overfit raw

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjItbG9yIiB2aWV3Ym94PSIwIDAgMzIwIDI0NSIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

**Spectral view: 8 orthogonal wave modes μ_(m) = 1 + κ·4 sin²(π(m−1) /
2J)** smooth shapes cheap, zigzags expensive

------------------------------------------------------------------------

## 3. Automatic smoothing, Wood (2016) SEs, random intercepts, and cluster-robust variance

### Laplace-REML smoothing parameter selection

When smoothing parameters $`\lambda = e^\rho`$ are estimated from the
data (`non_po_sp = NULL`, or whenever `s()` or `(1 | site)` is present),
`cppo` minimizes the Laplace-approximated restricted marginal negative
log-likelihood:

``` math
V_{\mathrm{REML}}(\rho) = \mathrm{nll}_{\mathrm{pen}}\big(\hat{\theta}(\rho), \rho\big) + \tfrac{1}{2}\log\big|H_{\mathrm{pen}}\big(\hat{\theta}(\rho), \rho\big)\big| - \tfrac{1}{2}\log\big|S_{\mathrm{total}}(\rho)\big|_+.
```

Intuitively, Laplace-REML acts like automatic empirical-Bayes model
selection: it lets a curve stay flexible when the data genuinely show
non-proportionality or nonlinearity, and shrinks it smoothly back toward
strict PO / linearity when apparent wiggles are consistent with sampling
noise.

### Wood (2016) unconditional standard errors

If you estimate $`\hat{\rho}`$ from the data and then compute standard
errors as if $`\hat{\rho}`$ had been fixed in advance
(`V_model = H_pen^{-1}`), your confidence intervals are slightly too
narrow because they ignore uncertainty in the smoothing parameter
itself.

`cppo` therefore defaults [`vcov()`](https://rdrr.io/r/stats/vcov.html)
to **Wood (2016) unconditional covariance** whenever any smoothing
parameter is estimated by REML. It augments
$`V_{\mathrm{model}} = H_{\mathrm{pen}}^{-1}`$ with both:

- the implicit parameter-shift term $`J_\theta V_\rho J_\theta^\top`$
  (how $`\hat{\theta}`$ moves when $`\rho`$ varies), and
- the symmetric matrix-square-root derivative term
  $`\partial R / \partial \rho`$ (so unconditional variance stays
  strictly positive-definite even if a penalized component shrinks all
  the way to $`\hat{d} = 0`$).

``` r

library(cppo)

set.seed(2026)
n <- 320
df <- data.frame(
  trt = rbinom(n, 1, 0.5),
  x0  = rnorm(n),
  age = runif(n, 35, 80)
)
age_s <- (df$age - 55) / 15
df$y  <- 135 - 5.5 * df$trt + 5.0 * df$x0 + 4.5 * plogis(2.2 * age_s) +
  rnorm(n, 0, ifelse(df$trt == 1, 9.5, 13.0) + 2.2 * pmax(0, age_s))

fit_reml <- cppo(y ~ trt + x0, non_po = ~ trt, data = df, cutoff = 130)
fit_sap  <- cppo(y ~ trt + x0, non_po = ~ trt, data = df, cutoff = 130, non_po_sp = 2.0)

# Compare model-based, Wood (2016) unconditional, and HC1 SEs on trt at cutoff = 130
round(c(
  reml_model  = sqrt(vcov(fit_reml, type = "model")["trt", "trt"]),
  reml_uncond = sqrt(vcov(fit_reml, type = "unconditional")["trt", "trt"]),
  reml_HC1    = sqrt(vcov(fit_reml, type = "HC1")["trt", "trt"]),
  sap_model   = sqrt(vcov(fit_sap,  type = "model")["trt", "trt"])
), 4)
#>  reml_model reml_uncond    reml_HC1   sap_model 
#>      0.2251      0.2275      0.2216      0.2359
```

### Gaussian random intercepts and penalized cluster-robust `vcov()`

Two additional features plug directly into this same machinery:

- **Gaussian random intercepts (`(1 | site)` or `re(site)`)**: A
  grouping factor with $`G`$ levels appends its $`n \times G`$ indicator
  columns to $`X_{\mathrm{lp}}`$ with ridge penalty
  $`S_{\mathrm{re}} = I_G`$ and smoothing parameter
  $`\lambda_{\mathrm{re}} = e^{\rho_{\mathrm{re}}} = \sigma_{\text{site}}^{-2}`$
  (Wood 2011). The intercept optimality condition together with the
  ridge penalty automatically yields $`\sum_{g=1}^G \hat{u}_g = 0`$ and
  $`\hat{\sigma}_{\text{site}} = \hat{\lambda}_{\mathrm{re}}^{-1/2}`$.
- **Penalized sandwich & multi-way cluster
  [`vcov()`](https://rdrr.io/r/stats/vcov.html)**: At a penalized
  optimum, the sum of observation likelihood scores equals the penalty
  gradient $`S_{\mathrm{total}}(\lambda)\hat{\theta} \neq 0`$. Before
  forming the sandwich Gram matrix across $`G`$ represented
  units/clusters,
  [`vcov.cppo()`](https://scjohannes.github.io/cppo/reference/vcov.cppo.md)
  subtracts the exact analytic share
  $`S_{\mathrm{total}}(\lambda)\hat{\theta} / G`$ from each unit
  (preventing artificial SE inflation under penalization without masking
  unconverged fits). Multi-way formulas like
  `cluster = ~ site + physician` use Cameron–Gelbach–Miller (2011)
  inclusion–exclusion with optional PSD eigenvalue flooring
  (`fix = TRUE`).

------------------------------------------------------------------------

## 4. 2D Tensor-Product Smooths (`non_po = ~ s(age)`)

When a continuous baseline variable like `age` enters
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md), you
have three levels of flexibility:

1.  **`y ~ trt + x0 + s(age, k = 6)` (1D curved effect, constant across
    BP)**: Age shifts blood pressure along a smooth curve, but its odds
    ratio is the same at every BP threshold.
2.  **`y ~ trt + x0 + age`, `non_po = ~ age` (Straight-line age, varying
    across BP)**: Age enters linearly, but its effect can change across
    BP thresholds (for example, BP variance increases linearly with
    age).
3.  **`y ~ trt + x0 + s(age, k = 5)`, `non_po = ~ trt + s(age, k = 5)`
    (2D tensor surface)**: The effect bends smoothly along **both** age
    and blood pressure!

Mathematically, placing `s(age, k = K + 1)` inside `non_po` builds a
sum-to-zero constrained cubic B-spline basis $`B_x(\text{age})`$ with
$`K`$ columns in $`Z`$. Its $`K \cdot J`$ deviation block $`d_{k,j}`$
spans the 2D grid $`(\text{outcome } y) \times (\text{covariate age})`$
and is governed by **two overlapping anisotropic Kronecker penalties**
acting on the exact same parameter slice:

``` math
S_B(\rho_y, \rho_x) = e^{\rho_y}\big(I_K \otimes S_y\big) + e^{\rho_x}\big(S_x \otimes I_J\big).
```

Because both penalties overlap on the same slice of $`\theta`$, `cppo`’s
Laplace-REML engine partitions overlapping penalties into connected
blocks and computes $`\log |S_B(\rho_y, \rho_x)|_+`$ directly from the
positive eigenvalues of the combined block matrix — letting smoothness
along outcome $`y`$ and along covariate `age` adapt independently.

``` r

fit_1d  <- cppo(y ~ trt + x0 + s(age, k = 6), data = df, cutoff = 130, df = 6L)
fit_lin <- cppo(y ~ trt + x0 + age, non_po = ~ age, data = df, cutoff = 130, df = 6L)
fit_2d  <- cppo(
  y ~ trt + x0 + s(age, k = 5),
  non_po = ~ trt + s(age, k = 5),
  data = df,
  cutoff = 130,
  df = 6L
)

# Estimated anisotropic smoothing parameters (main smooth + non-PO y & x penalties)
round(fit_2d$lambdas, 3)
#>       s(age)      npo:trt npo:s(age):y npo:s(age):x 
#> 1.000000e+08 1.298300e+01 5.813000e+00 6.827156e+07

data.frame(
  Model  = c("1D s(age)", "Linear non_po = ~ age", "2D non_po = ~ trt + s(age)"),
  EDF    = round(c(fit_1d$edf, fit_lin$edf, fit_2d$edf), 2),
  LogLik = round(c(fit_1d$loglik, fit_lin$loglik, fit_2d$loglik), 2)
)
#>                        Model  EDF   LogLik
#> 1                  1D s(age) 10.0 -1245.41
#> 2      Linear non_po = ~ age 11.9 -1241.82
#> 3 2D non_po = ~ trt + s(age) 13.3 -1237.86
```

### Interactive 3D view: comparing all three ways `age` can enter `cppo`

Click the three model cards below, **drag the 3D surface to rotate**,
and slide the Age and SBP cutting planes to see which slices are flat,
straight, or curved.

Interactive 3D Surface · 1D Curve vs. 2D Tensor Product

How age can affect blood pressure: curved shift, linear spread shift, or
full 2D surface

Compare a bent ribbon (`y ~ trt + s(age)`), a twisted fan
(`non_po = ~ age`), and a full 2D flexible sheet (`non_po = ~ s(age)`)
with separate smoothness controls λ_(y) and λ_(age).

CASE 1 · 1D CURVE

y ~ trt + s(age)

Curves along Age; same effect at every BP.

CASE 2 · LINEAR NON-PO

non_po = ~ age

Curves along BP; straight line along Age.

CASE 3 · 2D SURFACE

non_po = ~ s(age)

Curves smoothly along BOTH BP and Age!

**3D Effect Surface: Δh(y, age)**

Drag to rotate ·

Reset

**Slice 1: across BP (y)** Age= 68

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjMtc3kiIHZpZXdib3g9IjAgMCAzMjAgMTEyIiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)

**Slice 2: across Age** BP= 150

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjMtc2EiIHZpZXdib3g9IjAgMCAzMjAgMTEyIiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)

**Penalty Spring Mesh** 2 penalties (λ_(y), λ_(age))

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjMtbmV0IiB2aWV3Ym94PSIwIDAgMzIwIDk4IiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)

------------------------------------------------------------------------

## 5. Quick reference: unified unconstrained parameter vector

Every `cppo` fit stores its entire parameter vector as one unconstrained
vector $`\theta = (\beta_{\mathrm{lp}}, \eta, d) \in \mathbb{R}^P`$
(returned by `coef(fit)`):

| Block | Length | Role |
|----|----|----|
| $`\beta_{\mathrm{lp}}`$ | $`P_{\mathrm{lp}}`$ | Intercept at `cutoff`, linear covariate slopes, 1D `s()` spline weights, and `(1 | site)` random intercepts |
| $`\eta`$ | $`J`$ | Baseline monotone I-spline log-slopes ($`w_{0,j} = e^{\eta_j} > 0`$) |
| $`d`$ | $`K_{\mathrm{npo}} \cdot J`$ | Non-PO log-slope deviations ($`w_j(z) = \exp(\eta_j + \sum_k Z_{ik} d_{k,j}) > 0`$) |

Because every coordinate of $`\theta`$ is completely unconstrained while
every cumulative linear predictor remains strictly increasing in $`y`$,
Newton–Raphson optimization, Laplace-REML differentiation,
finite-difference Jacobians, and simulation-based confidence intervals
([`marginaleffects::inferences()`](https://rdrr.io/pkg/marginaleffects/man/inferences.html))
operate over $`\mathbb{R}^P`$ without ever encountering intersecting
linear predictors.
