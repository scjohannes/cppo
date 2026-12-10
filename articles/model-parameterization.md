# Model Parameterization, Penalties, and 2D Tensor Splines

The [Get
started](https://scjohannes.github.io/cppo/articles/getting-started.md)
article shows how to fit `cppo` models and compute marginal responder
contrasts. This article opens the hood: how the conditional CDF is
guaranteed never to cross backward, why non-proportional odds deviations
combine a Ridge and a Roughness penalty, how Laplace-REML and Wood
(2016) unconditional standard errors work, and how 2D tensor-product
smooths bend across both outcome $`y`$ and covariate $`x_0`$.

## Monotone I-Splines and Guaranteed Non-Crossing CDFs

`cppo` models the conditional cumulative distribution function directly
on the logit scale:
``` math
F(y \mid x, z) = P(Y \le y \mid x, z) = \operatorname{expit}\!\big(h(y \mid x, z)\big) = \frac{1}{1 + \exp(-h(y \mid x, z))}.
```

For $`F(y \mid x, z)`$ to be a valid probability distribution for
**every** covariate vector $`(x, z)`$, the transformation
$`h(y \mid x, z)`$ must be strictly increasing in $`y`$. Traditional
partial proportional odds models add linear terms $`z^\top \gamma_y`$
across thresholds, which can invert ordering ($`F(y_2) < F(y_1)`$ for
$`y_2 > y_1`$) and break delta-method or simulation inference.

`cppo` eliminates crossing structurally by parameterizing the **positive
local slopes** of Ramsay (1988) monotone cubic I-splines
$`I_1(y), \dots, I_J(y) \in [0, 1]`$ (whose exact derivatives are the
non-negative cubic M-splines $`M_j(y) = d I_j / dy \ge 0`$):
``` math
h(y \mid x, z) = x_{\mathrm{lp}}^\top \beta + \sum_{j=1}^J w_j(z)\,\tilde{I}_j(y), \qquad w_j(z) = \exp\!\left(\eta_j + \sum_{k=1}^{K_{\mathrm{npo}}} Z_{ik}\, d_{k,j}\right) > 0.
```

Three design details make this parameterization both interpretable and
numerically safe:

1.  **Cutoff anchoring**: $`\tilde{I}_j(y) = I_j(y) - I_j(y_0)`$
    subtracts the basis evaluated at the clinical anchor
    $`y_0 = \texttt{cutoff}`$ (with an interior knot pinned at
    `cutoff`). Because $`\tilde{I}_j(y_0) = 0`$, the linear predictor
    $`x_{\mathrm{lp}}^\top \beta`$ equals the exact log-odds at
    `cutoff`.
2.  **Unconstrained parameter space**: All coefficients
    $`\theta = (\beta_{\mathrm{lp}}, \eta, d) \in \mathbb{R}^P`$ are
    completely unconstrained. Because
    $`w_j(z) = \exp(\eta_j + \sum_k Z_{ik} d_{k,j}) > 0`$,
    $`h'(y \mid x, z) = \sum_j w_j(z) M_j(y) > 0`$ for *any*
    $`\theta \in \mathbb{R}^P`$—including finite-difference Jacobian
    steps and multivariate normal simulation draws in `marginaleffects`.
3.  **Strict PO as the exact zero point**: Setting $`d_{k,j} = 0`$ for
    all $`j`$ makes $`w_j(z)`$ independent of $`z`$, collapsing the
    model exactly to strict proportional odds with constant
    $`\log \mathrm{OR}(y) \equiv \beta_k`$.

### Interactive Geometry: How $`d_1, \dots, d_8`$ Warp the CDF and $`\log \mathrm{OR}(y)`$

**Drag any bead vertically** below (or pick a preset) to see how local
log-slope stretches $`d_1, \dots, d_8`$ reshape the treatment CDF and
bend $`\log \mathrm{OR}(y)`$ while keeping both CDFs strictly monotone.

Interactive Geometry · Local Non-PO Slopes

Each `d`_(`j`) stretches the treatment slope in one local SBP band

Control climbs along `h`_(`0`)`(y)` with slope `e`^(`η`_(`j`));
treatment climbs with slope `e`^(`η`_(`j`)` + d`_(`j`))` > 0`. Because
exponentials are always positive, the treatment CDF can bend freely—or
even cross the control CDF—without ever losing monotonicity.

Exact PO (all 0)

Variance Shift (flat)

High-BP Tail Kink

Noisy Zigzag

**1. Drag d₁…d₈**vertical drag

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjEtZCIgdmlld2JveD0iMCAwIDMwMCAyMjAiIGNsYXNzPSJjcHBvLXN2ZyI+PC9zdmc+)

**2. Resulting CDFs F(y)**always monotone

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjEtY2RmIiB2aWV3Ym94PSIwIDAgMzAwIDIyMCIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

**3. Log-odds gap log OR(y)**flat = PO

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjEtbG9yIiB2aWV3Ym94PSIwIDAgMzAwIDIyMCIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

------------------------------------------------------------------------

## Ridge + Roughness Penalties, Laplace-REML, and Wood (2016) SEs

Allowing $`J`$ unconstrained non-PO parameters per covariate would
overfit local tail noise. Instead, `cppo` adds a trace-normalized
full-rank quadratic penalty
$`\frac{1}{2}\lambda\, d^\top S(\kappa)\, d`$ to the negative
log-likelihood:
``` math
S_{\mathrm{raw}}(\kappa) = I_J + \kappa\, D_1^\top D_1, \qquad S(\kappa) = \frac{J}{\operatorname{tr}(S_{\mathrm{raw}})}\, S_{\mathrm{raw}}(\kappa),
```
where $`\kappa = \texttt{control\$penalty\_ratio}`$ (default `1.0`) and
$`D_1`$ is the $`(J - 1) \times J`$ first-difference matrix. Normalizing
$`\frac{1}{J}\operatorname{tr}(S) = 1`$ keeps the interpretation of a
fixed smoothing parameter (such as `non_po_sp = 2.0`) consistent across
different spline degrees of freedom `df` and values of $`\kappa`$.

Why combine **both** $`I_J`$ (Ridge) and $`D_1^\top D_1`$ (Roughness)?

- **Blue Ridge springs ($`I_J`$)** pull every $`d_j`$ toward $`0`$
  (strict PO). Without them, a constant variance shift
  ($`d_1 = \dots = d_J = c`$) lies in the nullspace of $`D_1`$ and would
  escape penalization completely.
- **Orange Roughness springs ($`\kappa D_1^\top D_1`$)** pull
  neighboring slopes together. Without them, pure Ridge penalizes a
  smooth monotone tilt just as heavily as an erratic alternating zigzag.

### Interactive Physics & Wave Eigenmodes

Drag the hollow raw data targets, slide $`\lambda`$ and $`\kappa`$, and
inspect how the spring equilibrium and the 8 orthogonal wave eigenmodes
of $`S(\kappa)`$ ($`\mu_m = 1 + \kappa \cdot 4\sin^2(\pi(m-1)/(2J))`$)
respond.

Interactive Physics & Eigenmodes · Penalty Matrix S(κ)

Penalized non-PO is a physical spring equilibrium over 8 wave modes

Hollow rings show unpenalized data pulls; solid beads show the penalized
equilibrium `d̂`. **Blue Ridge springs** pull every bead to 0 (PO);
**Orange Roughness springs** pull neighbors together.

Flat Shift

Pure Zigzag

Smooth Trend + Noise

κ = 0 (Ridge)

κ = 1 (Balanced)

κ = 50 (Roughness)

Overall stiffness **λ** 2.0 `penalty_ratio` **κ** 1.0

**Spring equilibrium (drag hollow rings!)**Blue = Ridge, Orange = Diff

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjItc3ByaW5ncyIgdmlld2JveD0iMCAwIDQ2MCAyNDUiIGNsYXNzPSJjcHBvLXN2ZyI+PC9zdmc+)

**Implied log OR(y)**dashed = unpenalized

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjItbG9yIiB2aWV3Ym94PSIwIDAgMzIwIDI0NSIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

**Eigenmode stiffness spectrum: μ_(m) = 1 + κ·4 sin²(π(m−1) / 2J)**
smooth modes cheap, zigzags expensive

### Laplace-REML & Wood (2016) Unconditional Covariance in Practice

When smoothing parameters $`\lambda = e^\rho`$ are estimated rather than
fixed, `cppo` optimizes the Laplace-approximated restricted marginal
likelihood:
``` math
V_{\mathrm{REML}}(\rho) = \mathrm{nll}_{\mathrm{pen}}\big(\hat{\theta}(\rho), \rho\big) + \tfrac{1}{2}\log\big|H_{\mathrm{pen}}\big(\hat{\theta}(\rho), \rho\big)\big| - \tfrac{1}{2}\log\big|S_{\mathrm{total}}(\rho)\big|_+.
```

Treating $`\hat{\rho}`$ as fixed underestimates variance. `cppo`
therefore computes Wood’s (2016) unconditional covariance matrix by
combining the penalized inverse Hessian
$`V_{\mathrm{model}} = H_{\mathrm{pen}}^{-1}`$, the implicit
parameter-shift term $`J_\theta V_\rho J_\theta^\top`$, and the
symmetric matrix-square-root derivative term
$`\partial R / \partial \rho`$ (so unconditional variance stays strictly
positive-definite even when $`\hat{d} = 0`$).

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

# Compare model-based, Wood (2016) unconditional, and HC1 SEs on trt at cutoff=130
round(c(
  reml_model  = sqrt(vcov(fit_reml, type = "model")["trt", "trt"]),
  reml_uncond = sqrt(vcov(fit_reml, type = "unconditional")["trt", "trt"]),
  reml_HC1    = sqrt(vcov(fit_reml, type = "HC1")["trt", "trt"]),
  sap_model   = sqrt(vcov(fit_sap,  type = "model")["trt", "trt"])
), 4)
#>  reml_model reml_uncond    reml_HC1   sap_model 
#>      0.2251      0.2275      0.2216      0.2359
```

------------------------------------------------------------------------

## 2D Tensor-Product Non-PO Smooths (`non_po = ~ s(age)`)

When a continuous covariate `age` appears inside
`non_po = ~ s(age, k = 6)`, `cppo` builds a sum-to-zero constrained
cubic B-spline basis $`B_x(\text{age})`$ with $`K = k - 1`$ columns and
places it into $`Z`$. The corresponding $`K \cdot J`$ deviation block
$`d_{k,j}`$ spans the 2D grid
$`(\text{outcome } y) \times (\text{covariate age})`$ and is governed by
**two overlapping anisotropic Kronecker penalties** on the same
parameter slice:
``` math
S_B(\rho_y, \rho_x) = e^{\rho_y}\big(I_K \otimes S_y\big) + e^{\rho_x}\big(S_x \otimes I_J\big).
```

Because both penalties act on the same contiguous slice of $`\theta`$,
`cppo`’s Laplace-REML engine groups overlapping penalty slices into
connected blocks and computes $`\log |S_B(\rho_y, \rho_x)|_+`$ directly
from the positive eigenvalues of the combined block matrix—allowing
smoothness along outcome $`y`$ and along covariate `age` to adapt
independently.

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
#> 1.000000e+08 1.298300e+01 5.813000e+00 6.878053e+07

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

### Interactive 3D Surface: 1D `s(age)` vs. `non_po = ~ age` vs. 2D `non_po = ~ s(age)`

Switch between the three model families below, **drag the 3D surface to
orbit**, and move the two cutting planes to inspect which slices are
flat, linear, or curved.

Interactive 3D Geometry · 1D Smooth vs. 2D Tensor Product

What are the two dimensions in `non_po = ~ s(age)`?

Compare a bent ribbon (`y ~ trt + s(age)`), a twisted ruled fan
(`non_po = ~ age`), and a full 2D rubber landscape (`non_po = ~ s(age)`)
with separate anisotropic penalties λ_(y) and λ_(age).

CASE 1 · 1D SMOOTH

y ~ trt + s(age)

Curves along Age; dead flat along SBP (y).

CASE 2 · 1D NON-PO

non_po = ~ age

Curves along SBP (y); straight ruler along Age.

CASE 3 · 2D TENSOR

non_po = ~ s(age)

Curves along BOTH SBP (y) and Age!

**3D Effect Surface: Δh(y, age)**

Drag to orbit ·

Reset

**Slice 1: along SBP (y)** Age= 68

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjMtc3kiIHZpZXdib3g9IjAgMCAzMjAgMTEyIiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)

**Slice 2: along Age (x₀)** SBP= 150

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjMtc2EiIHZpZXdib3g9IjAgMCAzMjAgMTEyIiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)

**Penalty Spring Mesh** 2 penalties (λ_(y), λ_(age))

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjMtbmV0IiB2aWV3Ym94PSIwIDAgMzIwIDk4IiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)
