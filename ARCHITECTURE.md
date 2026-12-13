# Architecture

For people who work on the code: the public interface, the parameter
layout shared by R, C++, and Stan, and both estimation engines
([`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)). User
documentation is in `vignettes/`. The mathematics is explained at more
length in `vignettes/parameterization.Rmd`,
`vignettes/model-and-likelihood.Rmd`,
`vignettes/penalties-and-inference.Rmd`, `vignettes/bayesian-model.Rmd`,
`vignettes/intercurrent-events.Rmd` and
`vignettes/composite-theory.Rmd`. If this file and the code disagree,
the code is right and this file needs fixing.

------------------------------------------------------------------------

## 1. Public interface

### Core Model Fitting

``` r

cppo(
  formula,
  data,
  non_po = NULL,
  cutoff = NULL,
  window = NULL,
  df = 8L,
  knots = NULL,
  non_po_sp = NULL,
  sp_max = Inf,
  weights = NULL,
  subset = NULL,
  na.action = stats::na.omit,
  control = cppo_control()
)

cppo_control(
  penalty_ratio = 1.0,
  max_iter = 200L,
  tol = 1e-8,
  max_reml_iter = 60L,
  reml_tol = 1e-6,
  sp_min = 1e-4,
  n_threads = 1L
)

bcppo(
  formula,
  data = NULL,
  non_po = NULL,
  cutoff = NULL,
  window = NULL,
  df = 8L,
  knots = NULL,
  non_po_sp = NULL,
  weights = NULL,
  subset = NULL,
  na.action = stats::na.omit,
  penalty_ratio = 1.0,
  priors = bcppo_priors(),
  chains = 4L,
  parallel_chains = NULL,
  iter_warmup = 1000L,
  iter_sampling = 1000L,
  adapt_delta = 0.9,
  max_treedepth = 10L,
  init = c("cppo", "neutral"),
  seed = NULL,
  refresh = 0L,
  ...
)

bcppo_priors(
  intercept_sd = 5.0,
  intercept_mean = 0.0,
  beta_sd = 2.5,
  beta_mean = 0.0,
  beta_prior = NULL,
  eta_mean = NULL,
  eta_sd = 2.5,
  smooth_sd = 1.5,
  smooth_df = 3.0,
  re_sd = 1.0,
  re_df = 3.0,
  npo_sd = 1.0,
  npo_df = Inf,
  autoscale = TRUE
)
```

### Censoring & Intercurrent Events

- `cens_y(lower, upper = lower)`: creates `"cppo_cens"` response vectors
  supporting exact, left-censored (`lower = -Inf`), right-censored
  (`upper = Inf`), interval-censored (`lower < upper`), and missing
  (`NA`) observations. Both
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  natively parse numeric vectors,
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html)
  (`"right"`, `"left"`, `"interval"`, `"interval2"`), and
  [`rms::Ocens`](https://rdrr.io/pkg/rms/man/Ocens.html) without hard
  dependencies.
- `two_part_responder(ice_fit, cont_fit, cutoff = cont_fit$cutoff, type = c("ltfu", "dependent_ae"), y_var = NULL, n_quad = 24L)`:
  combines an intercurrent-event (ICE) model with a continuous `cppo`
  fit for responder estimands $`P(Y \le c \land D = 0 \mid R, X_0)`$ via
  either factorized (`"ltfu"`) or Gauss-Legendre integrated
  (`"dependent_ae"`) prediction, exposing the same S3 contract (`coef`,
  `set_coef`, `vcov`, `predict`, `insight`/`marginaleffects`) for
  downstream
  [`marginaleffects::avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html).

### Standard S3 & Ecosystem Contract (`marginaleffects` / `insight` / `posterior`)

- `coef.cppo(object, ...)` /
  `coef.bcppo(object, summary = c("mean", "median"), ...)`: returns the
  named unconstrained parameter vector $`\theta \in \mathbb{R}^P`$.
  Operating on unconstrained $`\theta`$ structurally guarantees that
  finite-difference Jacobians, simulation draws, and HMC posterior draws
  can never produce crossing CDFs.
- `set_coef.cppo(object, coefs, ...)` /
  `set_coef.bcppo(object, coefs, ...)`: updates `object$coefficients`
  without refitting; registered cleanly for `marginaleffects` while
  keeping `marginaleffects`, `insight`, `posterior`, `loo`, and `stanli`
  strictly in `Suggests`.
- `vcov.cppo(object, type = NULL, cluster = NULL, cadjust = NULL, fix = TRUE, ...)`
  / `vcov.bcppo(object, ...)`:
  - For `bcppo`, [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns
    the posterior sample covariance matrix of $`\theta`$,
    [`confint()`](https://rdrr.io/r/stats/confint.html) returns
    posterior quantile credible intervals,
    [`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md)
    reports MCMC convergence diagnostics (divergences, max treedepth,
    E-BFMI, split-$`\hat{R}`$, bulk/tail ESS),
    [`bcppo_log_lik()`](https://scjohannes.github.io/cppo/reference/bcppo_log_lik.md)
    evaluates the $`S \times n`$ pointwise log-likelihood matrix for
    [`loo::loo()`](https://mc-stan.org/loo/reference/loo.html), and
    `posterior::as_draws_*()` extracts draws natively.
    [`marginaleffects::avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
    / `avg_predictions()` propagate the full posterior draw matrix
    directly to return posterior summaries and credible intervals.
  - Default `type`: `"unconditional"` (Wood 2016) when any smoothing
    parameter is estimated by REML and `cluster` is `NULL`; `"model"`
    when all smoothing parameters are fixed / strict PO and `cluster` is
    `NULL`; `"HC0"` (with `cadjust = TRUE`) when `cluster` is supplied
    and `type` is `NULL`.
  - Supported types: `"unconditional"`, `"model"`, `"HC0"`, `"HC1"`,
    `"cluster"`.
  - **Penalized sandwich score adjustment** (following
    `mostr::robcov_orm`): at a penalized optimum, observation scores sum
    to $`S_{\text{total}}(\lambda)\hat{\theta} \neq 0`$. Each
    represented sandwich unit (positive-weight row or represented
    cluster) subtracts the exact analytic share
    $`S_{\text{total}}(\lambda)\hat{\theta} / G`$ before Gram assembly
    (`crossprod(U %*% V_b) * adj`), avoiding up to 2x SE inflation
    without hiding unconverged fits via empirical demeaning. Zero-weight
    rows/clusters are excluded before counting `n_rep` and `G`.
  - **Multi-way clustering**: `cluster` accepts a vector, one-sided
    formula (`~ id` or multi-way `~ site + physician`), or
    list/data.frame of vectors aligned to the fitted
    [`model.frame()`](https://rdrr.io/r/stats/model.frame.html).
    Multi-way clustering uses Cameron-Gelbach-Miller (2011)
    inclusion-exclusion over all $`2^K - 1`$ non-empty subsets with
    optional PSD eigenvalue floor (`fix = TRUE`).
- `predict.cppo(object, newdata = NULL, type = c("cdf", "survival", "mean", "quantile", "prob", "lp"), cutoff = object$cutoff, probs = 0.5, re_form = NULL, ...)`:
  - Returns a plain numeric vector of length `nrow(newdata)` for scalar
    targets (`cdf`, `survival`, `mean`, `quantile`, `lp`), or a named
    matrix for vector `cutoff` or multi-`probs` `quantile`.
  - Under `window = c(L, U)`: `cdf`/`survival` outside `[L, U]` return
    `NA` with a warning; `mean` errors explicitly because tails outside
    `[L, U]` are censored and unidentified; `quantile` returns `NA` with
    a warning when requested probabilities fall outside
    $`[F(L), F(U)]`$.
  - With Gaussian random intercepts: `re_form = NULL` includes estimated
    $`\hat{u}_g`$ for known levels and `0` for unseen levels;
    `re_form = NA` zeros all random effects (population-level
    conditional on $`u = 0`$).
- Standard generics: `print`, `summary`, `print.summary.cppo`, `logLik`,
  `nobs`, `df.residual`, `formula`, `terms`, `model.frame`, `fitted`.
- Delayed S3 registrations (`.onLoad` / R \>= 3.6 `NAMESPACE`
  registration) for
  [`insight::find_formula`](https://easystats.github.io/insight/reference/find_formula.html),
  [`insight::find_predictors`](https://easystats.github.io/insight/reference/find_predictors.html),
  [`insight::find_response`](https://easystats.github.io/insight/reference/find_response.html),
  [`insight::get_data`](https://easystats.github.io/insight/reference/get_data.html),
  [`insight::get_parameters`](https://easystats.github.io/insight/reference/get_parameters.html),
  [`insight::get_varcov`](https://easystats.github.io/insight/reference/get_varcov.html),
  [`insight::model_info`](https://easystats.github.io/insight/reference/model_info.html),
  and `marginaleffects` helpers.

------------------------------------------------------------------------

## 2. Model

### Reverse-Coded PO Sign Convention & Monotone Link

The continuous partial proportional odds model follows the
[`rms::orm`](https://rdrr.io/pkg/rms/man/orm.html) reverse-coded
proportional odds convention, parameterizing the conditional exceedance
(survival) probability as:
``` math
S(y \mid x, z) = P(Y \ge y \mid x, z) = \operatorname{expit}\!\big(H(y \mid x, z)\big), \qquad H(y \mid x, z) = x_{\text{lp}}^\top \beta - \sum_{j=1}^J w_j(z)\, \tilde{I}_j(y),
```
with positive spline weights
$`w_j(z) = \exp\!\left(\eta_j + \sum_{k=1}^{K_{\text{npo}}} Z_{ik}\, d_{k,j}\right) > 0`$.
Equivalently, the conditional cumulative distribution function (CDF) is:
``` math
F(y \mid x, z) = P(Y \le y \mid x, z) = 1 - S(y \mid x, z) = \operatorname{expit}\!\big(-H(y \mid x, z)\big).
```
(Internally, `src/cppo_solver.cpp` and `R/oracle.R` evaluate the negated
CDF linear predictor
$`h(y \mid x, z) = -H(y \mid x, z) = -x_{\text{lp}}^\top \beta + \sum_{j=1}^J w_j(z)\,\tilde{I}_j(y)`$
so that $`F(y) = \operatorname{expit}(h(y))`$ and
$`h'(y) = -H'(y) > 0`$.)

Here: - Positive linear predictor coefficients $`\beta_k > 0`$ (and
positive 1D smooths / random intercepts) shift the distribution of
$`Y`$**upward** (higher outcomes more likely), matching
[`rms::orm`](https://rdrr.io/pkg/rms/man/orm.html). -
$`I_1(y), \dots, I_J(y) \in [0, 1]`$ are exact monotone cubic I-splines
(Ramsay 1988, order $`k = 4`$) with derivative
$`d I_j(y) / dy = M_j(y) \ge 0`$ (quadratic M-splines, order 3) on
$`[L_{\text{knot}}, U_{\text{knot}}]`$, satisfying $`I_j(y) = 0`$ for
$`y \le L_{\text{knot}}`$ and $`I_j(y) = 1`$ for
$`y \ge U_{\text{knot}}`$. - $`\tilde{I}_j(y) = I_j(y) - I_j(y_0)`$ is
anchored at $`y_0`$ (default: `cutoff` when supplied inside the knot
range, else interior reference point) so the intercept $`\beta_0`$
directly represents the exceedance log-odds
$`\operatorname{logit}\,P(Y \ge y_0 \mid x_- = 0)`$ at $`y_0`$, and
`predict(fit, type = "lp")` equals
$`H(y_0 \mid x, z) = \operatorname{logit}\,P(Y \ge y_0 \mid x, z)`$. -
$`H(y \mid x, z)`$ is strictly **decreasing** on
$`(L_{\text{knot}}, U_{\text{knot}})`$ with derivative
$`H'(y \mid x, z) = -\sum_{j=1}^J w_j(z)\, M_j(y) < 0`$ and positive
slope magnitude $`-H'(y \mid x, z) = \sum_{j=1}^J w_j(z)\, M_j(y) > 0`$.

### Smooth covariate terms

Bare `s(var, k = ..., sp = NULL)` calls are parsed directly from formula
ASTs **without exporting `s()`**, avoiding masking
[`mgcv::s()`](https://rdrr.io/pkg/mgcv/man/s.html) or `brms::s()`. Raw
covariate columns are preserved in
[`model.frame()`](https://rdrr.io/r/stats/model.frame.html) for
[`insight::get_data()`](https://easystats.github.io/insight/reference/get_data.html)
and `marginaleffects`.

1.  **1D Additive Smooths in Main `formula`**
    (e.g. `y ~ trt + s(x0, k = 8)`):
    - Sum-to-zero constrained cubic B-spline basis of $`K_s = k - 1`$
      columns orthogonal to the intercept, stored with knots and
      constraint projection for exact zero-refit `predict(newdata)`.
    - Appended to $`X_{\text{lp}}`$ with a normalized integrated squared
      second derivative penalty matrix $`S_x`$ of size
      $`K_s \times K_s`$ (rank $`r_x`$) acting on its contiguous slice
      of $`\beta_{\text{lp}}`$ with smoothing parameter $`\lambda_s`$.
2.  **Parametric Non-PO Terms in `non_po`**
    (e.g. `non_po = ~ trt + stage`):
    - Continuous columns of $`Z`$ are centered and scaled (stored for
      `predict(newdata)`) so fixed smoothing parameters
      (e.g. `non_po_sp = 2.0`) are scale-invariant.
    - Each non-PO term with $`n_{\text{cols}}`$ columns maps to a
      contiguous $`n_{\text{cols}} J`$ slice of $`d`$ penalized by
      $`I_{n_{\text{cols}}} \otimes S_y`$, where $`S_y`$ is the
      trace-normalized ($`n^{-1}\text{tr}(S_y) = 1`$,
      i.e. $`\text{tr}(S_y) = J`$) full-rank ridge + 1st-difference
      penalty
      $`S_{\text{raw}} = I_J + \text{penalty\_ratio} \cdot D_1^\top D_1`$.
3.  **2D Tensor-Product Non-PO Smooths in `non_po`**
    (e.g. `non_po = ~ s(x0, k = 6)`):
    - The sum-to-zero 1D smooth basis for `x0` contributes $`K`$ columns
      to $`Z`$ (with covariate roughness penalty $`S_x`$ of size
      $`K \times K`$).
    - The corresponding contiguous $`K \cdot J`$ slice of $`d`$
      (`d[k * J + j]`, $`k = 0 \dots K-1`$, $`j = 0 \dots J-1`$) is
      governed by **two anisotropic Kronecker penalties acting on the
      exact same contiguous slice**:
      - Outcome-direction penalty: $`S^{(y)} = I_K \otimes S_y`$ with
        smoothing parameter $`\lambda_y = e^{\rho_y}`$, and
      - Covariate-direction penalty: $`S^{(x)} = S_x \otimes I_J`$ with
        smoothing parameter $`\lambda_x = e^{\rho_x}`$.
    - Combined block penalty:
      $`S_B(\rho_y, \rho_x) = e^{\rho_y} (I_K \otimes S_y) + e^{\rho_x} (S_x \otimes I_J)`$
      (simultaneously diagonalized in
      [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
      for non-centered HMC sampling).
4.  **Gaussian Random Intercepts in Main `formula`**
    (e.g. `y ~ trt + (1 | site)` or `y ~ trt + re(site)`):
    - Supported in both
      [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
      (via Laplace-REML equivalence; Wood 2011; `mgcv::s(g, bs = "re")`)
      and
      [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
      (joint non-centered HMC sampling of $`u_g`$ and
      $`\tau_{\text{re}}`$).
    - Supports both `lme4`-style `(1 | g)` (expanding nested `(1 | a/b)`
      to `(1 | a) + (1 | a:b)`, rejecting random slopes `(x | g)`) and
      `re(g, sp = NULL)` parsed from the formula AST without exporting
      `re()`.
    - Each grouping factor $`g`$ with $`G \ge 2`$ levels appends its
      $`n \times G`$ one-hot indicator matrix $`Z_{\text{re}}`$ into
      $`X_{\text{lp}}`$ with penalty $`S_{\text{re}} = I_G`$ (rank
      $`G`$, $`\log|I_G|_+ = 0`$) and smoothing parameter
      $`\lambda_{\text{re}} = e^{\rho_{\text{re}}} = \sigma_g^{-2}`$.
    - The intercept KKT condition combined with the ridge penalty
      automatically implies $`\sum_{g=1}^G \hat{u}_g = 0`$; the
      estimated random-effect SD is
      $`\hat{\sigma}_g = \hat{\lambda}_{\text{re}}^{-1/2}`$. Dense
      Newton/eigen is intended for moderate cluster counts
      ($`P \lesssim 250`$); sparse RE / AGQ for large $`G`$ is tracked
      in `ROADMAP.md`.

------------------------------------------------------------------------

## 3. Parameters, penalties and observations (0-based, as in C++)

### Parameter Vector Layout

`theta` has total length $`P = P_{\text{lp}} + J + K_{\text{npo}} J`$:

| Slice (0-based C++) | Length | Symbol | Meaning |
|----|----|----|----|
| `[0, P_lp)` | `P_lp` | $`\beta_{\text{lp}}`$ | Intercept (`col 0`), parametric covariates, 1D `s()` smooth bases, and Gaussian random-intercept `Z_re` columns |
| `[P_lp, P_lp + J)` | `J` | $`\eta`$ | Baseline monotone I-spline log-slopes |
| `[P_lp + J, P)` | `K_npo * J` | $`d`$ | Non-PO log-slope deviations, row-major `d[k * J + j]` for $`k \in [0, K_{\text{npo}})`$, $`j \in [0, J)`$ |

### Penalty List & Connected-Block Log-Pseudo-Determinant

Penalties are passed to C++ as parallel structures of length $`M`$: -
`S_list[[m]]`: dense symmetric PSD matrix of size
`S_dims[m] x S_dims[m]` - `S_starts[m]`: 0-based start index in
`theta` - `S_dims[m]`: slice dimension $`d_m`$ - `S_ranks[m]`: nominal
rank of $`S_m`$ - `sp_init[m]`, `sp_is_fixed[m]`: initial $`\lambda_m`$
and logical indicator whether $`\lambda_m`$ is fixed vs. estimated by
Laplace-REML.

Each penalty contributes
$`\frac{1}{2} \lambda_m \theta_{[s_m : s_m + d_m)}^\top S_m \theta_{[s_m : s_m + d_m)}`$
to the penalized negative log-likelihood.

Because 2D tensor-product `non_po = ~ s(x0)` places two anisotropic
penalties ($`I_K \otimes S_y`$ and $`S_x \otimes I_J`$) on the **same**
contiguous slice, the Laplace-REML penalty determinant
$`\log |S_{\text{total}}(\rho)|_+`$ is computed via **connected
overlapping blocks**: - Partition penalty indices
$`\{0, \dots, M - 1\}`$ into connected components (blocks $`B`$) whose
index intervals $`[s_m, s_m + d_m)`$ overlap. - **Singleton block**
($`|B| = 1`$, penalty $`m`$):
``` math
\log |S_B(\rho)|_+ = r_m \rho_m + \log |S_m|_+,
```
where $`\log |S_m|_+`$ is constant in $`\rho`$. - **Overlapping
multi-penalty block** ($`|B| \ge 2`$, e.g. 2D tensor-product
$`S_B(\rho) = \sum_{m \in B} e^{\rho_m} S_m`$): Form the dense block sum
$`S_B(\rho)`$ on the union span of $`B`$, compute its symmetric
eigenvalues $`\{\mu_i\}`$, and evaluate
``` math
\log |S_B(\rho)|_+ = \sum_{\mu_i > \epsilon_{\text{tol}}} \log \mu_i,
```
ensuring exact REML likelihoods and derivatives for anisotropic
tensor-product smooths.

### Observation Encoding & Window Clamping

Each observation $`i \in \{0, \dots, n-1\}`$ has `obs_type[i]`,
non-negative `weights[i]`, and basis rows `It_a[i, ]`, `M_a[i, ]`,
`It_b[i, ]` (each $`n \times J`$):

| `obs_type` | Meaning | Log-Likelihood $`\ell_i`$ |
|----|----|----|
| `0` | Exact $`Y_i = a_i`$ | $`\log S(a_i) + \log\big(1 - S(a_i)\big) + \log\big(-H'(a_i)\big)`$ |
| `1` | Left-censored $`Y_i \le b_i`$ | $`\log F(b_i) = \log\big(1 - S(b_i)\big)`$ |
| `2` | Right-censored $`Y_i \ge a_i`$ | $`\log S(a_i)`$ |
| `3` | Interval-censored $`Y_i \in [a_i, b_i]`$ | $`\log\big(S(a_i) - S(b_i)\big) = \log\big(F(b_i) - F(a_i)\big)`$ via sign-stable `log1p(-exp(...))` |
| `4` | Uninformative $`(-\infty, +\infty)`$ | $`0`$ |

When `window = c(L, U)` is supplied, boundary knots are placed at `L`
and `U` and every observation interval $`[a_i, b_i]`$ is tail-clamped
prior to fitting: - If $`b_i \le L \implies (-\infty, L]`$
(`obs_type = 1`). - If $`a_i \ge U \implies [U, +\infty)`$
(`obs_type = 2`). - Otherwise clamp $`a'_i = -\infty`$ if $`a_i < L`$
else $`a_i`$, and $`b'_i = +\infty`$ if $`b_i > U`$ else $`b_i`$: -
$`(-\infty, +\infty) \implies`$`4` (uninformative) -
$`(-\infty, b'_i] \implies`$`1` (left) - $`[a'_i, +\infty) \implies`$`2`
(right) - $`a'_i = b'_i \implies`$`0` (exact) -
$`a'_i < b'_i \implies`$`3` (interval)

------------------------------------------------------------------------

## 4. Estimation Engines

### Frequentist Solver (`cppo()`, C++20 via `cpp11`)

#### Registered Entrypoints (`[[cpp11::register]]`)

1.  `cppo_eval_cpp(theta, X_lp, Z, It_a, M_a, It_b, obs_type, weights, S_list, S_starts, S_dims, lambdas)`
    Returns `list(nll, loglik, grad, hess, score_mat)` for direct
    machine-precision parity checks against `R/oracle.R`.
2.  `cppo_fit_cpp(theta_init, X_lp, Z, It_a, M_a, It_b, obs_type, weights, S_list, S_starts, S_dims, S_ranks, sp_init, sp_is_fixed, sp_min, sp_max, max_iter, tol, max_reml_iter, reml_tol, n_threads)`
    Returns
    `list(theta, loglik, nll_pen, grad_norm, hess_pen, vcov_model, vcov_uncond, score_mat, lambdas, edf, edf_per_term, reml, converged, iter, reml_iter)`.

#### Numerical design

- **Exact Analytic Derivatives**: Exact gradient and Hessian for all 5
  `obs_type`s, including second derivatives of
  $`\log\big(-H'(a_i)\big)`$ and numerically stable interval-censored
  second derivatives.
- **Curved Separation Valley Retraction**: Uses exact linear-spacing
  retraction $`u_j + \log(1 + \alpha \delta_j)`$ when
  $`\alpha \delta_j > -0.5`$ on $`\eta`$ with Armijo step-halving and
  flat-step guard.
- **Scale-Invariant Spectral Floor**: Symmetric eigendecomposition with
  correlation-matrix eigenvalue floor `kCorrEvFloor = 1e-12` (continuous
  trigger) for $`\log|H_{\text{pen}}|`$ and $`H_{\text{pen}}^{-1}`$;
  never relies on raw Cholesky pivots `> 0.0`.
- **Laplace-REML & Wood (2016) Unconditional Covariance**:
  ``` math
  V_{\text{REML}}(\rho) = \text{nll}_{\text{pen}}(\hat{\theta}(\rho), \rho) + \tfrac{1}{2} \log |H_{\text{pen}}(\hat{\theta}(\rho), \rho)| - \tfrac{1}{2} \log |S_{\text{total}}(\rho)|_+,
  ```
  with outer optimization over free
  $`\rho_m \in [\log(\text{sp\_min}), \log(\text{sp\_max})]`$ and
  Wood (2016) unconditional covariance combining
  $`V_{\text{model}} = H_{\text{pen}}^{-1}`$, implicit mean-shift term
  $`J_\theta V_\rho J_\theta^\top`$, and matrix-square-root derivative
  term $`\partial R / \partial \rho`$ so $`V_{\text{uncond}}`$ stays
  strictly positive-definite even when $`\hat{d} = 0`$.
- **Strict `cpp11` Rules**: Zero single-element braced scalar
  constructors (`cpp11::as_sexp(...)` only), all `cpp11::writable::*`
  objects GC-rooted into the return list while in scope, default
  `n_threads = 1L`, zero warnings under `-Wall -pedantic`.

### Bayesian Sampler (`bcppo()`, Stan HMC/NUTS via `stanli`)

- Compiles and caches `inst/stan/bcppo.stan` in-process via `stanli`,
  evaluating the exact same 5-type likelihood and unconstrained
  $`\theta = (\beta_{\text{lp}}, \eta, d)`$ model as
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).
- **Sampling geometry**: zero-branching observation block partitioning
  (exact, left, right, interval with `log1m_exp(-delta)`), BLAS `gemv`
  fast paths for strict PO and low-cardinality unique-$`Z`$ patterns
  ($`U \le 32`$), centered scaled thin QR (`Q*`, `R*`) for parametric
  covariates, unit-Jacobian centered baseline $`\eta_c`$, spectral
  whitening for 1D smooths and parametric `non_po` blocks, simultaneous
  diagonalization with `hypot` scales for 2D tensor `non_po` blocks,
  non-centered random intercepts, and capped
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
  warm-start initialization (`init = "cppo"`).
- **Vectorized back-transformation**: draws on the whitened/QR Stan
  coordinates are transformed back in R (`R/bcppo-priors.R`) onto the
  exact original $`\theta`$ vector layout shared with
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).

------------------------------------------------------------------------

## 5. Files

| File | Responsibility |
|----|----|
| `R/cppo-package.R` | Package documentation, `@useDynLib`, minimal namespace imports |
| `R/basis.R` | Ramsay (1988) cubic I-/M-splines, knot placement, 1D sum-to-zero smooth bases |
| `R/censoring.R` | [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) S3 class, `Surv`/`Ocens` parsing, window tail-censoring |
| `R/penalty.R` | Scale-invariant non-PO ridge+diff penalties and 2D Kronecker tensor penalties |
| `R/oracle.R` | Internal plain-R reference oracle for exact numerical parity testing |
| `R/formula.R` | [`cppo_control()`](https://scjohannes.github.io/cppo/reference/cppo_control.md), formula AST parser (`s()` / `(1 | g)` / `re()` in main & `non_po`), design builders |
| `R/cppo.R` | Main [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fitting verb and `"cppo"` S3 constructor |
| `R/methods.R` | S3 methods for `"cppo"` (`coef`, `set_coef`, `vcov`, `predict`, `cppo_ranef`, etc.) & `insight`/`marginaleffects` hooks |
| `R/bcppo.R` | Main [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) fitting verb, [`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md), [`bcppo_log_lik()`](https://scjohannes.github.io/cppo/reference/bcppo_log_lik.md), `"bcppo"` S3 constructor |
| `R/bcppo-priors.R` | [`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md), spectral whitening, thin QR, warm-start inits, vectorized draw back-transformation |
| `R/bcppo-stan.R` | `stanli` availability checks, in-process MIR caching, Stan data assembly & sampling wrapper |
| `R/bcppo-methods.R` | S3 methods for `"bcppo"` (`coef`, `set_coef`, `vcov`, `confint`, `predict`, `cppo_ranef`, `posterior`, `insight`/`marginaleffects` hooks) |
| `R/ice.R` | [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md) for LTFU and dependent-AE intercurrent events |
| `R/data.R` | Documentation of the `diabetes_trial` example data |
| `inst/stan/bcppo.stan` | Unified Stan program for Bayesian CPPO HMC/NUTS sampling |
| `src/cppo_solver.cpp` | C++20 analytic NLL/grad/Hessian, Newton solver, Laplace-REML, Wood covariance |
| `src/cpp11.cpp`, `R/cpp11.R` | `cpp11` C++ registration glue |

### Documentation sources

| File | Purpose |
|----|----|
| `vignettes/_common.R` | Setup sourced by every vignette: chunk options, plot theme, `widget()` |
| `vignettes/widgets/*.html` | Interactive illustrations, inserted by `widget()` |
| `vignettes/simulation-results.rds` | Summary tables shown in `simulation-study.Rmd`, written by `data-raw/simulation-study.R` |
| `data-raw/diabetes_trial.R` | Generates the example data |
| `data-raw/readme-figure.R` | Generates the figure in `README.md` |

------------------------------------------------------------------------

## 6. Known gaps

- [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  recognizes only clear mismatches between `type` and the two models. It
  compares the event variable and the patients in the outcome model, and
  needs the event variable in the data of both.
- `vcov.two_part_responder(type = "HC0")` without `cluster` leaves the
  covariance between the two models at zero.
- `avg_comparisons(fit, vcov = "unconditional")` fails, because
  `marginaleffects` uses that word for something else. The branches for
  it in `get_varcov.*` are not reached.
- About 4% of fits with `non_po` and an estimated smoothing parameter do
  not converge with `df = 8`. Effective degrees of freedom and standard
  errors of such fits are unreliable. A smaller `df` nearly always
  converges.
- `cppo_glm_hc_vcov()` (type `"HC0"` or `"HC1"` without `cluster`) is
  correct for binomial event models only. It does not remove the
  dispersion of quasibinomial or Gaussian models.
- `get_varcov.cppo(vcov = "vcovCL")` without a cluster variable returns
  unclustered `"HC0"`.
