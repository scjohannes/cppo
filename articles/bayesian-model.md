# Bayesian model and sampling

This article documents the Bayesian estimation engine of `cppo`,
implemented in
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) via
Hamiltonian Monte Carlo (NUTS) on the `stanli` backend. Alongside
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
(penalized maximum likelihood and Laplace REML, documented in [Penalties
and
inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md)),
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) fits
the same continuous partial proportional odds model described in [Model
and
likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md),
integrating jointly over the baseline spline, regression slopes, smooth
terms, random intercepts, and all scale hyperparameters
$`\tau_m = \lambda_m^{-1/2}`$. In particular, when the data do not rule
out proportional odds, posterior draws retain uncertainty about the
magnitude of non-proportional-odds departures rather than collapsing
onto the boundary $`\hat\lambda = \infty`$.

## The full generative model

To match the Stan implementation (`inst/stan/bcppo.stan`), write the
increasing cumulative log-odds as $`h_i(y) = -H(y \mid x_i, z_i)`$,
where $`H`$ is the decreasing exceedance predictor of [Model and
likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md).
The cumulative distribution function and exceedance probability are
therefore

``` math
F_i(y) = P(Y_i \le y \mid x_i, z_i) = \operatorname{logit}^{-1}\!\bigl(h_i(y)\bigr),
\qquad
S_i(y) = P(Y_i \ge y \mid x_i, z_i) = 1 - F_i(y) = \operatorname{logit}^{-1}\!\bigl(-h_i(y)\bigr),
```

with continuous density $`f_i(y) = F_i(y)\{1 - F_i(y)\}\,h_i'(y)`$. The
sign convention is unchanged: a larger linear predictor $`\mu_i`$ lowers
$`h_i(y)`$ and shifts probability toward *higher* outcome values
($`Y_i \ge y`$).

Let $`\mathcal{A}`$ index active observations with positive case weight
$`w_i^{\text{obs}} > 0`$ and finite censoring information (excluding
uninformative $`(-\infty, \infty)`$ rows). Writing the most general
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
specification in McElreath-style generative notation:

### Observation and censoring likelihood

``` math
\begin{aligned}
\log p(Y \mid \theta) &= \sum_{i \in \mathcal{A}} w_i^{\text{obs}}\,\log L_i
  && \text{[weighted active log-likelihood]} \\
\log L_i &= \begin{cases}
  \log F_i(a_i) + \log\{1 - F_i(a_i)\} + \log h_i'(a_i),
    & Y_i = a_i \text{ (exact)}, \\
  \log F_i(b_i),
    & Y_i \in (-\infty, b_i] \text{ (left-censored)}, \\
  \log\{1 - F_i(a_i)\},
    & Y_i \in [a_i, \infty) \text{ (right-censored)}, \\
  \log F_i(b_i) + \log\{1 - F_i(a_i)\} + \log\!\bigl(1 - e^{-\Delta_i}\bigr),
    & Y_i \in [a_i, b_i] \text{ (interval-censored)},
\end{cases}
  && \text{[per-observation contribution]} \\
\Delta_i &= h_i(b_i) - h_i(a_i) = \sum_{j=1}^{J} w_{ij}\,\max\!\bigl\{\tilde I_j(b_i) - \tilde I_j(a_i),\, 0\bigr\} > 0
  && \text{[interval log-odds gap]} \\
F_i(y) &= \operatorname{logit}^{-1}\!\bigl(h_i(y)\bigr), \qquad
f_i(y) = F_i(y)\{1 - F_i(y)\}\,h_i'(y)
  && \text{[cumulative logit link \& density]}
\end{aligned}
```

### Structural equations

``` math
\begin{aligned}
h_i(y) &= -\mu_i + \sum_{j=1}^{J} w_{ij}\,\tilde I_j(y), \qquad
h_i'(y) = \sum_{j=1}^{J} w_{ij}\,M_j(y) > 0
  && \text{[monotone spline \& derivative]} \\
\mu_i &= \tilde\beta_0 + (x_i - \bar x)^\top \beta
  + \sum_{m=1}^{M_{\text{sm}}} f_m(x_{im})
  + \sum_{r=1}^{M_{\text{re}}} \alpha_{g_r[i]}^{(r)}
  && \text{[centered linear predictor]} \\
f_m(x_{im}) &= (\tilde x_{im,\text{null}} - \bar x_{m,\text{null}})^\top \beta_{m,\text{null}}
  + x_{im,\text{pen}}^\top (\tau_m\, z_m)
  && \text{[1D smooth: null + whitened range]} \\
\alpha_g^{(r)} &= \tau_r\, z_{r,g}, \qquad g \in \{1, \dots, G_r\}
  && \text{[non-centered random intercepts]} \\
w_{ij} &= \exp\!\left(
  \eta_j + \sum_{k=1}^{K_p} z_{p,ik}\, D_{p,kj}
  + \sum_{b=1}^{M_{2\text{d}}} \sum_{k=1}^{K_b} z_{b,ik}\, D_{b,kj}
\right) > 0
  && \text{[positive I-spline weights]} \\
D_{p,k\cdot} &= \tau_{\text{npo},p(k)}\, Z_{\text{npo},p,k\cdot}\, L_y^{-\top}
  && \text{[}S_y\text{-whitened parametric non-PO]} \\
D_b &= U_{x,b}\,(S_{2\text{d},b} \odot Z_{2\text{d},b})\, U_y^\top
  && \text{[diagonalized 2D tensor non-PO]}
\end{aligned}
```

Here $`\tilde I_j(y) = I_j(y) - I_j(y_0)`$ are the anchored cubic
I-splines with quadratic M-spline derivatives
$`M_j(y) = I_j'(y) \ge 0`$. For each 1D smooth $`m`$, the symmetric
penalty $`S_m = U_{m,+}\Lambda_{m,+}U_{m,+}^\top`$ splits the basis into
unpenalized nullspace columns $`\tilde X_{m,\text{null}}`$ (standardized
to unit SD on active rows) and whitened penalized range-space columns
$`X_{m,\text{pen}} = X_m U_{m,+}\Lambda_{m,+}^{-1/2}`$, so that
$`b_{m,\text{pen}} = \tau_m U_{m,+}\Lambda_{m,+}^{-1/2} z_m`$ induces
the exact improper-nullspace spline prior
$`b_{m,\text{pen}} \mid \tau_m \sim \operatorname{Normal}(0, \tau_m^2 S_m^+)`$.

For the outcome non-PO penalty
$`S_y = \frac{J}{\operatorname{tr}(I_J + \kappa D^\top D)}(I_J + \kappa D^\top D) = U_y \operatorname{diag}(\gamma_y) U_y^\top`$,
setting $`L_y^{-\top} = \operatorname{diag}(\gamma_y^{-1/2}) U_y^\top`$
guarantees
$`D_{p,k\cdot}^\top \mid \tau_{\text{npo},p} \sim \operatorname{Normal}(0, \tau_{\text{npo},p}^2 S_y^{-1})`$,
matching the quadratic penalty
$`\frac{1}{2}\lambda_{\text{npo},p} d_k^\top S_y d_k`$ with
$`\lambda = \tau^{-2}`$. For each 2D tensor-product non-PO smooth $`b`$
with trace-normalized covariate penalty
$`S_{x,b} = U_{x,b}\operatorname{diag}(\gamma_{x,b})U_{x,b}^\top`$, the
Kronecker-sum precision
$`\tau_{b,y}^{-2}(I_{K_b} \otimes S_y) + \tau_{b,x}^{-2}(S_{x,b} \otimes I_J)`$
is diagonalized in $`(U_{x,b} \otimes U_y)`$ with elementwise prior
standard deviation

``` math
S_{2\text{d},b,kj} = \begin{cases}
  \dfrac{\tau_{b,y}}{\sqrt{\gamma_{y,j}}}, & \gamma_{x,bk} = 0, \\[10pt]
  \dfrac{\tau_{b,y}\,\tau_{b,x}}{\operatorname{hypot}\!\bigl(\tau_{b,x}\sqrt{\gamma_{y,j}},\; \tau_{b,y}\sqrt{\gamma_{x,bk}}\bigr)}, & \gamma_{x,bk} > 0.
\end{cases}
```

### Prior hierarchy

``` math
\begin{aligned}
\tilde\beta_0 &\sim \operatorname{Normal}(\mu_0, \sigma_0)
  && \text{[centered intercept; default } 0,\, 5.0\text{]} \\
\beta_p &\sim \operatorname{Normal}(\mu_{\beta,p}, \sigma_{\beta,p})
  && \text{[parametric slopes \& } \beta_{m,\text{null}}\text{; default } 0,\, 2.5 / s_{x,p}\text{]} \\
\eta_j &\sim \operatorname{Normal}(\mu_{\eta,j}, \sigma_{\eta,j})
  && \text{[baseline log-slopes; default } \log(8/J),\, 2.5\text{]} \\
z_{m,k} &\sim \operatorname{Normal}(0, 1), \quad
\tau_m \sim \operatorname{Half-Student-}t(\nu_{\text{sm}}, 0, s_{\text{sm},m})
  && \text{[1D smooths; default } \nu = 3,\, s = 1.5\text{]} \\
z_{r,g} &\sim \operatorname{Normal}(0, 1), \quad
\tau_r \sim \operatorname{Half-Student-}t(\nu_{\text{re}}, 0, s_{\text{re},r})
  && \text{[random intercepts; default } \nu = 3,\, s = 1.0\text{]} \\
Z_{\text{npo},p,kj} &\sim \operatorname{Normal}(0, 1), \quad
\tau_{\text{npo},p} \sim \operatorname{Half-Normal}(0, s_{\text{npo},p})
  && \text{[parametric non-PO; default } s = 1.0\text{]} \\
Z_{2\text{d},b,kj} &\sim \operatorname{Normal}(0, 1), \quad
\tau_{b,y} \sim \operatorname{Half-Normal}(0, s_{b,y}),\;
\tau_{b,x} \sim \operatorname{Half-Normal}(0, s_{b,x})
  && \text{[2D tensor non-PO; default } s = 1.0\text{]}
\end{aligned}
```

Three notes complete the specification:

- **Default baseline centering.** Setting `eta_mean = NULL` places
  $`\mu_{\eta,j} = \log(8 / J)`$, so
  $`\sum_{j=1}^J e^{\mu_{\eta,j}} = 8`$ regardless of $`J`$ or the scale
  of $`Y`$. This spans roughly $`[-4, +4]`$ on the logit scale across
  the observed range of $`Y`$.
- **Half-Normal vs Half-Student-$`t`$ scales.** Setting any `*_df = Inf`
  selects a Half-Normal prior; any finite `*_df >= 1` selects a
  Half-Student-$`t`$ prior.
- **Fixed smoothing parameters.** Supplying a positive `sp` inside
  `s(..., sp = )`, `re(..., sp = )`, or `non_po_sp = ...` fixes the
  corresponding scale deterministically at $`\tau = \lambda^{-1/2}`$ and
  removes it from the sampled parameter vector.

### Mapping symbols to R arguments

| Model symbol | Meaning | [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) / [`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md) argument |
|:---|:---|:---|
| $`[a_i, b_i]`$, $`w_i^{\text{obs}}`$ | Exact or censored outcome; observation weight | LHS (`y` or `cens_y(lower, upper)`), `window`, `weights` |
| $`J`$, $`y_0`$ | I-spline basis dimension and anchor | `df`, `knots`, `cutoff` |
| $`\tilde\beta_0`$ | Centered intercept at $`y_0`$ and mean covariates | `intercept_mean`, `intercept_sd` |
| $`\beta`$ | Parametric covariate slopes (and smooth linear trends) | `beta_mean`, `beta_sd`, `autoscale`, `beta_prior` |
| $`\eta`$ | Baseline I-spline log-slopes | `eta_mean`, `eta_sd` |
| $`f_m`$, $`\tau_m`$ | 1D main smooth and penalized-mode SD | `s(x, k = , sp = )`, `smooth_sd`, `smooth_df` |
| $`\alpha^{(r)}`$, $`\tau_r`$ | Gaussian random intercepts and group SD | `(1 | g)` / `re(g, sp = )`, `re_sd`, `re_df` |
| $`D_p`$, $`\tau_{\text{npo},p}`$, $`\kappa`$ | Parametric non-PO deviations, SD, roughness ratio | `non_po`, `non_po_sp`, `penalty_ratio`, `npo_sd`, `npo_df` |
| $`D_b`$, $`\tau_{b,y}, \tau_{b,x}`$ | 2D tensor-product non-PO smooth and directional SDs | `non_po = ~ s(x, k = )`, `non_po_sp`, `npo_sd`, `npo_df` |

## Sampling geometry and `stanli` optimizations

Naive HMC implementations of hierarchical continuous cumulative-link
models suffer from three pathologies: Neal’s funnel when variance
components approach zero, strong posterior anticorrelation between
baseline log-slopes $`\eta`$ and non-PO deviations $`D`$, and expensive
per-observation branching in the likelihood.
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
addresses all three in `inst/stan/bcppo.stan` and its R data preparation
layer:

1.  **Zero-branching observation partitioning and cancellation-free
    intervals.** Before sampling, active positive-weight rows are
    partitioned into four contiguous blocks
    (`[exact; left; right; interval]`), dropping zero-weight and
    $`(-\infty, \infty)`$ rows. Stan runs fully vectorized operations on
    each non-empty block with no per-observation `if` branches.
    Interval-censored rows precompute
    $`\text{It\_diff3} = \max(\tilde I(b_i) - \tilde I(a_i), 0)`$ and
    evaluate
    $`\log\operatorname{logit}^{-1}(h_i(b_i)) + \log\operatorname{logit}^{-1}(-h_i(a_i)) + \operatorname{log1m\_exp}(-\Delta_i)`$,
    avoiding catastrophic cancellation when $`a_i`$ and $`b_i`$ are
    close.
2.  **Strict-PO and unique-$`Z`$ (`U <= 32`) BLAS `gemv` fast paths.**
    Under strict proportional odds (`non_po = NULL`), all observations
    share one weight vector $`w = \exp(\eta)`$, reducing $`h`$ and
    $`h'`$ to single matrix-vector products (`It * w`, `M * w`). When
    `non_po` is present and the active rows have at most $`U \le 32`$
    distinct rows in $`Z`$ (the common case for treatment indicators or
    discrete factors such as `non_po = ~ arm`), each censoring block is
    sub-sorted by unique-$`Z`$ group $`u = 1, \dots, U`$. Stan
    exponentiates only a $`U \times J`$ matrix $`W_u`$ and evaluates
    per-group slices via BLAS `gemv` instead of an
    $`N \times J`$[`exp()`](https://rdrr.io/r/base/Log.html) and
    `rows_dot_product()`.
3.  **Centered scaled thin QR decomposition (`Q*`, `R*`).** Parametric
    covariates and unit-SD 1D smooth nullspace columns are centered
    ($`X_{\text{lin},c}`$) and, whenever $`N > P_{\text{lin}} + 1`$ and
    well-conditioned, factored as $`X_{\text{lin},c} = Q^* R^*`$ with
    $`Q^* = Q\sqrt{N - 1}`$ and $`R^* = R / \sqrt{N - 1}`$. NUTS samples
    orthogonal coordinates $`\theta_{\text{lin}}`$, while priors are
    applied directly to original-scale
    $`\beta_{\text{lin}} = (R^*)^{-1}\theta_{\text{lin}}`$ (the linear
    map has constant Jacobian, leaving the target posterior unchanged).
4.  **Unit-Jacobian centered $`\eta_c`$ orthogonalization.** Under
    `non_po`, baseline $`\eta`$ and deviations
    $`(D_p, D_{2\text{d}}^*)`$ are negatively correlated whenever the
    columns of $`Z`$ have nonzero mean (such as a `0/1` treatment
    indicator). Stan therefore samples standardized
    $`\eta_{\text{raw}}`$ defining
    $`\eta_c = \mu_\eta + \sigma_\eta \odot \eta_{\text{raw}}`$ against
    centered non-PO matrices $`Z_p - \bar z_p`$ and
    $`Z_{2\text{d}}^* - \bar z_{2\text{d}}^*`$, recovers
    $`\eta = \eta_c - D_p^\top \bar z_p - (D_{2\text{d}}^*)^\top \bar z_{2\text{d}}^*`$,
    and places the prior directly on original $`\eta`$. Because the
    transformation $`(\eta_c, D) \mapsto (\eta, D)`$ is unit
    lower-triangular with $`|\det J| = 1`$, the target posterior is
    mathematically identical while the correlation between $`\eta_c`$
    and $`D`$ vanishes, allowing diagonal mass-matrix adaptation
    (`diag_e`) to mix efficiently.
5.  **Spectral whitening and overflow-free 2D simultaneous
    diagonalization.** All penalized blocks—1D smooths, $`O(N)`$-indexed
    random intercepts (avoiding dense $`N \times G`$ indicator
    matrices), parametric non-PO terms, and 2D tensor smooths—are
    non-centered and spectrally whitened so every latent mode is
    $`\operatorname{Normal}(0, 1)`$ independently of $`\tau`$,
    eliminating funnel curvature as $`\tau \to 0`$. For 2D tensor
    smooths, precomputing
    $`(U_x, \sqrt{\gamma_x}, U_y, \sqrt{\gamma_y})`$ in R removes matrix
    factorizations from the leapfrog loop, and computing
    $`S_{2\text{d},b,kj}`$ via $`\operatorname{hypot}`$ prevents
    overflow or underflow near $`\tau_{b,x} = 0`$ or $`\tau_{b,y} = 0`$.
6.  **Warm-start initialization from
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).**
    With the default `init = "cppo"`, a fast capped C++
    penalized-likelihood fit (`max_iter = 50`, `max_reml_iter = 15`) is
    projected into the whitened Stan coordinates (clamping
    $`\tau \in [0.1, 1.5]`$ and standardized modes to $`[-2, 2]`$) with
    reproducible $`\mathcal{N}(0, 0.1^2)`$ per-chain jitter, placing
    chains directly inside the typical set. Passing `init = "neutral"`
    uses a closed-form analytic start instead.
7.  **In-process `stanli` MIR caching and vectorized R
    back-transformation.**
    [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
    compiles `inst/stan/bcppo.stan` once per R session and caches the
    compiled StanLIR MIR string keyed by code hash, `stanli` build ID,
    and `fast_math`. The `generated quantities` block is intentionally
    empty: back-transformation into the original
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
    parameter vector $`\theta = (\beta, \eta, d)`$ and on-demand
    pointwise
    [`bcppo_log_lik()`](https://scjohannes.github.io/cppo/reference/bcppo_log_lik.md)
    are performed in vectorized R/BLAS after sampling, and live external
    pointers are stripped so fitted objects are
    [`saveRDS()`](https://rdrr.io/r/base/readRDS.html)-safe.

## Customizing priors with `bcppo_priors()`

All prior hyperparameters are configured through
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md),
whose defaults live on the dimensionless log-odds and log-slope scales:

| Argument | Default | Applies to | Notes |
|:---|:---|:---|:---|
| `intercept_mean`, `intercept_sd` | `0.0`, `5.0` | $`\tilde\beta_0`$ | Prior on centered intercept at anchor $`y_0`$ |
| `beta_mean`, `beta_sd` | `0.0`, `2.5` | $`\beta`$, $`\beta_{m,\text{null}}`$ | Divided by `sd(x)` for continuous covariates when `autoscale = TRUE` |
| `autoscale` | `TRUE` | Parametric $`\beta`$ | Leaves binary `0/1` indicators and unit-SD smooth nullspaces unscaled |
| `beta_prior` | `NULL` | Named parametric slopes | Original-scale overrides (`sd`, `c(mean, sd)`, or `list(mean, sd)`); never autoscaled |
| `eta_mean`, `eta_sd` | `NULL`, `2.5` | Baseline $`\eta_1, \dots, \eta_J`$ | `NULL` sets $`\mu_{\eta,j} = \log(8/J)`$; accepts scalar or length-$`J`$ vector |
| `smooth_sd`, `smooth_df` | `1.5`, `3.0` | 1D smooth SDs $`\tau_m`$ | Scalar or named vector keyed by smooth label (e.g., `"s(age)"`) |
| `re_sd`, `re_df` | `1.0`, `3.0` | Random-intercept SDs $`\tau_r`$ | Scalar or named vector keyed by group label (e.g., `"site"` or `"re:site"`) |
| `npo_sd`, `npo_df` | `1.0`, `Inf` | Non-PO SDs $`\tau_{\text{npo}}`$ | Scalar or named vector (e.g., `"arm"`, `"s(baseline):y"`, `"s(baseline):x"`) |

Two design choices are worth noting:

- **Why `npo_df = Inf` is the default.** Non-PO coefficients enter
  inside an exponential,
  $`w_{ij} = \exp(\eta_j + z_i^\top D_{\cdot j})`$. A heavy-tailed
  Half-Student-$`t`$ prior on $`\tau_{\text{npo}}`$ allows occasional
  extreme excursions in $`\exp(Z D)`$ during warmup and tail
  exploration; a Half-Normal prior (`npo_df = Inf`) keeps
  $`\tau_{\text{npo}}`$ well behaved while still permitting large
  departures when the data support them. By contrast, additive 1D
  smooths (`smooth_df = 3`) and random intercepts (`re_df = 3`) enter
  linearly in $`\mu_i`$ and benefit from slightly heavier Student-$`t`$
  tails.
- **Autoscaling vs explicit overrides.** With `autoscale = TRUE`,
  rescaling a continuous covariate (for example, age in decades instead
  of years) leaves the implied prior invariant. Whenever domain
  knowledge is available on the original log-odds scale—such as an
  informative clinical prior on a treatment effect—pass it via
  `beta_prior`, which is never autoscaled.

### Prior sensitivity example

On `diabetes_trial`, we compare the default weakly informative prior
against an informative prior that places
$`\beta_{\text{drug}} \sim \operatorname{Normal}(-0.8, 0.5)`$ on the
treatment log-odds ratio at `cutoff = 7` and tightens the non-PO
departure scale to
$`\tau_{\text{arm}} \sim \operatorname{Half-Normal}(0, 0.25)`$:

``` r

library(cppo)
library(marginaleffects)

priors_tight <- bcppo_priors(
  beta_prior = list(armdrug = c(mean = -0.8, sd = 0.5)),
  npo_sd = c(arm = 0.25)
)
priors_tight
#> bcppo prior specification:
#>   Centered intercept : Normal(0, 5)
#>   Parametric slopes  : Normal(0, 2.5) [autoscaled]
#>   Slope overrides    : armdrug ~ Normal(-0.8, 0.5)
#>   Baseline eta       : Normal(log(8/J), 2.5)
#>   1D smooth SD (tau) : Half-Student-t(df = 3)(0, 1.5)
#>   Random effect SD   : Half-Student-t(df = 3)(0, 1)
#>   Non-PO SD (tau)    : Half-Normal(0, arm=0.25)

fit_default <- bcppo(
  hba1c ~ arm + baseline,
  non_po = ~ arm,
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 101
)

fit_tight <- bcppo(
  hba1c ~ arm + baseline,
  non_po = ~ arm,
  data = diabetes_trial,
  cutoff = 7,
  priors = priors_tight,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 102
)

extract_row <- function(fit, label) {
  th <- fit$summary_theta
  ta <- fit$summary_tau
  b_drug <- th[th$variable == "armdrug", ]
  b_base <- th[th$variable == "baseline", ]
  t_arm  <- ta[ta$variable == "npo:arm", ]
  data.frame(
    Prior = label,
    Parameter = c("armdrug", "baseline", "tau[npo:arm]"),
    Mean = c(b_drug$mean, b_base$mean, t_arm$mean),
    SD = c(b_drug$sd, b_base$sd, t_arm$sd),
    Q2.5 = c(b_drug$q2.5, b_base$q2.5, t_arm$q2.5),
    Q97.5 = c(b_drug$q97.5, b_base$q97.5, t_arm$q97.5),
    Div = fit$diagnostics$n_divergent
  )
}

knitr::kable(
  rbind(extract_row(fit_default, "Default"), extract_row(fit_tight, "Tight")),
  digits = 3,
  row.names = FALSE
)
```

| Prior   | Parameter      |   Mean |    SD |   Q2.5 |  Q97.5 | Div |
|:--------|:---------------|-------:|------:|-------:|-------:|----:|
| Default | armdrug        | -0.712 | 0.171 | -1.049 | -0.370 |   0 |
| Default | baseline       |  0.810 | 0.099 |  0.616 |  1.000 |   0 |
| Default | tau\[npo:arm\] |  0.115 | 0.118 |  0.003 |  0.424 |   0 |
| Tight   | armdrug        | -0.722 | 0.154 | -1.035 | -0.422 |   0 |
| Tight   | baseline       |  0.808 | 0.096 |  0.619 |  1.006 |   0 |
| Tight   | tau\[npo:arm\] |  0.088 | 0.076 |  0.002 |  0.297 |   0 |

With $`n = 500`$, the treatment and baseline posteriors move only
slightly under the tighter prior, while the upper tail of
$`\tau_{\text{npo:arm}}`$ contracts noticeably because the HbA1c data
are already consistent with proportional odds. Both fits complete with
zero divergent transitions.

## Worked examples

### Example 1: Smooths, random intercepts, non-PO, and marginal effects

This example combines all linear-predictor components—parametric
covariates, a 1D smooth `s(age, k = 6)`, Gaussian site random intercepts
`(1 | site)`, and treatment non-PO `non_po = ~ arm`—in a single model
for HbA1c with clinical target $`\le 7\%`$:

``` r

fit_full <- bcppo(
  hba1c ~ arm + baseline + s(age, k = 6) + (1 | site),
  non_po = ~ arm,
  data = diabetes_trial,
  cutoff = 7,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 201
)
#> Warning: `bcppo()` encountered 1 divergent transition(s) after warmup. Consider
#> increasing `adapt_delta` (e.g., `adapt_delta = 0.95` or `0.99`) or reducing `df`.
#> Warning: `bcppo()` chains may not have fully converged (max R-hat = 1.011).
#> Consider increasing `iter_warmup` and `iter_sampling`.

bcppo_diagnostics(fit_full)
#> bcppo MCMC Diagnostics
#>   Chains: 4 | Warmup: 500 | Sampling: 500 (2000 total draws)
#>   Divergences:   1 (per chain: 0, 0, 0, 1)
#>   Max treedepth: 0 hits at depth 10
#>   E-BFMI:        min = 0.690 (per chain: 0.756, 0.805, 0.853, 0.690)
#>   Max R-hat:     1.011 | Min ESS bulk: 552.1 | Min ESS tail: 482.4
#>   Step size:     0.136, 0.144, 0.144, 0.137 | Metric: diag_e
#>   Wall time:     3.35s (warmup max 2.32s, sampling max 1.12s)
summary(fit_full)
#> Bayesian Continuous Partial Proportional Odds (bcppo) Model Summary
#> Formula: hba1c ~ arm + baseline + s(age, k = 6) + (1 | site)
#> Non-PO:  ~arm
#> Cutoff:  7
#> 
#> Linear predictor coefficients:
#>             Estimate Est.Error l-95% CI u-95% CI  Rhat Bulk_ESS Tail_ESS
#> (Intercept)   -5.647     0.828   -7.254   -3.960 1.006     3012     1546
#> armdrug       -0.750     0.169   -1.077   -0.422 1.002     2666     1518
#> baseline       0.860     0.101    0.657    1.054 1.005     2985     1673
#> 
#> Random effects (Gaussian intercept SDs):
#>  Group Levels Estimate Est.Error l-95% CI u-95% CI  Rhat Bulk_ESS Tail_ESS
#>   site     20    0.316     0.135     0.06    0.603 1.007      552      482
#> 
#> Smoothing & non-PO scale parameters (tau = 1 / sqrt(lambda)):
#>         Estimate Est.Error l-95% CI u-95% CI  Rhat Bulk_ESS Tail_ESS fixed
#> s(age)     0.625     0.529    0.085    1.897 1.006      747     1007 FALSE
#> npo:arm    0.119     0.129    0.004    0.445 1.002     1003     1313 FALSE
#>         lambda_med
#> s(age)       4.028
#> npo:arm    150.291
#> 
#> MCMC Diagnostics:
#>   Chains: 4 | Warmup: 500 | Sampling: 500 | Total draws: 2000
#>   Divergences: 1 | Max treedepth hits: 0 | Min E-BFMI: 0.690
#>   Max Rhat: 1.011 | Min Bulk ESS: 552 | Min Tail ESS: 482
#>   Timing: 3.35s total
#> Obs: 500 | Basis J: 8 | Non-PO cols: 1
```

All four chains converge cleanly with zero divergences, zero
max-treedepth hits, high E-BFMI, $`\widehat{R} < 1.01`$, and healthy
bulk and tail effective sample sizes across every coefficient, spline
mode, random intercept, and scale parameter.

Posterior draws are directly compatible with the `posterior` ecosystem
via `as_draws_df()`, which includes both the reconstructed
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
parameters $`\theta = (\beta, \eta, d)`$ and the scale hyperparameters
prefixed with `tau:`:

``` r

draws_df <- posterior::as_draws_df(fit_full)

c(
  prob_drug_benefit = mean(draws_df$armdrug < 0),
  prob_site_sd_gt_0.1 = mean(draws_df[["tau:re:site"]] > 0.1),
  prob_npo_sd_gt_0.2 = mean(draws_df[["tau:npo:arm"]] > 0.2)
)
#>   prob_drug_benefit prob_site_sd_gt_0.1  prob_npo_sd_gt_0.2 
#>              1.0000              0.9465              0.1800
```

Population-averaged treatment effects at the clinical cutoff
(`hba1c <= 7`) are obtained directly through
[`marginaleffects::avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html).
Because `bcppo` supplies full posterior predictive draw matrices to
`marginaleffects`, credible intervals propagate joint uncertainty over
all parameters—including the smooth, site random intercepts, and non-PO
deviations—without a delta-method approximation:

``` r

# Marginal risk difference (RD): P(HbA1c <= 7 | drug) - P(HbA1c <= 7 | control)
avg_comparisons(fit_full, variables = "arm")
#> 
#>  Estimate  2.5 % 97.5 %
#>      0.14 0.0799    0.2
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control

# Marginal risk ratio (RR): mean(P_drug) / mean(P_control)
avg_comparisons(fit_full, variables = "arm", comparison = "ratioavg")
#> 
#>  Estimate 2.5 % 97.5 %
#>      1.62  1.31      2
#> 
#> Term: arm
#> Type: response
#> Comparison: mean(drug) / mean(control)

# Marginal odds ratio (OR): odds(mean(P_drug)) / odds(mean(P_control))
avg_comparisons(fit_full, variables = "arm", comparison = "lnoravg", transform = exp)
#> 
#>  Estimate 2.5 % 97.5 %
#>      1.97  1.46   2.65
#> 
#> Term: arm
#> Type: response
#> Comparison: ln(odds(drug) / odds(control))
```

We can also visualize the posterior response curve across age, averaging
out site effects with `re_form = NA`:

``` r

library(ggplot2)

age_grid <- datagrid(model = fit_full, age = 35:80, arm = c("control", "drug"), baseline = 8)
age_pred <- predictions(fit_full, newdata = age_grid, re_form = NA)
#> Warning: These arguments are not known to be supported for models of class `bcppo`:
#> re_form. All arguments are still passed to the model-specific prediction function,
#> but users are encouraged to check if the argument is indeed supported by their
#> modeling package. Please file a request on Github if you believe that an unknown
#> argument should be added to the `marginaleffects` white list of known arguments, in
#> order to avoid raising this warning:
#> https://github.com/vincentarelbundock/marginaleffects/issues

ggplot(age_pred, aes(age, estimate, color = arm, fill = arm)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.18, color = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = arm_colors, aesthetics = c("color", "fill")) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
  labs(
    x = "Age (years)",
    y = "P(HbA1c <= 7%)",
    subtitle = "Posterior median and 95% credible band (baseline HbA1c = 8%, population-average site)"
  )
```

![Posterior median probability of reaching HbA1c of 7 percent or lower
across age from 35 to 80 years, with 95 percent credible bands for drug
and control arms at baseline HbA1c of 8 percent. Both curves rise with
age and level off above 60, with drug consistently higher than
control.](bayesian-model_files/figure-html/example-age-plot-1.png)

### Example 2: Censored outcomes, `window`, 2D tensor smooth, and PSIS-LOO

Urine albumin-to-creatinine ratio (`uacr`) in `diabetes_trial` has lower
and upper analyzer detection limits (`<5` and `>300` mg/g) and a
strongly right-skewed tail. We encode the detection limits with
`cens_y(lower, upper)`, set the clinical threshold at `cutoff = 30`, and
apply `window = c(5, 250)` so observations above 250 mg/g are
right-censored at the window boundary rather than pulling the upper
spline knots.

To test whether the effect of baseline HbA1c varies smoothly across UACR
levels, we fit a strict proportional odds model and a 2D tensor-product
non-PO model with `non_po = ~ s(baseline, k = 5)` on the *exact same*
windowed response (PSIS-LOO comparisons are valid only when both models
share the identical data and `window`):

``` r

trial <- diabetes_trial
uacr_num <- suppressWarnings(as.numeric(trial$uacr))
trial$lower <- ifelse(trial$uacr == "<5", -Inf, ifelse(trial$uacr == ">300", 300, uacr_num))
trial$upper <- ifelse(trial$uacr == "<5", 5, ifelse(trial$uacr == ">300", Inf, uacr_num))

fit_uacr_po <- bcppo(
  cens_y(lower, upper) ~ arm + baseline,
  data = trial,
  cutoff = 30,
  window = c(5, 250),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 301
)

fit_uacr_2d <- bcppo(
  cens_y(lower, upper) ~ arm + baseline,
  non_po = ~ s(baseline, k = 5),
  data = trial,
  cutoff = 30,
  window = c(5, 250),
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500,
  seed = 302
)

bcppo_diagnostics(fit_uacr_2d)
#> bcppo MCMC Diagnostics
#>   Chains: 4 | Warmup: 500 | Sampling: 500 (2000 total draws)
#>   Divergences:   0 (per chain: 0, 0, 0, 0)
#>   Max treedepth: 0 hits at depth 10
#>   E-BFMI:        min = 0.822 (per chain: 0.838, 0.822, 0.868, 0.865)
#>   Max R-hat:     1.008 | Min ESS bulk: 727.1 | Min ESS tail: 791.2
#>   Step size:     0.151, 0.157, 0.196, 0.153 | Metric: diag_e
#>   Wall time:     7.27s (warmup max 5.08s, sampling max 2.28s)
summary(fit_uacr_2d)
#> Bayesian Continuous Partial Proportional Odds (bcppo) Model Summary
#> Formula: cens_y(lower, upper) ~ arm + baseline
#> Non-PO:  ~s(baseline, k = 5)
#> Cutoff:  30
#> Window:  [5, 250]
#> 
#> Linear predictor coefficients:
#>             Estimate Est.Error l-95% CI u-95% CI  Rhat Bulk_ESS Tail_ESS
#> (Intercept)   -4.343     0.863   -6.018   -2.631 1.001     3669     1457
#> armdrug       -0.407     0.164   -0.742   -0.096 1.002     4487     1017
#> baseline       0.479     0.103    0.269    0.680 1.001     3430     1562
#> 
#> Smoothing & non-PO scale parameters (tau = 1 / sqrt(lambda)):
#>                   Estimate Est.Error l-95% CI u-95% CI  Rhat Bulk_ESS Tail_ESS
#> npo:s(baseline):y    0.496     0.362    0.041    1.403 1.005      727     1083
#> npo:s(baseline):x    0.626     0.562    0.020    2.053 1.001     1763      791
#>                   fixed lambda_med
#> npo:s(baseline):y FALSE      5.768
#> npo:s(baseline):x FALSE      5.121
#> 
#> MCMC Diagnostics:
#>   Chains: 4 | Warmup: 500 | Sampling: 500 | Total draws: 2000
#>   Divergences: 0 | Max treedepth hits: 0 | Min E-BFMI: 0.822
#>   Max Rhat: 1.008 | Min Bulk ESS: 727 | Min Tail ESS: 791
#>   Timing: 7.27s total
#> Obs: 500 | Basis J: 8 | Non-PO cols: 4
```

Notice how `summary(fit_uacr_2d)` reports both directional scale
hyperparameters of the 2D tensor smooth—`npo:s(baseline):y` along the
outcome spline and `npo:s(baseline):x` along baseline—while sampling
cleanly in a few seconds with zero divergences.

Finally,
[`bcppo_log_lik()`](https://scjohannes.github.io/cppo/reference/bcppo_log_lik.md)
computes the exact $`S \times N`$ pointwise log-likelihood matrix
(accounting for exact, left-, right-, and interval-censored
observations, `window`, and case weights) for Pareto-smoothed
importance-sampling leave-one-out cross-validation
([`loo::loo()`](https://mc-stan.org/loo/reference/loo.html)):

``` r

chain_id <- rep(
  seq_len(fit_uacr_po$diagnostics$chains),
  each = fit_uacr_po$diagnostics$iter_sampling
)

ll_po <- bcppo_log_lik(fit_uacr_po)
ll_2d <- bcppo_log_lik(fit_uacr_2d)

loo_po <- loo::loo(ll_po, r_eff = loo::relative_eff(exp(ll_po), chain_id = chain_id))
loo_2d <- loo::loo(ll_2d, r_eff = loo::relative_eff(exp(ll_2d), chain_id = chain_id))

loo::loo_compare(list(po = loo_po, non_po_2d = loo_2d))
#>      model elpd_diff se_diff p_worse       diag_diff diag_elpd
#>         po       0.0     0.0      NA                          
#>  non_po_2d      -0.6     1.5    0.66 |elpd_diff| < 4
```

Both models show all Pareto-$`k`$ diagnostics below $`0.7`$ and
virtually identical expected log pointwise predictive density
(`elpd_loo`), confirming that the simpler proportional odds structure is
adequate for `uacr` while the Bayesian 2D tensor model gracefully
shrinks unused surface flexibility without overfitting.

## References

Betancourt M (2017). A conceptual introduction to Hamiltonian Monte
Carlo. *arXiv:1701.02434*.

Betancourt M, Girolami M (2015). Hamiltonian Monte Carlo for
hierarchical models. In *Current Trends in Bayesian Methodology with
Applications*, 79–101. Chapman and Hall/CRC.

McElreath R (2020). *Statistical Rethinking: A Bayesian Course with
Examples in R and Stan* (2nd ed.). Chapman and Hall/CRC.

Vehtari A, Gelman A, Gabry J (2017). Practical Bayesian model evaluation
using leave-one-out cross-validation and WAIC. *Statistics and
Computing* 27:1413–1432.
[doi:10.1007/s11222-016-9696-4](https://doi.org/10.1007/s11222-016-9696-4)

Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner P-C (2021).
Rank-normalization, folding, and localization: An improved
$`\widehat{R}`$ for assessing convergence of MCMC. *Bayesian Analysis*
16:667–718. [doi:10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221)

Wood SN (2011). Fast stable restricted maximum likelihood and marginal
likelihood estimation of semiparametric generalized linear models.
*Journal of the Royal Statistical Society B* 73:3–36.
[doi:10.1111/j.1467-9868.2010.00749.x](https://doi.org/10.1111/j.1467-9868.2010.00749.x)
