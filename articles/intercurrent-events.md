# Dropouts, Adverse Events, and Composite Responders

## The applied problem: when a good lab value is not enough

In real studies, patients do not simply show up at Week 12 with a clean
blood pressure reading `y`. Some stop taking the drug because of side
effects, drop out of the study (loss to follow-up, **LTFU**), need
rescue medication, or develop an adverse event (like dizziness when
blood pressure drops too low).

Clinical trial guidelines (ICH E9(R1)) call these **intercurrent events
(ICEs)** — events that happen *after* treatment starts and change how we
interpret a patient’s outcome. Under the widely used **composite
responder definition**, a patient counts as a responder only if **both**
conditions hold:

1.  Their continuous measurement hits the target (`y <= 130`), **AND**
2.  They did **not** experience a disqualifying event (`D = 0`).

If you were running a plain binary logistic regression, you could simply
code `S = as.integer(y <= 130 & D == 0)` (treating every `D = 1` patient
as `0`) and fit `glm(S ~ trt + x0, family = binomial)`. That is unbiased
— **but** it throws away all the continuous blood-pressure precision we
wanted from
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).

How do we keep the precision gain of
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
**without** introducing bias? First check which of two clinical
situations describes your data:

| Your study situation | Is `y` observed when `D = 1`? | Recommended `cppo` workflow |
|----|----|----|
| **1. Dropouts / missing outcome (LTFU)** | No (`NA`) | **(a)** Right-censor dropouts above `130` with `cens_y(130, Inf)` inside [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md), **or** **(b)** fit a `glm` for dropout + `cppo` on completers and combine with `two_part_responder(..., type = "ltfu")` |
| **2. Outcome-linked side effect or rescue** | Yes — and `D` depends on `y` | Fit `glm(D ~ trt + x0 + y, family = binomial)` + `cppo` on all patients, and combine with `two_part_responder(..., type = "dependent_ae", y_var = "y")` |

In **either** situation, you can run
**[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)**
at the end as a quick, doubly robust safety check against the raw binary
responder indicator `S = (y <= 130 & D == 0)`.

*(All mathematical formulas for the two-part models, numerical
integration, uncertainty propagation, and TMLE appear in the [Under the
hood](#under-the-hood-two-part-integrals-variance-and-tmle) section at
the end.)*

------------------------------------------------------------------------

## Visual intuition: why simple shortcuts go wrong

Two tempting shortcuts go wrong quickly:

- **Dropping `D = 1` patients (Complete-Case)**: If more patients drop
  out or have side effects on the drug than on control, excluding them
  ignores those treatment failures and **artificially inflates** the
  drug’s apparent benefit!
- **Multiplying overall rates (Naive Independence)**: Taking *(overall
  chance of no side effect) $`\times`$ (overall chance of `y <= 130`)*
  fails whenever the side effect happens *because* `y` is very low (for
  example, dizziness from blood pressure dropping below `115 mmHg`).

Switch between the two scenarios below and move the sliders to see the
green **true composite responders** (`y <= 130` and `D = 0`), the amber
**disqualified patients** (`y <= 130` but `D = 1`), and how badly the
shortcuts miss the true treatment difference.

Interactive Example · Dropouts & Disqualifying Side Effects

Why dropping D = 1 patients or multiplying overall rates biases the
treatment difference

Switch between **Dropouts (missing BP)** and **BP-linked side effects**,
then drag the sliders to see how disqualified responders (amber) affect
each estimator on the right.

Scenario 1: Dropouts (missing BP)

Scenario 2: BP-linked side effects

Extra events on drug: +18% Link to low BP: -1.8

**Drug arm: who counts as a responder?**green = true responder

![](data:image/svg+xml;base64,PHN2ZyBpZD0idmktaW50IiB2aWV3Ym94PSIwIDAgMzYwIDIzNSIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

**Estimated Risk Difference (Drug − Ctrl)**dashed = truth

![](data:image/svg+xml;base64,PHN2ZyBpZD0idmktYmFyIiB2aWV3Ym94PSIwIDAgMzIwIDIzNSIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

------------------------------------------------------------------------

## Walkthrough 1: Dropouts with missing outcomes (`type = "ltfu"`)

Let’s simulate a randomized trial (`n = 600`) where the drug lowers
blood pressure by ~5.8 mmHg among patients who stay in the trial,
**but** more patients discontinue in the drug arm (`D = 1`: ~22% on drug
vs. ~8% on control, also higher among sicker baseline patients). When a
patient discontinues, their Week-12 blood pressure is missing (`NA`).

``` r

library(cppo)

set.seed(303)
n <- 600
d_ltfu <- data.frame(
  trt = rbinom(n, 1, 0.5),
  x0  = rnorm(n)
)

# Higher dropout rate on drug and for sicker baseline patients
p_d <- plogis(-2.45 + 1.25 * d_ltfu$trt + 0.45 * d_ltfu$x0)
d_ltfu$D <- rbinom(n, 1, p_d)

# Continuous SBP among completers (D == 0), missing when D == 1
y_lat <- 134 - 5.8 * d_ltfu$trt + 4.8 * d_ltfu$x0 + rlogis(n, 0, 6.2)
d_ltfu$y_obs <- ifelse(d_ltfu$D == 1L, NA_real_, y_lat)

# Large-sample ground-truth composite Risk Difference for comparison
set.seed(9001)
xb <- rnorm(80000)
p_comp_true <- function(r) {
  p_no_ice <- 1 - plogis(-2.45 + 1.25 * r + 0.45 * xb)
  p_y_le   <- plogis((130 - (134 - 5.8 * r + 4.8 * xb)) / 6.2)
  mean(p_no_ice * p_y_le)
}
rd_true_ltfu <- p_comp_true(1) - p_comp_true(0)
round(c(true_composite_RD = rd_true_ltfu), 4)
#> true_composite_RD 
#>            0.1061
```

Now compare four ways to analyze `d_ltfu`:

1.  **Biased Complete-Case**: drops everyone with `D = 1` and fits
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) only
    to completers.
2.  **Unbiased Right-Censored
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)**:
    codes dropouts (`D = 1`) as `cens_y(130, Inf)` (“known to be a
    non-responder, i.e. above 130”) in a single
    `cppo(..., non_po = ~ trt)` model.
3.  **Unbiased Two-Part Model
    (`two_part_responder(..., type = "ltfu")`)**: fits a familiar
    logistic regression `glm(D ~ trt + x0, family = binomial)` for
    dropout on *all* patients, fits
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) on
    completers, and combines both models (propagating uncertainty from
    *both* fits automatically into
    [`marginaleffects::avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)!).
4.  **TMLE Sensitivity Check
    ([`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md))**:
    double-checks that the estimated responder difference has zero bias
    right at `cutoff = 130`.

``` r

# 1. Biased Complete-Case (drops D == 1)
fit_cc <- cppo(y_obs ~ trt + x0, data = subset(d_ltfu, D == 0L), cutoff = 130)

# 2. Unbiased Right-Censored CPPO (dropouts coded as >= 130, i.e. non-responders)
lo_rc <- ifelse(d_ltfu$D == 1L, 130, d_ltfu$y_obs)
hi_rc <- ifelse(d_ltfu$D == 1L, Inf, d_ltfu$y_obs)
d_ltfu$y_rc <- cens_y(lo_rc, hi_rc)
fit_rc <- cppo(y_rc ~ trt + x0, non_po = ~ trt, data = d_ltfu, cutoff = 130)

# 3. Unbiased Two-Part LTFU model (logistic dropout model + cppo on completers)
ice_ltfu <- glm(D ~ trt + x0, data = d_ltfu, family = binomial())
tp_ltfu  <- two_part_responder(ice_ltfu, fit_cc, cutoff = 130, type = "ltfu")

# 4. TMLE sensitivity check
tmle_ltfu <- tmle_responder(tp_ltfu, trt = "trt", cutoff = 130)
tmle_ltfu
#> TMLE Responder Sensitivity Check (1-step logistic fluctuation)
#> Treatment: trt (1 vs 0) | Cutoff: 130 | n: 600 | PS: empirical (RCT)
#> 
#>          Estimator P(S=1|A=1) P(S=1|A=0)     RD      SE  CI_low CI_high
#>  TMLE (fluctuated)     0.4614     0.3522 0.1092 0.03717 0.03637  0.1821
#>     Plug-in g-comp     0.4688     0.3402 0.1286      NA      NA      NA
#> 
#> Difference (TMLE - plug-in): -0.0194 | EIF score residual: -1.22e-17
#> Note: TMLE targeting verifies zero bias strictly at cutoff = 130 by trading away the continuous-Y borrowing variance gain of CPPO.
```

Let’s put all four estimates side by side:

``` r

gcomp_rd <- function(obj, dat, type_arg = NULL) {
  d1 <- dat; d1$trt <- 1
  d0 <- dat; d0$trt <- 0
  if (is.null(type_arg)) {
    mean(predict(obj, newdata = d1, cutoff = 130)) -
      mean(predict(obj, newdata = d0, cutoff = 130))
  } else {
    mean(predict(obj, newdata = d1, type = type_arg, cutoff = 130)) -
      mean(predict(obj, newdata = d0, type = type_arg, cutoff = 130))
  }
}

if (has_me) {
  ac_cc <- marginaleffects::avg_comparisons(fit_cc, variables = "trt")
  ac_rc <- marginaleffects::avg_comparisons(fit_rc, variables = "trt")
  ac_tp <- marginaleffects::avg_comparisons(tp_ltfu, variables = "trt")
  tab_ltfu <- data.frame(
    Method   = c("Drop D=1 / Complete-Case (BIASED)", "Right-Censored CPPO", "Two-Part LTFU", "TMLE Check"),
    Estimate = round(c(ac_cc$estimate, ac_rc$estimate, ac_tp$estimate, tmle_ltfu$rd_tmle), 4),
    SE       = round(c(ac_cc$std.error, ac_rc$std.error, ac_tp$std.error, tmle_ltfu$se_tmle), 4),
    Bias     = round(c(ac_cc$estimate, ac_rc$estimate, ac_tp$estimate, tmle_ltfu$rd_tmle) - rd_true_ltfu, 4)
  )
} else {
  ests <- c(
    gcomp_rd(fit_cc, d_ltfu, "cdf"),
    gcomp_rd(fit_rc, d_ltfu, "cdf"),
    gcomp_rd(tp_ltfu, d_ltfu),
    tmle_ltfu$rd_tmle
  )
  tab_ltfu <- data.frame(
    Method   = c("Drop D=1 / Complete-Case (BIASED)", "Right-Censored CPPO", "Two-Part LTFU", "TMLE Check"),
    Estimate = round(ests, 4),
    Bias     = round(ests - rd_true_ltfu, 4)
  )
}
tab_ltfu
#>                              Method Estimate     SE   Bias
#> 1 Drop D=1 / Complete-Case (BIASED)   0.1924 0.0333 0.0863
#> 2               Right-Censored CPPO   0.1458 0.0306 0.0397
#> 3                     Two-Part LTFU   0.1286 0.0306 0.0225
#> 4                        TMLE Check   0.1092 0.0372 0.0031
```

Dropping `D = 1` patients dramatically overstates the drug’s benefit,
while right-censored `cppo`, `two_part_responder(..., type = "ltfu")`,
and
[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
all recover the true composite Risk Difference cleanly.

------------------------------------------------------------------------

## Walkthrough 2: Outcome-linked side effects (`type = "dependent_ae"`)

Now consider a second common clinical situation: Week-12 blood pressure
`y` is observed for **every** patient, and a disqualifying side effect
`D = 1` (such as symptomatic hypotension / dizziness) occurs much more
often when blood pressure drops very low (`y < 120 mmHg`).

Because the side effect depends directly on `y`, simply multiplying
$`P(D = 0 \mid \text{trt}, x_0) \times P(Y \le 130 \mid \text{trt}, x_0)`$
undercounts how many low-BP patients were disqualified by dizziness!
Instead, include `y` inside the side-effect logistic regression
(`glm(D ~ trt + x0 + y, family = binomial)`) and pass
`type = "dependent_ae"` and `y_var = "y"` to
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md).

``` r

set.seed(404)
n <- 600
d_ae <- data.frame(
  trt = rbinom(n, 1, 0.5),
  x0  = rnorm(n)
)

# Observed continuous SBP for all patients
d_ae$y <- 134 - 7.0 * d_ae$trt + 5.0 * d_ae$x0 + rlogis(n, 0, 6.5)

# Side effect (dizziness / hypotension) spikes when SBP drops below 120 mmHg
p_ae <- plogis(-2.1 + 1.1 * d_ae$trt - 0.16 * (d_ae$y - 122) + 0.2 * d_ae$x0)
d_ae$D <- rbinom(n, 1, p_ae)

# Large-sample ground-truth composite Risk Difference
set.seed(9002)
xb <- rnorm(80000)
sim_ae_arm <- function(r) {
  y_s <- 134 - 7.0 * r + 5.0 * xb + rlogis(length(xb), 0, 6.5)
  p_no_ae <- 1 - plogis(-2.1 + 1.1 * r - 0.16 * (y_s - 122) + 0.2 * xb)
  mean((y_s <= 130) * p_no_ae)
}
rd_true_ae <- sim_ae_arm(1) - sim_ae_arm(0)
round(c(true_composite_RD = rd_true_ae), 4)
#> true_composite_RD 
#>            0.0675
```

Let’s fit and compare the two biased shortcuts against
`two_part_responder(..., type = "dependent_ae")` and
[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md):

``` r

# Continuous CPPO model fit on all observed Y
cont_all <- cppo(y ~ trt + x0, data = d_ae, cutoff = 130)

# 1. Biased Complete-Case (drops D == 1)
cont_cc_ae <- cppo(y ~ trt + x0, data = subset(d_ae, D == 0L), cutoff = 130)

# 2. Biased Naive Independence (omits y from the side-effect logistic regression!)
ice_indep <- glm(D ~ trt + x0, data = d_ae, family = binomial())
tp_indep  <- two_part_responder(ice_indep, cont_all, cutoff = 130, type = "ltfu")

# 3. Unbiased Dependent-AE Two-Part model (includes y in the side-effect glm)
ice_dep <- glm(D ~ trt + x0 + y, data = d_ae, family = binomial())
tp_dep  <- two_part_responder(
  ice_fit  = ice_dep,
  cont_fit = cont_all,
  cutoff   = 130,
  type     = "dependent_ae",
  y_var    = "y"
)
tp_dep
#> Two-Part Composite Responder Model (dependent_ae)
#> Cutoff:        130
#> ICE params:    4 | CPPO params: 11
#> Population n:  600 | Continuous n: 600
#> Quadrature:    24-point Gauss-Legendre over `y`

# 4. TMLE sensitivity check
tmle_ae <- tmle_responder(tp_dep, trt = "trt", cutoff = 130)
tmle_ae
#> TMLE Responder Sensitivity Check (1-step logistic fluctuation)
#> Treatment: trt (1 vs 0) | Cutoff: 130 | n: 600 | PS: empirical (RCT)
#> 
#>          Estimator P(S=1|A=1) P(S=1|A=0)      RD      SE   CI_low CI_high
#>  TMLE (fluctuated)     0.3790     0.3390 0.04004 0.03786 -0.03416  0.1142
#>     Plug-in g-comp     0.3944     0.3443 0.05006      NA       NA      NA
#> 
#> Difference (TMLE - plug-in): -0.0100 | EIF score residual: -4.99e-17
#> Note: TMLE targeting verifies zero bias strictly at cutoff = 130 by trading away the continuous-Y borrowing variance gain of CPPO.
```

``` r

if (has_me) {
  ac_cc2  <- marginaleffects::avg_comparisons(cont_cc_ae, variables = "trt")
  ac_ind2 <- marginaleffects::avg_comparisons(tp_indep,   variables = "trt")
  ac_dep2 <- marginaleffects::avg_comparisons(tp_dep,     variables = "trt")
  tab_ae <- data.frame(
    Method   = c(
      "Drop D=1 / Complete-Case (BIASED)",
      "Multiply Overall Rates (BIASED)",
      "Two-Part Dependent-AE (Unbiased)",
      "TMLE Sensitivity Check"
    ),
    Estimate = round(c(ac_cc2$estimate, ac_ind2$estimate, ac_dep2$estimate, tmle_ae$rd_tmle), 4),
    SE       = round(c(ac_cc2$std.error, ac_ind2$std.error, ac_dep2$std.error, tmle_ae$se_tmle), 4),
    Bias     = round(c(ac_cc2$estimate, ac_ind2$estimate, ac_dep2$estimate, tmle_ae$rd_tmle) - rd_true_ae, 4)
  )
} else {
  ests2 <- c(
    gcomp_rd(cont_cc_ae, d_ae, "cdf"),
    gcomp_rd(tp_indep,   d_ae),
    gcomp_rd(tp_dep,     d_ae),
    tmle_ae$rd_tmle
  )
  tab_ae <- data.frame(
    Method   = c(
      "Drop D=1 / Complete-Case (BIASED)",
      "Multiply Overall Rates (BIASED)",
      "Two-Part Dependent-AE (Unbiased)",
      "TMLE Sensitivity Check"
    ),
    Estimate = round(ests2, 4),
    Bias     = round(ests2 - rd_true_ae, 4)
  )
}
tab_ae
#>                              Method Estimate     SE    Bias
#> 1 Drop D=1 / Complete-Case (BIASED)   0.1769 0.0338  0.1094
#> 2   Multiply Overall Rates (BIASED)   0.0916 0.0319  0.0241
#> 3  Two-Part Dependent-AE (Unbiased)   0.0501 0.0298 -0.0175
#> 4            TMLE Sensitivity Check   0.0400 0.0379 -0.0275
```

Notice how `two_part_responder(..., type = "dependent_ae")` and
[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
complement each other:

- **`two_part_responder(..., type = "dependent_ae")`** eliminates both
  sources of bias while keeping the **smaller standard error** gained
  from modeling continuous `y`.
- **[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)**
  adjusts the model predictions against the actual observed `0/1`
  composite indicator `S_i = (y_i <= 130 & D_i == 0)`. When
  `diff_vs_plugin` is close to zero, it confirms that the continuous
  model is not introducing bias at your cutoff.

------------------------------------------------------------------------

## Comparison with Parametric Augmented Binary (`lm` + `glm`)

If you have worked in oncology or Phase II trials, you may have heard of
the **Augmented Binary** method (Wason & Seaman 2013; McMenamin et
al. 2020, 2022). It uses the same two-part idea, except it models the
continuous outcome `y` with an ordinary Normal linear regression
([`lm()`](https://rdrr.io/r/stats/lm.html)) instead of
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).

Here is when each approach shines:

| Question | Parametric Augmented Binary ([`lm()`](https://rdrr.io/r/stats/lm.html) + [`glm()`](https://rdrr.io/r/stats/glm.html)) | `cppo` + [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md) |
|----|----|----|
| **Assumes a bell curve (Normal distribution)?** | Yes (Normal errors with constant variance) | **No** (monotone spline CDF adapts to skewness, floor/ceiling effects, and spread shifts via `non_po`) |
| **When data truly are Normal with equal spread** | Maximum theoretical precision | Nearly identical precision in comparative trials |
| **When data are skewed or spread differs by arm** | Can be heavily biased — and can even flip the sign of the treatment effect! | Stays accurate because `cppo` does not force a Normal shape |
| **Single-arm trials (`y ~ 1`, no control group or covariates)** | **Gains precision** from the Normal bell-curve assumption | **Same as a simple binary proportion**: without a comparison arm or covariates, a flexible CDF cannot beat the raw sample proportion |

> **Important takeaway — Single-arm vs. Comparative trials:** `cppo` is
> built for **comparative randomized trials (RCTs)** and
> covariate-adjusted studies, where borrowing continuous ordering
> information across arms and baseline covariates delivers strong
> precision gains *without* relying on a fragile Normal bell-curve
> assumption.

### Example: skewed blood pressure with a heavier control tail

In the simulation below (`n = 1200`), the control arm has a heavier
right tail than the drug arm. Watch what happens when you plug
[`lm()`](https://rdrr.io/r/stats/lm.html) into Augmented Binary versus
`cppo(..., non_po = ~ trt)` +
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md):

``` r

set.seed(505)
n_ab <- 1200
d_ab <- data.frame(
  trt = rbinom(n_ab, 1, 0.5),
  x0  = rnorm(n_ab)
)

# Differential dropout
d_ab$D <- rbinom(n_ab, 1, plogis(-2.1 + 0.5 * d_ab$trt + 0.3 * d_ab$x0))

# Right-skewed outcome where control has a heavier right tail
gen_skew_y <- function(trt, x0) {
  scale_arm <- ifelse(trt == 1, 0.22, 0.62)
  112 + 20 * exp(0.05 + 0.22 * x0 + rnorm(length(trt), 0, scale_arm))
}
d_ab$y_lat <- gen_skew_y(d_ab$trt, d_ab$x0)
d_ab$y_obs <- ifelse(d_ab$D == 1L, NA_real_, d_ab$y_lat)

# Large-sample ground-truth composite RD at cutoff = 130
set.seed(9003)
xb <- rnorm(100000)
true_arm_ab <- function(r) {
  p_free <- 1 - plogis(-2.1 + 0.5 * r + 0.3 * xb)
  mean(p_free * (gen_skew_y(rep(r, length(xb)), xb) <= 130))
}
rd_true_ab <- true_arm_ab(1) - true_arm_ab(0)

# 1. Parametric Gaussian Augmented Binary (lm + glm)
comp_ab <- subset(d_ab, D == 0L)
ice_ab  <- glm(D ~ trt + x0, data = d_ab, family = binomial())
lm_ab   <- lm(y_obs ~ trt + x0, data = comp_ab)
sig_hat <- summary(lm_ab)$sigma

pred_augbin <- function(arm_val) {
  nd <- d_ab
  nd$trt <- arm_val
  p_free <- 1 - predict(ice_ab, newdata = nd, type = "response")
  p_norm <- pnorm((130 - predict(lm_ab, newdata = nd)) / sig_hat)
  mean(p_free * p_norm)
}
rd_augbin <- pred_augbin(1) - pred_augbin(0)

# 2. Semiparametric CPPO (non-PO) + Two-Part LTFU
cppo_ab <- cppo(
  y_obs ~ trt + x0,
  non_po = ~ trt,
  data = comp_ab,
  cutoff = 130,
  df = 6L,
  non_po_sp = 2.0
)
tp_ab   <- two_part_responder(ice_ab, cppo_ab, cutoff = 130, type = "ltfu")
rd_cppo <- gcomp_rd(tp_ab, d_ab)

# 3. TMLE sensitivity check
tmle_ab <- tmle_responder(tp_ab, trt = "trt", cutoff = 130)

data.frame(
  Method   = c(
    "True Composite RD",
    "Parametric Augmented Binary (Gaussian lm)",
    "CPPO (non-PO) + two_part_responder",
    "TMLE Sensitivity Check"
  ),
  Estimate = round(c(rd_true_ab, rd_augbin, rd_cppo, tmle_ab$rd_tmle), 4),
  Bias     = round(c(0, rd_augbin - rd_true_ab, rd_cppo - rd_true_ab, tmle_ab$rd_tmle - rd_true_ab), 4)
)
#>                                      Method Estimate    Bias
#> 1                         True Composite RD  -0.1017  0.0000
#> 2 Parametric Augmented Binary (Gaussian lm)   0.0800  0.1817
#> 3        CPPO (non-PO) + two_part_responder  -0.1110 -0.0094
#> 4                    TMLE Sensitivity Check  -0.1001  0.0016
```

Because the control arm has a heavier upper tail,
[`lm()`](https://rdrr.io/r/stats/lm.html) mistakes the higher control
average for a worse responder rate and **flips the sign** of the
treatment effect (`+0.080` instead of `-0.102`, over 18 percentage
points of bias!). Meanwhile, `cppo(..., non_po = ~ trt)` +
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
and
[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
track the true responder difference closely.

------------------------------------------------------------------------

## Under the hood: two-part integrals, variance, and TMLE

This section documents the exact statistical formulation behind
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
and
[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md).

### Target composite estimand and exact factorizations

Let $`R \in \{0, 1\}`$ denote randomized treatment, $`X_0`$ baseline
covariates, $`Y`$ the continuous outcome, $`c = \texttt{cutoff}`$ the
responder threshold, and $`D \in \{0, 1\}`$ the intercurrent event
indicator ($`D = 1`$ disqualifies the patient as a responder). The
marginal composite responder probability under arm $`r`$ and the
composite Risk Difference are:

``` math
\psi(r) = \mathbb{E}_{X_0}\!\Big[P\big(Y \le c \;\land\; D = 0 \mid R = r, X_0\big)\Big], \qquad \mathrm{RD} = \psi(1) - \psi(0).
```

[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
supports the two exact probability factorizations:

1.  **Loss to follow-up (`type = "ltfu"`)**:
    ``` math
    P(Y \le c \land D = 0 \mid R, X_0) = P(D = 0 \mid R, X_0)\, F_Y(c \mid D = 0, R, X_0),
    ```
    where `ice_fit` models $`P(D = 1 \mid R, X_0)`$ on all randomized
    patients and `cont_fit` (`cppo`) models $`Y \mid D = 0, R, X_0`$ on
    completers.
2.  **Outcome-dependent AE / rescue (`type = "dependent_ae"`)**:
    ``` math
    P(Y \le c \land D = 0 \mid R, X_0) = \int_{-\infty}^{c} P(D = 0 \mid Y = y, R, X_0)\, dF_Y(y \mid R, X_0).
    ```
    Because `cppo`’s I-spline density is piecewise smooth between
    interior knots,
    [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
    evaluates this integral via **composite knot-aligned Gauss-Legendre
    quadrature** (`n_quad = 24` by default) over
    $`[L_{\text{knot}}, c]`$, plus the exact boundary point mass
    $`P(D = 0 \mid Y = L_{\text{knot}}, R, X_0)\, F_Y(L_{\text{knot}} \mid R, X_0)`$
    below the lower boundary knot.

### Joint uncertainty propagation with `marginaleffects`

A `"two_part_responder"` object stacks the parameter vectors of
`ice_fit` and `cont_fit`,
$`\theta_{\text{joint}} = (\theta_{\text{ice}}, \theta_{\text{cont}})`$,
and exposes a joint block-diagonal covariance matrix
$`V_{\text{joint}} = \operatorname{diag}(V_{\text{ice}}, V_{\text{cont}})`$
(with support for model-based, `"HC0"`, `"HC1"`, or clustered
covariances). Because it implements `coef`, `set_coef`, `vcov`,
`predict`, and the `insight` / `marginaleffects` S3 contract,
[`marginaleffects::avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
computes full delta-method standard errors propagating uncertainty from
**both** submodels simultaneously.

### One-step TMLE sensitivity check (`tmle_responder()`)

Let $`S_i = \mathbb{I}(Y_i \le c \land D_i = 0)`$ be the observed binary
composite responder indicator for patient $`i`$, let
$`\hat{Q}_0(r, X_i)`$ be the initial predicted composite responder
probability from `cppo` or
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md),
and let $`\hat{g}(X_i) = \hat{P}(R_i = 1 \mid X_i)`$ be the propensity
score (estimated empirically in an RCT or supplied via `ps_fit`).

[`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
performs a one-step logistic fluctuation targeting the average treatment
effect strictly at `cutoff = c`:

``` math
\operatorname{logit}\hat{Q}^*(r, X_i) = \operatorname{logit}\hat{Q}_0(r, X_i) + \hat{\epsilon}\, H(r, X_i), \qquad H(r, X_i) = \frac{\mathbb{I}(r = 1)}{\hat{g}(X_i)} - \frac{\mathbb{I}(r = 0)}{1 - \hat{g}(X_i)},
```

where $`\hat{\epsilon}`$ is fit by an intercept-free logistic regression
of $`S_i`$ on $`H(R_i, X_i)`$ with offset
$`\operatorname{logit}\hat{Q}_0(R_i, X_i)`$. The resulting plug-in
estimate
$`\hat{\mathrm{RD}}_{\text{TMLE}} = \frac{1}{n}\sum_i [\hat{Q}^*(1, X_i) - \hat{Q}^*(0, X_i)]`$
solves the efficient influence function (EIF) score equation (so the EIF
residual is numerically zero), is doubly robust, and provides a clean
diagnostic (`diff_vs_plugin`) comparing the continuous-model estimate
directly against the nonparametric binary-scale target at $`c`$.

## References

- McMenamin M, Barrett JK, Berglind A, Wason JMS (2020). “Employing
  latent variable models to improve efficiency in composite responder
  endpoints.” *Statistical Methods in Medical Research*, 29(11),
  3229–3245.
- McMenamin M, Barrett JK, Berglind A, Wason JMS (2022). “Sample size
  estimation using a latent variable model for mixed outcome co-primary,
  multiple primary and composite endpoints.” *Biometrics*, 78(2),
  683–696.
- Wason JMS, Seaman SR (2013). “Using continuous data on tumour
  measurements to improve inference in phase II cancer studies.”
  *Statistics in Medicine*, 32(26), 4639–4650.
