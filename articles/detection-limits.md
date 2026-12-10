# Detection limits, ranges and rounding

Laboratory results are not always numbers. An analyzer that cannot
measure below 5 reports “\<5”. A questionnaire offers “10 to 20”. A
device rounds to the nearest whole number.

Such results are not missing. “\<5” tells you a good deal, especially if
your target is 30. Statisticians call them *censored*. This page shows
how to pass them to `cppo` exactly as they are. It assumes you have read
[Get started with
cppo](https://scjohannes.github.io/cppo/articles/cppo.md).

## A result with detection limits

The example trial measured the urine albumin-to-creatinine ratio (UACR),
a marker of kidney damage. The target is 30 mg/g or lower. The analyzer
works between 5 and 300, so the column arrives as text:

``` r

library(cppo)
library(marginaleffects)

head(diabetes_trial$uacr, 12)
#>  [1] "<5"    "26.9"  "39.8"  "24.3"  "141.3" "21.7"  "23.9"  "25.4"  "23.7"  "10.9" 
#> [11] "82.4"  "15.6"
```

55 patients are below the lower limit and 8 above the upper one.

`cppo` describes each result by the lowest and the highest value it
could stand for:

| Result            | Lower  | Upper |
|-------------------|--------|-------|
| 23.4              | 23.4   | 23.4  |
| \<5               | `-Inf` | 5     |
| \>300             | 300    | `Inf` |
| between 10 and 20 | 10     | 20    |

So we need two columns. One line turns the text into numbers, with `NA`
for anything that is not one. The other two fill in the limits:

``` r

trial <- diabetes_trial
value <- suppressWarnings(as.numeric(trial$uacr))

trial$lower <- ifelse(trial$uacr == "<5", -Inf, ifelse(trial$uacr == ">300", 300, value))
trial$upper <- ifelse(trial$uacr == "<5", 5, ifelse(trial$uacr == ">300", Inf, value))

head(trial[c("uacr", "lower", "upper")], 12)
#>     uacr lower upper
#> 1     <5  -Inf   5.0
#> 2   26.9  26.9  26.9
#> 3   39.8  39.8  39.8
#> 4   24.3  24.3  24.3
#> 5  141.3 141.3 141.3
#> 6   21.7  21.7  21.7
#> 7   23.9  23.9  23.9
#> 8   25.4  25.4  25.4
#> 9   23.7  23.7  23.7
#> 10  10.9  10.9  10.9
#> 11  82.4  82.4  82.4
#> 12  15.6  15.6  15.6
```

Wrap the two columns in
[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) and
use them as the outcome. Everything else stays the same:

``` r

fit <- cppo(cens_y(lower, upper) ~ arm + baseline, data = trial, cutoff = 30)

avg_comparisons(fit, variables = "arm")
#> 
#>  Estimate Std. Error    z Pr(>|z|)   S  2.5 % 97.5 %
#>    0.0898     0.0339 2.65  0.00804 7.0 0.0234  0.156
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
```

UACR is strongly skewed, yet we did not take logarithms. There is no
need. `cppo` works out the shape of the distribution by itself, and the
response rates would be practically the same on the log scale.

## Why not just plug in a number?

Two shortcuts are common: replace “\<5” by a number such as 2.5, or drop
those patients. Compare them with the proper analysis:

``` r

rd <- function(fit) {
  a <- avg_comparisons(fit, variables = "arm")
  p <- avg_predictions(fit, variables = "arm")
  data.frame(control = p$estimate[1], drug = p$estimate[2],
             difference = a$estimate, se = a$std.error)
}

trial$plugged <- ifelse(trial$uacr == "<5", 2.5, ifelse(trial$uacr == ">300", 600, value))
measured <- subset(trial, is.finite(lower) & is.finite(upper))

rbind(
  "as censored" = rd(fit),
  "plug in 2.5 and 600" = rd(cppo(plugged ~ arm + baseline, data = trial, cutoff = 30)),
  "drop them" = rd(cppo(lower ~ arm + baseline, data = measured, cutoff = 30))
)
#>                     control  drug difference      se
#> as censored          0.6052 0.695    0.08982 0.03389
#> plug in 2.5 and 600  0.6119 0.701    0.08906 0.03360
#> drop them            0.5615 0.666    0.10446 0.03771
```

**Dropping patients is the real mistake.** Most of those we dropped had
reached the target, so the estimated response rate falls by 3 to 4
points in both arms. If a drug moved many patients below the detection
limit, dropping them would hide its best results.

**Plugging in a number does little harm here**, because the target is
far from either limit and the model cares mostly about the *order* of
the values. It is not harmless in general. The closer the target is to
the limit, and the more patients are beyond it, the more the invented
value matters. It matters most for means, where 600 and 1200 are very
different guesses. Since the proper analysis takes two extra lines,
there is little reason to take the risk.

## What you can and cannot ask

Below 5 and above 300 the data only say how many patients there are, not
where they lie. So the model cannot say either.

- **Response rates** are fine for any cutoff from 5 to 300. Beyond the
  limits the curve is flat: if you ask for the chance of being below 4,
  you get the answer for 5, without a warning. Do not set a `cutoff`
  outside the measurable range.
- **Medians and other percentiles** are available if they fall in the
  measurable range. Otherwise you get `NA` and a warning:

``` r

patient <- data.frame(arm = c("control", "drug"), baseline = 8)
predict(fit, newdata = patient, type = "quantile", probs = c(0.05, 0.5))
#>      q0.05 q0.50
#> [1,]    NA 21.88
#> [2,]    NA 16.69
```

- **Means** count everyone beyond a limit as being *at* the limit. The
  result is the mean of a UACR that is capped at 5 and 300. Say so if
  you report it, or prefer the median.

## Ranges

Ranges work in the same way. Suppose HbA1c had only been recorded in
bands: 6.0 or lower, above 6.0 to 6.5, and so on.

``` r

breaks <- c(-Inf, 6, 6.5, 7, 7.5, 8, 9, 10, Inf)
band <- findInterval(trial$hba1c, breaks, left.open = TRUE)
trial$band_lower <- breaks[band]
trial$band_upper <- breaks[band + 1]

fit_bands <- cppo(cens_y(band_lower, band_upper) ~ arm + baseline, data = trial, cutoff = 7)
rd(fit_bands)
#>   control   drug difference      se
#> 1   0.226 0.3735     0.1475 0.03106
rd(cppo(hba1c ~ arm + baseline, data = trial, cutoff = 7))
#>   control   drug difference      se
#> 1   0.227 0.3668     0.1399 0.03015
```

The second result uses the exact values. Very little is lost by having
only the bands, as long as the target is one of the band limits. You can
mix exact values, ranges and detection limits freely in the same column.

## Rounded values

Almost every measurement is rounded. With many distinct values, such as
HbA1c with two decimals, you can forget about it. Two situations need
care.

**The target itself is a possible value.** If HbA1c is reported to one
decimal, a patient at 7.04 is recorded as 7.0 and counts as having
reached the target. In terms of the true value, “7.0 or lower” has
become “below 7.05”. Tell the model so by putting the cutoff halfway to
the next possible value:

``` r

trial$one_decimal <- round(trial$hba1c, 1)

with(trial, tapply(one_decimal <= 7, arm, mean)) # observed
#> control    drug 
#>   0.260   0.388

rd(cppo(one_decimal ~ arm + baseline, data = trial, cutoff = 7))
#>   control   drug difference      se
#> 1  0.2254 0.3637     0.1383 0.03003
rd(cppo(one_decimal ~ arm + baseline, data = trial, cutoff = 7.05))
#>   control   drug difference     se
#> 1  0.2503 0.3953      0.145 0.0314
```

The second model answers the question as patients were actually
classified.

**The rounding is coarse.** With whole numbers, most patients share a
handful of values. Treating these as exact no longer works. Give the
model the range that each number stands for:

``` r

trial$whole <- round(trial$hba1c)

with(trial, tapply(whole <= 7, arm, mean)) # observed
#> control    drug 
#>   0.468   0.640

rd(cppo(whole ~ arm + baseline, data = trial, cutoff = 7.5))
#>   control   drug difference     se
#> 1  0.4357 0.5711     0.1354 0.0346
rd(cppo(cens_y(whole - 0.5, whole + 0.5) ~ arm + baseline, data = trial, cutoff = 7.5))
#>   control   drug difference      se
#> 1  0.4651 0.6412     0.1761 0.03777
```

The first model misses the observed response rates badly. The second one
reproduces them. As a rule of thumb, use ranges when there are fewer
than about 20 distinct values. When there are only a handful, an ordinal
model such as [`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) is
the more natural choice.

Rounding the other way, always down or always up, needs a different
range. Age in completed years, for example, runs from `age` to
`age + 1`.

## Missing outcomes are something else

[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) is
for outcomes about which you know *something*. A patient who never came
back is missing.
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) drops
patients with missing values without a message, as
[`glm()`](https://rdrr.io/r/stats/glm.html) does. Compare `nobs(fit)`
with the number of patients you randomized, and plan for missing data as
you would for any other analysis.

If dropout counts as treatment failure in your study, it is part of the
endpoint. See [Composite
endpoints](https://scjohannes.github.io/cppo/articles/composite-endpoints.md).

There is also one assumption. The limits must belong to the measurement,
not to the patient. A fixed detection limit satisfies this. So do limits
that differ between laboratories. A measurement that was *stopped early
because the patient was doing badly* does not.

## Good to know

- If the column already exists as a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) or
  [`rms::Ocens()`](https://rdrr.io/pkg/rms/man/Ocens.html) object, you
  can use it directly as the outcome.
- Different limits for different patients are fine. Each row has its own
  `lower` and `upper`.
- `window`, described in [When the effect differs across
  cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.html#look-only-near-the-target),
  applies the same idea on purpose: it treats values far from the target
  as censored.
- The likelihood for each type of result is given in [Model and
  likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md).
