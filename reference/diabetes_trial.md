# A simulated diabetes trial

A fictional randomized trial comparing a new glucose-lowering drug with
control in 500 patients from 20 hospitals. It is used in all examples
and articles. Each outcome was designed to raise one analysis problem.

## Usage

``` r
diabetes_trial
```

## Format

A data frame with 500 rows and 9 columns:

- site:

  Hospital, `S01` to `S20`, with 25 patients each.

- arm:

  Randomized treatment, `control` or `drug`.

- age:

  Age in years.

- baseline:

  HbA1c before treatment (%).

- hba1c:

  HbA1c at 24 weeks (%). Target: 7.0 or lower. The odds ratio for
  treatment is nearly the same at every cutoff.

- glucose:

  Fasting glucose at 24 weeks (mmol/L). Target: 7.0 or lower. The drug
  only lowers high values, so its odds ratio grows with the cutoff.

- uacr:

  Urine albumin-to-creatinine ratio at 24 weeks (mg/g), as text because
  the analyzer reports `"<5"` and `">300"` outside its range. Target: 30
  or lower.

- rescue:

  1 if the patient needed rescue medication, 0 otherwise. More common on
  control and with a high baseline.

- hypo:

  1 if the patient had a hypoglycemic event, 0 otherwise. More common on
  the drug and when HbA1c is low.

## Source

Simulated by `data-raw/diabetes_trial.R` in the package repository.

## Details

Because the data are simulated, the true population-average effects are
known (rounded to one decimal). They are useful for judging an analysis.

|                                     |         |       |             |
|-------------------------------------|---------|-------|-------------|
| Endpoint                            | Control | Drug  | Difference  |
| HbA1c 7.0 or lower                  | 24.5%   | 37.3% | 12.8 points |
| Glucose 7.0 or lower                | 20.4%   | 32.5% | 12.0 points |
| UACR 30 or lower                    | 58.4%   | 68.8% | 10.4 points |
| HbA1c 7.0 or lower, no rescue       | 20.0%   | 34.3% | 14.3 points |
| HbA1c 7.0 or lower, no hypoglycemia | 21.2%   | 27.5% | 6.3 points  |

## Examples

``` r
head(diabetes_trial)
#>   site     arm age baseline hba1c glucose  uacr rescue hypo
#> 1  S01 control  73     7.99  6.49    5.88    <5      0    0
#> 2  S01 control  56     7.62  7.67    6.26  26.9      1    0
#> 3  S01 control  55     7.63  7.53    7.79  39.8      0    0
#> 4  S01    drug  70     9.67  6.46    7.49  24.3      0    0
#> 5  S01 control  51    12.00  9.95    9.26 141.3      0    0
#> 6  S01    drug  58     7.44  6.84    7.38  21.7      0    0

# Observed response rates
with(diabetes_trial, tapply(hba1c <= 7, arm, mean))
#> control    drug 
#>   0.240   0.364 
```
