#' A simulated diabetes trial
#'
#' A fictional randomized trial comparing a new glucose-lowering drug with
#' control in 500 patients from 20 hospitals. It is used in all examples and
#' articles. Each outcome was designed to raise one analysis problem.
#'
#' @format A data frame with 500 rows and 9 columns:
#' \describe{
#'   \item{site}{Hospital, `S01` to `S20`, with 25 patients each.}
#'   \item{arm}{Randomized treatment, `control` or `drug`.}
#'   \item{age}{Age in years.}
#'   \item{baseline}{HbA1c before treatment (%).}
#'   \item{hba1c}{HbA1c at 24 weeks (%). Target: 7.0 or lower. The odds ratio
#'     for treatment is nearly the same at every cutoff.}
#'   \item{glucose}{Fasting glucose at 24 weeks (mmol/L). Target: 7.0 or lower.
#'     The drug only lowers high values, so its odds ratio grows with the
#'     cutoff.}
#'   \item{uacr}{Urine albumin-to-creatinine ratio at 24 weeks (mg/g), as text
#'     because the analyzer reports `"<5"` and `">300"` outside its range.
#'     Target: 30 or lower.}
#'   \item{rescue}{1 if the patient needed rescue medication, 0 otherwise. More
#'     common on control and with a high baseline.}
#'   \item{hypo}{1 if the patient had a hypoglycemic event, 0 otherwise. More
#'     common on the drug and when HbA1c is low.}
#' }
#'
#' @details
#' Because the data are simulated, the true population-average effects are
#' known (rounded to one decimal). They are useful for judging an analysis.
#'
#' | Endpoint | Control | Drug | Difference |
#' |:--|--:|--:|--:|
#' | HbA1c 7.0 or lower | 24.5% | 37.3% | 12.8 points |
#' | Glucose 7.0 or lower | 20.4% | 32.5% | 12.0 points |
#' | UACR 30 or lower | 58.4% | 68.8% | 10.4 points |
#' | HbA1c 7.0 or lower, no rescue | 20.0% | 34.3% | 14.3 points |
#' | HbA1c 7.0 or lower, no hypoglycemia | 21.2% | 27.5% | 6.3 points |
#'
#' @source Simulated by `data-raw/diabetes_trial.R` in the package repository.
#' @examples
#' head(diabetes_trial)
#'
#' # Observed response rates
#' with(diabetes_trial, tapply(hba1c <= 7, arm, mean))
"diabetes_trial"
