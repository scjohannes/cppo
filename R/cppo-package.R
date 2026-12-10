#' cppo: responder analyses that use the measured outcome
#'
#' Estimate how many patients reach a target, such as an HbA1c of 7.0 or lower,
#' without throwing away the measured values.
#'
#' The main function is [cppo()]. [cens_y()] describes outcomes with detection
#' limits, [two_part_responder()] handles composite endpoints, and
#' [tmle_responder()] checks a model against the observed responders. All
#' examples use [diabetes_trial].
#'
#' Start with `vignette("cppo")`, also at <https://scjohannes.github.io/cppo/>. `browseVignettes("cppo")` lists the other
#' articles, which are also at <https://scjohannes.github.io/cppo/>.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib cppo, .registration = TRUE
#' @importFrom rlang abort inform warn
#' @importFrom splines splineDesign
#' @importFrom stats coef df.residual fitted formula logLik model.frame nobs
#'   predict terms vcov
## usethis namespace: end
NULL
