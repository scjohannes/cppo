#' cppo: responder analyses that use the measured outcome
#'
#' For studies that need to report how many patients reach a target, such as an
#' HbA1c of 7.0 or lower: estimate it without throwing away the measured values.
#'
#' The main fitting functions are [cppo()] (penalized likelihood and Laplace
#' REML) and [bcppo()] (Bayesian Hamiltonian Monte Carlo via `stanli`, with
#' priors set by [bcppo_priors()]). Both fit the same continuous partial
#' proportional odds model. [cens_y()] describes outcomes with detection limits,
#' and [two_part_responder()] handles composite endpoints. All examples use
#' [diabetes_trial].
#'
#' Start with `vignette("cppo")`. `browseVignettes("cppo")` lists the other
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
