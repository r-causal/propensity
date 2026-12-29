#' @title propensity: A Toolkit for Calculating and Working with Propensity Scores
#'
#' @description
#' propensity provides tools for propensity score analysis in causal inference.
#' Calculate propensity score weights for a variety of causal estimands, handle
#' extreme propensity scores and weights through trimming and truncation,
#' recalibrate estimated treatment probabilities, and estimate causal effects
#' with inverse probability weighting. The package supports binary,
#' categorical, and continuous exposures. For a continuous exposure, [wt_ate()]
#' and [wt_cens()] build weights from estimated densities of the exposure; see
#' [dens_normal()] for the density families available.
#'
#' @section Weight functions:
#' Calculate propensity score weights for different causal estimands:
#' * [wt_ate()]: Average treatment effect (ATE) weights, including
#'   density-ratio weights for a continuous exposure
#' * [wt_att()]: Average treatment effect on the treated (ATT) weights
#' * [wt_atu()]: Average treatment effect on the untreated (ATU) weights
#'   (`wt_atc()` is an alias)
#' * [wt_atm()]: Average treatment effect for the evenly matchable (ATM) weights
#' * [wt_ato()]: Average treatment effect for the overlap population (ATO) weights
#' * [wt_entropy()]: Entropy weights for the entropy-tilted population
#' * [wt_cens()]: Censoring weights, for a binary or continuous variable
#' * [wt_trunc()]: Truncate extreme weights after they are calculated
#' * [wt_trunc_sensitivity()]: Tabulate truncated weights over a grid of bounds
#' * [wt_joint()], [joint_wt_models()]: Product weights for a joint
#'   intervention on two treatments, and the record of the two treatment models
#'   that [ipw()] estimates them from
#' * [ps_tilt()]: The tilting function that defines an estimand's target
#'   population
#'
#' @section Propensity score modifications:
#' Modify propensity scores before calculating weights:
#' * [ps_trim()]: Trim observations with extreme propensity scores, or trim a
#'   model of a continuous exposure on its conditional density
#' * [ps_trunc()]: Truncate (winsorize) extreme propensity scores
#' * [ps_calibrate()]: Recalibrate estimated treatment probabilities with
#'   logistic or isotonic regression; assess covariate balance and the
#'   resulting weights separately
#' * [ps_refit()]: Re-estimate the propensity score model after trimming
#'
#' @section Continuous exposures:
#' * [dens_normal()], [dens_laplace()], [dens_t()], [dens_kernel()],
#'   [dens_fn()]: The conditional density family that continuous weights are
#'   built from
#' * [density_meta()], [exposure_type()], [numerator_model()]: Read what a set
#'   of weights was built from
#'
#' @section Estimation:
#' * [ipw()]: Inverse probability weighted estimator with variance estimation
#'   that accounts for propensity score estimation uncertainty
#' * [pool_ipw()]: Pool [ipw()] results across multiply imputed datasets
#'
#' @section PSW class:
#' The [psw()] class represents propensity score weights with metadata about
#' the estimand and modifications applied:
#' * [psw()], [as_psw()], [is_psw()]: Create and test propensity score weights
#' * [estimand()]: Query the causal estimand
#' * [is_stabilized()]: Check if weights are stabilized
#'
#' @seealso
#' * `vignette("propensity")` for a getting started guide
#' * The [package website](https://r-causal.github.io/propensity/) for
#'   full documentation
#'
"_PACKAGE"

## usethis namespace: start
#' @importFrom deli estimate
#' @importFrom deli MEstimator
#' @importFrom stats median
#' @importFrom stats plogis
#' @importFrom stats qlogis
#' @importFrom stats quantile
#' @importFrom stats uniroot
#' @importFrom tibble tibble
## usethis namespace: end
NULL
