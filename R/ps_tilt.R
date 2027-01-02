# The estimand tilting function h and its exported interface. Everywhere the
# package needs a tilt it reads it from here: the binary and categorical weight
# formulas in R/weights.R, and the weight closures and marginal-mean rows of the
# M-estimation psi builders in R/ipw-psi.R.
#
# `ps_tilt_binary()` and `ps_tilt_categorical()` are the arithmetic and validate
# nothing. The psi builders evaluate them once per solver step on propensity
# scores the solver is free to push to exactly zero or one, so the checking
# `ps_tilt()` performs for a user belongs at the exported surface rather than in
# the arithmetic.
#
# The tilts of a continuous exposure are read from fitted conditional means and
# the exposure, through the dose range, the marginal moments, and the tilt
# integral the overlap weights of R/weights.R and R/tilt-continuous.R use.

#' Propensity score tilting functions
#'
#' @description
#' Every estimand this package supports targets a population whose covariate
#' distribution is the study population reweighted by a tilting function
#' \eqn{h} of the propensity score. `ps_tilt()` evaluates \eqn{h} at each
#' observation's propensity score, or, for a continuous exposure, at each
#' observation's fitted conditional mean.
#'
#' The tilt is the numerator of every weight: a weight is \eqn{h} divided by the
#' propensity score of the exposure level the unit actually received, or by the
#' conditional density of the dose it received. It is also what standardizes a
#' g-computation estimate to a target population, which for `"atm"`, `"ato"`,
#' and `"entropy"` is the only route to the estimand, since those populations
#' are not subsets of the rows and cannot be reached by filtering.
#'
#' @details
#' # Tilting functions
#'
#' For a binary exposure with propensity score \eqn{e = P(Z = \text{focal} \mid
#' X)}:
#'
#' | estimand | \eqn{h(e)} | target population |
#' | --- | --- | --- |
#' | `"ate"` | \eqn{1} | everyone |
#' | `"att"` | \eqn{e} | the focal group |
#' | `"atu"` | \eqn{1 - e} | the reference group |
#' | `"atm"` | \eqn{\min(e, 1 - e)} | the evenly matchable |
#' | `"ato"` | \eqn{e(1 - e)} | the overlap population |
#' | `"entropy"` | \eqn{-e \log(e) - (1 - e) \log(1 - e)} | the entropy-tilted population |
#'
#' For a categorical exposure with propensity score vector \eqn{(e_1, \ldots,
#' e_K)} and focal level \eqn{f}: `"ate"` is \eqn{1}, `"att"` is \eqn{e_f},
#' `"atu"` is \eqn{1 - e_f}, `"atm"` is \eqn{\min_k e_k}, `"ato"` is
#' \eqn{(\sum_k 1 / e_k)^{-1}}, and `"entropy"` is \eqn{-\sum_k e_k \log(e_k)}.
#'
#' Stabilization and censoring weights are not tilts. Stabilization multiplies a
#' weight by a marginal quantity that does not depend on the covariates, and
#' `wt_cens()` gives each uncensored unit the reciprocal of its probability of
#' remaining uncensored and each censored unit a weight of 0, so neither has an
#' entry here.
#'
#' # Continuous exposures
#'
#' For a continuous exposure \eqn{A}, `.propensity` is a model of its
#' conditional mean, a [stats::lm()], a gaussian [stats::glm()], a
#' `MASS::rlm()`, or a gaussian `mgcv::gam()`, or the fitted means such a model
#' reports, with the exposure itself as `.exposure`. A numeric `.propensity`
#' without `.exposure` is read as the propensity scores of a binary exposure.
#' With `.exposure`, the type of the exposure decides the route. Under
#' `exposure_type = "auto"`, `ps_tilt()` detects that type as the weight
#' functions do, which reads a dose with fewer distinct values than a fifth of
#' its length as categorical; such a dose needs `exposure_type = "continuous"`.
#' An exposure detected as binary or categorical is refused with an error of
#' class `propensity_tilt_exposure_error`, since those tilts read no exposure. A
#' model's exposure is read off its response unless `.exposure` supplies it.
#'
#' With \eqn{f(a \mid x)} the conditional density of the dose and \eqn{f(a)} its
#' marginal density, each read as the weight functions read them under
#' `.density`, `.sigma`, and `numerator`, three tilts are defined:
#'
#' | estimand | tilt | target population |
#' | --- | --- | --- |
#' | `"ate"` | \eqn{1} | everyone |
#' | `"ato"` | \eqn{h(x) = 1 / \int_{q_{lo}}^{q_{hi}} f(a)^2 / f(a \mid x) \, da} | the covariate overlap population |
#' | `"dose_overlap"` | \eqn{T(a, x) = f(a \mid x) f(a) / (f(a \mid x) + f(a))} | a different population at each dose |
#'
#' The other estimands are refused for a continuous exposure, and
#' `"dose_overlap"` is refused for a binary or categorical one, each with an
#' error of class `propensity_unknown_estimand_error`.
#'
#' The `"ato"` tilt integrates over the dose range [wt_ato()] reads, from the
#' `alpha` to the `1 - alpha` quantile of the exposure, and reports that range
#' in a message of class `propensity_tilt_dose_range_message`. It is a function
#' of the covariates alone, so it carries no indicator of the range: a unit
#' whose own dose falls outside the range keeps its tilt. The tilt can be far
#' smaller than the smallest positive double, so it is returned relative to its
#' largest value in the sample, and the largest tilt is exactly 1. A weighted
#' mean does not depend on that scale. A kernel density is refused, as in
#' [wt_ato()], and with `numerator = "integrated"` the marginal density inside
#' the integral is the exact average of the conditional densities.
#'
#' The `"dose_overlap"` tilt is read at each unit's own dose, or, with
#' `.at = a0`, at the dose `a0` for every unit. The population it describes is
#' different at every dose, so a g-computation estimate of the mean outcome at
#' `a0` is standardized by the tilt at `a0`, and a difference between two such
#' means, or a slope, mixes the effect of the dose with the change in population
#' between the two doses. The tilt also adjusts for the covariates only in part.
#' The population at a dose is between the study population and the units who
#' received that dose: about halfway when the covariates predict little of the
#' dose, and closer to the units who received it when they predict more. A curve
#' of these means is therefore usually between the curve for the `"ato"` tilt
#' and the unadjusted curve. Under the [wt_dose_overlap()] weights the
#' covariates are still associated with the dose, so a weighted correlation or a
#' balance table will report imbalance that is there by design and is not a
#' fault.
#'
#' With a kernel density, `.at` reads each unit's conditional density at `a0`,
#' and for most units the standardized distance from its fitted mean to `a0` is
#' not one of the residuals the kernel was fit on. Under
#' `numerator = "integrated"`, the marginal density at `a0` is the average of
#' the conditional densities there, taken exactly.
#'
#' Each tilt is the numerator of the weight of its estimand. For `"ate"` and
#' `"dose_overlap"` the weight is the tilt divided by the conditional density of
#' the received dose \eqn{A}, and the `"ato"` weight also reads the marginal
#' density and the dose range:
#'
#' * [wt_ate()] with `stabilize = FALSE` is \eqn{1 / f(A \mid x)}, the `"ate"`
#'   tilt over the conditional density;
#' * [wt_dose_overlap()] is the `"dose_overlap"` tilt at the unit's own dose
#'   over \eqn{f(A \mid x)};
#' * [wt_ato()] is \eqn{c \, h(x) f(A) / f(A \mid x)} for a unit whose dose is
#'   inside the range, for one constant \eqn{c}, and 0 for a unit outside it.
#'   The marginal density \eqn{f(A)} is part of the weight rather than a
#'   stabilization, and \eqn{c} comes from the weights being taken relative to
#'   the largest tilt inside the range rather than in the whole sample.
#'
#' A unit with no fitted mean has a missing tilt. A unit with a fitted mean and
#' a missing exposure has an `"ate"` tilt, an `"ato"` tilt, and a
#' `"dose_overlap"` tilt at `.at`, but no `"dose_overlap"` tilt at its own
#' dose. The dose range, the marginal density, and the scale of
#' the conditional density are read over the units that have both.
#'
#' # Standardizing model predictions
#'
#' A g-computation estimate averages an outcome model's per-row counterfactual
#' predictions, and where those predictions vary from row to row it is the
#' weights of that average that standardize the estimate to a target population.
#' The tilt is those weights, which is what the second example below supplies by
#' hand. An average taken with equal weight standardizes a covariate-adjusted
#' outcome model to the whole sample, so such a model targets the ATE however its
#' own fitting weights were built: fit for a non-`"ate"` estimand and averaged
#' that way, it reports the full-sample contrast rather than the one it was
#' weighted for. Tools that average per-row model predictions, such as the
#' `avg_comparisons()` function in the marginaleffects package, average with
#' equal weight unless they are told otherwise, and the remedy is to hand them
#' the tilt as the weights of the average: `ps_tilt(ps, "att")` for a binary
#' exposure and `ps_tilt(ps, "att", .focal_level = "b")` for a categorical one.
#'
#' The requirement is easy to miss because an outcome model saturated in the
#' exposure hides it. Such a model predicts one value per exposure level, so
#' every average of its predictions returns the same contrast, and there the
#' estimand is settled by the weights the model was fit with rather than by the
#' weights of the average: a model fit with [wt_att()] weights reports the ATT
#' whether the average is taken with equal weight or with the tilt. The two
#' averages come apart at the first covariate the outcome model adjusts for,
#' where the predictions vary from row to row and the weights the average is
#' taken under are what decides the population the estimate describes.
#'
#' # Propensity score range
#'
#' Every propensity score in `.propensity` must lie strictly inside
#' \eqn{(0, 1)}, the same requirement [wt_ate()] and the rest of the weight
#' family impose before they tilt. The bound holds for a matrix or data frame
#' `.propensity` entry by entry, and each row must sum to one on top of it. A
#' fitted model that separates the exposure can return a probability of exactly
#' zero or one; those scores have no weight to divide and are rejected here
#' rather than tilted.
#'
#' A missing propensity score gives a missing tilt under every estimand,
#' `"ate"` included, so an observation whose propensity score is unknown never
#' counts toward a tilted mean. A numeric `.propensity` propagates `NA` position
#' by position, and a matrix `.propensity` gives `NA` for any row holding one: a
#' probability vector with a missing entry is not one this can tilt on,
#' whichever level the tilt reads.
#'
#' # Fitted models
#'
#' `.propensity` can be the fitted propensity score model instead of the scores
#' it reports. A binomial [stats::glm()] and a two-level `nnet::multinom()`
#' report one score per unit and are tilted as a vector; a `nnet::multinom()` of
#' three or more levels reports one column per level and is tilted as a matrix,
#' with `.focal_level` naming the column `"att"` and `"atu"` read. Those are the
#' shapes `predict(fit, type = "response")` and `fitted(fit)` give, and tilting
#' a fit tilts exactly what tilting those values would. A binary or categorical
#' tilt reads no exposure, so nothing but the scores is taken off the model. A
#' continuous tilt reads the exposure for the marginal density and the dose
#' range, so a model of a dose gives its fitted means and, unless `.exposure`
#' supplies it, the exposure on its response.
#'
#' # Modified propensity scores
#'
#' `ps_tilt()` takes plain propensity scores. A score modified by [ps_trim()],
#' [ps_trunc()], or [ps_calibrate()] carries a class of its own and has no
#' method here; pass the scores underneath it, with `as.numeric(x)` for a binary
#' exposure or `as.matrix(x)` for a categorical one. Units [ps_trim()] set to
#' `NA` stay `NA` through that extraction and take an `NA` tilt.
#'
#' @param .propensity Propensity scores. A numeric vector of
#'   \eqn{P(Z = \text{focal} \mid X)} for a binary exposure, or a matrix or data
#'   frame with one column per exposure level, named for that level, for a
#'   categorical exposure. A data frame holding a `.pred_class` column, which a
#'   fitted tidymodels classification model returns when no prediction type is
#'   named, carries predicted levels rather than probabilities and is refused
#'   with an error of class `propensity_df_class_column_error`. For a continuous
#'   exposure, a numeric vector of fitted conditional means, with the exposure
#'   as `.exposure`, or the fitted model of the conditional mean; see
#'   **Continuous exposures** in Details.
#' @param estimand For a binary or categorical exposure, one of `"ate"`,
#'   `"att"`, `"atu"`, `"atm"`, `"ato"`, or `"entropy"`. For a continuous
#'   exposure, one of `"ate"`, `"ato"`, or `"dose_overlap"`.
#' @param ... These dots are for future extensions and must be empty.
#' @param .focal_level The exposure level the `"att"` and `"atu"` tilts target,
#'   matched against the column names of `.propensity`. A column named for the
#'   level exactly wins; failing that, a `.pred_` prefix is stripped, so
#'   `.pred_a` matches the level `a`. Required for those two estimands with a
#'   categorical `.propensity`, and accepted nowhere else: a numeric
#'   `.propensity` is already the probability of the focal level, and the
#'   remaining tilts treat every level alike.
#' @param .exposure The continuous exposure, for a numeric `.propensity` of
#'   fitted conditional means. Optional with a fitted model, whose response is
#'   read otherwise. The binary and categorical tilts read no exposure, so a
#'   binary or categorical `.exposure`, or any `.exposure` with a matrix or data
#'   frame `.propensity` or a model of a binary or categorical exposure, is
#'   refused with an error of class `propensity_tilt_exposure_error`.
#' @param .sigma The residual scale of the conditional density of a continuous
#'   exposure, as in [wt_ate()]: a single number, or one for each observation.
#'   Estimated from the residuals of `.exposure` around the fitted means when
#'   not supplied. Refused for a binary or categorical exposure.
#' @param .density The family of the conditional density of a continuous
#'   exposure, as in [wt_ate()]. Any family other than the default normal one is
#'   refused for a binary or categorical exposure, and `"kernel"` is refused for
#'   the `"ato"` tilt.
#' @param exposure_type `"auto"`, the default, detects the type of `.exposure`
#'   as the weight functions do. `"continuous"` reads it as continuous whatever
#'   its number of distinct values, and needs `.exposure` or a model of a dose.
#' @param numerator How the marginal density of a continuous exposure is read,
#'   `"marginal"` or `"integrated"`, as in [wt_ate()]. `"integrated"` is
#'   refused for a binary or categorical exposure, and for the `"ato"` tilt
#'   with `alpha = 0`, as [wt_ato()] refuses it.
#' @param alpha For the `"ato"` tilt of a continuous exposure, the trimming
#'   level of the dose range the tilt integrates over, as in [wt_ato()]: a
#'   single number at least 0 and less than 0.5, where 0 integrates over every
#'   dose. The default is 0.01. Any value other than the default is refused for
#'   the other tilts, which read no dose range, with an error of class
#'   `propensity_tilt_alpha_error`.
#' @param .at For the `"dose_overlap"` tilt, a single finite dose at which the
#'   tilt is read for every unit. `NULL`, the default, reads each unit's tilt at
#'   its own dose. Refused for every other tilt, and when it is not one finite
#'   number, with an error of class `propensity_tilt_at_error`.
#' @param ps `r lifecycle::badge("deprecated")` Use `.propensity` instead. A
#'   call that names `ps` must name the arguments after it as well, since a
#'   positional argument binds to `.propensity`.
#'
#' @return A plain double vector, unnamed, with one element per observation: the
#'   length of `.propensity` for the numeric method, and the number of rows of
#'   `.propensity` for the matrix and data frame methods.
#'
#' @seealso [wt_ate()] and the rest of the weight family, which divide the tilt
#'   by the propensity score of the received exposure level, or by the
#'   conditional density of the received dose.
#'
#' @examples
#' set.seed(1)
#' n <- 500
#' x <- rnorm(n)
#' z <- rbinom(n, 1, plogis(0.6 * x))
#' y <- rbinom(n, 1, plogis(-0.5 + 0.8 * z + x))
#' sim <- data.frame(x = x, z = z, y = y)
#' ps <- unname(
#'   predict(glm(z ~ x, data = sim, family = binomial()), type = "response")
#' )
#'
#' # a weight is the tilt over the propensity of the received exposure level
#' received <- z * ps + (1 - z) * (1 - ps)
#' all.equal(
#'   as.numeric(wt_ato(ps, z, exposure_type = "binary")),
#'   ps_tilt(ps, "ato") / received
#' )
#'
#' # tilted g-computation: standardize counterfactual predictions to the
#' # overlap population with an h-weighted mean, no weights in the outcome model
#' fit <- glm(y ~ z * x, data = sim, family = binomial())
#' m1 <- predict(fit, transform(sim, z = 1), type = "response")
#' m0 <- predict(fit, transform(sim, z = 0), type = "response")
#'
#' h <- ps_tilt(ps, "ato")
#' weighted.mean(m1, h) - weighted.mean(m0, h)
#'
#' # the same predictions standardized to everyone give the ATE instead
#' mean(m1) - mean(m0)
#'
#' # the tilt of the scores a fitted model reports
#' ps_tilt(glm(z ~ x, data = sim, family = binomial()), "ato")
#'
#' if (rlang::is_installed("nnet")) {
#'   sim$trt <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
#'   multinomial_fit <- nnet::multinom(trt ~ x, data = sim, trace = FALSE)
#'   head(ps_tilt(multinomial_fit, "att", .focal_level = "b"))
#' }
#'
#' # a continuous exposure: the tilts of a model of the dose
#' dose <- 0.5 * x + rnorm(n)
#' outcome <- 1 + 0.3 * dose + x + 0.2 * dose * x + rnorm(n)
#' doses <- data.frame(x = x, dose = dose, outcome = outcome)
#' dose_model <- lm(dose ~ x, data = doses)
#' outcome_model <- lm(outcome ~ dose * x, data = doses)
#'
#' # the mean outcome at a dose of 1 and at a dose of 0, standardized to the
#' # covariate overlap population, which is the same at every dose
#' h <- ps_tilt(dose_model, "ato")
#' m1 <- predict(outcome_model, transform(doses, dose = 1))
#' m0 <- predict(outcome_model, transform(doses, dose = 0))
#' weighted.mean(m1, h) - weighted.mean(m0, h)
#'
#' # the "dose_overlap" tilt describes a different population at every dose, so
#' # the mean outcome at a dose is standardized by the tilt at that dose, and
#' # the difference between these two means is not an effect of the dose alone
#' weighted.mean(m1, ps_tilt(dose_model, "dose_overlap", .at = 1))
#' weighted.mean(m0, ps_tilt(dose_model, "dose_overlap", .at = 0))
#'
#' # a weight is the tilt over the conditional density of the received dose
#' sigma <- sqrt(mean(residuals(dose_model)^2))
#' all.equal(
#'   as.numeric(wt_dose_overlap(dose_model)),
#'   ps_tilt(dose_model, "dose_overlap") / dnorm(dose, fitted(dose_model), sigma),
#'   check.attributes = FALSE
#' )
#'
#' @export
ps_tilt <- function(
  .propensity,
  estimand,
  ...,
  .focal_level = NULL,
  .exposure = NULL,
  .sigma = NULL,
  .density = "normal",
  exposure_type = c("auto", "continuous"),
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .at = NULL,
  ps = lifecycle::deprecated()
) {
  # The deprecated name is a formal of its own, and read before the dots are
  # emptied, because the dots here must be empty: a name arriving through them
  # would be refused as an unused argument rather than read as the scores.
  .propensity <- handle_propensity_deprecation(
    rlang::maybe_missing(.propensity),
    ps,
    "ps_tilt"
  )

  rlang::check_dots_empty()

  if (missing(estimand)) {
    abort(
      c(
        "{.arg estimand} must be supplied.",
        i = "It is one of {.val {ipw_estimands}}."
      ),
      error_class = "propensity_missing_arg_error"
    )
  }

  UseMethod("ps_tilt", .propensity)
}

#' @export
ps_tilt.default <- function(
  .propensity,
  estimand,
  ...,
  .focal_level = NULL,
  .exposure = NULL,
  .sigma = NULL,
  .density = "normal",
  exposure_type = c("auto", "continuous"),
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .at = NULL,
  ps = lifecycle::deprecated()
) {
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)

  abort_tilt_no_method(.propensity)
}

#' @export
ps_tilt.numeric <- function(
  .propensity,
  estimand,
  ...,
  .focal_level = NULL,
  .exposure = NULL,
  .sigma = NULL,
  .density = "normal",
  exposure_type = c("auto", "continuous"),
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .at = NULL,
  ps = lifecycle::deprecated(),
  # The frame every condition here is attributed to. The generic empties its
  # dots, so no caller reaches this by anything but dispatch or a call from
  # another method, and the model methods are the second of those: they read
  # the scores off a fit and hand them here under the frame the user entered
  # the route on.
  call = rlang::current_env(),
  # Whether the caller wrote `alpha`, which the dose range message reports. A
  # model method that reaches here by a call says so itself.
  alpha_supplied = !missing(alpha)
) {
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  exposure_type <- rlang::arg_match(
    exposure_type,
    c("auto", "continuous"),
    error_call = call
  )

  # An exposure is what makes a numeric `.propensity` fitted means rather than
  # the probability of a binary exposure, and `exposure_type = "continuous"`
  # says that it is meant to.
  if (!is.null(.exposure) || identical(exposure_type, "continuous")) {
    .exposure <- resolve_tilt_exposure(.exposure, exposure_type, call = call)

    return(tilt_continuous(
      .propensity,
      estimand,
      .focal_level = .focal_level,
      .exposure = .exposure,
      .sigma = .sigma,
      .density = .density,
      numerator = numerator,
      alpha = alpha,
      .at = .at,
      alpha_supplied = alpha_supplied,
      call = call
    ))
  }

  estimand <- check_tilt_estimand(estimand, call = call)
  check_tilt_continuous_unused(
    .sigma,
    .density,
    numerator,
    alpha,
    .at,
    route = "binary",
    call = call
  )
  check_tilt_focal_unused(
    .focal_level,
    estimand,
    route = "binary",
    call = call
  )
  check_ps_range(.propensity, call = call)

  .propensity <- as.double(.propensity)

  mask_missing_tilt(ps_tilt_binary(.propensity, estimand), is.na(.propensity))
}

#' @export
ps_tilt.matrix <- function(
  .propensity,
  estimand,
  ...,
  .focal_level = NULL,
  .exposure = NULL,
  .sigma = NULL,
  .density = "normal",
  exposure_type = c("auto", "continuous"),
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .at = NULL,
  ps = lifecycle::deprecated()
) {
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  check_tilt_exposure_unused(
    .exposure,
    exposure_type,
    route = "categorical",
    call = rlang::current_env()
  )

  tilt_from_matrix(
    .propensity,
    estimand,
    .focal_level,
    continuous_args = list(
      .sigma = .sigma,
      .density = .density,
      numerator = numerator,
      alpha = alpha,
      .at = .at
    ),
    call = rlang::current_env()
  )
}

#' @export
ps_tilt.data.frame <- function(
  .propensity,
  estimand,
  ...,
  .focal_level = NULL,
  .exposure = NULL,
  .sigma = NULL,
  .density = "normal",
  exposure_type = c("auto", "continuous"),
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .at = NULL,
  ps = lifecycle::deprecated()
) {
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  check_predicted_class_column(.propensity, call = rlang::current_env())
  check_tilt_exposure_unused(
    .exposure,
    exposure_type,
    route = "categorical",
    call = rlang::current_env()
  )

  tilt_from_matrix(
    as.matrix(.propensity),
    estimand,
    .focal_level,
    continuous_args = list(
      .sigma = .sigma,
      .density = .density,
      numerator = numerator,
      alpha = alpha,
      .at = .at
    ),
    call = rlang::current_env()
  )
}

# The fitted models a tilt reads, registered for the same classes the weight
# functions read. A binomial `glm` fits the probability of a binary exposure,
# and a `multinom` fits a probability for every level. A `lm` and a `glm` of any
# other family fit the conditional mean of a dose, which the continuous tilts
# read along with the exposure on the model's response. `MASS::rlm()` reaches
# the `lm` method and a gaussian `mgcv::gam()` the `glm` one by inheritance.
#' @export
ps_tilt.glm <- function(
  .propensity,
  estimand,
  ...,
  .focal_level = NULL,
  .exposure = NULL,
  .sigma = NULL,
  .density = "normal",
  exposure_type = c("auto", "continuous"),
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .at = NULL,
  ps = lifecycle::deprecated()
) {
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  call <- rlang::current_env()
  continuous_args <- list(
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    .at = .at
  )

  # A model of the probability of a binary exposure reads no exposure, as a
  # vector of the scores it reports reads none.
  binary_route <- function() {
    tilt_from_model(
      .propensity,
      estimand,
      .focal_level,
      continuous_args = continuous_args,
      call = call
    )
  }

  if (is_binomial_family(.propensity[["family"]])) {
    check_tilt_exposure_unused(
      .exposure,
      exposure_type,
      route = "binary",
      call = call
    )
    return(binary_route())
  }

  # A `glm` of another family whose response is not a dose takes the route it
  # took before the continuous tilts, which refuses its family.
  tilt_from_dose_model(
    .propensity,
    estimand,
    .focal_level = .focal_level,
    .exposure = .exposure,
    exposure_type = exposure_type,
    continuous_args = continuous_args,
    alpha_supplied = !missing(alpha),
    otherwise = binary_route,
    call = call
  )
}

#' @export
ps_tilt.lm <- function(
  .propensity,
  estimand,
  ...,
  .focal_level = NULL,
  .exposure = NULL,
  .sigma = NULL,
  .density = "normal",
  exposure_type = c("auto", "continuous"),
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .at = NULL,
  ps = lifecycle::deprecated()
) {
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  call <- rlang::current_env()

  # A `lm` of a binary or categorical response reports conditional means
  # rather than probabilities, so it has no scores to tilt and is refused as
  # the default method refuses it.
  tilt_from_dose_model(
    .propensity,
    estimand,
    .focal_level = .focal_level,
    .exposure = .exposure,
    exposure_type = exposure_type,
    continuous_args = list(
      .sigma = .sigma,
      .density = .density,
      numerator = numerator,
      alpha = alpha,
      .at = .at
    ),
    alpha_supplied = !missing(alpha),
    otherwise = function() abort_tilt_no_method(.propensity, call = call),
    call = call
  )
}

# A `multinom` is `c("multinom", "nnet")` and inherits from neither `glm` nor
# `lm`, so it reaches a method of its own. What it was fit to is checked before
# anything reads it, so that a fit the route cannot read is reported as such
# rather than as whatever its fitted values are made of.
#' @export
ps_tilt.multinom <- function(
  .propensity,
  estimand,
  ...,
  .focal_level = NULL,
  .exposure = NULL,
  .sigma = NULL,
  .density = "normal",
  exposure_type = c("auto", "continuous"),
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .at = NULL,
  ps = lifecycle::deprecated()
) {
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  check_multinom_response(.propensity, call = rlang::current_env())
  check_tilt_exposure_unused(
    .exposure,
    exposure_type,
    route = "categorical",
    call = rlang::current_env()
  )

  tilt_from_model(
    .propensity,
    estimand,
    .focal_level,
    continuous_args = list(
      .sigma = .sigma,
      .density = .density,
      numerator = numerator,
      alpha = alpha,
      .at = .at
    ),
    call = rlang::current_env()
  )
}

# A binary or categorical tilt has no exposure of its own to recover, so the
# only thing a fitted model adds is where the scores come from and which route
# they take: a fit of three or more levels reports a column for each of them and
# is tilted as a matrix, and a fit reporting one probability for each unit is
# tilted as a vector.
#
# `.focal_level` names a column of a categorical tilt rather than the level a
# binary coding treats as focal, so it travels on untouched and is refused by
# the vector route the way it is for a vector of scores. The arguments of a
# continuous tilt travel on to be refused the same way.
tilt_from_model <- function(
  model,
  estimand,
  .focal_level,
  continuous_args,
  call
) {
  args <- prepare_model_ps(model, fn_name = "ps_tilt", call = call)

  if (identical(args$exposure_type, "categorical")) {
    return(tilt_from_matrix(
      args$propensity,
      estimand,
      .focal_level,
      continuous_args = continuous_args,
      call = call
    ))
  }

  ps_tilt.numeric(
    args$propensity,
    estimand,
    .focal_level = .focal_level,
    .sigma = continuous_args$.sigma,
    .density = continuous_args$.density,
    numerator = continuous_args$numerator,
    alpha = continuous_args$alpha,
    .at = continuous_args$.at,
    call = call
  )
}

# A model of the conditional mean of a dose. The exposure is read off the
# model's response unless `.exposure` supplies it, and decides the route as it
# does for fitted means: a continuous exposure takes the continuous route, with
# the model's fitted means, and anything else takes `otherwise`, the route the
# class took before the continuous tilts, unless the caller supplied that
# exposure, which a binary or categorical tilt would not read.
#
# The response is read once without a word, so that a fit whose route has no
# use for it is not announced as read. It is announced, as the weight
# functions announce it, once the continuous route has taken it.
tilt_from_dose_model <- function(
  model,
  estimand,
  .focal_level,
  .exposure,
  exposure_type,
  continuous_args,
  alpha_supplied,
  otherwise,
  call
) {
  exposure_type <- rlang::arg_match(
    exposure_type,
    c("auto", "continuous"),
    error_call = call
  )
  supplied <- !is.null(.exposure)
  exposure <- if (supplied) .exposure else extract_model_exposure(model)

  type <- if (identical(exposure_type, "continuous")) {
    "continuous"
  } else {
    causalgenerics::detect_exposure_type(exposure, announce = FALSE)
  }

  if (!identical(type, "continuous")) {
    if (supplied) {
      abort_tilt_exposure_type(type, call = call)
    }
    return(otherwise())
  }

  if (!supplied) {
    exposure <- extract_exposure_from_model(model)
  }
  if (identical(exposure_type, "auto") && !be_quiet()) {
    causalgenerics::detect_exposure_type(exposure, announce = TRUE)
  }

  mu <- extract_model_propensity(model, "continuous", call = call)
  mu <- drop_within_dose_alone(model, mu, exposure, what = "tilt")
  # Read as `tilt_continuous()` reads it, before the means are chosen by it.
  numerator <- continuous_args$numerator
  numerator <- rlang::arg_match(
    numerator,
    c("marginal", "integrated"),
    error_call = call
  )
  mu <- integrated_dose_means(
    model,
    mu,
    numerator = numerator,
    exposure_type = "continuous"
  )

  tilt_continuous(
    mu,
    estimand,
    .focal_level = .focal_level,
    .exposure = exposure,
    .sigma = continuous_args$.sigma,
    .density = continuous_args$.density,
    numerator = numerator,
    alpha = continuous_args$alpha,
    .at = continuous_args$.at,
    alpha_supplied = alpha_supplied,
    call = call
  )
}

# The matrix and data frame methods differ only in the coercion, and both report
# their errors against the `ps_tilt()` call the user wrote.
tilt_from_matrix <- function(
  ps,
  estimand,
  .focal_level,
  continuous_args,
  call
) {
  estimand <- check_tilt_estimand(estimand, call = call)
  check_tilt_continuous_unused(
    continuous_args$.sigma,
    continuous_args$.density,
    continuous_args$numerator,
    continuous_args$alpha,
    continuous_args$.at,
    route = "categorical",
    call = call
  )
  ps <- check_tilt_ps_matrix(ps, call = call)
  focal_idx <- resolve_tilt_focal(ps, estimand, .focal_level, call = call)

  tilt <- ps_tilt_categorical(ps, estimand, focal_idx)

  mask_missing_tilt(tilt, rowSums(is.na(ps)) > 0)
}

# The seam every exported method returns through. It strips the names the
# arithmetic picks up from a row-named matrix or a named vector, so a tilt is a
# plain double whatever it was computed from, and it makes a missing propensity
# score give a missing tilt under every estimand. ate is what needs the second
# part: its tilt is the constant 1 and would otherwise report a value for an
# observation whose propensity score is unknown, which for a score trimmed to NA
# would silently count a unit the analysis dropped. The tilts that read the
# scores mostly carry the NA through on their own; masking covers att and atu on
# a matrix as well, where a missing entry outside the focal column still leaves
# a row that is not a probability vector.
mask_missing_tilt <- function(tilt, missing) {
  tilt <- unname(as.double(tilt))
  tilt[missing] <- NA_real_

  tilt
}

# ---- the continuous tilts ---------------------------------------------------

# The tilts of a continuous exposure, from the fitted conditional means in
# `.propensity` and the exposure itself, which the marginal density and the dose
# range are read from. The arguments are checked in the order and with the
# helpers the weight functions check them, so a refusal here reads as the
# refusal of the weights the tilt is the numerator of.
tilt_continuous <- function(
  .propensity,
  estimand,
  .focal_level,
  .exposure,
  .sigma,
  .density,
  numerator,
  alpha,
  .at,
  alpha_supplied,
  call
) {
  estimand <- check_tilt_estimand_continuous(estimand, call = call)
  check_tilt_focal_unused(
    .focal_level,
    estimand,
    route = "continuous",
    call = call
  )
  check_tilt_at(.at, estimand, call = call)
  if (identical(estimand, "ato")) {
    check_tilt_alpha(alpha, call = call)
  } else {
    check_tilt_alpha_unread(alpha, estimand, call = call)
  }

  check_sigma(.sigma, "continuous", length(.exposure), call = call)
  .density <- as_density_spec(.density, arg = ".density", call = call)
  check_sigma_method(.sigma, .density, call = call)
  numerator <- rlang::arg_match(
    numerator,
    c("marginal", "integrated"),
    error_call = call
  )
  check_numerator(
    numerator,
    "continuous",
    stabilize = TRUE,
    stabilization_score = NULL,
    .sigma = .sigma,
    call = call
  )
  .propensity <- check_continuous_ps_shape(.propensity, call = call)
  check_lengths_match(.propensity, .exposure, call = call)

  tilt <- switch(
    estimand,
    ate = {
      check_continuous_finite(.exposure, ".exposure", call = call)
      check_continuous_finite(.propensity, ".propensity", call = call)
      rep(1, length(.propensity))
    },
    ato = tilt_continuous_ato(
      .propensity,
      .exposure,
      .sigma = .sigma,
      .density = .density,
      numerator = numerator,
      alpha = alpha,
      alpha_supplied = alpha_supplied,
      call = call
    ),
    dose_overlap = if (is.null(.at)) {
      tilt_dose_overlap_own(
        .propensity,
        .exposure,
        .sigma = .sigma,
        .density = .density,
        numerator = numerator,
        call = call
      )
    } else {
      tilt_dose_overlap_at(
        .propensity,
        .exposure,
        .sigma = .sigma,
        .density = .density,
        numerator = numerator,
        .at = .at,
        call = call
      )
    }
  )

  mask_missing_tilt(tilt, is.na(.propensity))
}

# The covariate overlap tilt, h_i = 1 / I_i, with I_i the integral of
# f(a)^2 / f(a | x_i) over the dose range. It is computed for every unit with a
# fitted mean, inside the range or not, since it is a function of the
# covariates and the range is one of the dose, and it is taken relative to its
# largest value over those units, so the largest tilt is exactly 1. `wt_ato()`
# takes its weights relative to the largest tilt inside the range instead,
# which differs from this by one constant.
tilt_continuous_ato <- function(
  .propensity,
  .exposure,
  .sigma,
  .density,
  numerator,
  alpha,
  alpha_supplied,
  call
) {
  setup <- ato_tilt_setup(
    .propensity = .propensity,
    .exposure = .exposure,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    call = call
  )

  log_tilt <- -tilt_log_integral(
    .propensity,
    setup$sigma_i,
    .density,
    setup$mu_a,
    setup$sigma_a,
    setup$dose_range,
    mu_avg = setup$mu_avg,
    call = call
  )$log_i

  inform_tilt_dose_range(
    NULL,
    dose_range = setup$dose_range,
    alpha = alpha,
    n_outside = NULL,
    alpha_supplied = alpha_supplied,
    what = "tilt"
  )

  exp(log_tilt - max(log_tilt, na.rm = TRUE))
}

# The bounded joint tilt at each unit's own dose, T(A_i, x_i). It is the weight
# of `wt_dose_overlap()` times the conditional density it divides, so it is
# built from those weights, which carry every refusal of that function, and
# the conditional density read the way they read it.
tilt_dose_overlap_own <- function(
  .propensity,
  .exposure,
  .sigma,
  .density,
  numerator,
  call
) {
  w <- dose_overlap_continuous(
    .propensity = .propensity,
    .exposure = .exposure,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    call = call
  )

  sigma_i <- continuous_sigma(
    .exposure,
    .propensity,
    .sigma,
    density = .density,
    call = call
  )
  z <- (.exposure - .propensity) / sigma_i
  log_cond <- density_log_eval(.density, z, call = call) - log(sigma_i)

  as.double(w) * exp(log_cond)
}

# The bounded joint tilt at one dose for every unit, T(a0, x_i), which
# standardizes a g-computation estimate of the mean outcome at a0. Both
# densities are read at a0 on the log scale, and the tilt assembled there:
#
#   log T = log f(a0 | x_i) + log plogis(log f(a0) - log f(a0 | x_i)).
#
# Under the integrated numerator the marginal density at a0 is the average of
# the conditional densities there, which at one dose is cheap enough to take
# exactly rather than from the grid the weights interpolate on. A kernel is fit
# on the standardized residuals of the units with an exposure and a fitted
# mean, as the weights fit it, and read at a0, which for most units is not one
# of them.
tilt_dose_overlap_at <- function(
  .propensity,
  .exposure,
  .sigma,
  .density,
  numerator,
  .at,
  call
) {
  check_continuous_finite(.exposure, ".exposure", call = call)
  check_continuous_finite(.propensity, ".propensity", call = call)
  check_dose_overlap_units(.exposure, .propensity, call = call)
  check_tilt_fitted_means(.exposure, .propensity, call = call)

  sigma_i <- continuous_sigma(
    .exposure,
    .propensity,
    .sigma,
    density = .density,
    call = call
  )
  kept <- !is.na(.exposure) & !is.na(.propensity)

  z_at <- (.at - .propensity) / sigma_i
  residuals <- ((.exposure - .propensity) / sigma_i)[kept]
  log_cond <- tilt_log_density_at(.density, z_at, residuals, call = call) -
    log(sigma_i)

  log_marginal <- if (identical(numerator, "integrated")) {
    log_mean_exp(log_cond[kept])
  } else {
    moments <- marginal_moments(.exposure, .propensity, .density, call = call)
    z_a <- (.exposure[kept] - moments$mu_a) / moments$sigma_a
    tilt_log_density_at(
      .density,
      (.at - moments$mu_a) / moments$sigma_a,
      z_a,
      call = call
    ) -
      log(moments$sigma_a)
  }

  log_tilt <- log_cond +
    stats::plogis(log_marginal - log_cond, log.p = TRUE)
  log_tilt[log_cond == -Inf | log_marginal == -Inf] <- -Inf

  exp(log_tilt)
}

# The log density of a specification at `z`, the standardized residuals of one
# dose. A kernel is fit on `fit_on`, the standardized residuals of the units the
# weights read, over a range that reaches `z` as well. A dose can be far from
# every observed one, so a kernel estimate of zero at every point of `z` is
# accepted, as it is for a density function.
tilt_log_density_at <- function(spec, z, fit_on, call) {
  if (!identical(spec$family, "kernel")) {
    return(density_log_eval(spec, z, call = call))
  }

  density_log_eval(
    spec,
    z,
    fit_on = fit_on,
    range = range(c(fit_on, z), na.rm = TRUE),
    zero_everywhere_ok = TRUE,
    call = call
  )
}

# The log of the mean of `exp(x)`, without the underflow of taking it directly.
log_mean_exp <- function(x) {
  top <- max(x)
  if (top == -Inf) {
    return(-Inf)
  }

  top + log(mean(exp(x - top)))
}

# ---- the tilting functions --------------------------------------------------

ps_tilt_binary <- function(e, estimand) {
  switch(
    estimand,
    ate = rep(1, length(e)),
    att = e,
    atu = 1 - e,
    atm = pmin(e, 1 - e),
    ato = e * (1 - e),
    entropy = {
      # The inverse link saturates to exactly 0 or 1 for extreme linear
      # predictors, where the tilt would evaluate 0 * log(0). Nudge the
      # saturated scores off the boundary as the categorical tilt does.
      e_safe <- e
      e_safe[e == 0] <- .Machine$double.eps
      e_safe[e == 1] <- 1 - .Machine$double.eps
      -e_safe * log(e_safe) - (1 - e_safe) * log(1 - e_safe)
    }
  )
}

# `ps` is the n-by-K propensity score matrix and `focal_idx` the focal column
# for att and atu.
ps_tilt_categorical <- function(ps, estimand, focal_idx = NULL) {
  switch(
    estimand,
    ate = rep(1, nrow(ps)),
    att = ps[, focal_idx],
    atu = 1 - ps[, focal_idx],
    ato = 1 / rowSums(1 / ps),
    atm = do.call(pmin, lapply(seq_len(ncol(ps)), function(j) ps[, j])),
    entropy = {
      ps_safe <- ps
      ps_safe[ps == 0] <- .Machine$double.eps
      -rowSums(ps_safe * log(ps_safe))
    }
  )
}

# ---- validation -------------------------------------------------------------

abort_tilt_no_method <- function(.propensity, call = rlang::caller_env()) {
  abort(
    c(
      "No method for objects of class {.cls {class(.propensity)}}.",
      i = "{.fun ps_tilt} takes plain propensity scores, or a fitted model \\
      that reports them: a numeric vector, a matrix or data frame with one \\
      column per exposure level, a binomial {.fun stats::glm}, or an \\
      {.fun nnet::multinom}.",
      i = "A score modified by {.fun ps_trim}, {.fun ps_trunc}, or \\
      {.fun ps_calibrate} carries a class of its own; pass the scores \\
      underneath it, with {.code as.numeric(x)} for a binary exposure or \\
      {.code as.matrix(x)} for a categorical one."
    ),
    error_class = "propensity_method_error",
    call = call
  )
}

check_tilt_estimand <- function(estimand, call = rlang::caller_env()) {
  if (identical(estimand, "dose_overlap")) {
    abort(
      c(
        "The {.val dose_overlap} tilt is defined for a continuous exposure.",
        x = "{.arg .propensity} holds propensity scores of a binary or \\
        categorical exposure.",
        i = "For a continuous exposure, pass a model of its conditional \\
        mean, or the fitted means with the exposure as {.arg .exposure}."
      ),
      error_class = "propensity_unknown_estimand_error",
      call = call
    )
  }

  if (!rlang::is_string(estimand) || !estimand %in% ipw_estimands) {
    abort(
      c(
        "{.arg estimand} must be one of {.val {ipw_estimands}}.",
        i = "Stabilization and censoring weights are not tilts of the \\
        propensity score."
      ),
      error_class = "propensity_unknown_estimand_error",
      call = call
    )
  }

  estimand
}

check_tilt_estimand_continuous <- function(
  estimand,
  call = rlang::caller_env()
) {
  estimands <- c("ate", "ato", "dose_overlap")
  if (rlang::is_string(estimand) && estimand %in% estimands) {
    return(estimand)
  }

  reason <- if (rlang::is_string(estimand) && estimand %in% ipw_estimands) {
    c(
      x = "The {.val {estimand}} tilt is defined for a binary or categorical \\
      exposure, and {.arg .exposure} is continuous."
    )
  }

  abort(
    c(
      "For a continuous exposure, {.arg estimand} must be one of \\
      {.val {estimands}}.",
      reason
    ),
    error_class = "propensity_unknown_estimand_error",
    call = call
  )
}

# The exposure of a numeric `.propensity` of fitted means. Its type decides the
# route, read by the detector the weight functions use: a binary or categorical
# exposure is refused, since those tilts read none, and a dose with so few
# distinct values that it is read as categorical is what
# `exposure_type = "continuous"` is for.
resolve_tilt_exposure <- function(
  .exposure,
  exposure_type,
  call = rlang::caller_env()
) {
  if (is.null(.exposure)) {
    abort(
      c(
        "{.arg exposure_type} = {.val continuous} needs {.arg .exposure}.",
        x = "No exposure was supplied.",
        i = "The tilts of a continuous exposure read the exposure for the \\
        marginal density and the dose range. Pass it as {.arg .exposure}, or \\
        pass the model of its conditional mean as {.arg .propensity}."
      ),
      error_class = "propensity_tilt_exposure_error",
      call = call
    )
  }

  if (identical(exposure_type, "continuous")) {
    return(.exposure)
  }

  type <- causalgenerics::detect_exposure_type(.exposure, announce = FALSE)
  if (!identical(type, "continuous")) {
    abort_tilt_exposure_type(type, call = call)
  }

  if (!be_quiet()) {
    causalgenerics::detect_exposure_type(.exposure, announce = TRUE)
  }

  .exposure
}

abort_tilt_exposure_type <- function(type, call = rlang::caller_env()) {
  abort(
    c(
      "{.arg .exposure} applies only to the tilts of a continuous exposure.",
      x = "{.arg .exposure} is {type}, and the binary and categorical tilts \\
      read no exposure.",
      i = "Leave {.arg .exposure} unset to tilt propensity scores. For a dose \\
      with few distinct values, set {.code exposure_type = \"continuous\"}."
    ),
    error_class = "propensity_tilt_exposure_error",
    call = call
  )
}

# The routes that tilt propensity scores read no exposure, so an exposure, or
# the type that asks for one, is refused there.
check_tilt_exposure_unused <- function(
  .exposure,
  exposure_type,
  route,
  call = rlang::caller_env()
) {
  exposure_type <- rlang::arg_match(
    exposure_type,
    c("auto", "continuous"),
    error_call = call
  )

  if (is.null(.exposure) && identical(exposure_type, "auto")) {
    return(invisible(NULL))
  }

  what <- if (is.null(.exposure)) {
    "{.arg exposure_type} = {.val continuous}"
  } else {
    "{.arg .exposure}"
  }

  abort(
    c(
      paste(what, "applies only to the tilts of a continuous exposure."),
      x = "{.arg .propensity} holds the propensity scores of a {route} \\
      exposure, and the binary and categorical tilts read no exposure.",
      i = "For a continuous exposure, pass a model of its conditional mean, \\
      or the fitted means with the exposure as {.arg .exposure}."
    ),
    error_class = "propensity_tilt_exposure_error",
    call = call
  )
}

# The arguments of a continuous tilt, refused for a binary or categorical one
# with the classes the weight functions refuse them with. Each default is let
# through, so a caller who writes out what they were getting anyway is not
# refused for saying so.
check_tilt_continuous_unused <- function(
  .sigma,
  .density,
  numerator,
  alpha,
  .at,
  route,
  call = rlang::caller_env()
) {
  reason <- "{.arg .propensity} holds the propensity scores of a {route} \\
  exposure."

  if (!is.null(.sigma)) {
    abort(
      c(
        "{.arg .sigma} applies only to the tilts of a continuous exposure.",
        x = reason,
        i = "{.arg .sigma} spreads the conditional density of a dose. Leave \\
        it unset for a {route} exposure."
      ),
      error_class = "propensity_sigma_error",
      call = call
    )
  }

  .density <- as_density_spec(.density, arg = ".density", call = call)
  if (!identical(.density$family, "normal")) {
    abort(
      c(
        "{.arg .density} applies only to the tilts of a continuous exposure.",
        x = reason,
        i = "{.arg .density} chooses the family of the conditional density \\
        of a dose. Leave it unset for a {route} exposure."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  numerator <- rlang::arg_match(
    numerator,
    c("marginal", "integrated"),
    error_call = call
  )
  if (identical(numerator, "integrated")) {
    abort(
      c(
        "{.arg numerator} = {.val integrated} applies only to the tilts of a \\
        continuous exposure.",
        x = reason,
        i = "An integrated numerator averages the conditional density of a \\
        dose. Leave {.arg numerator} unset for a {route} exposure."
      ),
      error_class = "propensity_numerator_error",
      call = call
    )
  }

  if (!identical(alpha, 0.01)) {
    abort(
      c(
        "{.arg alpha} applies only to the {.val ato} tilt of a continuous \\
        exposure.",
        x = reason,
        i = "The tilts of a {route} exposure use no dose range. Leave \\
        {.arg alpha} at its default."
      ),
      error_class = "propensity_tilt_alpha_error",
      call = call
    )
  }

  if (!is.null(.at)) {
    abort(
      c(
        "{.arg .at} applies only to the {.val dose_overlap} tilt of a \\
        continuous exposure.",
        x = reason,
        i = "Leave {.arg .at} unset for a {route} exposure."
      ),
      error_class = "propensity_tilt_at_error",
      call = call
    )
  }

  invisible(NULL)
}

# `.at` is the dose at which the `"dose_overlap"` tilt is read for every unit.
# The other tilts are not functions of a dose, so it is refused for them.
check_tilt_at <- function(.at, estimand, call = rlang::caller_env()) {
  if (is.null(.at)) {
    return(invisible(NULL))
  }

  if (!identical(estimand, "dose_overlap")) {
    abort(
      c(
        "{.arg .at} applies only to the {.val dose_overlap} tilt.",
        x = "The {.val {estimand}} tilt is a function of the covariates \\
        alone, the same at every dose.",
        i = "Leave {.arg .at} unset."
      ),
      error_class = "propensity_tilt_at_error",
      call = call
    )
  }

  if (!is.numeric(.at) || length(.at) != 1 || !is.finite(.at)) {
    # The name the value bullet's templates are written against.
    x <- .at
    abort(
      c(
        "{.arg .at} must be a single finite number.",
        x = density_value_bullet(.at),
        i = "{.arg .at} is the dose at which the tilt is read for every unit. \\
        For several doses, call {.fun ps_tilt} once for each."
      ),
      error_class = "propensity_tilt_at_error",
      call = call
    )
  }

  invisible(NULL)
}

# `alpha` trims the dose range of the `"ato"` tilt, and the other continuous
# tilts read no range. The default is let through, as it is for a binary
# exposure.
check_tilt_alpha_unread <- function(
  alpha,
  estimand,
  call = rlang::caller_env()
) {
  if (identical(alpha, 0.01)) {
    return(invisible(NULL))
  }

  abort(
    c(
      "{.arg alpha} applies only to the {.val ato} tilt.",
      x = "The {.val {estimand}} tilt reads no dose range.",
      i = "Leave {.arg alpha} at its default."
    ),
    error_class = "propensity_tilt_alpha_error",
    call = call
  )
}

# The exposure-free half of check_ps_matrix(): a categorical propensity score
# matrix has to be a numeric matrix of at least two columns whose rows are
# probability vectors, whatever exposure it goes on to describe.
check_tilt_ps_matrix <- function(ps, call = rlang::caller_env()) {
  if (!is.numeric(ps)) {
    abort(
      "{.arg .propensity} must be a numeric matrix or data frame.",
      call = call,
      error_class = "propensity_matrix_type_error"
    )
  }

  if (ncol(ps) < 2) {
    abort(
      c(
        "{.arg .propensity} must have one column per exposure level.",
        i = "It has {ncol(ps)} column{?s}."
      ),
      call = call,
      error_class = "propensity_matrix_dims_error"
    )
  }

  check_ps_matrix_rowsums(ps, call = call)
  check_ps_matrix_range(ps, call = call)

  ps
}

# The column of `ps` the att and atu tilts read, or NULL for the tilts that
# treat every level alike.
resolve_tilt_focal <- function(
  ps,
  estimand,
  .focal_level,
  call = rlang::caller_env()
) {
  if (!estimand %in% c("att", "atu")) {
    check_tilt_focal_unused(
      .focal_level,
      estimand,
      route = "categorical",
      call = call
    )
    return(NULL)
  }

  check_focal_level_required(.focal_level, estimand, call = call)

  columns <- colnames(ps)
  if (is.null(columns)) {
    abort(
      c(
        "{.arg .propensity} must have column names to resolve {.arg .focal_level}.",
        i = "Name each column for the exposure level whose probability it \\
        holds."
      ),
      call = call,
      error_class = "propensity_matrix_names_error"
    )
  }

  focal <- .focal_level
  if (length(focal) != 1) {
    abort(
      c(
        "{.arg .focal_level} must name a single column of {.arg .propensity}.",
        x = "It is length {length(focal)}."
      ),
      call = call,
      error_class = "propensity_tilt_focal_error"
    )
  }

  # A column named for the level exactly wins over one that only matches after
  # the prefix comes off, so a matrix carrying both `.pred_a` and `a` resolves
  # to `a` rather than to whichever sits first.
  matches <- which(columns == as.character(focal))
  if (!length(matches)) {
    matches <- which(sub("^\\.pred_", "", columns) == as.character(focal))
  }

  if (length(matches) > 1) {
    tied <- columns[matches]
    abort(
      c(
        "{.arg .focal_level} must name a single column of {.arg .propensity}.",
        x = "{.val {focal}} matches {.val {tied}}."
      ),
      call = call,
      error_class = "propensity_tilt_focal_error"
    )
  }

  if (!length(matches)) {
    abort(
      c(
        "{.arg .focal_level} must name a single column of {.arg .propensity}.",
        x = "{.val {focal}} is not one of {.val {columns}}."
      ),
      call = call,
      error_class = "propensity_tilt_focal_error"
    )
  }

  matches
}

check_focal_level_required <- function(
  .focal_level,
  estimand,
  call = rlang::caller_env()
) {
  if (is.null(.focal_level)) {
    abort(
      "Focal category must be specified for {toupper(estimand)} with \\
      categorical exposures.",
      error_class = "propensity_focal_required_error",
      call = call
    )
  }

  invisible(.focal_level)
}

check_tilt_focal_unused <- function(
  .focal_level,
  estimand,
  route,
  call = rlang::caller_env()
) {
  if (is.null(.focal_level)) {
    return(invisible(NULL))
  }

  reason <- switch(
    route,
    categorical = "The {.val {estimand}} tilt treats every exposure level \\
    alike, so it has no focal level.",
    binary = "A numeric {.arg .propensity} is already the probability of the \\
    focal level, so no binary tilt takes one.",
    continuous = "A continuous exposure has no levels, so no continuous tilt \\
    takes one."
  )

  abort(
    c(
      "{.arg .focal_level} applies to the {.val att} and {.val atu} tilts of a \\
      categorical propensity score matrix.",
      x = reason
    ),
    error_class = "propensity_tilt_focal_error",
    call = call
  )
}
