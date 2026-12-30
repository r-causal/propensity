# The mixed-effects fits a binary exposure's weights can be read from.
#
# A binomial `lme4::glmer()` fit reports, through `fitted()` and through
# `predict(type = "response")` alike, the probability of the exposure given the
# covariates and the random effects predicted for the unit's cluster. Those
# cluster-specific probabilities are the propensity scores the weights are built
# from, as they are in WeightIt, and they are read on the route a binomial
# `glm`'s probabilities take: the default method of `extract_binary_ps()` reads
# them, and the exposure, the focal level, and stabilization are resolved
# exactly as they are for a `glm`.
#
# An lme4 fit is an S4 object, which `$` and `[[` cannot reach into, so the two
# readers that do so for the other classes have methods here. They are written
# for `merMod`, the class every lme4 fit extends. The weight functions name
# `glmerMod` alone: a linear mixed model fits a conditional mean, and the
# continuous route has no reading of a spread that a random effect shares
# between the units of a cluster, so an `lmerMod` reaches the default method
# and is refused there.
#
# The weights are all that is offered. `ipw()` stacks the propensity score
# model's estimating equations, and the stacked system has no equation for the
# predicted random effects of a mixed model, so `ipw.merMod()` refuses the fit
# and names the alternatives that do have a variance. The two readers above are
# reached from elsewhere only by `ps_refit()`, whose model check refuses an lme4
# fit before it asks for the family; the score modifiers have no method for
# one, and a numerator model is refused by its class before its family is read.

# The family of an lme4 fit is read with `family()`, which every fit answers,
# the binomial and quasi-binomial fits being the ones that report the
# probability of the exposure.
#' @export
check_binary_model_family.merMod <- function(
  model,
  arg = ".propensity",
  remedy = "Fit the propensity score model with {.fun binomial}, or pass
            fitted probabilities to {.arg .propensity} directly.",
  problem = "Weights for a binary exposure need a model of the probability of
             the exposure.",
  call = rlang::caller_env()
) {
  family <- stats::family(model)

  if (is_binomial_family(family)) {
    return(invisible(NULL))
  }

  abort(
    c(
      problem,
      x = "{.arg {arg}} is {.cls {class(model)[[1]]}} fit with
           {.code {model_family_label(family)}}, whose fitted values are
           conditional means rather than probabilities.",
      i = remedy
    ),
    error_class = "propensity_model_family_error",
    call = call
  )
}

# The response is the first column of the model frame, as it is for the other
# classes. The rows the fit dropped are recorded where `stats::na.action()`
# finds them rather than in a component, and are padded back the way
# `pad_dropped_rows()` pads them, so that under `na.exclude` the exposure is as
# long as the probabilities the fit reports.
#' @export
extract_model_exposure.merMod <- function(model) {
  stats::naresid(stats::na.action(model), stats::model.frame(model)[[1]])
}

# The preparation every weight function makes of a `glmerMod`. The family is
# read before the exposure, so that a fit of a count or a mean is refused as
# such rather than as an exposure type, and before anything is announced about
# an exposure nothing goes on to use. The exposure must be binary: a fit of one
# probability per unit has no column for each level of a categorical exposure,
# and no density for a continuous one.
#
# It takes none of the caller's dots. Those go from the method to the numeric
# method, as they do on the `glm` route, so an argument the caller misnamed is
# refused there rather than matched to one of these.
glmer_weight_args <- function(
  model,
  .exposure,
  exposure_type,
  .focal_level,
  .reference_level,
  .treated,
  .untreated,
  fn_name,
  call,
  user_env = rlang::caller_env(2)
) {
  check_binary_model_family(
    model,
    problem = "Weights from a mixed-effects propensity score model need a
               model of the probability of a binary exposure.",
    remedy = "Fit the propensity score model with {.fun lme4::glmer} and
              {.code family = binomial()}, or pass fitted probabilities to
              {.arg .propensity} directly.",
    call = call
  )

  prepare_model_weight_args(
    model,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = fn_name,
    call = call,
    user_env = user_env
  )
}

#' @export
wt_ate.glmerMod <- function(
  .propensity,
  .exposure = NULL,
  .sigma = NULL,
  exposure_type = c("auto", "binary"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- glmer_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_ate",
    call = call
  )

  wt_ate.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    .sigma = .sigma,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    call = call,
    ...
  )
}

#' @export
wt_att.glmerMod <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- glmer_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_att",
    call = call
  )

  wt_att.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

#' @export
wt_atu.glmerMod <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- glmer_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_atu",
    call = call
  )

  wt_atu.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

#' @export
wt_atm.glmerMod <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- glmer_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_atm",
    call = call
  )

  wt_atm.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

#' @export
wt_ato.glmerMod <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- glmer_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_ato",
    call = call
  )

  wt_ato.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

#' @export
wt_entropy.glmerMod <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- glmer_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_entropy",
    call = call
  )

  wt_entropy.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

#' @export
wt_cens.glmerMod <- function(
  .propensity,
  .exposure = NULL,
  .sigma = NULL,
  exposure_type = c("auto", "binary"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- glmer_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_cens",
    call = call
  )

  wt_cens.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    .sigma = .sigma,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    call = call,
    ...
  )
}

#' @description
#' The `merMod` method refuses a propensity score model fit with
#' [lme4::glmer()] or [lme4::lmer()], with an error of class
#' `propensity_ipw_se_method_unavailable_error`, which also inherits from
#' `propensity_method_error`. [ipw()] does not yet read the random effects of
#' an lme4 fit. The weight functions accept a binomial [lme4::glmer()] fit, so
#' the weights themselves are available. For a standard error from [ipw()],
#' fit the same model with [mgcv::gam()], writing each random intercept
#' `(1 | g)` as `s(g, bs = "re")`: `method = "REML"` gives the fit of
#' [lme4::lmer()], and `family = binomial(), method = "ML"` the fit of
#' `lme4::glmer(nAGQ = 0)`. To keep the lme4 model, bootstrap the whole
#' analysis by resampling clusters. See **Clustered data** in [ipw()].
#'
#' @name ipw-methods
#' @exportS3Method causalgenerics::ipw merMod
ipw.merMod <- function(wt_mod, outcome_mod, ...) {
  gam_call <- ipw_mermod_gam_call(wt_mod)
  remedy <- if (attr(gam_call, "same")) {
    "Fit the same model with {.fun mgcv::gam}, which {.fun ipw} supports: \\
    {.code {gam_call}}."
  } else {
    "Fit the model with {.fun mgcv::gam}, which {.fun ipw} supports, \\
    writing each random intercept {.code (1 | g)} as \\
    {.code s(g, bs = \"re\")}: {.code {gam_call}}."
  }

  abort(
    c(
      "{.fun ipw} does not support a propensity score model fit with \\
      {.pkg lme4}.",
      x = "{.arg wt_mod} is {.cls {class(wt_mod)[[1]]}}.",
      i = remedy,
      i = ipw_re_resample_hint()
    ),
    error_class = c(
      "propensity_ipw_se_method_unavailable_error",
      "propensity_method_error"
    )
  )
}

# The `mgcv::gam()` call that fits the model of an lme4 fit, for the remedy of
# its refusal. `gam(a ~ x + s(g, bs = "re"), method = "REML")` gives the fit of
# `lmer(a ~ x + (1 | g))`, and the binomial form with `method = "ML"` the fit
# of `glmer(nAGQ = 0)`. A random intercept `(1 | g)` is written as
# `s(g, bs = "re")`. A formula with any other random term is shown with the
# random intercept of a generic grouping factor, since a correlated random
# slope has no `gam()` equivalent to name, and the call carries the attribute
# `same` as `FALSE` to say so.
ipw_mermod_gam_call <- function(wt_mod) {
  generalized <- inherits(wt_mod, "glmerMod")
  family <- if (generalized) {
    paste0(", family = ", stats::family(wt_mod)$family, "()")
  } else {
    ""
  }
  method <- if (generalized) "ML" else "REML"

  model_formula <- tryCatch(stats::formula(wt_mod), error = function(e) NULL)
  terms <- if (length(model_formula) == 3) {
    mermod_formula_terms(model_formula[[3]])
  }
  is_bar <- vapply(terms, mermod_is_bar, logical(1))
  bars <- terms[is_bar]
  intercepts <- vapply(
    bars,
    function(bar) identical(bar[[2]], 1) && is.name(bar[[3]]),
    logical(1)
  )

  same <- length(bars) > 0 && all(intercepts)
  rhs <- if (same) {
    fixed <- vapply(terms[!is_bar], deparse1, character(1))
    if (length(fixed) == 0) {
      fixed <- "1"
    }
    smooths <- vapply(
      bars,
      function(bar) paste0("s(", as.character(bar[[3]]), ", bs = \"re\")"),
      character(1)
    )
    paste0(
      deparse1(model_formula[[2]]),
      " ~ ",
      paste(c(fixed, smooths), collapse = " + ")
    )
  } else {
    "a ~ x + s(g, bs = \"re\")"
  }

  structure(
    paste0("mgcv::gam(", rhs, family, ", method = \"", method, "\")"),
    same = same
  )
}

# The terms a formula's right-hand side adds together, with the parentheses
# around a random term removed.
mermod_formula_terms <- function(rhs) {
  if (is.call(rhs) && identical(rhs[[1]], as.name("+")) && length(rhs) == 3) {
    return(c(mermod_formula_terms(rhs[[2]]), mermod_formula_terms(rhs[[3]])))
  }
  if (is.call(rhs) && identical(rhs[[1]], as.name("("))) {
    return(mermod_formula_terms(rhs[[2]]))
  }
  list(rhs)
}

mermod_is_bar <- function(term) {
  is.call(term) && identical(term[[1]], as.name("|"))
}
