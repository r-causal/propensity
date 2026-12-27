#' Augmented inverse probability weighted estimation
#'
#' @description
#' `aipw()` is a bring-your-own-model augmented inverse probability weighted
#' (doubly robust) estimator. You supply a fitted propensity score model and a
#' fitted outcome model *without weights*; `aipw()` builds the inverse
#' probability weights from the propensity score model, averages the outcome
#' model's residuals with them, and reports the causal effect with standard
#' errors that account for both models having been estimated.
#'
#' The method here takes a binomial [stats::glm()] propensity score model of a
#' binary exposure and estimates the average treatment effect, `"ate"`. A
#' binary outcome returns the risk difference, log risk ratio, and log odds
#' ratio, and a continuous outcome returns the difference in means, in the same
#' table [ipw()] returns.
#'
#' @details
#' For each exposure level `a`, the estimator adds to the outcome model's mean
#' prediction under `a` the weighted mean of its residuals among the units
#' observed at `a`:
#'
#' \deqn{\hat\mu_a = \frac{1}{n}\sum_i \hat m_a(x_i) +
#'   \frac{\sum_i w_{a,i} (y_i - \hat m_a(x_i))}{\sum_i w_{a,i}},}
#'
#' with \eqn{w_{1,i} = z_i / e_i} and \eqn{w_{0,i} = (1 - z_i) / (1 - e_i)},
#' where \eqn{e_i} is the fitted propensity score and \eqn{\hat m_a} the outcome
#' model's prediction with the exposure set to `a`. The residual mean is
#' normalized by the sum of the weights rather than by the sample size, so each
#' arm's correction is a weighted mean (the Hajek form). The estimate is
#' consistent when either model is correctly specified.
#'
#' The outcome model must contain the exposure. A model with an exposure
#' interaction on every covariate, such as `y ~ z * (x1 + x2)`, is equivalent to
#' fitting the outcome separately within each exposure group, which is the
#' usual recommendation for augmented estimators. The outcome model must be fit
#' without weights, and both models must be fit to the same rows.
#'
#' The standard errors come from the empirical sandwich variance of the stacked
#' estimating equations: the propensity score model's score, the outcome
#' model's score, the augmented means, and the contrasts, solved together with
#' deli. The propensity score model is stacked with the link it was fit with:
#' logit, probit, or cloglog.
#'
#' To estimate on a trimmed sample, trim the propensity scores with [ps_trim()]
#' and fit both models to the rows the trimming keeps, which is the refit
#' [ps_refit()] makes of the propensity score model.
#'
#' @param wt_mod A fitted propensity score model of class [stats::glm()] with a
#'   binomial or quasibinomial family and a logit, probit, or cloglog link, with
#'   the exposure as the left-hand side of its formula. `aipw()` dispatches on
#'   this argument.
#' @param outcome_mod A fitted outcome model of class [stats::glm()] or
#'   [stats::lm()], fit without weights, whose formula contains the exposure.
#'   Supported outcome models are an [stats::lm()], a gaussian [stats::glm()]
#'   with an identity link, and a binomial or quasibinomial [stats::glm()] with
#'   a logit, probit, cloglog, log, or identity link.
#' @param ... These dots are for future extensions and must be empty.
#' @param .data A data frame containing the exposure, outcome, and covariates,
#'   as in [ipw()]. If `NULL` (the default), the data are read from the model
#'   objects. Supply `.data` when the outcome model transforms the exposure, or
#'   when a model can no longer reconstruct its design.
#' @param estimand The causal estimand. Only `"ate"` is supported.
#' @param conf_level Confidence level for intervals. Default is `0.95`.
#' @param effects The presentation mode of the result, as in [ipw()]:
#'   `"marginal"` (the default) reports the augmented effect estimates, and
#'   `"conditional"` the outcome model's coefficients with their covariance from
#'   the stacked equations.
#'
#' @return An object of class `c("aipw", "ipw")` built by
#'   [causalgenerics::new_aipw()]. It carries the fields of an [ipw()] result,
#'   with `estimates` holding the counterfactual mean at each exposure level
#'   followed by the contrasts, and answers to the same accessors.
#'
#' @section Errors:
#' An outcome model fit with weights other than 1 errors with class
#' `propensity_aipw_weighted_outcome_error`; use [ipw()] for an outcome model
#' weighted by the propensity score weights. Models fit to different rows error
#' with class `propensity_aipw_rows_mismatch_error`, which most often means the
#' outcome model dropped a row with a missing outcome that the propensity score
#' model kept. An estimand other than `"ate"` errors with class
#' `propensity_aipw_estimand_error`.
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' x1 <- rnorm(n)
#' z <- rbinom(n, 1, plogis(0.5 * x1))
#' y <- 1 + 2 * z + x1 + rnorm(n)
#' dat <- data.frame(x1, z, y)
#'
#' ps_mod <- glm(z ~ x1, family = binomial(), data = dat)
#'
#' # The outcome model is fit without weights.
#' outcome_mod <- lm(y ~ z * x1, data = dat)
#'
#' aipw(ps_mod, outcome_mod)
#'
#' @seealso [ipw()] for the weighted-regression estimator, and [ps_trim()] and
#'   [ps_refit()] for trimming the sample first.
#'
#' @name aipw-methods
#' @exportS3Method causalgenerics::aipw glm
#' @importFrom causalgenerics new_aipw
aipw.glm <- function(
  wt_mod,
  outcome_mod,
  ...,
  .data = NULL,
  estimand = "ate",
  conf_level = 0.95,
  effects = c("marginal", "conditional")
) {
  rlang::check_dots_empty()
  effects <- rlang::arg_match(effects)
  assert_class(outcome_mod, c("glm", "lm"))

  # The models are refused for what they are before the estimand is read, so a
  # model no estimand could be estimated from is reported as that.
  check_aipw_ps_family(wt_mod)
  check_aipw_additive(wt_mod, "wt_mod")
  check_aipw_additive(outcome_mod, "outcome_mod")
  estimand <- check_aipw_estimand(estimand)

  # The two refusals that set this estimator apart from `ipw()`, ahead of any
  # reading of the data: both concern how the models were fit, and the design
  # extraction below would otherwise meet a row mismatch as some other failure.
  check_aipw_unweighted_outcome(outcome_mod)
  check_aipw_rows(wt_mod, outcome_mod)

  spec <- aipw_spec_binary(
    wt_mod,
    outcome_mod,
    .data = .data,
    estimand = estimand
  )
  fit <- aipw_mestimation(spec, conf_level = conf_level)
  components <- ipw_component_models(wt_mod, outcome_mod, fit)

  new_aipw(
    estimand = spec$estimand,
    wt_mod = components$wt_mod,
    outcome_mod = components$outcome_mod,
    estimates = fit$estimates,
    se_method = "mestimation",
    fit = fit$fit,
    effects = effects
  )
}

#' @description
#' The `default` method refuses a `wt_mod` of any other class with an error of
#' class `propensity_method_error`.
#'
#' @name aipw-methods
#' @exportS3Method causalgenerics::aipw default
aipw.default <- function(
  wt_mod,
  outcome_mod,
  ...,
  .data = NULL,
  estimand = "ate",
  conf_level = 0.95,
  effects = c("marginal", "conditional")
) {
  rlang::check_dots_empty()

  # Propensity scores, trimmed or refit or not, are the likeliest thing to be
  # handed over in place of the model, since `ipw()` users build weights from
  # them. They carry no score equations to stack, so the remedy names the model
  # they came from.
  abort(
    c(
      "{.fun aipw} does not know how to handle {.arg wt_mod} of class \\
      {.cls {class(wt_mod)}}.",
      i = "{.arg wt_mod} must be a fitted propensity score model: a binomial \\
      {.cls glm} of a binary exposure.",
      i = "Propensity scores, including those from {.fun ps_trim} and \\
      {.fun ps_refit}, are not a model. To estimate on a trimmed sample, fit \\
      both models to the rows the trimming keeps."
    ),
    error_class = "propensity_method_error"
  )
}

# ---- checks -------------------------------------------------------------------

# The estimands the augmented estimator is written for. The arm weights and the
# tilt each one needs are in `aipw_binary_arms()`, which an estimand has to be
# added to before it can be added here.
aipw_estimands <- "ate"

# Read `estimand` as one of the supported estimands. An estimand `ipw()` knows
# but this estimator does not yet support is a different report from a value
# that names no estimand at all, since the first has a remedy in `ipw()`.
check_aipw_estimand <- function(estimand, call = rlang::caller_env()) {
  spelled <- rlang::is_string(estimand)

  if (spelled && estimand %in% aipw_estimands) {
    return(estimand)
  }

  if (spelled && estimand %in% ipw_estimands) {
    weight_fn <- paste0("wt_", estimand)
    abort(
      c(
        "{.fun aipw} does not yet support the {.val {estimand}} estimand.",
        i = "Supported estimands: {.val {aipw_estimands}}.",
        i = "{.fun ipw} estimates the {.val {estimand}} from an outcome model \\
        weighted with {.fun {weight_fn}}."
      ),
      error_class = "propensity_aipw_estimand_error",
      call = call
    )
  }

  found <- if (spelled) {
    "{.val {estimand}} is not one of them."
  } else {
    "{.arg estimand} has class {.cls {class(estimand)}} and length \\
    {length(estimand)}; an estimand is a single string."
  }

  abort(
    c(
      "{.arg estimand} must name an estimand {.fun aipw} supports.",
      x = found,
      i = "Supported estimands: {.val {aipw_estimands}}."
    ),
    error_class = "propensity_aipw_estimand_error",
    call = call
  )
}

# The propensity score model of a binary exposure has a binomial family. A
# gaussian fit is the model `ipw()` reads a continuous exposure off, which the
# augmented estimator does not cover, so the refusal names where that exposure
# is estimated.
check_aipw_ps_family <- function(wt_mod, call = rlang::caller_env()) {
  family <- wt_mod[["family"]]
  if (is_binomial_family(family)) {
    return(invisible(TRUE))
  }

  described <- if (is.list(family) && family_is_named(family)) {
    "{.arg wt_mod} was fit with {.code {model_family_label(family)}}."
  } else {
    "{.arg wt_mod} names no family {.fun aipw} can read an exposure from."
  }

  abort(
    c(
      "{.fun aipw} supports a binary exposure, modeled by a propensity score \\
      model with a binomial family.",
      x = described,
      i = "Refit {.arg wt_mod} with {.fun stats::binomial}. For a continuous \\
      exposure, use {.fun ipw} with a weighted outcome model."
    ),
    error_class = "propensity_model_family_error",
    call = call
  )
}

# Both models are stacked at the unpenalized score of a glm or lm. An additive
# fit's coefficients are the root of a penalized score instead, so the solver
# would move them to a fit the caller never made and report on that one.
check_aipw_additive <- function(mod, arg, call = rlang::caller_env()) {
  if (!inherits(mod, "gam")) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun aipw} stacks {.arg {arg}} at the unpenalized score of a \\
      {.fun stats::glm}.",
      x = "{.arg {arg}} has class {.cls {class(mod)}}, whose coefficients are \\
      the root of a penalized score instead.",
      i = "Refit {.arg {arg}} as a {.fun stats::glm}, writing the shape each \\
      smooth term carries out as columns of the formula."
    ),
    error_class = "propensity_method_error",
    call = call
  )
}

# The outcome model of an augmented estimator is fit without weights: the
# weights are built from the propensity score model and applied to its
# residuals. A weighted outcome model is the one `ipw()` takes, and passing it
# here would apply the weights twice, so it is refused with a pointer there.
# Unit weights change nothing about the fit and pass.
check_aipw_unweighted_outcome <- function(
  outcome_mod,
  call = rlang::caller_env()
) {
  weights <- ipw_model_prior_weights(outcome_mod)
  if (is.null(weights) || all(weights == 1)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun aipw} takes an outcome model fit without weights.",
      x = "{.arg outcome_mod} was fit with {.arg weights} other than 1.",
      i = "{.fun aipw} builds the weights the outcome model's residuals are \\
      averaged with from {.arg wt_mod}, so the outcome model carries none. \\
      Refit {.arg outcome_mod} without {.arg weights}.",
      i = "To estimate the effect from an outcome model weighted with the \\
      propensity score weights, use {.fun ipw}."
    ),
    error_class = "propensity_aipw_weighted_outcome_error",
    call = call
  )
}

# Both models enter the stack over one set of units, so they have to have been
# fit to the same rows. The fitted values each fit keeps are read rather than
# its model frame: they are there without reevaluating the fitting call, they
# exclude the rows a fit dropped whatever its `na.action`, and they are named by
# the rows of the data the fit was given.
#
# The usual cause is a missing outcome. The outcome model drops the row and the
# propensity score model, which never reads the outcome, keeps it, and solving
# the two over either set of rows would describe a model that was not fit.
check_aipw_rows <- function(wt_mod, outcome_mod, call = rlang::caller_env()) {
  ps_rows <- names(wt_mod$fitted.values)
  out_rows <- names(outcome_mod$fitted.values)
  n_ps <- length(wt_mod$fitted.values)
  n_out <- length(outcome_mod$fitted.values)

  headline <- "{.arg wt_mod} and {.arg outcome_mod} must be fit to the same \\
  rows."
  remedy <- c(
    i = "A missing outcome is the usual cause: the outcome model drops that \\
    row, and the propensity score model, which does not read the outcome, \\
    keeps it.",
    i = "Fit both models to the same data frame, with the rows missing a value \\
    either model reads removed."
  )

  if (!identical(n_ps, n_out)) {
    abort(
      c(
        headline,
        x = "{.arg wt_mod} was fit to {n_ps} observation{?s}.",
        x = "{.arg outcome_mod} was fit to {n_out} observation{?s}.",
        remedy
      ),
      error_class = "propensity_aipw_rows_mismatch_error",
      call = call
    )
  }

  if (is.null(ps_rows) || is.null(out_rows) || identical(ps_rows, out_rows)) {
    return(invisible(TRUE))
  }

  only_ps <- setdiff(ps_rows, out_rows)
  differs <- if (length(only_ps) > 0) {
    c(
      x = "Both were fit to {n_ps} observations, but {.arg wt_mod} keeps \\
      {cli::qty(length(only_ps))}row{?s} {.val {only_ps}}, which \\
      {.arg outcome_mod} does not."
    )
  } else {
    c(
      x = "Both were fit to the same {n_ps} rows, but in a different order."
    )
  }

  abort(
    c(headline, differs, remedy),
    error_class = "propensity_aipw_rows_mismatch_error",
    call = call
  )
}

# ---- spec ---------------------------------------------------------------------

# The spec the augmented stack is solved from. It has the shape of the binary
# `ipw()` spec, so the estimates table, the variance diagnostics, and the
# component models are read off it by the same code, and it differs where the
# estimator does: the outcome model carries no weights, and the estimand comes
# from the argument rather than from weights that record one.
aipw_spec_binary <- function(
  ps_mod,
  outcome_mod,
  .data = NULL,
  estimand = "ate",
  call = rlang::caller_env()
) {
  check_ipw_ps_response(ps_mod, fn = "aipw", call = call)
  check_ipw_offset(outcome_mod, fn = "aipw", call = call)
  check_ipw_outcome_response(outcome_mod, fn = "aipw", call = call)
  check_ipw_outcome_family(outcome_mod, fn = "aipw", call = call)
  check_ipw_ps_case_weights(ps_mod, fn = "aipw", call = call)

  # The link is read from the fit and stacked as fit. The three supported are
  # the ones the propensity score block is written for; `ipw_inv_link()` serves
  # the outcome links too and would accept a log link here without complaint.
  ps_link <- ps_mod$family$link
  ps_link_supported <- c("logit", "probit", "cloglog")
  if (!isTRUE(ps_link %in% ps_link_supported)) {
    abort(
      c(
        "{.fun aipw} does not support the {.val {ps_link}} link for a binary \\
        propensity score model.",
        i = "Supported links: {.val {ps_link_supported}}.",
        i = "Refit {.arg wt_mod} with a supported link."
      ),
      error_class = "propensity_ipw_link_error",
      call = call
    )
  }

  exposure_name <- fmla_extract_left_chr(ps_mod)
  check_ipw_outcome_exposure(outcome_mod, exposure_name, call = call)

  extracted <- ipw_extract_ps_design(
    ps_mod,
    outcome_mod,
    .data = .data,
    exposure_name = exposure_name,
    check_exposure_levels = TRUE,
    call = call
  )

  designs <- ipw_binary_designs(
    outcome_mod,
    extracted$exposure,
    exposure_name,
    extracted$mm_data,
    rebuilt = !is.null(.data),
    fn = "aipw",
    call = call
  )

  list(
    exposure_type = "binary",
    estimand = estimand,
    n = length(designs$z),
    exposure = designs$z,
    exposure_levels = as.character(designs$exposure_values),
    ps = list(
      X = extracted$ps_X,
      link = ps_link,
      coefs = stats::coef(ps_mod),
      k = 2L
    ),
    stab = list(stabilized = FALSE, score = NULL, model = NULL),
    outcome = list(
      X = model.matrix(outcome_mod),
      y = ipw_outcome_numeric(extracted$outcome),
      family = designs$family,
      link = designs$link,
      coefs = stats::coef(outcome_mod),
      X_counterfactual = list(X1 = designs$x1, X0 = designs$x0),
      weights = NULL
    ),
    contrasts = designs$contrasts,
    by = NULL,
    focal_level = NULL,
    reference_level = NULL
  )
}

# ---- estimating equations -----------------------------------------------------

# The quantities an estimand standardizes and augments with, as functions of
# the propensity scores `e` and the 0/1 exposure `z`. `tilt` is the h(e) the
# outcome model's predictions are averaged over, with `NULL` standing for the
# constant one, and `w1` and `w0` are the weights each arm's residuals are
# averaged with. Each arm's mean is then
#
#   mu_a = sum(h m_a) / sum(h) + sum(w_a (y - m_a)) / sum(w_a).
#
# For the ate the tilt is one and the arm weights are the inverse probability
# weights of the arm a unit was observed in.
aipw_binary_arms <- function(estimand) {
  switch(
    estimand,
    ate = function(e, z) {
      list(tilt = NULL, w1 = z / e, w0 = (1 - z) / (1 - e))
    }
  )
}

# Theta for the augmented stack, seeded at the plug-in solution so the solver
# starts at the root: the fitted coefficients of both models, the standardized
# predictions `nu`, the weighted residual means `delta`, their sums `mu`, and
# the contrasts of the means. The blocks the binary `ipw()` stack carries and
# this one does not are laid out empty, so the estimates table reads both
# layouts by the same names.
aipw_theta_layout <- function(spec, call = rlang::caller_env()) {
  inv_ps <- ipw_inv_link(spec$ps$link, call = call)
  e <- inv_ps(as.vector(spec$ps$X %*% spec$ps$coefs))

  # A score of exactly 0 or 1 leaves an arm weight undefined. The rebuild uses
  # the link's mathematical inverse, which saturates where the family's clamped
  # one would not, so a fit it cannot represent is refused rather than solved.
  check_ipw_ps_separation(sum(e == 0 | e == 1), call = call)

  beta <- spec$outcome$coefs
  inv_out <- ipw_inv_link(spec$outcome$link, call = call)
  m1 <- inv_out(as.vector(spec$outcome$X_counterfactual$X1 %*% beta))
  m0 <- inv_out(as.vector(spec$outcome$X_counterfactual$X0 %*% beta))
  y <- spec$outcome$y

  arms <- aipw_binary_arms(spec$estimand)(e, spec$exposure)
  h <- arms$tilt

  nu <- if (is.null(h)) {
    c(nu1 = mean(m1), nu0 = mean(m0))
  } else {
    c(nu1 = stats::weighted.mean(m1, h), nu0 = stats::weighted.mean(m0, h))
  }
  delta <- c(
    delta1 = stats::weighted.mean(y - m1, arms$w1),
    delta0 = stats::weighted.mean(y - m0, arms$w0)
  )
  mu <- c(mu1 = nu[[1]] + delta[[1]], mu0 = nu[[2]] + delta[[2]])

  ipw_layout_blocks(
    list(
      ps = spec$ps$coefs,
      out = beta,
      nu = nu,
      delta = delta,
      mu = mu,
      contrast = ipw_init_contrasts(spec$contrasts, mu[[1]], mu[[2]])
    ),
    c(
      "ps",
      "stab",
      "out",
      "nu",
      "delta",
      "mu",
      "contrast",
      "by_mu",
      "by_contrast"
    )
  )
}

# The stacked estimating functions, in the order theta is laid out: the
# propensity score model's binomial score at its own link, the outcome model's
# unweighted score, the standardized predictions, the weighted residual means,
# the augmented means as their sums, and the contrasts. The scores and the arm
# weights are recomputed from the propensity score block on every evaluation,
# so the sandwich variance accounts for the propensity score model having been
# estimated, and the outcome model's predictions from its own block, so it
# accounts for that model too.
#
# The mean rows hold no data. Each mean is a fixed function of the parameters
# before it, so its row contributes nothing to the meat at the root and its
# variance is read off the bread.
aipw_psi_binary <- function(spec, layout, call = rlang::caller_env()) {
  idx <- layout$idx
  x_ps <- spec$ps$X
  ps_link <- spec$ps$link
  inv_ps <- ipw_inv_link(ps_link, call = call)
  z <- spec$exposure
  x_out <- spec$outcome$X
  y <- spec$outcome$y
  family <- spec$outcome$family
  out_link <- spec$outcome$link
  inv_out <- ipw_inv_link(out_link, call = call)
  x1 <- spec$outcome$X_counterfactual$X1
  x0 <- spec$outcome$X_counterfactual$X0
  contrasts <- spec$contrasts
  arms_fn <- aipw_binary_arms(spec$estimand)
  n <- spec$n
  # Built once for the fit, so the report survives the solver's repeated
  # visits to the same undefined means.
  reporter <- ipw_contrast_reporter()

  function(theta) {
    th_ps <- theta[idx$ps]
    th_out <- theta[idx$out]
    th_nu <- theta[idx$nu]
    th_delta <- theta[idx$delta]
    th_mu <- theta[idx$mu]
    th_con <- theta[idx$contrast]

    ps_rows <- deli::ee_glm(
      th_ps,
      X = x_ps,
      y = z,
      distribution = "binomial",
      link = ps_link
    )
    e <- inv_ps(as.vector(x_ps %*% th_ps))

    out_rows <- ipw_outcome_rows(th_out, x_out, y, family, out_link, NULL)
    m1 <- inv_out(as.vector(x1 %*% th_out))
    m0 <- inv_out(as.vector(x0 %*% th_out))

    arms <- arms_fn(e, z)
    h <- arms$tilt
    nu_rows <- rbind(m1 - th_nu[[1]], m0 - th_nu[[2]])
    if (!is.null(h)) {
      nu_rows <- rbind(h * nu_rows[1, ], h * nu_rows[2, ])
    }
    delta_rows <- rbind(
      arms$w1 * (y - m1 - th_delta[[1]]),
      arms$w0 * (y - m0 - th_delta[[2]])
    )
    mu_rows <- rbind(
      rep(th_nu[[1]] + th_delta[[1]] - th_mu[[1]], n),
      rep(th_nu[[2]] + th_delta[[2]] - th_mu[[2]], n)
    )

    con_rows <- ipw_contrast_rows(
      contrasts,
      th_mu[[1]],
      th_mu[[2]],
      th_con,
      n,
      reporter = reporter
    )

    ipw_stack(list(ps_rows, out_rows, nu_rows, delta_rows, mu_rows, con_rows))
  }
}

# Lay out, build, and solve the augmented stack. The outcome model's rank guard
# runs first for the reason it does in `ipw_mestimation()`, after the checks on
# the counterfactual designs the spec has already made.
aipw_mestimation <- function(
  spec,
  conf_level = 0.95,
  call = rlang::caller_env()
) {
  check_ipw_model_rank(spec$outcome$coefs, "outcome_mod", call = call)

  layout <- aipw_theta_layout(spec, call = call)
  psi <- aipw_psi_binary(spec, layout, call = call)

  ipw_mestimation_solve(
    spec,
    layout,
    psi,
    conf_level = conf_level,
    fn = "aipw",
    call = call
  )
}
