# The binary route's reading of an additive propensity score model.
#
# A binomial `mgcv::gam()` is a logistic regression on a smooth basis, fit by
# penalized likelihood, so its coefficients are the root of the logistic score
# of that basis less the penalty its smoothing parameters define:
#
#   X'(z - e(X alpha)) - S_lambda alpha = 0.
#
# The binary route stacks that equation in place of the unpenalized score it
# writes for a `glm`, with the smoothing parameters held at the values the fit
# reports. Everything else about the route is the `glm` one: the weights are
# rebuilt from the fitted probabilities, the estimands and the outcome models
# are the ones it already accepts, and the design is the basis the fit was
# built on, which `model.matrix()` and `ipw_rebuild_design()` both return for an
# additive fit.
#
# Holding the smoothing parameters fixed is the approximation the gaussian
# route makes as well. The sandwich carries none of the uncertainty of having
# chosen them, and what it reports for the coefficients is the frequentist
# covariance of the penalized fit rather than the Bayesian one mgcv reports by
# default.

# The links the binary route stacks a propensity score model through. The
# refusal of every other link is the `glm` route's, made where the spec resolves
# the link, so an additive fit through one of them is left to it rather than
# read here.
ipw_binary_gam_links <- c("logit", "probit", "cloglog")

# The penalty and the design an additive propensity score model of a binary
# exposure is stacked with, or `NULL` for a model that is not an additive fit
# or that the binary route refuses for its link. A fit whose penalty cannot be
# rebuilt from its record, because it holds a parametric penalty or was made
# under a smoothing floor, is refused here with the conditions the gaussian
# route raises for the same fits, and a separated fit with the condition a
# separated `glm` raises.
#
# Prior weights are not read here: the score checked against the fit is
# weighted by them, so a case-weighted fit passes, and it is refused by name
# where a case-weighted `glm` is.
#
# `read_at_fit` is `TRUE` for the linearization, which reads the fit at the
# coefficients it reports and never solves for them again, and is passed on to
# the score check.
#
# `terms` is the fit's random-effect structure from `ipw_cluster_terms()`,
# which a caller that has already read it hands over. A fit with a random
# effect is read by `ipw_random_intercept()` as well, which refuses the
# families, links, classes, and criteria the stacked system has no equations
# for with one, and the result holds the reading as `re`. A fit with a single
# random intercept is stacked by the rows of `ipw_re_binary_block()` instead
# of the penalized score, and one whose cluster terms are blocks by those of
# `ipw_re_binary_local_block()`: its `kind` is `"gam_re"`, it has no penalty,
# and `re` holds the block.
ipw_binary_gam_model <- function(
  ps_mod,
  label = "wt_mod",
  role = "binary propensity score model",
  read_at_fit = FALSE,
  terms = ipw_cluster_terms(ps_mod, label = label, call = call),
  call = rlang::caller_env()
) {
  if (!inherits(ps_mod, "gam")) {
    return(NULL)
  }

  link <- ps_mod$family$link
  if (is.null(terms) && !isTRUE(link %in% ipw_binary_gam_links)) {
    return(NULL)
  }

  # A fit separated so that its probabilities reach 0 or 1 stops its
  # iterations before its score reaches zero, so the score check below would
  # refuse it for a gap that is a symptom. It is refused here for the
  # separation instead, with the condition a separated `glm` raises. The
  # check runs before the random effect is read, since a separated fit is
  # separated in its fixed effects: the penalty keeps the
  # predicted effect of a group finite even when every unit in it is treated.
  check_ipw_ps_saturation(ps_mod$linear.predictors, link = link, call = call)

  re <- ipw_random_intercept(
    ps_mod,
    route = "binary",
    terms = terms,
    label = label,
    call = call
  )

  # A single random intercept, and cluster terms that are blocks of random
  # intercepts, slopes, nested intercepts, and factor-smooths, are stacked
  # with the cluster as the unit, by the scores of the criterion their
  # variances were chosen by. Every other fit with a random effect keeps the
  # penalized score, with its smoothing parameters held at the fit's, until
  # its own rows are written. A fit made with case weights is refused by name
  # further along, so it is not read here.
  weights <- ipw_model_prior_weights(ps_mod)
  route <- if (is.null(weights) || all(weights == 1)) {
    ipw_re_route(ps_mod, re)
  }
  scalar <- !is.null(route)

  # The penalized score is checked for every fit, a random intercept's
  # included, so a fit with a penalty the record does not describe is
  # refused. An offset is supported on the random-intercept route, so its
  # score is read with the offset added to the linear predictor.
  score <- ipw_binary_ps_score(link)
  residual <- ipw_binary_ps_residual(link)
  if (scalar) {
    offset <- ipw_re_fit_offset(ps_mod)
    score <- ipw_binary_ps_score(link, offset = offset)
    residual <- ipw_binary_ps_residual(link, offset = offset)
  }

  fit <- ipw_gam_penalized_fit(
    ps_mod,
    score = score,
    residual = residual,
    label = label,
    role = role,
    read_at_fit = read_at_fit
  )

  # The refusal is raised through the registry's own check, which glues the
  # reason against the entry it was written for.
  check_ipw_continuous_model(fit, call = call)

  if (!scalar) {
    fit$re <- re
    return(fit)
  }

  # The block records whether the fit is at the optimum of its criterion,
  # whether it has two groups or more, and whether the fit and the stack agree
  # about which shared columns are identified. A fit that fails any of these
  # is refused.
  block <- if (identical(route, "local")) {
    ipw_re_binary_local_block(ps_mod, re, fit$design, label, call)
  } else {
    ipw_re_binary_block(ps_mod, re, fit$design, label, call)
  }
  if (!is.na(block$refusal)) {
    entry <- ipw_continuous_entry(
      kind = "gam_re",
      classes = class(ps_mod),
      link = link,
      stackable = FALSE,
      label = label,
      role = role,
      error_class = switch(
        block$refusal,
        groups = ipw_re_error_class("propensity_ipw_re_groups_error"),
        rank = ,
        conditioning = "propensity_ipw_rank_error",
        score = ipw_re_error_class("propensity_ipw_re_score_error"),
        single_exposure = "propensity_ipw_single_exposure_cluster_error"
      ),
      reason = switch(
        block$refusal,
        groups = ipw_re_groups_reason(identical(route, "local")),
        rank = ipw_re_rank_reason(),
        conditioning = ipw_re_conditioning_reason(
          block$penalized,
          block$smoothing
        ),
        score = ipw_re_score_reason("on the logit scale"),
        single_exposure = ipw_re_single_exposure_reason()
      )
    )
    entry$re <- block
    check_ipw_continuous_model(entry, call = call)
  }

  fit$kind <- "gam_re"
  fit$penalty <- NULL
  fit$re <- block
  fit
}

# The equation a binary propensity score model's coefficients solve: the
# binomial score through the fit's link, less the penalty an additive fit was
# made under. The penalty is spread across the columns of the psi matrix the
# way the gaussian route spreads it, so the column sums are the penalized score
# and the bread picks up the penalized information divided by the sample size.
# `offset` is added to the linear predictor of each unit.
ipw_binary_ps_score <- function(link, penalty = NULL, offset = NULL) {
  fns <- list(
    score = function(alpha, X, y) {
      deli::ee_glm(
        alpha,
        X = X,
        y = y,
        distribution = "binomial",
        link = link,
        offset = offset
      )
    }
  )

  if (is.null(penalty)) {
    return(fns$score)
  }

  ipw_penalized_score_fns(fns, penalty)$score
}

# The factor the binomial score through `link` multiplies each design column by
# at a unit: `(z - e) e' / (e (1 - e))`, where `e'` is the derivative of the
# probability in the linear predictor, which is `z - e` for the logit link.
# `ipw_gam_score_gap()` reads the scale of an additive fit's score from it.
# `offset` is added to the linear predictor of each unit.
ipw_binary_ps_residual <- function(link, offset = NULL) {
  link_fns <- stats::make.link(link)
  if (is.null(offset)) {
    offset <- 0
  }

  function(alpha, X, y) {
    eta <- offset + as.vector(X %*% alpha)
    e <- link_fns$linkinv(eta)
    (y - e) * link_fns$mu.eta(eta) / (e * (1 - e))
  }
}
