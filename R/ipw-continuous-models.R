# The propensity score models a continuous exposure's sandwich can be built
# from, and the refusals for the ones it cannot.
#
# Weights for a continuous exposure are a ratio of densities centered on the
# conditional mean the propensity score model fits, so the stacked system has to
# carry that model's own score: the equation its coefficients solve. A class
# whose coefficients solve a different equation would drift to the root of the
# one stacked here, and the estimates would describe a model the user never fit.
# The registry is therefore a list of the classes whose score can be written
# down, and every class is named rather than reached by inheritance.
#
# What the registry returns is data rather than a decision. `stackable` says
# whether the score exists here, `reason` says why not when it does not, and the
# caller that needs a stacked system asks for the refusal by calling
# `check_ipw_continuous_model()`. A class the registry has never heard of, and a
# link no propensity score model here is written for, are refused on the spot
# instead: neither describes a model this path could stack under any standard
# error method.
#
# Lookup is in class order rather than by inheritance, so a `gam` is read as a
# `gam` rather than as the `glm` it inherits from, and an `rlm` as an `rlm`
# rather than as the `lm` it inherits from.
#
# `hint` is the remedy every refusal here ends on, which the route asking for
# the entry supplies. The package computes no standard error for these fits, so
# the remedy is a bootstrap of the whole pipeline written by hand; a route where
# even that does not apply supplies a hint of its own.
#
# `label` is what a refusal calls the model it refused. The single-dose route
# reads it out of `wt_mod`, which is the argument the model arrived in; the
# joint route reads a dose out of a container of two models, where `wt_mod`
# names the container and the component has a name of its own.
ipw_continuous_model <- function(
  ps_mod,
  hint = ipw_continuous_resample_hint(),
  label = "wt_mod",
  role = "propensity score model",
  call = rlang::caller_env()
) {
  ps_class <- class(ps_mod)

  if (inherits(ps_mod, "gam")) {
    return(ipw_continuous_gam_entry(
      ps_mod,
      ps_class,
      hint = hint,
      label = label,
      role = role,
      call = call
    ))
  }

  if (inherits(ps_mod, "rlm")) {
    return(ipw_continuous_rlm_entry(
      ps_mod,
      ps_class,
      hint = hint,
      label = label,
      role = role
    ))
  }

  if (inherits(ps_mod, "glm")) {
    # The stacked score is the one deli writes for a normal model, so a family
    # whose spread changes with its fitted values is refused before its link is
    # read: there is no single conditional density for the weights to divide by
    # and no equation here that its coefficients solve.
    check_ipw_continuous_ps_family(
      ps_mod,
      label = label,
      role = role,
      call = call
    )

    link <- ps_mod$family$link
    check_ipw_continuous_ps_link(
      link,
      label = label,
      role = role,
      call = call
    )

    return(ipw_continuous_entry(kind = "glm", link = link, stackable = TRUE))
  }

  if (identical(ps_class, "lm")) {
    return(ipw_continuous_entry(
      kind = "lm",
      link = "identity",
      stackable = TRUE
    ))
  }

  abort(
    c(
      "{.fun ipw} supports only {.fun stats::lm}, gaussian \\
      {.fun stats::glm}, {.fun MASS::rlm}, or {.fun mgcv::gam} as the {role} \\
      of a continuous exposure.",
      x = "{.arg {label}} has class {.cls {ps_class}}.",
      i = "Each of those is read as the class it is rather than by what it \\
      inherits from, so a subclass of one of them reaches this refusal too.",
      i = "Refit {.arg {label}} with {.fun stats::lm} or \\
      {.code stats::glm(family = gaussian())}."
    ),
    error_class = "propensity_class_error",
    call = call
  )
}

# The entry an additive fit gets. `mgcv::gam()` is read as the penalized least
# squares it is, with its smoothing parameters held at the values the fit
# reports: its design is the smooth basis it was built on rather than the
# columns its formula names, and the equation its coefficients solve is the
# least-squares score of that basis less the penalty those smoothing parameters
# define.
#
# Holding the smoothing parameters fixed is what makes the score writable at
# all, and it is also the approximation. The system conditions on the smoothing
# choice rather than estimating it, so the variance it reports carries none of
# that choice's uncertainty, and what it reports for the coefficients is the
# frequentist covariance of a penalized fit rather than the Bayesian one mgcv
# reports by default. The family and link envelope is the one every other
# gaussian fit here has, and it is checked in the same place.
ipw_continuous_gam_entry <- function(
  ps_mod,
  classes = class(ps_mod),
  hint = ipw_continuous_resample_hint(),
  label = "wt_mod",
  role = "propensity score model",
  call = rlang::caller_env()
) {
  # A fit with a random effect is refused first for a family, link, or
  # criterion the stacked system has no equations for with one, so that its
  # refusal names the random effect rather than a gap in the penalized score.
  re <- ipw_random_intercept(
    ps_mod,
    route = "continuous",
    label = label,
    call = call
  )

  check_ipw_continuous_ps_family(
    ps_mod,
    label = label,
    role = role,
    call = call
  )

  link <- ps_mod$family$link
  check_ipw_continuous_ps_link(
    link,
    label = label,
    role = role,
    call = call
  )

  # A single random intercept, and cluster terms that are blocks of random
  # intercepts, slopes, nested intercepts, and factor-smooths, are stacked
  # with the cluster as the unit, by the scores of the criterion their
  # variances were chosen by. Every other fit with a random effect keeps the
  # penalized score, with its smoothing parameters held at the fit's, until
  # its own rows are written. A fit made with case weights solves a weighted
  # criterion, which is refused by name further along, so it is not read as
  # the unweighted one here.
  weights <- ipw_model_prior_weights(ps_mod)
  route <- if (is.null(weights) || all(weights == 1)) {
    ipw_re_route(ps_mod, re)
  }
  scalar <- !is.null(route)
  kind <- if (scalar) "gam_re" else "gam"

  # The penalized score is checked for every fit, a random intercept's
  # included. With a penalty the record does not describe, such as a floor
  # from `min.sp`, the predicted intercepts are not the ones the variances
  # imply. An offset is supported on the random-intercept route, so its score
  # is read with the offset subtracted from the dose.
  score <- ipw_continuous_link_fns(link)$score
  residual <- ipw_continuous_residual(link)
  if (scalar) {
    offset <- ipw_re_fit_offset(ps_mod)
    unshifted_score <- score
    unshifted_residual <- residual
    score <- function(alpha, X, y) unshifted_score(alpha, X, y - offset)
    residual <- function(alpha, X, y) unshifted_residual(alpha, X, y - offset)
  }

  fit <- ipw_gam_penalized_fit(
    ps_mod,
    score = score,
    residual = residual,
    classes = classes,
    hint = hint,
    label = label,
    role = role
  )

  if (!fit$stackable) {
    return(ipw_continuous_entry(
      kind = kind,
      classes = classes,
      link = link,
      stackable = FALSE,
      label = label,
      role = role,
      error_class = fit$error_class,
      reason = fit$reason
    ))
  }

  if (!scalar) {
    return(ipw_continuous_entry(
      kind = "gam",
      link = link,
      stackable = TRUE,
      penalty = fit$penalty,
      design = fit$design,
      re = re
    ))
  }

  # The block records whether the fit is at the optimum of its criterion,
  # whether it has two groups or more, and whether the fit and the stack agree
  # about which shared columns are identified. A fit that fails any of these
  # is refused on the stacked route, as every other fit this registry has no
  # equation for is.
  block <- if (identical(route, "local")) {
    ipw_re_gaussian_local_block(ps_mod, re, fit$design)
  } else {
    ipw_re_gaussian_block(ps_mod, re, fit$design)
  }
  if (!is.na(block$refusal)) {
    entry <- ipw_continuous_entry(
      kind = "gam_re",
      classes = classes,
      link = link,
      stackable = FALSE,
      label = label,
      role = role,
      error_class = switch(
        block$refusal,
        groups = ipw_re_error_class("propensity_ipw_re_groups_error"),
        rank = ,
        conditioning = "propensity_ipw_rank_error",
        score = ipw_re_error_class("propensity_ipw_re_score_error")
      ),
      reason = switch(
        block$refusal,
        groups = ipw_re_groups_reason(identical(route, "local")),
        rank = ipw_re_rank_reason(),
        conditioning = ipw_re_conditioning_reason(
          block$penalized,
          block$smoothing
        ),
        score = ipw_re_score_reason()
      )
    )
    entry$re <- block
    return(entry)
  }

  ipw_continuous_entry(
    kind = "gam_re",
    link = link,
    stackable = TRUE,
    design = fit$design,
    re = block,
    label = label,
    role = role
  )
}

# The penalty an additive fit was made under and the design it is read at, or
# the refusal for a fit whose penalty cannot be rebuilt from its record. Every
# route that stacks an `mgcv::gam()` at its penalized score reads the fit
# through here, so the gaussian dose model and the binomial propensity score
# model of a binary exposure are refused on the same terms. `score` is the
# unpenalized score of the fit's family and link, and `residual` the per-unit
# factor that score multiplies each design column by, which are all that differ
# between them.
#
# What comes back has the shape of a registry entry: `stackable`, and either
# the `penalty` and `design` a stacked fit carries or the `error_class` and
# `reason` its refusal raises. The reasons are glued where they are raised, so
# they read the model's classes, its label, and its role out of the entry, and
# the entry carries all three.
#
# `read_at_fit` says whether the caller reads the fit at the coefficients it
# reports rather than solving for them again, as the linearization does. Only
# then is a probit or cloglog `bam()` held to the wider tolerance its
# convergence leaves.
ipw_gam_penalized_fit <- function(
  ps_mod,
  score,
  residual,
  classes = class(ps_mod),
  hint = ipw_continuous_resample_hint(),
  label = "wt_mod",
  role = "propensity score model",
  read_at_fit = FALSE
) {
  refusal <- function(reason) {
    list(
      kind = "gam",
      classes = classes,
      label = label,
      role = role,
      stackable = FALSE,
      error_class = c(
        "propensity_ipw_se_method_unavailable_error",
        "propensity_method_error"
      ),
      reason = reason
    )
  }

  smoothing <- ipw_gam_smoothing_parameters(ps_mod)

  # A fit holding a penalty this path cannot place is refused rather than
  # stacked without it: a penalty left out of the score moves its root, and the
  # solve would walk the coefficients off the fit the user has.
  if (is.null(smoothing)) {
    return(refusal(c(
      "{.fun ipw} reconstructs the penalty for a {.cls {entry$classes}} \\
      {entry$role} from its smooth terms.",
      x = "{.arg {entry$label}} has more smoothing parameters than its \\
      smooth terms account for. A penalty on a parametric term, such as \\
      one specified with {.arg paraPen}, adds smoothing parameters.",
      i = "Refit {.arg {entry$label}} with penalties only on smooth terms.",
      i = hint
    )))
  }

  penalty <- ipw_gam_penalty(ps_mod, smoothing)

  # The design is the smooth basis the fit has to evaluate, which is the larger
  # part of what reading an additive fit costs, and it is the same matrix
  # wherever it is read: the score checked below and the psi function's own
  # multiply are both written against it. It is therefore built once here and
  # travels on the entry to every reader.
  design <- ipw_gam_design(ps_mod)

  # A fit whose own coefficients are not at the root of the score built from its
  # record is refused for the same reason, one step later and on the arithmetic
  # rather than on a count. `min.sp` is one shape that reaches here: it puts a
  # floor under the smoothing parameters, adds that floor to the penalty, and
  # records the smoothing parameters as excluding it, so the penalty rebuilt
  # from the record is not the one the fit was made under and nothing in the
  # fitted object says so. A fixed penalty from `H` and an offset, which the
  # score here does not carry, leave the same gap. A `t2()` smooth leaves it in
  # a `gam()` fit, though a `bam()` fit holds one at its root. A binomial fit
  # separated so that its fitted probabilities reach 0 or 1, whose iterations
  # stop before its score reaches zero, leaves it as well, but the binary route
  # refuses that fit for its separation before asking here. The score is the
  # check that no field is, so the refusal names the gap and lists those as
  # causes rather than claiming any one.
  #
  # The tolerance is on each element of the score per unit of case weight,
  # read against the root mean square of its design column and of the
  # residuals, so it reads the same at any sample size, at any scale of the
  # weights, and at any scale of a covariate or of the dose: the score and the
  # gap a record that misses it leaves both grow with each of those. A `gam()`
  # fit, and a gaussian `bam()`, which is solved directly, sit five or more
  # orders of magnitude below it, and a floor small enough to move the
  # smoothing parameters in their fourth significant digit already sits above
  # it at the sample size the fixtures use. That last margin is the one thing
  # here that is not a property of the check: what passes is a floor whose
  # effect on the stacked fit is proportionally below the tolerance, and at a
  # larger sample size a floor of the same relative size can fall under it. A
  # probit or cloglog `bam()`, read at its own coefficients, is held to a
  # wider tolerance, for the reason given where that tolerance is set.
  gap <- ipw_gam_score_gap(ps_mod, score, residual, penalty, X = design)
  bam_iterated <- ipw_gam_bam_iterated(ps_mod)
  slow_link <- isTRUE(ps_mod$family$link %in% ipw_bam_slow_links)
  tolerance <- if (bam_iterated && slow_link && read_at_fit) {
    ipw_bam_score_tolerance
  } else {
    ipw_gam_score_tolerance
  }

  if (!isTRUE(gap < tolerance)) {
    convergence <- if (bam_iterated) {
      c(
        i = "This can also occur when {.fn mgcv::bam} stops iterating \\
        before convergence. In that case, refit the model with a smaller \\
        {.arg epsilon} in {.code control = mgcv::gam.control()}."
      )
    }
    return(refusal(c(
      "{.fun ipw} stacks a {.cls {entry$classes}} {entry$role} at the \\
      penalized score it reconstructs from the penalty the fit records.",
      x = "The reconstructed penalized score is not zero at the fitted \\
      coefficients of {.arg {entry$label}}. Solving the stacked equations \\
      would change those coefficients.",
      i = "Possible causes include a smoothing floor from {.arg min.sp}, a \\
      fixed penalty from {.arg H}, a {.fn t2} smooth, or an offset. The \\
      floor is added to the penalty but omitted from the smoothing \\
      parameters the fit reports. Refit {.arg {entry$label}} without the \\
      argument or term responsible.",
      convergence,
      i = hint
    )))
  }

  list(
    kind = "gam",
    classes = classes,
    label = label,
    role = role,
    stackable = TRUE,
    penalty = penalty,
    design = design
  )
}

# The design a fitted additive model is read at: the smooth basis it was built
# on, evaluated over the rows it was fit to. `mgcv` returns it for
# `model.matrix()` as for `predict(type = "lpmatrix")`, since they are the same
# call.
#
# For a `gam()` that call pads the design back to the full data under
# `na.exclude`, with a row of missing values for each row the fit dropped, while
# the response and the weights are the fit's own rows. Those rows are dropped
# again here, so the design is the one the fit's coefficients were estimated
# over. A `bam()` under `na.exclude` returns the design over the rows it kept
# and pads nothing, so the rows are dropped only from a design longer than the
# response.
#
# A fit that cannot be read at all, which is one keeping neither its design nor
# the frame to rebuild it from, has no design here and is refused further along
# by the score it leaves unreadable.
ipw_gam_design <- function(fit) {
  X <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  omitted <- stats::na.action(fit)
  padded <- !is.null(X) &&
    inherits(omitted, "exclude") &&
    nrow(X) > length(fit$y)
  if (padded) {
    X <- X[-as.integer(omitted), , drop = FALSE]
  }
  X
}

# How far a fitted additive model's coefficients sit from the root of the
# penalized score rebuilt from its record, with each element of the score read
# per unit of case weight and against the scale of its design column and of the
# residuals:
#
#   max_j |sum_i w_i x_ij r_i - (S_lambda alpha)_j| / (sum(w) * s_j),
#   s_j = sqrt(sum_i w_i x_ij^2 / sum(w)) * sqrt(sum_i w_i r_i^2 / sum(w)),
#
# where r_i is the factor unit i's contribution to every element of the
# unpenalized score carries: its residual, weighted as the family and link
# weight it. That is the residual itself for a gaussian fit through the
# identity link, `z - e` for a logit fit, and `(z - e) e' / (e (1 - e))` for
# any other binomial link. Each route passes its own as `residual`, beside the
# score it stacks.
#
# Each division takes a unit of measurement out of the check. For a fit made
# without case weights the total of the weights is the number of observations.
# A fit made with them solves a score on the scale of the weights, and so does
# the gap a record that misses it leaves, so dividing by their total reads both
# per unit of weight: a constant weight of 50 multiplies the gap of the same fit
# by about 50, and the check is not to refuse it for that. Element j of the
# score is likewise on the scale of design column j, and for a gaussian fit on
# the scale of the dose as well, and so is what a stopping rule or rounding
# leaves of it: a logit `bam()` at its default `epsilon` with a covariate
# entered in dollars has left gaps per unit of weight of up to 1e-3, which read
# at 4e-8 or below against that scale, and a gaussian `gam()` with an income in
# cents and a dose a million times its standard scale leaves one of about 3e-2,
# which reads at about 5e-13. Dividing by the root mean square of the
# column and of the residuals reads each element in its own units, so
# rescaling a column, the dose, or the weights leaves the gap where it was, and
# a gap of rounding reads as rounding whatever the units. A smooth column's
# penalty half is on the same scale as its data half, since the coefficients
# solve the two against each other, so the division reads a missing penalty in
# the same terms.
#
# The residual half of the scale is taken over every unit rather than over the
# units a column is supported on. A column that is zero but at a few units,
# such as a factor level or an indicator held by one unit, has a score summed
# over those units alone, and the fit puts their residuals at or near zero, so
# a scale read from that column's own contributions would shrink with the
# numerator and read the rounding the fit leaves there as a gap of order the
# square root of the share of units the column holds.
#
# The check is invariant to rescaling a column and not to shifting it. A
# column whose values sit far from zero beside their spread has a root mean
# square set by its mean, and reads as the intercept's column does, so a gap
# its spread alone would leave is read against a larger scale than that spread.
#
# A column of zeros, which `mgcv` keeps with a zero coefficient, has no scale of
# its own, so its column scale is taken as 1 and its element is read per unit of
# weight and against the residuals alone. That element is zero, so the division
# changes nothing.
#
# The data half is the score the route asking stacks, passed in as `score` and
# read at the fit's own design and response, and the penalty half is the one
# built from the fit's smoothing parameters. A fit whose record describes the
# penalty it was made under leaves the two at the same place, and the difference
# is the arithmetic of the solve rather than a quantity.
#
# The prior weights are the fit's own, so what is asked here is whether the
# record reproduces the fit's score rather than whether the fit is one this
# route can stack in every other respect: a fit made under case weights is
# refused by name further along, where the remedy is its own.
#
# The design is the one the entry built, since the score is read at the same
# basis the psi function multiplies later.
#
# A fit that cannot be read at all, which is one keeping neither its design nor
# its response, returns a gap of `NA` and is refused with the rest: a score that
# cannot be checked is not one to stack on. That branch is defensive rather than
# reachable from any fitting call known here: mgcv keeps the model frame even
# under `model = FALSE`, so `model.matrix()` and the response are there for
# every fit this route sees. A fit whose residuals are all zero returns `NA` as
# well, having no scale to read any element against.
ipw_gam_score_gap <- function(
  fit,
  score,
  residual,
  penalty,
  X = ipw_gam_design(fit)
) {
  if (is.null(X)) {
    return(NA_real_)
  }

  alpha <- stats::coef(fit)

  gap <- tryCatch(
    {
      y <- as.numeric(fit$y)
      weights <- fit$prior.weights
      if (is.null(weights)) {
        weights <- rep(1, length(y))
      }
      rms <- function(v) sqrt(sum(weights * v^2) / sum(weights))

      total <- as.vector(score(alpha, X = X, y = y) %*% weights)
      per_weight <- abs(total - as.vector(penalty %*% alpha)) / sum(weights)

      column_scale <- apply(X, 2, rms)
      column_scale[column_scale == 0] <- 1
      max(per_weight / (column_scale * rms(residual(alpha, X = X, y = y))))
    },
    error = function(e) NA_real_
  )

  if (!is.numeric(gap) || !is.finite(gap)) {
    return(NA_real_)
  }

  gap
}
# How close to the root of its own penalized score a fitted additive model's
# coefficients have to sit to be stacked, with the score read per unit of case
# weight and against the scale of each column and of the residuals, as
# `ipw_gam_score_gap()` reads it. The fits this route reads solve their score to
# rounding and the shapes it refuses miss it by orders of magnitude, so the
# tolerance is placed between the two with room on both sides rather than at
# either edge.
#
# Room on both sides is not the same as a bright line: what passes is a floor
# whose effect on the stacked fit is proportionally below the tolerance, which
# depends on the sample size the gap is read over as well as on the floor.
ipw_gam_score_tolerance <- 1e-6

# The tolerance for a `bam()` fit through a binomial probit or cloglog link,
# read at the coefficients it reports. All gaps here are read as
# `ipw_gam_score_gap()` reads them, per unit of case weight and against the
# scale of each column and of the residuals. `gam()` iterates its coefficients
# to the root of the penalized score, and leaves a gap of the order of 1e-11.
# `bam()` stops its penalized iterations when the relative change in the
# deviance falls below `epsilon`, 1e-7 by default, and the deviance is quadratic
# in the distance from its optimum, so that criterion holds the score only to
# the order of the square root of `epsilon`, and more loosely when the
# iterations converge slowly. A non-canonical link makes them converge slowly:
# at the default `epsilon`, probit and cloglog fits leave gaps of up to about
# 5e-5 across sample sizes from 500 to 100000, constant case weights from 0.02
# to 50, and a linear covariate standardized, in dollars, or as a calendar year.
# A cloglog fit with unit weights at a sample size of 20000 already leaves one
# of about 4e-6, and at a sample size of 200 under weights of 50, two cloglog
# fits in forty left gaps of about 4e-4 and 5e-4; sixteen of those forty had no
# gap to read, their fitted probabilities being within rounding of 1, and are
# refused for separation under linearization. Refit with `epsilon = 1e-13`,
# the fits checked leave gaps below 1e-10, so the gap comes from the stopping
# rule rather than from the weights or the record. Logit fits, whose iterations
# are Newton steps, sit below about 4e-8 at the default `epsilon` and gain
# nothing from a wider tolerance but the passage of the small floors and offsets
# it would let through, so they are held to the one a `gam()` is. The exception
# is a quasi-separated logit fit, such as one with a factor level held by a
# single unexposed unit, whose probability for that unit approaches zero slowly:
# from about 850 units on it has been seen to stop with gaps of about 1e-6 to
# 1e-5, and it is refused, with a smaller `epsilon` as the remedy the refusal
# names.
#
# The tolerance is the square root of the default `epsilon`, about 3e-4, six
# times the largest gap those fits leave at a sample size of 500 or more. The
# two small cloglog fits above sit just over it and are refused, with a smaller
# `epsilon` as the remedy. The shapes that matter more than they do either sit
# well above the tolerance or pass under any tolerance the ordinary fits allow.
# An offset of 0.1 leaves a gap of 1e-3 or more, a smoothing floor of 5 under
# REML, GCV.Cp, or ML that sits above the smoothing parameters the fit would
# choose leaves one of 2e-3 or more under unit case weights, a `paraPen` penalty
# is refused on its count before the score is read, and a `t2()` smooth is held
# at its root by `bam()`. A smaller floor or offset can pass. `bam()` ignores
# `min.sp` under its default fREML criterion and under NCV, and honors it under
# REML, GCV.Cp, and ML, so a probit or cloglog fit there with a floor that is
# small beside the information reaches the linearization. Floors from 5e-6 to 5
# left gaps from about 2e-8 upward, and the largest relative error in the
# standard error among those that passed, about 4e-3, came from a floor of 0.05
# under case weights of 50 whose gap was 5e-5, the size of the gaps ordinary
# fits leave, so no tolerance on the score separates it. A floor of 5 under
# weights of 50 at a sample size of 20000 passed with a gap of 3e-4 and an error
# of 3e-3, and under weights of 0.02, where it sits far below the smoothing
# parameters the fit chooses, with an error below 1e-8. An offset that passes
# moves nothing: the linearization reads the probabilities from the fit's linear
# predictors, which carry the offset, so the influence functions are the ones an
# offset-aware score gives.
#
# It applies only where the fit is read at the coefficients it reports, which
# is what the linearization does: its influence functions are evaluated there.
# In the fits measured, stopping short moved the standard error, relative to
# the one at the root, by up to about 3e-4 for the gaps the default `epsilon`
# leaves and by up to about 1e-2 for gaps between 1e-4 and the tolerance, as
# much as 80 times the gap. The stacked system solves for the coefficients
# again and settles at the root of the score, away from the fit and from the
# weights built on it; at a gap a little above 1e-6 that already moves the
# estimates in their fifth significant digit, so M-estimation keeps the
# tolerance a `gam()` is held to.
ipw_bam_score_tolerance <- sqrt(1e-7)

# The links through which a binomial `bam()` converges slowly enough to be
# allowed the wider tolerance above.
ipw_bam_slow_links <- c("probit", "cloglog")

# Whether an additive fit is a `bam()` whose coefficients come from iterations
# stopped on the change in its deviance. That is every fit but a gaussian one
# through the identity link, whose penalized least squares `bam()` solves
# directly; a gaussian fit through any other link iterates as the other
# families do.
ipw_gam_bam_iterated <- function(fit) {
  inherits(fit, "bam") &&
    !(identical(fit$family$family, "gaussian") &&
      identical(fit$family$link, "identity"))
}

# The smoothing parameters of a fitted additive model, one for each penalty
# matrix its smooth terms carry, or `NULL` for a fit whose record of them does
# not line up with those terms.
#
# A fit records every penalty it holds in `full.sp` and only the ones it chose
# in `sp`, so the two agree until a smoothing parameter is handed to the fit and
# `full.sp` is the field that describes the whole penalty. It is therefore the
# one read wherever the fit keeps it, and a count of it that the smooth terms do
# not account for is what a penalty on a parametric term, such as one from
# `paraPen`, leaves behind: `sp` can still be as long as those terms are, and
# reading it there would place the wrong parameters on the smooths and drop the
# parametric penalty from the score. `sp` is read only for a fit with no full
# record at all, which is one carrying no penalty.
#
# A smooth fit with `fx = TRUE` carries no penalty matrix and no smoothing
# parameter, and one selected out carries several of each, so the count comes
# from the terms rather than from the number of them.
ipw_gam_smoothing_parameters <- function(fit) {
  n_penalties <- sum(vapply(
    fit$smooth,
    function(smooth) length(smooth$S),
    integer(1)
  ))

  smoothing <- if (length(fit$full.sp) > 0) fit$full.sp else fit$sp

  if (identical(length(smoothing), n_penalties)) {
    return(as.numeric(smoothing))
  }

  NULL
}

# The total penalty of a fitted additive model, in the parameterization its
# coefficients are reported in: each smooth term's penalty matrices scaled by
# their own smoothing parameters and placed at the coefficients that term owns.
# The smoothing parameters are passed in rather than read here, because a fit
# whose record of them does not line up with its smooth terms has no penalty
# this can place and has already been refused by the time this is reached.
ipw_gam_penalty <- function(fit, smoothing) {
  p <- length(stats::coef(fit))
  penalty <- matrix(0, nrow = p, ncol = p)
  k <- 0L

  for (smooth in fit$smooth) {
    idx <- smooth$first.para:smooth$last.para
    for (S in smooth$S) {
      k <- k + 1L
      penalty[idx, idx] <- penalty[idx, idx] + smoothing[[k]] * S
    }
  }

  penalty
}

# The entry a robust fit gets, which is the one place a class carries constants
# of its own into the stacked system. `MASS::rlm()` minimizes a loss rather than
# the sum of squares, so its coefficients are the root of the psi score read at
# the scale the fit settled on, and that score is stacked here as the deli
# robust regression loss the psi corresponds to.
#
# Each of the three psi functions MASS supplies has such a loss: `psi.huber` is
# deli's `"huber"`, `psi.bisquare` is its `"tukey"`, and `psi.hampel` is its
# `"hampel"`. The two clip the same residual on different scales: `rlm` clips
# the residual divided by its scale estimate at the psi's own constants, and
# deli clips the raw residual at `k`, so the equations agree when each constant
# is multiplied by the scale the fit settled on. How many constants there are
# differs by psi, one for Huber and for the bisquare and three for Hampel, so
# what the entry carries is a vector rather than a number.
#
# The constants are read out of the psi's formals rather than out of `k2`,
# because that is where `rlm` writes a caller's choice; `k2` tunes the scale
# estimator instead and is unchanged when the psi's thresholds move. Which
# formals hold them differs by psi as well: `k` for Huber, `c` for the bisquare,
# and `a`, `b`, and `c` for Hampel.
#
# The bisquare and Hampel psi functions redescend, so the equation stacked for
# them has more than one root and the solve reports whichever one it is seeded
# at. The seed is the fit's own coefficients, so what the sandwich describes is
# the covariance of that root, read locally, and it carries no claim about the
# others.
#
# The scale itself enters as a known constant, and the system carries none of
# its uncertainty. That is a choice rather than an oversight: the MAD scale
# solves an equation of its own that this stack does not write, and a fit whose
# scale is uncertain enough for that to matter is better served by resampling.
ipw_continuous_rlm_entry <- function(
  ps_mod,
  classes = class(ps_mod),
  hint = ipw_continuous_resample_hint(),
  label = "wt_mod",
  role = "propensity score model"
) {
  psi_name <- ipw_rlm_psi_name(ps_mod)
  mm <- identical(ipw_rlm_method(ps_mod), "MM")

  if (mm || is.null(psi_name)) {
    found <- if (mm && !is.null(psi_name)) {
      "{.arg {entry$label}} was fit with {.code method = \"MM\"}, whose
       high-breakdown start decides which root of {.fun {entry$psi}} the fit
       finishes at and supplies the scale it clips at, and neither of those is
       an equation this system writes, so a sandwich read at those coefficients
       would not describe how the fit behaves across samples."
    } else if (mm) {
      "{.arg {entry$label}} was fit with {.code method = \"MM\"}, whose
       high-breakdown start decides which root the fit finishes at and supplies
       the scale it clips at, and neither of those is an equation this system
       writes."
    } else {
      "{.arg {entry$label}} was fit with a psi function this path cannot recognize."
    }

    remedy <- if (mm) {
      "Refit {.arg {entry$label}} with the default {.code method = \"M\"}, whose
       psi score {.fun ipw} writes."
    } else {
      "Refit {.arg {entry$label}} with {.fun MASS::psi.huber},
       {.fun MASS::psi.bisquare}, or {.fun MASS::psi.hampel}, whose constants
       {.fun ipw} reads off the fit."
    }

    return(ipw_continuous_entry(
      kind = "rlm",
      classes = classes,
      link = "identity",
      stackable = FALSE,
      psi = psi_name,
      label = label,
      role = role,
      error_class = "propensity_ipw_robust_psi_error",
      reason = c(
        "{.fun ipw} cannot write the equation this {.cls {entry$classes}} \\
        {entry$role} of a continuous exposure is the root of.",
        x = found,
        i = remedy,
        i = hint
      )
    ))
  }

  # A fit that stopped short of its own tolerance is not at the root of the
  # score stacked here, so a system seeded from its coefficients would move away
  # from them and report a propensity score model the user never saw.
  if (!isTRUE(ps_mod$converged)) {
    return(ipw_continuous_entry(
      kind = "rlm",
      classes = classes,
      link = "identity",
      stackable = FALSE,
      psi = psi_name,
      label = label,
      role = role,
      error_class = "propensity_ipw_convergence_error",
      reason = c(
        "{.fun ipw} cannot stack a {.cls {entry$classes}} {entry$role} that \\
        did not converge.",
        x = "{.arg {entry$label}} reports {.code converged = FALSE}, so its \\
        coefficients are not the root of the score stacked here.",
        i = "Refit {.arg {entry$label}} with a larger {.arg maxit}, or a looser \\
        {.arg acc}, until it converges."
      )
    ))
  }

  ipw_continuous_entry(
    kind = "rlm",
    classes = classes,
    link = "identity",
    stackable = TRUE,
    psi = psi_name,
    psi_loss = ipw_rlm_psi_losses[[psi_name]],
    psi_k = ipw_rlm_psi_constants(ps_mod, psi_name)
  )
}

# Which deli robust regression loss each of MASS's psi functions is, keyed on
# the name `ipw_rlm_psi_name()` reports. A psi with no entry here is one whose
# score this path does not write.
ipw_rlm_psi_losses <- c(
  "MASS::psi.huber" = "huber",
  "MASS::psi.bisquare" = "tukey",
  "MASS::psi.hampel" = "hampel"
)

# The constants a robust fit clips the raw residual at, which is what deli's
# loss takes: the constants the psi clips the standardized residual at, each
# multiplied by the scale the fit settled on. Which formals hold them is the
# psi's own naming, and `rlm` records a caller's choice by rewriting exactly
# those formals, so the fit's psi is where they are read from.
ipw_rlm_psi_constants <- function(ps_mod, psi_name) {
  psi_formals <- formals(ps_mod$psi)

  constants <- switch(
    psi_name,
    "MASS::psi.huber" = psi_formals$k,
    "MASS::psi.bisquare" = psi_formals$c,
    "MASS::psi.hampel" = c(psi_formals$a, psi_formals$b, psi_formals$c)
  )

  as.numeric(constants) * ps_mod$s
}

# The method a robust fit was made by, which `rlm` records only in its call. A
# caller who named it through a variable left an unevaluated symbol there, so
# the call is evaluated in the environment the model's formula carries, which is
# where that variable was written. A value that cannot be evaluated, or is not a
# string, names no method here and reads as `NULL` rather than stopping the
# lookup.
ipw_rlm_method <- function(ps_mod) {
  method <- ps_mod$call$method
  if (is.null(method)) {
    return(NULL)
  }

  value <- tryCatch(
    eval(method, environment(stats::formula(ps_mod))),
    error = function(e) NULL
  )

  if (!is.character(value) || length(value) != 1L) {
    return(NULL)
  }

  value
}

# Which of MASS's psi functions a robust fit was given, or `NULL` for one this
# path has no name for. `rlm` tunes a psi by rewriting its formals, so a fit
# whose caller passed `k` no longer carries the function it was given and
# `identical()` on the function itself reports the wrong answer. The body is
# what the rewriting leaves alone, so that is what is compared.
ipw_rlm_psi_name <- function(ps_mod) {
  psi <- ps_mod$psi
  if (!is.function(psi)) {
    return(NULL)
  }

  known <- c(
    "MASS::psi.huber" = MASS::psi.huber,
    "MASS::psi.bisquare" = MASS::psi.bisquare,
    "MASS::psi.hampel" = MASS::psi.hampel
  )

  match <- vapply(
    known,
    function(fn) identical(body(psi), body(fn)),
    logical(1)
  )

  if (!any(match)) {
    return(NULL)
  }

  names(known)[[which(match)[[1]]]]
}

# One entry of the registry. `mean` reconstructs the conditional mean from the
# propensity score block of theta, and `score` writes the equation the model's
# coefficients solve; both are the identity's least squares unless the entry
# carries another link or another kind. A model that cannot be stacked carries
# neither, so a caller reaching for one has already had to pass the refusal.
#
# `psi`, `psi_loss`, and `psi_k` are the three things a robust fit carries that
# no other entry has: the name of the psi it was fit with, which its refusal
# reads, the deli loss that psi's score is written as, and the constants that
# loss clips the raw residual at. The spec carries the last two so that the psi
# builder writes the same equation the registry did. `penalty` is the one an
# additive fit carries, and is read the same way: the fixed matrix its score
# subtracts, held in the spec rather than recomputed from the model.
#
# `design` is the second thing an additive fit carries, for the reason it
# carries the penalty and one more: evaluating a smooth basis is expensive
# enough that every reader building its own is most of what the route costs.
# The entry is what those readers have in common, so the design it built to
# check the fit's score travels on it, and a reader holding an entry holds the
# design as well. A fit of any other kind has a design that is a lookup, so
# only the additive one carries one here.
#
# `re` is the reading `ipw_random_intercept()` gives an additive fit with a
# random effect, and `NULL` for every other fit. For an entry of kind
# `"gam_re"`, a single random intercept stacked by its groups, it is the block
# `ipw_re_gaussian_block()` builds from that reading.
ipw_continuous_entry <- function(
  kind,
  link,
  stackable,
  classes = kind,
  error_class = NULL,
  reason = NULL,
  psi = NULL,
  psi_loss = NULL,
  psi_k = NULL,
  penalty = NULL,
  design = NULL,
  re = NULL,
  label = "wt_mod",
  role = "propensity score model"
) {
  entry <- list(
    kind = kind,
    classes = classes,
    label = label,
    role = role,
    link = link,
    stackable = stackable,
    error_class = error_class,
    reason = reason,
    psi = psi,
    psi_loss = psi_loss,
    psi_k = psi_k,
    penalty = penalty,
    design = design,
    re = re,
    mean = NULL,
    score = NULL
  )

  if (!stackable) {
    return(entry)
  }

  utils::modifyList(
    entry,
    ipw_continuous_score_fns(kind, link, psi_loss, psi_k, penalty)
  )
}

# The mean and the score a stacked propensity score model contributes, keyed on
# the registry entry's kind as well as its link. Every least squares fit is read
# through its link alone, and a robust fit is the one kind whose score is a
# different equation at the same identity link, so the kind is what separates
# them. Which equation that is depends on the psi the fit descended, so the
# loss and its constants travel with the kind. A penalty is the one thing that
# changes a least squares score without changing its link, so it is carried
# beside them rather than keyed on.
ipw_continuous_score_fns <- function(
  kind,
  link,
  psi_loss = NULL,
  psi_k = NULL,
  penalty = NULL
) {
  if (identical(kind, "rlm")) {
    return(list(
      mean = function(X, alpha) as.vector(X %*% alpha),
      score = function(alpha, X, y) {
        deli::ee_robust_regression(
          alpha,
          X = X,
          y = y,
          model = "linear",
          k = psi_k,
          loss = psi_loss
        )
      }
    ))
  }

  fns <- ipw_continuous_link_fns(link)

  if (is.null(penalty)) {
    return(fns)
  }

  ipw_penalized_score_fns(fns, penalty)
}

# The same pair with a fixed penalty subtracted from the score, which is the
# equation an additive fit's coefficients are the root of. The penalty is one
# term of the whole equation rather than a sum over observations, so it is
# spread evenly across the columns of the psi matrix: the column sums are then
# the equation the fit solves, and the bread picks up the penalized
# cross-product divided by the sample size, as every other block is.
ipw_penalized_score_fns <- function(fns, penalty) {
  unpenalized <- fns$score

  fns$score <- function(alpha, X, y) {
    unpenalized(alpha, X, y) - as.vector(penalty %*% alpha) / length(y)
  }

  fns
}

# The same pair read off a spec, which is what the psi builder and the preflight
# that has to agree with it both hold. The spec records the kind, the link, the
# robust loss and its constants, and the penalty rather than the model they came
# from, so the two rebuild the propensity score block from the same five values.
ipw_continuous_spec_fns <- function(spec) {
  ipw_continuous_score_fns(
    spec$ps$kind,
    spec$ps$link,
    spec$ps$psi_loss,
    spec$ps$psi_k,
    spec$ps$penalty
  )
}

# The two things a link decides: how the conditional mean is read back from the
# propensity score coefficients, and which equation those coefficients solve. An
# identity link is ordinary least squares, and every other link is the score
# deli writes for a normal model fit through it.
#
# A spec records the link and the kind rather than the model they came from, so
# the psi builder and the preflight that has to agree with it read these from
# here as well, which is what makes the two the same arithmetic.
ipw_continuous_link_fns <- function(link) {
  inv_link <- ipw_inv_link(link)

  score <- if (identical(link, "identity")) {
    function(alpha, X, y) {
      deli::ee_regression(alpha, X = X, y = y, model = "linear")
    }
  } else {
    function(alpha, X, y) {
      deli::ee_glm(alpha, X = X, y = y, distribution = "normal", link = link)
    }
  }

  list(
    mean = function(X, alpha) inv_link(as.vector(X %*% alpha)),
    score = score
  )
}

# The factor the score of a gaussian model through `link` multiplies each design
# column by at a unit: the residual times the derivative of the mean in the
# linear predictor, over a variance that is constant for a normal model. For the
# identity link that is the residual. `ipw_gam_score_gap()` reads the scale of
# an additive fit's score from it.
ipw_continuous_residual <- function(link) {
  link_fns <- stats::make.link(link)

  function(alpha, X, y) {
    eta <- as.vector(X %*% alpha)
    (y - link_fns$linkinv(eta)) * link_fns$mu.eta(eta)
  }
}

# The families whose score the stacked system writes. A gaussian model is the
# one it writes, and the weights are a ratio of densities with a single spread,
# which is the same model read from the other side.
check_ipw_continuous_ps_family <- function(
  ps_mod,
  label = "wt_mod",
  role = "propensity score model",
  call = rlang::caller_env()
) {
  family <- ps_mod$family
  if (identical(family$family, "gaussian")) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} supports only a gaussian {role} for a continuous exposure.",
      x = "{.arg {label}} was fit with \\
      {.code {model_family_label(family)}}.",
      i = "Refit {.arg {label}} with {.fun stats::lm} or \\
      {.code stats::glm(family = gaussian())}."
    ),
    error_class = "propensity_model_family_error",
    call = call
  )
}

# The links a gaussian propensity score model can be stacked on. An identity
# link is least squares and a log link is the score deli writes for a normal
# model of `exp(X alpha)`. The remaining gaussian links are refused by name
# rather than stacked: deli evaluates the score at the coefficients the IRLS
# iteration stopped at, and for those links that point is not close enough to
# the root to seed the solve from.
ipw_continuous_ps_links <- c("identity", "log")

check_ipw_continuous_ps_link <- function(
  link,
  label = "wt_mod",
  role = "propensity score model",
  call = rlang::caller_env()
) {
  if (link %in% ipw_continuous_ps_links) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} does not support the {.val {link}} link for the {role} of a \\
      continuous exposure.",
      x = "{.arg {label}} is a gaussian model fit with the {.val {link}} \\
      link.",
      i = "Refit {.arg {label}} with one of {.val {ipw_continuous_ps_links}}, \\
      or as an {.fun lm}."
    ),
    error_class = "propensity_ipw_link_error",
    call = call
  )
}

# Refuse a registry entry whose score the stacked system cannot write. The
# refusal carries the entry's own class and reason, so a model that is wrong for
# this path and a model that is right but has no sandwich are distinguishable by
# the condition they raise.
#
# A reason is glued where it is raised rather than where it is written, so one
# that names the model's classes reads them out of `entry` here.
check_ipw_continuous_model <- function(entry, call = rlang::caller_env()) {
  if (entry$stackable) {
    return(invisible(TRUE))
  }

  abort(entry$reason, error_class = entry$error_class, call = call)
}

# What ratio of densities a set of continuous weights is: the family, the
# numerator that stabilized it, and the spread the conditional density was read
# at. The weights record all three, and the record is what the stacked system
# rebuilds them from.
#
# Weights that carry no record were either written by hand or built before the
# record existed. Both are the ratio the package has always built: a normal
# density spread by the pooled residual root mean square, over whatever their
# stabilization says stabilized them.
#
# `stacked` says whether the caller is going to differentiate the ratio. A
# kernel density is refused only for the caller that is, since a route that
# rebuilds the weights by calling `wt_ate()` again asks the density for nothing
# a kernel cannot give.
#
# `n` is the number of observations the ratio is about to be read over, which is
# what the score the record names is checked against.
ipw_continuous_ratio <- function(
  wts,
  n,
  stacked = TRUE,
  call = rlang::caller_env()
) {
  score <- stabilization_score(wts)

  ratio <- ipw_continuous_ratio_meta(
    density_meta(wts),
    stabilized = is_stabilized(wts),
    score = score,
    stacked = stacked,
    call = call
  )

  check_ipw_stabilization_score(ratio$numerator, score, n, call = call)

  ratio
}

# Refuse weights whose record names a score as their numerator when the score in
# hand is not one value for each observation being weighted. The record
# describes how the weights were built rather than what survived reaching here,
# and two things break the agreement between the two.
#
# Subsetting the weights drops a per-observation score outright, since nothing
# rebuilding a psw is given the indices behind a length change; the record still
# says a score stabilized them and there is no vector left to read.
# `stats::model.frame()` instead re-attaches the original attributes to the
# shortened vector, so the score arrives at the length the weights were recorded
# at rather than the length they now are.
#
# Either way the ratio would divide a density read over the analyzed rows by a
# numerator describing other rows: zero-length in the first case, recycling in
# the second. Neither is arithmetic the caller wrote, and the report that
# followed named the estimand, the spread, and `.data` rather than the score, so
# the score is checked here, before any ratio is built.
#
# A scalar score is exempt for the reason it is the remedy: one number scales
# every weight whatever the rows are, so nothing about it is indexed and nothing
# drops it.
#
# `component` names the component of a product weight the score belongs to, and
# is `NULL` for the single-treatment route, whose weights carry the one score
# they have on the vector itself.
check_ipw_stabilization_score <- function(
  numerator,
  score,
  n,
  component = NULL,
  call = rlang::caller_env()
) {
  if (!identical(numerator, "score")) {
    return(invisible(TRUE))
  }

  # A score with no values in it is refused alongside a missing one.
  # `stabilization_score_aligns()` passes a zero-length score, because it is
  # written for the prototypes and empty subsets a `psw` restore passes through,
  # where a score lines up with observations that have not arrived yet. Here the
  # observations have arrived and the record names a score as their numerator,
  # so a score holding nothing is a numerator with nothing to read.
  if (length(score) > 0 && stabilization_score_aligns(score, n)) {
    return(invisible(TRUE))
  }

  # Both halves are cli templates rather than values spliced into one, because
  # cli reads the message once: a brace inside a value is text by the time it
  # arrives.
  headline <- if (is.null(component)) {
    "{.fun ipw} can't read the {.arg stabilization_score} the weights \\
    supplied to {.arg outcome_mod} record as their numerator."
  } else {
    "{.fun ipw} can't read the {.arg stabilization_score} the \\
    {.arg {component}} component of the weights supplied to \\
    {.arg outcome_mod} records as its numerator."
  }

  held <- if (is.null(score)) {
    "hold no score at all."
  } else {
    "hold {length(score)} of them."
  }

  abort(
    c(
      headline,
      x = paste("They weight {n} observation{?s} and", held),
      i = "A per-observation score is one value for each unit. Subsetting the \\
      weights with {.code [} keeps it aligned, but a slice that cannot place \\
      it, such as {.fn vctrs::vec_slice} or {.fn dplyr::arrange}, drops it, \\
      and a model frame that drops incomplete rows leaves it at the length the \\
      weights were built at.",
      i = "Rebuild the weights on the rows being analyzed, or stabilize on a \\
      single {.arg stabilization_score}, which scales every weight and \\
      survives any restriction."
    ),
    error_class = "propensity_ipw_stabilization_score_error",
    call = call
  )
}

# The same reading from the record itself, for the route whose weights carry
# theirs somewhere other than on the vector. A product weight records one
# density per component, so the dose's record is read out of `joint_wt_meta()`
# and the stabilization that stands in for a missing one is read from there too.
ipw_continuous_ratio_meta <- function(
  meta,
  stabilized,
  score = NULL,
  stacked = TRUE,
  hint = ipw_continuous_resample_hint(),
  call = rlang::caller_env()
) {
  if (is.null(meta)) {
    return(list(
      density = dens_normal(),
      numerator = ipw_continuous_numerator(stabilized, score),
      sigma = list(kind = "pooled", value = NULL)
    ))
  }

  if (stacked) {
    check_ipw_continuous_density(meta$density, hint = hint, call = call)
  }

  ratio <- list(
    density = meta$density,
    numerator = meta$numerator,
    # The model a numerator was estimated with, which the stacked system
    # estimates alongside everything else rather than reading the numerator it
    # evaluated to.
    numerator_model = meta$numerator_model,
    sigma = ipw_continuous_spread(meta, call = call)
  )

  # Overlap weights also record the dose range they were built on, the share
  # of doses it trims, and the scale of the tilt, which the stacked system
  # rebuilds them from. Other weights record none of the three, and a dose
  # component of a product weight is one of those.
  if (is_tilt_density_meta(meta)) {
    ratio$alpha <- meta$alpha
    ratio$dose_range <- meta$dose_range
    ratio$log_tilt_max <- meta$log_tilt_max
  }

  ratio
}

# The stabilization block a numerator model contributes: the design its
# coefficients multiply, the score they solve, and the link its mean is read
# back through. The model goes through the registry the propensity score model
# goes through, so a class whose score this stack cannot write is refused with
# that registry's own reason, naming the argument the model arrived in.
#
# `.data` is the frame every other design in the stack is rebuilt from, over the
# rows every model read, and this design is rebuilt from it alongside them.
# Without one the design is read off the fit itself.
#
# `component` names the component whose weights the numerator was built for on
# the joint route, where naming the argument alone would leave a caller with two
# stabilized components unable to tell which fit is refused.
ipw_numerator_model_block <- function(
  numerator_model,
  density,
  .data = NULL,
  component = NULL,
  call = rlang::caller_env()
) {
  if (is.null(numerator_model)) {
    return(NULL)
  }

  check_ipw_re_numerator(numerator_model, call = call)
  entry <- ipw_continuous_model(
    numerator_model,
    label = "stabilize",
    role = "numerator model",
    call = call
  )
  check_ipw_continuous_model(entry, call = call)
  check_ipw_numerator_model_weights(
    numerator_model,
    component = component,
    call = call
  )

  # The block below multiplies the fitted coefficients against the design
  # positionally, as the propensity score block does, so the model needs a
  # coefficient for every column of its design. Without this the numerator comes
  # back missing at every value of theta, and the first report of it is the
  # weights the system rebuilds failing to match the ones the caller built.
  check_ipw_model_rank(
    stats::coef(numerator_model),
    "stabilize",
    component = component,
    call = call
  )

  numerator_design <- ipw_numerator_model_design(
    numerator_model,
    entry,
    .data = .data,
    component = component,
    call = call
  )

  list(
    # The numerator model's own design, whichever way it was arrived at: a block
    # multiplied by another model's design would rebuild a numerator nobody fit.
    X = numerator_design,
    kind = entry$kind,
    link = entry$link,
    psi_loss = entry$psi_loss,
    psi_k = entry$psi_k,
    penalty = entry$penalty,
    coefs = stats::coef(numerator_model),
    # The spread the numerator's density was read at, taken the way
    # `numerator_model_moments()` takes it: the estimator the family asks for,
    # read on the fit's own response-scale residuals, over the fit's own rows.
    # The design above is rebuilt over the rows `.data` leaves, and the same
    # estimator read over those rows is a different spread from the one the
    # weights carry.
    sigma2_fit = ipw_continuous_sigma2_seed(
      as.numeric(stats::residuals(numerator_model, type = "response")),
      density,
      call = call
    )
  )
}

# The design a numerator model's block multiplies its coefficients against.
#
# With a `.data` the caller supplied it is rebuilt from that frame under the
# fit's own terms, contrasts, and levels, which is what puts it over the rows
# every other design in the stack is built over. Without one it is read off the
# fit: an additive fit's entry has already evaluated its smooth basis, and every
# other fit is asked for its own model matrix.
#
# An `lm` or `glm` usually keeps its model frame, but one fit with
# `model = FALSE` keeps none and rebuilds it by re-evaluating the fitting call,
# which a fit made inside a function whose frame is gone cannot do. That is the
# denominator's recovery and the failure it can meet, so it is reported the way
# the denominator's is, named for the argument this model arrived in and, on the
# joint route, for the component it was built for.
ipw_numerator_model_design <- function(
  numerator_model,
  entry,
  .data = NULL,
  component = NULL,
  call = rlang::caller_env()
) {
  if (!is.null(.data)) {
    rebuilt <- ipw_rebuild_design(
      numerator_model,
      stats::delete.response(stats::terms(numerator_model)),
      .data,
      call = call
    )
    check_ipw_design_width(
      rebuilt,
      numerator_model,
      "stabilize",
      component = component,
      call = call
    )

    return(rebuilt)
  }

  if (!is.null(entry$design)) {
    return(entry$design)
  }

  recovered <- tryCatch(
    stats::model.matrix(numerator_model),
    error = function(e) e
  )

  if (inherits(recovered, "error")) {
    abort_ipw_numerator_frame_gone(
      conditionMessage(recovered),
      evaluates_to = "numerator",
      component = component,
      call = call
    )
  }

  recovered
}

# The design a model's own rows enter through, which is what an integrated
# numerator's average has to be read over: that numerator is the conditional
# density averaged over the units the model was fit to, and a `.data` the caller
# supplied can leave the rest of the stack standing on fewer of them. An
# additive fit's entry has already evaluated its smooth basis over those rows,
# and every other fit is asked for its own model matrix.
#
# An `lm` or a `glm` fit with `model = FALSE` keeps no model frame and rebuilds
# one by re-evaluating its fitting call, which a fit made inside a function whose
# frame is gone cannot do. Unlike every other design here, `.data` cannot stand
# in for it, because `.data` describes the rows about to be weighted rather than
# the rows the numerator was read over.
ipw_integrated_fit_design <- function(
  mod,
  entry,
  label,
  call = rlang::caller_env()
) {
  if (!is.null(entry$design)) {
    return(entry$design)
  }

  recovered <- tryCatch(stats::model.matrix(mod), error = function(e) e)

  if (inherits(recovered, "error")) {
    abort_ipw_integrated_frame_gone(
      conditionMessage(recovered),
      label,
      call = call
    )
  }

  recovered
}

# The numerator model's prior case weights, refused for the reason the
# propensity score routes refuse their own: the block written here is the
# model's unweighted score, so a fit made under weights is not at that block's
# root and the solve would move it, reporting a numerator nobody fit. The
# refusal names `stabilize`, since that is the argument the model arrived in
# and a reader told to refit the propensity score model would be told to refit
# the wrong thing.
#
# `component` names the component the numerator was built for where there is
# one to name, which is what the joint route has and the single-treatment routes
# do not.
check_ipw_numerator_model_weights <- function(
  numerator_model,
  component = NULL,
  call = rlang::caller_env()
) {
  weights <- ipw_model_prior_weights(numerator_model)

  if (is.null(weights) || all(weights == 1)) {
    return(invisible(TRUE))
  }

  labels <- ipw_numerator_labels(component)

  abort(
    c(
      "{.fun ipw} does not support a numerator model fit with case weights.",
      x = paste0(
        labels$numerator,
        " was fit with non-unit {.arg weights}, so its coefficients are not \\
        the root of the unweighted score stacked for it."
      ),
      i = paste0("Refit ", labels$numerator, " without {.arg weights}.")
    ),
    error_class = "propensity_ipw_ps_weights_error",
    call = call
  )
}

# The mean and the score the numerator model's block contributes, read off the
# block the way the propensity score block's are read off the spec.
ipw_numerator_model_fns <- function(model) {
  ipw_continuous_score_fns(
    model$kind,
    model$link,
    model$psi_loss,
    model$psi_k,
    model$penalty
  )
}

# What the stacked system needs of a numerator model beyond a score it can
# write: that the score is the score of the exposure being weighted, and that it
# is written over the same observations as everything else the system stacks.
# The block's own equations read the exposure the propensity score model reads,
# so a model of another response would sit away from the root of the row seeded
# for it and the solve would move it, reporting a numerator the user never fit.
#
# What is checked is the name of the response and how many observations it was
# read over, not that those observations are the same rows in the same order.
# Row identity is what the preflight at initialization covers: weights rebuilt
# over misaligned rows do not match the ones the caller supplied, and that
# comparison reports the misalignment.
#
# `component` names the component the numerator was built for where there is
# one to name, which is what the joint route has and the single-treatment routes
# do not.
check_ipw_numerator_model <- function(
  numerator_model,
  block,
  exposure_name,
  n,
  component = NULL,
  call = rlang::caller_env()
) {
  labels <- ipw_numerator_labels(component)

  response <- tryCatch(
    fmla_extract_left_chr(numerator_model),
    error = function(e) NA_character_
  )

  if (!identical(response, exposure_name)) {
    abort(
      c(
        paste0(
          "The model supplied to ",
          labels$numerator,
          " must model the exposure."
        ),
        x = paste0(
          "It models {.val {response}} and ",
          labels$model,
          " models {.val {exposure_name}}."
        ),
        i = "The numerator of the weights is what the numerator model reports
             about the exposure given what it reads, so both models describe
             the same response."
      ),
      error_class = "propensity_ipw_numerator_error",
      call = call
    )
  }

  check_ipw_numerator_rows(
    nrow(block$X),
    n,
    component = component,
    call = call
  )

  invisible(TRUE)
}

# The observation count half of the check above, on its own for a route that
# reads the numerator model's fitted values rather than building a block from
# it: `n_numerator` is how many observations the numerator was read over and
# `n` how many every other model here was.
check_ipw_numerator_rows <- function(
  n_numerator,
  n,
  component = NULL,
  call = rlang::caller_env()
) {
  if (identical(as.integer(n_numerator), as.integer(n))) {
    return(invisible(TRUE))
  }

  labels <- ipw_numerator_labels(component)

  abort(
    c(
      paste0(
        "The model supplied to ",
        labels$numerator,
        " must be fit to the observations the other models were fit to."
      ),
      x = "It was fit to {n_numerator} observation{?s} and
           {.arg outcome_mod} to {n}.",
      i = "Refit the numerator model on the data the other models were fit
           to, and rebuild the weights from it."
    ),
    error_class = "propensity_ipw_numerator_error",
    call = call
  )
}

# The spread the stacked system reads the conditional density at. A pooled
# spread is the residual moment the system estimates alongside the
# coefficients, and a scale fit by maximum likelihood is the score of the
# family it names, estimated in the same place; a single spread the caller
# supplied is a constant it holds fixed, carrying none of its uncertainty,
# which is what fixing it says. A spread supplied for each observation is
# neither: it is a function of the data that no parameter value here
# reproduces, so it is refused before anything is solved rather than reported
# afterwards as two vectors that disagree.
ipw_continuous_spread <- function(meta, call = rlang::caller_env()) {
  if (identical(meta$sigma, "pooled")) {
    return(list(kind = "pooled", value = NULL))
  }

  if (identical(meta$sigma, "mle")) {
    return(list(kind = "mle", value = NULL))
  }

  if (!is.null(meta$sigma_value)) {
    return(list(kind = "fixed", value = meta$sigma_value))
  }

  abort(
    c(
      "{.fun ipw} does not support weights built with an observation-level \\
      {.arg .sigma}.",
      x = "The weights supplied to {.arg outcome_mod} record a spread for \\
      each observation, which has no counterpart in the stacked system: it \\
      estimates one conditional spread, or holds one fixed.",
      i = "Rebuild the weights with the pooled default, by leaving \\
      {.arg .sigma} unset, or with a single {.arg .sigma}, which \\
      {.fun ipw} takes as a known constant."
    ),
    error_class = "propensity_ipw_sigma_error",
    call = call
  )
}

# A kernel estimate is binned on a grid whose range depends on the residuals of
# the propensity score model and interpolated linearly, and by default its
# bandwidth is chosen from those residuals too, so the density is not a smooth
# function of the parameters that the sandwich differentiates, even at a fixed
# numeric bandwidth. What is unavailable is the
# standard error method rather than the weights, which are exactly what they
# claim to be, so the refusal says so and points at a bootstrap.
check_ipw_continuous_density <- function(
  density,
  hint = ipw_continuous_resample_hint(),
  call = rlang::caller_env()
) {
  if (!identical(density$family, "kernel")) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} cannot build a sandwich variance for weights built with a \\
      {.val kernel} density.",
      x = "The bandwidth of a kernel estimate is chosen from the residuals of \\
      the propensity score model, so the weights are not a differentiable \\
      function of that model's parameters.",
      i = hint
    ),
    error_class = c(
      "propensity_ipw_se_method_unavailable_error",
      "propensity_method_error"
    ),
    call = call
  )
}

# The remedy both unavailable-method refusals point to. The package computes no
# standard error for these fits, but resampling asks the weights for nothing but
# their value, so a bootstrap written by hand reaches what a stacked score
# cannot describe. Units nested in clusters are resampled a cluster at a time,
# since resampling the rows one by one breaks up the correlation within a
# cluster that the bootstrap has to reproduce. The hint says so whether or not
# the call named the clusters, because one that leaves `.cluster` out may still
# have them.
ipw_continuous_resample_hint <- function() {
  "propensity has no resampling method; bootstrap the whole fit yourself:
   resample the rows, or whole clusters when the units are clustered, refit the
   propensity score model, rebuild the weights with {.fn wt_ate}, and refit the
   outcome model on each resample."
}
