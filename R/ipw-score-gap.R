# How far each fitted model the stacked system seeds from is from the root of
# its own estimating equations, and the warning `ipw()` raises when a model is
# far enough from it to matter.
#
# M-estimation seeds the stacked system at the coefficients of the models the
# caller fit and solves it to its root. A model fit to the root of its own score
# does not move. One whose fitting routine stopped short moves to its root, the
# weights the system rebuilds from it move with it, and the outcome rows are
# then solved under weights the caller did not hold. The rows `ipw()` reports
# are right, and they are those of the M-estimator, but they differ from the
# coefficients of the weighted outcome model the caller fit, and from the means
# and effects computed from it, and without a report nothing says why. The
# weight preflight cannot see this: it compares the weights rebuilt at the seed
# with the caller's, and those agree however far the fit is from its root.
#
# The distance is measured at the seed, before the solve, and the report is
# raised after it, when the solve has given values and a variance to read. Two
# conditions have to hold. A model has to be further from its own root than the
# tolerance, and the solve has to have moved the outcome model's coefficients,
# or the means and effects `ipw()` reports, by more than the same tolerance of
# their standard errors. The second is the claim the report makes, and it is
# what keeps a model with no finite root out of it. A sparse level whose units
# all took one treatment leaves its fitting routine stopped at a large
# coefficient, the score rows of those units small and of one sign, and the
# distance near the square root of their number however tight the tolerance;
# moving that coefficient further changes no weight, so nothing the outcome
# model gives moves either. A solve that ends in an error raises no report, and
# the error stands alone.

# The distance from the coefficients a set of score rows is evaluated at to the
# root of those rows, in sandwich standard errors.
#
# `rows` is the q by n matrix of one model's score rows at its fitted
# coefficients, one column per observation. With `g` the summed rows and
# `M = rows rows'`, the statistic is `T = g' M^- g`, the robust score statistic
# for the coefficients being the root, and the gap is its square root. If `J`
# is the derivative of the summed rows, `delta = -J^-1 g` the Newton step to the
# root, and `V = J^-1 M J^-T` the sandwich variance of the coefficients, then
# `T = delta' V^-1 delta`, the derivative cancelling. By the Cauchy-Schwarz
# inequality every coefficient, and every linear combination of them, is then
# at most `sqrt(T)` of its own standard errors from where the solve will put
# it, to first order. Replacing the rows by any invertible recombination of
# them leaves `T` unchanged, so the gap does not depend on the units or the
# location of a covariate, the dose, or the outcome, and it needs no
# derivatives.
#
# The rows are centered before they are decomposed, and the result converted
# back with `T = T_c / (1 + T_c / n)`, where `T_c` is the statistic on the
# centered rows (the Sherman-Morrison identity). Centering is what makes two
# degenerate cases safe, and both occur. A row that is the same for every
# observation, which is what a penalty spread evenly over the columns leaves
# where the design needs it to be identified, sums to zero at the root only to
# rounding and has no spread; uncentered, it reads rounding over rounding as a
# gap of `sqrt(n)`. Such a row is dropped by comparing its spread with its own
# size, and such a direction by the floor on the singular values. Rows that
# are linearly dependent leave directions with no spread too, and the
# pseudo-inverse is the statistic on the directions the rows resolve.
#
# The floor on the singular values is `1e-10` of the largest. A floor of
# `1e-8` drops the direction that separates the intercept from a covariate
# near `1e8` that varies by 1, and reads a fit several standard errors from its
# root as being at it. Rounding in a direction that is kept contributes at most
# about `1e-5` to the gap, far below the tolerance it is read against.
ipw_score_gap <- function(rows) {
  n <- ncol(rows)
  total <- rowSums(rows)
  centered <- rows - total / n
  spread <- sqrt(rowSums(centered^2))
  keep <- is.finite(spread) & spread > 1e-8 * sqrt(rowSums(rows^2))
  if (!any(keep)) {
    return(0)
  }
  a <- centered[keep, , drop = FALSE] / spread[keep]
  g <- total[keep] / spread[keep]
  # A decomposition that fails leaves the distance unknown, and the call goes on
  # without the check rather than ending on it.
  s <- tryCatch(svd(a, nv = 0), error = function(cnd) NULL)
  if (is.null(s)) {
    return(NA_real_)
  }
  resolved <- s$d > 1e-10 * s$d[[1]]
  centered_stat <- sum(
    (drop(crossprod(s$u[, resolved, drop = FALSE], g)) / s$d[resolved])^2
  )
  sqrt(centered_stat / (1 + centered_stat / n))
}

# A model is reported when its coefficients are more than a hundredth of a
# standard error from the root of its own equations: below that, no number
# reported from the fit moves by more than a rounding flip in the second digit
# of its standard error. Fits at their fitting routine's default tolerance on
# ordinary data read well under it, `nnet::multinom()` and `MASS::rlm()`
# included, at least up to tens of thousands of observations. Their gap grows
# about as the square root of the sample size, since a routine that stops on a
# relative change in its objective leaves an error in its coefficients that
# does not shrink while the standard error does, so at a few hundred thousand
# observations they reach it, and that is then the true statement about them.
# The same tolerance is read against how far the solve moved the outcome
# model's coefficients and the estimates `ipw()` reports, in their own standard
# errors, since that move is what the report claims.
ipw_score_gap_tolerance <- 1e-2

# The models whose coefficients are further from the root of their own
# equations than `ipw_score_gap_tolerance`, with their distances, or `NULL`
# where there are none. Nothing is raised here: whether to report them is
# decided after the solve, from how far it moved what the outcome model gives.
#
# The rows are evaluated on the system the solve is about to use: the
# standardized copy where `ipw_standardize_spec()` returns one, the system as
# written otherwise. The gap is the same on either, and the standardized rows
# are the better conditioned. The equations are evaluated once, here, from a
# psi of their own, because a psi reports an undefined contrast once and the
# solve has to be the one that reports it; what this evaluation raises is
# muffled for that reason. An evaluation that fails, or that leaves a model's
# rows with values that are not finite, is left for the solve to report in its
# own terms, and nothing is measured.
ipw_score_gaps <- function(
  spec,
  layout,
  standardized = NULL,
  call = rlang::caller_env()
) {
  models <- ipw_score_models(spec, layout)
  if (!length(models)) {
    return(NULL)
  }

  rows <- ipw_score_gap_rows(spec, layout, standardized, call = call)
  positions <- unlist(lapply(models, `[[`, "rows"))
  if (is.null(rows) || !all(is.finite(rows[positions, , drop = FALSE]))) {
    return(NULL)
  }

  gaps <- vapply(
    models,
    function(model) ipw_score_gap(rows[model$rows, , drop = FALSE]),
    numeric(1)
  )
  over <- !is.na(gaps) & gaps > ipw_score_gap_tolerance
  if (!any(over)) {
    return(NULL)
  }

  models <- models[over]
  list(
    models = models,
    gaps = stats::setNames(gaps[over], vapply(models, `[[`, "", "name"))
  )
}

# How far the solve moved what the outcome model gives from where it was
# seeded, as the largest move of one row in units of that row's standard error.
# The rows read are the outcome model's coefficients and the means and effects
# `ipw()` reports, the rows of the marginal means and of the contrasts over
# them, wherever a route has those. Every one of them is seeded at what the
# caller's outcome model gives: a mean or a contrast at its plug-in value from
# the outcome model's coefficients, which is the exact root of its own row.
#
# The coefficients alone are not enough. A reported effect is a combination of
# them, and the largest move of a coefficient does not bound the move of a
# combination: with the treatment interacted with a covariate measured far from
# zero, such as an age in years, every coefficient can move by a fraction of
# what the difference in means does, and centering the covariate, which
# changes none of the estimates, brings the coefficients' move up to it.
#
# A row whose standard error is missing or collapsed is not read, judged among
# the rows of its own kind, since the coefficients and the reported estimates
# are on scales of their own; a fit with no row to read has not moved.
ipw_outcome_move <- function(fit, layout) {
  idx <- layout$idx
  theta <- unname(fit@theta)
  std.err <- sqrt(pmax(diag(fit@variance), 0))
  moved <- abs(theta - unname(layout$init))

  largest_move <- function(rows) {
    read <- is.finite(moved[rows]) &
      is.finite(std.err[rows]) &
      !ipw_degenerate_se(theta[rows], std.err[rows])
    if (!any(read)) {
      return(0)
    }
    rows <- rows[read]
    max(moved[rows] / std.err[rows])
  }

  reported <- c(idx$mu, idx$contrast, idx$by_mu, idx$by_contrast)
  max(largest_move(idx$out), largest_move(reported))
}

# Report the models `ipw_score_gaps()` found short of their root, in one
# warning, beside how far the solve moved the estimates and the outcome model's
# coefficients from what the caller's outcome model gives.
warn_ipw_score_gap <- function(short, move, call = rlang::caller_env()) {
  models <- short$models
  gaps <- short$gaps
  found_labels <- vapply(models, `[[`, "", "label_start")
  # The headline opens on the first model's label, so that one takes the form
  # that starts a sentence.
  labels <- vapply(models, `[[`, "", "label")
  labels[[1]] <- found_labels[[1]]
  found_classes <- vapply(models, `[[`, "", "class")
  found_articles <- ipw_fitter_article(found_classes)
  found_gaps <- vapply(gaps, function(gap) format(signif(gap, 2)), "")
  found_move <- format(signif(move, 2))
  fitters <- unique(found_classes)

  # One line per model and one remedy per fitting routine, each written as a
  # template that reads its values from the vectors above, so that nothing the
  # caller named is read as markup.
  found <- sprintf(
    "{found_labels[[%1$d]]}, {found_articles[[%1$d]]} \\
    {.cls {found_classes[[%1$d]]}} fit, is about \\
    {found_gaps[[%1$d]]} standard errors short of solving them.",
    seq_along(models)
  )
  names(found) <- rep("x", length(found))
  remedies <- vapply(seq_along(fitters), ipw_score_gap_remedy, "", fitters)
  names(remedies) <- rep("i", length(remedies))

  warn(
    c(
      "{labels} {?was/were} fit short of the solution to \\
      {?its/their} own estimating equations.",
      found,
      x = "{.fun ipw}'s estimates and outcome model coefficients differ from \\
      the ones {.arg outcome_mod} gives by up to {found_move} standard \\
      errors.",
      i = "{.fun ipw} solves the propensity score model, the outcome model, \\
      and the effects as one system and reports that solution, which is the \\
      M-estimator.",
      remedies,
      i = "Then rebuild the weights and refit the outcome model."
    ),
    warning_class = "propensity_ipw_convergence_warning",
    gap = gaps,
    move = move,
    call = call
  )
}

# The stacked rows at the seed, or `NULL` where they cannot be evaluated.
ipw_score_gap_rows <- function(
  spec,
  layout,
  standardized = NULL,
  call = rlang::caller_env()
) {
  tryCatch(
    withCallingHandlers(
      {
        if (!is.null(standardized)) {
          spec <- standardized$spec
          layout <- ipw_theta_layout(spec, call = call)
        }
        build_ipw_psi(spec, layout, call = call)(unname(layout$init))
      },
      warning = function(cnd) rlang::cnd_muffle(cnd),
      message = function(cnd) rlang::cnd_muffle(cnd)
    ),
    error = function(cnd) NULL
  )
}

# The refit to suggest for one fitting routine, as a template that reads the
# routine's class from `fitters[[i]]`. With the values given for
# `nnet::multinom()`, the routine reaches the root wherever a covariate's mean
# is within about a hundred spreads of zero. Beyond that it does not reach the
# root at any tolerance, and it does once the covariate is centered and scaled.
ipw_score_gap_remedy <- function(i, fitters) {
  switch(
    fitters[[i]],
    multinom = "Refit a {.cls multinom} model with a tighter tolerance and \\
    more iterations, for example \\
    {.code nnet::multinom(..., reltol = 1e-12, maxit = 1000)}. If a covariate \\
    is far from zero relative to its spread, center and scale it first: \\
    {.fun nnet::multinom} may not reach the solution at any tolerance \\
    otherwise.",
    rlm = "Refit an {.cls rlm} model with a tighter tolerance and more \\
    iterations, for example {.code MASS::rlm(..., acc = 1e-10, maxit = 200)}.",
    glm = "Refit a {.cls glm} model with a tighter tolerance and more \\
    iterations, for example \\
    {.code glm(..., control = glm.control(epsilon = 1e-12, maxit = 100))}.",
    sprintf(
      "Refit %s {.cls {fitters[[%d]]}} model with a tighter convergence \\
      tolerance.",
      ipw_fitter_article(fitters[[i]]),
      i
    )
  )
}

# The article a class name takes when it is read aloud. `lm` and `rlm` are read
# letter by letter and begin with a vowel sound, so they take "an"; every other
# class a model here can have takes "a".
ipw_fitter_article <- function(classes) {
  ifelse(classes %in% c("lm", "rlm"), "an", "a")
}

# The models whose distance from their own root is measured: each propensity
# score model and each numerator model the caller fit, with the positions of
# its coefficient rows, the name and label it is reported under, and its class.
#
# A model's rows are its coefficients' and nothing else. The moments a block
# carries beside them, the spread of a dose's density and a marginal
# numerator's proportions or moments, are seeded at their exact roots by
# construction and belong to no fit the caller could refit. The mean and
# contrast rows are left out for the same reason. So is the outcome model: its
# rows at the seed are its weighted score at the caller's own weights, and an
# outcome model far from its root is one with no finite fit, which the solve
# already reports in its own terms and which no tighter tolerance repairs.
#
# The labels follow the ones the package's other reports use: `wt_mod` and
# `stabilize` on the single-treatment routes, and on the joint route the name
# each treatment model was given, `wt_mod` there being the container the two
# arrived in.
ipw_score_models <- function(spec, layout) {
  idx <- layout$idx

  if (identical(spec$exposure_type, "joint_models")) {
    return(ipw_score_models_joint(spec, idx))
  }

  models <- list(ipw_score_model(
    "wt_mod",
    cli::format_inline("{.arg wt_mod}"),
    class = spec$ps$class,
    rows = idx$ps[seq_along(spec$ps$coefs)]
  ))

  # A numerator model is stacked only where the stabilization block estimates
  # it: a fixed score takes the place of any model the weights also record, and
  # a dose's numerator may be the marginal or integrated density instead.
  numerator <- spec$stab$model
  stacked <- if (identical(spec$exposure_type, "continuous")) {
    identical(spec$numerator, "model")
  } else {
    length(idx$stab) > 0L
  }
  if (!is.null(numerator) && stacked) {
    models <- c(
      models,
      list(ipw_score_model(
        "stabilize",
        cli::format_inline("{.arg stabilize}"),
        class = numerator$class,
        rows = idx$stab[seq_along(numerator$coefs)]
      ))
    )
  }

  models
}

# The same list on the joint route: each treatment model in the order the
# stacked system holds them, then each numerator model a component was
# stabilized on.
ipw_score_models_joint <- function(spec, idx) {
  ps_positions <- ipw_joint_models_positions(idx$ps, spec$ps$widths)
  stab_positions <- ipw_joint_models_positions(idx$stab, spec$stab$widths)

  treatments <- lapply(seq_along(spec$names), function(i) {
    name <- spec$names[[i]]
    ipw_score_model(
      name,
      cli::format_inline("{.arg {name}}"),
      class = spec$ps$classes[[i]],
      rows = ps_positions[[i]][seq_along(spec$ps$coefs[[i]])]
    )
  })

  numerators <- lapply(seq_along(spec$names), function(i) {
    stab <- spec$stab$components[[i]]
    if (!identical(stab$numerator, "model")) {
      return(NULL)
    }
    name <- spec$names[[i]]
    ipw_score_model(
      paste("the numerator model of", name),
      cli::format_inline("the numerator model of {.arg {name}}"),
      cli::format_inline("The numerator model of {.arg {name}}"),
      class = stab$model$class,
      rows = stab_positions[[i]][seq_along(stab$model$coefs)]
    )
  })

  c(treatments, Filter(Negate(is.null), numerators))
}

ipw_score_model <- function(name, label, label_start = label, class, rows) {
  list(
    name = name,
    label = label,
    label_start = label_start,
    class = class,
    rows = rows
  )
}

# The class a model is reported under: its first, which names the routine that
# fit it rather than a class it inherits from.
ipw_model_fitter <- function(model) {
  class(model)[[1]]
}
