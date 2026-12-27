# Effect modification for the M-estimation path of ipw(). `.by` names a
# modifier, and the result reports the effects it already reported for the whole
# sample, then one set of effects within each stratum of that modifier, then one
# set contrasting each non-reference stratum against the reference one.
# Everything here is unexported and splits three ways: the refusals that decide
# whether a request can be answered at all, the resolution of the modifier into
# the strata the stacked blocks in R/ipw-psi.R are built from, and the labels the
# estimates table keys its rows by.

# The group label the rows estimated over the whole sample carry. Every other
# row names a stratum, so the whole-sample rows need a name of their own for the
# column to name a subgroup in every row.
ipw_overall_group <- "overall"

# Whether a captured `.by` names nothing. That is the default, and every path
# outside this file has to behave exactly as it did before `.by` existed when it
# holds.
ipw_by_absent <- function(.by) {
  is.null(.by) || rlang::quo_is_null(.by)
}

# ---- refusals that do not need the modifier ---------------------------------

# Refuse `.by` on every path but M-estimation. The stratum means and the
# contrasts built from them are parameters of the stacked system, which is how
# their standard errors come out of the same sandwich as everything else; the
# linearization path solves no such system and its influence functions are
# derived for the whole-sample Hajek means alone, and the robust diagnostic is
# that path with the correction for having estimated the weights dropped.
check_ipw_by_method <- function(.by, se_method, call = rlang::caller_env()) {
  if (ipw_by_absent(.by) || identical(se_method, "mestimation")) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} does not support {.arg .by} with {.val {se_method}} \\
      standard errors.",
      x = "The stratum effects and their contrasts are parameters of the \\
      stacked estimating equations, and the {se_method} path solves no such \\
      system.",
      i = "Use {.code se_method = \"mestimation\"} to report effects by \\
      {.arg .by}."
    ),
    error_class = "propensity_ipw_by_method_error",
    call = call
  )
}

# Refuse `.by` for a continuous exposure, the one exposure type whose path
# reports no counterfactual contrast to modify. A binary or a categorical fit
# reports contrasts of standardized means, and a stratum's effect is those means
# taken over the stratum's units. A continuous exposure has no such means:
# `ipw()` reports the marginal structural model's own exposure coefficient,
# which is a single number for the whole sample with no per-stratum counterpart
# the stacked blocks could build.
check_ipw_by_exposure <- function(.by, call = rlang::caller_env()) {
  if (ipw_by_absent(.by)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} does not support {.arg .by} for continuous exposures.",
      x = "A continuous exposure reports the marginal structural model's own \\
      exposure coefficient rather than a set of standardized means, so there \\
      is no effect within a subgroup for it to report.",
      i = "Omit {.arg .by} to report the overall effect.",
      i = "To compare subgroups, fit the propensity score and outcome models \\
      within each subgroup. Those fits share no units, so the variance of a \\
      difference between two subgroups is the sum of their variances."
    ),
    error_class = "propensity_ipw_by_exposure_error",
    call = call
  )
}

# ---- resolving the modifier -------------------------------------------------

# The strata a `.by` request names, or NULL when it names nothing. `data` is the
# frame the modifier is read from: `.data` when the caller supplied one, and the
# outcome model's own model frame otherwise. `exposure` is the 0/1 recode, which
# the estimability check reads, and `contrasts` is the set of effect measures
# the whole-sample rows report, which the stratum measures are taken from.
#
# The refusals run in the order a request fails in rather than in the order the
# pieces are computed: what the modifier is has to be settled before what its
# strata hold, and both before the outcome model is inspected for a term letting
# the effect differ across them. That last one is a warning, so a request this
# function will not answer is refused rather than diagnosed first.
ipw_resolve_by <- function(
  .by,
  data,
  exposure,
  exposure_levels,
  exposure_name,
  outcome_mod,
  contrasts,
  wts = NULL,
  call = rlang::caller_env()
) {
  if (ipw_by_absent(.by)) {
    return(NULL)
  }

  name <- ipw_by_column(.by, data, call = call)
  values <- data[[name]]

  check_ipw_by_missing(values, name, call = call)
  check_ipw_by_type(values, name, call = call)

  # A level no unit carries names an empty stratum, which has no mean to
  # standardize and no contrast to report. The fits drop unused levels
  # themselves, so dropping them here is the same reading of the modifier the
  # models were fit under.
  values <- droplevels(as.factor(values))
  levels <- levels(values)
  labels <- paste0(name, " = ", levels)

  indicators <- matrix(
    0,
    nrow = length(values),
    ncol = length(levels),
    dimnames = list(NULL, levels)
  )
  for (stratum in seq_along(levels)) {
    indicators[, stratum] <- as.numeric(values == levels[[stratum]])
  }

  check_ipw_by_levels(
    indicators,
    exposure,
    exposure_levels,
    exposure_name,
    labels,
    call = call
  )
  check_ipw_by_interaction(outcome_mod, exposure_name, name, call = call)
  check_ipw_by_stabilizer(wts, name, call = call)

  list(
    name = name,
    levels = levels,
    labels = labels,
    # Each non-reference stratum against the reference one, which is the first
    # level of the modifier.
    em_labels = if (length(labels) > 1L) {
      paste(labels[-1], "vs", labels[[1]])
    } else {
      character(0)
    },
    indicators = indicators,
    # An odds ratio is noncollapsible, so two strata with the same conditional
    # odds ratio can report different marginal ones. The whole-sample rows keep
    # it and the stratum rows report the collapsible measures alone.
    contrasts = setdiff(contrasts, "log(or)")
  )
}

# The one column of `data` a `.by` request names. Selection is tidyselect's, so
# a bare name, a string, and a name held in a variable all reach the same
# column, and a column that is not there is reported by tidyselect in the terms
# the caller wrote.
ipw_by_column <- function(.by, data, call = rlang::caller_env()) {
  loc <- tidyselect::eval_select(
    .by,
    data,
    allow_rename = FALSE,
    error_call = call
  )

  if (!identical(length(loc), 1L)) {
    # The two ways to miss one column want different advice. A selection that
    # reached several columns has variables to cross into one; a selection that
    # reached none has nothing to cross, and crossing is the wrong thing to
    # reach for.
    remedy <- if (length(loc) == 0L) {
      "The selection matched no column of the outcome model's data. Name one \\
      column of it, or leave {.arg .by} unset for the ungrouped fit."
    } else {
      "Effects are reported within the levels of a single variable. Cross two \\
      variables into one column, with {.fun interaction}, and name that column \\
      instead."
    }

    abort(
      c(
        "{.arg .by} must name exactly one modifier.",
        x = "It names {length(loc)} column{?s}.",
        i = remedy
      ),
      error_class = "propensity_ipw_by_arg_error",
      call = call
    )
  }

  names(loc)
}

check_ipw_by_missing <- function(values, name, call = rlang::caller_env()) {
  n_missing <- sum(is.na(values))

  if (n_missing == 0L) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg .by} must name a modifier with no missing values.",
      x = "{.val {name}} has {n_missing} missing value{?s}.",
      i = "A missing value names no subgroup, so the units carrying one belong \\
      to none of the strata the effects would be reported within.",
      i = "Drop those rows and refit both models, or recode the missing values \\
      as a level of their own."
    ),
    error_class = "propensity_ipw_by_missing_error",
    call = call
  )
}

check_ipw_by_type <- function(values, name, call = rlang::caller_env()) {
  if (is.factor(values) || is.character(values)) {
    return(invisible(TRUE))
  }

  supplied <- ipw_class_article(values)

  abort(
    c(
      "{.arg .by} must name a factor or a character modifier.",
      x = "{.val {name}} is {supplied}.",
      i = "The effects are reported within the levels of the modifier, so it \\
      has to name a fixed set of subgroups.",
      i = "Cut a continuous variable into groups with {.fun cut}, or convert a \\
      logical or a numeric code to a factor, and refit both models on that \\
      column."
    ),
    error_class = "propensity_ipw_by_type_error",
    call = call
  )
}

# The article-bearing description of a column's type, for a message naming the
# type that was supplied. `ipw_class_articles` covers the model-frame classes;
# anything else is named by its class.
ipw_class_article <- function(x) {
  class_name <- stats::.MFclass(x)

  if (class_name %in% names(ipw_class_articles)) {
    return(ipw_class_articles[[class_name]])
  }

  paste("an object of class", class(x)[[1L]])
}

# Require every stratum to hold every exposure level. The effects within a
# stratum are contrasts of the counterfactual means taken over that stratum's
# units, and a stratum in which nobody took some level identifies neither the
# mean there nor any contrast against it. The outcome model still predicts at
# that level, so the fit would return a number: an extrapolation from the strata
# that do hold it, reported as though it had been estimated.
#
# Counting the distinct values a stratum holds is not enough once the exposure
# has more than two levels, since a stratum can hold two of three and still be
# missing a contrast. What is required is membership, level by level.
#
# Only the first incomplete stratum is named, the way
# `first_identical_design_pair()` reports the first offending pair: every fix is
# a coarser modifier, after which the check runs again over the new strata.
# Neither model can be refit to supply a comparison the data do not hold.
#
# `sampled` says the units passed are the ones of positive sampling weight,
# which are the only units the population a sampling-weighted fit describes
# holds. A stratum whose units at some level all have sampling weight zero is
# missing that level from the population as surely as one with no such unit.
check_ipw_by_levels <- function(
  indicators,
  exposure,
  exposure_levels,
  exposure_name,
  labels,
  sampled = FALSE,
  call = rlang::caller_env()
) {
  exposure <- as.character(exposure)
  exposure_levels <- as.character(exposure_levels)

  absent <- lapply(
    seq_along(labels),
    function(stratum) {
      setdiff(exposure_levels, exposure[indicators[, stratum] == 1])
    }
  )
  incomplete <- lengths(absent) > 0L

  if (!any(incomplete)) {
    return(invisible(TRUE))
  }

  first <- which(incomplete)[[1L]]
  stratum <- labels[[first]]
  missing_levels <- absent[[first]]
  unit <- if (sampled) "unit of positive sampling weight" else "unit"

  abort(
    c(
      "{.arg .by} must name a modifier whose subgroups each hold every \\
      exposure level.",
      x = "{.val {stratum}} holds no {unit} with {.val {exposure_name}} set \\
      to {.val {missing_levels}}.",
      i = "An effect within a subgroup contrasts the exposure levels inside \\
      it, so a subgroup missing one of them has no contrast to report there.",
      i = "Use a coarser modifier, one whose subgroups each hold every \\
      exposure level. Refitting either model does not help: the data hold no \\
      comparison there."
    ),
    error_class = "propensity_ipw_by_levels_error",
    call = call
  )
}

# The same requirement read over the units of positive sampling weight, for a
# fit whose propensity score model was fit with sampling weights. A unit of
# sampling weight zero takes no part in any stratum's mean, so the levels a
# stratum holds are the ones its other units took.
check_ipw_by_sampled_levels <- function(
  by,
  exposure,
  exposure_levels,
  exposure_name,
  sampling_weights,
  call = rlang::caller_env()
) {
  if (is.null(by) || is.null(sampling_weights)) {
    return(invisible(TRUE))
  }

  kept <- sampling_weights > 0
  check_ipw_by_levels(
    by$indicators[kept, , drop = FALSE],
    exposure[kept],
    exposure_levels,
    exposure_name,
    by$labels,
    sampled = TRUE,
    call = call
  )
}

# Report an outcome model with no term reading the exposure and the modifier
# together. The stratum effects are g-computation on the model as specified, so
# such a model predicts the same contrast in every stratum up to the covariate
# distribution each one has, and the effect modification it reports is a
# property of the model rather than of the data. It is a warning rather than an
# error because the fit is still an honest reading of the model that was
# supplied.
check_ipw_by_interaction <- function(
  outcome_mod,
  exposure_name,
  name,
  call = rlang::caller_env()
) {
  term_labels <- attr(stats::terms(outcome_mod), "term.labels")
  interacts <- any(vapply(
    term_labels,
    function(term) {
      vars <- ipw_term_vars(term)
      exposure_name %in% vars && name %in% vars
    },
    logical(1)
  ))

  if (interacts) {
    return(invisible(TRUE))
  }

  term <- paste0(exposure_name, ":", name)

  warn(
    c(
      "{.arg outcome_mod} has no term reading both {.val {exposure_name}} and \\
      {.val {name}}.",
      i = "The stratum effects are g-computation on {.arg outcome_mod} as it \\
      was specified, so a model with no such term forces one and the same \\
      effect on every subgroup.",
      i = "Add {.code {term}} to {.arg outcome_mod} and refit it to let the \\
      effect differ across the levels of {.val {name}}."
    ),
    warning_class = "propensity_ipw_by_interaction_warning",
    call = call
  )

  invisible(FALSE)
}

# The stabilizer a `.by` request was given. The default one is the marginal
# probability of the exposure, which conditions on nothing: it is a constant
# within each exposure arm, so it tightens the weights by the little the whole
# sample explains and by nothing the modifier explains. A fit reporting effects
# within the strata of a modifier is the case where a numerator conditioning on
# that modifier is worth having, so the fit reports what it was given rather
# than leaving the reader to notice.
#
# It is a warning rather than an error, for the reason the missing interaction
# term is one: a numerator that conditions on nothing leaves the estimator
# consistent for the same stratum effects, and the fit still returns.
#
# Unstabilized weights carry no numerator to report on, and a score the caller
# supplied is one this check has nothing to say about: which variables it
# conditions on is a statement about the reported model that a vector of numbers
# does not carry.
#
# A fitted model does carry it. Its terms say which variables the numerator
# varies with, so a numerator model that never reads the modifier conditions on
# nothing the modifier explains, which is exactly what the default stabilizer
# does and exactly what this reports. A model that reads the modifier, whether
# on its own or through a transformation of it, is the numerator this would ask
# for and is silent.
check_ipw_by_stabilizer <- function(wts, name, call = rlang::caller_env()) {
  if (is.null(wts) || !is_stabilized(wts)) {
    return(invisible(TRUE))
  }

  model <- numerator_model(wts)

  if (!is.null(model)) {
    return(check_ipw_by_numerator_model(model, name, call = call))
  }

  if (!is.null(stabilization_score(wts))) {
    return(invisible(TRUE))
  }

  warn(
    c(
      "The weights {.arg outcome_mod} was fit with are stabilized on a \\
      numerator that conditions on nothing.",
      i = "The default stabilizer is the marginal probability of the exposure, \\
      which is constant within each exposure arm, so it tightens the weights \\
      by nothing {.val {name}} explains.",
      i = "A numerator conditioning on {.val {name}} leaves the estimator \\
      consistent for the same stratum effects and tightens the weights \\
      further. Build one with {.fun wt_ate}'s {.arg stabilize}, given a model \\
      of the exposure on {.val {name}}, or with its \\
      {.arg stabilization_score}, evaluated at the exposure each unit took; \\
      see {.strong Stabilization} in {.fun wt_ate}."
    ),
    warning_class = "propensity_ipw_by_stabilizer_warning",
    call = call
  )

  invisible(FALSE)
}

# The same report, made of a numerator the caller fit rather than of the default
# one. What separates them is that a model names the variables it read, so the
# report can say which numerator was built instead of the one asked for, and can
# stay silent where the modifier is among them.
check_ipw_by_numerator_model <- function(
  model,
  name,
  call = rlang::caller_env()
) {
  variables <- numerator_model_variables(model)

  # A model that will not report its terms says nothing either way, and a report
  # asserting that the modifier is absent from terms nothing could read would be
  # a statement about the model rather than about what it conditions on.
  if (is.null(variables) || name %in% variables) {
    return(invisible(TRUE))
  }

  # An intercept-only model reports terms and reads none: it is the marginal
  # numerator fit as a model, and the report says so rather than interpolating
  # an empty vector into a sentence built for names.
  model_bullet <- if (length(variables) == 0) {
    "{.arg stabilize} was given a model of the exposure on an intercept \\
    alone, the marginal numerator fit as a model, so the numerator does not \\
    vary with {.val {name}} and tightens the weights by nothing it explains."
  } else {
    "{.arg stabilize} was given a model of the exposure on \\
    {.val {variables}}, so the numerator does not vary with {.val {name}} \\
    and tightens the weights by nothing it explains."
  }

  warn(
    c(
      "The weights {.arg outcome_mod} was fit with are stabilized on a \\
      numerator that does not read {.val {name}}.",
      i = model_bullet,
      i = "A numerator conditioning on {.val {name}} as well leaves the \\
      estimator consistent for the same stratum effects and tightens the \\
      weights further. Refit the model supplied to {.arg stabilize} with \\
      {.val {name}} among its terms; see {.strong Stabilization} in \\
      {.fun wt_ate}."
    ),
    warning_class = "propensity_ipw_by_stabilizer_warning",
    call = call
  )

  invisible(FALSE)
}

# The variables a fitted numerator model reads, or NULL for a fit that reports
# no terms. They are read off the terms object rather than off the formula, so
# that a model written with a dot is asked about the variables the dot stood for
# rather than about the dot. A variable entering through a transformation is
# among them, `all.vars()` reaching past the call to the names inside it, which
# is the question being asked: a numerator built on a spline of the modifier
# varies with the modifier.
numerator_model_variables <- function(model) {
  model_terms <- tryCatch(stats::terms(model), error = function(e) NULL)
  if (is.null(model_terms)) {
    return(NULL)
  }

  all.vars(stats::delete.response(model_terms))
}

# ---- the rows a resolved `.by` contributes ----------------------------------

# The weights one stratum's marginal means standardize over: the estimand's tilt
# restricted to that stratum. `tilt` is NULL for ate, whose tilt is the constant
# one, leaving the stratum indicator on its own. For a sampling-weighted fit it
# is the tilt times the sampling weights, which is all it takes for the stratum
# means to be the ones in the population the sample stands for. The seed and
# the psi rows both read it from here, because a seed that weighted the
# predictions differently from the row it seeds would not sit at that row's
# root.
ipw_by_stratum_weight <- function(indicators, stratum, tilt) {
  if (is.null(tilt)) indicators[, stratum] else tilt * indicators[, stratum]
}

# The stratum blocks are written against an exposure of any arity. `preds` is
# one counterfactual prediction vector per exposure level, in the order the
# stratum mu block stores them; `reference` is the position in it of the level
# every contrast is taken against, and `comparisons` the positions of the levels
# compared to it, in the order the estimates table reports them.
#
# A binary spec stores its pair exposed-first, matching the whole-sample mu
# block it grew out of, so its reference is the second element and its single
# comparison the first. A categorical spec stores its levels reference-first, so
# its reference is the first element and its comparisons the rest. Stating both
# as positions is what lets one set of blocks serve the two.

# The suffix each contrast seed is named by, and the label its out-of-domain
# reports are made under: a subgroup on its own where the exposure names no
# contrasts, and the contrast within the subgroup where it does.
ipw_by_contrast_suffixes <- function(contrast_labels, group) {
  if (is.null(contrast_labels)) {
    return(group)
  }

  paste(contrast_labels, group)
}

# Plug-in init values for the stratum blocks, seeded the way the whole-sample
# blocks are: each stratum mean at the tilt-weighted mean of the counterfactual
# predictions over that stratum, which is the exact root of its psi row, and
# each contrast at the value those means imply. `mu_names` is the whole-sample
# mu block's naming, which each stratum's block reuses under its own label.
ipw_init_by <- function(
  spec,
  preds,
  reference,
  comparisons,
  mu_names,
  contrast_labels,
  tilt
) {
  by <- spec$by

  if (is.null(by)) {
    return(list(mu = numeric(0), contrast = numeric(0)))
  }

  # One mean per exposure level per stratum, stratum-major, so the pair or the
  # tuple belonging to one stratum sits together, which is the order the psi
  # rows and the layout index read them in.
  mu <- lapply(seq_along(by$labels), function(i) {
    w <- ipw_by_stratum_weight(by$indicators, i, tilt)
    vapply(preds, function(pred) stats::weighted.mean(pred, w), numeric(1))
  })

  mu_block <- stats::setNames(
    unlist(mu, use.names = FALSE),
    unlist(lapply(by$labels, function(label) paste0(mu_names, "_", label)))
  )

  stratum <- lapply(seq_along(by$labels), function(i) {
    suffixes <- ipw_by_contrast_suffixes(contrast_labels, by$labels[[i]])
    unlist(lapply(seq_along(comparisons), function(j) {
      ipw_init_contrasts(
        by$contrasts,
        mu[[i]][[comparisons[[j]]]],
        mu[[i]][[reference]],
        suffix = suffixes[[j]]
      )
    }))
  })

  em <- lapply(seq_along(by$em_labels), function(m) {
    suffixes <- ipw_by_contrast_suffixes(contrast_labels, by$em_labels[[m]])
    stats::setNames(
      stratum[[m + 1L]] - stratum[[1L]],
      unlist(lapply(suffixes, function(suffix) {
        paste0(by$contrasts, "_", suffix)
      }))
    )
  })

  list(mu = mu_block, contrast = c(unlist(stratum), unlist(em)))
}

# One out-of-domain reporter per stratum and comparison, in the order the
# contrast rows visit them, so a stratum whose marginal means leave the domain
# of a transform names the subgroup, and the contrast within it, that did.
# Built once for the fit rather than once per evaluation, so each undefined
# effect reports once however often the solver revisits it.
#
# The effect-modification rows are differences of the stratum contrast
# parameters and have no domain of their own, so they need none.
ipw_by_reporters <- function(by, contrast_labels) {
  if (is.null(by)) {
    return(NULL)
  }

  labels <- unlist(lapply(by$labels, function(group) {
    ipw_by_contrast_suffixes(contrast_labels, group)
  }))

  lapply(labels, ipw_contrast_reporter)
}

# The stratum blocks of one psi evaluation. The marginal-mean rows are the
# whole-sample rows restricted to a stratum: the root of
# sum_i h(e_i) I(v_i = s) (pred_a(x_i) - mu_a_s) = 0 is the tilt-weighted mean of
# the counterfactual predictions over the units of stratum s.
#
# The contrast rows come in two groups. The stratum contrasts transform that
# stratum's pair of means the way the whole-sample contrasts transform theirs.
# The effect-modification rows are read off the stratum contrast parameters
# rather than recomputed from the means, so each one is the difference of two
# parameters the system already carries and its derivative is exact.
ipw_by_psi_rows <- function(
  preds,
  reference,
  comparisons,
  tilt,
  indicators,
  forms,
  th_mu,
  th_con,
  reporters
) {
  n <- length(preds[[1L]])
  n_levels <- length(preds)
  n_strata <- ncol(indicators)
  n_comparisons <- length(comparisons)
  n_forms <- length(forms)
  # The contrast rows one group contributes: contrast-major and effect-minor,
  # the order an ungrouped fit already reports its whole-sample block in.
  block <- n_comparisons * n_forms

  mu_rows <- matrix(0, nrow = n_levels * n_strata, ncol = n)
  con_rows <- matrix(0, nrow = length(th_con), ncol = n)

  for (stratum in seq_len(n_strata)) {
    w <- ipw_by_stratum_weight(indicators, stratum, tilt)
    mu_at <- (stratum - 1L) * n_levels

    for (level in seq_len(n_levels)) {
      mu_rows[mu_at + level, ] <- w * (preds[[level]] - th_mu[[mu_at + level]])
    }

    for (j in seq_len(n_comparisons)) {
      mu_hi <- th_mu[[mu_at + comparisons[[j]]]]
      mu_lo <- th_mu[[mu_at + reference]]
      reporter <- reporters[[(stratum - 1L) * n_comparisons + j]]

      for (f in seq_len(n_forms)) {
        row <- (stratum - 1L) * block + (j - 1L) * n_forms + f
        value <- ipw_contrast_value(
          forms[[f]],
          mu_hi,
          mu_lo,
          reporter = reporter
        )
        con_rows[row, ] <- value - th_con[[row]]
      }
    }
  }

  for (m in seq_len(n_strata - 1L)) {
    for (within in seq_len(block)) {
      row <- (n_strata + m - 1L) * block + within
      value <- th_con[[m * block + within]] - th_con[[within]]
      con_rows[row, ] <- value - th_con[[row]]
    }
  }

  list(mu = mu_rows, contrast = con_rows)
}

# The identity columns of the reported rows: the effect measure, the level or
# the pair of levels the contrast column names, and the subgroup where `.by`
# names one. The counterfactual mean at each exposure level leads, one row per
# level in level order with the reference level first, and the contrasts built
# from those means follow. Without `.by` no subgroup is named at all.
#
# With `.by` the whole-sample block is followed by the means within each
# stratum, then one contrast block per stratum and one per non-reference
# stratum against the reference one, each repeating the whole-sample block's
# contrast-major, effect-minor order over the measures a subgroup reports. A
# stratum contrast compares two strata's effects and has no mean of its own, so
# the mean rows stop at the strata themselves.
ipw_estimate_rows <- function(spec) {
  if (!is.null(spec$joint)) {
    return(ipw_joint_estimate_rows(spec$joint))
  }

  levels <- spec$exposure_levels
  means <- rep("mean", length(levels))
  contrast_labels <- ipw_estimate_contrast_labels(spec)
  effect <- rep(spec$contrasts, times = ipw_n_contrasts(spec))
  contrast <- rep(contrast_labels, each = length(spec$contrasts))

  if (is.null(spec$by)) {
    return(list(
      effect = c(means, effect),
      contrast = c(levels, contrast),
      group = NULL
    ))
  }

  strata <- spec$by$labels
  groups <- c(strata, spec$by$em_labels)
  by_effect <- rep(spec$by$contrasts, times = ipw_n_contrasts(spec))
  by_contrast <- rep(contrast_labels, each = length(spec$by$contrasts))

  list(
    effect = c(
      means,
      effect,
      rep(means, times = length(strata)),
      rep(by_effect, times = length(groups))
    ),
    contrast = c(
      levels,
      contrast,
      rep(levels, times = length(strata)),
      rep(by_contrast, times = length(groups))
    ),
    group = c(
      rep(ipw_overall_group, length(means) + length(effect)),
      rep(strata, each = length(means)),
      rep(groups, each = length(by_effect))
    )
  )
}

# The pair of levels each contrast row compares. A binary exposure compares one
# pair and a categorical exposure one pair per non-reference level, and both are
# written the same way, so a reader of either table finds the comparison named
# rather than left to the reader of a binary one to infer.
ipw_estimate_contrast_labels <- function(spec) {
  if (identical(spec$exposure_type, "categorical")) {
    return(ipw_contrast_labels(spec))
  }

  levels <- spec$exposure_levels
  paste(levels[[2]], "vs", levels[[1]])
}
