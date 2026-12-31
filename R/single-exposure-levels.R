# Levels of a factor in a propensity score model at which an exposure level
# does not occur.
#
# A fixed effect for a cluster in which every unit is treated, or none is, has no
# finite maximum likelihood estimate: the likelihood keeps rising as the
# cluster's coefficient grows. `glm()` stops when the deviance stops moving,
# which happens long before the coefficient is large enough for the separation
# guards to see, so the fit reports convergence with no warning, the fitted
# probabilities of the cluster's units are within rounding of the exposure they
# all had (1e-8 or so), and their ATE weights are near 1. Those units have no
# counterpart under the other exposure within their cluster, and they carry the
# bias of the cluster-level confounding the fixed effect was meant to absorb. A
# multinomial fit with a cluster that lacks one exposure level is the same thing
# for that level.
#
# Nothing the scores or the weights show tells this apart from a good fit, so
# the condition is read off the data the model was fit to: a main-effect factor
# term with a level at which some exposure level does not occur. That is a level
# the model cannot fit, however close to the boundary the optimizer happened to
# stop. `ipw()` refuses such a model and the weight functions warn about it, and
# both read the levels through `single_exposure_levels()`, so the two cannot
# disagree about which models they describe.

# The main-effect factor terms of `model` that have a level at which some
# exposure level does not occur, as a list with one entry per such term: the term
# label, the levels, the term's values over the rows of the model frame (so a
# caller can compare the grouping with another), and whether the exposure is
# binary.
#
# The rows read are the rows the model frame holds, which are the rows the model
# was fit to: the frame already reflects `subset` and the rows `na.action`
# dropped, under `na.exclude` as under `na.omit`. On every route `ipw()`
# accepts, they are also the rows its propensity score equations are read over:
# a model fit to other rows than the outcome model is refused, except where the
# linearization reads the equations over every row the propensity score model
# was fit to. A unit with a prior weight of zero is read as not fit to, since
# it does not enter the likelihood. `data` is
# a frame to rebuild the model frame from when the fit cannot rebuild its own,
# as a fit whose data is gone cannot; with neither there is nothing to read and
# the result is empty, so the check never stops an analysis it cannot measure.
#
# Only main-effect terms are read, and only those whose column in the model frame
# is a factor, a character vector, or a logical vector, the classes
# `model.matrix()` expands into one column per level. An additive model's smooth
# terms are penalized, so a random-effect smooth of a cluster has a finite
# estimate whatever its clusters hold, and only its parametric terms are read.
single_exposure_levels <- function(model, data = NULL) {
  labels <- single_exposure_candidates(model)
  if (length(labels) == 0) {
    return(list())
  }

  frame <- single_exposure_frame(model, data)
  if (is.null(frame)) {
    return(list())
  }

  exposure <- single_exposure_response(frame)
  if (is.null(exposure)) {
    return(list())
  }

  fitted_rows <- !is.na(exposure)
  prior <- if (inherits(model, "glm")) model$prior.weights
  if (length(prior) == nrow(frame)) {
    fitted_rows <- fitted_rows & prior > 0
  }
  n_exposure <- length(unique(exposure[fitted_rows]))

  found <- list()
  for (label in labels) {
    values <- frame[[label]]
    if (is.null(values)) {
      values <- frame[[gsub("^`|`$", "", label)]]
    }
    if (!(is.factor(values) || is.character(values) || is.logical(values))) {
      next
    }

    counts <- table(factor(values[fitted_rows]), exposure[fitted_rows])
    lacking <- rownames(counts)[rowSums(counts > 0) < n_exposure]
    if (length(lacking) > 0) {
      found[[length(found) + 1L]] <- list(
        term = label,
        levels = lacking,
        values = values,
        binary = n_exposure <= 2L
      )
    }
  }

  found
}

# The labels of the main-effect terms that may expand into one column per
# level. The classes the model frame recorded for its variables say which those
# are without building the frame again, which matters for a fit that keeps no
# frame of its own: `nnet::multinom()` rebuilds one by evaluating its fitting
# call, and a model with no factor term is then read without doing so. A terms
# object that records no classes leaves every main-effect term a candidate, to
# be settled against the frame.
single_exposure_candidates <- function(model) {
  model_terms <- if (inherits(model, "gam")) {
    model$pterms
  } else {
    tryCatch(stats::terms(model), error = function(e) NULL)
  }
  if (is.null(model_terms)) {
    return(character())
  }

  labels <- attr(model_terms, "term.labels")[attr(model_terms, "order") == 1L]
  classes <- attr(model_terms, "dataClasses")
  if (is.null(classes)) {
    return(labels)
  }

  label_classes <- classes[labels]
  unquoted <- is.na(label_classes)
  label_classes[unquoted] <- classes[gsub("^`|`$", "", labels[unquoted])]
  labels[label_classes %in% c("factor", "ordered", "character", "logical")]
}

single_exposure_frame <- function(model, data = NULL) {
  frame <- tryCatch(stats::model.frame(model), error = function(e) NULL)
  if (is.null(frame) && !is.null(data)) {
    frame <- tryCatch(
      stats::model.frame(stats::terms(model), data = data),
      error = function(e) NULL
    )
  }

  frame
}

# The exposure as a vector of labels, so a 0/1 number, a logical, and a factor
# are counted alike. A response this check cannot read as one exposure per unit,
# such as a matrix of counts or a proportion, gives `NULL`.
single_exposure_response <- function(frame) {
  exposure <- stats::model.response(frame)

  if (is.null(exposure) || !is.null(dim(exposure))) {
    return(NULL)
  }
  if (is.numeric(exposure) && !all(exposure %in% c(0, 1, NA))) {
    return(NULL)
  }

  as.character(exposure)
}

# Whether a term's values group the units as the clusters do: one cluster per
# level and one level per cluster. `cluster` is the resolved record
# `ipw_resolve_cluster()` returns, over the units the analysis reads, and a
# record over other rows than the term's is not the same grouping.
single_exposure_term_is_cluster <- function(values, cluster) {
  if (is.null(cluster) || length(cluster$id) != length(values)) {
    return(FALSE)
  }

  n_levels <- vctrs::vec_unique_count(values)
  n_levels == cluster$n_clusters &&
    vctrs::vec_unique_count(data.frame(values, cluster$id)) == n_levels
}

# The bullets that name the levels, one per term, and the environment their
# interpolations read from. At most five levels are named per term and the rest
# are counted, so a model with many such clusters still gives a short message.
single_exposure_bullets <- function(found, is_cluster) {
  env <- new.env(parent = baseenv())
  env$cli_vec <- cli::cli_vec
  bullets <- character()

  for (i in seq_along(found)) {
    entry <- found[[i]]
    n <- length(entry$levels)
    shown <- utils::head(entry$levels, 5L)
    rest <- n - length(shown)

    assign(paste0("term_", i), entry$term, envir = env)
    assign(paste0("n_", i), n, envir = env)
    assign(paste0("shown_", i), shown, envir = env)
    assign(paste0("rest_", i), rest, envir = env)

    what <- if (entry$binary) {
      "Every unit has the same exposure"
    } else {
      "At least one exposure level does not occur"
    }
    unit <- if (is_cluster[[i]]) "cluster" else "level"
    named <- if (rest > 0) {
      paste0(
        "{.val {cli_vec(shown_",
        i,
        ", list('vec-last' = ', '))}}, and {rest_",
        i,
        "} more"
      )
    } else {
      paste0("{.val {shown_", i, "}}")
    }

    bullets <- c(
      bullets,
      x = paste0(
        what,
        " in {n_",
        i,
        "} ",
        unit,
        "{?s} of {.code {term_",
        i,
        "}}: ",
        named,
        "."
      )
    )
  }

  list(bullets = bullets, env = env)
}

# The condition both messages name, in the words of a binary exposure when every
# term found is binary.
single_exposure_condition <- function(found) {
  if (all(vapply(found, function(entry) entry$binary, logical(1)))) {
    "every unit has the same exposure"
  } else {
    "an exposure level does not occur"
  }
}

# Whether an estimand gives the units at such a level weights near 0. The
# tilting functions of ATM and ATO weights go to 0 with the smallest propensity
# score, so those units drop out and the weights describe only the levels at
# which every exposure occurs. The entropy tilt goes to 0 only when every score
# but one does, which is the binary case alone. Under the other estimands some
# of those units keep weights of about 1 or more, and they are what biases the
# estimate.
single_exposure_shrinks <- function(estimand, binary) {
  estimand %in% c("atm", "ato") || (identical(estimand, "entropy") && binary)
}

single_exposure_binary <- function(found) {
  all(vapply(found, function(entry) entry$binary, logical(1)))
}

# What the estimand does to the weights of the units at such a level, or `NULL`
# when the estimand is not known. `unit` is "cluster" or "level", and `estimate`
# names the estimate the weights would go into.
single_exposure_consequence <- function(estimand, found, unit, estimate) {
  if (is.null(estimand)) {
    return(NULL)
  }

  binary <- single_exposure_binary(found)
  if (single_exposure_shrinks(estimand, binary)) {
    every <- if (binary) {
      "both exposures occur"
    } else {
      "every exposure level occurs"
    }
    return(paste0(
      "The ",
      unit,
      "'s units get weights near 0, so these weights describe only the ",
      unit,
      "s at which ",
      every,
      "."
    ))
  }

  paste0(
    "Some of the ",
    unit,
    "'s units may keep weights of about 1 or more, and they can bias ",
    estimate,
    "."
  )
}

# The reason a model with such a level has no answer, which holds under every
# estimand.
single_exposure_reason <- function(unit, binary) {
  place <- if (unit == "cluster") "in such a cluster" else "at such a level"
  paste0(
    "No unit ",
    place,
    " has ",
    if (binary) "the missing exposure" else "any missing exposure level",
    ", so the model has no finite maximum likelihood estimate, even when the ",
    "fit converges without a warning. The fitted probability of ",
    if (binary) "the missing exposure" else "each missing exposure level",
    " is nearly 0 ",
    place,
    "."
  )
}

# The `.cluster` record for a refusal made before a route has rebuilt its
# designs, read from `.data` when the caller supplied one and from the model's
# own frame otherwise. It decides only what the refusal calls the levels, so a
# request that cannot be resolved here gives `NULL`, and the route resolves it
# again later with its own refusals.
single_exposure_early_cluster <- function(.cluster, model, data = NULL) {
  if (ipw_cluster_absent(.cluster)) {
    return(NULL)
  }

  frame <- if (is.null(data)) {
    tryCatch(stats::model.frame(model), error = function(e) NULL)
  } else {
    data
  }
  if (is.null(frame)) {
    return(NULL)
  }

  tryCatch(
    ipw_resolve_cluster(
      .cluster,
      frame,
      model,
      from_data = !is.null(data),
      model_name = "the propensity score model"
    ),
    error = function(e) NULL
  )
}

# Refuse a propensity score model with a level of a factor at which an exposure
# level does not occur. `cluster` is the resolved `.cluster` record, or `NULL`,
# and decides only whether the levels are called clusters: the refusal stands
# whether or not the standard errors are clustered, since the model itself has
# no finite estimate. `estimand` is the resolved estimand where the route knows
# it, and adds the bias the estimand leads to where it leads to one. `data` is
# the frame the analysis reads, used only when the fit cannot rebuild its own
# model frame. `model_name` names the model: the argument it arrived in, or on
# the joint route the name its treatment was given, since `wt_mod` there is the
# container rather than a model a reader could refit.
check_ipw_single_exposure_levels <- function(
  model,
  cluster = NULL,
  estimand = NULL,
  data = NULL,
  model_name = "wt_mod",
  call = rlang::caller_env()
) {
  found <- single_exposure_levels(model, data)
  if (length(found) == 0) {
    return(invisible(TRUE))
  }

  is_cluster <- vapply(
    found,
    function(entry) single_exposure_term_is_cluster(entry$values, cluster),
    logical(1)
  )
  named <- single_exposure_bullets(found, is_cluster)
  named$env$model_name <- model_name
  condition <- single_exposure_condition(found)

  if (all(is_cluster)) {
    unit <- "cluster"
    header <- paste0(
      "{.arg {model_name}} must not have a cluster in which ",
      condition,
      "."
    )
    remedy <- paste(
      "Fit the model to the other clusters and report the estimate as",
      "describing them, merge each such cluster with another in the model, or",
      "use a model without a fixed effect per cluster, such as one with the",
      "cluster means of the covariates (a Mundlak model)."
    )
  } else {
    unit <- "level"
    header <- paste0(
      "{.arg {model_name}} must not have a factor level at which ",
      condition,
      "."
    )
    remedy <- single_exposure_level_remedy()
  }

  # Only the bias is worth adding here: under an estimand that gives those
  # units weights near 0, the reason above is the whole of the refusal.
  bias <- NULL
  if (
    !is.null(estimand) &&
      !single_exposure_shrinks(estimand, single_exposure_binary(found))
  ) {
    bias <- single_exposure_consequence(estimand, found, unit, "the estimate")
  }

  abort(
    c(
      header,
      named$bullets,
      i = single_exposure_reason(unit, single_exposure_binary(found)),
      if (!is.null(bias)) c(i = bias),
      i = remedy
    ),
    error_class = "propensity_ipw_single_exposure_cluster_error",
    call = call,
    .envir = named$env
  )
}

single_exposure_level_remedy <- function() {
  paste(
    "Fit the model to the units at the other levels and report the estimate as",
    "describing them, or merge each such level with another. For a fixed",
    "effect per cluster, a model with the cluster means of the covariates (a",
    "Mundlak model) is another choice."
  )
}

# Warn that a fitted propensity score model has a level of a factor at which an
# exposure level does not occur. The weight functions have no clusters to
# compare the term with, so the levels are named as levels of the term. The
# weights are still returned: the scores are what the model fitted, and the
# warning says what the estimand does with them. `estimand` is the one the
# weight function computes.
warn_wt_single_exposure_levels <- function(
  model,
  estimand,
  call = rlang::caller_env()
) {
  # A within-cluster model compares units only within their clusters, and a
  # level at which one exposure occurs among the units it compares leaves it
  # without a finite fit, so a fitted one has none to warn about.
  if (inherits(model, "within_logit")) {
    return(invisible(FALSE))
  }

  found <- single_exposure_levels(model)
  if (length(found) == 0) {
    return(invisible(FALSE))
  }

  named <- single_exposure_bullets(found, rep(FALSE, length(found)))
  condition <- single_exposure_condition(found)

  warn(
    c(
      paste0(
        "{.arg .propensity} has a factor level at which ",
        condition,
        "."
      ),
      named$bullets,
      i = single_exposure_reason("level", single_exposure_binary(found)),
      i = single_exposure_consequence(
        estimand,
        found,
        "level",
        "an estimate from these weights"
      ),
      i = paste(
        "{.fun ipw} refuses such a model.",
        single_exposure_level_remedy()
      )
    ),
    warning_class = "propensity_wt_single_exposure_cluster_warning",
    call = call,
    .envir = named$env
  )

  invisible(TRUE)
}
