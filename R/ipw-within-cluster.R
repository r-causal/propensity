#' @description
#' The `within_logit` method estimates the effect of a binary exposure from a
#' [within_logit()] propensity score model and an outcome model weighted by
#' its weights. The model compares each unit only with the other units of its
#' cluster, so weights from it remove confounding by anything constant within
#' a cluster, measured or not. Standard errors are computed by M-estimation,
#' with the conditional likelihood's score stacked beside the outcome model's,
#' and the clusters of the model are the independent units. A `.cluster`
#' coarser than those clusters is accepted, and one that splits a cluster is
#' refused with an error of class `propensity_ipw_re_cluster_error`. Without
#' `.cluster`, the standard errors are clustered on the clusters of the model,
#' with a message of class `propensity_ipw_re_cluster_message`.
#'
#' A cluster in which every unit, or no unit, is treated has no within-cluster
#' propensity score, and its units have missing weights. `ipw()` leaves them
#' out, with a message of class `propensity_ipw_within_dropped_message`, and
#' the estimate is for the clusters that have treated and untreated units: the
#' result is the one from the data without the other clusters. The result
#' records the clusters it used as `within_cluster` and prints them. A `.data`
#' is read without the rows of those clusters, and a `.cluster` vector with one
#' value per row of `.data` is read over the rows that remain.
#'
#' Stabilized weights from [wt_ate()] on a within-cluster fit use the share
#' treated among the units with a propensity score, as `ipw()` does.
#'
#' `se_method = "linearization"` is refused with an error of class
#' `propensity_ipw_se_method_unavailable_error`, which also inherits from
#' `propensity_method_error`: its influence functions are written for a
#' propensity score with one row per unit. `se_method = "robust"` gives the
#' outcome model's own sandwich, clustered as the stacked system is.
#'
#' @name ipw-methods
#' @exportS3Method causalgenerics::ipw within_logit
ipw.within_logit <- function(
  wt_mod,
  outcome_mod,
  ...,
  .data = NULL,
  .by = NULL,
  .cluster = NULL,
  estimand = NULL,
  ps_link = NULL,
  conf_level = 0.95,
  se_method = c("mestimation", "linearization", "robust"),
  effects = c("marginal", "conditional")
) {
  rlang::check_dots_empty()
  .by <- rlang::enquo(.by)
  .cluster <- rlang::enquo(.cluster)
  se_method <- rlang::arg_match(se_method)
  effects <- rlang::arg_match(effects)
  assert_class(outcome_mod, c("glm", "lm"))
  check_ipw_ps_response(wt_mod)
  check_ipw_by_method(.by, se_method)

  if (identical(se_method, "linearization")) {
    abort(
      c(
        "{.code se_method = \"linearization\"} is not available for a \\
        within-cluster propensity score model.",
        i = "Use {.code se_method = \"mestimation\"}."
      ),
      error_class = c(
        "propensity_ipw_se_method_unavailable_error",
        "propensity_method_error"
      )
    )
  }
  check_ipw_ps_link_absent(ps_link, "within-cluster")

  # The units of a cluster with one exposure level have no propensity score
  # and no weight, so the outcome model weighted by those weights has left them
  # out, and the analysis is read over the units of the other clusters. The
  # fit is restricted to those units, and so is `.data`.
  inform_within_dropped(
    wt_mod,
    "They are left out. The estimate is for the clusters that have treated \\
    and untreated units.",
    message_class = "propensity_ipw_within_dropped_message"
  )
  inform_within_large(wt_mod)
  used <- within_logit_informative(wt_mod)
  within_data <- ipw_within_data(wt_mod, .data)
  data_used <- within_data$data
  .cluster <- ipw_within_cluster_arg(.cluster, .data, within_data$keep)

  wts <- extract_weights(outcome_mod)
  check_ipw_weights(wts)
  check_ipw_binary_focal(wts, used, .data = data_used, estimand = estimand)
  check_ipw_stabilizer_coverage(wts, outcome_mod)

  cluster_re <- list(
    group_name = wt_mod$cluster_name,
    source = "the cluster of the within-cluster model"
  )
  record <- list(
    group = wt_mod$cluster_name,
    n_clusters = wt_mod$n_clusters,
    n_clusters_used = wt_mod$n_clusters_used,
    n_units_dropped = sum(!wt_mod$informative)
  )

  if (identical(se_method, "robust")) {
    return(ipw_within_robust(
      wt_mod,
      used,
      outcome_mod,
      wts,
      .data = data_used,
      .cluster = .cluster,
      estimand = estimand,
      conf_level = conf_level,
      effects = effects,
      cluster_re = cluster_re,
      record = record
    ))
  }

  spec <- ipw_spec_binary(
    used,
    outcome_mod,
    .data = data_used,
    estimand = estimand,
    .by = .by,
    .cluster = .cluster,
    ps_gam = list(
      kind = "within",
      design = if (is.null(data_used)) used$x,
      cluster_re = cluster_re
    )
  )
  fit <- ipw_mestimation(spec, conf_level = conf_level)
  # A model with no covariate has no coefficient, so there is no covariance
  # of its coefficients to keep beside it.
  components <- if (length(stats::coef(wt_mod)) == 0L) {
    list(
      wt_mod = wt_mod,
      outcome_mod = new_ipw_model(outcome_mod, fit$outcome_vcov)
    )
  } else {
    ipw_component_models(wt_mod, outcome_mod, fit)
  }
  result <- new_ipw(
    estimand = spec$estimand,
    wt_mod = components$wt_mod,
    outcome_mod = components$outcome_mod,
    estimates = fit$estimates,
    se_method = "mestimation",
    fit = fit$fit,
    effects = effects
  )
  result$within_cluster <- record

  ipw_record_clusters(result, spec$cluster)
}

# The robust diagnostic for a within-cluster propensity score model: the
# outcome model's own sandwich, with the weights read as known, summed over
# the clusters the stacked system sums over. The scores are the fit's over
# the units of the clusters with both exposure levels, and the weights that
# fit the outcome model have to be the ones they imply.
ipw_within_robust <- function(
  wt_mod,
  used,
  outcome_mod,
  wts,
  .data,
  .cluster,
  estimand,
  conf_level,
  effects,
  cluster_re,
  record,
  call = rlang::caller_env()
) {
  exposure_name <- fmla_extract_left_chr(used)
  check_ipw_offset(outcome_mod, call = call)
  check_ipw_outcome_response(outcome_mod, call = call)
  check_ipw_outcome_family(outcome_mod, call = call)

  extracted <- ipw_extract_ps_design(
    used,
    outcome_mod,
    .data = .data,
    exposure_name = exposure_name,
    exposure_type = "binary",
    check_exposure_levels = TRUE,
    ps_X = if (is.null(.data)) used$x,
    outcome_rows = "ignore",
    call = call
  )
  exposure <- extracted$exposure
  outcome <- ipw_outcome_numeric(extracted$outcome)
  check_ipw_exposure_coding(
    outcome_mod,
    exposure,
    exposure_name,
    "robust",
    data_supplied = !is.null(.data),
    call = call
  )
  if (!identical(length(exposure), length(outcome))) {
    abort_ipw_fewer_outcome_rows(
      length(exposure),
      length(outcome),
      se_method = "robust",
      call = call
    )
  }

  z <- ipw_recode_binary_exposure(exposure)
  rows <- ipw_within_rows(used, extracted$mm_data, from_data = !is.null(.data))
  ps <- within_logit_probabilities(
    within_cluster_centered(extracted$ps_X, rows$group),
    stats::coef(used),
    z,
    rows$group,
    rows$offset
  )

  cluster <- ipw_resolve_cluster(
    .cluster,
    extracted$mm_data,
    outcome_mod,
    from_data = !is.null(.data),
    data_rows = extracted$data_rows,
    call = call
  )
  cluster <- ipw_re_cluster(
    cluster,
    cluster_re,
    group = rows$group,
    n = length(z),
    call = call
  )

  estimand <- check_estimand(wts, estimand, call = call)
  # An estimand no method takes for a binary exposure is refused as that, so
  # that the advice below never names a method that refuses it too.
  check_ipw_exposure_estimand("binary", estimand, call = call)
  if (!estimand %in% c("ate", "att", "ato", "atm")) {
    abort(
      c(
        "{.fun ipw} does not support {.val robust} standard errors for the \\
        {.val {estimand}} estimand.",
        i = "Use {.code se_method = \"mestimation\"} for the {.val {estimand}} \\
        estimand."
      ),
      error_class = "propensity_method_error",
      call = call
    )
  }

  stab_score <- stabilization_score(wts)
  recomputed <- ipw_weight_fn("binary", estimand)(
    ps,
    z,
    list(
      stab_prob = if (is_stabilized(wts) && is.null(stab_score)) {
        ipw_default_stab_seed(z)
      },
      score = stab_score
    )
  )
  ipw_compare_weights(recomputed, wts, "binary", estimand, call = call)
  ipw_run_rows_check(extracted$rows_check, call = call)

  model_data <- if (!is.null(.data)) extracted$mm_data
  marginal_means <- estimate_marginal_means(
    outcome_mod = outcome_mod,
    wts = wts,
    exposure = exposure,
    exposure_name = exposure_name,
    .data = model_data
  )
  lin_vars <- linearize_variables_for_wts(z, outcome, wts, marginal_means)
  n <- length(outcome)
  estimates <- calculate_estimates(
    lin_vars = lin_vars,
    marginal_means = marginal_means,
    n = n,
    linear_regression = is_linear_regression(outcome_mod),
    conf_level = conf_level,
    exposure_levels = marginal_means$levels,
    se_method = "robust",
    cluster = ipw_cluster_influence(
      cluster,
      n,
      length(stats::coef(outcome_mod))
    )
  )
  warn_ipw_degenerate_se(estimates)

  result <- new_ipw(
    estimand = estimand,
    wt_mod = wt_mod,
    outcome_mod = outcome_mod,
    estimates = estimates,
    se_method = "robust",
    fit = NULL,
    effects = effects
  )
  result$within_cluster <- record

  ipw_mark_diagnostic_se(ipw_record_clusters(result, cluster))
}

# A within-cluster fit restricted to the units of the clusters with both
# exposure levels, the ones that have a propensity score. Its frame, design,
# exposure, offset, clusters, and probabilities hold those units alone, and it
# records no rows dropped, since the rows it holds are the ones the analysis
# reads.
within_logit_informative <- function(fit) {
  keep <- fit$informative
  if (all(keep)) {
    return(fit)
  }

  frame <- fit$model[keep, , drop = FALSE]
  attr(frame, "terms") <- fit$terms
  attr(frame, "na.action") <- NULL
  X <- fit$x[keep, , drop = FALSE]
  attr(X, "assign") <- attr(fit$x, "assign")
  attr(X, "contrasts") <- attr(fit$x, "contrasts")

  fit$model <- frame
  fit$x <- X
  fit$y <- fit$y[keep]
  if (!is.null(fit$offset)) {
    fit$offset <- fit$offset[keep]
  }
  fit$cluster <- fit$cluster[keep]
  fit$fitted.values <- fit$fitted.values[keep]
  fit$informative <- rep(TRUE, sum(keep))
  fit$na.action <- NULL
  fit
}

# `.data` without the rows of the clusters that have one exposure level, read
# from the cluster of the fit evaluated in `.data`, as `data`, and the rows of
# `.data` it keeps, as `keep`. A `.data` that cannot be read that way is
# returned as it is, with no `keep`, for the checks of the rows it holds to
# report on.
#
# The restricted frame records the number of rows of `.data` as given, so
# that a report of a `.data` with the wrong number of rows counts the rows the
# caller supplied rather than the rows left here.
ipw_within_data <- function(fit, .data) {
  unrestricted <- list(data = .data, keep = NULL)
  if (is.null(.data) || !is.data.frame(.data)) {
    return(unrestricted)
  }
  dropped <- unique(fit$cluster[!fit$informative])
  if (
    length(dropped) == 0L || !all(all.vars(fit$cluster_expr) %in% names(.data))
  ) {
    return(unrestricted)
  }

  values <- rlang::eval_tidy(
    fit$cluster_expr,
    data = .data,
    env = environment(fit$formula)
  )
  if (length(values) != nrow(.data)) {
    return(unrestricted)
  }
  keep <- !as.character(values) %in% as.character(dropped)
  data <- .data[keep, , drop = FALSE]
  attr(data, "propensity_rows_given") <- nrow(.data)
  list(data = data, keep = keep)
}

# A `.cluster` given as a vector with one value per row of `.data`, read over
# the rows `ipw_within_data()` keeps. A column name is read from the rows that
# remain and is left alone, and so is anything that does not evaluate to one
# value per row of `.data`, for the cluster checks to report on. An expression
# of the columns gives the same values either way.
ipw_within_cluster_arg <- function(.cluster, .data, keep) {
  if (is.null(keep) || ipw_cluster_absent(.cluster)) {
    return(.cluster)
  }
  expr <- rlang::quo_get_expr(.cluster)
  if (rlang::is_symbol(expr) && rlang::as_string(expr) %in% names(.data)) {
    return(.cluster)
  }

  values <- tryCatch(
    rlang::eval_tidy(.cluster, data = .data),
    error = function(e) NULL
  )
  if (
    !is.atomic(values) ||
      !is.null(dim(values)) ||
      length(values) != length(keep)
  ) {
    return(.cluster)
  }
  rlang::new_quosure(values[keep], rlang::quo_get_env(.cluster))
}

# The cluster and the offset of each analyzed unit: the fit's own, or read
# from the rows of `.data` the analysis holds.
ipw_within_rows <- function(fit, data, from_data) {
  if (!from_data) {
    n <- length(fit$y)
    return(list(
      group = match(fit$cluster, unique(fit$cluster)),
      offset = if (is.null(fit$offset)) rep(0, n) else fit$offset
    ))
  }

  values <- rlang::eval_tidy(
    fit$cluster_expr,
    data = data,
    env = environment(fit$formula)
  )
  frame <- stats::model.frame(stats::delete.response(fit$terms), data)
  offset <- stats::model.offset(frame)
  list(
    group = match(values, unique(values)),
    offset = if (is.null(offset)) rep(0, nrow(data)) else as.vector(offset)
  )
}

# The functions the stacked system reads a within-cluster propensity score
# model through, over the analyzed units: `rows(th)`, each unit's term of the
# conditional likelihood's score, `x_ij (z_ij - pi_ij)`, whose sum over a
# cluster is the cluster's score; and `fitted(th)`, the probabilities
# `pi_ij`. The two are read at the same parameters, so the probabilities of
# the last parameters are kept. The model has no parameters besides its
# coefficients.
ipw_within_binary_fns <- function(X, z, group, offset) {
  # The residuals sum to zero in each cluster. Subtract the cluster means
  # before computing the score so its numerical derivatives stay accurate.
  X <- within_cluster_centered(X, group)
  last <- new.env(parent = emptyenv())
  last$th <- NULL
  last$pi <- NULL
  pi_at <- function(th) {
    if (!identical(th, last$th)) {
      last$pi <- within_logit_probabilities(X, th, z, group, offset)
      last$th <- th
    }
    last$pi
  }

  list(
    n_par = ncol(X),
    group = group,
    n_j = tabulate(group),
    helpers = integer(0),
    steps = NULL,
    rows = function(th) t(X * (z - pi_at(th))),
    fitted = pi_at
  )
}

# Says that fitting a within-cluster model, or computing its standard errors,
# may be slow, when the conditional probabilities of its clusters take many
# steps.
inform_within_large <- function(fit) {
  if (fit$operations <= within_logit_large_operations() || be_quiet()) {
    return(invisible(FALSE))
  }

  largest <- fit$largest_cluster
  inform(
    "The largest cluster has {largest} units, so fitting the within-cluster \\
    model and computing standard errors may take several minutes.",
    message_class = "propensity_within_logit_large_cluster_message"
  )
  invisible(TRUE)
}

# ---- the dose arm -------------------------------------------------------------

# The within-cluster model of a dose is a least-squares fit with a fixed
# effect per cluster, `lm(a ~ x + factor(g))`, or the same model written as a
# gaussian `glm()` or as a `gam()` with an `"re"` smooth of the cluster fit
# with `fx = TRUE`. It has no function of its own: the weight functions read
# it as they read any dose model, and `ipw()` profiles the fixed effects out
# of the stacked system when `.cluster` keeps each of their levels in one
# cluster.

# The model frame of a dose model: the one it keeps, or for a fit made with
# `model = FALSE` the one rebuilt from its data, and `NULL` where neither is
# available.
within_dose_frame <- function(model) {
  frame <- model$model
  if (is.data.frame(frame)) {
    return(frame)
  }
  frame <- tryCatch(stats::model.frame(model), error = function(e) NULL)
  if (is.data.frame(frame)) frame
}

# The terms of a dose model that are a fixed effect per level of a factor,
# each as its label, the expression its levels are read from, the positions
# of its columns among the coefficients, and the level of each analyzed unit.
# Such a term is a main effect of a factor in a least-squares fit, among the
# parametric terms of a `gam()` too, or an `"re"` smooth of a factor fit with
# `fx = TRUE`, whose columns, with the intercept, span the indicators of its
# levels. The fitted value of a unit is then its level's mean dose plus its
# covariates' departures from their level means times the other coefficients,
# and a unit alone in its level is fit exactly. A term of a `gam()` whose
# columns carry a penalty is not such a term, since the penalty draws its
# coefficients toward zero (see `within_dose_penalized()`). An empty list for a
# model with no such term, and for one that is not a least-squares fit.
within_dose_terms <- function(model, alone = FALSE) {
  if (!within_dose_least_squares(model)) {
    return(list())
  }
  frame <- within_dose_frame(model)
  if (is.null(frame)) {
    return(list())
  }

  # The candidates are read from the frame and the model's own record of its
  # terms, so that a model with none, the usual case, has no design built for
  # it here. `alone` keeps only those with a level of one unit.
  gam <- inherits(model, "gam")
  terms <- if (gam) model$pterms else stats::terms(model)
  intercept <- identical(attr(terms, "intercept"), 1L)
  labels <- attr(terms, "term.labels")
  candidates <- lapply(seq_along(labels), function(term) {
    values <- frame[[labels[[term]]]]
    if (is.factor(values) || is.character(values)) {
      list(label = labels[[term]], var = labels[[term]], term = term)
    }
  })
  if (gam) {
    smooths <- lapply(model$smooth, function(smooth) {
      fixed_factor <- inherits(smooth, "random.effect") &&
        isTRUE(smooth$fixed) &&
        length(smooth$term) == 1L &&
        identical(smooth$by, "NA") &&
        is.factor(frame[[smooth$term]])
      if (fixed_factor) {
        list(
          label = smooth$term,
          var = smooth$term,
          cols = smooth$first.para:smooth$last.para
        )
      }
    })
    candidates <- c(candidates, smooths)
  }
  candidates <- Filter(Negate(is.null), candidates)
  if (alone) {
    candidates <- Filter(
      function(term) any(table(as.character(frame[[term$var]])) == 1L),
      candidates
    )
  }
  if (length(candidates) == 0L) {
    return(list())
  }

  X <- tryCatch(stats::model.matrix(model), error = function(e) NULL)
  if (!is.matrix(X) || nrow(X) != nrow(frame)) {
    return(list())
  }
  assign <- if (gam) model$assign else attr(X, "assign")
  penalized <- within_dose_penalized(model)

  terms <- list()
  for (term in candidates) {
    if (!is.null(term$term)) {
      if (is.null(assign)) {
        next
      }
      term$cols <- which(assign == term$term)
      term$term <- NULL
    }
    if (any(term$cols %in% penalized)) {
      next
    }
    level <- as.character(frame[[term$var]])
    basis <- X[, term$cols, drop = FALSE]
    if (intercept) {
      basis <- cbind(1, basis)
    }
    if (anyNA(level) || qr(basis)$rank != length(unique(level))) {
      next
    }
    term$level <- level
    terms[[length(terms) + 1L]] <- term
  }
  terms
}

# The positions among the coefficients of a `gam()` of the columns that a
# penalty given to its parametric terms reaches: those of `paraPen`, and those
# of a fixed penalty `H`, which spans every coefficient. An `H` that cannot be
# evaluated again is taken to reach every column. Empty for any other model.
within_dose_penalized <- function(model) {
  if (!inherits(model, "gam")) {
    return(integer())
  }
  cols <- integer()
  para <- model$paraPen
  for (k in seq_along(para$S)) {
    reached <- which(rowSums(abs(para$S[[k]])) > 0)
    cols <- c(cols, para$off[[k]] + reached - 1L)
  }
  if (!is.null(model$call$H)) {
    n <- length(model$coefficients)
    H <- tryCatch(
      eval(model$call$H, environment(stats::formula(model))),
      error = function(e) NULL
    )
    reached <- if (is.matrix(H) && identical(dim(H), c(n, n))) {
      which(rowSums(abs(H)) > 0)
    } else {
      seq_len(n)
    }
    cols <- c(cols, reached)
  }
  sort(unique(as.integer(cols)))
}

# Whether a dose model is a least-squares fit: `lm()`, and a gaussian `glm()`
# or `gam()` with the identity link. A robust fit and a fit of several
# responses are not.
within_dose_least_squares <- function(model) {
  if (inherits(model, c("rlm", "mlm"))) {
    return(FALSE)
  }
  if (inherits(model, "glm")) {
    family <- model$family
    return(
      identical(family$family, "gaussian") && identical(family$link, "identity")
    )
  }
  inherits(model, "lm")
}

# The analyzed units of a dose model that are alone in their level of a term
# of `within_dose_terms()`, as `alone`, with the labels of the terms that leave
# a unit alone, the levels each leaves a unit alone in, and the terms. A unit
# is read as alone only where the model fits it exactly, its residual zero to
# rounding (see `within_dose_exact()`); one whose residual is not, as a
# penalty that is not recognized leaves it, keeps its weight.
within_dose_singletons <- function(model) {
  terms <- within_dose_terms(model, alone = TRUE)
  alone <- logical(if (length(terms)) length(terms[[1]]$level) else 0L)
  levels <- list()
  exact <- if (length(terms)) within_dose_exact(model)
  for (term in terms) {
    counts <- table(term$level)
    single <- names(counts)[counts == 1L]
    single <- single[exact[match(single, term$level)]]
    if (length(single)) {
      alone <- alone | term$level %in% single
      levels[[term$label]] <- single
    }
  }
  list(alone = alone, labels = names(levels), levels = levels, terms = terms)
}

# Whether the residual of each analyzed unit of a least-squares dose model is
# zero to rounding: no more than `tol` times the largest dose or fitted value,
# which bounds the rounding of a fitted value whatever the units or the origin
# of the dose.
within_dose_exact <- function(model, tol = 1e-7) {
  fitted <- as.vector(model$fitted.values)
  residuals <- as.vector(model$residuals)
  if (length(residuals) != length(fitted)) {
    return(rep(FALSE, length(fitted)))
  }
  scale <- max(abs(c(fitted, fitted + residuals)))
  abs(residuals) <= tol * scale
}

# The rows of the data a dose model was given whose units are alone in their
# level of a fixed effect, as `alone`, padded the way the model pads what it
# predicts, with the labels of the terms that leave them alone.
within_dose_alone_rows <- function(model) {
  singles <- within_dose_singletons(model)
  alone <- singles$alone
  if (any(alone)) {
    alone <- stats::naresid(model$na.action, alone)
    alone <- !is.na(alone) & alone
  }
  list(alone = alone, labels = singles$labels)
}

# The conditional means `mu` of a dose `model`, one per unit, with those of the
# units alone in their level of a fixed effect made missing. A unit alone in
# its level, such as a cluster of one unit in `lm(a ~ x + factor(g))`, is fit
# exactly, so its residual is zero whatever its dose and the conditional
# density says nothing about it. It has no score, and with none it is left out
# of the moments and the range of the exposure, as a unit the model dropped is.
# `what` is what the means are read for.
drop_within_dose_alone <- function(
  model,
  mu,
  .exposure,
  what = c("weights", "tilt", "trim")
) {
  what <- rlang::arg_match(what)
  singles <- within_dose_alone_rows(model)
  alone <- singles$alone
  if (
    any(alone) &&
      length(alone) == length(mu) &&
      length(alone) == length(.exposure)
  ) {
    mu[alone] <- NA
    inform_within_dose_alone(sum(alone), singles$labels, what = what)
  }
  mu
}

# Says how many units of a dose model the weight functions give no weight,
# `ps_tilt()` no tilt, or `ps_trim()` and `ps_refit()` no value, because each is
# alone in its level of a fixed effect.
inform_within_dose_alone <- function(
  n,
  labels,
  what = c("weights", "tilt", "trim")
) {
  what <- rlang::arg_match(what)
  if (be_quiet()) {
    return(invisible(FALSE))
  }
  consequence <- switch(
    what,
    weights = "{cli::qty(n)}{?Its weight is/Their weights are} missing, so an \\
    outcome model weighted by them leaves {?it/them} out.",
    tilt = "{cli::qty(n)}{?Its tilt is/Their tilts are} missing, as {?its \\
    weight/their weights} would be.",
    trim = "{cli::qty(n)}{?Its value is/Their values are} missing, as {?its \\
    weight/their weights} would be, and {?it is/they are} neither kept nor \\
    trimmed."
  )
  inform(
    c(
      "{n} unit{?s} {?is/are} fit exactly by the dose model, because \\
      {?it is/they are} alone in {?its/their} level of {.code {labels}}.",
      i = consequence
    ),
    message_class = "propensity_wt_within_dropped_message"
  )
  invisible(TRUE)
}

# The dose model of a continuous exposure, with the units alone in their level
# of a fixed effect that the outcome model left out removed from it, and the
# `.data` and `.cluster` that go with it. Weights built from the model give
# such a unit none, so the outcome model weighted by them has left it out, or
# was fit to the data without it, and the analysis is read over the other
# units: the fit is restricted to them, and so are `.data` and a `.cluster`
# vector with one value per row of `.data`; a `.data` that holds none of
# those units is left as it is. A unit alone in its level that has a weight,
# as weights built from the fitted values give it, is kept, and the fit is
# read as it is. The columns of the levels left out are left out of the stack
# where it is built, by `ipw_within_dose_block()` where a fixed effect is
# profiled and by `ipw_within_dose_reduced()` where none is. `levels` records
# the levels left out of each term, by its label, and `outcome_rows` the
# number of rows the outcome model was given where the checks of the rows
# have to compare the units of the two fits (see
# `ipw_within_dose_unweighted()`).
ipw_within_dose_units <- function(wt_mod, outcome_mod, .data, .cluster) {
  singles <- ipw_within_dose_left_out(wt_mod, outcome_mod, .data)
  if (!any(singles$alone)) {
    return(list(
      fit = wt_mod,
      data = .data,
      cluster = .cluster,
      n_dropped = 0L,
      labels = character(),
      levels = list(),
      outcome_rows = NULL
    ))
  }

  keep <- ipw_within_dose_data_rows(wt_mod, .data, singles)
  data <- .data
  if (!is.null(keep)) {
    data <- .data[keep, , drop = FALSE]
    attr(data, "propensity_rows_given") <- nrow(.data)
  }
  list(
    fit = within_dose_restricted(wt_mod, !singles$alone),
    data = data,
    cluster = ipw_within_cluster_arg(.cluster, .data, keep),
    n_dropped = sum(singles$alone),
    labels = singles$labels,
    levels = singles$levels,
    outcome_rows = singles$outcome_rows
  )
}

# The analyzed units of a dose model that are alone in their level of a fixed
# effect and that the outcome model left out, as `within_dose_singletons()`
# reports units alone, with the labels of the terms that leave them alone and
# their levels. `outcome_rows` is the number of rows the outcome model was
# given where the checks of the rows have to compare the units of the two
# fits (see `ipw_within_dose_unweighted()`), and `NULL` otherwise.
ipw_within_dose_left_out <- function(wt_mod, outcome_mod, .data = NULL) {
  singles <- within_dose_singletons(wt_mod)
  if (!any(singles$alone)) {
    return(singles)
  }
  unweighted <- ipw_within_dose_unweighted(
    wt_mod,
    outcome_mod,
    singles$alone,
    .data
  )
  alone <- singles$alone & unweighted
  levels <- list()
  for (term in singles$terms) {
    label <- term$label
    left <- unique(term$level[alone & term$level %in% singles$levels[[label]]])
    if (length(left)) {
      levels[[label]] <- left
    }
  }
  list(
    alone = alone,
    labels = names(levels),
    levels = levels,
    outcome_rows = attr(unweighted, "outcome_rows")
  )
}

# Whether the outcome model left out each analyzed unit of a dose model, for a
# weight that is missing or by not being given its row, read for the units
# `alone`, those alone in their level of a fixed effect.
#
# The analysis is defined where the outcome model analyzed the units of the
# dose model in order, with or without each unit alone. Three counts of the
# rows the outcome model was given pair the two fits row by row. The rows the
# dose model was given are paired with those given to the outcome model in
# order, and a unit of the dose model is the row it was given among those it
# did not leave out. The rows the dose model analyzed, fewer than it was given
# where it left a row out itself, as one fit with `na.omit` to data with a
# missing covariate does, are paired with those given to the outcome model in
# order: the weights built from such a fit can only be attached to those
# rows. The rows the dose model analyzed less those of the units alone, as an
# outcome model fit to the data without the rows whose weight is missing or
# with them left out by its `subset` is given, hold none of the units alone,
# and those are read as left out.
#
# An outcome model can be given any other number of rows, as one given
# weights joined back onto a larger data frame is, since it leaves out every
# row without a weight. It is then paired on the rows it analyzed: where they
# are as many as the units of the dose model less those alone, and their
# doses are those units' doses in order, the units alone are read as left
# out. The same reading is taken on the first two counts where none of the
# rows they pair with the units alone was left out, as happens where an
# outcome model given data filtered on the level of a unit alone, beside a
# dose model that left out a row itself, was given as many rows as the
# second count by chance. The doses are compared before that reading, so
# that an outcome model that left out another unit for a missing outcome,
# beside weights that give the units alone a weight, is still read by the
# first two pairings or, given another count, as leaving out no unit, and the
# checks of the rows name the missing outcome. Wherever the units alone are
# read as left out, and wherever a pairing rests on a count other than the
# rows the dose model was given, the number of rows the outcome model was
# given is recorded as the attribute `outcome_rows`, for the checks of the
# rows to compare the units of the two fits.
#
# Paired either of the first two ways, the outcome model leaves out a row
# whose weight is missing and records it in its `na.action`, so such a unit
# is one whose row it left out. Where the weights are a variable, read from
# `.data` or from the data the outcome model was given, a row left out for
# another reason, such as a missing outcome, is told apart by its weight,
# which is not missing; otherwise every row left out is taken to have no
# weight. Where no pairing applies, no unit is taken to be left out, for the
# checks of the rows to report on.
ipw_within_dose_unweighted <- function(
  wt_mod,
  outcome_mod,
  alone,
  .data = NULL
) {
  n_dose <- NROW(wt_mod$fitted.values)
  dose_dropped <- as.integer(wt_mod$na.action)
  out_dropped <- as.integer(outcome_mod$na.action)
  n_given <- n_dose + length(dose_dropped)
  n_outcome <- NROW(outcome_mod$fitted.values) + length(out_dropped)
  left_out <- structure(alone, outcome_rows = n_outcome)
  if (n_outcome == n_dose - sum(alone)) {
    return(left_out)
  }
  analyzed <- function() {
    NROW(outcome_mod$fitted.values) == n_dose - sum(alone) &&
      ipw_within_dose_doses_agree(wt_mod, outcome_mod, alone)
  }
  if (n_outcome != n_given && n_outcome != n_dose) {
    if (analyzed()) {
      return(left_out)
    }
    return(rep(FALSE, n_dose))
  }
  dropped <- seq_len(n_outcome) %in% out_dropped
  unweighted <- dropped
  weights <- ipw_outcome_weights_given(outcome_mod, .data)
  if (length(weights) == n_outcome) {
    unweighted <- unweighted & is.na(weights)
  }
  if (n_outcome == n_given && length(dose_dropped)) {
    dropped <- dropped[-dose_dropped]
    unweighted <- unweighted[-dose_dropped]
  }
  if (!any(alone & dropped) && analyzed()) {
    return(left_out)
  }
  if (n_outcome == n_given) {
    return(unweighted)
  }
  structure(unweighted, outcome_rows = n_outcome)
}

# Whether the doses of the units of a dose model other than those `alone` are,
# in order, the doses of the rows an outcome model analyzed, read from the
# column of the dose model's response that both model frames hold and
# compared as `check_model_rows()` compares a dose. Where the doses cannot be
# read that way, as for an outcome model that reads the dose only through a
# transformation of it, nothing here tells the readings apart, and the
# checks that follow compare what they can.
ipw_within_dose_doses_agree <- function(wt_mod, outcome_mod, alone) {
  frames <- tryCatch(
    list(
      wt = within_dose_frame(wt_mod),
      outcome = stats::model.frame(outcome_mod)
    ),
    error = function(e) NULL
  )
  if (is.null(frames$wt) || !is.data.frame(frames$outcome)) {
    return(TRUE)
  }
  exposure <- names(frames$wt)[[1]]
  if (!exposure %in% names(frames$outcome)) {
    return(TRUE)
  }
  x <- rows_as_column(frames$wt[[exposure]])[!alone]
  y <- rows_as_column(frames$outcome[[exposure]])
  !any(rows_values_differ(x, y)) || rows_same_coding(x, y)
}

# The weights an outcome model was given, over the rows it was given, where
# its call names them as a variable: read from `.data` where it holds that
# variable, and otherwise from the data the call names, then from the
# environment of its formula. `NULL` where the weights are an expression of
# another kind, which is not evaluated again here, or cannot be read.
ipw_outcome_weights_given <- function(outcome_mod, .data = NULL) {
  expr <- outcome_mod$call$weights
  if (!is.symbol(expr)) {
    return(NULL)
  }
  env <- environment(stats::formula(outcome_mod))
  data <- .data
  if (!is.data.frame(data) || !rlang::as_string(expr) %in% names(data)) {
    data <- tryCatch(
      eval(outcome_mod$call$data, env),
      error = function(e) NULL
    )
  }
  if (!is.null(data) && !is.data.frame(data)) {
    data <- NULL
  }
  weights <- tryCatch(
    rlang::eval_tidy(expr, data = data, env = env),
    error = function(e) NULL
  )
  if (is.numeric(weights) && is.null(dim(weights))) weights
}

# The rows of `.data` whose units are not among those left out of a dose
# model, the units alone in the levels `singles$levels` of its fixed effects,
# read by evaluating each such term's variable in `.data`. `NULL` for a
# `.data` that cannot be read that way, which is left as it is for the checks
# of the rows it holds to report on.
ipw_within_dose_data_rows <- function(model, .data, singles) {
  if (is.null(.data) || !is.data.frame(.data)) {
    return(NULL)
  }
  env <- environment(stats::formula(model))
  keep <- rep(TRUE, nrow(.data))
  for (label in singles$labels) {
    values <- tryCatch(
      rlang::eval_tidy(rlang::parse_expr(label), data = .data, env = env),
      error = function(e) NULL
    )
    if (length(values) != nrow(.data)) {
      return(NULL)
    }
    keep <- keep & !as.character(values) %in% singles$levels[[label]]
  }
  keep
}

# A dose model restricted to the analyzed units `keep`. Its frame, fitted
# values, residuals, response, weights, and offset hold those units alone, and
# it records no rows dropped, since the rows it holds are the ones the
# analysis reads, but it records the number of units it was fit to, which the
# reports of the rows count (see `ipw_fit_rows()`). A design it carries is
# restricted too. A character column of the frame becomes a factor with the
# levels the fit recorded, so that the design rebuilt from the frame keeps a
# column, then all zero, for a level none of those units holds, and has the
# columns the coefficients do.
within_dose_restricted <- function(fit, keep) {
  n <- length(keep)
  full <- within_dose_frame(fit)
  frame <- full[keep, , drop = FALSE]
  for (name in intersect(names(fit$xlevels), names(frame))) {
    if (is.character(frame[[name]])) {
      frame[[name]] <- factor(frame[[name]], levels = fit$xlevels[[name]])
    }
  }
  attr(frame, "terms") <- attr(full, "terms")
  fit$model <- frame
  if (is.matrix(fit$x) && nrow(fit$x) == n) {
    X <- fit$x[keep, , drop = FALSE]
    attr(X, "assign") <- attr(fit$x, "assign")
    attr(X, "contrasts") <- attr(fit$x, "contrasts")
    fit$x <- X
  }
  fields <- c(
    "fitted.values",
    "residuals",
    "y",
    "weights",
    "prior.weights",
    "linear.predictors",
    "offset",
    "hat"
  )
  for (field in fields) {
    value <- fit[[field]]
    if (!is.null(value) && is.null(dim(value)) && length(value) == n) {
      fit[[field]] <- value[keep]
    }
  }
  fit$na.action <- NULL
  attr(fit, "propensity_rows_fit") <- n
  fit
}

# The number of units a propensity score model was fit to, as the reports of
# the rows count them: those of the fit the user supplied, where `ipw()`
# restricted it to fewer (see `within_dose_restricted()`).
ipw_fit_rows <- function(model) {
  n <- attr(model, "propensity_rows_fit", exact = TRUE)
  if (is.null(n)) NROW(model$fitted.values) else n
}

# The block that stacks a dose model with a fixed effect profiled out of it:
# the model's within-level coefficients, `X`, `coefs`, and the functions the
# stacked system reads them through, or `NULL` where the model has no fixed
# effect whose levels each lie inside one cluster of `cluster`. Of several such
# terms, the one with the most levels is profiled. `data` is the frame the
# design was rebuilt from, and `NULL` where the analyzed rows are the fit's.
#
# The level means are those of the analyzed rows, which match the fit's only
# where the analyzed rows are the rows it was fit to, with an offset for each
# of them; elsewhere no term is profiled, and the checks of the rows report on
# the analysis.
#
# The other columns are those of the design less the intercept and the term's,
# and a column whose coefficient the fit left out as aliased is left out with
# it, as is one the fixed effect absorbs (see `within_dose_identified()`). A
# penalty on the other columns is carried into the block.
ipw_within_dose_block <- function(
  ps_mod,
  ps_X,
  coefs,
  penalty,
  exposure,
  cluster,
  data = NULL
) {
  n <- length(exposure)
  if (is.null(cluster) || length(cluster$id) != n) {
    return(NULL)
  }
  offset <- ps_mod$offset
  if (
    NROW(ps_mod$fitted.values) != n || (!is.null(offset) && length(offset) != n)
  ) {
    return(NULL)
  }

  best <- NULL
  for (term in within_dose_terms(ps_mod)) {
    level <- term$level
    if (!is.null(data)) {
      level <- tryCatch(
        as.character(rlang::eval_tidy(
          rlang::parse_expr(term$var),
          data = data,
          env = environment(stats::formula(ps_mod))
        )),
        error = function(e) NULL
      )
    }
    if (length(level) != n || anyNA(level)) {
      next
    }
    n_j <- table(level)
    nested <- tapply(cluster$id, level, function(id) length(unique(id)) == 1L)
    if (any(n_j < 2L) || !all(nested)) {
      next
    }
    if (is.null(best) || length(n_j) > length(best$n_j)) {
      best <- list(term = term, level = level, n_j = n_j)
    }
  }
  if (is.null(best)) {
    return(NULL)
  }

  others <- setdiff(
    seq_len(ncol(ps_X)),
    c(which(colnames(ps_X) == "(Intercept)"), best$term$cols)
  )
  others <- others[!is.na(coefs[others])]
  group <- match(best$level, unique(best$level))
  identified <- within_dose_identified(ps_X[, others, drop = FALSE], group)
  kept <- others[identified$cols]
  penalty <- if (!is.null(penalty)) penalty[kept, kept, drop = FALSE]
  X <- ps_X[, kept, drop = FALSE]

  # A column left out as a combination of the others carried part of the
  # within-level fit, which the coefficients of the columns kept are read
  # again to carry. Those of the columns in the combination then mean
  # something else than the fit's coefficients of the same names, and are
  # recorded in `reread`.
  beta <- coefs[kept]
  reread <- character()
  if (identified$collinear) {
    varying <- others[identified$varying]
    centered <- within_cluster_centered(X, group)
    beta <- within_dose_refit(
      centered,
      within_cluster_centered(ps_X[, varying, drop = FALSE], group) %*%
        coefs[varying]
    )
    names(beta) <- names(coefs)[kept]
    dropped <- setdiff(varying, kept)
    reread <- names(beta)[within_dose_combined(
      centered,
      within_cluster_centered(ps_X[, dropped, drop = FALSE], group)
    )]
  }

  list(
    X = X,
    coefs = beta,
    reread = reread,
    penalty = penalty,
    fns = ipw_within_dose_fns(
      X,
      exposure,
      group,
      offset = if (is.null(offset)) rep(0, n) else as.double(offset),
      penalty = penalty
    ),
    record = list(
      group = best$term$label,
      n_clusters = length(best$n_j),
      n_clusters_used = length(best$n_j),
      n_units_dropped = 0L,
      route = "dose"
    )
  )
}

# The columns of `X` a fixed effect with levels `group` leaves identified:
# `cols`, those that vary within its levels and are not a combination of the
# others within them. A column constant within every level is absorbed by the
# fixed effect, as is a covariate of the cluster beside a fixed effect per
# cluster, or the columns of a coarser fixed effect beside a finer one.
#
# Both checks are made on columns of one size, so that they do not depend on
# the units of a covariate: each column is centered on its overall mean and
# then within the levels, which leaves rounding of the size of its spread
# rather than of its mean; a column whose spread within the levels is no more
# than `tol` of its whole spread is constant within them; and the rank of the
# others is read from the pivoted decomposition of their columns scaled to
# one length. `varying` are the positions of the columns that are not
# constant, and `collinear` says whether any of them was left out.
within_dose_identified <- function(X, group, tol = 1e-7) {
  if (ncol(X) == 0L) {
    return(list(cols = integer(), varying = integer(), collinear = FALSE))
  }
  overall <- sweep(X, 2L, colMeans(X))
  spread <- sqrt(colSums(overall^2))
  within <- within_cluster_centered(overall, group)
  size <- sqrt(colSums(within^2))
  varying <- which(spread > 0 & size > tol * spread)
  if (length(varying) == 0L) {
    return(list(cols = integer(), varying = integer(), collinear = FALSE))
  }
  scaled <- sweep(within[, varying, drop = FALSE], 2L, size[varying], "/")
  decomposition <- qr(scaled, tol = tol)
  cols <- varying[sort(decomposition$pivot[seq_len(decomposition$rank)])]
  list(
    cols = cols,
    varying = varying,
    collinear = length(cols) < length(varying)
  )
}

# The coefficients of the columns `X` that reproduce the values `fitted`,
# which lie in their span, by least squares on the columns scaled to one
# length.
within_dose_refit <- function(X, fitted) {
  size <- sqrt(colSums(X^2))
  scaled <- sweep(X, 2L, size, "/")
  as.vector(qr.coef(qr(scaled), as.vector(fitted))) / size
}

# Which of the columns `X` enter the combinations of them that the columns
# `dropped` are, read with every column scaled to one length, so that the
# answer does not depend on the units of any of them. A column enters where
# its coefficient in some combination is more than `tol`.
within_dose_combined <- function(X, dropped, tol = 1e-7) {
  scale_columns <- function(M) sweep(M, 2L, sqrt(colSums(M^2)), "/")
  weights <- qr.coef(qr(scale_columns(X)), scale_columns(dropped))
  weights <- matrix(weights, nrow = ncol(X))
  rowSums(abs(weights) > tol) > 0
}

# The design of a dose model that profiles no fixed effect, with the units
# alone in their level of one left out of its rows: `X`, `coefs`, `penalty`,
# and `cols`, the positions of the columns kept. The column of a level that
# none of the remaining units holds is all zero over them and is left out.
# Where that level was the reference level of its term, the intercept is the
# sum of the term's other columns over the remaining units, and the last
# column of the combination is left out too, the coefficients of the others
# read again from the fitted values, which those units do not move. Those of
# the columns in the combination, which then mean something else than the
# fit's coefficients of the same names, are recorded in `reread`.
ipw_within_dose_reduced <- function(X, coefs, penalty) {
  nonzero <- which(colSums(X != 0) > 0)
  size <- sqrt(colSums(X[, nonzero, drop = FALSE]^2))
  scaled <- sweep(X[, nonzero, drop = FALSE], 2L, size, "/")
  decomposition <- qr(scaled, tol = 1e-7)
  cols <- nonzero[sort(decomposition$pivot[seq_len(decomposition$rank)])]
  beta <- coefs[cols]
  reread <- character()
  if (length(cols) < length(nonzero)) {
    beta <- within_dose_refit(
      X[, cols, drop = FALSE],
      X[, nonzero, drop = FALSE] %*% coefs[nonzero]
    )
    names(beta) <- names(coefs)[cols]
    reread <- names(beta)[within_dose_combined(
      X[, cols, drop = FALSE],
      X[, setdiff(nonzero, cols), drop = FALSE]
    )]
  }
  list(
    X = X[, cols, drop = FALSE],
    coefs = beta,
    reread = reread,
    penalty = if (!is.null(penalty)) penalty[cols, cols, drop = FALSE],
    cols = cols
  )
}

# The functions the stacked system reads a dose model with a fixed effect
# profiled out through, over the analyzed units: `rows(th)`, each unit's term
# of the within-level least-squares score, `xc_ij (ac_ij - xc_ij' th)`, with
# `xc` and `ac` the covariates and the dose less the offset, each less its
# mean in the unit's level, and the penalty spread evenly over the units; and
# `fitted(th)`, the conditional mean, the offset plus the level's mean of the
# dose less the offset plus `xc_ij' th`. The fixed effects are the level means
# the coefficients leave, so they are not parameters, and the model has none
# besides its coefficients.
ipw_within_dose_fns <- function(X, a, group, offset, penalty = NULL) {
  n <- length(a)
  n_j <- tabulate(group)
  Xc <- within_cluster_centered(X, group)
  shifted <- a - offset
  level_mean <- as.vector(rowsum(shifted, group))[group] / n_j[group]
  ac <- shifted - level_mean

  list(
    n_par = ncol(X),
    group = group,
    n_j = n_j,
    helpers = integer(0),
    steps = NULL,
    rows = function(th) {
      rows <- t(Xc * as.vector(ac - Xc %*% th))
      if (!is.null(penalty)) {
        rows <- rows - as.vector(penalty %*% th) / n
      }
      rows
    },
    fitted = function(th) offset + level_mean + as.vector(Xc %*% th)
  )
}

# The record of a dose model whose fixed effect is profiled out of the stack,
# with the units `ipw_within_dose_units()` left out counted, or `NULL` where
# no term is profiled. A level of one unit of the profiled term is a level of
# it the stack does not use.
ipw_within_dose_record <- function(spec, dose) {
  record <- spec$within
  if (dose$n_dropped == 0L || is.null(record)) {
    return(record)
  }
  lone <- length(dose$levels[[record$group]])
  record$n_clusters <- as.integer(record$n_clusters + lone)
  record$n_units_dropped <- as.integer(dose$n_dropped)
  inform_ipw_within_dose_dropped(dose$n_dropped, dose$labels, record$group)
  record
}

# Says how many units of a dose model `ipw()` leaves out, because each is
# alone in its level of a fixed effect, beside the one profiled out of the
# stack, `group`.
inform_ipw_within_dose_dropped <- function(n, labels, group) {
  if (be_quiet()) {
    return(invisible(FALSE))
  }
  if (identical(labels, group)) {
    inform(
      c(
        "{n} unit{?s} {?has/have} no within-cluster score, because \\
        {?it is/they are} alone in {?its/their} level of {.code {labels}}.",
        i = "{cli::qty(n)}{?It is/They are} left out. The estimate is for the \\
        levels of {.code {group}} with two units or more."
      ),
      message_class = "propensity_ipw_within_dropped_message"
    )
  } else {
    inform(
      c(
        "{n} unit{?s} {?has/have} no weight, because {?it is/they are} alone \\
        in {?its/their} level of {.code {labels}}.",
        i = "{cli::qty(n)}{?It is/They are} left out, as the outcome model \\
        left {?it/them} out."
      ),
      message_class = "propensity_ipw_within_dropped_message"
    )
  }
  invisible(TRUE)
}

# Refuses a dose model on the joint route with units alone in their level of
# a fixed effect that have no weight. The outcome model weighted by the joint
# weights has left such a unit out while the other treatment model kept it,
# and the route reads every model over the same units. A unit alone in its
# level that has a weight is read as any other. `name` is the name the dose
# was given in `joint_wt_models()`.
check_ipw_joint_dose_alone <- function(
  model,
  name,
  outcome_mod,
  .data = NULL,
  call = rlang::caller_env()
) {
  singles <- ipw_within_dose_left_out(model, outcome_mod, .data)
  if (!any(singles$alone)) {
    return(invisible(TRUE))
  }
  n <- sum(singles$alone)
  labels <- singles$labels
  levels <- singles$levels
  abort(
    c(
      "{n} unit{?s} of the dose model {.arg {name}} {cli::qty(n)}{?has/have} \\
      no weight, because {?it is/they are} alone in {?its/their} level of a \\
      factor.",
      within_dose_level_bullets(labels, levels),
      i = "Joint weights leave such a unit out, while the other treatment \\
      model keeps it, and every model has to be fit to the same units.",
      i = "Merge each such level with another, or refit both treatment models \\
      without those units."
    ),
    error_class = "propensity_ipw_within_dose_alone_error",
    call = call
  )
}

# Refuses a dose model with units left out beside weights that carry a
# numerator model, under `"mestimation"`. The numerator model was fit to every
# unit, those left out included, and its equations read over the other units
# alone would move it, and the weights with it, so the estimate would not be
# the outcome model's. `dose` is what `ipw_within_dose_units()` returns.
check_ipw_within_dose_numerator <- function(
  dose,
  wts,
  se_method,
  call = rlang::caller_env()
) {
  if (
    dose$n_dropped == 0L ||
      !identical(se_method, "mestimation") ||
      is.null(numerator_model(wts))
  ) {
    return(invisible(TRUE))
  }
  n <- dose$n_dropped
  labels <- dose$labels
  levels <- dose$levels
  abort(
    c(
      "{n} unit{?s} of {.arg wt_mod} {cli::qty(n)}{?has/have} no weight, \\
      because {?it is/they are} alone in {?its/their} level of a factor, and \\
      the weights carry a numerator model.",
      within_dose_level_bullets(labels, levels),
      i = "{cli::qty(n)}The numerator model was fit to every unit, \\
      {?that one/those} included, while the outcome model left {?it/them} \\
      out, and every model has to be fit to the same units.",
      i = "Merge each such level with another, or refit the dose model and the \\
      numerator model without those units."
    ),
    error_class = "propensity_ipw_within_dose_numerator_error",
    call = call
  )
}

# The bullets of a refusal that name each term leaving a unit alone and the
# levels it leaves units alone in. They read the term labels and the list of
# levels by label from the variables `labels` and `levels` of the function
# that raises the refusal, which `labels` and `levels` here have to be.
within_dose_level_bullets <- function(labels, levels) {
  bullets <- vapply(
    seq_along(labels),
    function(i) {
      paste0(
        "{.code {labels[[",
        i,
        "]]}}: {cli::qty(length(levels[[",
        i,
        "]]))}level{?s} {.val {levels[[",
        i,
        "]]}}."
      )
    },
    character(1)
  )
  names(bullets) <- rep("*", length(bullets))
  bullets
}
