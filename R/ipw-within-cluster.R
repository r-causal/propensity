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
