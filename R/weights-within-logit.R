# Weights from a within-cluster propensity score model, `within_logit()`.
#
# The model's fitted values are the conditional probabilities of the units of
# the clusters with treated and untreated units, and are missing for the units
# of a cluster with one exposure level, which have none. The weights of those
# units are missing in turn, so an outcome model weighted by them leaves them
# out, as `ipw()` does.

# The arguments of the numeric weight method, read from a within-cluster fit.
# The units with no propensity score are reported, since their weights are
# missing.
within_weight_args <- function(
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
  args <- prepare_model_weight_args(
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
  inform_within_dropped(
    model,
    "Their weights are missing, so an outcome model weighted by them leaves \\
    them out."
  )
  args
}

# Reports the units of a within-cluster fit that have no propensity score,
# those of the clusters in which every unit has the same exposure. `consequence`
# says what that means for the caller.
inform_within_dropped <- function(
  model,
  consequence,
  message_class = "propensity_wt_within_dropped_message"
) {
  dropped <- !model$informative
  if (!any(dropped) || be_quiet()) {
    return(invisible(FALSE))
  }

  n <- sum(dropped)
  k <- length(unique(model$cluster[dropped]))
  group <- model$cluster_name
  inform(
    c(
      "{n} unit{?s} in {k} cluster{?s} of {.code {group}} \\
      {cli::qty(n)}{?has/have} no within-cluster propensity score, because \\
      every unit of the cluster has the same exposure.",
      i = consequence
    ),
    message_class = message_class
  )
  invisible(TRUE)
}

#' @export
extract_binary_ps.within_logit <- function(model, call = rlang::caller_env()) {
  stats::fitted(model)
}

#' @export
wt_ate.within_logit <- function(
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

  args <- within_weight_args(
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

  # The default stabilizer is the share treated among the units with a
  # propensity score, which are the units `ipw()` estimates on. The others
  # have missing weights in any case.
  exposure <- args$exposure
  if (isTRUE(stabilize)) {
    exposure[is.na(args$propensity)] <- NA
  }

  wt_ate.numeric(
    .propensity = args$propensity,
    .exposure = exposure,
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
wt_att.within_logit <- function(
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

  args <- within_weight_args(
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
wt_atu.within_logit <- function(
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

  args <- within_weight_args(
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
wt_atm.within_logit <- function(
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

  args <- within_weight_args(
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
wt_ato.within_logit <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- within_weight_args(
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
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    call = call,
    ...
  )
}

#' @export
wt_entropy.within_logit <- function(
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

  args <- within_weight_args(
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
