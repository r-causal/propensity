# Weights labeled "<estimand>, uncensored" in `ipw()`: treatment weights times
# a censoring factor from `wt_cens()`, read with the censoring factor treated as
# known. The censoring record (`censoring_meta()`) names the censored units and
# holds the factor, and the rules below read it against the outcome model and
# `.data`.
#
# The stacked system is built over every unit the treatment model was fit to,
# censored units included: the treatment model's equations and the marginal
# means run over all of them, since the target population is everyone, and the
# outcome model's equations are weighted by the treatment weights times the
# censoring factor, which is 0 for a censored unit. A censored unit's outcome is
# never read; a placeholder of 0 stands in for it, so no missing value enters
# the equations.

# ---- labels -----------------------------------------------------------------

# A label split into its treatment part and its censoring part, by factor:
# `"ate; trimmed, uncensored; truncated"` has the treatment part
# `"ate; trimmed"` and the censoring part `"uncensored; truncated"`. Factors
# are read by their heads, so the censoring factor is found in any position and
# with any modifiers. A part the label does not have is `NULL`.
split_censoring_estimand <- function(estimand) {
  factors <- estimand_factors(estimand)
  heads <- trimws(sub(";.*$", "", factors))
  censoring <- factors[heads == "uncensored"]
  treatment <- factors[heads != "uncensored"]

  list(
    treatment = if (length(treatment)) paste(treatment, collapse = ", "),
    censoring = if (length(censoring)) paste(censoring, collapse = ", ")
  )
}

# Whether weights carry a label that names censoring, which is what sends them
# down the known-censoring route.
ipw_weights_name_censoring <- function(wts) {
  is_causal_wt(wts) && estimand_records_censoring(estimand(wts))
}

# The estimand of weights labeled "<estimand>, uncensored": the treatment part
# of the label, which is what the weight registry, the tilts, and the
# stabilizer switch on. An `estimand` argument may name the treatment estimand
# alone or the whole label, and its treatment part has to be the weights' own.
# The label the result reports is built by `ipw_censoring_label()`.
#
# Plain numeric weights, which a `wt_models()` record accepts, carry no label,
# so the treatment estimand is read from the `estimand` argument alone.
check_censoring_estimand <- function(
  wts,
  estimand,
  call = rlang::caller_env()
) {
  if (!is_causal_wt(wts)) {
    return(check_censoring_estimand_requested(estimand, call = call))
  }

  label <- estimand(wts)
  parts <- split_censoring_estimand(label)

  if (is.null(parts$treatment)) {
    abort(
      c(
        "The weights supplied to {.arg outcome_mod} must name a treatment \\
        estimand.",
        x = "Their estimand is {.val {label}}, which names censoring alone.",
        i = "Multiply the censoring weights by treatment weights, such as \\
        {.code wt_ate(ps_mod) * wt_cens(cens_mod)}, and fit the outcome model \\
        with the product."
      ),
      error_class = "propensity_ipw_estimand_error",
      call = call
    )
  }
  check_estimand_known(parts$treatment, from_weights = TRUE, call = call)

  if (is.null(estimand)) {
    return(parts$treatment)
  }

  # The type before the label is split, as `check_estimand_known()` reads it.
  if (!is.character(estimand) || length(estimand) != 1L) {
    check_estimand_known(estimand, from_weights = FALSE, call = call)
  }
  requested <- split_censoring_estimand(estimand)$treatment
  if (!is.null(requested)) {
    check_estimand_known(requested, from_weights = FALSE, call = call)
  }

  if (!identical(requested, parts$treatment)) {
    abort(
      c(
        "Estimand in weights different from {.arg estimand}: \\
        {.val {label}} vs. {.val {estimand}}",
        i = "Weights labeled {.val {label}} target the {.val {parts$treatment}} \\
        estimand among the units that remained uncensored, reweighted to the \\
        population of every unit. Supply {.code estimand = \\
        \"{parts$treatment}\"}, or leave {.arg estimand} out."
      ),
      error_class = "propensity_ipw_estimand_error",
      call = call
    )
  }

  parts$treatment
}

# The treatment estimand an `estimand` argument names, for weights that record
# none. The argument may name the treatment estimand alone or the whole label.
check_censoring_estimand_requested <- function(
  estimand,
  call = rlang::caller_env()
) {
  if (is.null(estimand)) {
    abort(
      c(
        "Can't determine the estimand from weights.",
        i = "Please specify {.arg estimand}."
      ),
      error_class = "propensity_ipw_estimand_error",
      call = call
    )
  }

  # The type before the label is split, as `check_estimand_known()` reads it.
  if (!is.character(estimand) || length(estimand) != 1L) {
    check_estimand_known(estimand, from_weights = FALSE, call = call)
  }
  requested <- split_censoring_estimand(estimand)$treatment
  if (is.null(requested)) {
    abort(
      c(
        "{.arg estimand} must name a treatment estimand.",
        x = "{.val {estimand}} names censoring alone.",
        i = "Supply the estimand the treatment weights were built for, such \\
        as {.code estimand = \"ate\"}."
      ),
      error_class = "propensity_ipw_estimand_error",
      call = call
    )
  }
  check_estimand_known(requested, from_weights = FALSE, call = call)

  requested
}

# The label a result on this route reports: the treatment estimand, then the
# censoring factor as the weights name it, such as `"ate, uncensored"`.
ipw_censoring_label <- function(estimand, censoring) {
  paste0(estimand, ", ", censoring$label_censoring)
}

# ---- the route ---------------------------------------------------------------

# Whether `ipw()` takes the known-censoring route, and the record it reads
# there, or `NULL` for weights that name no censoring. Everything this route
# can settle without `.data` is settled here: a record to read, a supported
# standard error method, no `subset =`, a record whose censoring factor is
# known for every unit, and, without `.data`, an outcome model fit to every unit
# with censored units at weight 0. What depends on the rows of `.data` is read
# by `ipw_extract_censored_design()`.
ipw_censoring_route <- function(
  wts,
  wt_mod,
  outcome_mod,
  .data = NULL,
  se_method = "mestimation",
  call = rlang::caller_env()
) {
  if (!ipw_weights_name_censoring(wts)) {
    return(NULL)
  }

  record <- censoring_meta(wts)
  if (is.null(record)) {
    abort(
      c(
        "Weights labeled {.val {estimand(wts)}} must carry the censoring \\
        record {.fun wt_cens} writes.",
        x = "The weights supplied to {.arg outcome_mod} carry no censoring \\
        record, so the censoring factor cannot be told apart from the \\
        treatment weights.",
        i = "Build the weights as treatment weights times {.fun wt_cens} \\
        weights for a binary censoring indicator, such as \\
        {.code wt_ate(ps_mod) * wt_cens(cens_mod)}, and fit the outcome model \\
        with the product.",
        i = "A record is dropped when the weights are reordered or combined, \\
        as by {.fun dplyr::arrange} or {.fun c}; build the weights after such \\
        steps.",
        i = "{.fun wt_models} records the censoring models themselves, and \\
        {.fun ipw} stacks them."
      ),
      error_class = "propensity_ipw_censoring_record_error",
      call = call
    )
  }

  if (identical(se_method, "linearization")) {
    abort(
      c(
        "{.fun ipw} does not support {.val linearization} standard errors for \\
        weights labeled {.val {estimand(wts)}}.",
        i = "The linearization has no influence functions for a censoring \\
        factor. Use {.code se_method = \"mestimation\"}."
      ),
      error_class = "propensity_ipw_se_method_unavailable_error",
      call = call
    )
  }

  if (!is.null(stats::getCall(outcome_mod)$subset)) {
    abort_ipw_censoring_record(
      "{.arg outcome_mod} was fit with {.arg subset}, so its rows cannot be \\
      placed against the censoring record.",
      call = call
    )
  }

  check_ipw_censoring_record(record, call = call)

  label <- split_censoring_estimand(estimand(wts))
  route <- list(
    record = record,
    label_censoring = label$censoring,
    data_supplied = !is.null(.data)
  )

  if (!is.null(.data)) {
    return(route)
  }

  # Without `.data` the units are read off the fits, which only works when the
  # outcome model kept every unit, at weight 0 where censored.
  n <- length(record$censored)
  n_out <- nrow(stats::model.frame(outcome_mod))
  n_ps <- NROW(wt_mod$fitted.values)
  if (n_out < n_ps) {
    abort(
      c(
        "{.fun ipw} requires {.arg .data} for weights labeled \\
        {.val {estimand(wts)}} when {.arg outcome_mod} dropped the censored \\
        units.",
        x = "{.arg wt_mod} was fit to {n_ps} unit{?s} and {.arg outcome_mod} \\
        to {n_out}.",
        i = "The treatment model's equations and the marginal means are read \\
        over every unit, censored units included, so their rows are rebuilt \\
        from {.arg .data}. Supply the data frame the models were fit to.",
        i = "{.fun wt_models} records the data with the models, and stacks \\
        the censoring models as well."
      ),
      error_class = "propensity_ipw_data_error",
      call = call
    )
  }
  if (n_out != n || n_ps != n) {
    abort_ipw_censoring_record(
      "The censoring record holds {n} unit{?s}, {.arg wt_mod} was fit to \\
      {n_ps}, and {.arg outcome_mod} to {n_out}.",
      call = call
    )
  }
  check_ipw_censored_weights(record$censored, wts, call = call)

  route
}

# The refusal of a censoring record that the outcome model and `.data` cannot
# be read against, naming the two fits this route reads.
abort_ipw_censoring_record <- function(
  problem,
  call = rlang::caller_env(),
  .envir = parent.frame()
) {
  abort(
    c(
      "{.arg outcome_mod} must be fit to the units named in the censoring \\
      record of its weights.",
      x = problem,
      i = "Fit {.arg outcome_mod} to the data {.arg wt_mod} was fit to, with \\
      the outcome missing for the censored units, so that the fit drops them, \\
      or with the censored units kept at weight 0.",
      i = "Supply the data frame the models were fit to as {.arg .data}.",
      i = "Build the weights from the whole data, so that the record covers \\
      every unit the treatment model was fit to."
    ),
    error_class = "propensity_ipw_censoring_record_error",
    call = call,
    .envir = .envir
  )
}

# A record has to say, for every unit, whether it was censored and what its
# censoring factor is. A unit whose censoring score was trimmed has no factor,
# which the record shows as a missing value, and is named as trimmed.
check_ipw_censoring_record <- function(record, call = rlang::caller_env()) {
  unknown <- is.na(record$censored)
  if (any(unknown)) {
    n_unknown <- sum(unknown)
    abort_ipw_censoring_record(
      "The censoring indicator is missing for {n_unknown} unit{?s} the \\
      record covers.",
      call = call
    )
  }

  missing_factor <- !record$censored & is.na(record$factor)
  if (!any(missing_factor)) {
    return(invisible(TRUE))
  }

  n_missing <- sum(missing_factor)
  if ("trimmed" %in% censoring_record_modified(record)) {
    abort(
      c(
        "The censoring factor must be known for every uncensored unit.",
        x = "The censoring weights were built from a trimmed censoring score, \\
        which left {n_missing} uncensored unit{?s} without a weight.",
        i = "Units a trim sets aside are dropped from the population the \\
        weights describe, which a censoring factor treated as known cannot \\
        account for. Build the censoring weights from the untrimmed score, or \\
        truncate it with {.fun ps_trunc} instead."
      ),
      error_class = "propensity_ipw_censoring_record_error",
      call = call
    )
  }

  abort_ipw_censoring_record(
    "The censoring factor is missing for {n_missing} uncensored unit{?s}.",
    call = call
  )
}

# A censored unit takes no part in the outcome model, so one kept with a weight
# other than 0 means the weights are not the record's.
check_ipw_censored_weights <- function(
  censored,
  weights,
  call = rlang::caller_env()
) {
  weighted <- censored & as.double(weights) != 0
  if (!any(weighted, na.rm = TRUE)) {
    return(invisible(TRUE))
  }

  n_weighted <- sum(weighted, na.rm = TRUE)
  abort_ipw_censoring_record(
    "{.arg outcome_mod} kept {n_weighted} censored unit{?s} with a weight \\
    other than 0.",
    call = call
  )
}

# ---- rows --------------------------------------------------------------------

# The `outcome_rows = "uncensored"` mode of `ipw_extract_ps_design()` with
# `.data`: every vector and design is sized to the units the treatment model
# was fit to, and the outcome model's rows are placed among them by the reading
# rule. The record covers those units, and is read in one of two states:
#
# 1. The outcome model was fit to every unit, with the censored units at
#    weight 0. Its weights cover the record.
# 2. The outcome model dropped the censored units, as a missing outcome drops
#    them. The record still describes every unit, and the rows the outcome
#    model kept, matched to `.data` by row name or, failing that, by which
#    units have an outcome, must be exactly the uncensored units.
#
# A covariate the outcome model reads has to be known for every unit, since
# the marginal means predict over all of them, and the outcome has to be known
# for every uncensored unit. Each is refused here rather than left to
# `model.frame()`, which would drop the row.
#
# `counterfactual` is as for `ipw_extract_ps_design()`: a continuous exposure
# rebuilds no outcome design at other exposure values, so the check that each
# value rebuilds one is not made for it.
ipw_extract_censored_design <- function(
  ps_mod,
  outcome_mod,
  .data,
  exposure_name,
  exposure_type,
  counterfactual = TRUE,
  check_exposure_levels = FALSE,
  ps_design = TRUE,
  numerator_mod = NULL,
  censoring,
  call = rlang::caller_env()
) {
  record <- censoring$record
  required <- ipw_required_columns(
    ps_mod,
    outcome_mod,
    exposure_name,
    numerator_mod
  )
  assert_columns_exist(.data, required, call = call)

  data_rows <- ipw_censoring_ps_rows(ps_mod, .data, call = call)
  data_n <- if (is.null(data_rows)) .data else .data[data_rows, , drop = FALSE]
  n <- nrow(data_n)
  # The row names of `.data` itself, read before the restriction above: a
  # tibble numbers the rows it keeps afresh, and the outcome model's frame
  # names them as `.data` did.
  row_names <- rownames(.data)
  if (!is.null(data_rows)) {
    row_names <- row_names[data_rows]
  }

  if (length(record$censored) != n) {
    abort_ipw_censoring_record(
      "The censoring record holds {length(record$censored)} unit{?s}, and \\
      {.arg wt_mod} was fit to {n} row{?s} of {.arg .data}. A record shortened \\
      by {.code [} describes other units.",
      call = call
    )
  }
  censored <- record$censored

  check_ipw_data_types(
    data_n,
    ipw_fit_args(
      wt_mod = ps_mod,
      outcome_mod = outcome_mod,
      stabilize = numerator_mod
    ),
    outcome_mod,
    call = call
  )

  outcome_vars <- fmla_extract_left_vars(outcome_mod)
  covariates <- setdiff(
    intersect(ipw_model_covariates(outcome_mod), names(data_n)),
    outcome_vars
  )
  check_ipw_censoring_covariates(data_n, covariates, call = call)
  check_ipw_data_complete(
    data_n,
    setdiff(required, c(outcome_vars, covariates)),
    call = call
  )

  exposure <- data_n[[exposure_name]]
  if (check_exposure_levels) {
    check_ipw_exposure_levels(exposure, ps_mod, exposure_name, call = call)
  }
  if (counterfactual) {
    check_ipw_exposure_rebuild(
      outcome_mod,
      exposure_name,
      exposure,
      data_n,
      rebuilt = TRUE,
      call = call
    )
  }

  outcome_frame <- stats::model.frame(outcome_mod)
  outcome <- fmla_eval_left(outcome_mod, data_n)
  check_ipw_response_levels(
    outcome,
    levels(stats::model.response(outcome_frame)),
    fmla_extract_left_chr(outcome_mod),
    call = call
  )
  missing_outcome <- !censored & ipw_censoring_missing(outcome)
  if (any(missing_outcome)) {
    n_missing <- sum(missing_outcome)
    where <- wt_models_rows_text(missing_outcome)
    abort(
      c(
        "The outcome must be known for every uncensored unit.",
        x = "The outcome is missing for {n_missing} unit{?s} the censoring \\
        record lists as uncensored, {where} of the rows {.arg wt_mod} was fit \\
        to.",
        i = "Only censoring explains a missing outcome here. A unit that \\
        remained uncensored needs its outcome, or a censoring indicator that \\
        says it was censored."
      ),
      error_class = "propensity_ipw_censoring_rows_error",
      call = call
    )
  }

  kept <- ipw_censoring_kept_rows(
    outcome_frame,
    row_names,
    censored,
    outcome,
    trimmed = "trimmed" %in% censoring_record_modified(record),
    call = call
  )
  observed <- as.double(stats::model.weights(outcome_frame))
  weights <- double(n)
  weights[kept] <- observed
  check_ipw_censored_weights(censored, weights, call = call)

  ps_X <- NULL
  if (ps_design) {
    ps_X <- ipw_rebuild_design(
      ps_mod,
      stats::delete.response(stats::terms(ps_mod)),
      data_n,
      call = call
    )
    check_ipw_design_width(ps_X, ps_mod, call = call)
  }

  # The outcome model's rows check reads only the units it kept, so the rows of
  # the censored units are read against the treatment model, which was fit to
  # every unit.
  treatment_differs <- wt_models_treatment_differs(ps_mod, data_n)

  outcome_X <- ipw_rebuild_design(
    outcome_mod,
    stats::delete.response(stats::terms(outcome_mod)),
    data_n,
    call = call
  )

  rows_check <- list(
    outcome_mod = outcome_mod,
    data = data_n[kept, , drop = FALSE],
    outcome = outcome[kept],
    exposure_name = exposure_name,
    exposure_type = exposure_type,
    exposure = exposure[kept],
    fitted_exposure = outcome_frame[[exposure_name]],
    censoring_design = list(
      rebuilt = outcome_X[kept, , drop = FALSE],
      fitted = stats::model.matrix(outcome_mod),
      treatment_differs = treatment_differs
    )
  )

  list(
    exposure = exposure,
    outcome = outcome,
    ps_X = ps_X,
    mm_data = data_n,
    data_rows = data_rows,
    ps_rows = NULL,
    rows_check = rows_check,
    censoring = list(kept = kept, weights = weights, X = outcome_X)
  )
}

# The rows of `.data` the treatment model was fit to, as a logical vector over
# `.data`, or `NULL` when it was fit to every row. A fit drops the rows missing
# a value it reads, so its rows are those complete over the columns it reads,
# the columns its case weights are read from among them, and their count has
# to be the fit's own.
ipw_censoring_ps_rows <- function(ps_mod, .data, call = rlang::caller_env()) {
  n_ps <- NROW(ps_mod$fitted.values)
  if (nrow(.data) == n_ps) {
    return(NULL)
  }

  ps_columns <- intersect(
    unique(c(all.vars(stats::terms(ps_mod)), all.vars(ps_mod$call$weights))),
    names(.data)
  )
  complete <- stats::complete.cases(.data[ps_columns])
  if (sum(complete) == n_ps) {
    return(complete)
  }

  n_rows <- nrow(.data)
  abort(
    c(
      "{.arg .data} must hold every row {.arg wt_mod} was fit to.",
      x = "{.arg wt_mod} was fit to {n_ps} observation{?s}, and {.arg .data} \\
      has {n_rows} row{?s}, {sum(complete)} of them complete over the columns \\
      {.arg wt_mod} reads.",
      i = "Supply the data frame {.arg wt_mod} was fit to."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# Whether each value of an outcome is missing. A two-column response, such as
# the successes and failures of a binomial count, is missing in a row when any
# of its columns is.
ipw_censoring_missing <- function(outcome) {
  if (is.null(dim(outcome))) {
    return(is.na(outcome))
  }
  !stats::complete.cases(outcome)
}

# The stacked system is built over every unit, so a covariate the outcome model
# reads has to be known for the censored units too: the counterfactual means of
# a binary or categorical treatment predict over every unit, and the outcome
# score of a continuous treatment reads the design of every unit.
check_ipw_censoring_covariates <- function(
  data,
  covariates,
  call = rlang::caller_env()
) {
  incomplete <- covariates[vapply(
    covariates,
    function(name) anyNA(data[[name]]),
    logical(1)
  )]
  if (!length(incomplete)) {
    return(invisible(TRUE))
  }

  n_rows <- sum(!stats::complete.cases(data[incomplete]))
  abort(
    c(
      "Every covariate {.arg outcome_mod} reads must be known for every unit in \\
      the data of {.arg wt_mod}.",
      x = "{.val {incomplete}} {?is/are} missing for {n_rows} unit{?s}.",
      i = "The stacked system is built over every unit, censored units \\
      included, so the covariates the outcome model reads are needed for each \\
      of them."
    ),
    error_class = "propensity_ipw_censoring_rows_error",
    call = call
  )
}

# Which of the units the outcome model kept. A model fit to every unit kept
# them all. A model fit to fewer is matched to the units by the row names of
# its frame, which name the rows of `.data` it kept when it was fit to that
# frame, and otherwise, or when the rows they name disagree with the record, by
# which units have an outcome, which are the rows a fit drops for a missing
# outcome. `row_names` holds the row names `.data` gives the units, read before
# the rows the treatment model dropped were taken out.
#
# Either way the units the model dropped have to be censored, and it has to
# drop every censored unit or none. A trimmed censoring score is the exception:
# the units its trim set aside have no weight, so a fit drops them, while it
# can keep the other censored units at weight 0.
ipw_censoring_kept_rows <- function(
  outcome_frame,
  row_names,
  censored,
  outcome,
  trimmed = FALSE,
  call = rlang::caller_env()
) {
  n <- length(row_names)
  n_out <- nrow(outcome_frame)

  if (n_out == n) {
    return(rep(TRUE, n))
  }

  if (n_out > n) {
    abort_ipw_censoring_record(
      "{.arg outcome_mod} was fit to {n_out} row{?s}, more than the {n} \\
      unit{?s} the record covers.",
      call = call
    )
  }

  by_outcome <- !ipw_censoring_missing(outcome)
  candidates <- list(by_outcome)
  positions <- match(rownames(outcome_frame), row_names)
  placed <- !anyNA(positions) &&
    !anyDuplicated(positions) &&
    !is.unsorted(positions)
  if (placed) {
    by_name <- rep(FALSE, n)
    by_name[positions] <- TRUE
    candidates <- list(by_name, by_outcome)
  }

  for (kept in candidates) {
    agrees <- sum(kept) == n_out &&
      !any(!kept & !censored) &&
      (trimmed || !any(kept & censored))
    if (agrees) {
      return(kept)
    }
  }

  kept <- candidates[[1]]
  if (sum(kept) != n_out) {
    abort_ipw_censoring_record(
      "{.arg outcome_mod} was fit to {n_out} row{?s}, and {sum(kept)} of the \\
      units in {.arg .data} have an outcome.",
      call = call
    )
  }

  dropped_uncensored <- !kept & !censored
  if (any(dropped_uncensored)) {
    n_bad <- sum(dropped_uncensored)
    where <- wt_models_rows_text(dropped_uncensored)
    abort_ipw_censoring_record(
      "{.arg outcome_mod} dropped {n_bad} unit{?s} the record lists as \\
      uncensored, {where} of the rows {.arg wt_mod} was fit to.",
      call = call
    )
  }

  n_bad <- sum(kept & censored)
  abort_ipw_censoring_record(
    "{.arg outcome_mod} dropped some censored units and kept \\
    {n_bad} other{?s}.",
    call = call
  )
}

# The rows of `.data` have to be the treatment model's own for every unit,
# censored units included, and the outcome design rebuilt from them has to be
# the outcome model's own on the rows it kept, since its coefficients multiply
# it row by row. Made with the other row checks, once the weights have been
# compared.
check_ipw_censoring_design <- function(design, call = rlang::caller_env()) {
  if (is.null(design)) {
    return(invisible(TRUE))
  }

  treatment_differs <- design$treatment_differs
  if (any(treatment_differs)) {
    n_differ <- sum(treatment_differs)
    n_units <- length(treatment_differs)
    abort(
      c(
        "{.arg .data} must hold the rows {.arg wt_mod} was fit to, in the \\
        order it was fit to them.",
        x = "For {n_differ} of the {n_units} unit{?s} {.arg wt_mod} was fit to, \\
        the exposure or the treatment model's predictions rebuilt from \\
        {.arg .data} differ from the fit.",
        i = "The treatment model's equations and the counterfactual means are \\
        taken over every unit, censored units included, though the outcome \\
        model is fit to the uncensored units alone.",
        i = "Supply the data frame the models were fit to."
      ),
      error_class = "propensity_ipw_data_mismatch_error",
      call = call
    )
  }

  agrees <- identical(dim(design$rebuilt), dim(design$fitted)) &&
    isTRUE(all.equal(
      unname(design$rebuilt),
      unname(design$fitted),
      check.attributes = FALSE
    ))
  if (agrees) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg .data} must hold the rows {.arg outcome_mod} was fit to.",
      x = "The outcome model's design rebuilt from the uncensored units in \\
      {.arg .data} differs from the design it was fit to.",
      i = "Supply the data frame the models were fit to."
    ),
    error_class = "propensity_ipw_data_mismatch_error",
    call = call
  )
}

# ---- the stacked system ------------------------------------------------------

# What the outcome block reads on this route, over every unit: the outcome with
# a placeholder of 0 for a censored unit, the outcome model's weights with 0
# for a censored unit, which units the outcome model kept, and the outcome
# design rebuilt over every unit, or `NULL` where the outcome model's own
# design already covers them.
ipw_censoring_outcome <- function(censoring, extracted, outcome, wts) {
  censored <- censoring$record$censored
  read <- extracted$censoring

  y <- ipw_outcome_numeric(outcome)
  y[censored] <- 0

  if (is.null(read)) {
    return(list(
      y = y,
      weights = as.double(wts),
      kept = rep(TRUE, length(censored)),
      X = NULL
    ))
  }

  list(y = y, weights = read$weights, kept = read$kept, X = read$X)
}

# The values of a vector over every unit read at the rows the outcome model
# kept, which is the vector itself off the censoring routes.
ipw_outcome_model_rows <- function(x, extracted) {
  kept <- extracted$censoring$kept
  if (is.null(kept)) {
    return(x)
  }
  x[kept]
}

# A spec for the stacked system with the censoring factor fixed: the outcome
# block reads the outcome, the weights, and the design over every unit, and the
# censoring record's factor multiplies the treatment weights wherever they are
# rebuilt (see `ipw_censoring_factor()`). The spec's estimand stays the bare
# treatment estimand, and the label the result reports is carried beside it.
ipw_censoring_spec <- function(spec, extracted, censoring, outcome, wts) {
  if (is.null(censoring)) {
    return(spec)
  }

  read <- ipw_censoring_outcome(censoring, extracted, outcome, wts)
  spec$outcome$y <- read$y
  spec$outcome$weights <- read$weights
  if (!is.null(read$X)) {
    spec$outcome$X <- read$X
  }
  spec$censoring <- list(
    censored = censoring$record$censored,
    factor = censoring$record$factor,
    kept = read$kept
  )
  spec$estimand_label <- ipw_censoring_label(spec$estimand, censoring)
  spec
}

# Treatment weights times the censoring factor, on the routes whose spec
# carries one, and the treatment weights alone otherwise. A censored unit's
# factor is 0, and its weight is set to exactly 0, whatever its treatment
# weight is at the value of theta being evaluated: one that is not finite there
# would otherwise carry into the rows. On the known-censoring route the factor
# is fixed, so `theta` is not read. On the `wt_models()` route it is rebuilt
# from the censoring models' coefficients in `theta` (see
# `ipw_censoring_factor_at()`).
ipw_censoring_factor <- function(spec, theta, w) {
  censoring <- spec$censoring
  if (is.null(censoring)) {
    return(w)
  }

  factor <- if (is.null(censoring$models)) {
    censoring$factor
  } else {
    ipw_censoring_factor_at(censoring, theta)
  }
  out <- w * factor
  out[factor == 0] <- 0
  out
}

# The units whose outcome the stacked system reads: every unit, or, on a
# censoring route, the uncensored ones. The reports that read the outcome by
# exposure arm read these alone, so a placeholder outcome never reaches them.
ipw_uncensored_units <- function(spec) {
  if (is.null(spec$censoring)) {
    return(rep(TRUE, spec$n))
  }
  !spec$censoring$censored
}

# ---- the result --------------------------------------------------------------

# The counts and rows a result on this route records, and the warning that its
# standard errors treat the censoring factor as known, given once per call
# after everything that could refuse the call has passed. A result on the
# `wt_models()` route stacks the censoring models, so it is not warned about.
ipw_censoring_result <- function(
  result,
  censoring,
  kept,
  call = rlang::caller_env()
) {
  if (is.null(censoring)) {
    return(result)
  }

  censored <- censoring$record$censored
  result$censoring <- list(
    n_units = length(censored),
    n_censored = sum(censored),
    rows = which(kept)
  )

  if (isTRUE(censoring$stacked)) {
    return(result)
  }

  warn(
    c(
      "The standard errors treat the censoring weights as known.",
      i = "They account for estimating the treatment model, and not the \\
      censoring model behind {.fun wt_cens}.",
      i = "{.fun wt_models} records the censoring models, and {.fun ipw} \\
      stacks them so that the standard errors account for them as well."
    ),
    warning_class = "propensity_ipw_censoring_known_warning",
    call = call
  )

  result
}

# The refusal of censoring weights on an exposure type no censoring route reads
# yet: the joint treatment of a `joint_wt_models()` container.
check_ipw_censoring_exposure <- function(
  wts,
  exposure_type,
  call = rlang::caller_env()
) {
  if (!ipw_weights_name_censoring(wts)) {
    return(invisible(TRUE))
  }

  label <- estimand(wts)
  abort(
    c(
      "{.fun ipw} does not yet support weights labeled {.val {label}} for a \\
      {exposure_type} exposure.",
      i = "Weights with a censoring factor are read for a binary, a \\
      categorical, or a continuous exposure."
    ),
    error_class = "propensity_ipw_censoring_exposure_error",
    call = call
  )
}

# ---- the wt_models() route ----------------------------------------------------

#' @description
#' The `wt_models` method estimates causal effects from a [wt_models()] record
#' of a treatment and the censoring models of each follow-up interval, and an
#' outcome model fit to the uncensored units with weights built from the
#' record, such as `wt_ate(mods)`. The treatment model, every censoring model,
#' the outcome model, and the effects are estimated together in one stacked
#' system, so the standard errors account for having estimated the censoring
#' models as well as the treatment model. The estimand is reported as the
#' treatment estimand followed by `"uncensored"`, such as `"ate, uncensored"`.
#'
#' The treatment may be binary, categorical, or continuous, and the result
#' reports what the method for its treatment model reports: the `glm` method
#' for a binary treatment, the `multinom` method for a categorical one, and the
#' `lm` method for a continuous one. A categorical treatment's focal level for
#' the `att` or `atu` estimand is read from the weights or given as
#' `.focal_level`, which is refused with an error of class
#' `propensity_focal_level_error` on a record of any other treatment. A
#' continuous treatment's numerator, whether its marginal density, a numerator
#' model, or `numerator = "integrated"`, is stacked as `ipw()` stacks it for an
#' `lm()` treatment model, with the same refusals: `.by` is refused with an
#' error of class `propensity_ipw_by_exposure_error`, and an estimand other
#' than `"ate"` with an error of class `propensity_ipw_estimand_error`.
#'
#' The data and the sampling weights are read from the record. Supplying a
#' `.data` other than the record's own is refused with an error of class
#' `propensity_ipw_data_error`. Standard errors are computed by M-estimation
#' only: neither `se_method = "linearization"` nor `se_method = "robust"` has
#' influence functions for the censoring models, and both are refused with an
#' error of class `propensity_ipw_se_method_unavailable_error`. A record that
#' holds an `lme4::glmer()` treatment or censoring model is refused with the
#' same class, since the stacked system has no score for its random effects.
#' Refit such a model as a [stats::glm()] with the cluster as a fixed effect,
#' or with the cluster means of its covariates (a Mundlak model), or use a
#' cluster bootstrap. A censoring model fit with an offset is refused with an
#' error of class `propensity_ipw_offset_error`, since the stacked system does
#' not carry the offset into the censoring model's score, and an outcome model
#' fit with an offset is refused with the same class, as on every other route.
#' Every column the outcome model reads must be in the record's data, or the
#' call is refused with an error of class `propensity_columns_exist_error`.
#'
#' The standard errors, like a bootstrap's, can be optimistic when the product
#' of the treatment, censoring, and sampling weights has a heavy tail, even with
#' several thousand units, though the shortfall shrinks as the sample grows.
#' Check the effective sample size of the weights, for example with
#' `halfmoon::check_ess()` on `wt_ate(mods)`, before relying on the standard
#' errors.
#'
#' A record built without `.sampling_weights` is stacked with no sampling
#' weights. A model in it fit with case weights that vary is refused with an
#' error of class `propensity_sampling_weights_model_error`: build the record
#' with those weights as `.sampling_weights`, and fit every model with them.
#' Case weights that are the same for every row change no coefficient, and on a
#' record with censoring models, `ipw()` sets them aside.
#'
#' On a record with no censoring models, `ipw()` is called on the treatment
#' model, which reads that model's case weights as the sampling weights,
#' whatever sampling weights the record holds. Outcome weights built from the
#' record, such as `wt_ate(mods)`, then match the ones `ipw()` rebuilds only
#' when the record's sampling weights equal those case weights, with weights
#' that are absent counted as 1. Otherwise the call is refused with an error
#' of class `propensity_ipw_weights_mismatch_error`. This happens for case
#' weights that are the same for every row but not 1 on a record without
#' sampling weights, for sampling weights that are a multiple of the case
#' weights other than 1, and for sampling weights that are the same for every
#' row but not 1 with a treatment model fit without case weights. `ipw()`
#' accepts all three on a record with censoring models.
#'
#' The outcome model must be fit to the uncensored units, in one of three
#' ways: to the record's data with the outcome missing for the censored units,
#' so that the fit drops them; to every unit with the censored units at weight
#' 0; or with `subset =` to the uncensored units. The record says which units
#' were censored. The outcome model's weights must be the ones built from the
#' record for the estimand, such as `wt_ate(mods)`. `ipw()` rebuilds the
#' weights from the models and compares them, so weights from another record
#' are refused with an error of class `propensity_ipw_weights_mismatch_error`.
#' The estimand is read from the weights when one is recorded on them. Plain
#' numeric weights record none, so `estimand` must be supplied with them, or
#' the call is refused with an error of class `propensity_ipw_estimand_error`.
#'
#' The stacked system is built over every unit the treatment model was fit
#' to, censored units included. The treatment model's equations and the
#' counterfactual means run over all of them, since the target population is
#' every unit. The outcome model's equations are weighted by the treatment
#' weights times the censoring factor, which is rebuilt from the censoring
#' models' coefficients and is 0 for a censored unit. Each censoring model adds
#' its own score over the units at risk in its interval. With sampling weights,
#' every block is multiplied by them once. A censoring probability of exactly 1
#' for a unit that remained uncensored in that interval leaves its weight
#' undefined, and is refused with an error of class
#' `propensity_ipw_censoring_separation_error`.
#'
#' The result holds the censoring models in a `censoring_mods` element, a list
#' named by interval, each model carrying its block of the stacked covariance,
#' so that [stats::vcov()] on it reports that block. [generics::glance()]
#' reports the number of units in the stacked system as `n_units` and the
#' number censored as `n_censored`, and [generics::augment()] returns the rows
#' the outcome model was fit to, which include the censored units when the
#' outcome model kept them at weight 0. A record with no censoring models gives
#' the result of `ipw()` on its treatment model.
#'
#' @name ipw-methods
#' @exportS3Method causalgenerics::ipw wt_models
ipw.wt_models <- function(
  wt_mod,
  outcome_mod,
  ...,
  .data = NULL,
  .by = NULL,
  estimand = NULL,
  ps_link = NULL,
  conf_level = 0.95,
  se_method = c("mestimation", "linearization", "robust"),
  .focal_level = NULL,
  effects = c("marginal", "conditional")
) {
  rlang::check_dots_empty()
  .by <- rlang::enquo(.by)
  se_method <- rlang::arg_match(se_method)
  # Read before `arg_match()` resolves the default, as `ipw.lm()` reads it. For
  # a continuous treatment that enters the outcome model through several
  # columns, `ipw.lm()` records the conditional reading and announces it only
  # when no reading was named, so whether one was named is passed on.
  effects_named <- !missing(effects) && length(effects) == 1L
  effects <- rlang::arg_match(effects)
  assert_class(outcome_mod, c("glm", "lm"))

  check_ipw_wt_models_data(wt_mod, .data)
  check_ipw_wt_models_method(se_method)
  check_ipw_wt_models_mixed(wt_mod)
  check_ipw_wt_models_offset(wt_mod)
  check_ipw_wt_models_unweighted(wt_mod)
  check_ipw_wt_models_focal_level(wt_mod, .focal_level)
  check_ipw_wt_models_columns(wt_mod, outcome_mod)

  treatment <- wt_mod$treatment
  type <- wt_mod$treatment_type
  if (length(wt_mod$censoring) == 0) {
    # The readings are passed on as they were named, so that a method reading
    # whether one was named reads the same answer.
    readings <- if (effects_named) effects else c("marginal", "conditional")
    if (identical(type, "categorical")) {
      return(ipw(
        treatment,
        outcome_mod,
        .data = wt_mod$data,
        .by = !!.by,
        estimand = estimand,
        ps_link = ps_link,
        conf_level = conf_level,
        se_method = se_method,
        .focal_level = .focal_level,
        effects = readings
      ))
    }
    return(ipw(
      treatment,
      outcome_mod,
      .data = wt_mod$data,
      .by = !!.by,
      estimand = estimand,
      ps_link = ps_link,
      conf_level = conf_level,
      se_method = se_method,
      effects = readings
    ))
  }

  if (identical(type, "continuous")) {
    check_ipw_by_exposure(.by)
    return(ipw_continuous_estimate(
      treatment,
      outcome_mod,
      .data = wt_mod$data,
      estimand = estimand,
      ps_link = ps_link,
      conf_level = conf_level,
      se_method = se_method,
      effects = if (effects_named) effects,
      record = wt_mod
    ))
  }

  censoring <- ipw_wt_models_route(wt_mod)
  if (identical(type, "binary")) {
    # The guards `ipw.glm()` runs on a binary treatment model and on the
    # weights that fit the outcome model, in the same order.
    check_ipw_model_family(treatment)
    check_ipw_ps_convergence(treatment)
    if (!is.null(ps_link)) {
      lifecycle::deprecate_warn(
        "0.2.0",
        "ipw(ps_link)",
        details = "The link is always read from `wt_mod`, so `ps_link` can \\
        be dropped."
      )
    }
    wts <- extract_weights(outcome_mod)
    check_ipw_weights(wts)
    check_ipw_binary_focal(
      wts,
      treatment,
      .data = wt_mod$data,
      estimand = estimand
    )
    check_ipw_stabilizer_coverage(wts, outcome_mod)
    check_ipw_outcome_convergence(outcome_mod, wts)

    spec <- ipw_spec_binary(
      treatment,
      outcome_mod,
      .data = wt_mod$data,
      estimand = estimand,
      ps_link = ps_link,
      .by = .by,
      censoring = censoring
    )
  } else {
    # The guards `ipw.multinom()` runs on a categorical treatment model and on
    # the weights that fit the outcome model, in the same order.
    check_ipw_ps_link_absent(ps_link, "multinomial")
    check_multinom_response(treatment, arg = "wt_mod")
    check_ipw_multinom_levels(treatment)
    wts <- extract_weights(outcome_mod)
    check_ipw_weights(wts)
    check_ipw_stabilizer_coverage(wts, outcome_mod)
    check_ipw_outcome_convergence(outcome_mod, wts)

    spec <- ipw_spec_categorical(
      treatment,
      outcome_mod,
      .data = wt_mod$data,
      estimand = estimand,
      .focal_level = .focal_level,
      .by = .by,
      censoring = censoring
    )
  }
  spec <- ipw_wt_models_spec(spec, wt_mod)
  check_ipw_censoring_separation(spec)

  fit <- ipw_mestimation(spec, conf_level = conf_level)
  components <- ipw_component_models(treatment, outcome_mod, fit)
  result <- new_ipw(
    estimand = spec$estimand_label,
    wt_mod = components$wt_mod,
    outcome_mod = components$outcome_mod,
    estimates = fit$estimates,
    se_method = "mestimation",
    fit = fit$fit,
    effects = effects
  )
  result <- ipw_censoring_result(result, censoring, spec$censoring$kept)
  result$censoring_mods <- ipw_censoring_models(wt_mod, fit$censoring_vcov)
  result
}

# The record's data is the data every model was fit to, so a `.data` argument
# can only repeat it.
check_ipw_wt_models_data <- function(x, .data, call = rlang::caller_env()) {
  if (is.null(.data) || identical(.data, x$data)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} reads {.arg .data} from the {.cls wt_models} record, so a \\
      different {.arg .data} cannot be supplied.",
      x = "The {.arg .data} supplied is not identical to the data the record \\
      holds.",
      i = "Leave {.arg .data} out, or record the data the models were fit to \\
      with {.fun wt_models}."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

check_ipw_wt_models_method <- function(se_method, call = rlang::caller_env()) {
  if (identical(se_method, "mestimation")) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} does not support {.val {se_method}} standard errors for a \\
      {.cls wt_models} record.",
      x = "The {se_method} method has no influence functions for the \\
      censoring models, so its standard errors cannot account for estimating \\
      them.",
      i = "Use {.code se_method = \"mestimation\"}."
    ),
    error_class = "propensity_ipw_se_method_unavailable_error",
    call = call
  )
}

# A mixed model's coefficients are not the root of any score the stacked system
# writes, since its random effects are predicted rather than estimated by one.
check_ipw_wt_models_mixed <- function(x, call = rlang::caller_env()) {
  models <- c(list(x$treatment), x$censoring)
  labels <- c(
    "the treatment model",
    paste0(
      "the censoring model for interval \"",
      x$censoring_names,
      "\"",
      recycle0 = TRUE
    )
  )
  mixed <- vapply(models, inherits, logical(1), what = "merMod")
  if (!any(mixed)) {
    return(invisible(TRUE))
  }

  which_models <- labels[mixed]
  abort(
    c(
      "{.fun ipw} cannot stack a {.cls glmerMod} model from a {.cls wt_models} \\
      record.",
      x = "In the record, {which_models} {?is a mixed model/are mixed \\
      models}.",
      i = "The stacked estimating equations have no score for the random \\
      effects, so the standard errors cannot account for them.",
      i = "Refit the model with {.fun glm}, with the cluster as a fixed \\
      effect or with the cluster means of its covariates (a Mundlak model), \\
      or estimate the standard errors with a cluster bootstrap."
    ),
    error_class = "propensity_ipw_se_method_unavailable_error",
    call = call
  )
}

# The stacked system rebuilds each censoring model's probabilities from its
# coefficients and its design alone, so a model fit with an offset would be
# read as some other model, and its weights would not match the ones built from
# the record.
check_ipw_wt_models_offset <- function(x, call = rlang::caller_env()) {
  offset <- vapply(
    x$censoring,
    function(model) {
      !is.null(attr(stats::terms(model), "offset")) ||
        !is.null(stats::model.offset(stats::model.frame(model)))
    },
    logical(1)
  )
  if (!any(offset)) {
    return(invisible(TRUE))
  }

  intervals <- x$censoring_names[offset]
  abort(
    c(
      "{.fun ipw} cannot stack a censoring model fit with an offset.",
      x = "In the record, the censoring model{?s} for interval{?s} \\
      {.val {intervals}} {?was/were} fit with an offset.",
      i = "The stacked estimating equations rebuild each censoring model's \\
      probabilities from its coefficients and covariates, without the offset.",
      i = "Refit each such model without the offset, such as with the \\
      offset's variable as a covariate."
    ),
    error_class = "propensity_ipw_offset_error",
    call = call
  )
}

# A record built without `.sampling_weights` is stacked with no sampling
# weights, so no model's equations are read with case weights, and a model fit
# with case weights that vary between rows has coefficients those equations do
# not have as their root. Case weights that are the same for every row weight
# no row more than another and leave the coefficients as they are, so they are
# accepted. On a record with censoring models, `ipw_wt_models_spec()` sets them
# aside; a record with none goes to `ipw()` on its treatment model, which reads
# that model's case weights as sampling weights.
check_ipw_wt_models_unweighted <- function(x, call = rlang::caller_env()) {
  if (!is.null(x$sampling_weights)) {
    return(invisible(TRUE))
  }

  models <- c(list(x$treatment), x$censoring)
  labels <- c(
    "the treatment model",
    paste0(
      "the censoring model for interval \"",
      x$censoring_names,
      "\"",
      recycle0 = TRUE
    )
  )
  varying <- vapply(
    models,
    function(model) {
      prior <- wt_models_prior_weights(model)
      length(prior) > 0 &&
        !sampling_weights_proportional(prior, rep(1, length(prior)))
    },
    logical(1)
  )
  if (!any(varying)) {
    return(invisible(TRUE))
  }

  which_models <- labels[varying]
  abort(
    c(
      "{.fun ipw} cannot stack a model fit with case weights that vary unless \\
      the {.cls wt_models} record holds them as {.arg .sampling_weights}.",
      x = "In the record, {which_models} {?was/were} fit with case weights \\
      that vary, and the record has no {.arg .sampling_weights}.",
      i = "Pass the case weights to {.fun wt_models} as \\
      {.arg .sampling_weights}, and fit every model with them."
    ),
    error_class = c(
      "propensity_sampling_weights_model_error",
      "propensity_sampling_weights_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

# `.focal_level` names a level of a categorical treatment. A binary treatment's
# focal level is read from the weights, and a continuous one has none.
check_ipw_wt_models_focal_level <- function(
  x,
  .focal_level,
  call = rlang::caller_env()
) {
  if (is.null(.focal_level) || identical(x$treatment_type, "categorical")) {
    return(invisible(TRUE))
  }

  type <- x$treatment_type
  abort(
    c(
      "{.arg .focal_level} applies only to a {.cls wt_models} record of a \\
      categorical treatment.",
      x = "The record holds a model of a {type} treatment.",
      i = if (identical(type, "binary")) {
        "The focal level of a binary treatment is read from the weights the \\
        outcome model was fit with. Build them with {.arg .focal_level}, such \\
        as {.code wt_att(mods, .focal_level = 1)}, and leave it out here."
      } else {
        "A continuous treatment has no focal level. Leave {.arg .focal_level} \\
        out."
      }
    ),
    error_class = "propensity_focal_level_error",
    call = call
  )
}

# `ipw()` reads the outcome model's columns from the record's data, which need
# not be the data frame the outcome model was fit to, so a column missing from
# it is reported against the record rather than against `.data`.
check_ipw_wt_models_columns <- function(
  x,
  outcome_mod,
  call = rlang::caller_env()
) {
  required <- unique(c(
    fmla_extract_left_vars(outcome_mod),
    ipw_model_covariates(outcome_mod)
  ))
  missing <- setdiff(required, names(x$data))
  if (!length(missing)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "The data in the {.cls wt_models} record must hold every column \\
      {.arg outcome_mod} reads.",
      x = "The record's data is missing the {.val {missing}} column{?s}.",
      i = "{.fun ipw} reads the data from the record. Fit {.arg outcome_mod} \\
      to the data the record holds, or build the record with \\
      {.fun wt_models} from a data frame that holds every column \\
      {.arg outcome_mod} reads."
    ),
    error_class = "propensity_columns_exist_error",
    call = call
  )
}

# The censoring route a record describes, in the shape the known-censoring
# route reads: which of the units the treatment model was fit to were censored,
# and their censoring factor at the fitted censoring models. The factor read
# here places the outcome model's rows and seeds nothing; the stacked system
# rebuilds it from the censoring models' coefficients.
ipw_wt_models_route <- function(x) {
  rows <- wt_models_rows(x)
  factor <- vctrs::vec_data(wt_models_censoring_weights(x))[rows]
  list(
    record = new_censoring_meta(
      censored = !is.na(x$censored_in[rows]),
      factor = factor,
      stabilized = FALSE,
      intervals = length(x$censoring)
    ),
    label_censoring = "uncensored",
    data_supplied = TRUE,
    stacked = TRUE
  )
}

# The spec of a treatment on the censoring route, with the record's
# sampling weights and one block per censoring model: the design rebuilt from
# the record's data over the units at risk in its interval, the indicator it
# was fit to, its link and coefficients, and which units are at risk. A
# coefficient the fit dropped as aliased leaves the fitted probabilities as
# they are, so its column is left out of the block.
ipw_wt_models_spec <- function(spec, x, call = rlang::caller_env()) {
  rows <- wt_models_rows(x)
  if (sum(rows) != spec$n) {
    abort(
      "The stacked system and the record describe different units.",
      error_class = "propensity_internal_error",
      .internal = TRUE,
      call = call
    )
  }

  # The sampling weights are the record's own. The spec builders read a
  # treatment model's case weights as sampling weights, so on a record without
  # them, where the treatment model's case weights can only be the same for
  # every row, those are set aside.
  s <- x$sampling_weights
  if (!is.null(s)) {
    s <- s[rows]
    spec$sampling_weights <- if (!all(s == 1)) s
  } else {
    spec$sampling_weights <- NULL
  }
  s <- spec$sampling_weights

  data_n <- x$data[rows, , drop = FALSE]
  models <- lapply(seq_along(x$censoring), function(k) {
    model <- x$censoring[[k]]
    at_risk <- x$at_risk[rows, k]
    data_k <- data_n[at_risk, , drop = FALSE]
    coefs <- stats::coef(model)
    identified <- !is.na(coefs)
    X <- ipw_rebuild_design(
      model,
      stats::delete.response(stats::terms(model)),
      data_k,
      call = call
    )
    indicator <- wt_models_indicator(
      model,
      x$censoring_names[[k]],
      data_k,
      call = call
    )

    list(
      X = X[, identified, drop = FALSE],
      y = as.double(indicator$censored),
      link = model$family$link,
      coefs = coefs[identified],
      at_risk = at_risk,
      weights = if (!is.null(s)) s[at_risk]
    )
  })
  names(models) <- x$censoring_names

  spec$censoring$models <- models
  spec
}

# The coefficients of each censoring model within theta. Their blocks are
# appended after every other block (see `ipw_censoring_layout()`), so they are
# the last entries, in interval order.
ipw_censoring_theta <- function(censoring, theta) {
  widths <- vapply(censoring$models, function(m) length(m$coefs), integer(1))
  ends <- length(theta) - sum(widths) + cumsum(widths)
  lapply(seq_along(widths), function(k) {
    theta[ends[[k]] - widths[[k]] + seq_len(widths[[k]])]
  })
}

# The censoring factor at a value of theta: over the intervals a unit was at
# risk in, the product of the reciprocal of its probability of remaining
# uncensored, and 0 for a unit censored in any interval.
ipw_censoring_factor_at <- function(censoring, theta) {
  gammas <- ipw_censoring_theta(censoring, theta)
  factor <- rep(1, length(censoring$censored))
  for (k in seq_along(censoring$models)) {
    model <- censoring$models[[k]]
    p <- ipw_inv_link(model$link)(as.vector(model$X %*% gammas[[k]]))
    factor[model$at_risk] <- factor[model$at_risk] / (1 - p)
  }
  factor[censoring$censored] <- 0
  factor
}

# The layout with one block per censoring model appended after every other
# block, so that no other block's position moves. Each is seeded at its
# model's fitted coefficients.
ipw_censoring_layout <- function(spec, layout) {
  models <- spec$censoring$models
  if (is.null(models)) {
    return(layout)
  }

  pos <- length(layout$init)
  blocks <- vector("list", length(models))
  for (k in seq_along(models)) {
    blocks[[k]] <- pos + seq_along(models[[k]]$coefs)
    pos <- pos + length(models[[k]]$coefs)
  }
  layout$idx$censoring <- unlist(blocks)
  layout$censoring <- blocks
  layout$init <- c(
    layout$init,
    unlist(lapply(unname(models), function(m) m$coefs))
  )
  layout
}

# The stacked equations with the score of each censoring model appended: the
# binomial score of its fit over the units at risk in its interval, weighted by
# the sampling weights, and 0 for every other unit.
ipw_censoring_psi <- function(psi, spec) {
  censoring <- spec$censoring
  if (is.null(censoring$models)) {
    return(psi)
  }

  n <- spec$n
  sw <- spec$sampling_weights
  models <- censoring$models

  function(theta) {
    gammas <- ipw_censoring_theta(censoring, theta)
    rows <- lapply(seq_along(models), function(k) {
      model <- models[[k]]
      block <- matrix(0, nrow = length(gammas[[k]]), ncol = n)
      block[, model$at_risk] <- deli::ee_glm(
        gammas[[k]],
        X = model$X,
        y = model$y,
        distribution = "binomial",
        link = model$link,
        weights = model$weights
      )
      ipw_sampled_rows(block, sw)
    })

    rbind(psi(theta), do.call(rbind, rows))
  }
}

# Each censoring model's block of the stacked covariance, or `NULL` off the
# `wt_models()` route.
ipw_censoring_vcov <- function(vc, layout) {
  if (is.null(layout$censoring)) {
    return(NULL)
  }

  lapply(layout$censoring, function(idx) {
    ipw_vcov_block(vc, idx, names(layout$init)[idx])
  })
}

# The censoring models of a record, each carrying its block of the stacked
# covariance, named by interval.
ipw_censoring_models <- function(x, vcovs) {
  models <- lapply(seq_along(x$censoring), function(k) {
    new_ipw_model(x$censoring[[k]], vcovs[[k]])
  })
  names(models) <- x$censoring_names
  models
}

# A censoring probability of exactly 1 for a unit that remained uncensored in
# its interval makes the unit's weight infinite, the censoring counterpart of
# the separation `check_ipw_ps_separation()` refuses.
check_ipw_censoring_separation <- function(spec, call = rlang::caller_env()) {
  models <- spec$censoring$models
  saturated <- vapply(
    models,
    function(model) {
      p <- ipw_inv_link(model$link)(as.vector(model$X %*% model$coefs))
      sum(p == 1 & model$y == 0)
    },
    integer(1)
  )
  if (!any(saturated > 0)) {
    return(invisible(TRUE))
  }

  intervals <- names(models)[saturated > 0]
  n_saturated <- sum(saturated)
  abort(
    c(
      "Each censoring model must give every unit that remained uncensored a \\
      probability of remaining uncensored above 0.",
      x = "Rebuilding the censoring probabilities gives a probability of \\
      exactly 1 for {n_saturated} unit{?s} that remained uncensored, whose \\
      weight{?s} {?is/are} then undefined.",
      x = "The saturated probabilities are in interval{?s} {.val {intervals}}.",
      i = "This is usually separation: some covariate pattern predicts \\
      censoring without error. Check the censoring model for a covariate that \\
      separates, and drop, combine, or penalize it."
    ),
    error_class = c(
      "propensity_ipw_censoring_separation_error",
      "propensity_ipw_separation_error"
    ),
    call = call
  )
}
