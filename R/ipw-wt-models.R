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
check_censoring_estimand <- function(
  wts,
  estimand,
  call = rlang::caller_env()
) {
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
ipw_extract_censored_design <- function(
  ps_mod,
  outcome_mod,
  .data,
  exposure_name,
  exposure_type,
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
  check_ipw_exposure_rebuild(
    outcome_mod,
    exposure_name,
    exposure,
    data_n,
    rebuilt = TRUE,
    call = call
  )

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
    data_n,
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

# The marginal means predict over every unit, so a covariate the outcome model
# reads has to be known for the censored units too.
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
      "Every covariate {.arg outcome_mod} reads must be known for every unit \\
      {.arg wt_mod} was fit to.",
      x = "{.val {incomplete}} {?is/are} missing for {n_rows} unit{?s}.",
      i = "The counterfactual means are averaged over every unit, censored \\
      units included, so the outcome model's predictions are needed for each \\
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
# outcome. Row names renumbered after the treatment model dropped rows, as a
# tibble renumbers them, can name rows of `.data` that are not the ones the fit
# kept.
#
# Either way the units the model dropped have to be censored, and it has to
# drop every censored unit or none. A trimmed censoring score is the exception:
# the units its trim set aside have no weight, so a fit drops them, while it
# can keep the other censored units at weight 0.
ipw_censoring_kept_rows <- function(
  outcome_frame,
  data_n,
  censored,
  outcome,
  trimmed = FALSE,
  call = rlang::caller_env()
) {
  n <- nrow(data_n)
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
  positions <- match(rownames(outcome_frame), rownames(data_n))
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
# would otherwise carry into the rows. On this route the factor is fixed, so
# `theta` is not read.
ipw_censoring_factor <- function(spec, theta, w) {
  censoring <- spec$censoring
  if (is.null(censoring)) {
    return(w)
  }

  out <- w * censoring$factor
  out[censoring$factor == 0] <- 0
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
# after everything that could refuse the call has passed.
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

# The refusal of censoring weights on an exposure type this route does not
# read yet.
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
      i = "Weights with a censoring factor are read for a binary or a \\
      categorical exposure."
    ),
    error_class = "propensity_ipw_censoring_exposure_error",
    call = call
  )
}
