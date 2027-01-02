# The rows two fits, or a fit and a data frame, describe ----------------------

# A propensity score model and an outcome model are read together unit by
# unit: the weights the outcome model was fit with are read against the scores
# the propensity score model fitted, and every design rebuilt from `.data` is
# read against the coefficients the fits estimated. Nothing about either fit
# says which unit each of its rows is, so two fits to the same units in another
# order, or a `.data` in an order neither fit was made to, pair one unit's
# score with another unit's outcome and report an estimate of nothing. The
# checks here compare the values the fits and the frame hold in common, row by
# row, which is the one record of the units every one of them keeps.
#
# They are written for any estimator that reads a weight model and an outcome
# model together, and each caller names the condition class its own users are
# told about.

# Which rows of two columns hold different values, read as they are, with no
# allowance for a recoding. Numbers are compared to a relative tolerance rather
# than exactly, since a round trip through text can move a value by a few units
# in its last place without making it another unit's. The tolerance is read
# against each value's own magnitude, so that a covariate near 1e9 is told
# apart from its neighbors, but never against less than a hundredth of the
# column's largest magnitude: a column derived from the round-tripped values,
# such as a `poly()` or `ns()` basis or `log(w)` for `w` near 1, carries
# rounding on the scale of the column into entries near zero. `scale` is a
# further floor for each row, for values that are sums of terms larger than
# themselves. Dates, date-times, and time differences are compared as the
# numbers they hold. Anything else is compared as the text it prints as, which
# reads a factor by its levels rather than by its integer codes. Matrix
# columns, such as a `poly()` term's, differ in a row where any of their
# columns does. A missing value matches only another missing value.
rows_values_differ <- function(x, y, tolerance = 1e-10, scale = NULL) {
  n <- NROW(x)
  if (!identical(NROW(y), n)) {
    return(rep(TRUE, max(n, NROW(y))))
  }

  if (is.matrix(x) || is.matrix(y)) {
    x <- as.matrix(x)
    y <- as.matrix(y)
    if (!identical(ncol(x), ncol(y))) {
      return(rep(TRUE, n))
    }
    differs <- rep(FALSE, n)
    for (j in seq_len(ncol(x))) {
      differs <- differs | rows_values_differ(x[, j], y[, j], tolerance)
    }
    return(differs)
  }

  if (!is.atomic(x) || !is.atomic(y)) {
    return(rep(FALSE, n))
  }

  x <- rows_as_number(x)
  y <- rows_as_number(y)
  if (is.double(x) && is.double(y)) {
    present <- !is.na(x) & !is.na(y)
    magnitude <- pmax(abs(x), abs(y))
    column_floor <- if (any(present)) 1e-2 * max(magnitude[present]) else 0
    floor <- pmax(magnitude, column_floor)
    if (!is.null(scale)) {
      floor <- pmax(floor, scale)
    }
    far <- rep(FALSE, n)
    far[present] <- abs(x[present] - y[present]) > tolerance * floor[present]
    return(far | xor(is.na(x), is.na(y)))
  }

  x <- as.character(x)
  y <- as.character(y)
  present <- !is.na(x) & !is.na(y)
  differs <- xor(is.na(x), is.na(y))
  differs[present] <- x[present] != y[present]
  differs
}

# A column as the numbers it holds where it holds numbers: numeric and logical
# vectors, dates, date-times, and time differences. Anything else is returned
# as it is, to be compared as text.
rows_as_number <- function(x) {
  if (inherits(x, "POSIXlt")) {
    x <- as.POSIXct(x)
  }
  if (
    is.numeric(x) ||
      is.logical(x) ||
      inherits(x, c("Date", "POSIXct", "difftime"))
  ) {
    return(as.double(unclass(x)))
  }
  x
}

# Whether two columns that differ in value are one covariate under two codings.
# A model reads a covariate however it is coded, so a recoding changes no unit:
# numbers that are a strictly monotone function of each other, in the same or
# exactly the reverse order with ties in the same rows, such as a covariate
# centered or rescaled in one fit, or values that pair one to one, each value
# of one column with a single value of the other and the reverse, such as a
# factor relabeled. A one-to-one pairing says something only where values
# repeat: every pairing of distinct values is one to one, including a
# shuffled identifier, so it is read only where the distinct values number at
# most half the rows. Missing values have to sit in the same rows.
rows_recoded <- function(x, y) {
  if (is.matrix(x) || is.matrix(y)) {
    x <- as.matrix(x)
    y <- as.matrix(y)
    if (!identical(ncol(x), ncol(y))) {
      return(FALSE)
    }
    return(all(vapply(
      seq_len(ncol(x)),
      function(j) {
        !any(rows_values_differ(x[, j], y[, j])) ||
          rows_recoded(x[, j], y[, j])
      },
      logical(1)
    )))
  }

  if (!is.atomic(x) || !is.atomic(y) || !identical(length(x), length(y))) {
    return(FALSE)
  }
  x <- rows_as_number(x)
  y <- rows_as_number(y)
  if (!identical(is.na(x), is.na(y))) {
    return(FALSE)
  }
  present <- !is.na(x)
  x <- x[present]
  y <- y[present]
  if (length(x) == 0) {
    return(TRUE)
  }

  if (is.double(x) && is.double(y)) {
    rank_x <- rank(x, ties.method = "min")
    if (
      identical(rank_x, rank(y, ties.method = "min")) ||
        identical(rank_x, rank(-y, ties.method = "min"))
    ) {
      return(TRUE)
    }
  }

  rows_one_to_one(x, y)
}

# Whether the values of two columns pair one to one, read only where values
# repeat, as `rows_recoded()` describes.
rows_one_to_one <- function(x, y) {
  x <- as.character(x)
  y <- as.character(y)
  if (length(unique(x[!is.na(x)])) > sum(!is.na(x)) / 2) {
    return(FALSE)
  }
  pairs <- unique(data.frame(x = x, y = y))
  !anyDuplicated(pairs$x) && !anyDuplicated(pairs$y)
}

# Whether two columns that differ in value are one exposure, or one outcome,
# under two codings every binary route reads alike. M-estimation writes each
# level as the outcome model holds it, but the linearization and the robust
# diagnostic predict at the propensity score model's values, so a coding only
# the first reads right, such as 1 and 2 against 0 and 1, is no recoding here.
# What is read alike is the same levels under other labels in the same order,
# such as a factor against a logical, and a two-level factor, character, or
# logical column against the 0 and 1 that indicate its second level, which is
# the coding a binary fit gives it. Missing values have to sit in the same
# rows.
rows_same_coding <- function(x, y) {
  if (!is.atomic(x) || !is.atomic(y) || !identical(length(x), length(y))) {
    return(FALSE)
  }
  if (!identical(is.na(x), is.na(y))) {
    return(FALSE)
  }
  present <- !is.na(x)
  x <- x[present]
  y <- y[present]

  x_codes <- rows_level_codes(x)
  y_codes <- rows_level_codes(y)
  if (!is.null(x_codes) && !is.null(y_codes)) {
    return(identical(x_codes, y_codes))
  }
  if (!is.null(x_codes) && is.numeric(y)) {
    return(rows_is_focal_indicator(x_codes, y))
  }
  if (!is.null(y_codes) && is.numeric(x)) {
    return(rows_is_focal_indicator(y_codes, x))
  }
  FALSE
}

# Which rows of two labeled columns sit at different positions among their
# levels, for an exposure whose values compare alike as text but whose levels
# are in another order in each fit, such as a factor on "trt" and "ctl" against
# the same labels in the other order. Text alone reads the two as the same
# values, and the counterfactual designs would then read each arm under the
# other's coding. A column without levels to read differs nowhere here; a
# missing value differs from a present one.
rows_codes_differ <- function(x, y) {
  x_codes <- rows_level_codes(x)
  y_codes <- rows_level_codes(y)
  if (
    is.null(x_codes) ||
      is.null(y_codes) ||
      !identical(length(x_codes), length(y_codes))
  ) {
    return(rep(FALSE, NROW(x)))
  }
  missing_x <- is.na(x_codes)
  missing_y <- is.na(y_codes)
  xor(missing_x, missing_y) |
    (!missing_x & !missing_y & x_codes != y_codes)
}

# The position of each value among a labeled column's levels: a factor's own
# order, `FALSE` before `TRUE`, and the sorted values of a character vector.
# A numeric column has no levels to read and gives `NULL`. A factor's positions
# are counted among the levels it uses, as `droplevels()` would count them, but
# read off its codes, since a factor class of another package can object to
# having its levels dropped.
rows_level_codes <- function(x) {
  if (is.factor(x)) {
    codes <- as.integer(unclass(x))
    return(match(codes, sort(unique(codes))))
  }
  if (is.logical(x)) {
    return(as.integer(x) + 1L)
  }
  if (is.character(x)) {
    return(match(x, sort(unique(x))))
  }
  NULL
}

rows_is_focal_indicator <- function(codes, indicator) {
  length(unique(codes)) <= 2 &&
    all(indicator %in% c(0, 1)) &&
    identical(as.double(codes == 2L), as.double(indicator))
}

# Whether two fits made to the same number of rows hold the same units in the
# same order, read from the variables both model frames hold, the exposure
# among them. A covariate may be coded another way in each fit, as
# `rows_recoded()` describes; the exposure, the weight model's response, is
# paired level by level as `rows_exposure_pairing()` describes, unless
# `exposure_type` says the route reads it as a dose. A name in parentheses is
# a column the frame adds itself, such as `(weights)`, rather than a variable
# either model reads. Fits to different numbers of rows are left to the checks
# that report the counts, and a fit whose frame cannot be rebuilt to the check
# that reports that. `wt_frame` is the weight model's frame where the caller
# already rebuilt it, for a fit that keeps none and would otherwise be
# evaluated again.
check_model_rows <- function(
  wt_mod,
  outcome_mod,
  error_class,
  exposure_type,
  wt_frame = NULL,
  call = rlang::caller_env()
) {
  exposure_type <- rlang::arg_match0(
    exposure_type,
    c("binary", "categorical", "continuous")
  )
  n_wt <- NROW(wt_mod$fitted.values)
  n_fit <- ipw_fit_rows(wt_mod)
  n_out <- NROW(outcome_mod$fitted.values)
  if (!identical(n_wt, n_out)) {
    return(invisible(TRUE))
  }

  frames <- tryCatch(
    list(
      wt = if (is.null(wt_frame)) stats::model.frame(wt_mod) else wt_frame,
      outcome = stats::model.frame(outcome_mod)
    ),
    error = function(e) NULL
  )
  if (is.null(frames) || !identical(nrow(frames$wt), nrow(frames$outcome))) {
    return(invisible(TRUE))
  }

  exposure <- names(frames$wt)[[1]]
  shared <- intersect(names(frames$wt), names(frames$outcome))
  shared <- shared[!startsWith(shared, "(")]

  for (column in shared) {
    x <- frames$wt[[column]]
    y <- frames$outcome[[column]]
    if (identical(column, exposure)) {
      x <- rows_as_column(x)
      y <- rows_as_column(y)
    }
    # A dose has no levels to pair, so it is the same exposure on its values
    # alone, as a covariate would be without the recodings. Only the
    # continuous route reads its exposure as a dose; a binary or categorical
    # exposure coded as numbers is paired level by level whatever its values.
    if (identical(column, exposure) && identical(exposure_type, "continuous")) {
      differs <- rows_values_differ(x, y)
      if (!any(differs) || rows_same_coding(x, y)) {
        next
      }
      abort_model_rows_differ(
        column,
        n_wt,
        sum(differs),
        is_exposure = TRUE,
        error_class = error_class,
        n_fit = n_fit,
        route = exposure_type,
        call = call
      )
    }
    if (identical(column, exposure)) {
      pairing <- rows_exposure_pairing(x, y)
      if (pairing$accepted) {
        next
      }
      abort_model_rows_differ(
        column,
        n_wt,
        pairing$n_differ,
        is_exposure = TRUE,
        error_class = error_class,
        n_fit = n_fit,
        problem = pairing$problem,
        route = exposure_type,
        call = call
      )
    }

    differs <- rows_values_differ(x, y)
    if (!any(differs) || rows_recoded(x, y)) {
      next
    }

    abort_model_rows_differ(
      column,
      n_wt,
      sum(differs),
      is_exposure = FALSE,
      error_class = error_class,
      n_fit = n_fit,
      call = call
    )
  }

  invisible(TRUE)
}

# The refusal for two fits whose shared column differs in some rows, on terms
# the column decides: the exposure is held to the codings `rows_same_coding()`
# describes and any other column to those `rows_recoded()` describes.
# `data_supplied` says the exposure compared is the one `.data` holds as the
# propensity score model codes it, which the outcome model's frame could not
# replace, so the remedy is the refit. `problem`, from
# `rows_exposure_pairing()`, says how the exposure's rows failed to pair,
# which a count of the rows that differ does not, and is read with `column`
# in scope. `route` names the recodings that route refuses: a dose on the
# continuous route, and on the joint route fewer than on the binary one, since
# it reads a treatment only through its designs. `n_fit` is the number of
# units `wt_mod` was fit to, more than the `n` compared where the units alone
# in their level of a factor were left out of it (see `ipw_fit_rows()`).
abort_model_rows_differ <- function(
  column,
  n,
  n_differ,
  is_exposure,
  error_class,
  data_supplied = FALSE,
  problem = NULL,
  route = c("binary", "categorical", "continuous", "joint"),
  n_fit = n,
  call = rlang::caller_env()
) {
  route <- rlang::arg_match(route)
  differ <- if (n_differ > 0 && n_fit > n) {
    n_alone <- n_fit - n
    c(
      x = "{.arg wt_mod} was fit to {n_fit} observations, {n} without the \\
      {cli::qty(n_alone)}unit{?s} alone in {?its/their} level of a factor, \\
      and {.arg outcome_mod} to {n}.",
      x = "{.val {column}} differs between them in {n_differ} of those rows."
    )
  } else if (n_differ > 0) {
    c(
      x = "Both were fit to {n} observations, but {.val {column}} \\
      differs between them in {n_differ} of those rows."
    )
  }
  if (!is.null(problem)) {
    differ <- c(differ, x = problem)
  }
  usual <- "The usual causes are rows sorted differently or a different sample \\
    of the same size."
  hint <- if (!is_exposure) {
    paste(
      "The two fits must hold the same units in the same order.",
      usual,
      "Another is a variable recoded in one fit in a way that is not one to \\
      one."
    )
  } else if (identical(route, "joint")) {
    paste(
      "The two fits must hold the same units in the same order, with each \\
      treatment coded so that each of its levels holds one value of its own \\
      in the outcome model.",
      usual,
      "Another is a treatment recoded in one fit, so that a level holds two \\
      values in the outcome model or labels stand for other levels in each \\
      fit."
    )
  } else {
    paste(
      "The two fits must hold the same units in the same order, with the \\
      exposure coded the same way.",
      usual,
      if (identical(route, "continuous")) {
        "Another is a dose transformed in one fit, such as one centered or \\
        rescaled."
      } else if (data_supplied) {
        "Another is an exposure recoded in one fit, such as 1 and 2 against 0 \\
        and 1 or labels that stand for other arms in each fit."
      } else {
        "Another is an exposure recoded in one fit, such as 1 and 2 against 0 \\
        and 1, a factor whose levels are in another order, or labels that \\
        stand for other arms in each fit."
      }
    )
  }
  abort(
    c(
      "{.arg wt_mod} and {.arg outcome_mod} must be fit to the same rows.",
      differ,
      i = hint,
      i = if (data_supplied && identical(route, "joint")) {
        "Refit {.arg outcome_mod} on each treatment as {.arg wt_mod} and \\
        {.arg .data} code it."
      } else if (data_supplied) {
        "Refit {.arg outcome_mod} on the exposure as {.arg wt_mod} and \\
        {.arg .data} code it."
      } else {
        "Fit both models to the same data frame, or supply as {.arg .data} \\
        the data frame the outcome model was fit to."
      }
    ),
    error_class = error_class,
    call = call
  )
}

# Refuse an exposure `.data` holds, as the propensity score model codes it,
# that does not pair row by row with the exposure in the outcome model's frame
# on the terms `rows_exposure_pairing()` sets: on the rows where `.data` holds
# each level, the frame has to hold a single value, a different one for each
# level, and the two columns have to hold the same values or a coding
# `rows_same_coding()` describes without giving a label to another arm. `.data`
# is read by label, so a factor on the same labels in another level order in
# each fit pairs. Without `.data` the comparison is part of
# `check_model_rows()`; with it, the predictions `check_outcome_data_rows()`
# compares leave nothing to compare where the exposure is of another type in
# each, such as a logical against a number. `x` is the exposure `.data` holds
# over the outcome model's rows and `y` the one its frame holds.
# `paired_only` refuses only a pair whose rows do pair level by level, in a
# coding that is not accepted, and leaves rows that do not pair at all to a
# later call. The exposure on the continuous route is a dose, which has no
# levels to pair, and the predictions compare it; `exposure_type` is the
# route's, since a binary or categorical exposure coded as numbers can hold as
# many values as a dose does.
check_data_exposure_coding <- function(
  x,
  y,
  column,
  error_class,
  exposure_type,
  paired_only = FALSE,
  call = rlang::caller_env()
) {
  if (
    is.null(x) ||
      is.null(y) ||
      !identical(NROW(x), NROW(y)) ||
      identical(exposure_type, "continuous")
  ) {
    return(invisible(TRUE))
  }
  pairing <- rows_exposure_pairing(x, y, by_label = TRUE)
  if (pairing$accepted || (paired_only && is.null(pairing$values))) {
    return(invisible(TRUE))
  }
  abort_model_rows_differ(
    column,
    NROW(x),
    pairing$n_differ,
    is_exposure = TRUE,
    error_class = error_class,
    data_supplied = TRUE,
    problem = pairing$problem,
    route = exposure_type,
    call = call
  )
}

# A one-column matrix, as `scale()` returns, read as the vector it holds.
# Anything else is returned as it is.
rows_as_column <- function(x) {
  if (is.matrix(x) && identical(ncol(x), 1L)) {
    return(x[, 1, drop = TRUE])
  }
  x
}

# How the exposure `x` the propensity score model reads pairs with the
# exposure `y` the outcome model reads over the same rows, which decides both
# whether the pair is one exposure and what the counterfactual designs write
# for each of its levels.
#
# Each level of `x`, in the order `sort(unique())` gives, is paired with the
# value `y` holds on its rows, which has to be a single value, and a different
# one for each level. That value is what the designs write for the level, in
# the outcome model's own coding, so no label or position is read to find it.
# The pair is then accepted when the two columns hold the same values row by
# row, or a coding `rows_same_coding()` describes, such as other labels in the
# same level order or the 0 and 1 that indicate the second level, so long as
# the two do not hold the same labels and give them to different arms: factors
# a/b against the labels b/a given to the other arms have codes that agree row
# by row and labels that do not, and a route that reads the labels, as the
# linearization does, would reverse the effect.
#
# A factor's level order counts unless `by_label`, which a `.data` in the
# propensity score model's coding allows, since the designs are then rebuilt
# from it against the outcome model's levels by label. Missing values have to
# sit in the same rows. `values` is `NULL` when the rows do not pair,
# `relabeled` says whether the two give the same labels to different arms,
# `n_differ` counts the rows that differ, and `problem` says how rows that do
# not pair fail to, for the refusal to report. Each level's rows are found by
# `match()` against the levels, so the pairing takes time in proportion to the
# rows.
rows_exposure_pairing <- function(x, y, by_label = FALSE) {
  refused <- function(problem, n_differ = 0L) {
    list(
      accepted = FALSE,
      values = NULL,
      relabeled = FALSE,
      n_differ = n_differ,
      problem = problem
    )
  }
  x <- rows_as_column(x)
  y <- rows_as_column(y)
  fits <- c("{.arg wt_mod}", "{.arg outcome_mod}")
  columns <- list(x, y)
  for (k in 1:2) {
    if (!is.atomic(columns[[k]])) {
      return(refused(paste(
        "{.val {column}} is a list column in",
        paste0(fits[[k]], ","),
        "so its rows hold no values to pair."
      )))
    }
    if (is.matrix(columns[[k]])) {
      return(refused(paste(
        "{.val {column}} is a matrix with",
        ncol(columns[[k]]),
        "columns in",
        paste0(fits[[k]], ","),
        "so its rows hold no single value to pair."
      )))
    }
  }
  if (!identical(NROW(x), NROW(y))) {
    return(refused(paste(
      "{.val {column}} holds",
      NROW(x),
      "rows in {.arg wt_mod} and",
      NROW(y),
      "in {.arg outcome_mod}."
    )))
  }

  differs <- rows_values_differ(x, y)
  if (!by_label) {
    differs <- differs | rows_codes_differ(x, y)
  }
  n_differ <- sum(differs)
  missing_x <- any(is.na(x) & !is.na(y))
  missing_y <- any(is.na(y) & !is.na(x))
  if (missing_x || missing_y) {
    lacking <- if (missing_x && missing_y) {
      "each fit on rows where the other holds a value."
    } else if (missing_x) {
      "{.arg wt_mod} on rows where {.arg outcome_mod} holds a value."
    } else {
      "{.arg outcome_mod} on rows where {.arg wt_mod} holds a value."
    }
    return(refused(paste("{.val {column}} is missing in", lacking), n_differ))
  }

  present <- !is.na(x)
  x_present <- x[present]
  y_present <- y[present]
  levels_x <- sort(unique(x_present))
  x_ids <- match(x_present, levels_x)
  y_keys <- rows_value_key(y_present)
  y_ids <- match(y_keys, unique(y_keys))
  first <- match(seq_along(levels_x), x_ids)
  if (any(y_ids != y_ids[first][x_ids])) {
    return(refused(
      "{.val {column}} takes more than one value in {.arg outcome_mod} on \\
      rows where it takes one value in {.arg wt_mod}.",
      n_differ
    ))
  }
  if (anyDuplicated(y_ids[first])) {
    return(refused(
      "{.val {column}} takes one value in {.arg outcome_mod} on rows where \\
      it takes different values in {.arg wt_mod}.",
      n_differ
    ))
  }

  relabeled <- rows_is_labeled(x) &&
    rows_is_labeled(y) &&
    rows_relabeled(as.character(x_present), as.character(y_present))
  accepted <- n_differ == 0 || (rows_same_coding(x, y) && !relabeled)
  list(
    accepted = accepted,
    values = lapply(first, function(i) y_present[i]),
    relabeled = relabeled,
    n_differ = n_differ,
    problem = NULL
  )
}

# Whether two label columns hold the same labels and give them to different
# rows.
rows_relabeled <- function(x, y) {
  setequal(x, y) && any(x != y)
}

# The value a row holds as the comparison in `rows_values_differ()` reads it,
# exactly: numbers, logicals among them, as doubles, which `match()` compares
# by value as `==` does, so that 0 and -0 match and no two other doubles do,
# and anything else as text. Missing values are dropped before it is called.
rows_value_key <- function(x) {
  x <- rows_as_number(x)
  if (is.double(x)) x else as.character(x)
}

# Whether a column names its values by labels: a factor, a character vector,
# or a logical.
rows_is_labeled <- function(x) {
  is.factor(x) || is.character(x) || is.logical(x)
}

# Whether every column of `.data` a model reads holds labels where the model
# read labels and anything else where it did not. A column of the other kind,
# which `.data` holds for the exposure when it codes it as the propensity score
# model does and the outcome model read it another way, leaves no prediction to
# compare: `predict()` refuses it, or reads it with a warning, and the exposure
# is compared on its own by `check_data_exposure_coding()`.
rows_data_reads_as_fit <- function(mod, data) {
  classes <- attr(stats::terms(mod), "dataClasses")
  for (name in intersect(names(classes), names(data))) {
    fit_labeled <- classes[[name]] %in% c("factor", "ordered", "character")
    column <- data[[name]]
    if (!identical(fit_labeled, is.factor(column) || is.character(column))) {
      return(FALSE)
    }
  }
  TRUE
}

# Whether `.data` holds the rows the outcome model was fit to, in the order it
# was fit to them: its outcome, and the predictions the outcome model's
# coefficients give from it, must match the fit's own row by row. The
# predictions are compared on the scale of the linear predictor, against the
# sum of the sizes of the terms each one adds up, which is the scale the
# rounding in any one of those terms is on. The fit's own predictions come from
# `outcome_fit_predictions()`. `.data` is the frame already restricted to the
# rows the fits used, and `outcome` the response evaluated from it. A fit with
# an aliased coefficient has no prediction to compare and is left to the check
# that refuses it; so is a fit that cannot be predicted from `.data` at all,
# which the rebuilds report on their own terms.
check_outcome_data_rows <- function(
  outcome_mod,
  .data,
  outcome,
  error_class,
  call = rlang::caller_env()
) {
  fitted_response <- stats::model.response(stats::model.frame(outcome_mod))

  rebuilt <- NULL
  if (
    !anyNA(stats::coef(outcome_mod)) &&
      rows_data_reads_as_fit(outcome_mod, .data)
  ) {
    rebuilt <- tryCatch(
      as.vector(stats::predict(
        outcome_mod,
        newdata = drop_contrasts_attrs(.data, names(outcome_mod$contrasts)),
        type = if (inherits(outcome_mod, "glm")) "link" else "response"
      )),
      error = function(e) NULL
    )
  }
  fit <- if (!is.null(rebuilt)) outcome_fit_predictions(outcome_mod)

  checks <- list(
    list(
      differs = rows_coded_differ(outcome, fitted_response),
      what = "its outcome values differ from the ones {.arg outcome_mod} was \\
      fit to"
    ),
    list(
      differs = if (!is.null(rebuilt)) {
        rows_values_differ(rebuilt, fit$link, scale = fit$scale) | fit$stale
      },
      what = "the predictions of {.arg outcome_mod} rebuilt from it differ \\
      from the fitted values"
    )
  )

  for (check in checks) {
    if (!any(check$differs)) {
      next
    }

    n_differ <- sum(check$differs)
    n <- length(check$differs)
    abort(
      c(
        "{.arg .data} must hold the rows {.arg outcome_mod} was fit to, in the \\
        order it was fit to them.",
        x = paste0("In {n_differ} of its {n} rows, ", check$what, "."),
        i = "{.arg .data} rebuilds the designs, the exposure, and the outcome, \\
        so rows sorted differently, a different sample of the same size, or a \\
        variable recoded since the fit are estimated as though the fits had \\
        been made to them.",
        i = "Supply the data frame the outcome model was fit to, or omit \\
        {.arg .data}."
      ),
      error_class = error_class,
      call = call
    )
  }

  invisible(TRUE)
}

# The predictions of a fitted outcome model over its own rows, on the scale of
# the linear predictor, as `link`, with the sum of the sizes of the terms each
# one adds up, as `scale`, and the rows whose stored fitted value is not that
# prediction, as `stale`.
#
# `glm()` computes its linear predictors from the design and the coefficients.
# `lm()` does not. It works a residual out on the scale of the square root of
# the unit's weight, divides by that root, and stores the response less the
# result as the fitted value. In the first rows it fits, as many as its rank,
# the residual carries rounding on the scale of the whole weighted response,
# less any offset, so dividing by the root of a tiny weight leaves a fitted
# value that is wrong in its leading digits. The rows after those carry rounding
# in proportion to the root of their own weight. So the predictions of an `lm()`
# are computed here from its design, which is as exact for a tiny weight as for
# any other.
#
# The design is the fit's own where the fit keeps its model frame. Where it
# keeps none, the frame is built again from data that may have changed since,
# and the stored fitted values are the record of the rows that were fit. They
# are compared with the predictions, with the rounding described above allowed
# for, so a row that changed is found unless it is one of the first rows with a
# weight too small for its fitted value to say anything.
outcome_fit_predictions <- function(outcome_mod) {
  glm <- inherits(outcome_mod, "glm")
  stored <- as.vector(
    if (glm) outcome_mod$linear.predictors else outcome_mod$fitted.values
  )
  design <- tryCatch(
    {
      X <- stats::model.matrix(outcome_mod)
      offset <- stats::model.offset(stats::model.frame(outcome_mod))
      if (is.null(offset)) {
        offset <- 0
      }
      coefs <- stats::coef(outcome_mod)
      list(
        link = as.vector(X %*% coefs) + offset,
        offset = offset,
        scale = as.vector(abs(X) %*% abs(coefs)) + abs(offset)
      )
    },
    error = function(e) NULL
  )
  stale <- rep(FALSE, length(stored))
  if (glm || length(design$link) != length(stored)) {
    return(list(link = stored, scale = design$scale, stale = stale))
  }

  if (is.null(outcome_mod[["model"]])) {
    # The comparison allows 1e-10 of the scale, and the rounding in the
    # weighted residuals is well below 1e-12 of the weighted response less its
    # offset.
    rounding <- rep(0, length(stored))
    w <- outcome_mod$weights
    if (!is.null(w)) {
      first <- utils::head(which(w > 0), outcome_mod$rank)
      response <- stored + as.vector(outcome_mod$residuals) - design$offset
      rounding[first] <- 1e-2 * sqrt(sum(w * response^2) / w[first])
    }
    stale <- rows_values_differ(
      design$link,
      stored,
      scale = pmax(design$scale, rounding)
    )
  }
  list(link = design$link, scale = design$scale, stale = stale)
}

# The rows in which a column differs from another, unless the two are one
# variable under codings `rows_same_coding()` reads alike.
rows_coded_differ <- function(x, y) {
  differs <- rows_values_differ(x, y)
  if (any(differs) && rows_same_coding(x, y)) {
    return(rep(FALSE, length(differs)))
  }
  differs
}
