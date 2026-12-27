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

# Which rows of two columns hold different values. Numbers are compared to a
# relative tolerance rather than exactly, since a round trip through text can
# move a value by a few units in its last place without making it another
# unit's. The tolerance is read against each value's own magnitude, so that a
# covariate near 1e9 is told apart from its neighbors, but never against less
# than a hundredth of the column's largest magnitude: a column derived from the
# round-tripped values, such as a `poly()` or `ns()` basis or `log(w)` for `w`
# near 1, carries rounding on the scale of the column into entries near zero.
# `scale` is a further floor for each row, for values that are sums of terms
# larger than themselves. Anything else is compared as the text it prints as, which reads a factor by
# its levels rather than by the integer codes two codings of the same values
# can disagree on. Two columns whose text differs can still be one variable
# under two labelings, such as an exposure coded `"a"` and `"b"` in one fit and
# 0 and 1 in the other; values that pair one to one, each value of one column
# with a single value of the other and the reverse, are that, and differ in no
# row. Matrix columns, such as a `poly()` term's, differ in a row where any of
# their columns does. A missing value matches only another missing value.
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

  numeric_pair <- (is.numeric(x) || is.logical(x)) &&
    (is.numeric(y) || is.logical(y))
  if (numeric_pair) {
    x <- as.double(x)
    y <- as.double(y)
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

  if (any(differs[present]) && !any(xor(is.na(x), is.na(y)))) {
    pairs <- unique(data.frame(x = x[present], y = y[present]))
    one_to_one <- !anyDuplicated(pairs$x) && !anyDuplicated(pairs$y)
    if (one_to_one) {
      return(rep(FALSE, n))
    }
  }

  differs
}

# Whether two fits made to the same number of rows hold the same units in the
# same order, read from the variables both model frames hold, the exposure
# among them. A name in parentheses is a column the frame adds itself, such as
# `(weights)`, rather than a variable either model reads. Fits to different
# numbers of rows are left to the checks that report the counts, and a fit
# whose frame cannot be rebuilt to the check that reports that. `wt_frame` is
# the weight model's frame where the caller already rebuilt it, for a fit that
# keeps none and would otherwise be evaluated again.
check_model_rows <- function(
  wt_mod,
  outcome_mod,
  error_class,
  wt_frame = NULL,
  call = rlang::caller_env()
) {
  n_wt <- NROW(wt_mod$fitted.values)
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

  shared <- intersect(names(frames$wt), names(frames$outcome))
  shared <- shared[!startsWith(shared, "(")]

  for (column in shared) {
    differs <- rows_values_differ(frames$wt[[column]], frames$outcome[[column]])
    if (!any(differs)) {
      next
    }

    n_differ <- sum(differs)
    abort(
      c(
        "{.arg wt_mod} and {.arg outcome_mod} must be fit to the same rows.",
        x = "Both were fit to {n_wt} observations, but {.val {column}} \\
        differs between them in {n_differ} of those rows.",
        i = "The two fits must hold the same units in the same order. Rows \\
        sorted differently, or a different sample of the same size, are the \\
        usual causes.",
        i = "Fit both models to the same data frame, or supply as {.arg .data} \\
        the data frame the outcome model was fit to."
      ),
      error_class = error_class,
      call = call
    )
  }

  invisible(TRUE)
}

# Whether `.data` holds the rows the outcome model was fit to, in the order it
# was fit to them: its outcome, and the predictions the outcome model's
# coefficients give from it, must match the fit's own row by row. The
# predictions are compared on the scale of the linear predictor, against the
# sum of the sizes of the terms each one adds up, which is the scale the
# rounding in any one of those terms is on. `.data` is the
# frame already restricted to the rows the fits used, and `outcome` the response
# evaluated from it. A fit with an aliased coefficient has no prediction to
# compare and is left to the check that refuses it; so is a fit that cannot be
# predicted from `.data` at all, which the rebuilds report on their own terms.
check_outcome_data_rows <- function(
  outcome_mod,
  .data,
  outcome,
  error_class,
  call = rlang::caller_env()
) {
  fitted_response <- stats::model.response(stats::model.frame(outcome_mod))

  rebuilt <- NULL
  fitted_link <- NULL
  term_scale <- NULL
  if (!anyNA(stats::coef(outcome_mod))) {
    rebuilt <- tryCatch(
      as.vector(stats::predict(
        outcome_mod,
        newdata = drop_contrasts_attrs(.data, names(outcome_mod$contrasts)),
        type = if (inherits(outcome_mod, "glm")) "link" else "response"
      )),
      error = function(e) NULL
    )
  }
  if (!is.null(rebuilt)) {
    fitted_link <- as.vector(
      if (inherits(outcome_mod, "glm")) {
        outcome_mod$linear.predictors
      } else {
        outcome_mod$fitted.values
      }
    )
    term_scale <- tryCatch(
      {
        terms_size <- as.vector(
          abs(stats::model.matrix(outcome_mod)) %*%
            abs(stats::coef(outcome_mod))
        )
        offset <- stats::model.offset(stats::model.frame(outcome_mod))
        if (is.null(offset)) terms_size else terms_size + abs(offset)
      },
      error = function(e) NULL
    )
  }

  checks <- list(
    list(
      differs = rows_values_differ(outcome, fitted_response),
      what = "its outcome values differ from the ones {.arg outcome_mod} was \\
      fit to"
    ),
    list(
      differs = if (!is.null(rebuilt)) {
        rows_values_differ(rebuilt, fitted_link, scale = term_scale)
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
        so rows sorted differently, or a different sample of the same size, \\
        are estimated as though the fits had been made to them.",
        i = "Supply the data frame the outcome model was fit to, or omit \\
        {.arg .data}."
      ),
      error_class = error_class,
      call = call
    )
  }

  invisible(TRUE)
}
