#' The censoring record of a set of weights
#'
#' @description
#' Censoring weights from [wt_cens()] give a censored unit a weight of exactly
#' 0, and a product such as `wt_ate(ps) * wt_cens(cm)` carries those zeros.
#' For a binary censoring indicator, `wt_cens()` also records which units were
#' censored and the censoring factor itself, and `censoring_meta()` returns
#' that record. It lets anything reading the weights later tell a censored
#' unit's zero from a weight, and separate the censoring factor from the rest
#' of a product.
#'
#' @details
#' The record is a list of four fields:
#'
#' * `censored`: a logical vector with one value per unit, `TRUE` where the
#'   unit was censored and `NA` where its indicator is missing.
#' * `factor`: the censoring factor alone, one value per unit. It is 0 where
#'   the unit was censored, the reciprocal of the probability of remaining
#'   uncensored (times the stabilizer, for stabilized weights) elsewhere, and
#'   `NA` where that is unknown. The factor carries no sampling weights itself,
#'   even for weights built with `.sampling_weights`: those weights are the
#'   sampling weights times the factor. A default stabilizer is then the share
#'   of uncensored units in the population the sampling weights describe, as
#'   in the weights.
#' * `stabilized`: whether the censoring factor itself was stabilized.
#' * `intervals`: the number of censoring factors multiplied together, 1 for a
#'   single call to `wt_cens()`.
#'
#' A continuous `wt_cens()` censors no unit and records nothing.
#'
#' ## Arithmetic
#'
#' The record names units by position, so it follows the rules of the other
#' positional records (see [psw]): `[` re-indexes it, and [vctrs::vec_slice()],
#' [c()], and any other operation that can reorder or combine the weights drop
#' it whole. A zero-length subset such as `w[0]` keeps the record, as a
#' prototype keeps every positional record, but holds no units, so neither the
#' printed footer nor [wt_trunc()] reads the record there.
#'
#' When treatment weights are multiplied by censoring weights that have a
#' record, the result has the same record. The result is the treatment
#' weights times a censoring factor, so its stabilization, stabilization score,
#' and numerator model are those of the treatment weights. The `stabilized`
#' field of the record still describes the censoring factor. The result also
#' has the exposure type ([exposure_type()]), the density record
#' ([density_meta()]), the categorical attributes, and the joint record of the
#' treatment weights, and no warning is given about the exposure type of the
#' censoring weights. The label lists the treatment estimand first and
#' `"uncensored"` once, in either order of multiplication: both
#' `wt_ate(ps) * wt_cens(cm)` and `wt_cens(cm) * wt_ate(ps)` are labeled
#' `"ate, uncensored"`. Modifiers on a censoring label are kept after the single
#' `"uncensored"`, so censoring weights from a trimmed score times other
#' censoring weights are labeled `"uncensored; trimmed"`. The result is marked
#' as sampling-weighted when exactly one of the two sets of weights is, since
#' the sampling weights then appear in the product once.
#'
#' When two sets of censoring weights are multiplied, such as those of two
#' follow-up intervals, the record of the result lists a unit as censored when
#' either record does. Its factor is the product of the two factors, set to 0
#' wherever either record lists the unit as censored, and its number of
#' intervals is the sum of the two. If a unit was censored in one interval and
#' its factor for the other interval is missing, the factor in the record is 0
#' for that unit, although its weight is missing. The result is stabilized when
#' both sets of weights are. If exactly one of them also names a treatment
#' estimand, the result has the stabilization of that operand instead.
#'
#' Weights that name no estimand are not read as treatment weights. When they
#' are multiplied by censoring weights, the result is stabilized only when both
#' sets of weights are, and it is marked as sampling-weighted when exactly one
#' of the two is. The general rules in [psw] apply to its other attributes.
#' The result is the same in either order of multiplication.
#'
#' A product has a censoring record only when every set of censoring weights
#' in it has one. Some weights are labeled `"uncensored"` but have no record:
#' censoring weights whose record was dropped by [vctrs::vec_slice()],
#' `dplyr::arrange()`, or `dplyr::filter()`; a continuous `wt_cens()`; and a
#' `psw` labeled `"uncensored"` by hand. When weights with a record are
#' multiplied by such weights, the result has no record, because nothing in the
#' record shows which units were censored in the other weights. The
#' stabilization, the sampling-weight mark, and the exposure records of that
#' result follow the general rules for arithmetic in [psw].
#'
#' Multiplying or dividing the weights by a single number, alone or repeated,
#' keeps the record. Every other operation drops it.
#'
#' ## Where the record is read
#'
#' [wt_trunc()] reads the censored units from the record, and the printed
#' weights report how many units were censored. Both read the record only
#' when it covers the weights in front of them; otherwise [wt_trunc()] reads
#' a zero in weights whose estimand names `"uncensored"` as a censored unit.
#'
#' @param x A [psw] object, or any other object.
#'
#' @return The censoring record, a list with the fields described in Details,
#'   or `NULL` when `x` carries none.
#'
#' @seealso [wt_cens()] for the censoring weights that write the record, and
#'   [wt_trunc()] for the truncation that reads it.
#'
#' @examples
#' ps <- c(0.2, 0.5, 0.4, 0.3, 0.6)
#' treated <- c(1, 0, 1, 0, 1)
#' p_cens <- c(0.1, 0.3, 0.2, 0.4, 0.25)
#' censored <- c(0, 1, 0, 0, 1)
#'
#' w_cens <- wt_cens(p_cens, censored, exposure_type = "binary")
#' censoring_meta(w_cens)
#'
#' # The record travels with a product of treatment and censoring weights.
#' w <- wt_ate(ps, treated, exposure_type = "binary") * w_cens
#' estimand(w)
#' censoring_meta(w)$censored
#' w
#'
#' @export
censoring_meta <- function(x) {
  attr(x, "psw_censoring_meta")
}

new_censoring_meta <- function(censored, factor, stabilized, intervals = 1L) {
  list(
    censored = censored,
    factor = factor,
    stabilized = stabilized,
    intervals = as.integer(intervals)
  )
}

# The record `wt_cens()` leaves on weights for a binary indicator. `censored` is
# the indicator read as logical, missing where it is missing, and `factor` is
# the censoring factor alone: the weights without the sampling weights, which
# are already 0 for a censored unit whose probability is known. A censored unit
# is 0 whatever its probability, so the zero is written for it here as well.
censoring_record <- function(censored, factor, stabilized) {
  censored <- unname(censored)
  factor <- unname(factor)
  factor[censored %in% TRUE] <- 0
  new_censoring_meta(censored, factor, stabilized)
}

# The censoring factor of a binary indicator whose weights carry sampling
# weights: those weights divided by the sampling weights. Dividing is undefined
# for a unit of sampling weight zero, so the factor is built again from the
# same arguments, with the sampling weights read only where the weights read
# them apart from the product, for the share a default stabilizer takes.
# Everything here has already been checked by the call that built the weights.
unsampled_censoring_factor <- function(
  .propensity,
  .exposure,
  .focal_level,
  .reference_level,
  stabilize,
  stabilization_score,
  sampling_weights,
  call
) {
  sampling_weights <- check_sampling_weights(
    sampling_weights,
    .exposure = .exposure,
    call = call
  )
  stabilized <- resolve_stabilize(stabilize, "binary", call = call)
  as.double(ate_binary(
    .propensity = resolve_binary_propensity(
      .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    ),
    .exposure = .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    stabilize = stabilized,
    stabilization_score = if (stabilized) stabilization_score,
    numerator_model = as_numerator_model(stabilize),
    sampling_weights = sampling_weights,
    call = call
  ))
}

# A censoring record describes the units it was written for, one value per
# unit, so it describes weights of the same length and no others.
censoring_record_covers <- function(meta, n) {
  !is.null(meta) && length(meta$censored) == n
}

# `i` holds the positions the result is built from, in the order it holds them.
reindex_censoring_record <- function(meta, i) {
  meta$censored <- meta$censored[i]
  meta$factor <- meta$factor[i]
  meta
}

# The units weights record as censored, or `NULL` when they carry no record
# that covers them.
recorded_censored_units <- function(x) {
  meta <- censoring_meta(x)
  if (!censoring_record_covers(meta, length(x))) {
    return(NULL)
  }

  meta$censored %in% TRUE
}

# ---- products ----------------------------------------------------------------

# The censoring record an operand contributes to an elementwise product of
# `n` weights: one that covers the operand, when the operand itself holds the
# `n` units. An operand recycled to the result's length describes other units.
product_censoring_record <- function(x, n) {
  meta <- censoring_meta(x)
  if (length(x) != n || !censoring_record_covers(meta, n)) {
    return(NULL)
  }

  meta
}

# Two censoring factors multiplied together: a unit is censored when either
# records it so, and its factor is 0 then, whatever the other factor is. A
# missing factor for a unit censored in another interval is the usual shape of
# a later interval's data, since such a unit has no later interval.
multiply_censoring_records <- function(x, y) {
  censored <- x$censored | y$censored
  factor <- x$factor * y$factor
  factor[censored %in% TRUE] <- 0

  new_censoring_meta(
    censored = censored,
    factor = factor,
    stabilized = isTRUE(x$stabilized) && isTRUE(y$stabilized),
    intervals = x$intervals + y$intervals
  )
}

# Whether an estimand label names a treatment estimand among its factors, as
# opposed to censoring alone or nothing at all.
estimand_names_treatment <- function(estimand) {
  if (!is.character(estimand) || length(estimand) != 1L) {
    return(FALSE)
  }

  any(estimand_factor_heads(estimand) != "uncensored")
}

# Each factor of a label, and each factor with its modifier suffix dropped. See
# `estimand_records_censoring()` for how labels are joined.
estimand_factors <- function(estimand) {
  strsplit(estimand, ", ", fixed = TRUE)[[1]]
}

estimand_factor_heads <- function(estimand) {
  trimws(sub(";.*$", "", estimand_factors(estimand)))
}

# What a product of two psw objects owes the censoring record, or `NULL` when
# it is not a censoring product: one with an operand that records censoring
# for the units the product holds, and no operand that names censoring without
# recording it. Such an operand censored units the record cannot name, so a
# product with it is no censoring product, and readers fall back to the zeros.
#
# The product of treatment weights and a censoring factor is the treatment
# weights times that factor, so the treatment operand decides whether the
# product is stabilized and on what. With one record, the other operand is the
# treatment part when its label names a treatment estimand. With a record on
# both sides, the treatment part is the one operand whose label names a
# treatment estimand. When no operand is the treatment part, as for weights
# that name no estimand, the product is stabilized only when both operands are,
# the sampling-weight mark follows the rule below, and the general merge
# decides the remaining attributes, so the order of the operands does not
# change the result.
#
# A censoring factor is a ratio of probabilities that carries no sampling
# weights, so a product carries them once exactly when one operand does.
censoring_product <- function(op, x, y, n) {
  if (!identical(op, "*")) {
    return(NULL)
  }

  x_record <- product_censoring_record(x, n)
  y_record <- product_censoring_record(y, n)

  if (is.null(x_record) && is.null(y_record)) {
    return(NULL)
  }

  if (is.null(y_record)) {
    if (estimand_records_censoring(estimand(y))) {
      return(NULL)
    }
    record <- x_record
    treatment <- if (estimand_names_treatment(estimand(y))) y
  } else if (is.null(x_record)) {
    if (estimand_records_censoring(estimand(x))) {
      return(NULL)
    }
    record <- y_record
    treatment <- if (estimand_names_treatment(estimand(x))) x
  } else {
    record <- multiply_censoring_records(x_record, y_record)
    x_treatment <- estimand_names_treatment(estimand(x))
    y_treatment <- estimand_names_treatment(estimand(y))
    treatment <- if (x_treatment && !y_treatment) {
      x
    } else if (y_treatment && !x_treatment) {
      y
    }
  }

  stabilized <- if (is.null(treatment)) {
    is_stabilized(x) && is_stabilized(y)
  } else {
    is_stabilized(treatment)
  }

  list(
    record = record,
    treatment = treatment,
    stabilized = stabilized,
    sampling_weighted = xor(is_sampling_weighted(x), is_sampling_weighted(y))
  )
}

# The carried attributes of a censoring product: the record, and, from the
# treatment operand, everything that describes the treatment in place of
# whatever the merge of the two operands settled on: its stabilization score
# and numerator model, and its exposure records, the exposure type, the
# density record, the categorical attributes, and the joint record. A
# censoring factor records an exposure of its own, the binary censoring
# indicator, which the product does not weight, so a disagreement about any of
# these between the treatment weights and the censoring factor is no
# disagreement about the product and is not reported.
apply_censoring_product <- function(attrs, conflicts, censoring, n) {
  attrs["psw_censoring_meta"] <- list(censoring$record)

  treatment <- censoring$treatment
  if (!is.null(treatment)) {
    treatment_attrs <- aligned_psw_attrs(treatment, n, in_place = TRUE)
    for (field in censoring_treatment_attrs) {
      attrs[field] <- list(treatment_attrs[[field]])
    }
    attrs["numerator_model"] <- list(
      psw_numerator_record(treatment, treatment_attrs)$model
    )
    conflicts <- setdiff(
      conflicts,
      c(censoring_treatment_attrs, "numerator_model")
    )
  }

  list(attrs = attrs, conflicts = conflicts)
}

# What a censoring product takes from its treatment operand alone, beside the
# numerator model, which is read through `psw_numerator_record()`.
censoring_treatment_attrs <- c(
  "stabilization_score",
  setdiff(psw_exposure_attrs, "numerator_model"),
  psw_categorical_attrs,
  psw_joint_attr
)

# The label of a result one of whose operands names a censoring factor: the
# treatment factors first, in the order the operands give them, each written
# once, then `"uncensored"` once, followed by every modifier any censoring
# factor carried, each written once: `"uncensored; trimmed"` times
# `"uncensored"` is `"uncensored; trimmed"`.
merge_censoring_estimands <- function(x, y) {
  factors <- c(estimand_factors(x), estimand_factors(y))
  heads <- trimws(sub(";.*$", "", factors))
  censoring <- factors[heads == "uncensored"]
  modifiers <- unlist(lapply(
    strsplit(censoring, ";", fixed = TRUE),
    function(parts) trimws(parts[-1])
  ))
  paste(
    c(
      unique(factors[heads != "uncensored"]),
      paste(c("uncensored", unique(modifiers)), collapse = "; ")
    ),
    collapse = ", "
  )
}

# ---- printing ----------------------------------------------------------------

# One line reporting the censored units for the printed footer, or `NULL` for
# weights that carry no record covering them. A censored unit whose weight is
# missing, such as one a trimmed score set aside, is counted apart from those
# weighted 0.
format_psw_censoring_line <- function(x) {
  censored <- recorded_censored_units(x)
  if (is.null(censored)) {
    return(NULL)
  }

  missing <- sum(censored & is.na(vec_data(x)))
  detail <- if (missing == 0) {
    "weight 0"
  } else {
    paste0(sum(censored) - missing, " with weight 0, ", missing, " missing")
  }

  paste0(
    "censoring: ",
    sum(censored),
    " of ",
    length(censored),
    " units censored (",
    detail,
    ")"
  )
}

# ---- wt_models() -------------------------------------------------------------

#' Record the treatment and censoring models of a weight
#'
#' @description
#' `wt_models()` records the fitted models that weights for a censored outcome
#' are built from: one treatment model, one censoring model for each follow-up
#' interval, the data they were fit to, and, optionally, sampling weights.
#' `is_wt_models()` reports whether an object is such a record.
#'
#' The weight functions read their weights from the record. `wt_ate(mods)`
#' returns the treatment weights [wt_ate()] gives for the treatment model, times
#' the censoring factor of every interval, with one value for each row of
#' `.data`. The other weight functions work the same way for the treatments they
#' support.
#'
#' @details
#' # The data
#'
#' `.data` has one row per unit. It holds the treatment, one censoring
#' indicator for each interval, and every covariate a model reads. The
#' indicator for interval k is coded 1 (or `TRUE`, or the second level of a
#' two-level factor, as in [wt_cens()]) for a unit censored in interval k and 0
#' for a unit that remained uncensored through it. A unit censored in an
#' earlier interval is not at risk in interval k, and its indicator for
#' interval k must be `NA`. Covariates that change over time are stored as one
#' column per interval, such as `l1`, `l2`, and `l3`.
#'
#' # Risk sets
#'
#' The units at risk in the first interval are the rows of `.data` the
#' treatment model was fit to. The units at risk in interval k are those at risk
#' in interval k - 1 that were not censored in it. Each censoring model must be
#' fit to exactly the units at risk in its interval: a model of the indicator
#' for interval 2 fit to every unit is the most common mistake, and is refused.
#' Fitting `glm(c2 ~ ..., data = .data)` with `c2` missing after censoring
#' gives the right units, since the fit drops the rows whose response is
#' missing.
#'
#' # What is checked
#'
#' * The treatment model is one of the supported classes, and each censoring
#'   model is a binomial [stats::glm()] or `lme4::glmer()` with a logit,
#'   probit, or complementary log-log link.
#' * The treatment model was fit to the rows of `.data` that are complete over
#'   the columns it reads.
#' * Each censoring model's response is an indicator column of `.data`, coded
#'   as described above, with a value for every unit at risk and `NA` for every
#'   unit censored in an earlier interval. A value there, whether 0 or 1, is
#'   refused, since the risk sets assume that a censored unit stays censored.
#' * Each censoring model was fit to its risk set. The number of rows in its
#'   model frame must equal the number of units at risk, and its predictions
#'   rebuilt from those rows of `.data` must reproduce its fitted values, so
#'   the rows have to be in the order of `.data` as well.
#' * With `.sampling_weights`, every model was fit with case weights
#'   proportional to the sampling weights over its rows. A model fit without
#'   case weights is refused unless the sampling weights are constant over its
#'   rows. The sampling weights must be finite, not negative, and not all zero.
#'   A unit with sampling weight 0 is allowed.
#'
#' Each refusal raises an error of class `propensity_wt_models_error`, along
#' with a class naming the problem: `propensity_wt_models_data_error`,
#' `propensity_wt_models_model_error`, `propensity_wt_models_indicator_error`,
#' `propensity_wt_models_risk_set_error`, `propensity_wt_models_rows_error`,
#' `propensity_sampling_weights_error`, or
#' `propensity_sampling_weights_model_error`.
#'
#' # Weights
#'
#' For unit i, the weights are
#'
#' \deqn{w_i = w_{A,i} \times w_{C,i},}
#'
#' where \eqn{w_{A,i}} is what the weight function returns for the treatment
#' model alone, with every argument passed through, and \eqn{w_{C,i}} is the
#' censoring factor. For a unit never censored, the censoring factor is the
#' product, over the intervals the unit was at risk in, of
#' \eqn{1 / (1 - p_{ik})}, where \eqn{p_{ik}} is the fitted probability of
#' censoring in interval k. For a unit censored in any interval it is 0. The
#' weight is `NA` for a row of `.data` the treatment model was not fit to.
#'
#' With sampling weights, the treatment weights are those the weight function
#' returns with `.sampling_weights`, so they include the sampling weights, and a
#' stabilized or continuous treatment weight uses the sampling-weighted
#' stabilizer and density. The censoring factor is a ratio of probabilities and
#' does not include the sampling weights.
#'
#' The estimand of the weights is the treatment estimand followed by
#' `"uncensored"`, such as `"ate, uncensored"`, when there is at least one
#' censoring model, and the treatment estimand alone when there is none. The
#' weights record the censoring factor (see [censoring_meta()]), with
#' `stabilized = FALSE` and `intervals` set to the number of censoring models,
#' and they keep the stabilization, numerator model, exposure records, and
#' sampling-weight mark of the treatment weights. The censoring factor is not
#' stabilized. Every unit uncensored through follow-up was at risk in every
#' interval, so a stabilizer that does not depend on covariates would multiply
#' all of their weights by the same constant and change no estimate.
#'
#' `wt_ate()` supports every treatment type. `wt_att()`, `wt_atu()`,
#' `wt_atm()`, `wt_ato()`, and `wt_entropy()` support binary and categorical
#' treatments.
#'
#' # Random-effects models
#'
#' A binomial `lme4::glmer()` is accepted as the treatment model of a binary
#' treatment or as a censoring model. Its fitted probabilities, which include
#' the estimated random effects, are what the weights are built from.
#'
#' @param treatment A fitted treatment model: a binomial [stats::glm()] for a
#'   binary treatment, a [nnet::multinom()] for a categorical one, or an
#'   [stats::lm()], a gaussian [stats::glm()], a `MASS::rlm()`, or a gaussian
#'   `mgcv::gam()` for a continuous one. A binomial `lme4::glmer()` is also
#'   accepted for a binary treatment.
#' @param censoring `NULL` for no censoring, one fitted censoring model, or a
#'   list of fitted censoring models, one per follow-up interval in time order.
#'   Each is a binomial [stats::glm()] or `lme4::glmer()` of the indicator of
#'   censoring in its interval, fit to the units at risk at the start of the
#'   interval. The names of a list label the intervals; without names, the
#'   intervals are labeled `"1"`, `"2"`, and so on.
#' @param .data The data frame the models were fit to, with one row per unit.
#'   See Details.
#' @param .sampling_weights Optional sampling weights: `NULL`, an unquoted
#'   column of `.data`, or a numeric vector with one value per row of `.data`.
#' @param x An object to test.
#'
#' @return
#' `wt_models()` returns an S3 object of class `wt_models`, a list with these
#' fields:
#' \describe{
#'   \item{`treatment`}{The treatment model.}
#'   \item{`treatment_type`}{`"binary"`, `"categorical"`, or `"continuous"`.}
#'   \item{`censoring`}{The censoring models, a list of length K, which may be
#'     0.}
#'   \item{`censoring_names`}{The interval labels, a character vector of length
#'     K.}
#'   \item{`data`}{`.data`.}
#'   \item{`at_risk`}{A logical matrix with one row per row of `.data` and one
#'     column per interval, `TRUE` where the unit was at risk at the start of
#'     the interval.}
#'   \item{`censored_in`}{An integer vector with one value per row of `.data`:
#'     the interval in which the unit was censored, or `NA` for a unit never
#'     censored and for a row the treatment model was not fit to.}
#'   \item{`sampling_weights`}{The sampling weights, a double vector with one
#'     value per row of `.data`, or `NULL`.}
#' }
#'
#' `is_wt_models()` returns a single logical.
#'
#' @seealso [wt_cens()] for the censoring weights of a single interval, and
#'   [censoring_meta()] for the censoring record the weights carry.
#'
#' @examples
#' set.seed(10)
#' n <- 400
#' x <- rnorm(n)
#' a <- rbinom(n, 1, plogis(0.4 * x))
#' c1 <- rbinom(n, 1, plogis(-2 + 0.5 * x))
#' l2 <- x + rnorm(n)
#' c2 <- ifelse(c1 == 1, NA, rbinom(n, 1, plogis(-2 + 0.5 * l2 + 0.4 * a)))
#' dat <- data.frame(x, a, c1, l2, c2)
#'
#' mods <- wt_models(
#'   glm(a ~ x, data = dat, family = binomial()),
#'   censoring = list(
#'     baseline = glm(c1 ~ x + a, data = dat, family = binomial()),
#'     followup = glm(c2 ~ l2 + a, data = dat, family = binomial())
#'   ),
#'   .data = dat
#' )
#' mods
#' is_wt_models(mods)
#'
#' w <- wt_ate(mods)
#' estimand(w)
#' censoring_meta(w)$intervals
#'
#' @export
wt_models <- function(
  treatment,
  censoring = NULL,
  .data,
  .sampling_weights = NULL
) {
  call <- rlang::current_env()

  if (missing(.data) || !is.data.frame(.data)) {
    abort_wt_models_data(missing(.data), if (!missing(.data)) .data, call)
  }

  treatment_type <- check_wt_models_treatment(treatment, call = call)
  censoring <- wt_models_censoring_list(censoring, call = call)
  censoring_names <- wt_models_censoring_names(censoring, call = call)
  for (k in seq_along(censoring)) {
    check_wt_models_censoring_model(
      censoring[[k]],
      censoring_names[[k]],
      call = call
    )
  }

  rows <- wt_models_treatment_rows(treatment, .data, call = call)
  sampling_weights <- wt_models_sampling_weights(
    rlang::enquo(.sampling_weights),
    .data,
    rows,
    call = call
  )

  risk <- wt_models_risk_sets(
    censoring,
    censoring_names,
    .data,
    rows,
    call = call
  )
  for (k in seq_along(censoring)) {
    check_wt_models_censoring_rows(
      censoring[[k]],
      censoring_names[[k]],
      .data,
      risk$indicators[[k]],
      risk$at_risk[, k],
      rows,
      call = call
    )
  }

  if (!is.null(sampling_weights)) {
    check_wt_models_case_weights(
      treatment,
      "treatment model",
      sampling_weights[rows],
      call = call
    )
    for (k in seq_along(censoring)) {
      check_wt_models_case_weights(
        censoring[[k]],
        paste0("censoring model for interval \"", censoring_names[[k]], "\""),
        sampling_weights[risk$at_risk[, k]],
        call = call
      )
    }
  }

  structure(
    list(
      treatment = treatment,
      treatment_type = treatment_type,
      censoring = unname(censoring),
      censoring_names = censoring_names,
      data = .data,
      at_risk = risk$at_risk,
      censored_in = risk$censored_in,
      sampling_weights = sampling_weights
    ),
    class = "wt_models"
  )
}

#' @rdname wt_models
#' @export
is_wt_models <- function(x) {
  inherits(x, "wt_models")
}

#' @export
print.wt_models <- function(x, ...) {
  rows <- wt_models_rows(x)
  n_units <- sum(rows)
  k <- length(x$censoring)

  cat("<wt_models>\n")
  cat(
    "Treatment: ",
    x$treatment_type,
    ", ",
    wt_models_describe_model(x$treatment),
    "\n",
    sep = ""
  )

  if (k == 0) {
    cat("Censoring: none\n")
  } else {
    cat(
      "Censoring: ",
      k,
      if (k == 1) " interval" else " intervals",
      "\n",
      sep = ""
    )
    for (j in seq_len(k)) {
      cat(
        "  ",
        x$censoring_names[[j]],
        ": ",
        wt_models_describe_model(x$censoring[[j]]),
        "; ",
        sum(x$at_risk[, j]),
        " at risk, ",
        sum(x$censored_in %in% j),
        " censored\n",
        sep = ""
      )
    }
  }

  units <- paste0("Units: ", n_units)
  if (n_units < nrow(x$data)) {
    units <- paste0(units, " of ", nrow(x$data), " rows of `.data`")
  }
  if (k > 0) {
    units <- paste0(
      units,
      "; ",
      sum(rows & is.na(x$censored_in)),
      " uncensored through follow-up"
    )
  }
  cat(units, "\n", sep = "")
  cat(
    "Sampling weights: ",
    if (is.null(x$sampling_weights)) "none" else "yes",
    "\n",
    sep = ""
  )

  invisible(x)
}

# A model's class and formula on one line, for the printed record.
wt_models_describe_model <- function(model) {
  paste0(
    "<",
    class(model)[[1]],
    "> ",
    deparse1(wt_models_formula(model))
  )
}

# The formula a model was fit with. A mixed model's terms describe its fixed
# effects only, and an additive model's describe its parametric part, so both
# are read from the formula itself; every other class is read from its terms,
# which is the one record a `multinom()` fit keeps.
wt_models_formula <- function(model) {
  if (inherits(model, c("merMod", "gam"))) {
    return(stats::formula(model))
  }
  stats::formula(stats::terms(model))
}

# ---- validation --------------------------------------------------------------

abort_wt_models_data <- function(missing, data, call) {
  abort(
    c(
      "{.fun wt_models} requires {.arg .data}, the data frame the models were \\
      fit to.",
      x = if (missing) {
        "{.arg .data} is missing."
      } else {
        "{.arg .data} is {.cls {class(data)[[1]]}}."
      },
      i = "{.arg .data} is what places each censoring model's risk set among \\
      the units."
    ),
    error_class = c(
      "propensity_wt_models_data_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

# The treatment type of a treatment model, which is also the check that the
# model is one the weight functions can read. A mixed model is read through its
# fitted probabilities, so only a binomial one of a single binary response is a
# treatment model.
wt_models_treatment_type <- function(model) {
  if (inherits(model, "glmerMod")) {
    rlang::check_installed("lme4", reason = "to read a mixed model.")
    response <- stats::model.response(stats::model.frame(model))
    binomial <- identical(stats::family(model)$family, "binomial")
    return(if (binomial && is.null(dim(response))) "binary")
  }

  joint_wt_model_type(model)
}

check_wt_models_treatment <- function(treatment, call = rlang::caller_env()) {
  type <- wt_models_treatment_type(treatment)
  if (!is.null(type)) {
    return(type)
  }

  abort(
    c(
      "{.arg treatment} must be a treatment model {.fun wt_models} can read \\
      weights from.",
      x = wt_models_describe_class(treatment, "{.arg treatment}"),
      i = "Supported models: a binomial {.fun glm} or {.fun lme4::glmer} for \\
      a binary treatment, a {.fun nnet::multinom} for a categorical one, and \\
      an {.fun lm}, a gaussian {.fun glm}, a gaussian {.fun mgcv::gam}, or a \\
      {.fun MASS::rlm} for a continuous one."
    ),
    error_class = c(
      "propensity_wt_models_model_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

# What a refused model is, for a refusal to name: its class, and its family
# when it has one, since the family is what a refused `glm()` usually gets
# wrong.
wt_models_describe_class <- function(model, what) {
  family <- wt_models_family(model)
  model_class <- class(model)[[1]]
  if (is.null(family)) {
    return(paste0(what, " is {.cls ", model_class, "}."))
  }

  paste0(
    what,
    " is {.cls ",
    model_class,
    "} fit with {.code ",
    family$family,
    "(link = \"",
    family$link,
    "\")}."
  )
}

wt_models_family <- function(model) {
  if (inherits(model, "merMod")) {
    return(stats::family(model))
  }
  if (is.list(model) && !is.data.frame(model) && is.list(model[["family"]])) {
    return(model[["family"]])
  }
  NULL
}

# The censoring argument as a list of models: none, one model, or a list of
# them. A fitted model is a list itself, so a bare list is told apart from one
# by its class.
wt_models_censoring_list <- function(censoring, call = rlang::caller_env()) {
  if (is.null(censoring)) {
    return(list())
  }

  if (is.list(censoring) && !is.object(censoring)) {
    return(censoring)
  }

  list(censoring)
}

# The interval labels: the names of the list, with an unnamed interval labeled
# by its position. Two intervals under one label could not be told apart in
# printed output.
wt_models_censoring_names <- function(censoring, call = rlang::caller_env()) {
  positions <- as.character(seq_along(censoring))
  labels <- names(censoring)
  if (is.null(labels)) {
    return(positions)
  }

  unnamed <- is.na(labels) | labels == ""
  labels[unnamed] <- positions[unnamed]

  if (anyDuplicated(labels)) {
    duplicated_label <- labels[[anyDuplicated(labels)]]
    abort(
      c(
        "Each censoring model must have a label of its own.",
        x = "{.val {duplicated_label}} labels more than one of them."
      ),
      error_class = c(
        "propensity_wt_models_model_error",
        "propensity_wt_models_error"
      ),
      call = call
    )
  }

  labels
}

wt_models_censoring_links <- c("logit", "probit", "cloglog")

check_wt_models_censoring_model <- function(
  model,
  label,
  call = rlang::caller_env()
) {
  if (inherits(model, "merMod")) {
    rlang::check_installed("lme4", reason = "to read a mixed model.")
  }
  family <- wt_models_family(model)
  supported <- inherits(model, c("glm", "glmerMod")) &&
    !inherits(model, c("gam", "negbin")) &&
    !is.null(family) &&
    identical(family$family, "binomial") &&
    family$link %in% wt_models_censoring_links

  if (supported) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "Each censoring model must be a binomial {.fun glm} or \\
      {.fun lme4::glmer} with a logit, probit, or cloglog link.",
      x = wt_models_describe_class(
        model,
        paste0("The censoring model for interval {.val ", label, "}")
      )
    ),
    error_class = c(
      "propensity_wt_models_model_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

# The number of rows a model was fit to: the rows of its model frame, which
# keeps a row of case weight zero that `nobs()` leaves out. A `multinom()` fit
# keeps no frame, and rebuilding one evaluates the fitting call again, so its
# count is read from its fitted values, which it keeps for every row.
wt_models_n_rows <- function(model) {
  if (inherits(model, "multinom")) {
    return(NROW(model$fitted.values))
  }
  nrow(stats::model.frame(model))
}

# The columns of `.data` a model reads: those in its formula, and those its
# case weights are computed from.
wt_models_model_columns <- function(model, data) {
  intersect(
    unique(c(
      all.vars(wt_models_formula(model)),
      all.vars(stats::getCall(model)$weights)
    )),
    names(data)
  )
}

# The rows of `.data` the treatment model was fit to, as `ipw()` places them: a
# fit drops each row missing a value it reads, so its rows are those complete
# over the columns it reads, and their count has to be the fit's own.
wt_models_treatment_rows <- function(
  treatment,
  data,
  call = rlang::caller_env()
) {
  columns <- wt_models_model_columns(treatment, data)
  rows <- if (length(columns) == 0) {
    rep(TRUE, nrow(data))
  } else {
    stats::complete.cases(data[columns])
  }

  n_fit <- wt_models_n_rows(treatment)
  if (sum(rows) == n_fit) {
    return(rows)
  }

  abort(
    c(
      "{.arg .data} must hold the rows {.arg treatment} was fit to.",
      x = "{.arg treatment} was fit to {n_fit} row{?s}, and \\
      {sum(rows)} row{?s} of {.arg .data} {?is/are} complete over the \\
      columns it reads.",
      i = "Supply the data frame the treatment model was fit to."
    ),
    error_class = c(
      "propensity_wt_models_rows_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

# The rows of `.data` the treatment model was fit to, read again from a record
# that has already been checked.
wt_models_rows <- function(x) {
  if (length(x$censoring) > 0) {
    return(x$at_risk[, 1])
  }
  wt_models_treatment_rows(x$treatment, x$data)
}

wt_models_sampling_weights <- function(
  quo,
  data,
  rows,
  call = rlang::caller_env()
) {
  if (rlang::quo_is_null(quo)) {
    return(NULL)
  }

  s <- rlang::eval_tidy(quo, data = data)
  if (is.null(s)) {
    return(NULL)
  }

  abort_weights <- function(problem, found) {
    abort(
      c(problem, x = found),
      error_class = c(
        "propensity_sampling_weights_error",
        "propensity_wt_models_error"
      ),
      call = call,
      .envir = parent.frame()
    )
  }

  if (!is.numeric(s) || !is.null(dim(s))) {
    abort_weights(
      "{.arg .sampling_weights} must be a numeric vector or a numeric column \\
      of {.arg .data}.",
      "It is {.cls {class(s)[[1]]}}."
    )
  }

  if (length(s) != nrow(data)) {
    abort_weights(
      "{.arg .sampling_weights} must hold one value per row of {.arg .data}.",
      "It has {length(s)} value{?s}, and {.arg .data} has {nrow(data)} \\
      row{?s}."
    )
  }

  s <- as.double(s)
  bad_values <- list(
    list(is.na(s), "must not be missing", "missing"),
    list(is.infinite(s), "must be finite", "infinite"),
    list(!is.na(s) & s < 0, "must not be negative", "negative")
  )
  for (check in bad_values) {
    bad <- check[[1]]
    if (any(bad)) {
      n_bad <- sum(bad)
      positions <- utils::head(which(bad), 5)
      kind <- check[[3]]
      abort_weights(
        paste0("{.arg .sampling_weights} ", check[[2]], "."),
        "{n_bad} value{?s} {?is/are} {kind}, at {cli::qty(n_bad)}row{?s} {.val {positions}}\\
        {if (n_bad > 5) ' and more' else ''}."
      )
    }
  }

  if (any(rows) && all(s[rows] == 0)) {
    abort_weights(
      "{.arg .sampling_weights} must not all be zero.",
      "Every row the treatment model was fit to has a sampling weight of \\
      zero, so the weights would describe no population."
    )
  }

  s
}

# A censoring indicator as `TRUE` for a unit censored in the interval and
# `FALSE` for one that remained uncensored, coded as `wt_cens()` codes it: 1,
# `TRUE`, or the second level of a two-level factor is censored. `NULL` for a
# column in any other coding.
wt_models_code_indicator <- function(x) {
  if (is.logical(x)) {
    return(as.vector(x))
  }
  if (is.factor(x)) {
    if (nlevels(x) != 2) {
      return(NULL)
    }
    return(as.integer(x) == 2L)
  }
  if (is.numeric(x) && is.null(dim(x)) && all(x[!is.na(x)] %in% c(0, 1))) {
    return(x == 1)
  }
  NULL
}

# The censoring indicator a censoring model fits, read from `.data`. The
# response has to be a column for the risk sets to be read from it, so a
# response computed in the formula is refused rather than evaluated.
wt_models_indicator <- function(model, label, data, call) {
  response <- wt_models_formula(model)[[2]]
  name <- if (is.name(response)) as.character(response)

  if (is.null(name) || !name %in% names(data)) {
    abort(
      c(
        "Each censoring model's response must be a column of {.arg .data}.",
        x = "The response of the censoring model for interval {.val {label}} \\
        is {.code {deparse1(response)}}.",
        i = "Store the censoring indicator of each interval as a column of \\
        {.arg .data}, and fit the model to that column."
      ),
      error_class = c(
        "propensity_wt_models_indicator_error",
        "propensity_wt_models_error"
      ),
      call = call
    )
  }

  coded <- wt_models_code_indicator(data[[name]])
  if (is.null(coded)) {
    abort(
      c(
        "Each censoring indicator must be coded 0 and 1, as a logical, or as \\
        a two-level factor.",
        x = "{.field {name}}, the response of the censoring model for interval \\
        {.val {label}}, is {.cls {class(data[[name]])[[1]]}} in another \\
        coding.",
        i = "Code a unit censored in the interval as 1 and a unit that \\
        remained uncensored as 0."
      ),
      error_class = c(
        "propensity_wt_models_indicator_error",
        "propensity_wt_models_error"
      ),
      call = call
    )
  }

  list(name = name, censored = coded)
}

# The risk sets the indicators describe. Interval 1's is every row the
# treatment model was fit to, and interval k's is the units of interval k - 1's
# that were not censored in it. An indicator must be known for every unit at
# risk, and must be missing for every unit censored earlier: a value there says
# either that a censored unit came back, or that the indicators carry a value
# forward, and either way the data are not in the shape the risk sets assume.
wt_models_risk_sets <- function(
  censoring,
  labels,
  data,
  rows,
  call = rlang::caller_env()
) {
  n <- nrow(data)
  k_total <- length(censoring)
  at_risk <- matrix(FALSE, nrow = n, ncol = k_total)
  colnames(at_risk) <- labels
  censored_in <- rep(NA_integer_, n)
  indicators <- vector("list", k_total)

  risk <- rows
  for (k in seq_len(k_total)) {
    label <- labels[[k]]
    indicator <- wt_models_indicator(censoring[[k]], label, data, call = call)
    indicators[[k]] <- indicator
    censored <- indicator$censored
    name <- indicator$name

    missing_at_risk <- risk & is.na(censored)
    if (any(missing_at_risk)) {
      n_bad <- sum(missing_at_risk)
      positions <- utils::head(which(missing_at_risk), 5)
      abort(
        c(
          "Each censoring indicator must be known for every unit at risk in \\
          its interval.",
          x = "{.field {name}} is missing for {n_bad} unit{?s} at risk in \\
          interval {.val {label}}, at {cli::qty(n_bad)}row{?s} {.val {positions}}\\
          {if (n_bad > 5) ' and more' else ''}.",
          i = "A unit is at risk in an interval when the treatment model was \\
          fit to it and it was not censored in an earlier interval."
        ),
        error_class = c(
          "propensity_wt_models_risk_set_error",
          "propensity_wt_models_error"
        ),
        call = call
      )
    }

    after_censoring <- rows & !risk & !is.na(censored)
    if (any(after_censoring)) {
      n_bad <- sum(after_censoring)
      positions <- utils::head(which(after_censoring), 5)
      abort(
        c(
          "Each censoring indicator must be missing for units censored in an \\
          earlier interval.",
          x = "{.field {name}} has a value for {n_bad} unit{?s} censored \\
          before interval {.val {label}}, at {cli::qty(n_bad)}row{?s} {.val {positions}}\\
          {if (n_bad > 5) ' and more' else ''}.",
          i = "Censoring is read as permanent: a unit censored in one \\
          interval is not at risk in any later one. Set its later indicators \\
          to {.code NA}."
        ),
        error_class = c(
          "propensity_wt_models_risk_set_error",
          "propensity_wt_models_error"
        ),
        call = call
      )
    }

    at_risk[, k] <- risk
    newly <- risk & censored %in% TRUE
    censored_in[newly] <- k
    risk <- risk & !newly
  }

  list(at_risk = at_risk, censored_in = censored_in, indicators = indicators)
}

# A model's fitted values on the scale of its linear predictor, one for each
# row it was fit to. A fit under `na.exclude` reports its predictions padded to
# the frame it was given, so the rows it dropped are taken out again.
wt_models_fitted_link <- function(model) {
  if (inherits(model, "glm")) {
    return(as.vector(model$linear.predictors))
  }
  wt_models_unpadded(model, as.vector(stats::predict(model, type = "link")))
}

wt_models_fitted_response <- function(model) {
  if (inherits(model, "glm")) {
    return(as.vector(model$fitted.values))
  }
  wt_models_unpadded(model, as.vector(stats::fitted(model)))
}

wt_models_unpadded <- function(model, x) {
  n_fit <- wt_models_n_rows(model)
  if (length(x) == n_fit) {
    return(x)
  }
  omitted <- attr(stats::model.frame(model), "na.action")
  x[-as.integer(omitted)]
}

# Whether a censoring model was fit to its risk set: as many rows as there are
# units at risk, its response the indicator `.data` holds for them, and its
# predictions rebuilt from those rows of `.data` its fitted values, in order.
# Predictions are compared on the scale of the linear predictor, against the
# sizes of the terms that add up to it, as `check_outcome_data_rows()` compares
# them.
check_wt_models_censoring_rows <- function(
  model,
  label,
  data,
  indicator,
  risk,
  rows,
  call = rlang::caller_env()
) {
  n_fit <- wt_models_n_rows(model)
  n_risk <- sum(risk)

  if (n_fit != n_risk) {
    all_units <- n_fit == sum(rows) && n_risk < sum(rows)
    fewer <- n_fit < n_risk
    abort(
      c(
        "Each censoring model must be fit to the units at risk in its \\
        interval.",
        x = "The censoring model for interval {.val {label}} was fit to \\
        {n_fit} row{?s}, and {n_risk} unit{?s} {?is/are} at risk at its start.",
        i = if (all_units) {
          "It was fit to every unit the treatment model was fit to, \\
          including those censored in an earlier interval."
        } else if (fewer) {
          "A model drops each unit missing a covariate it reads, so a unit at \\
          risk with a missing covariate has to be one the treatment model \\
          dropped as well."
        },
        i = "Fit it to the units not censored before the interval. A model \\
        of {.field {indicator$name}} fit to {.arg .data}, with \\
        {.field {indicator$name}} missing for those units, drops them."
      ),
      error_class = c(
        "propensity_wt_models_rows_error",
        "propensity_wt_models_error"
      ),
      call = call
    )
  }

  risk_data <- data[risk, , drop = FALSE]
  fitted_censored <- wt_models_code_indicator(
    stats::model.response(stats::model.frame(model))
  )
  differs <- if (is.null(fitted_censored)) {
    rep(TRUE, n_risk)
  } else {
    rows_values_differ(indicator$censored[risk], fitted_censored)
  }

  # A mixed model keeps no contrasts in a list element, and its fixed-effect
  # design is rebuilt by its own method.
  contrasts <- if (!isS4(model)) names(model$contrasts)
  rebuilt <- tryCatch(
    as.vector(stats::predict(
      model,
      newdata = drop_contrasts_attrs(risk_data, contrasts),
      type = "link"
    )),
    error = function(e) NULL
  )
  differs <- differs |
    if (is.null(rebuilt)) {
      rep(TRUE, n_risk)
    } else {
      rows_values_differ(
        rebuilt,
        wt_models_fitted_link(model),
        scale = wt_models_term_scale(model)
      )
    }

  if (!any(differs)) {
    return(invisible(TRUE))
  }

  n_differ <- sum(differs)
  abort(
    c(
      "Each censoring model must be fit to the units at risk in its \\
      interval, in the order {.arg .data} holds them.",
      x = "For the censoring model for interval {.val {label}}, {n_differ} of \\
      {n_risk} unit{?s} at risk in {.arg .data} {cli::qty(n_differ)} \\
      {?does/do} not match the row the model was fit to.",
      i = "The model was fit to other units, or to the same units in another \\
      order. Fit it to the rows of {.arg .data} at risk in the interval."
    ),
    error_class = c(
      "propensity_wt_models_rows_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

# The sum of the sizes of the terms in each fitted linear predictor, or `NULL`
# for a fit whose design cannot be read this way.
wt_models_term_scale <- function(model) {
  if (!inherits(model, "glm")) {
    return(NULL)
  }
  tryCatch(
    {
      size <- as.vector(
        abs(stats::model.matrix(model)) %*% abs(stats::coef(model))
      )
      offset <- stats::model.offset(stats::model.frame(model))
      if (is.null(offset)) size else size + abs(offset)
    },
    error = function(e) NULL
  )
}

# The prior case weights a model was fit with, one for each row it was fit to,
# or `NULL` for a fit that records none.
wt_models_prior_weights <- function(model) {
  prior <- if (inherits(model, "merMod")) {
    stats::weights(model, type = "prior")
  } else {
    ipw_model_prior_weights(model)
  }
  if (is.null(prior)) {
    return(NULL)
  }
  wt_models_unpadded(model, as.double(prior))
}

# Every model has to be fit with the sampling weights as its case weights, up
# to a constant, over the rows it was fit to. Each model's equations are read
# with the sampling weights when the stack is solved, so a model fit without
# them, or with other weights, has coefficients those equations do not have as
# their root. A model fit without case weights is the same as one fit with
# weights of one, which are proportional to the sampling weights only when
# those are constant over its rows.
check_wt_models_case_weights <- function(
  model,
  what,
  sampling_weights,
  call = rlang::caller_env()
) {
  prior <- wt_models_prior_weights(model)
  unweighted <- is.null(prior) || all(prior == 1)
  if (is.null(prior)) {
    prior <- rep(1, length(sampling_weights))
  }

  matches <- length(prior) == length(sampling_weights) &&
    sampling_weights_proportional(prior, sampling_weights)

  if (matches) {
    check_model_rlm_case_weights(model, call = call)
    return(invisible(TRUE))
  }

  abort(
    c(
      "Every model in {.fun wt_models} must be fit with \\
      {.arg .sampling_weights} as its case weights.",
      x = if (unweighted) {
        "The {what} was fit without case weights."
      } else {
        "The {what} was fit with case weights that are not proportional to \\
        {.arg .sampling_weights} over its rows."
      },
      i = "Refit it with {.code weights} set to the sampling weights."
    ),
    error_class = c(
      "propensity_sampling_weights_model_error",
      "propensity_sampling_weights_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

# ---- weights -----------------------------------------------------------------

# The weight functions the container answers, by estimand, and the treatment
# types each one supports.
wt_models_weight_fns <- function(estimand) {
  switch(
    estimand,
    ate = wt_ate,
    att = wt_att,
    atu = wt_atu,
    atm = wt_atm,
    ato = wt_ato,
    entropy = wt_entropy
  )
}

wt_models_estimand_types <- list(
  ate = c("binary", "categorical", "continuous"),
  att = c("binary", "categorical"),
  atu = c("binary", "categorical"),
  atm = c("binary", "categorical"),
  ato = c("binary", "categorical"),
  entropy = c("binary", "categorical")
)

# The arguments a method was called with, by name, leaving out the container
# itself. An argument left at its default is not passed on, so the treatment
# model's own method applies its own default, which for `exposure_type` is a
# different set of choices.
wt_models_supplied_args <- function(env, names, ...) {
  names <- setdiff(names, c(".propensity", "..."))
  supplied <- names[
    !vapply(
      names,
      function(name) eval(call("missing", as.name(name)), env),
      logical(1)
    )
  ]
  c(mget(supplied, envir = env), list(...))
}

# The weights of the container for one estimand: the treatment weights times
# the censoring factor, one value for each row of `.data`.
wt_models_weights <- function(x, estimand, args, call = rlang::caller_env()) {
  fn_name <- paste0("wt_", estimand)

  for (arg in c(".exposure", ".sampling_weights")) {
    if (!is.null(args[[arg]])) {
      abort(
        c(
          "{.fun {fn_name}} reads {.arg {arg}} from the {.cls wt_models} \\
          record, so it cannot be supplied here.",
          i = if (identical(arg, ".exposure")) {
            "The treatment is the response of the treatment model."
          } else {
            "Supply sampling weights to {.fun wt_models}."
          }
        ),
        error_class = c(
          "propensity_wt_models_args_error",
          "propensity_wt_models_error"
        ),
        call = call
      )
    }
  }
  args[c(".exposure", ".sampling_weights")] <- NULL

  if (!x$treatment_type %in% wt_models_estimand_types[[estimand]]) {
    type <- x$treatment_type
    abort(
      c(
        "{.fun {fn_name}} does not support a {type} treatment.",
        i = "{.fun wt_ate} is the weight function for a continuous treatment."
      ),
      error_class = c(
        "propensity_wt_models_estimand_error",
        "propensity_wt_models_error"
      ),
      call = call
    )
  }

  treatment_weights <- wt_models_treatment_weights(x, estimand, args)
  if (length(x$censoring) == 0) {
    return(treatment_weights)
  }

  treatment_weights * wt_models_censoring_weights(x)
}

# What the weight function returns for the treatment model, placed in the rows
# of `.data` it was fit to. A fit under `na.exclude` reports its weights at the
# length of the frame it was given, which is `.data`, and is placed as it is;
# any other is placed in its rows, with `NA` elsewhere.
wt_models_treatment_weights <- function(x, estimand, args) {
  model <- x$treatment
  rows <- wt_models_rows(x)
  n <- nrow(x$data)
  fn <- wt_models_weight_fns(estimand)

  padded <- wt_models_padded_length(model) == n
  s <- x$sampling_weights
  if (!is.null(s)) {
    args$.sampling_weights <- if (padded) s else s[rows]
  }

  weights <- if (inherits(model, "merMod")) {
    wt_models_mixed_treatment_weights(fn, model, args)
  } else {
    rlang::exec(fn, model, !!!args)
  }

  if (padded) {
    return(weights)
  }

  positions <- rep(NA_integer_, n)
  positions[rows] <- seq_len(sum(rows))
  weights[positions]
}

# The length of the predictions a model reports: one per row it was fit to,
# or, under `na.exclude`, one per row of the frame it was given.
wt_models_padded_length <- function(model) {
  if (inherits(model, "merMod")) {
    return(length(stats::fitted(model)))
  }
  length(pad_dropped_rows(model, seq_len(wt_models_n_rows(model))))
}

# A binary treatment fit by a mixed model is weighted from its fitted
# probabilities, which include the estimated random effects. They are the
# probabilities of the level the response's coding treats as focal, so naming
# the other level means reading their complement, as the model methods do.
wt_models_mixed_treatment_weights <- function(fn, model, args) {
  frame <- stats::model.frame(model)
  exposure <- stats::naresid(
    attr(frame, "na.action"),
    stats::model.response(frame)
  )
  propensity <- as.vector(stats::fitted(model))

  focal <- if (is.null(args$.focal_level)) args$.treated else args$.focal_level
  reference <- if (is.null(args$.reference_level)) {
    args$.untreated
  } else {
    args$.reference_level
  }
  if (
    !resolved_focal_is_default(
      exposure,
      .focal_level = focal,
      .reference_level = reference
    )
  ) {
    propensity <- 1 - propensity
  }

  if (is.null(args$exposure_type)) {
    args$exposure_type <- "binary"
  }
  rlang::exec(fn, .propensity = propensity, .exposure = exposure, !!!args)
}

# The censoring factor of every row of `.data`, as censoring weights that
# record it: the product over the intervals a unit was at risk in of the
# reciprocal of its probability of remaining uncensored, 0 for a unit censored
# in any interval, and `NA` for a row the treatment model was not fit to. It
# carries no sampling weights.
wt_models_censoring_weights <- function(x) {
  n <- nrow(x$data)
  rows <- wt_models_rows(x)
  factor <- rep(1, n)
  for (k in seq_along(x$censoring)) {
    risk <- x$at_risk[, k]
    p <- wt_models_fitted_response(x$censoring[[k]])
    factor[risk] <- factor[risk] / (1 - p)
  }

  censored <- !is.na(x$censored_in)
  factor[censored] <- 0
  factor[!rows] <- NA_real_
  censored[!rows] <- NA

  weights <- psw(factor, "uncensored")
  attr(weights, "psw_censoring_meta") <- new_censoring_meta(
    censored = censored,
    factor = factor,
    stabilized = FALSE,
    intervals = length(x$censoring)
  )
  weights
}

#' @export
wt_ate.wt_models <- function(
  .propensity,
  .exposure = NULL,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .sampling_weights = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  args <- wt_models_supplied_args(
    rlang::current_env(),
    rlang::fn_fmls_names(),
    ...
  )
  wt_models_weights(.propensity, "ate", args, call = rlang::current_env())
}

#' @export
wt_att.wt_models <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sampling_weights = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  args <- wt_models_supplied_args(
    rlang::current_env(),
    rlang::fn_fmls_names(),
    ...
  )
  wt_models_weights(.propensity, "att", args, call = rlang::current_env())
}

#' @export
wt_atu.wt_models <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sampling_weights = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  args <- wt_models_supplied_args(
    rlang::current_env(),
    rlang::fn_fmls_names(),
    ...
  )
  wt_models_weights(.propensity, "atu", args, call = rlang::current_env())
}

#' @export
wt_atm.wt_models <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sampling_weights = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  args <- wt_models_supplied_args(
    rlang::current_env(),
    rlang::fn_fmls_names(),
    ...
  )
  wt_models_weights(.propensity, "atm", args, call = rlang::current_env())
}

#' @export
wt_ato.wt_models <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sampling_weights = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  args <- wt_models_supplied_args(
    rlang::current_env(),
    rlang::fn_fmls_names(),
    ...
  )
  wt_models_weights(.propensity, "ato", args, call = rlang::current_env())
}

#' @export
wt_entropy.wt_models <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sampling_weights = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  args <- wt_models_supplied_args(
    rlang::current_env(),
    rlang::fn_fmls_names(),
    ...
  )
  wt_models_weights(.propensity, "entropy", args, call = rlang::current_env())
}
