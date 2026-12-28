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
