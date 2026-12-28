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
#' A product of a censoring weight with treatment weights carries the record
#' unchanged. The product is the treatment weights times a censoring factor,
#' so its stabilization, its stabilization score, and its numerator model are
#' those of the treatment weights, while the record keeps the censoring
#' factor's own stabilization. What the treatment weights record about their
#' exposure, its type ([exposure_type()]), the density record of a continuous
#' exposure ([density_meta()]), and the attributes of a categorical exposure,
#' is kept as well, without the warning a disagreement with the censoring
#' indicator's own exposure type would otherwise raise. Its label names the
#' treatment part first and `"uncensored"` once, whatever the order of the
#' operands: both
#' `wt_ate(ps) * wt_cens(cm)` and `wt_cens(cm) * wt_ate(ps)` are labeled
#' `"ate, uncensored"`. A modifier stays with the single `"uncensored"`, so
#' censoring weights from a trimmed score times other censoring weights are
#' labeled `"uncensored; trimmed"`. Such a product is marked as
#' sampling-weighted when exactly one operand is, since the sampling weights
#' are then carried once.
#'
#' A product of two censoring weights, such as those of two follow-up
#' intervals, records a unit as censored when either factor does, multiplies
#' the factors with 0 wherever either records the unit censored, and adds the
#' numbers of intervals. A missing factor for a unit censored in another
#' interval therefore leaves the record's factor 0, although the weight itself
#' is missing there. The product is stabilized when both factors are, unless
#' exactly one operand also names a treatment estimand, whose stabilization
#' then stands for the product.
#'
#' Weights that name no estimand name no treatment either, so in a product with
#' censoring weights they do not stand for the treatment: the product is
#' stabilized only when both operands are, and its other attributes follow the
#' general rules in [psw], whatever the order of the operands.
#'
#' A record is carried only when every censoring factor in a product records
#' itself. A product of a recorded factor with weights whose label names
#' `"uncensored"` but that carry no record, such as censoring weights whose
#' record a [vctrs::vec_slice()], `dplyr::arrange()`, or `dplyr::filter()`
#' dropped, a continuous `wt_cens()`, or a `psw` labeled `"uncensored"` by
#' hand, has no record, since the record could not say which units the other
#' factor censored. Such a product is no censoring product, so its
#' stabilization, its sampling-weight mark, and its exposure records also
#' follow the general rules for arithmetic in [psw].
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
# treatment estimand. Where no operand is the treatment part, such as weights
# that name no estimand at all, the product is stabilized only when both are,
# and the general merge settles the rest, so the order of the operands changes
# nothing.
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
