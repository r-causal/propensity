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
#' The record is a list of five fields:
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
#' * `modified`: how the censoring scores were modified before the factor was
#'   built, a character vector holding any of `"trimmed"`, `"truncated"`, and
#'   `"calibrated"`, and empty for scores used as fitted. Censoring weights built
#'   from a [ps_trim()], [ps_trunc()], or [ps_calibrate()] object record it here.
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
#' and numerator model are those of the treatment weights. So are the marks
#' [is_ps_trimmed()], [is_ps_truncated()], and [is_ps_calibrated()] read, and
#' the records of the modification behind them: a modified censoring score is
#' recorded in the `modified` field of the record instead. The `stabilized`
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
#' for that unit, although its weight is missing. Its `modified` field lists
#' every modification either record lists. The result is stabilized when both
#' sets of weights are, and marked as built from trimmed, truncated, or
#' calibrated scores when either is. If exactly one of them also names a
#' treatment estimand, the result has the stabilization and those marks of that
#' operand instead.
#'
#' Weights that name no estimand are not read as treatment weights. When they
#' are multiplied by censoring weights, the result is stabilized only when both
#' sets of weights are, it is marked as built from trimmed, truncated, or
#' calibrated scores when either is, and it is marked as sampling-weighted when
#' exactly one of the two is. The general rules in [psw] apply to its other
#' attributes.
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
#' [ipw()] reads the censored units and the censoring factor from the record
#' of outcome weights such as `wt_ate(ps) * wt_cens(cm)`, and refuses weights
#' whose label names `"uncensored"` but that carry no censoring record.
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

new_censoring_meta <- function(
  censored,
  factor,
  stabilized,
  intervals = 1L,
  modified = character(0)
) {
  list(
    censored = censored,
    factor = factor,
    stabilized = stabilized,
    intervals = as.integer(intervals),
    modified = modified
  )
}

# The modifications a censoring record names. A record written before the field
# existed names none.
censoring_record_modified <- function(meta) {
  modified <- meta$modified
  if (is.null(modified)) character(0) else modified
}

# Censoring weights built from a modified score, with the modification written
# into their record. The marks on the weights name it as well, but a product
# with treatment weights takes its marks from the treatment weights alone, so
# the record is where the modification of the censoring score is kept.
note_censoring_modification <- function(wts) {
  meta <- censoring_meta(wts)
  if (is.null(meta)) {
    return(wts)
  }

  marks <- c(
    trimmed = is_ps_trimmed(wts),
    truncated = is_ps_truncated(wts),
    calibrated = is_ps_calibrated(wts)
  )
  meta$modified <- union(censoring_record_modified(meta), names(marks)[marks])
  attr(wts, "psw_censoring_meta") <- meta
  wts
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
    intervals = x$intervals + y$intervals,
    modified = union(
      censoring_record_modified(x),
      censoring_record_modified(y)
    )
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
# product is stabilized and on what, and whether it is marked as built from a
# trimmed, truncated, or calibrated score: those marks describe the treatment
# weights, and a modified censoring score is named in the record instead. With
# one record, the other operand is the treatment part when its label names a
# treatment estimand. With a record on both sides, the treatment part is the
# one operand whose label names a treatment estimand. When no operand is the
# treatment part, as for weights that name no estimand, the product is
# stabilized only when both operands are, the modification marks are set when
# either operand's are, the sampling-weight mark follows the rule below, and
# the general merge decides the remaining attributes, so the order of the
# operands does not change the result.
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

  marks <- function(fn) {
    if (is.null(treatment)) fn(x) || fn(y) else fn(treatment)
  }

  list(
    record = record,
    treatment = treatment,
    stabilized = if (is.null(treatment)) {
      is_stabilized(x) && is_stabilized(y)
    } else {
      is_stabilized(treatment)
    },
    trimmed = marks(is_ps_trimmed),
    truncated = marks(is_ps_truncated),
    calibrated = marks(is_ps_calibrated),
    sampling_weighted = xor(is_sampling_weighted(x), is_sampling_weighted(y))
  )
}

# The carried attributes of a censoring product: the record, and, from the
# treatment operand, everything that describes the treatment in place of
# whatever the merge of the two operands settled on: its stabilization score
# and numerator model, the records of a trimmed, truncated, or calibrated
# treatment score, and its exposure records, the exposure type, the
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
  "ps_trim_meta",
  "ps_trunc_meta",
  psw_calib_attr,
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
#' interval k does not change the risk sets: it can be `NA`, or 1 when the
#' indicators carry the censoring forward, and a 0 is refused. Covariates that
#' change over time are stored as one column per interval, such as `l1`, `l2`,
#' and `l3`.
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
#' missing. With indicators that carry the censoring forward, fit each model to
#' a subset, such as `subset = c1 == 0`.
#'
#' When the treatment model dropped rows, such as units missing a covariate it
#' reads, those units are at risk in no interval. Each censoring model must be
#' fit to exactly its risk set, which starts from the rows the treatment model
#' was fit to. Fit each censoring model to rows of the same `.data`, leaving
#' those units out: for a covariate `x2` that only the treatment model reads,
#' `subset = !is.na(x2)` does this. A censoring model fit to one of those
#' units, or one that drops a unit at risk because a covariate it reads is
#' missing there, is refused, since it was not fit to its risk set. In the
#' second case, remove from `.data` the units at risk with that covariate
#' missing, then fit every model to what remains and build the record from it.
#' A covariate of a later interval may be missing for a unit censored before
#' it, since that unit is not at risk there.
#'
#' # What is checked
#'
#' * The treatment model is one of the supported classes, and each censoring
#'   model is a binomial [stats::glm()] or `lme4::glmer()` with a logit,
#'   probit, or complementary log-log link.
#' * The treatment model was fit to the rows of `.data` that are complete over
#'   the columns it reads, in the order `.data` holds them: its response must
#'   be the one `.data` holds for those rows, and its predictions rebuilt from
#'   them must reproduce its fitted values. A binomial [stats::glm()] with a
#'   two-column response is refused, since it counts successes and failures
#'   rather than modeling a binary treatment.
#' * Each censoring model's response is an indicator column of `.data`, coded
#'   as described above, with a value for every unit at risk. A 0 for a unit
#'   censored in an earlier interval is refused, since a censored unit is taken
#'   to remain censored.
#' * Each censoring model was fit to its risk set. The number of rows in its
#'   model frame must equal the number of units at risk, and its predictions
#'   rebuilt from those rows of `.data` must reproduce its fitted values, so
#'   the rows have to be in the order of `.data` as well.
#' * With `.sampling_weights`, every model was fit with case weights
#'   proportional to the sampling weights over its rows. A model fit without
#'   case weights is refused unless the sampling weights are constant over its
#'   rows, and so is a `MASS::rlm()` treatment model fit with case weights under
#'   its default `wt.method = "inv.var"`, which reads them as inverse variances.
#'   Over the rows the treatment model was fit to, the sampling weights must be
#'   finite and not negative, and they must not all be zero over the rows of any
#'   one model. A unit with sampling weight 0 is allowed. The sampling weights
#'   of the other rows of `.data` are not read.
#'
#' Each refusal is an error of class `propensity_wt_models_error`, along with
#' a class naming the problem: `propensity_wt_models_data_error`,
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
#' Without `.sampling_weights`, a model fit with case weights is accepted, and
#' the weights are built from its fitted values with no sampling weights
#' multiplied in. [ipw()] refuses to stack a record in which a model's case
#' weights vary, so to estimate effects with `ipw()` from such models, supply
#' their case weights as `.sampling_weights` as well.
#'
#' The estimand of the weights is the treatment estimand followed by
#' `"uncensored"`, such as `"ate, uncensored"`, when there is at least one
#' censoring model, and the treatment estimand alone when there is none. The
#' censoring factor is recorded on the weights (see [censoring_meta()]), with
#' `stabilized = FALSE` and `intervals` set to the number of censoring models,
#' and the weights keep the stabilization, numerator model, exposure records,
#' and sampling-weight mark of the treatment weights. The censoring factor is
#' not stabilized. Every unit uncensored through follow-up was at risk in every
#' interval, so a stabilizer that does not depend on covariates would multiply
#' all of their weights by the same constant and change no estimate.
#'
#' `wt_ate()` supports every treatment type. `wt_att()`, `wt_atu()` (and its
#' alias `wt_atc()`), `wt_atm()`, `wt_ato()`, and `wt_entropy()` support binary
#' and categorical treatments, and refuse a continuous one with an error of
#' class `propensity_wt_models_estimand_error`. The treatment and the sampling
#' weights are read from the record, so supplying `.exposure` or
#' `.sampling_weights` to a weight function is refused with an error of class
#' `propensity_wt_models_args_error`. Errors of both classes also have class
#' `propensity_wt_models_error`.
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
#'   An expression that evaluates to `NULL` is refused, so write `NULL` itself
#'   for no sampling weights, or pass the argument on with `{{ }}` from a
#'   function of your own.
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
  check_wt_models_treatment_fit(treatment, .data, rows, call = call)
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
      i = "The units at risk in each interval are read from the rows of \\
      {.arg .data}."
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
  if (identical(type, "binary") && inherits(treatment, "glm")) {
    response <- stats::model.response(stats::model.frame(treatment))
    if (!is.null(dim(response)) && NCOL(response) > 1) {
      abort(
        c(
          "{.arg treatment} must model a binary treatment.",
          x = "{.arg treatment} is a binomial {.fun glm} with a two-column \\
          response, which counts successes and failures.",
          i = "Fit the model to the treatment itself, one row per unit."
        ),
        error_class = c(
          "propensity_wt_models_model_error",
          "propensity_wt_models_error"
        ),
        call = call
      )
    }
  }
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

# Which of the rows placed against a treatment model disagree with the rows it
# was fit to: the response the rows hold against the one the model was fit to,
# and the predictions its coefficients give from them against its fitted values.
# `ipw()` reads the treatment model's rows of `.data` the same way.
wt_models_treatment_differs <- function(treatment, row_data) {
  observed <- tryCatch(
    {
      formula <- wt_models_formula(treatment)
      eval(formula[[2]], row_data, environment(formula))
    },
    error = function(e) NULL
  )
  wt_models_rows_differ(
    treatment,
    row_data,
    observed,
    wt_models_fitted_treatment(treatment)
  )
}

# Whether the treatment model was fit to its rows of `.data` in the order
# `.data` holds them: its response has to be the one `.data` holds for them, and
# the predictions its coefficients give from them have to be its fitted values.
# A fit to the same rows in another order has the same count, and its weights
# would go to the wrong units.
check_wt_models_treatment_fit <- function(
  treatment,
  data,
  rows,
  call = rlang::caller_env()
) {
  differs <- wt_models_treatment_differs(
    treatment,
    data[rows, , drop = FALSE]
  )
  if (!any(differs)) {
    return(invisible(TRUE))
  }

  outside <- wt_models_outside_columns(treatment, data)
  if (length(outside) > 0) {
    abort_wt_models_outside_columns("{.arg treatment}", outside, call = call)
  }

  n_differ <- sum(differs)
  n_rows <- length(differs)
  abort(
    c(
      "{.arg .data} must hold the rows {.arg treatment} was fit to, in the \\
      order it was fit to them.",
      x = "{n_differ} of {n_rows} row{?s} {cli::qty(n_differ)}{?does/do} not \\
      match the rows {.arg treatment} was fit to.",
      i = "{.arg treatment} was fit to other rows, or to the same rows in \\
      another order. Supply the data frame it was fit to."
    ),
    error_class = c(
      "propensity_wt_models_rows_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

# The response a treatment model was fit to, one value per row it was fit to.
# A `multinom()` fit keeps no frame, so its frame is built again from the
# fitting call.
wt_models_fitted_treatment <- function(model) {
  if (inherits(model, "multinom")) {
    return(fmla_extract_left_vctr(model))
  }
  stats::model.response(stats::model.frame(model))
}

# Which rows a model and the rows of `.data` placed against it disagree on: the
# response `.data` holds against the one the model was fit to, and the
# predictions its coefficients give from `.data` against its fitted values.
# Predictions are compared on the scale of the linear predictor, or of the
# probabilities for a `multinom()` fit, against the sizes of the terms that add
# up to each one, as `check_outcome_data_rows()` compares them.
wt_models_rows_differ <- function(model, row_data, observed, fitted) {
  n <- nrow(row_data)
  differs <- if (is.null(observed) || is.null(fitted)) {
    rep(TRUE, n)
  } else {
    rows_values_differ(observed, fitted)
  }

  rebuilt <- wt_models_rebuilt(model, row_data)
  differs |
    if (is.null(rebuilt)) {
      rep(TRUE, n)
    } else {
      rows_values_differ(
        rebuilt,
        wt_models_fitted_values(model),
        scale = wt_models_term_scale(model)
      )
    }
}

# The predictions a model's coefficients give for `newdata`, on the scale
# `wt_models_fitted_values()` reports, or `NULL` when they cannot be computed
# from it, which the callers read as rows that do not match. A fit with an
# aliased coefficient predicts without that coefficient, which is how its fitted
# values were computed. A mixed model keeps no contrasts in a list element, and
# rebuilds its design, random effects included, by its own method.
#
# A warning from the prediction is read as rows that do not match as well. An
# aliased fit warns when a row of `newdata` is outside the space its design
# spans, as when the aliased column has changed since the fit. A fit that read
# a covariate from outside `newdata` predicts from that covariate, at whatever
# length it has, and base R warns when that length is not the number of rows of
# `newdata`; the refusal then names the covariate (see
# `wt_models_outside_columns()`).
wt_models_rebuilt <- function(model, newdata) {
  contrasts <- if (!isS4(model)) names(model$contrasts)
  newdata <- drop_contrasts_attrs(newdata, contrasts)
  tryCatch(
    wt_models_predict(model, newdata),
    error = function(e) NULL,
    warning = function(w) NULL
  )
}

# The variables a model's formula reads that are not columns of `.data` but
# hold a value for each row the fit read, where the formula finds them:
# covariates the fit read from outside `.data`, which its rows cannot be rebuilt
# from. The rows the fit read are the rows it was fit to and those it dropped
# for a missing value. A value of any other length, such as the degree passed to
# `poly()` or the knots passed to `splines::ns()`, is a constant rather than a
# covariate.
wt_models_outside_columns <- function(model, data) {
  formula <- wt_models_formula(model)
  env <- environment(formula)
  if (is.null(env)) {
    env <- globalenv()
  }
  n_read <- wt_models_n_rows(model) + wt_models_n_dropped(model)
  candidates <- setdiff(all.vars(formula), names(data))
  holds_values <- vapply(
    candidates,
    function(name) {
      value <- tryCatch(get(name, envir = env), error = function(e) NULL)
      is.atomic(value) && NROW(value) == n_read
    },
    logical(1)
  )
  candidates[holds_values]
}

# The number of rows a fit dropped for a missing value, as its `na.action`
# records them. A fit that records none dropped none.
wt_models_n_dropped <- function(model) {
  dropped <- tryCatch(stats::na.action(model), error = function(e) NULL)
  length(dropped)
}

# The refusal of a model that read covariates from outside `.data`, which is
# what a rows check that failed for such a model reports. `what` names the
# model, and may refer to `label`, the interval of a censoring model.
abort_wt_models_outside_columns <- function(
  what,
  outside,
  label = NULL,
  call = rlang::caller_env()
) {
  abort(
    c(
      "Every model in {.fun wt_models} must read its covariates from \\
      {.arg .data}.",
      x = paste0(
        what,
        " reads {.var {outside}}, which {?is/are} not {?a column/columns} of ",
        "{.arg .data}."
      ),
      i = "Add {cli::qty(outside)}{?it/them} to {.arg .data}, and fit the \\
      model to {.arg .data}."
    ),
    error_class = c(
      "propensity_wt_models_rows_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

wt_models_predict <- function(model, newdata) {
  if (inherits(model, "multinom")) {
    return(as.matrix(stats::predict(model, newdata = newdata, type = "probs")))
  }
  if (inherits(model, c("glm", "merMod"))) {
    return(as.vector(stats::predict(model, newdata = newdata, type = "link")))
  }
  as.vector(stats::predict(model, newdata = newdata))
}

# A model's fitted values, one for each row it was fit to, on the scale of its
# linear predictor, or of its probabilities for a `multinom()` fit.
wt_models_fitted_values <- function(model) {
  if (inherits(model, "multinom")) {
    return(as.matrix(model$fitted.values))
  }
  if (inherits(model, c("glm", "merMod"))) {
    return(wt_models_fitted_link(model))
  }
  as.vector(model$fitted.values)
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

  abort_weights <- function(problem, found, parent = NULL) {
    abort(
      c(problem, x = found),
      error_class = c(
        "propensity_sampling_weights_error",
        "propensity_wt_models_error"
      ),
      call = call,
      parent = parent,
      .envir = parent.frame()
    )
  }

  s <- tryCatch(
    rlang::eval_tidy(quo, data = data),
    error = function(e) {
      expr <- rlang::as_label(quo)
      problem <- "{.arg .sampling_weights} must be a column of {.arg .data} \\
      or a numeric vector."
      if (rlang::quo_is_symbol(quo)) {
        abort_weights(
          problem,
          "{.code {expr}} is not a column of {.arg .data}, and no object of \\
          that name was found."
        )
      }
      abort_weights(problem, "{.code {expr}} could not be evaluated.", e)
    }
  )
  # An expression that evaluates to `NULL`, such as a misspelled column read
  # with `$`, is a mistake rather than a request for no sampling weights, which
  # is written as `NULL` itself.
  if (is.null(s)) {
    expr <- rlang::as_label(quo)
    abort_weights(
      "{.arg .sampling_weights} must be a column of {.arg .data} or a numeric \\
      vector.",
      "{.code {expr}} is {.code NULL}. Leave {.arg .sampling_weights} out, or \\
      set it to {.code NULL}, for no sampling weights."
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

  # Only the rows the treatment model was fit to are weighted, so a value
  # elsewhere is not read.
  s <- as.double(s)
  bad_values <- list(
    list(rows & is.na(s), "must not be missing", "missing"),
    list(rows & is.infinite(s), "must be finite", "infinite"),
    list(rows & !is.na(s) & s < 0, "must not be negative", "negative")
  )
  for (check in bad_values) {
    bad <- check[[1]]
    if (any(bad)) {
      n_bad <- sum(bad)
      kind <- check[[3]]
      where <- wt_models_rows_text(bad)
      abort_weights(
        paste0("{.arg .sampling_weights} ", check[[2]], "."),
        "{n_bad} value{?s} {?is/are} {kind}, {where}."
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

# Where a problem is, for a refusal to name: every row when there are five or
# fewer, and the first five otherwise.
wt_models_rows_text <- function(bad) {
  positions <- which(bad)
  if (length(positions) <= 5) {
    return(cli::format_inline(
      "at {cli::qty(length(positions))}row{?s} {.val {positions}}"
    ))
  }
  cli::format_inline("the first five at rows {.val {positions[1:5]}}")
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
# risk. For a unit censored earlier it does not change the risk sets: it can be
# missing, or 1 when the indicators carry the censoring forward, and a 0 is
# refused, since it says a censored unit came back, which the risk sets cannot
# describe.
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
      where <- wt_models_rows_text(missing_at_risk)
      abort(
        c(
          "Each censoring indicator must be known for every unit at risk in \\
          its interval.",
          x = "{.field {name}} is missing for {n_bad} unit{?s} at risk in \\
          interval {.val {label}}, {where}.",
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

    returned <- rows & !risk & censored %in% FALSE
    if (any(returned)) {
      n_bad <- sum(returned)
      where <- wt_models_rows_text(returned)
      abort(
        c(
          "A censoring indicator must not return to 0 after a unit is \\
          censored.",
          x = "{.field {name}} is 0 for {n_bad} unit{?s} censored before \\
          interval {.val {label}}, {where}.",
          i = "Censoring is read as permanent: a unit censored in one \\
          interval is not at risk in any later one. Its later indicators can \\
          be {.code NA} or 1."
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

# Takes the rows a fit omitted out of values padded to the length of its data,
# as `na.exclude` pads them. An `lm()`, `glm()`, `gam()`, `rlm()`, or
# `multinom()` fit records the rows it omitted and holds one residual for each
# row it was fit to, so the padded length is read from the fit itself. The data
# of a fit made with `model = FALSE` may have changed since the fit, and a frame
# rebuilt from it would give another count. A mixed model's frame is stored in
# the fit, so its omitted rows are read from there. Values of any other length
# are returned unchanged, so that the mismatch is reported by the check that
# compares the counts rather than hidden by an empty vector.
wt_models_unpadded <- function(model, x) {
  if (!isS4(model) && !is.null(model[["residuals"]])) {
    omitted <- model[["na.action"]]
    padded <- length(x) == NROW(model[["residuals"]]) + length(omitted)
    if (is.null(omitted) || !padded) {
      return(x)
    }
    return(x[-as.integer(omitted)])
  }

  n_fit <- wt_models_n_rows(model)
  if (length(x) == n_fit) {
    return(x)
  }
  omitted <- attr(stats::model.frame(model), "na.action")
  if (is.null(omitted)) {
    return(x)
  }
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
    abort_wt_models_censoring_count(
      model,
      label,
      data,
      indicator,
      risk,
      rows,
      call = call
    )
  }

  risk_data <- data[risk, , drop = FALSE]
  differs <- wt_models_rows_differ(
    model,
    risk_data,
    indicator$censored[risk],
    wt_models_code_indicator(stats::model.response(stats::model.frame(model)))
  )
  if (!any(differs)) {
    return(invisible(TRUE))
  }

  outside <- wt_models_outside_columns(model, data)
  if (length(outside) > 0) {
    abort_wt_models_outside_columns(
      "The censoring model for interval {.val {label}}",
      outside,
      label = label,
      call = call
    )
  }

  n_differ <- sum(differs)
  abort(
    c(
      "Each censoring model must be fit to the units at risk in its \\
      interval, in the order {.arg .data} holds them.",
      x = "For the censoring model for interval {.val {label}}, {n_differ} of \\
      {n_risk} unit{?s} at risk in {.arg .data} {cli::qty(n_differ)} \\
      {?does/do} not match the rows the model was fit to.",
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

# The refusal of a censoring model fit to more or fewer rows than there are
# units at risk, naming what the difference is made of where `.data` shows it.
# When the rows of `.data` complete over the columns the model reads number as
# many as the model was fit to, those are taken as its rows, and the hints
# count the units among them censored earlier, the rows among them the
# treatment model dropped, and the units at risk missing from them. A model fit
# to as many rows as the treatment model, in a frame of its own, is read as one
# fit to every unit.
abort_wt_models_censoring_count <- function(
  model,
  label,
  data,
  indicator,
  risk,
  rows,
  call
) {
  n_fit <- wt_models_n_rows(model)
  n_risk <- sum(risk)
  name <- indicator$name

  columns <- wt_models_model_columns(model, data)
  complete <- if (length(columns) == 0) {
    rep(TRUE, nrow(data))
  } else {
    stats::complete.cases(data[columns])
  }
  censored_earlier <- rows & !risk

  if (sum(complete) == n_fit) {
    n_earlier <- sum(complete & censored_earlier)
    n_dropped <- sum(complete & !rows)
    n_missing <- sum(risk & !complete)
  } else if (n_fit == sum(rows)) {
    n_earlier <- sum(censored_earlier)
    n_dropped <- 0L
    n_missing <- 0L
  } else {
    n_earlier <- 0L
    n_dropped <- 0L
    n_missing <- 0L
  }

  earlier_hint <- if (n_earlier > 0) {
    c(
      i = "It was fit to {n_earlier} unit{?s} censored in an earlier \\
      interval.",
      i = "Fit it to the units not censored before the interval: set \\
      {.field {name}} to {.code NA} for the units censored earlier, or fit it \\
      to a subset of {.arg .data}."
    )
  }
  dropped_hint <- if (n_dropped > 0) {
    c(
      i = "It was fit to {n_dropped} row{?s} the treatment model dropped.",
      i = "A censoring model must also leave out the rows the treatment model \\
      dropped, which are at risk in no interval."
    )
  }
  missing_hint <- if (n_missing > 0) {
    c(
      i = "A covariate it reads is missing for {n_missing} unit{?s} at risk, \\
      so the fit dropped {cli::qty(n_missing)}{?it/them}.",
      i = "Fit every model to the units that are complete over the columns \\
      all of the models read."
    )
  }
  general_hint <- if (n_earlier + n_dropped + n_missing == 0) {
    c(
      i = "The units at risk in an interval are the units the treatment \\
      model was fit to that were not censored in an earlier interval."
    )
  }

  abort(
    c(
      "Each censoring model must be fit to the units at risk in its \\
      interval.",
      x = "The censoring model for interval {.val {label}} was fit to \\
      {n_fit} row{?s}, and {n_risk} unit{?s} {?is/are} at risk at its start.",
      earlier_hint,
      dropped_hint,
      missing_hint,
      general_hint
    ),
    error_class = c(
      "propensity_wt_models_rows_error",
      "propensity_wt_models_error"
    ),
    call = call
  )
}

# The sum of the sizes of the terms in each fitted linear predictor, or `NULL`
# for a fit whose design cannot be read this way. An aliased coefficient is
# missing, and contributes nothing to the fit, so it counts as 0.
wt_models_term_scale <- function(model) {
  if (!inherits(model, "lm") || inherits(model, "gam")) {
    return(NULL)
  }
  tryCatch(
    {
      coefficients <- stats::coef(model)
      coefficients[is.na(coefficients)] <- 0
      size <- as.vector(
        abs(stats::model.matrix(model)) %*% abs(coefficients)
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
  if (length(sampling_weights) > 0 && all(sampling_weights == 0)) {
    abort(
      c(
        "{.arg .sampling_weights} must not all be zero over the rows a model \\
        was fit to.",
        x = "Every row the {what} was fit to has a sampling weight of zero, so \\
        the model describes no population."
      ),
      error_class = c(
        "propensity_sampling_weights_error",
        "propensity_wt_models_error"
      ),
      call = call
    )
  }

  prior <- wt_models_prior_weights(model)
  unweighted <- is.null(prior) || all(prior == 1)
  if (is.null(prior)) {
    prior <- rep(1, length(sampling_weights))
  }

  matches <- length(prior) == length(sampling_weights) &&
    sampling_weights_proportional(prior, sampling_weights)

  if (matches) {
    rlang::try_fetch(
      check_model_rlm_case_weights(model, call = call),
      propensity_sampling_weights_model_error = function(cnd) {
        class(cnd) <- append(
          class(cnd),
          "propensity_wt_models_error",
          after = match("propensity_error", class(cnd)) - 1L
        )
        rlang::cnd_signal(cnd)
      }
    )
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
wt_models_weights <- function(
  x,
  estimand,
  args,
  call = rlang::caller_env(),
  user_env = rlang::caller_env(2)
) {
  fn_name <- paste0("wt_", estimand)

  # The deprecated level arguments are translated here, against the caller's
  # environment, so the deprecation names the call the user wrote rather than
  # one made inside this package.
  if (!is.null(args$.treated) || !is.null(args$.untreated)) {
    levels <- handle_focal_deprecation(
      args$.focal_level,
      args$.reference_level,
      args$.treated,
      args$.untreated,
      fn_name,
      user_env = user_env
    )
    args[c(".treated", ".untreated")] <- NULL
    args[".focal_level"] <- list(levels$.focal_level)
    args[".reference_level"] <- list(levels$.reference_level)
    args <- args[!vapply(args, is.null, logical(1))]
  }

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
    # A row the treatment model was not fit to is weighted `NA` whatever its
    # sampling weight, which need not even be a valid one there.
    s[!rows] <- 0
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

  if (
    !resolved_focal_is_default(
      exposure,
      .focal_level = args$.focal_level,
      .reference_level = args$.reference_level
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
    intervals = length(x$censoring),
    modified = character(0)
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
  wt_models_weights(
    .propensity,
    "ate",
    args,
    call = rlang::current_env(),
    user_env = rlang::caller_env()
  )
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
  wt_models_weights(
    .propensity,
    "att",
    args,
    call = rlang::current_env(),
    user_env = rlang::caller_env()
  )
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
  wt_models_weights(
    .propensity,
    "atu",
    args,
    call = rlang::current_env(),
    user_env = rlang::caller_env()
  )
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
  wt_models_weights(
    .propensity,
    "atm",
    args,
    call = rlang::current_env(),
    user_env = rlang::caller_env()
  )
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
  wt_models_weights(
    .propensity,
    "ato",
    args,
    call = rlang::current_env(),
    user_env = rlang::caller_env()
  )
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
  wt_models_weights(
    .propensity,
    "entropy",
    args,
    call = rlang::current_env(),
    user_env = rlang::caller_env()
  )
}
