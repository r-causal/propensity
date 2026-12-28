#' Propensity Score Weight Vectors
#'
#' @description
#' `psw` objects are numeric vectors that carry metadata about propensity score
#' weights, including the target estimand and whether the underlying propensity
#' scores were trimmed, truncated, or calibrated.
#'
#' Most users will encounter `psw` objects as return values from [wt_ate()] and
#' related weight functions. These constructor and helper functions are useful
#' for inspecting weight objects or for package developers extending propensity.
#'
#' @details
#'
#' ## Constructors
#'
#' * `psw()` is the **user-facing** constructor. It coerces `x` to double and
#'   validates inputs before creating the object.
#' * `new_psw()` is the **low-level** constructor intended for developers. It
#'   assumes `x` is already a double vector and performs minimal validation.
#' * `as_psw()` coerces an existing numeric vector to a `psw` object.
#'
#' ## Queries
#'
#' * `is_psw()` tests whether an object is a `psw` vector.
#' * `is_stabilized()` returns `TRUE` if the weights are stabilized.
#' * [is_wt_truncated()] returns `TRUE` if the weights themselves were
#'   truncated, which is recorded apart from whether the propensity scores they
#'   were built from were.
#' * `is_sampling_weighted()` returns `TRUE` if the weights include sampling
#'   weights, that is, if the balancing weights have already been multiplied by
#'   the sampling weights. See **Sampling weights** in [wt_ate()]. A sum or
#'   difference of two sets of sampling-weighted weights is sampling-weighted
#'   too. A product carries the sampling weights twice and a ratio not at all,
#'   so neither is marked. Nor is the result of arithmetic with weights that
#'   carry no sampling weights. Arithmetic with a number keeps the mark only
#'   for a constant multiple, `w * k`, `k * w`, or `w / k` with `k` a single
#'   value or a vector of one repeated value; a vector of differing values, a
#'   power such as
#'   `w^2`, a number divided by the weights, a shift such as `w + 1`, and a
#'   remainder are not marked. A product with censoring weights that record
#'   their censoring is the exception: a censoring factor carries no sampling
#'   weights of its own, so such a product is marked when exactly one operand
#'   is. See [censoring_meta()].
#' * `stabilization_score()` returns the user-supplied stabilization score, or
#'   `NULL` when none was recorded or when a per-observation score was dropped
#'   because an operation changed the length of the weights.
#' * [numerator_model()] returns the fitted model supplied to `stabilize` that
#'   estimated the numerator of the weights, or `NULL` when no model did.
#'
#' ## The stabilization score
#'
#' A `stabilization_score` is the multiplier the weights were stabilized on. It
#' holds either a single value, which scales every weight, or one value per
#' observation, which scales each weight by its own. Both forms are checked
#' where the score is recorded: a score must be numeric, positive, and finite,
#' and hold a length the weights can use, and one that does not is refused with
#' an error of class `propensity_stabilization_score_error`. A score is recorded
#' as a plain double vector, with its storage type normalized and any names
#' dropped, so a score written `1L` and one written `1` are the same score and
#' combine without conflict.
#'
#' ## The exposure records
#'
#' Weights built by [wt_ate()] and its relatives also record the exposure they
#' were built for: `exposure_type` names its type, and `density_meta` describes
#' the densities that weights for a continuous exposure were built from. Both
#' are read back with [exposure_type()] and [density_meta()], and both describe
#' the exposure rather than the units, so neither carries a length of its own.
#'
#' A zero-length `psw` is a prototype: it records what a result built from it
#' will carry rather than describing observations of its own, so a
#' per-observation score on one is recorded as given and checked for length when
#' the observations arrive. A cast whose data arrives at a length the score does
#' not match drops the score rather than refusing the cast, since the score
#' describes the prototype's observations and says nothing about the data being
#' cast. A cast to no observations keeps it, having brought no observations for
#' it to contradict.
#'
#' `psw` objects also inherit the broader `causal_wts` class. The accessors that
#' class carries, [causalgenerics::is_causal_wt()],
#' [causalgenerics::estimand()], and `estimand<-`, are re-exported by propensity
#' and documented at [causalgenerics::estimand()].
#'
#' ## Arithmetic and combining
#'
#' Arithmetic operations on `psw` objects preserve the class and attributes,
#' so operations like normalization (`weights / sum(weights)`) retain metadata.
#'
#' The exception is arithmetic with a matrix or array, including one of type
#' logical, in either order. The result is no longer one weight per
#' observation, so it is exactly what base R gives for the same operation on
#' `as.numeric(weights)`: a plain matrix or array with no `psw` class or
#' attributes of its own, keeping the matrix's dimensions and attributes, and
#' recycling and warning as base R does. A `1 x n` matrix times `n` weights is
#' therefore a `1 x n` matrix. This lets a `psw` weight a covariate or design
#' matrix wherever a numeric vector of weights is expected.
#'
#' An operation between two `psw` objects merges what each of them records. Two
#' different estimands are pasted together, and an estimand only one operand
#' names stands for the result; the result is stabilized only when both operands
#' are, and sampling-weighted only when both operands are, and it is marked as
#' trimmed, truncated, calibrated, or weight-truncated when either operand is.
#' Censoring weights are the exception to the first three rules. When a label
#' names `"uncensored"`, the treatment estimands are written first and
#' `"uncensored"` once, in either order of the operands, so
#' `wt_cens(cm) * wt_ate(ps)` is labeled `"ate, uncensored"`. When treatment
#' weights are multiplied by censoring weights that have a record, the result
#' has the stabilization, the `stabilization_score`, and the numerator model of
#' the treatment weights, and it is marked as sampling-weighted when exactly one
#' of the two is. Its exposure records are also those of the treatment weights:
#' the exposure type, the density record, the attributes describing a
#' categorical exposure, and the joint record. No warning is raised, because the
#' exposure type the censoring weights record is that of the censoring
#' indicator, not of the treatment. See [censoring_meta()] for these rules and
#' for the censoring record itself. In that product, the records left by a
#' modified propensity score are still kept by agreement. In every other result,
#' such as the product of two sets of censoring weights, the
#' `stabilization_score` and the exposure records are kept by agreement as well.
#' Keeping an attribute by agreement means that an attribute only one operand
#' records is kept, and so is one that both record with the same value. An
#' attribute the two record differently is dropped, since neither value
#' describes the result, with a warning of class
#' `propensity_metadata_conflict_warning` that names it, once for each attribute
#' dropped that way and whatever order the inputs were given in. Agreement is
#' checked per operation, so an attribute one operation drops for a disagreement
#' can be carried again by a later operation whose operands agree.
#' Two density records agree when they name the same family with the same
#' parameters and the same numerator and residual scale, so weights built the
#' same way in two calls agree even though each call builds its own copy of the
#' function that evaluates the density. A numerator estimated by a fitted model
#' is read the same way: two records agree when their models write the same
#' formula and were fit to the same coefficients, and a model is not compared
#' against the marginal density or against no numerator at all, both of which
#' are disagreements.
#'
#' A `density_meta` record describes a continuous exposure, so a result that
#' drops `exposure_type` for a disagreement drops the density record with it,
#' without a second warning: the record has nothing left to be about.
#'
#' A `stabilization_score` is carried only when the result is stabilized, which
#' takes both operands, or, in a product with recorded censoring weights, the
#' treatment weights (see [censoring_meta()]). A result that is not stabilized
#' drops the score without comment.
#'
#' Combining `psw` objects with [c()] preserves the class only when all
#' metadata matches, including whether the weights are sampling-weighted;
#' mismatched metadata produces a warning and falls back to a plain numeric
#' vector. The trimming, truncation, and weight truncation
#' records are compared by what they say about the modification: weights built
#' from scores trimmed or truncated differently, from a trim that was refit
#' and one that was not, or truncated at different bounds describe different
#' estimands and are combined only as numbers. Weights flagged as modified with no record agree
#' with any record. Concatenation appends one set of observations to another, so
#' the positions a record names would describe units from the other input; the
#' result keeps each record without its positions, which [is_refit()], the
#' printed footer, and a later combine still read. The calibration record (`ps_calib_meta`) names the
#' curve the scores were calibrated with rather than any position, the
#' categorical attributes name exposure levels, and the exposure records
#' describe the exposure rather than any unit, so all of them carry by the
#' agreement rule above: two calibration records agree when they name the same
#' method and smoothing.
#'
#' `c()` of a single `psw` returns it unchanged, with every record. A combine
#' through vctrs drops the positional records even when it is handed a single
#' input: `vctrs::vec_c(x)`, `dplyr::bind_rows(df)`, `vctrs::vec_rbind(df)`,
#' and an ungrouped `dplyr::reframe()` all rebuild the column, so a later
#' [is_unit_trimmed()], [is_unit_truncated()], or [is_unit_wt_truncated()] on
#' the result refuses it.
#'
#' Subsetting with `[` preserves class and attributes for vector subscripts.
#' Two kinds of attribute hold one value per observation. The records left by
#' a trimmed or truncated propensity score (`ps_trim_meta` and
#' `ps_trunc_meta`), by truncating the weights themselves
#' (`psw_trunc_meta`), and by censoring weights (`psw_censoring_meta`, read by
#' [censoring_meta()]) name units by position, and `[` is handed the subscript,
#' so it re-indexes each record onto the result: `rev()`, `sort()`,
#' `x[order(x)]`, and a shorter subset all return records naming the units at
#' their new positions. Any other operation through vctrs is not handed a
#' subscript, so it keeps the positions only where every unit stays at its
#' place, as in elementwise arithmetic, and otherwise drops them, at any
#' length: `vctrs::vec_slice()`, `dplyr::arrange()`, `dplyr::filter()`,
#' `unique()`, `rep_len()`, and `vctrs::vec_c()` of a single input all return
#' weights whose records name no units. A dropped record keeps its method, its
#' bounds, and whether the model was refit, so [is_refit()], the printed
#' footer, and the bound comparison of a later combine still read it. The
#' censoring record says nothing once its units are gone, so it is dropped
#' whole, by a combine as well, and is not compared there.
#' Subassignment with `[<-` and `is.na<-` moves no unit and keeps the records
#' whole; `[<-` refuses a value whose records describe a different
#' modification, and accepts one with no record. A `[<-` of a value modified
#' the same way that writes a missing weight leaves that unit listed as
#' retained in the record, as `is.na<-` on a `psw` does; `is.na<-` on a
#' `ps_trim` score instead removes the unit from its retained set. vctrs' own assignment, [vctrs::vec_assign()], reaches the same restore
#' a slice does and cannot be told apart from one, so it drops the positions,
#' and so do the helpers built on it or on a combine, such as
#' `tidyr::replace_na()`, `dplyr::coalesce()`, `dplyr::if_else()`, and
#' `dplyr::case_when()`.
#'
#' A `stabilization_score` with more than one value, on the weights or on a
#' component of a [wt_joint()] product, is in the order of the units too. `[`
#' subsets it with the weights, elementwise arithmetic keeps it, and any other
#' route through vctrs that brings back observations drops it with a warning of
#' class `propensity_stabilization_score_warning`, since the score may no longer
#' line up with the weights.
#'
#' Dropping the `stabilization_score` warns, because the score was supplied by
#' the user and the weights can be recomputed on the subset. Dropping a
#' modification record is silent, because these records also travel by routes
#' vctrs does not see, and a warning on the one route it controls would be
#' neither complete nor about anything the user wrote. Subassignment that grows
#' the vector carries a record across the length change, since `[<-` casts the
#' replacement and then leaves base R to preserve the attributes; and
#' `model.frame()` drops the `NA`-weighted rows from a weights column in C and
#' re-attaches the original variable's attributes to the shortened result, so
#' weights built on trimmed propensity scores come back out of every outcome
#' model fit on them still carrying a record written for rows that are no
#' longer there.
#'
#' Honesty therefore lives at query time. [is_unit_trimmed()],
#' [is_unit_truncated()], and [is_unit_wt_truncated()] answer by position, so
#' each checks that the record covers the vector it is given and raises an
#' error of class `propensity_missing_meta_error` when it does not, or when
#' weights marked as modified carry no record at all, rather than name modified
#' units at stale positions. [is_refit()] reads a single flag rather than a
#' position, so it answers from any record present and refuses only when the
#' record is absent entirely.
#'
#' The result of any of these operations stays a `psw` and keeps every other
#' attribute, including its stabilized, sampling-weighted, trimmed, truncated,
#' and calibrated status, the calibration record, which names a calibration
#' curve rather than any unit, the attributes describing a categorical
#' exposure, which name the exposure levels rather than the units, and the
#' exposure records, which describe the exposure rather than any unit, so all of
#' them mean the same thing at any length.
#'
#' Matrix or array subscripts intentionally drop the `psw` class and return
#' a plain numeric vector via base R linear indexing; this is required so
#' `glm.fit()`-style internal indexing works on `psw`-weighted GLMs.
#' Summary functions ([sum()], [mean()], etc.) return plain numeric values.
#'
#' @import vctrs
#' @export
#'
#' @param x For `psw()` and `new_psw()`: a numeric vector of weights
#'   (default: `double()`). For `is_psw()` and `as_psw()`: an object to test or
#'   coerce.
#' @param estimand A character string identifying the target estimand (e.g.,
#'   `"ate"`, `"att"`, `"ato"`). Defaults to `NULL`.
#' @param stabilized Logical. Were the weights stabilized? Defaults to `FALSE`.
#' @param trimmed Logical. Were the weights derived from trimmed propensity
#'   scores? Defaults to `FALSE`.
#' @param truncated Logical. Were the weights derived from truncated propensity
#'   scores? Defaults to `FALSE`.
#' @param calibrated Logical. Were the weights derived from calibrated
#'   propensity scores? Defaults to `FALSE`.
#' @param wt_truncated Logical. Were the weights themselves truncated? This is
#'   separate from `truncated`, which describes the propensity scores the
#'   weights were built from. Defaults to `FALSE`.
#' @param sampling_weighted Logical. Set to `TRUE` if the supplied weights
#'   already include the sampling weights, that is, if they are the balancing
#'   weights times the sampling weights. Defaults to `FALSE`. This argument
#'   records whether sampling weights were used. It does not store the sampling
#'   weights themselves.
#' @param stabilization_score Optional numeric stabilization score to record on
#'   the object, either a single value or one value per observation. Every value
#'   must be positive and finite. Defaults to `NULL`, meaning no fixed score was
#'   supplied.
#' @param wt A `psw` or `causal_wts` object.
#' @param ... Additional attributes stored on the object (developer use only).
#'
#' @return
#' * `new_psw()`, `psw()`, `as_psw()`: A `psw` vector.
#' * `is_psw()`, `is_stabilized()`, `is_sampling_weighted()`: A single logical
#'   value.
#' * `stabilization_score()`: A numeric value or vector, or `NULL` if none was
#'   recorded or a per-observation score was dropped.
#'
#' @seealso
#' [wt_ate()], [wt_att()], [wt_atu()], [wt_atm()], [wt_ato()] for
#' calculating propensity score weights (which return `psw` objects).
#'
#' [ps_trim()], [ps_trunc()], and [ps_calibrate()] for modifying propensity
#' scores before weight calculation.
#'
#' @examples
#' # Create psw objects directly
#' w <- psw(c(1.2, 0.8, 1.5), estimand = "ate")
#' w
#'
#' # Query metadata
#' is_psw(w)
#' estimand(w)
#' is_stabilized(w)
#' is_sampling_weighted(w)
#'
#' # Coerce a plain numeric vector
#' as_psw(c(1.0, 2.0), estimand = "att")
#'
#' # The low-level constructor, which checks types but not values
#' new_psw(c(1.2, 0.8, 1.5), estimand = "ate")
#'
#' # A stabilization score recorded on the weights
#' w_stab <- psw(
#'   c(1.2, 0.8, 1.5),
#'   estimand = "ate",
#'   stabilized = TRUE,
#'   stabilization_score = 0.5
#' )
#' stabilization_score(w_stab)
#'
#' # Arithmetic preserves the psw class
#' w / sum(w)
#'
#' # Combining: compatible metadata is preserved
#' x <- psw(c(1.2, 0.8), estimand = "ate")
#' y <- psw(c(1.1, 0.9), estimand = "ate")
#' c(x, y)
#'
#' # Combining: incompatible metadata warns and returns numeric
#' x <- psw(c(1.2, 0.8), estimand = "ate")
#' y <- psw(c(1.1, 0.9), estimand = "att")
#' c(x, y)
#'
#' @import vctrs
#' @name psw
NULL

#' @rdname psw
#' @export
new_psw <- function(
  x = double(),
  estimand = NULL,
  stabilized = FALSE,
  trimmed = FALSE,
  truncated = FALSE,
  calibrated = FALSE,
  stabilization_score = NULL,
  wt_truncated = FALSE,
  sampling_weighted = FALSE,
  ...
) {
  vec_assert(x, ptype = double())
  vec_assert(stabilized, ptype = logical(), size = 1)
  vec_assert(sampling_weighted, ptype = logical(), size = 1)

  new_vctr(
    x,
    estimand = estimand,
    stabilized = stabilized,
    trimmed = trimmed,
    truncated = truncated,
    calibrated = calibrated,
    wt_truncated = wt_truncated,
    sampling_weighted = sampling_weighted,
    stabilization_score = stabilization_score,
    ...,
    class = c("psw", "causal_wts"),
    inherit_base_type = TRUE
  )
}


#' @rdname psw
#' @export
psw <- function(
  x = double(),
  estimand = NULL,
  stabilized = FALSE,
  trimmed = FALSE,
  truncated = FALSE,
  calibrated = FALSE,
  stabilization_score = NULL,
  wt_truncated = FALSE,
  sampling_weighted = FALSE
) {
  x <- vec_cast(x, to = double())
  attributes(x) <- NULL
  check_estimand_type(estimand)
  stabilization_score <- check_stabilization_score(
    stabilization_score,
    length(x)
  )
  new_psw(
    x,
    estimand = estimand,
    stabilized = stabilized,
    trimmed = trimmed,
    truncated = truncated,
    calibrated = calibrated,
    stabilization_score = stabilization_score,
    wt_truncated = wt_truncated,
    sampling_weighted = sampling_weighted
  )
}

#' @rdname psw
#' @export
is_psw <- function(x) {
  inherits(x, "psw")
}

#' @rdname psw
#' @export
is_stabilized <- function(wt) {
  isTRUE(attr(wt, "stabilized"))
}

#' @rdname psw
#' @export
stabilization_score <- function(wt) {
  attr(wt, "stabilization_score")
}

#' @rdname psw
#' @export
is_sampling_weighted <- function(wt) {
  isTRUE(attr(wt, "sampling_weighted"))
}

#' What a set of weights records about the exposure
#'
#' @description
#' Weights carry two records describing the exposure they were built for.
#' `exposure_type()` returns the exposure type the weights were calculated
#' for. For a continuous exposure, `density_meta()` returns the density
#' specification and the other choices the weights were calculated from.
#'
#' Both describe the exposure rather than the units, so neither holds a length
#' of its own: both survive subsetting, arithmetic, and anything else that
#' changes the number of weights. Combining two sets of weights that record
#' either of them differently drops the record they disagree on, with a warning
#' of class `propensity_metadata_conflict_warning`. A result that no longer
#' records an exposure type is not described as continuous, so it drops any
#' density record along with it.
#'
#' @details
#' `exposure_type()` returns `"binary"`, `"categorical"`, or `"continuous"`. It
#' returns `NULL` for weights that were built without an exposure to describe,
#' such as those written with [psw()] directly.
#'
#' `density_meta()` returns `NULL` for weights built without densities, which
#' is every set of weights for a binary or categorical exposure. For a
#' continuous exposure it returns a list of class `propensity_density_meta`
#' with the following elements:
#'
#' * `density`, the specification of the conditional density family, as built
#'   by [dens_normal()] and its relatives.
#' * `numerator`, what stabilized the weights: `"marginal"` for the marginal
#'   density of the exposure, `"integrated"` for the conditional density
#'   marginalized over the units, `"model"` for the conditional density a
#'   fitted model supplied to `stabilize` estimates, `"score"` for a
#'   `stabilization_score` the caller supplied, and `"none"` for weights that
#'   were not stabilized.
#' * `numerator_model`, that fitted model itself, and `NULL` under every other
#'   numerator. The model is kept whole rather than the numerator it evaluates
#'   to, since [ipw()] rebuilds that numerator at every value of its parameter
#'   vector, which takes the model's design and its coefficients. Two sets of
#'   weights stabilized on models that read different terms, or that were fit
#'   to different values of the same terms, record different numerators and are
#'   combined the way any other disagreeing records are.
#' * `sigma`, the source of the conditional density's residual scale:
#'   `"pooled"` for the root mean square of the residuals, `"mle"` for a scale
#'   estimated by maximum likelihood under the family, which [dens_t()] and
#'   [dens_laplace()] do with `sigma_method = "mle"`, and `"supplied"` for a
#'   `.sigma` the caller gave. Weights built from a dose model trimmed with
#'   [ps_trim()] record the source of the scale the trim was read at.
#' * `sigma_value`, the single scale the weights were read at when the weight
#'   function did not estimate it: one supplied through `.sigma`, or the scale
#'   a dose model trimmed with [ps_trim()] holds in its record, which is
#'   recorded whatever its source. It is `NULL` when the weight function
#'   estimated the scale from the residuals, by either estimator, and when
#'   `.sigma` held one value for each observation. A single scale is a constant
#'   the weights can be rebuilt from, which is what [ipw()] needs of it; a
#'   scale that changes with the observation is not, so the record holds where
#'   it came from and nothing more.
#'
#' Weights that carry a density record print it under their values, as the
#' lines `format()` renders: the density family, the numerator, and the scale,
#' followed by the formula of the model supplied to `stabilize` when a model
#' estimated the numerator. Weights that carry none, which is every set of
#' weights for a binary or categorical exposure, print exactly as they always
#' have.
#'
#' @param wt A `psw` or `causal_wts` object.
#' @param x A density record, as returned by `density_meta()`.
#' @param ... Not used.
#'
#' @return
#' * `exposure_type()`: a single string, or `NULL`.
#' * `density_meta()`: a list of class `propensity_density_meta` with the
#'   elements `density`, `numerator`, `sigma`, `sigma_value`, and
#'   `numerator_model`, or `NULL`.
#' * `print()` and `format()`: the record, invisibly, and a character vector of
#'   one line per choice the record describes.
#'
#' @seealso [psw()] for the weight vector class and the rest of what it
#'   records, and [wt_ate()] for the functions that write these records.
#'
#' @examples
#' set.seed(1)
#' ps <- runif(20, 0.2, 0.8)
#' trt <- rbinom(20, 1, ps)
#'
#' # A binary exposure is weighted by propensity scores rather than by a
#' # density, so there is no density to record.
#' exposure_type(wt_ate(ps, trt))
#' density_meta(wt_ate(ps, trt))
#'
#' dose <- rnorm(20)
#' mu <- 0.3 * ps
#' w <- wt_ate(mu, dose, exposure_type = "continuous")
#'
#' exposure_type(w)
#' density_meta(w)
#'
#' @name exposure_type
#' @export
exposure_type <- function(wt) {
  attr(wt, "exposure_type")
}

#' @rdname exposure_type
#' @export
density_meta <- function(wt) {
  attr(wt, "density_meta")
}

#' The model a set of weights was stabilized on
#'
#' @description
#' `numerator_model()` returns the fitted model supplied to `stabilize` that
#' estimated the numerator of a set of weights, and `NULL` for weights whose
#' numerator was not estimated by one.
#'
#' @details
#' A model supplied to [wt_ate()]'s `stabilize` argument estimates the
#' numerator of the weights, and what it estimates follows the exposure. A
#' [binomial()] fit of a binary exposure reports the probability of the level
#' each unit took; an [nnet::multinom()] fit of a categorical exposure reports
#' one probability per level, and the numerator is the column named for the
#' level each unit took; a model of a continuous exposure supplies fitted
#' conditional means, and the numerator is the density in the family
#' `.density` names, centered at those means and read at the observed
#' exposure, with the scale estimated from the model's residuals.
#' The model itself is recorded rather than the numerator it evaluates to,
#' because [ipw()] rebuilds that numerator at every value of its parameter
#' vector, which takes the model's design and its coefficients.
#'
#' Where the record is kept differs by exposure type, and this accessor is the
#' one place to read it either way. For a continuous exposure the model is
#' kept inside the density record [density_meta()] returns; weights for a
#' binary or categorical exposure leave no density record and keep the model
#' in an attribute of its own. Both come back here.
#'
#' The record describes the numerator rather than the units, so it holds no
#' length of its own and survives subsetting, arithmetic, and anything else that
#' changes the number of weights. Two sets of weights record the same numerator
#' when their models write the same formula and were fit to the same
#' coefficients; combining two that record different ones drops the record, with
#' a warning of class `propensity_metadata_conflict_warning`. Weights stabilized
#' without a model were multiplied by a numerator no model estimated, which is a
#' different numerator again: combining those with weights stabilized on a model
#' drops the model the same way, and the result is stabilized on nothing it can
#' name.
#'
#' A `stabilization_score` is a numerator the caller computed rather than one a
#' model estimated, so weights stabilized on a score record no model, and
#' [stabilization_score()] returns `NULL` for weights stabilized on a model.
#'
#' @param wt A `psw` or `causal_wts` object.
#'
#' @return The fitted model supplied to `stabilize`, or `NULL`.
#'
#' @seealso [wt_ate()] for the `stabilize` argument that writes this record,
#'   [stabilization_score()] for the numerator a caller supplies as a vector,
#'   and [density_meta()] for the rest of what a continuous exposure's weights
#'   record.
#'
#' @examples
#' set.seed(1)
#' x <- rnorm(50)
#' v <- rbinom(50, 1, 0.5)
#' z <- rbinom(50, 1, plogis(0.4 * x - 0.7 * v))
#'
#' ps_mod <- glm(z ~ x + v, family = binomial())
#' num_mod <- glm(z ~ v, family = binomial())
#'
#' w <- wt_ate(ps_mod, stabilize = num_mod)
#' numerator_model(w)
#'
#' # Weights stabilized on the marginal probability record no model.
#' numerator_model(wt_ate(ps_mod, stabilize = TRUE))
#'
#' @export
numerator_model <- function(wt) {
  model <- attr(wt, "numerator_model")
  if (!is.null(model)) {
    return(model)
  }

  density_meta(wt)$numerator_model
}

# What weights that are a ratio of densities record about the ratio: the
# specification that evaluates the density, which numerator stabilized them,
# where the residual spread came from, and, when that spread is a single number
# the caller supplied, the number itself. A spread of one number is a constant
# the ratio can be rebuilt from; one number per observation is not, and is
# recorded only as having been supplied.
new_density_meta <- function(
  density,
  numerator,
  sigma,
  sigma_value = NULL,
  numerator_model = NULL
) {
  structure(
    list(
      density = density,
      numerator = numerator,
      sigma = sigma,
      sigma_value = sigma_value,
      # The model a caller stabilized on, kept whole rather than as the
      # numerator it evaluates to: `ipw()` rebuilds that numerator at every
      # value of theta, which takes the model's design and its coefficients.
      numerator_model = numerator_model
    ),
    class = "propensity_density_meta"
  )
}

# The density record left of one whose weights are no longer stabilized. The
# denominator is the conditional density the weights divide by, which the
# family, the spread, and a spread the caller supplied all describe, and which
# an operation on the weights leaves standing. The numerator fields describe
# what the weights were divided into, which an unstabilized result was not
# divided into at all, so they are reduced to the record of no numerator that
# unstabilized weights are built with in the first place.
unstabilized_density_meta <- function(meta) {
  if (is.null(meta) || identical(meta$numerator, "none")) {
    return(meta)
  }

  new_density_meta(
    density = meta$density,
    numerator = "none",
    sigma = meta$sigma,
    sigma_value = meta$sigma_value
  )
}

# The joint record left of one whose product is no longer stabilized. A joint
# record answers the question the single record answers, once per component:
# which numerator were these weights divided by. A product half of which was
# never divided by one was not, so the numerator side of the record has nothing
# left to describe and is reduced the way the single record's is. What each
# component's weights divide by stays, and so does the component structure: the
# record still names two components and says which exposure each one weights.
unstabilized_joint_wt_meta <- function(meta) {
  if (is.null(meta)) {
    return(meta)
  }

  meta$stabilized <- rep(FALSE, length(meta$exposure_type))
  meta$numerator_model <- vector("list", length(meta$exposure_type))
  meta$density <- lapply(meta$density, unstabilized_density_meta)

  if (!is.null(meta$stabilization_score)) {
    meta$stabilization_score <- vector("list", length(meta$exposure_type))
  }

  # A mark says which component's numerator is a score no longer to be found,
  # and a reduced record claims no numerator for any component, so there is
  # nothing left for it to qualify. It goes with the scores it describes.
  meta$score_dropped <- NULL

  meta
}

#' @rdname exposure_type
#' @export
format.propensity_density_meta <- function(x, ...) {
  labels <- c("density:", "numerator:", "sigma:")
  values <- c(format(x$density), x$numerator, x$sigma)

  # A numerator of "model" says that a model the caller fit estimated the
  # numerator, but not which one. The formula is what the model reads, so the
  # record names it under the three choices, labelled by the argument the model
  # arrived in.
  formula <- density_meta_model_formula(x$numerator_model)
  if (!is.null(formula)) {
    labels <- c(labels, "stabilize:")
    values <- c(values, formula)
  }

  # `format()` pads the labels to the longest of them, so the values read down
  # the same column.
  paste(format(labels), values)
}

# The formula a numerator model reads, as one line. A fitted model that cannot
# report a formula still stabilized the weights it was given, so the record
# leaves the line out rather than refusing to print at all.
density_meta_model_formula <- function(numerator_model) {
  if (is.null(numerator_model)) {
    return(NULL)
  }

  formula <- tryCatch(
    stats::formula(numerator_model),
    error = function(e) NULL
  )
  if (is.null(formula)) {
    return(NULL)
  }

  # `deparse()` breaks a long formula across lines and indents the
  # continuations, so collapsing them leaves runs of spaces inside the formula.
  # The record reads it back spaced the way a formula is written.
  squash_whitespace(paste(deparse(formula), collapse = " "))
}

#' @rdname exposure_type
#' @export
print.propensity_density_meta <- function(x, ...) {
  writeLines(format(x))

  invisible(x)
}

# Two density records describe the same ratio when they say the same thing. They
# are not compared by identity, the way every other carried attribute is,
# because a record holds the function that evaluates the density and
# `dens_normal()` builds a fresh closure on every call: two sets of weights
# built the same way in two calls would otherwise be read as a disagreement.
density_meta_agrees <- function(x, y) {
  identical(x$numerator, y$numerator) &&
    identical(x$sigma, y$sigma) &&
    identical(x$sigma_value, y$sigma_value) &&
    numerator_models_agree(x$numerator_model, y$numerator_model) &&
    density_specs_agree(x$density, y$density)
}

# Two numerator models describe the same numerator when they read the same
# terms and were fit to the same values of them, which is what the formula and
# the coefficients say. They are not compared by identity for the reason the
# density is not: a fit carries the frame it was fit in and the call that made
# it, so two models of the same numerator fit in two calls would otherwise be
# read as a disagreement. Anything else is a disagreement, including one record
# holding a model where the other holds none.
numerator_models_agree <- function(x, y) {
  if (is.null(x) || is.null(y)) {
    return(is.null(x) && is.null(y))
  }

  formulas <- tryCatch(
    identical(
      deparse(stats::formula(x)),
      deparse(stats::formula(y))
    ),
    error = function(e) FALSE
  )

  formulas && identical(stats::coef(x), stats::coef(y))
}

#' @rdname psw
#' @export
as_psw <- function(x, estimand = NULL) {
  x <- vec_cast(x, to = double())
  psw(x, estimand = estimand)
}

#' @export
is_ps_trimmed.psw <- function(x) {
  isTRUE(attr(x, "trimmed"))
}

# `recorded` is the number of observations the record covers, or NULL when
# there is nothing to read that number from.
abort_trim_meta <- function(fn, recorded, n, call) {
  problem <- if (is.null(recorded)) {
    "These weights are marked as built from trimmed propensity scores but
     carry no record of which units were trimmed."
  } else {
    "The record covers {recorded} observation{?s} and these weights have {n},
     so its positions do not describe them."
  }

  abort(
    c(
      "{.code {fn}} has no usable trimming record for these weights.",
      x = problem,
      i = "Call {.code {fn}} on the {.cls ps_trim} object the weights were
           built from, or rebuild the weights from it."
    ),
    error_class = "propensity_missing_meta_error",
    call = call
  )
}

# Both unit-level queries read their answer out of `ps_trim_meta`, so weights
# marked as trimmed with no record left have no answer to give: reporting every
# unit as retained, or no refit as having happened, would be a wrong answer
# rather than a missing one.
check_trim_meta <- function(x, fn, call = rlang::caller_env()) {
  if (!is_ps_trimmed(x) || !is.null(ps_trim_meta(x))) {
    return(invisible(x))
  }

  abort_trim_meta(fn, recorded = NULL, n = length(x), call = call)
}

# A positional query needs more than a record: it needs one written for the
# vector in front of it. A record can outlive the observations it describes,
# because it does not only travel by routes vctrs controls. `model.frame()`
# drops the `NA`-weighted rows from a weights column in C and re-attaches the
# original variable's attributes to the shortened result, so weights built on
# trimmed propensity scores come back out of every outcome model fit on them
# still carrying a record written for rows that are no longer there. Growing a
# psw by subassignment crosses a length change the same way. Answering from
# either would name trimmed units at positions holding retained ones.
#
# Coverage is the same question here as on a `ps_trim`, and it is asked of the
# same field: the record writes down how many observations its positions were
# written for. A record that does not write that number down, which nothing in
# this package produces, has positions with no sample to place them against and
# is refused like an absent one.
check_trim_meta_covers <- function(x, fn, call = rlang::caller_env()) {
  check_trim_meta(x, fn, call = call)

  meta <- ps_trim_meta(x)
  if (is.null(meta) || record_covers(meta, length(x))) {
    return(invisible(x))
  }

  abort_trim_meta(fn, recorded = meta$n_obs, n = length(x), call = call)
}

#' @export
is_unit_trimmed.psw <- function(x) {
  # No observations, no answers. A record kept on an empty vector describes
  # observations it does not have, and indexing an empty logical by the
  # positions it names would grow one padded with `NA`.
  if (length(x) == 0) {
    return(logical(0))
  }

  out <- vector("logical", length = length(x))
  if (!is_ps_trimmed(x)) {
    return(out)
  }

  check_trim_meta_covers(x, "is_unit_trimmed()")

  meta <- ps_trim_meta(x)
  out[meta$trimmed_idx] <- TRUE

  out
}

#' @export
is_ps_truncated.psw <- function(x) {
  isTRUE(attr(x, "truncated"))
}

# The truncation record travels the same routes as the trimming record and can
# outlive the observations it describes the same way, so a positional query on
# it owes the same refusal: weights marked as built from truncated propensity
# scores whose record does not cover them have no answer to give, and reporting
# every unit as untouched would be a wrong answer rather than a missing one.
check_trunc_meta_covers <- function(x, fn, call = rlang::caller_env()) {
  meta <- ps_trunc_meta(x)
  n <- length(x)

  if (!is_ps_truncated(x) || record_covers(meta, n)) {
    return(invisible(x))
  }

  recorded <- meta$n_obs
  problem <- if (is.null(recorded)) {
    "These weights are marked as built from truncated propensity scores but
     carry no record of which units were truncated."
  } else {
    "The record covers {recorded} observation{?s} and these weights have {n},
     so its positions do not describe them."
  }

  abort(
    c(
      "{.code {fn}} has no usable truncation record for these weights.",
      x = problem,
      i = "Call {.code {fn}} on the {.cls ps_trunc} object the weights were
           built from, or rebuild the weights from it."
    ),
    error_class = "propensity_missing_meta_error",
    call = call
  )
}

#' @export
is_unit_truncated.psw <- function(x) {
  # No observations, no answers. A record kept on an empty vector describes
  # observations it does not have, and indexing an empty logical by the
  # positions it names would grow one padded with `NA`.
  if (length(x) == 0) {
    return(logical(0))
  }

  out <- vector("logical", length = length(x))
  if (!is_ps_truncated(x)) {
    return(out)
  }

  check_trunc_meta_covers(x, "is_unit_truncated()")

  meta <- ps_trunc_meta(x)
  out[meta$truncated_idx] <- TRUE

  out
}


#' @export
is_refit.psw <- function(x) {
  # `refit` is one flag about the propensity model, not a fact about any
  # position, so a record that no longer covers these weights still answers it.
  check_trim_meta(x, "is_refit()")

  isTRUE(ps_trim_meta(x)$refit)
}

#' Test whether the weights themselves have been truncated
#'
#' @description
#' `is_wt_truncated()` returns `TRUE` for a [psw] vector whose own values were
#' bounded, and `is_unit_wt_truncated()` returns which of its weights the bound
#' moved.
#'
#' Truncating the weights is recorded apart from truncating the propensity
#' scores they were built from, which [is_ps_truncated()] and
#' [is_unit_truncated()] report. The two are different operations, and a set of
#' weights can carry either, both, or neither.
#'
#' @details
#' The truncation leaves a record on the weights, the `psw_trunc_meta`
#' attribute, holding the method, the bound as given and as applied, and the
#' positions of the weights it moved. `is_unit_wt_truncated()` answers from
#' those positions, so the record follows the rules [psw] describes for the
#' records a modified propensity score leaves: it is kept through arithmetic
#' and subassignment, re-indexed through the subscript of `[`, and loses its
#' positions to any other slice and to a combine, which keeps the method and
#' bounds. The `wt_truncated` flag describes the weights as
#' a whole and is kept through all of those, so `is_wt_truncated()` keeps its
#' answer where `is_unit_wt_truncated()` has none to give.
#'
#' `is_unit_wt_truncated()` therefore checks that the record covers the weights
#' it is given, and raises an error of class `propensity_missing_meta_error`
#' when it does not, or when weights marked as truncated carry no record at
#' all, rather than name truncated weights at stale positions. Weights that
#' were not truncated have no record to read, and every weight is reported as
#' untouched.
#'
#' @param x An object. `is_unit_wt_truncated()` accepts only a [psw] vector.
#'
#' @return
#' * `is_wt_truncated()`: a single `TRUE` or `FALSE`. It is `FALSE` for
#'   anything that is not a [psw] vector.
#' * `is_unit_wt_truncated()`: a logical vector the same length as `x`, `TRUE`
#'   for each weight the bound moved.
#'
#' @seealso [psw] for the weight vector class, and [is_ps_truncated()] for
#'   truncation of the propensity scores.
#'
#' @examples
#' w <- psw(c(1.2, 0.8, 1.5), estimand = "ate")
#' is_wt_truncated(w)
#' is_unit_wt_truncated(w)
#'
#' @export
is_wt_truncated <- function(x) {
  UseMethod("is_wt_truncated")
}

#' @export
is_wt_truncated.default <- function(x) {
  FALSE
}

#' @export
is_wt_truncated.psw <- function(x) {
  isTRUE(attr(x, "wt_truncated"))
}

#' @rdname is_wt_truncated
#' @export
is_unit_wt_truncated <- function(x) {
  UseMethod("is_unit_wt_truncated")
}

#' @export
is_unit_wt_truncated.default <- function(x) {
  abort(
    "{.code is_unit_wt_truncated()} not supported for class {.val {class(x)}}",
    error_class = "propensity_method_error"
  )
}

#' @export
is_unit_wt_truncated.psw <- function(x) {
  # No observations, no answers. A record kept on an empty vector describes
  # observations it does not have, and indexing an empty logical by the
  # positions it names would grow one padded with `NA`.
  if (length(x) == 0) {
    return(logical(0))
  }

  out <- vector("logical", length = length(x))
  if (!is_wt_truncated(x)) {
    return(out)
  }

  check_psw_trunc_meta_covers(x, "is_unit_wt_truncated()")

  meta <- attr(x, "psw_trunc_meta")
  out[meta$truncated_idx] <- TRUE

  out
}

# What truncating the weights leaves on them: the method, the bound as the
# caller gave it and as it was applied, and the positions of the weights it
# moved, counted against the number of observations those positions describe.
new_psw_trunc_meta <- function(
  method,
  lower,
  upper,
  lower_value,
  upper_value,
  truncated_idx,
  n_obs
) {
  structure(
    list(
      method = method,
      lower = lower,
      upper = upper,
      lower_value = lower_value,
      upper_value = upper_value,
      truncated_idx = truncated_idx,
      n_obs = n_obs
    ),
    class = "propensity_psw_trunc_meta"
  )
}

# The part of a weight truncation record that says what operation was applied,
# as opposed to which units it happened to move. Two samples truncated the same
# way move different units and still describe the same estimand.
wt_trunc_parameters <- function(meta) {
  meta[c("method", "lower", "upper", "lower_value", "upper_value")]
}

# How each modification record a psw carries is described, as opposed to which
# units it touched, and how a disagreement on it is named. A combine compares
# these, since weights modified differently target different estimands. The
# refit flag is part of a trimming's description: weights from a refit model and
# from the model the trim was read off are different weights.
psw_record_settings <- function(field, meta) {
  switch(
    field,
    ps_trim_meta = c(trim_parameters(meta), list(refit = isTRUE(meta$refit))),
    ps_trunc_meta = trunc_parameters(meta),
    psw_trunc_meta = wt_trunc_parameters(unclass(meta)),
    # Combining drops the censoring record, and weights censored in different
    # units describe the same kind of weights, so there is nothing to compare.
    psw_censoring_meta = NULL
  )
}

psw_record_problems <- c(
  ps_trim_meta = "different trimming parameters",
  ps_trunc_meta = "different truncation parameters",
  psw_trunc_meta = "different weight truncation bounds"
)

# The first record the two sets of weights describe differently, named the way
# the coercion warning names it, or `NULL` when they agree. A record only one of
# them carries has nothing to disagree with, as for the other carried
# attributes: weights flagged as modified with no record agree with any record.
psw_record_disagreement <- function(x, y) {
  for (field in psw_modification_meta) {
    x_meta <- attr(x, field)
    y_meta <- attr(y, field)
    if (
      !is.null(x_meta) &&
        !is.null(y_meta) &&
        !identical(
          psw_record_settings(field, x_meta),
          psw_record_settings(field, y_meta)
        )
    ) {
      return(psw_record_problems[[field]])
    }
  }

  NULL
}

# The records a combined prototype carries: each input's description of its
# modification, without the positions, which would name units of one input
# among the combined observations. The inputs agree wherever both carry one, so
# the first present is the one kept.
combined_psw_records <- function(x, y) {
  records <- lapply(psw_modification_meta, function(field) {
    meta <- attr(x, field)
    if (is.null(meta)) {
      meta <- attr(y, field)
    }
    if (!is.null(meta)) drop_psw_record(field, meta)
  })
  names(records) <- psw_modification_meta
  records
}

# The weight truncation record travels the routes the score-scale records
# travel and can outlive the observations it describes the same way, so the
# positional query refuses where they do.
check_psw_trunc_meta_covers <- function(x, fn, call = rlang::caller_env()) {
  meta <- attr(x, "psw_trunc_meta")
  n <- length(x)

  if (record_covers(meta, n)) {
    return(invisible(x))
  }

  recorded <- meta$n_obs
  problem <- if (is.null(recorded)) {
    "These weights are marked as truncated but carry no record of which
     weights were truncated."
  } else {
    "The record covers {recorded} observation{?s} and these weights have {n},
     so its positions do not describe them."
  }

  abort(
    c(
      "{.code {fn}} has no usable weight truncation record for these weights.",
      x = problem,
      i = "Call {.code {fn}} on the weights the truncation returned, before
           subsetting or combining them."
    ),
    error_class = "propensity_missing_meta_error",
    call = call
  )
}

#' @export
vec_ptype_abbr.psw <- function(x, ...) {
  estimand <- estimand(x)
  if (is.null(estimand)) {
    "psw"
  } else {
    paste0("psw{", estimand, "}")
  }
}

#' @export
vec_ptype_full.psw <- function(x, ...) {
  estimand <- estimand(x)
  if (is_stabilized(x)) {
    stabilized <- "; stabilized"
  } else {
    stabilized <- NULL
  }
  if (is_sampling_weighted(x)) {
    sampling_weighted <- "; sampling-weighted"
  } else {
    sampling_weighted <- NULL
  }

  if (is.null(estimand)) {
    paste0("psw{estimand = unknown", stabilized, sampling_weighted, "}")
  } else {
    paste0("psw{estimand = ", estimand, stabilized, sampling_weighted, "}")
  }
}

#' @export
#' @method obj_print_footer psw
obj_print_footer.psw <- function(x, ...) {
  meta <- density_meta(x)

  # Weights that are a ratio of densities print the record's own `format()`
  # method rather than a second rendering of the same lines, so the printed
  # weights and the printed record cannot come to disagree. The model that
  # estimated the numerator is named there, among the rest of the ratio.
  if (!is.null(meta)) {
    writeLines(format(meta))
  } else {
    # Weights that are not a ratio of densities record no ratio and print none.
    # A numerator the caller's model estimated is still worth naming, the
    # reader's question being the same one either way: which numerator are
    # these weights divided by.
    formula <- density_meta_model_formula(numerator_model(x))
    if (!is.null(formula)) {
      writeLines(paste("stabilize:", formula))
    }
  }

  # The units a censoring factor gave weight 0 are part of how the weights were
  # built.
  censoring <- format_psw_censoring_line(x)
  if (!is.null(censoring)) {
    writeLines(censoring)
  }

  # A bound on the weights themselves is reported after whatever describes how
  # they were built, since it was applied to them afterwards.
  truncation <- format_psw_trunc_line(x)
  if (!is.null(truncation)) {
    writeLines(truncation)
  }

  invisible(x)
}

#' @export
#' @method vec_arith psw
vec_arith.psw <- function(op, x, y, ...) {
  UseMethod("vec_arith.psw", y)
}

#' @export
#' @method vec_arith.psw default
vec_arith.psw.default <- function(op, x, y, ...) {
  if (is_logical_array(y)) {
    return(arith_with_array(op, x, y))
  }

  stop_incompatible_op(op, x, y)
}

#' @export
#' @method vec_arith.psw psw
vec_arith.psw.psw <- function(op, x, y, ...) {
  estimand <- merge_psw_estimands(estimand(x), estimand(y))

  # Determine stabilized status: both must be stabilized for result to be stabilized
  stabilized <- is_stabilized(x) && is_stabilized(y)

  # The same rule for sampling weights: a result only one of whose operands
  # carried them is not a set of weights in the sampling-weighted population.
  # Nor is a result of two operands that both carried them, other than a sum or
  # a difference: each is its balancing weights times the sampling weights, so
  # a product carries the sampling weights twice and a ratio not at all.
  sampling_weighted <- is_sampling_weighted(x) &&
    is_sampling_weighted(y) &&
    op %in% c("+", "-")

  # For trimmed/truncated/calibrated: if either has the property, result has it
  trimmed <- is_ps_trimmed(x) || is_ps_trimmed(y)
  truncated <- is_ps_truncated(x) || is_ps_truncated(y)
  calibrated <- is_ps_calibrated(x) || is_ps_calibrated(y)
  wt_truncated <- is_wt_truncated(x) || is_wt_truncated(y)

  rslts <- vec_cast(vec_arith_base(op, x, y), to = double())
  attributes(rslts) <- NULL

  # A product with a censoring factor is the treatment weights times that
  # factor, and settles its stabilization, its modification marks, its sampling
  # weights, and its censoring record by rules of its own
  # (`censoring_product()`). Any other result drops the censoring record.
  censoring <- censoring_product(op, x, y, length(rslts))
  if (!is.null(censoring)) {
    stabilized <- censoring$stabilized
    trimmed <- censoring$trimmed
    truncated <- censoring$truncated
    calibrated <- censoring$calibrated
    sampling_weighted <- censoring$sampling_weighted
  }

  merged <- merge_psw_attrs(
    x,
    y,
    length(rslts),
    fields = setdiff(psw_carried_attrs, psw_censoring_attr)
  )
  attrs <- merged$attrs
  conflicts <- merged$conflicts
  if (!is.null(censoring)) {
    applied <- apply_censoring_product(
      attrs,
      conflicts,
      censoring,
      length(rslts)
    )
    attrs <- applied$attrs
    conflicts <- applied$conflicts
  }

  # A score is the value the weights were stabilized on, so a result the merge
  # leaves unstabilized has nothing for it to describe and drops it with the
  # status. That is the same kind of reduction as a drop for length rather than
  # a disagreement between the operands, so it goes without comment and takes
  # any disagreement about the score with it.
  #
  # A numerator model is the same record in another form: it names the quantity
  # the weights were divided by rather than holding its value. An unstabilized
  # result was divided by no numerator, so the model has nothing left to
  # describe either, and is dropped in the same place and for the same reason.
  # A continuous exposure keeps that record inside the density record, whose
  # numerator fields are reduced there while the fields describing the
  # denominator stay: what the weights divide by survives the arithmetic.
  #
  # A joint record says all of that once per component, so its numerator side is
  # reduced the same way and for the same reason. The component structure and
  # each component's denominator stay, those describing where the product came
  # from rather than what it was divided into.
  if (!stabilized) {
    attrs["stabilization_score"] <- list(NULL)
    attrs["numerator_model"] <- list(NULL)
    attrs["density_meta"] <- list(unstabilized_density_meta(attrs$density_meta))
    attrs[psw_joint_attr] <- list(
      unstabilized_joint_wt_meta(attrs[[psw_joint_attr]])
    )
    conflicts <- setdiff(conflicts, c("stabilization_score", "numerator_model"))
  }

  if (length(conflicts) > 0) {
    # Arithmetic reaches this method through vctrs' dispatch, whose call would be
    # reported here and names nothing the caller wrote.
    warn_conflicting_psw_attrs(conflicts, call = NULL)
  }

  build_psw(
    rslts,
    estimand = estimand,
    stabilized = stabilized,
    trimmed = trimmed,
    truncated = truncated,
    calibrated = calibrated,
    wt_truncated = wt_truncated,
    sampling_weighted = sampling_weighted,
    attrs = attrs
  )
}

#' @export
#' @method vec_arith.psw MISSING
vec_arith.psw.MISSING <- function(op, x, y, ...) {
  switch(
    op,
    `-` = restore_psw(-1 * vec_data(x), x, in_place = TRUE),
    `+` = x, # Returns psw unchanged
    stop_incompatible_op(op, x, y)
  )
}

#' @export
#' @method vec_arith.psw numeric
vec_arith.psw.numeric <- function(op, x, y, ...) {
  if (has_array_operand(x, y)) {
    return(arith_with_array(op, x, y))
  }

  out <- restore_psw(vec_arith_base(op, x, y), x, in_place = TRUE)
  keep_sampling_flag_if(out, op %in% c("*", "/") && is_one_value(y))
}

#' @export
#' @method vec_arith.numeric psw
vec_arith.numeric.psw <- function(op, x, y, ...) {
  if (has_array_operand(x, y)) {
    return(arith_with_array(op, x, y))
  }

  out <- restore_psw(vec_arith_base(op, x, y), y, in_place = TRUE)
  keep_sampling_flag_if(out, identical(op, "*") && is_one_value(x))
}

#' @export
#' @method vec_arith.psw integer
vec_arith.psw.integer <- function(op, x, y, ...) {
  if (has_array_operand(x, y)) {
    return(arith_with_array(op, x, y))
  }

  out <- restore_psw(vec_arith_base(op, x, y), x, in_place = TRUE)
  keep_sampling_flag_if(out, op %in% c("*", "/") && is_one_value(y))
}

# Sampling-weighted weights are the balancing weights times the sampling
# weights, and arithmetic with a number leaves them that only when it multiplies
# them by the number or divides them by it, and the number is one value, alone
# or repeated: a constant multiple describes the same population, and a vector
# of differing values reweights the units against each other. A power carries the sampling weights to that power, a number
# divided by the weights carries their inverse, and a shift or a remainder
# carries no multiple of them at all, so those results are not marked. Every
# other record is kept as before. A negation is a multiple by -1 and goes
# through the method for a missing operand, which keeps the flag.
#
# A censoring record is kept on the same terms: a constant multiple is absorbed
# by the treatment part of the weights and leaves the censoring factor as it
# was, while any other result is no longer a weight times that factor.
is_one_value <- function(x) {
  length(x) <= 1L || isTRUE(all(x == x[[1]]))
}

keep_sampling_flag_if <- function(x, keep) {
  if (!keep && is_sampling_weighted(x)) {
    attr(x, "sampling_weighted") <- FALSE
  }
  if (!keep) {
    attr(x, psw_censoring_attr) <- NULL
  }

  x
}

#' @export
#' @method vec_arith.logical psw
vec_arith.logical.psw <- function(op, x, y, ...) {
  if (is_logical_array(x)) {
    return(arith_with_array(op, x, y))
  }

  stop_incompatible_op(op, x, y)
}

# The estimand a caller records, checked where it is recorded. It names the
# quantity the weights estimate and is read back as a name by everything that
# consumes them, so a value of another type is a label nothing can read: it
# compares against a set of names through `as.character()` and passes, then
# reaches a `switch()` in its own type, where a factor is its integer level code
# and selects a branch by position. Which name it prints as is not checked here.
# The set of valid names belongs to whatever consumes the weights, and `ipw()`
# checks its own set against the estimand it resolves.
#
# `new_psw()` is deliberately left permissive: it is the constructor the restore
# and merge paths rebuild through, and those carry an attribute that already
# exists rather than accept a new one.
check_estimand_type <- function(estimand, call = rlang::caller_env()) {
  if (is.null(estimand) || (is.character(estimand) && length(estimand) == 1L)) {
    return(invisible(estimand))
  }

  abort(
    c(
      "{.arg estimand} must be a single string.",
      x = "It has class {.cls {class(estimand)}} and length \\
      {length(estimand)}.",
      i = "The estimand names what the weights estimate, such as \\
      {.val ate} or {.val att}."
    ),
    error_class = "propensity_estimand_type_error",
    call = call
  )
}

# A stabilization score of length > 1 is indexed by observation, so it is only
# meaningful at the length it was recorded on. This checks a score against the
# observations it is supplied for; `place_stabilization_score()` decides what an
# operation on the weights does with one.
#
# Zero-length data is exempt. A prototype or empty subset carries no
# observations, so a score on it lines up with nothing and misleads no one, and
# keeping it lets the restore that builds the real result compare the score
# against the length that observations actually arrive at.
stabilization_score_aligns <- function(score, n) {
  n == 0 || length(score) <= 1 || length(score) == n
}

# The score a result holds once data has arrived at `n` observations. A scalar
# scales every weight and holds anywhere. A per-observation score is in the
# order of the units, so it follows the rules a position record follows: `[`
# hands over `i`, the positions among the `n_obs` units of the source the result
# is built from, and the score is subset with them when it covers the source;
# otherwise it is kept only where the caller vouches that every unit is still at
# its place (`in_place`), or where the data holds no observations at all.
place_stabilization_score <- function(
  score,
  n,
  in_place = FALSE,
  i = NULL,
  n_obs = NULL
) {
  if (length(score) <= 1) {
    return(score)
  }

  if (!is.null(i)) {
    return(if (length(score) == n_obs) score[i])
  }

  if (n == 0 || (in_place && length(score) == n)) score
}

# The score a caller supplies, checked where it is recorded. It multiplies the
# weights, so a value that is not a positive finite number produces something
# that is not a set of weights, and a length that is neither one nor one per
# observation recycles into weights nobody asked for. Both are caught here
# rather than left to surface as a strange number much later.
#
# Zero-length data is exempt from the length rule for the reason
# `stabilization_score_aligns()` gives: a prototype carries metadata for
# observations that have not arrived, so there is no length to check against,
# and the restore that builds the real result checks the score there instead.
#
# Returns the score as a double. The metadata merge compares scores with
# `identical()`, which reads a difference in storage type as a difference in the
# score, so normalizing here is what lets a score written `1L` and one written
# `1` describe the same stabilization.
check_stabilization_score <- function(score, n, call = rlang::caller_env()) {
  if (is.null(score)) {
    return(NULL)
  }

  if (!is.numeric(score)) {
    abort(
      c(
        "{.arg stabilization_score} must be numeric.",
        x = "It has class {.cls {class(score)}}."
      ),
      error_class = "propensity_stabilization_score_error",
      call = call
    )
  }

  # A matrix or an array holds as many values as its dimensions multiply to, so
  # the alignment rule below can read one as a value per observation and the
  # coercion at the end would drop its shape without a word. A score scales the
  # weights one for one, so a shape the weights do not have is refused.
  if (!is.null(dim(score))) {
    shape <- paste(dim(score), collapse = " x ")
    abort(
      c(
        "{.arg stabilization_score} must not have dimensions.",
        x = "It is {shape}.",
        i = "Supply a single value to scale every weight, or one value for
             each observation."
      ),
      error_class = "propensity_stabilization_score_error",
      call = call
    )
  }

  # A score holding no values passes the alignment rule, which reads any length
  # below two as the single value that scales every weight. There is no such
  # value here, so it is refused separately.
  if (length(score) == 0 || !stabilization_score_aligns(score, n)) {
    abort(
      c(
        "{.arg stabilization_score} must hold one value or one value per
         observation.",
        x = "It holds {length(score)} value{?s}.",
        x = "The weights have {n} observation{?s}.",
        i = "Supply a single value to scale every weight, or one value for
             each observation."
      ),
      error_class = "propensity_stabilization_score_error",
      call = call
    )
  }

  invalid <- !is.finite(score) | score <= 0
  if (any(invalid)) {
    first <- which(invalid)[[1]]
    detail <- if (length(score) == 1) {
      "It is {.val {score}}."
    } else {
      "{sum(invalid)} of its values {?is/are} not, the first at
       position {first}: {.val {score[[first]]}}."
    }

    abort(
      c(
        "{.arg stabilization_score} must be positive and finite.",
        x = detail,
        i = "The score multiplies the weights, so a value that is not positive
             and finite leaves them unusable."
      ),
      error_class = "propensity_stabilization_score_error",
      call = call
    )
  }

  as.double(score)
}

# The records a trimmed or truncated propensity score leaves on the weights
# built from it, and the record truncating the weights themselves leaves. Each
# holds indices into the observations it was recorded on, so like a
# per-observation stabilization score, each is only meaningful at that length.
psw_modification_meta <- c(
  "ps_trim_meta",
  "ps_trunc_meta",
  "psw_trunc_meta",
  "psw_censoring_meta"
)

# The censoring record (`censoring_meta()`) is positional too, and holds one
# value per unit rather than a list of positions, so it covers weights of its
# own length. Unlike the other records, it says nothing about the weights once
# its positions are gone, so it is dropped whole.
psw_censoring_attr <- "psw_censoring_meta"

# The record a calibrated propensity score leaves on the weights built from it.
# It names the curve the scores were calibrated with and whether that curve was
# smoothed, and no unit, so it carries no length of its own.
psw_calib_attr <- "ps_calib_meta"

# Attributes describing a categorical exposure. These name the exposure levels
# rather than the units, so they carry no length of their own.
psw_categorical_attrs <- c("n_categories", "category_names", "focal_category")

# What the weights record about the exposure they were built for: its type, and,
# for weights whose value is a ratio of densities, the record of that ratio.
# Both describe the exposure rather than the units, so both carry no length of
# their own and hold at any length.
psw_exposure_attrs <- c("exposure_type", "density_meta", "numerator_model")

# A modification record is judged against `to`, the object supplying it: the
# record was written for `to`'s observations, so data arriving at `to`'s length
# is the only data those indices describe. `n` is the number of observations the
# data arrives at. Zero-length data is exempt for the reason a stabilization
# score is: it lines up with nothing and so contradicts nothing, and a prototype
# that keeps the record lets the restore building the real result carry it on to
# the observations.
#
# Data at `to`'s length is not enough on its own. A slice that reorders the
# units arrives at the same length as one that leaves them where they were, and
# a restore is not handed the subscript that would tell the two apart. So the
# indices are kept only where the caller vouches that every unit is still at its
# position (`in_place`): elementwise arithmetic, and truncating the weights
# themselves. `[` knows its subscript and re-indexes the records itself
# (`reindex_psw_records()`). Every other restore of observations drops their
# positions.
modification_meta_aligns <- function(n, to, in_place = FALSE) {
  n == 0 || (in_place && n == length(to))
}

# How each positional record is re-indexed onto a subscript, and how its
# positions are dropped. What a record says about the modification itself, its
# method, bounds, and whether the model was refit, names no unit and holds at
# any length and in any order, so a drop leaves it for the flags, the footer, and
# the bound comparison of a later combine to read.
reindex_psw_record <- function(field, meta, i) {
  switch(
    field,
    ps_trim_meta = reindex_trim_record(meta, i),
    psw_censoring_meta = reindex_censoring_record(meta, i),
    reindex_trunc_record(meta, i)
  )
}

drop_psw_record <- function(field, meta) {
  switch(
    field,
    ps_trim_meta = drop_trim_record(meta),
    psw_censoring_meta = NULL,
    drop_trunc_record(meta)
  )
}

# Whether a positional record describes `n` observations: a count the record
# wrote down, or, for the censoring record, its own length.
psw_record_covers <- function(field, meta, n) {
  if (identical(field, psw_censoring_attr)) {
    censoring_record_covers(meta, n)
  } else {
    record_covers(meta, n)
  }
}

drop_psw_record_positions <- function(attrs) {
  for (field in psw_modification_meta) {
    meta <- attrs[[field]]
    if (!is.null(meta)) {
      attrs[[field]] <- drop_psw_record(field, meta)
    }
  }

  attrs
}

# `i` holds the positions in `x` the result is built from, in the order it holds
# them. A record that covers `x` is re-indexed onto them; one that does not
# cannot be placed and loses its positions, as a restore drops them.
reindex_psw_records <- function(attrs, x, i) {
  n_obs <- length(x)

  for (field in psw_modification_meta) {
    meta <- attr(x, field)
    if (is.null(meta)) {
      next
    }
    attrs[[field]] <- if (psw_record_covers(field, meta, n_obs)) {
      reindex_psw_record(field, meta, i)
    } else {
      drop_psw_record(field, meta)
    }
  }

  attrs
}

# What the joint record can still say once data has arrived at `n` observations.
# The record names the two components rather than the units, with the one
# exception a stabilization score is: it holds a value per observation, and a
# score that no longer describes the observations the result holds is reported
# as absent, for the reason the score on the weights themselves is.
aligned_joint_wt_meta <- function(
  meta,
  n,
  in_place = FALSE,
  i = NULL,
  n_obs = NULL
) {
  if (is.null(meta) || is.null(meta$stabilization_score)) {
    return(meta)
  }

  scores <- meta$stabilization_score
  placed <- lapply(
    scores,
    place_stabilization_score,
    n = n,
    in_place = in_place,
    i = i,
    n_obs = n_obs
  )
  meta$stabilization_score[] <- placed

  aligned <- lengths(scores) == 0 | lengths(placed) > 0
  if (all(aligned)) {
    return(meta)
  }

  # The emptied slot is the slot a component the caller never stabilized on a
  # score has, so the drop is recorded rather than left to be read off an
  # absence. A component whose score is gone was stabilized on a numerator
  # nothing can rebuild, and an estimator that stands its own numerator in has
  # something to say about which component it did that for. A record already
  # carrying a mark keeps it: a later operation drops nothing a first one
  # already took, and what it took is still gone.
  meta$score_dropped <- joint_wt_dropped_scores(meta) | !aligned

  meta
}

# Every per-observation stabilization score a set of weights carries: the one on
# the weights themselves, and one per component of a product's record. All of
# them describe the same observations and are dropped on the same terms, so the
# drop is decided over the whole set rather than once per home.
psw_stabilization_scores <- function(x) {
  c(list(stabilization_score(x)), joint_wt_meta(x)$stabilization_score)
}

# The record `wt_joint()` leaves on a product weight. Like the categorical
# attributes, it names the two components rather than the units, so it carries
# no length of its own and holds at any length, save for the stabilization
# scores inside it, which `aligned_joint_wt_meta()` measures against the data.
psw_joint_attr <- "joint_wt_meta"

# Everything a psw carries beyond the six fields describing the weights as a
# whole. The score and the positional modification records are indexed by
# observation; the calibration record names a curve, the categorical attributes
# name exposure levels, the exposure records describe the exposure, and the
# joint record names the two components, so all of those hold at any length.
psw_length_free_attrs <- c(
  psw_calib_attr,
  psw_categorical_attrs,
  psw_exposure_attrs,
  psw_joint_attr
)

psw_carried_attrs <- c(
  "stabilization_score",
  psw_modification_meta,
  psw_length_free_attrs
)

# The attributes a disagreement has already dropped from a prototype under
# construction. vctrs folds `vec_ptype2()` over the inputs two at a time, so a
# prototype meets the third input carrying no trace of the second: without this
# record, an attribute the first pair dropped is carried back by a later pair
# that happens to agree, the result depends on the order the inputs were written
# in, and the warning naming the attribute as dropped is untrue of the result
# the caller gets. An attribute named here is dropped by every remaining pair
# and reported by none of them, so one operation reports each disagreement once
# and answers for it once.
#
# The record belongs to a prototype in the middle of a fold and reaches no
# further along any route this package controls: the only one that copies it is
# the one below, which stops at the first vector holding observations.
#
# One route outside that control carries it further, the same mechanism by which
# a modification record travels out of `model.frame()`. Base R's `[<-` grows a
# zero-length vector and re-attaches its attributes to the grown result, so a
# prototype that carries the record and is then subassigned into arrives at
# observations still carrying it. The only thing that reads the record is a
# later combine, which then drops an attribute the inputs agreed on and would
# otherwise have carried, silently. That is the same silent drop the design
# already accepts in exchange for reporting each disagreement once, so it is
# recorded here rather than guarded against.
psw_conflicted_attr <- "psw_conflicted_attrs"


conflicted_psw_attrs <- function(x) {
  out <- attr(x, psw_conflicted_attr)
  if (is.null(out)) character() else out
}

# The carried attributes `to` can still speak for once data has arrived at `n`
# observations. One indexed by observation that does not describe `n` of them is
# reported as absent, so a later read sees nothing rather than a record silently
# misaligned with the weights.
aligned_psw_attrs <- function(to, n, in_place = FALSE, i = NULL) {
  attrs <- lapply(psw_carried_attrs, function(attribute) attr(to, attribute))
  names(attrs) <- psw_carried_attrs

  n_obs <- length(to)
  attrs["stabilization_score"] <- list(place_stabilization_score(
    attrs$stabilization_score,
    n,
    in_place = in_place,
    i = i,
    n_obs = n_obs
  ))

  if (!is.null(i)) {
    attrs <- reindex_psw_records(attrs, to, i)
  } else if (!modification_meta_aligns(n, to, in_place)) {
    attrs <- drop_psw_record_positions(attrs)
  }

  attrs[psw_joint_attr] <- list(aligned_joint_wt_meta(
    attrs[[psw_joint_attr]],
    n,
    in_place = in_place,
    i = i,
    n_obs = n_obs
  ))

  # The record of what a fold has already dropped belongs to the prototype being
  # folded and goes no further. Data arriving at observations is the result the
  # caller holds, and the fold that settled its type is over by then. A combined
  # result that holds no observations is the one thing vctrs cannot tell apart
  # from the prototype it was built from, so it keeps the record; it names
  # nothing about observations there are none of.
  if (n == 0) {
    attrs[psw_conflicted_attr] <- list(attr(to, psw_conflicted_attr))
  }

  attrs
}

# The psw type is every attribute the object carries, so anything that rebuilds
# a psw around another vector's data owes all of them: the seven fields
# describing the weights as a whole, then the carried attributes, which the
# caller has already reduced to what the result is entitled to.
build_psw <- function(
  x,
  estimand,
  stabilized,
  trimmed,
  truncated,
  calibrated,
  wt_truncated,
  sampling_weighted,
  attrs
) {
  out <- new_psw(
    x,
    estimand = estimand,
    stabilized = stabilized,
    trimmed = trimmed,
    truncated = truncated,
    calibrated = calibrated,
    stabilization_score = attrs$stabilization_score,
    wt_truncated = wt_truncated,
    sampling_weighted = sampling_weighted
  )

  for (attribute in setdiff(names(attrs), "stabilization_score")) {
    attr(out, attribute) <- attrs[[attribute]]
  }

  out
}

# `in_place` and `i` say how the data relates to `to`'s units; see
# `modification_meta_aligns()` and `reindex_psw_records()`.
carry_psw_metadata <- function(x, to, in_place = FALSE, i = NULL) {
  build_psw(
    x,
    estimand = estimand(to),
    stabilized = is_stabilized(to),
    trimmed = is_ps_trimmed(to),
    truncated = is_ps_truncated(to),
    calibrated = is_ps_calibrated(to),
    wt_truncated = is_wt_truncated(to),
    sampling_weighted = is_sampling_weighted(to),
    attrs = aligned_psw_attrs(to, length(x), in_place = in_place, i = i)
  )
}

# Two operands naming different estimands describe a result that targets both,
# which is what the pasted label says. An operand naming none has nothing to add
# to the other's label, so the label the one operand supplies stands for the
# result rather than being pasted against an empty half.
merge_psw_estimands <- function(x, y) {
  if (identical(x, y) || is.null(y)) {
    return(x)
  }

  if (is.null(x)) {
    return(y)
  }

  # A censoring factor is written after the treatment part, and once.
  if (estimand_records_censoring(x) || estimand_records_censoring(y)) {
    return(merge_censoring_estimands(x, y))
  }

  paste0(x, ", ", y)
}

# Which numerator a set of weights was divided by, as the merge compares it. A
# fitted model the caller supplied is one answer and the marginal probability of
# the level each unit took is another, and weights recording the second record
# no model at all. Compared as attribute values, that reads as one operand
# recording nothing rather than as two operands recording different numerators,
# and the merge carries the model onto a result half of which was never
# stabilized on it. Compared as records, model against no model is the
# disagreement it already is inside a density record.
#
# Weights that are a ratio of densities record their numerator in that record,
# which answers for it and names the model there, and unstabilized weights were
# divided by no numerator at all. Neither records a numerator here, so neither
# has anything to disagree with and both leave the other operand's model
# standing, which is the single-operand route every carried attribute takes.
psw_numerator_record <- function(x, attrs) {
  if (!is_stabilized(x) || !is.null(attrs$density_meta)) {
    return(NULL)
  }

  list(model = attrs$numerator_model)
}

# An operation on two psw objects has two sets of carried attributes to answer
# for, each already reduced to what it can still speak for at the result's
# length. One only a single operand records has nothing to disagree with, which
# is what the single-operand route carries through `w * 1`. One both record
# identically describes the result either way. One they record differently
# describes neither, so it is dropped and named in `conflicts` for the caller to
# report. One an earlier pair of the same operation already dropped stays
# dropped, and is named in `conflicted` rather than `conflicts` so it is not
# reported a second time.
merge_psw_attrs <- function(x, y, n, fields = psw_carried_attrs) {
  # Two operands combine elementwise, so each unit stays at its position.
  x_attrs <- aligned_psw_attrs(x, n, in_place = TRUE)
  y_attrs <- aligned_psw_attrs(y, n, in_place = TRUE)
  x_attrs["numerator_model"] <- list(psw_numerator_record(x, x_attrs))
  y_attrs["numerator_model"] <- list(psw_numerator_record(y, y_attrs))
  dropped <- union(conflicted_psw_attrs(x), conflicted_psw_attrs(y))

  attrs <- list()
  conflicts <- character()

  for (field in fields) {
    x_value <- x_attrs[[field]]
    y_value <- y_attrs[[field]]

    value <- if (field %in% dropped) {
      NULL
    } else if (is.null(x_value) || psw_attrs_agree(field, x_value, y_value)) {
      y_value
    } else if (is.null(y_value)) {
      x_value
    } else {
      conflicts <- c(conflicts, field)
      NULL
    }

    attrs[field] <- list(value)
  }

  # A density record describes a continuous exposure, and the exposure type is
  # what says the result is one. A result that records no exposure type is not
  # described as continuous, so the density record has nothing left to be about
  # and goes with it, whether or not the other operand recorded a density to
  # disagree with. That drop names no disagreement of its own, so it is not
  # reported; it is named in `conflicted` so that a later pair of the same
  # operation cannot carry it back.
  exposure_dropped <- "exposure_type" %in% c(dropped, conflicts)
  for (field in c("density_meta", "numerator_model")) {
    if (exposure_dropped && field %in% names(attrs)) {
      attrs[field] <- list(NULL)
      dropped <- union(dropped, field)
      conflicts <- setdiff(conflicts, field)
    }
  }

  # The numerator was compared as the record of which numerator the weights
  # were divided by; what the result carries is the model that record names, or
  # nothing when it names none.
  if ("numerator_model" %in% names(attrs)) {
    attrs["numerator_model"] <- list(attrs$numerator_model$model)
  }

  list(
    attrs = attrs,
    conflicts = conflicts,
    conflicted = union(dropped, conflicts)
  )
}

# How two values of one carried attribute are compared. Identity is the question
# for all but the two records holding a density, each of which holds a function
# that is written afresh on every call and so is compared by what it says.
psw_attrs_agree <- function(field, x, y) {
  if (identical(field, "density_meta")) {
    return(density_meta_agrees(x, y))
  }

  # The numerator arrives as the record of which numerator the weights were
  # divided by, so two records agree when they name the same model, or when
  # neither names one and both therefore name the marginal numerator. A fitted
  # model carries the frame it was fit in and the call that made it, so two
  # models of the same numerator fit in two calls are not identical and are
  # compared by what they say, the way the model inside a density record is.
  if (identical(field, "numerator_model")) {
    return(numerator_models_agree(x$model, y$model))
  }

  if (identical(field, psw_joint_attr)) {
    return(joint_wt_meta_agrees(x, y))
  }

  # A calibration record is compared on what describes the calibration, the
  # comparison two calibrated scores are combined on.
  if (identical(field, psw_calib_attr)) {
    return(identical(calib_parameters(x), calib_parameters(y)))
  }

  identical(x, y)
}

# Two joint records describe the same product when they name the same pair of
# components. The exposure types and the stabilization flags are the values the
# record was written with, so identity answers for them, while each density slot
# holds a density record and is compared the way those are. A component
# weighting no density records nothing there, and two of those say the same
# thing.
#
# The numerator models are compared the way a single record's is, by what they
# say rather than by identity, since a fit carries the frame it was made in. A
# record written before the slot existed reads as one model per component and
# none of them fitted, so it agrees with a product of components that record no
# model rather than disagreeing with every record at all.
joint_wt_meta_agrees <- function(x, y) {
  agrees <- identical(x$exposure_type, y$exposure_type) &&
    identical(x$stabilized, y$stabilized) &&
    length(x$density) == length(y$density)

  if (!agrees) {
    return(FALSE)
  }

  models_x <- joint_wt_numerator_models(x)
  models_y <- joint_wt_numerator_models(y)

  if (length(models_x) != length(models_y)) {
    return(FALSE)
  }

  # A score is the numerator itself rather than a description of one, so two
  # records naming different scores describe different products and identity
  # answers for them. A record written before the slot existed reads as one
  # score per component and none of them supplied, so it agrees with a product
  # of components that record no score.
  if (
    !identical(
      joint_wt_stabilization_scores(x),
      joint_wt_stabilization_scores(y)
    )
  ) {
    return(FALSE)
  }

  # A component whose score was dropped and one that never held a score leave
  # the same empty slot and describe different products, so the mark telling
  # them apart is compared the way the rest of the record is.
  if (!identical(joint_wt_dropped_scores(x), joint_wt_dropped_scores(y))) {
    return(FALSE)
  }

  densities <- all(vapply(
    seq_along(x$density),
    function(i) density_meta_agrees(x$density[[i]], y$density[[i]]),
    logical(1)
  ))

  densities &&
    all(vapply(
      seq_along(models_x),
      function(i) numerator_models_agree(models_x[[i]], models_y[[i]]),
      logical(1)
    ))
}

# Unlike a drop for length, which happens to records that also travel by routes
# vctrs does not see, a disagreement is about the two objects the caller named
# and is reported once for the operation.
warn_conflicting_psw_attrs <- function(fields, call = rlang::caller_env()) {
  warn(
    c(
      "Dropping the {.field {fields}} attribute{?s} from the result.",
      i = "The two sets of weights record {cli::qty(fields)}{?it/them}
           differently, so neither value describes the result.",
      i = "Every attribute the two agree on is carried through."
    ),
    warning_class = "propensity_metadata_conflict_warning",
    call = call
  )
}

# Combining a single set of weights hands back that set, so every record naming
# its observations still describes them. vctrs cannot keep the records itself:
# its restore sees a zero-length prototype whether that prototype was sliced
# from the one input or supplied by a caller for data from somewhere else, so
# every combine through vctrs drops them. Only base `c()` knows it was handed
# one unnamed input and nothing more. Anything else, a second input, a name,
# or a `recursive` or `use.names` value vctrs refuses, goes to vctrs unchanged.
#' @export
c.psw <- function(..., recursive = FALSE, use.names = TRUE) {
  if (
    ...length() == 1L &&
      is.null(...names()) &&
      isFALSE(recursive) &&
      isTRUE(use.names)
  ) {
    return(..1)
  }

  NextMethod()
}

#' @export
vec_restore.psw <- function(x, to, ...) {
  restore_psw(x, to)
}

# The restore, for callers that can say more about the data than vctrs can:
# `in_place` vouches that every unit is still at its position, so the position
# records stay.
restore_psw <- function(x, to, in_place = FALSE) {
  # Extract numeric data if needed
  if (inherits(x, "psw")) {
    x <- vec_data(x)
  }

  # Only a restore announces the drop, because only a restore has an audience
  # for it: `to` is the weights the operation was performed on, so a user who
  # recorded a per-observation score has something to act on. In a cast, `to`
  # supplies the type and its score describes `to`'s own observations rather
  # than the incoming data. Outside vctrs' subassignment intermediates, where
  # the restore that follows reattaches the target's score anyway, a cast's `to`
  # is a prototype, which cannot carry a score misaligned with itself.
  warn_dropped_scores(to, length(x), in_place = in_place)

  carry_psw_metadata(x, to, in_place = in_place)
}

# The per-observation scores on `to` that an operation bringing data at `n`
# observations drops, announced once for the operation. A score kept, placed
# by a subscript, or held as a scalar is not mentioned.
warn_dropped_scores <- function(to, n, in_place = FALSE, i = NULL) {
  scores <- psw_stabilization_scores(to)
  dropped <- vapply(
    scores,
    function(score) {
      length(score) > 1 &&
        is.null(place_stabilization_score(
          score,
          n,
          in_place = in_place,
          i = i,
          n_obs = length(to)
        ))
    },
    logical(1)
  )
  if (!any(dropped)) {
    return(invisible())
  }

  lengths <- unique(lengths(scores[dropped]))
  problem <- if (all(lengths == n)) {
    "A score cannot be carried through an operation that may reorder the
     weights without saying how, such as {.fn vctrs::vec_slice} or
     {.fn dplyr::arrange}."
  } else {
    "A score of length {lengths} cannot be carried through an operation that
     changes the length of the weights to {n}."
  }

  warn(
    c(
      "Dropping the per-observation {.arg stabilization_score}.",
      i = problem,
      i = "The result is still marked as stabilized. Subset with {.code [},
           which reorders the score with the weights, or recompute the weights
           on the result if you need a score aligned with them."
    ),
    warning_class = "propensity_stabilization_score_warning",
    # Restore is reached through vctrs' internal dispatch, whose call would
    # be reported here and names nothing the caller wrote.
    call = NULL
  )
}

# The weights with every per-observation score removed, so that a slice built
# from them has no score for its restore to drop and announce.
without_observation_scores <- function(x) {
  if (length(attr(x, "stabilization_score")) > 1) {
    attr(x, "stabilization_score") <- NULL
  }

  meta <- attr(x, psw_joint_attr)
  if (any(lengths(meta$stabilization_score) > 1)) {
    meta$stabilization_score[lengths(meta$stabilization_score) > 1] <- list(
      NULL
    )
    attr(x, psw_joint_attr) <- meta
  }

  x
}

# `[` is the one slice that knows its subscript, so it carries the position
# records and the per-observation scores through it rather than leaving the
# restore behind `NextMethod()` to drop them. `x[]` takes every unit where it
# is. The slice itself is taken from weights without their per-observation
# scores, so its restore has nothing to drop and announce; the result is then
# rebuilt from the weights as given. An empty result is built as a restore
# builds it, since a prototype keeps what it was sliced with.
#' @export
`[.psw` <- function(x, i, ...) {
  if (missing(i)) {
    return(x)
  }

  source <- x
  has_scores <- any(lengths(psw_stabilization_scores(x)) > 1)
  if (has_scores) {
    x <- without_observation_scores(x)
  }

  out <- NextMethod()
  if (!inherits(out, "psw")) {
    return(out)
  }

  has_records <- any(psw_modification_meta %in% names(attributes(source)))
  if (!has_records && !has_scores) {
    return(out)
  }

  if (length(out) == 0) {
    return(carry_psw_metadata(vec_data(out), source))
  }

  loc <- vec_as_location(i, n = length(source), names = names(source))
  warn_dropped_scores(source, length(loc), i = loc)
  carry_psw_metadata(vec_data(out), source, i = loc)
}

# Marking weights as missing moves no unit, so it goes through base `[<-`, which
# keeps every attribute of the weights, rather than through vctrs' method, whose
# restore cannot tell an assignment from a reordering and drops the positions.
#' @export
`is.na<-.psw` <- function(x, value) {
  x[value] <- NA_real_
  x
}

# What a psw is, as opposed to which observations it holds: the estimand the
# weights answer, whether they were stabilized and against what score, and which
# modification of the propensity scores they were built from, whether the
# weights themselves were truncated, and whether they carry sampling weights.
# Weights with sampling weights and weights without them describe different
# populations, so the two have no common type. The bound a truncation applied
# is left out:
# a cast is also how a psw is checked against its own prototype, which carries
# no record, so the bound is compared only where two inputs combine.
# `vec_ptype2()` and `vec_cast()` read the same set, so weights that combine
# without complaint are also each other's type.
psw_type_fields <- function(x) {
  list(
    estimand = estimand(x),
    stabilized = attr(x, "stabilized"),
    stabilization_score = stabilization_score(x),
    trimmed = is_ps_trimmed(x),
    truncated = is_ps_truncated(x),
    calibrated = is_ps_calibrated(x),
    wt_truncated = is_wt_truncated(x),
    sampling_weighted = is_sampling_weighted(x)
  )
}

# How a disagreement on each field is named. The estimand is named with the two
# values themselves and is reported separately.
psw_type_field_problems <- c(
  stabilized = "different stabilization status",
  stabilization_score = "different stabilization scores",
  trimmed = "different trimming status",
  truncated = "different truncation status",
  calibrated = "different calibration status",
  wt_truncated = "different weight truncation status",
  sampling_weighted = "different sampling weight status"
)

# The first field the two objects describe differently, named the way the
# coercion warning names it, or `NULL` when they agree throughout. Both the
# combine and the cast report a disagreement, and reading it out of one place
# keeps them describing the same one.
psw_type_disagreement <- function(x, y) {
  x_fields <- psw_type_fields(x)
  y_fields <- psw_type_fields(y)

  if (!identical(x_fields$estimand, y_fields$estimand)) {
    return(paste0(
      "incompatible estimands '",
      x_fields$estimand,
      "' and '",
      y_fields$estimand,
      "'"
    ))
  }

  for (field in names(psw_type_field_problems)) {
    if (!identical(x_fields[[field]], y_fields[[field]])) {
      return(psw_type_field_problems[[field]])
    }
  }

  NULL
}

#' @export
vec_ptype2.psw.psw <- function(x, y, ...) {
  problem <- psw_type_disagreement(x, y)
  if (!is.null(problem)) {
    warn_incompatible_metadata(x, y, problem)
    return(double())
  }

  # Weights trimmed or truncated differently, or truncated at different bounds,
  # target different estimands, so they have no common type. Only a combine
  # sees both inputs' records, which is why they are compared here and not in
  # `psw_type_disagreement()`, which a cast also reads.
  problem <- psw_record_disagreement(x, y)
  if (!is.null(problem)) {
    warn_incompatible_metadata(x, y, problem)
    return(double())
  }

  # The prototype is shared by inputs whose observations are appended one after
  # another, so the positions a modification record names would describe units
  # from the other input. Nothing rebuilding the combined vector is handed the
  # offsets, so the records reach the prototype without their positions, which
  # keeps what they say about the modification for the next pair of a fold to
  # compare and for the result to report. The calibration record names a curve
  # rather than positions, the categorical attributes name exposure levels, the
  # exposure records describe the exposure rather than any unit, and the joint
  # record names the two components a product was built from, so all of them
  # mean the same thing at the combined length.
  merged <- merge_psw_attrs(x, y, 0, fields = psw_length_free_attrs)
  if (length(merged$conflicts) > 0) {
    warn_conflicting_psw_attrs(merged$conflicts)
  }

  out <- build_psw(
    double(),
    estimand = estimand(x),
    stabilized = is_stabilized(x),
    trimmed = is_ps_trimmed(x),
    truncated = is_ps_truncated(x),
    calibrated = is_ps_calibrated(x),
    wt_truncated = is_wt_truncated(x),
    sampling_weighted = is_sampling_weighted(x),
    attrs = c(
      list(stabilization_score = stabilization_score(x)),
      combined_psw_records(x, y),
      merged$attrs
    )
  )

  if (length(merged$conflicted) > 0) {
    attr(out, psw_conflicted_attr) <- merged$conflicted
  }

  out
}

#' @export
vec_ptype2.psw.double <- function(x, y, ...) {
  warn_class_downgrade("psw")
  double()
}

#' @export
vec_ptype2.double.psw <- function(x, y, ...) {
  warn_class_downgrade("psw")
  double()
}

# A cast returns `x`'s data in `to`'s type, so the data is stripped back to bare
# doubles and the whole type, metadata included, comes from `to`.
cast_to_psw <- function(x, to) {
  x <- vec_cast(vec_data(x), to = double())
  attributes(x) <- NULL

  # `to` describes its own units, or none if it is a prototype, and not the
  # data being cast, so its position records and per-observation scores are
  # dropped for any data with observations. Subassignment casts the replacement
  # too, but base `[<-` then keeps the target's own attributes, so what the cast
  # carries never reaches its result.
  carry_psw_metadata(x, to)
}

# A cast returns `x`'s values in `to`'s type, and a psw's type is the whole
# description of the weights. Weights described one way are not weights
# described another way, so a cast between them has no result to give. The
# refusal is what `[<-` rests on: subassignment casts the replacement to the
# target's type and then leaves base R to keep the target's attributes, so a
# cast that hands `x` back unexamined would write weights for one estimand into
# weights for another under the target's description.
#
# Most of what is compared goes unmentioned by `vec_ptype_full()`, so the two
# types can render identically and the refusal would read as a type that cannot
# be converted to itself. The disagreeing field is named alongside them.
#' @export
vec_cast.psw.psw <- function(x, to, ...) {
  # The modification records are compared too, by what they say about the
  # modification, as a combine compares them: subassignment would otherwise
  # write weights modified one way under a record describing another. A value
  # with no record, and a prototype that took its record from agreeing inputs,
  # has nothing to disagree with.
  problem <- psw_type_disagreement(x, to)
  if (is.null(problem)) {
    problem <- psw_record_disagreement(x, to)
  }
  if (!is.null(problem)) {
    vctrs::stop_incompatible_cast(
      x,
      to,
      x_arg = "",
      to_arg = "",
      details = cast_problem_details(problem, x, to)
    )
  }

  x
}

# A disagreement about the score is the one a caller meets most when assigning
# weights into weights stabilized per observation, and the bare field name says
# nothing about what to do. The score belongs to the units of each vector, so
# the value's cannot be written under the target's.
cast_problem_details <- function(problem, x, to) {
  # A record disagreement is not visible in the type labels, which can read the
  # same on both sides, so the refusal says what to do about it.
  if (
    problem %in%
      psw_record_problems &&
      identical(vec_ptype_full(x), vec_ptype_full(to))
  ) {
    return(c(
      problem,
      i = paste(
        "Assign `vec_data()` of the value to keep the target's record, or",
        "rebuild the weights from one modification."
      )
    ))
  }

  scores <- list(stabilization_score(x), stabilization_score(to))
  if (
    !identical(problem, psw_type_field_problems[["stabilization_score"]]) ||
      !any(lengths(scores) > 1)
  ) {
    return(problem)
  }

  c(
    problem,
    i = paste(
      "The value's per-observation `stabilization_score` does not match the",
      "target's, and a score describes the units of the weights that carry it."
    ),
    i = paste(
      "Assign `vec_data()` of the value to keep the target's score, or rebuild",
      "the weights once the values are assigned."
    )
  )
}

#' @export
vec_cast.psw.double <- function(x, to, ...) cast_to_psw(x, to)

#' @export
vec_cast.double.psw <- function(x, to, ...) vec_data(x)

#' @export
vec_ptype2.psw.character <- function(x, y, ...) {
  warn_class_downgrade("psw", "character")
  character()
}

#' @export
vec_ptype2.character.psw <- function(x, y, ...) {
  warn_class_downgrade("psw", "character")
  character()
}

#' @export
vec_cast.character.psw <- function(x, to, ...) as.character(vec_data(x))


# Weights are quantities with fractional parts, so meeting an integer in the
# integers would round every one of them away: the combination would report the
# class it dropped and then silently change the numbers it kept. The common type
# is the one that holds both sets of values, which is what `ps_trim` and
# `ps_trunc` already answer. An explicit cast to integer is a different request,
# and vctrs' own check reports the loss there.
#' @export
vec_ptype2.psw.integer <- function(x, y, ...) {
  warn_class_downgrade("psw")
  double()
}

#' @export
vec_ptype2.integer.psw <- function(x, y, ...) {
  warn_class_downgrade("psw")
  double()
}

#' @export
vec_cast.psw.integer <- function(x, to, ...) cast_to_psw(x, to)

#' @export
vec_cast.integer.psw <- function(x, to, ...) {
  vec_cast(vec_data(x), integer(), x_arg = "psw")
}

#' @export
vec_cast.psw.ps_trim <- function(x, to, ...) cast_to_psw(x, to)

#' @export
vec_cast.ps_trim.psw <- function(x, to, ...) {
  ps_trim(vec_data(x), method = "ps", lower = 0, upper = 1)
}

#' @export
vec_cast.psw.ps_trunc <- function(x, to, ...) cast_to_psw(x, to)

#' @export
vec_cast.ps_trunc.psw <- function(x, to, ...) {
  cast_to_unbounded_ps_trunc(vec_data(x))
}
