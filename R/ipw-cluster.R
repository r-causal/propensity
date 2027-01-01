# Cluster-robust standard errors for ipw(). `.cluster` names the cluster each
# unit belongs to, and every standard error method sums the units'
# contributions within their cluster before squaring them. That is the
# cluster-robust sandwich with an independence working correlation: the
# estimating equations, and so the point estimates, are the ones the
# unclustered fit solves, and only the meat changes.
#
# Every clustered variance takes the CR1 small-sample correction,
# G / (G - 1) * (n - 1) / (n - p) over G clusters formed from n units with p
# parameters, the convention of `sandwich::vcovCL(type = "HC1")` and Stata's
# `regress`, and its intervals and p-values are referred to t on G - 1 degrees
# of freedom.
#
# Most of what is here is unexported and splits four ways: resolving `.cluster`
# into one cluster per unit the fits kept, the two places the clusters enter a
# variance (the stacked estimating equations and the influence functions), the
# reference distribution the inference is read against, and the record the
# result keeps of how many clusters there were.

# Whether a captured `.cluster` names nothing, which is the default. Every path
# behaves exactly as it did before `.cluster` existed when it holds.
ipw_cluster_absent <- function(.cluster) {
  is.null(.cluster) || rlang::quo_is_null(.cluster)
}

# ---- resolving the clusters -------------------------------------------------

# The clusters a `.cluster` request names, or NULL when it names nothing.
#
# `data` is the frame the column forms are read from, which is the frame `.by`
# reads its modifier from: `.data` restricted to the rows the fits kept when the
# caller supplied one, and the outcome model's own model frame otherwise. A
# column read from it is aligned to the units by construction. `from_data` says
# which of the two it is, which only changes what a missing column is reported
# as missing from.
#
# A vector the caller computed is read at that length, at the length of the
# frame `model` was given, or at the length of the `.data` the caller supplied.
# At the length of the frame `model` was given, the rows the model dropped for
# missing values are dropped from the vector too. Those are the rows the model
# frame records under its `na.action` attribute, for `na.omit` and `na.exclude`
# alike. At the length of `.data`, the rows `.data` was restricted to are kept,
# which `data_rows` records when a restriction was made; see
# `ipw_data_rows_record()`. Those are the rows every other per-unit quantity
# here is restricted by. `model` is the outcome model, or the propensity score
# model where the units are every row that model was fit to, and `model_name`
# names it for the refusal.
#
# The result holds an integer code per unit, in the order the units are stacked
# in, the number of distinct clusters, the value each code stands for, and
# what the request is called. A missing value is refused after the
# alignment, so a cluster missing only on a row the models dropped is never
# seen.
ipw_resolve_cluster <- function(
  .cluster,
  data,
  model,
  from_data = TRUE,
  data_rows = NULL,
  model_name = "the outcome model",
  call = rlang::caller_env()
) {
  if (ipw_cluster_absent(.cluster)) {
    return(NULL)
  }

  n <- nrow(data)
  values <- ipw_cluster_values(.cluster, data, from_data, call = call)
  check_ipw_cluster_type(values, call = call)
  values <- ipw_align_cluster(
    values,
    n,
    model,
    data_rows = data_rows,
    model_name = model_name,
    call = call
  )
  check_ipw_cluster_missing(values, call = call)

  id <- match(values, unique(values))
  n_clusters <- length(unique(id))

  if (n_clusters < 2L) {
    abort(
      c(
        "{.arg .cluster} must name at least two clusters.",
        x = "Every unit the models were fit to belongs to the same cluster.",
        i = "A cluster-robust variance sums each cluster's contributions \\
        before squaring them, and the contributions of the whole sample sum to \\
        zero, so with a single cluster there is no variation between \\
        clusters to estimate a variance from.",
        i = "Omit {.arg .cluster} if the units are independent."
      ),
      error_class = "propensity_ipw_cluster_arg_error",
      call = call
    )
  }

  list(
    id = id,
    n_clusters = n_clusters,
    correction = ipw_cluster_correction(),
    labels = unique(values),
    name = ipw_cluster_name(.cluster)
  )
}

# What a `.cluster` request is called where a report names it: the column a
# bare name or a string names, and otherwise the expression as written.
ipw_cluster_name <- function(.cluster) {
  expr <- rlang::quo_get_expr(.cluster)
  if (rlang::is_string(expr)) {
    return(expr)
  }
  rlang::as_label(expr)
}

# The values a `.cluster` request evaluates to. A bare name is a column of
# `data` when `data` has one by that name, and is otherwise looked up where the
# call was written, so a vector held in a variable reads the same as one written
# out. Anything else is evaluated with the columns of `data` in scope, which
# reads both an expression of the columns, such as `interaction(site, ward)`,
# and a vector written out in full. Whichever way it was reached, a single
# string names a column, so a column name written out, held in a variable, or
# forwarded by a function that wraps `ipw()` all reach the same column, as they
# do for `.by`.
ipw_cluster_values <- function(
  .cluster,
  data,
  from_data,
  call = rlang::caller_env()
) {
  expr <- rlang::quo_get_expr(.cluster)

  if (rlang::is_symbol(expr)) {
    name <- rlang::as_string(expr)
    if (name %in% names(data)) {
      return(data[[name]])
    }
    if (!rlang::env_has(rlang::quo_get_env(.cluster), name, inherit = TRUE)) {
      abort_ipw_cluster_column(name, from_data, call = call)
    }

    values <- rlang::eval_tidy(.cluster)
  } else {
    values <- rlang::eval_tidy(.cluster, data = data)
  }

  if (is.character(values) && length(values) == 1L && nrow(data) > 1L) {
    if (!values %in% names(data)) {
      abort_ipw_cluster_column(values, from_data, call = call)
    }

    return(data[[values]])
  }

  values
}

abort_ipw_cluster_column <- function(name, from_data, call) {
  where <- if (from_data) {
    "{.arg .data}"
  } else {
    "the outcome model's frame, which holds only the columns its formula \\
    reads"
  }
  remedy <- if (from_data) {
    "Name a column of {.arg .data}, or supply the cluster of each unit as a \\
    vector."
  } else {
    "Supply {.arg .data} holding the column, or supply the cluster of each \\
    unit as a vector."
  }

  abort(
    c(
      "{.arg .cluster} must name a column or supply one cluster per unit.",
      x = paste0("There is no column {.val {name}} in ", where, "."),
      i = remedy
    ),
    error_class = "propensity_ipw_cluster_arg_error",
    call = call
  )
}

check_ipw_cluster_type <- function(values, call = rlang::caller_env()) {
  if (is.atomic(values) && is.null(dim(values)) && length(values) > 0L) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg .cluster} must be a vector with one cluster per unit.",
      x = "It is {.obj_type_friendly {values}}."
    ),
    error_class = "propensity_ipw_cluster_arg_error",
    call = call
  )
}

ipw_align_cluster <- function(
  values,
  n,
  model,
  data_rows = NULL,
  model_name = "the outcome model",
  call = rlang::caller_env()
) {
  len <- length(values)
  if (identical(len, n)) {
    return(values)
  }

  # The two longer readings, each the length it is read at and the rows it
  # keeps. A reading that would keep every row is no reading at all, since the
  # vector would then be one value per unit and was taken above.
  omitted <- as.integer(stats::na.action(stats::model.frame(model)))
  n_given <- n + length(omitted)
  by_model <- if (length(omitted) > 0L) {
    seq_len(n_given)[-omitted]
  }
  n_data <- data_rows$n
  by_data <- if (!is.null(data_rows) && !identical(n_data, n)) {
    data_rows$kept
  }

  # Both readings are read at the same length and keep different rows of it,
  # so there is no saying which rows a vector of that length describes, and
  # neither reading takes one.
  ambiguous <- !is.null(by_model) &&
    !is.null(by_data) &&
    identical(n_given, n_data) &&
    !identical(by_model, by_data)

  if (ambiguous && identical(len, n_given)) {
    abort(
      c(
        "{.arg .cluster} must have one value per unit the models were fit to.",
        x = "{.arg .cluster} has length {len}, which is both the number of \\
        rows {model_name} was given and the number of rows of {.arg .data}, \\
        and the two keep different rows.",
        i = "Supply one value per unit, {n} in all, or name a column of \\
        {.arg .data}."
      ),
      error_class = "propensity_ipw_cluster_length_error",
      call = call
    )
  }

  if (!is.null(by_model) && identical(len, n_given)) {
    return(values[by_model])
  }
  if (!is.null(by_data) && identical(len, n_data)) {
    return(values[by_data])
  }

  # Each longer length is offered once, and an ambiguous one not at all.
  abort(
    c(
      "{.arg .cluster} must have one value per unit the models were fit to.",
      x = "{.arg .cluster} has length {len}.",
      i = "The models were fit to {n} unit{?s}.",
      i = if (!is.null(by_model) && !ambiguous) {
        "A vector as long as the {n_given} rows {model_name} was given is \\
        also accepted, the rows it dropped being dropped from it too."
      },
      i = if (!is.null(by_data) && !identical(n_data, n_given)) {
        "A vector as long as the {n_data} rows of {.arg .data} is also \\
        accepted, the rows the models did not read being dropped from it too."
      }
    ),
    error_class = "propensity_ipw_cluster_length_error",
    call = call
  )
}

# The record of which rows of the frame the caller supplied as `.data` a frame
# restricted from it holds, so that a cluster vector as long as `.data` can be
# restricted to the same rows: `n` is the number of rows `.data` had and `kept`
# the indices of the rows kept, in order. There is no record where no
# restriction was made, and `ipw_align_cluster()` is then given `NULL`.
ipw_data_rows_record <- function(n, kept) {
  list(n = as.integer(n), kept = kept)
}

check_ipw_cluster_missing <- function(values, call = rlang::caller_env()) {
  n_missing <- sum(is.na(values))
  if (n_missing == 0L) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg .cluster} must have no missing values on the units the models \\
      were fit to.",
      x = "{n_missing} unit{?s} {?has/have} no cluster.",
      i = "Every unit has to belong to a cluster for its contribution to be \\
      summed into one. Give a unit that shares a cluster with no other unit a \\
      cluster of its own."
    ),
    error_class = "propensity_ipw_cluster_missing_error",
    call = call
  )
}

# ---- the clusters in a variance ---------------------------------------------

# The small-sample correction every clustered variance takes: `"CR1"`, or
# `"none"` for the uncorrected cluster sandwich referred to the standard normal.
# Nothing a caller passes reaches it; it is a function rather than a constant so
# that the uncorrected reading, which with one unit per cluster is the
# unclustered fit exactly, can be reached in testing.
ipw_cluster_correction <- function() {
  "CR1"
}

# The multiplier the influence-function routes scale a clustered variance by:
# the CR1 factor G / (G - 1) * (n - 1) / (n - p) over G clusters formed from n
# units with p parameters, or 1 where the correction is switched off. The
# M-estimation route takes the same factor from deli, which applies it to the
# meat of any aggregated stack; see `ipw_cluster_psi()`.
ipw_cluster_vcov_factor <- function(cluster, n, p) {
  if (!identical(cluster$correction, "CR1")) {
    return(1)
  }

  g <- cluster$n_clusters
  g / (g - 1) * (n - 1) / (n - p)
}

# The stacked estimating equations with each cluster's columns summed into one.
# The root of the summed equations is unchanged, since a sum over clusters of
# sums within them is the sum over the units, and so is the bread, which is the
# derivative of those same summed equations. Only the meat, the outer product
# of the columns, is formed from the cluster sums.
#
# `deli::aggregate_efuncs()` marks its return with the number of units it
# summed, and deli applies CR1 to the meat of any return that carries the mark,
# counting every parameter of the stacked system. With the correction switched
# off the mark is dropped, and deli reads the return as it would any other.
ipw_cluster_psi <- function(psi, cluster) {
  if (is.null(cluster)) {
    return(psi)
  }

  id <- cluster$id
  if (identical(cluster$correction, "CR1")) {
    return(function(theta) deli::aggregate_efuncs(psi(theta), id))
  }

  function(theta) {
    out <- deli::aggregate_efuncs(psi(theta), id)
    attr(out, "deli_n_units") <- NULL
    out
  }
}

# The parameters whose standard errors the solve of a clustered stack has to
# resolve: those a clustered result reports. They are the outcome model's
# coefficients, which the conditional reading reports and which are the
# reported rows of a continuous exposure's slope or dose basis, along with the
# counterfactual means and the effects, overall and within each stratum.
# `NULL` without clusters, which has the solve resolve every parameter as it
# always has.
#
# A clustered stack can hold parameters whose clustered variance is zero, since
# their influence sums to zero within every cluster. The coefficient on a unit
# covariate beside its own cluster mean, under a treatment every unit in a
# cluster shares, is such a parameter: it is 0 in every sample. The coefficients
# of a fixed effect per cluster come close to it in small clusters. Their
# standard errors are rounding at any step, and comparing them between steps
# would refuse a fit whose reported standard errors are resolved.
ipw_cluster_resolve <- function(cluster, layout) {
  if (is.null(cluster)) {
    return(NULL)
  }

  blocks <- c("out", "mu", "contrast", "by_mu", "by_contrast")
  unlist(layout$idx[blocks], use.names = FALSE)
}

# The clusters as the influence-function routes read them, carrying the
# multiplier those routes scale their covariance by. `p` is the number of
# parameters the route's variance describes.
ipw_cluster_influence <- function(cluster, n, p) {
  if (is.null(cluster)) {
    return(NULL)
  }

  cluster$factor <- ipw_cluster_vcov_factor(cluster, n, p)
  cluster
}

# The covariance of a set of influence functions summed within clusters, read
# the way the unclustered route reads them and then scaled by the CR1 factor
# the cluster record carries, so that a cluster of one unit each reproduces the
# unclustered reading exactly before the correction and its HC1 rescaling,
# n / (n - p), after it. The robust diagnostic's meat is the plain sum of
# squares over n^2, and the linearization's is the sample covariance over n,
# which is the sum of squares of the centered values over n (n - 1). The
# clustered forms sum the same values, centered on the linearization route,
# within each cluster first.
influence_cluster_covariance <- function(influence, n, exact, cluster) {
  influence <- as.matrix(influence)
  if (!exact) {
    influence <- sweep(influence, 2L, colMeans(influence))
  }

  sums <- rowsum(influence, cluster$id, reorder = FALSE)
  denominator <- if (exact) n^2 else n * (n - 1)

  crossprod(sums) / denominator * cluster$factor
}

# ---- the reference distribution ---------------------------------------------

# The degrees of freedom of the t distribution a clustered result's intervals
# and p-values are referred to, G - 1, which is the reference deli gives a CR1
# fit and the one Stata's `regress` uses with clusters. `NULL` for a result
# referred to the standard normal: an unclustered one, or a clustered one whose
# correction is switched off. Any correction other than none takes the same
# reference, since the degrees of freedom count the clusters rather than the
# parameters the correction accounts for.
ipw_cluster_reference_df <- function(cluster) {
  if (is.null(cluster) || identical(cluster$correction, "none")) {
    return(NULL)
  }

  as.integer(cluster$n_clusters - 1L)
}

# The same degrees of freedom, read from a built result rather than from the
# cluster record it was built from. A result referred to t(G - 1) carries the
# class `ipw_clustered`, so the class decides it; `NULL` otherwise, for the
# standard normal. Every surface that rebuilds an interval or a p-value of a
# built result reads the reference here.
ipw_reference_df <- function(x) {
  if (!inherits(x, "ipw_clustered")) {
    return(NULL)
  }

  as.integer(x$n_clusters - 1L)
}

# The two-sided critical value at `conf_level`, from the standard normal or,
# with `df`, from t on `df` degrees of freedom.
ipw_critical_value <- function(conf_level, df = NULL) {
  if (is.null(df)) {
    return(stats::qnorm(1 - (1 - conf_level) / 2))
  }

  stats::qt(1 - (1 - conf_level) / 2, df = df)
}

# The two-sided p-value of a test statistic, read against the same reference.
ipw_p_value <- function(statistic, df = NULL) {
  if (is.null(df)) {
    return(2 * stats::pnorm(abs(statistic), lower.tail = FALSE))
  }

  2 * stats::pt(abs(statistic), df = df, lower.tail = FALSE)
}

# ---- the record -------------------------------------------------------------

# The number of clusters a clustered result was estimated over, kept on the
# result so that `glance()` can report it beside the number of observations. A
# result whose inference is referred to t(G - 1) also gains the class
# `ipw_clustered`, whose methods report G - 1 residual degrees of freedom and
# keep every interval and p-value they report, in either reading and at any
# level, on the same reference. An unclustered result carries neither.
ipw_record_clusters <- function(result, cluster) {
  if (is.null(cluster)) {
    return(result)
  }

  result$n_clusters <- as.integer(cluster$n_clusters)
  if (!is.null(ipw_cluster_reference_df(cluster))) {
    class(result) <- c("ipw_clustered", class(result))
  }

  result
}

# The result with its stored intervals rebuilt at `level` on t(G - 1), so that
# the surfaces that rebuild a marginal interval at a level other than the
# stored one, which read the standard normal, find one stored at the level
# asked for. A level that is not one is left for those surfaces to refuse in
# their own words, and a result already stored at the level is returned as it
# is. The conditional reading is not read from this table; see
# `ipw_conditional_table()`.
ipw_cluster_restamp <- function(x, level) {
  valid <- is.numeric(level) &&
    length(level) == 1L &&
    !is.na(level) &&
    level > 0 &&
    level < 1
  df <- ipw_reference_df(x)
  if (!valid || is.null(df)) {
    return(x)
  }

  estimates <- x$estimates
  if (isTRUE(all(estimates[["conf.level"]] == level))) {
    return(x)
  }

  half_width <- ipw_critical_value(level, df) * estimates$std.err
  estimates$ci.lower <- estimates$estimate - half_width
  estimates$ci.upper <- estimates$estimate + half_width
  estimates$conf.level <- level
  x$estimates <- estimates
  x
}

# The outcome model's coefficients, the conditional reading, with their
# standard errors, test statistics, and p-values on the reference the result is
# read against. causalgenerics tables this reading on the standard normal,
# which is right for an unclustered result, so the methods below replace its
# p-values and intervals with these for a clustered one. The covariance is the
# one the conditional reading reports, which causalgenerics checks against the
# coefficients and orders by them. Every vector is named by coefficient and on
# the scale of the outcome model's linear predictor; `df` is `NULL` for the
# standard normal.
ipw_conditional_table <- function(x) {
  estimate <- stats::coef(x$outcome_mod)
  covariance <- stats::vcov(x, effects = "conditional")
  std_error <- sqrt(diag(covariance))[names(estimate)]
  statistic <- estimate / std_error
  df <- ipw_reference_df(x)

  list(
    estimate = estimate,
    std.error = std_error,
    statistic = statistic,
    p.value = ipw_p_value(statistic, df),
    df = df
  )
}

# The reading a call to one of the methods below reports: the one `effects`
# names when the caller passed it, and the one the result records otherwise.
# The next method has resolved and validated it by the time this is read.
ipw_cluster_reading <- function(x, effects = NULL) {
  if (is.null(effects)) ipw_stored_effects(x) else effects
}

# ---- methods ----------------------------------------------------------------

#' Methods for a clustered inverse probability weighted result
#'
#' A result of [ipw()] estimated with `.cluster` takes the CR1 small-sample
#' correction, or the delete-one-cluster variance for a continuous exposure,
#' and its confidence intervals and p-values use the
#' t distribution with \eqn{G - 1} degrees of freedom, where G is the number of
#' clusters; see **Clustered data** in [ipw()]. Such a result carries the class
#' `ipw_clustered` ahead of `ipw`, and these methods keep the intervals,
#' p-values, and degrees of freedom they report on that distribution. In every
#' other respect, the result reports what any [ipw()] result reports.
#'
#' `df.residual()` reports \eqn{G - 1}, the degrees of freedom of the
#' intervals and p-values, rather than the number of observations less the
#' number of parameters. Under M-estimation the stacked estimating functions
#' are summed into one column per cluster, so subtracting the parameters would
#' give the number of clusters less the number of parameters, which is
#' negative for a propensity score model with a fixed effect per cluster.
#' [pool_ipw()] and [mice::pool()] use \eqn{G - 1} as the complete-data degrees
#' of freedom.
#'
#' `confint()` and `as.data.frame()`, and through it [`tidy()`][tidy.ipw()],
#' use the same t distribution when you request a different confidence level
#' for marginal estimates and when you request confidence intervals or p-values
#' for the outcome model's coefficients. This includes models that report only
#' conditional estimates, such as those with a continuous exposure modeled using
#' `poly()`.
#'
#' `print()` prints what it prints for any [ipw()] result, then one line giving
#' the number of clusters, the correction, and the reference distribution,
#' t on \eqn{G - 1} degrees of freedom. In the conditional reading, the
#' coefficient table is headed `t value` and `Pr(>|t|)` and holds p-values from
#' that distribution. Conditional estimates with no standard errors,
#' as under `se_method = "linearization"` or `"robust"`, get no such line.
#'
#' @param object,x An `ipw` result estimated with `.cluster`.
#' @param parm,level Passed to the next method. `level` is the confidence level
#'   of the interval.
#' @param row.names,optional Passed to the next method.
#' @param ... Passed to the next method. `as.data.frame()` uses `conf.level` to
#'   set the confidence level and handles `conf.int`, `exponentiate`, and
#'   `effects` as the next method does. For `confint()`, `effects` selects
#'   marginal or conditional estimates.
#'
#' @return `df.residual()` returns the number of clusters less one, as an
#'   integer. `confint()` and `as.data.frame()` return the same structures as
#'   for any [ipw()] result, with the intervals on the t distribution.
#'   `print()` returns `x`, invisibly.
#'
#' @examples
#' set.seed(4)
#' n_clusters <- 30
#' cl <- rep(seq_len(n_clusters), each = 10)
#' u <- rnorm(n_clusters)[cl]
#' x1 <- rnorm(300) + 0.5 * u
#' z <- rbinom(300, 1, plogis(0.4 * x1 + 0.5 * u))
#' y <- rbinom(300, 1, plogis(-0.3 + 0.7 * z + 0.4 * x1 + u))
#' dat <- data.frame(cl, x1, z, y)
#'
#' ps_mod <- glm(z ~ x1, data = dat, family = binomial())
#' wts <- wt_ate(ps_mod)
#' outcome_mod <- glm(y ~ z, data = dat, family = quasibinomial(), weights = wts)
#' result <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
#'
#' result
#' df.residual(result)
#' confint(result, level = 0.9)
#'
#' # The outcome model's coefficients, on the same t distribution
#' as_conditional(result)
#'
#' @seealso [ipw()] for the estimator and **Clustered data** there for the
#'   correction and the reference distribution.
#'
#' @exportS3Method stats::df.residual ipw_clustered
df.residual.ipw_clustered <- function(object, ...) {
  ipw_reference_df(object)
}

#' @rdname df.residual.ipw_clustered
#' @exportS3Method stats::confint ipw_clustered
confint.ipw_clustered <- function(object, parm, level = 0.95, ...) {
  object <- ipw_cluster_restamp(object, level)
  # Forced for the reason `as.data.frame.ipw_clustered()` forces it. The next
  # method validates `parm` and `effects` and selects the rows.
  limits <- NextMethod()

  if (ipw_cluster_reading(object, list(...)[["effects"]]) != "conditional") {
    return(limits)
  }

  table <- ipw_conditional_table(object)
  rows <- rownames(limits)
  half_width <- ipw_critical_value(level, table$df) * table$std.error[rows]
  limits[, 1] <- table$estimate[rows] - half_width
  limits[, 2] <- table$estimate[rows] + half_width
  limits
}

#' @rdname df.residual.ipw_clustered
#' @export
as.data.frame.ipw_clustered <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...
) {
  # The level is read where the next method reads it, which defaults to 0.95.
  # Only the stored intervals are rebuilt; the next method validates the level
  # and builds the table from them.
  dots <- list(...)
  level <- dots[["conf.level"]]
  if (is.null(level)) {
    level <- 0.95
  }
  x <- ipw_cluster_restamp(x, level)

  # Forced here rather than returned as an unevaluated argument: a promise
  # holding `NextMethod()` runs in whatever frame first forces it, and a
  # refusal raised inside it would then name that frame rather than the call
  # the user made. The next method validates `conf.int`, `conf.level`,
  # `exponentiate`, and `effects`, so every refusal is the one an unclustered
  # result gives.
  frame <- NextMethod()

  if (ipw_cluster_reading(x, dots[["effects"]]) != "conditional") {
    return(frame)
  }

  # The rows of the conditional frame are the outcome model's coefficients in
  # order, which is the order of the table, so its columns are replaced in
  # place. That keeps the order of the columns and the covariance the frame
  # carries. The interval is built on the linear predictor's scale and moved to
  # the natural one afterwards, as the next method builds it.
  table <- ipw_conditional_table(x)
  frame$p.value <- unname(table$p.value)
  if (isTRUE(dots[["conf.int"]])) {
    half_width <- ipw_critical_value(level, table$df) * table$std.error
    lower <- unname(table$estimate - half_width)
    upper <- unname(table$estimate + half_width)
    if (isTRUE(dots[["exponentiate"]])) {
      lower <- exp(lower)
      upper <- exp(upper)
    }
    frame$conf.low <- lower
    frame$conf.high <- upper
  }

  frame
}

#' @rdname df.residual.ipw_clustered
#' @export
print.ipw_clustered <- function(x, ...) {
  conditional <- identical(ipw_stored_effects(x), "conditional")

  # A conditional reading whose outcome model carries no covariance prints no
  # standard errors, so there is nothing on any reference to print.
  has_se <- !conditional || inherits(x$outcome_mod, "ipw_model")

  if (conditional && has_se) {
    print_ipw_clustered_conditional(x, ...)
  } else {
    NextMethod()
  }

  if (has_se) {
    # A continuous exposure records the delete-one-cluster variance it carries
    # in place of the CR1 sandwich.
    variance <- if (identical(x$cluster_correction, "CR3")) {
      "delete-one-cluster (CR3) variance"
    } else {
      "CR1 correction"
    }
    cat("\n")
    cat(paste0(
      "Clustered standard errors: ",
      x$n_clusters,
      " clusters, ",
      variance,
      "; intervals and p-values use t(",
      ipw_reference_df(x),
      ")\n"
    ))
  }

  within <- x$within_cluster
  if (identical(within$route, "dose")) {
    cat(paste0(
      "Within-cluster dose model: ",
      within$n_clusters_used,
      " of ",
      within$n_clusters,
      " levels of ",
      within$group,
      " have two units or more\n"
    ))
  } else if (!is.null(within)) {
    cat(paste0(
      "Within-cluster propensity score: ",
      within$n_clusters_used,
      " of ",
      within$n_clusters,
      " clusters of ",
      within$group,
      " have treated and untreated units\n"
    ))
  }

  invisible(x)
}

# The conditional reading of a clustered result, printed as an unclustered
# result prints it but with its coefficient table on t(G - 1). causalgenerics
# prints that table on the standard normal and has no way to print it on
# another reference, so everything above the table is taken from its print of
# the result without the class, and the table is printed here.
print_ipw_clustered_conditional <- function(x, ...) {
  plain <- x
  class(plain) <- setdiff(class(x), "ipw_clustered")
  lines <- utils::capture.output(print(plain, ...))

  heading <- match("Conditional estimates (outcome model):", lines)
  if (is.na(heading)) {
    abort(
      "The conditional table of a clustered result has no heading to print \\
      it under.",
      error_class = "propensity_internal_error",
      .internal = TRUE
    )
  }
  cat(lines[seq_len(heading)], sep = "\n")

  table <- ipw_conditional_table(x)
  stats::printCoefmat(
    cbind(
      Estimate = table$estimate,
      `Std. Error` = table$std.error,
      `t value` = table$statistic,
      `Pr(>|t|)` = table$p.value
    ),
    has.Pvalue = TRUE,
    cs.ind = 1:2,
    tst.ind = 3
  )

  invisible(x)
}
