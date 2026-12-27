# Cluster-robust standard errors for ipw(). `.cluster` names the cluster each
# unit belongs to, and every standard error method sums the units'
# contributions within their cluster before squaring them. That is the
# cluster-robust sandwich with an independence working correlation: the
# estimating equations, and so the point estimates, are the ones the
# unclustered fit solves, and only the meat changes.
#
# Everything here is unexported and splits three ways: resolving `.cluster`
# into one cluster per unit the fits kept, the two places the clusters enter a
# variance (the stacked estimating equations and the influence functions), and
# the record the result keeps of how many clusters there were.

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
# A vector the caller computed is read either at that length or at the length
# of the frame the outcome model was given, in which case the rows the model
# dropped for missing values are dropped from the vector too. Those are the rows
# the model frame records under its `na.action` attribute, for `na.omit` and
# `na.exclude` alike, and they are the rows every other per-unit quantity here
# is restricted by: `.data` is restricted to the rows complete over the columns
# the models read, and only when that leaves exactly the outcome model's rows.
#
# The result holds an integer code per unit, in the order the units are stacked
# in, and the number of distinct clusters. A missing value is refused after the
# alignment, so a cluster missing only on a row the models dropped is never
# seen.
ipw_resolve_cluster <- function(
  .cluster,
  data,
  outcome_mod,
  from_data = TRUE,
  call = rlang::caller_env()
) {
  if (ipw_cluster_absent(.cluster)) {
    return(NULL)
  }

  n <- nrow(data)
  values <- ipw_cluster_values(.cluster, data, from_data, call = call)
  check_ipw_cluster_type(values, call = call)
  values <- ipw_align_cluster(values, n, outcome_mod, call = call)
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
        zero, so a single cluster leaves no variance to estimate.",
        i = "Omit {.arg .cluster} if the units are independent."
      ),
      error_class = "propensity_ipw_cluster_arg_error",
      call = call
    )
  }

  list(id = id, n_clusters = n_clusters)
}

# The values a `.cluster` request evaluates to. A bare name is a column of
# `data` when `data` has one by that name, and is otherwise looked up where the
# call was written, so a vector held in a variable reads the same as one written
# out. A single string names a column. Anything else is evaluated with the
# columns of `data` in scope, which reads both an expression of the columns,
# such as `interaction(site, ward)`, and a vector written out in full.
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

    return(rlang::eval_tidy(.cluster))
  }

  values <- rlang::eval_tidy(.cluster, data = data)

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
  outcome_mod,
  call = rlang::caller_env()
) {
  if (identical(length(values), n)) {
    return(values)
  }

  omitted <- as.integer(stats::na.action(stats::model.frame(outcome_mod)))
  n_given <- n + length(omitted)

  if (length(omitted) > 0L && identical(length(values), n_given)) {
    return(values[-omitted])
  }

  abort(
    c(
      "{.arg .cluster} must have one value per unit the models were fit to.",
      x = "{.arg .cluster} has length {length(values)}.",
      i = "The models were fit to {n} unit{?s}.",
      i = if (length(omitted) > 0L) {
        "A vector as long as the {n_given} rows the outcome model was given \\
        is also accepted, the rows it dropped being dropped from it too."
      }
    ),
    error_class = "propensity_ipw_cluster_length_error",
    call = call
  )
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

# The multiplier a clustered variance is scaled by, and the one place a
# small-sample correction for having few clusters would be written, such as the
# CR1 factor G / (G - 1) * (n - 1) / (n - p) over G clusters, n units, and p
# parameters. None is applied, so it is 1 for every fit.
#
# deli's own `finite_correction = "HC1"` is never asked for in its place. deli
# reads its n as the number of columns it is handed, which is the number of
# clusters once the contributions are aggregated, and it refuses a system with
# more parameters than that, which a fixed effect per cluster in the propensity
# score model routinely produces.
ipw_cluster_vcov_factor <- function(n_clusters, n, p) {
  1
}

# The stacked estimating equations with each cluster's columns summed into one.
# The root of the summed equations is unchanged, since a sum over clusters of
# sums within them is the sum over the units, and so is the bread, which is the
# derivative of those same summed equations. Only the meat, the outer product
# of the columns, is formed from the cluster sums.
ipw_cluster_psi <- function(psi, cluster) {
  if (is.null(cluster)) {
    return(psi)
  }

  id <- cluster$id
  function(theta) deli::aggregate_efuncs(psi(theta), id)
}

# Apply the clustered variance's multiplier to a solved M-estimator, so the
# standard errors and every block of the sandwich read the same scaling. An
# unclustered fit, and a clustered one whose multiplier is 1, are returned as
# they were solved.
ipw_cluster_scale_fit <- function(fit, cluster, n) {
  if (is.null(cluster)) {
    return(fit)
  }

  factor <- ipw_cluster_vcov_factor(cluster$n_clusters, n, length(fit@theta))
  if (identical(factor, 1)) {
    return(fit)
  }

  fit@variance <- fit@variance * factor
  fit@asymptotic_variance <- fit@asymptotic_variance * factor
  fit
}

# The clusters as the influence-function routes read them, carrying the
# multiplier those routes scale their covariance by. `p` is the number of
# parameters the route's variance describes.
ipw_cluster_influence <- function(cluster, n, p) {
  if (is.null(cluster)) {
    return(NULL)
  }

  cluster$factor <- ipw_cluster_vcov_factor(cluster$n_clusters, n, p)
  cluster
}

# The covariance of a set of influence functions summed within clusters, read
# the way the unclustered route reads them so that a cluster of one unit each
# reproduces it exactly. The robust diagnostic's meat is the plain sum of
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

# ---- the record -------------------------------------------------------------

# The number of clusters a clustered result was estimated over, kept on the
# result so that `glance()` can report it beside the number of observations.
# An unclustered result carries no such entry.
ipw_record_clusters <- function(result, cluster) {
  if (!is.null(cluster)) {
    result$n_clusters <- as.integer(cluster$n_clusters)
  }

  result
}
