#' Within-cluster propensity score model
#'
#' @description
#' `within_logit()` fits a propensity score model for a binary exposure that
#' compares each unit only with the other units of its cluster: a conditional
#' logistic regression with the clusters as strata. The propensity score of a
#' unit is its probability of being treated given the covariates of its cluster
#' and the number of treated units in it,
#' \deqn{\pi_{ij} = P(A_{ij} = 1 \mid x_j, T_j),}
#' where \eqn{x_j} holds the covariates of the units of cluster \eqn{j} and
#' \eqn{T_j} its number of treated units. Anything that is the same for every
#' unit of a cluster, measured or not, cancels from that probability, so
#' weights built from it remove confounding by the cluster entirely. A model
#' with a fixed intercept per cluster, or a random intercept, removes it only
#' as the clusters grow.
#'
#' A cluster in which every unit, or no unit, is treated has no such
#' probability: there is nothing in it to compare. Its units get a missing
#' propensity score, so the weight functions give them missing weights and
#' [ipw()] leaves them out. The estimate is then for the clusters that have
#' treated and untreated units.
#'
#' Weights come from the [weight functions][wt_ate()], and [ipw()] estimates
#' the effect with standard errors that account for the estimation of the
#' model, with the clusters as the independent units. See [ipw-methods] for
#' the details.
#'
#' @param formula A formula with the exposure on the left and the covariates
#'   on the right. The exposure is coded 0 and 1, `FALSE` and `TRUE`, or as a
#'   factor with two levels, of which the second is the treated one. The
#'   covariates are parametric terms only: a smooth term, such as `s(x)`, is
#'   refused, and can be written as a polynomial or a spline basis instead. An
#'   `offset()` term is added to the linear predictor. There is no intercept,
#'   since the clusters take its place, so removing it changes nothing.
#' @param cluster The cluster of each unit: a column of `data`, named bare or
#'   as a string, an expression of its columns, or a vector with one value per
#'   row of `data`.
#' @param data A data frame holding the variables of `formula` and `cluster`.
#' @param subset An optional expression selecting the rows of `data` to fit
#'   to, as in [stats::glm()].
#' @param na.action A function saying what to do with rows that hold a missing
#'   value, as in [stats::glm()]. Under [stats::na.exclude()], [fitted()] and
#'   the weights are padded to the rows of `data`.
#'
#' @details
#' The coefficients maximize the conditional likelihood of the exposure given
#' the number of treated units in each cluster. They are the same as those of
#' `survival::clogit()` with `method = "exact"`. The covariance of the
#' coefficients is the cluster-robust sandwich with the clusters as the
#' independent units and the CR1 correction.
#'
#' A covariate that has the same value for every unit of a cluster, such as the
#' size of a hospital, cancels from the model, and so does a combination of
#' covariates that does, so either is an error. The computation grows with the
#' sizes of the clusters and the number of treated or untreated units in each,
#' whichever is fewer, and a message says so when it is large.
#'
#' The model is solved with each covariate divided by its spread within the
#' clusters, so the fit is the same whatever units the covariates are
#' recorded in: a covariate multiplied by a constant gives its coefficient
#' divided by that constant and the same propensity scores.
#'
#' @section Errors and messages:
#' Each condition `within_logit()` raises carries a class:
#'
#' * `propensity_within_logit_cluster_error`: `cluster` is missing, or names
#'   no column of `data`.
#' * `propensity_within_logit_cluster_length_error`: `cluster` is a vector
#'   with a length other than the number of rows of `data`.
#' * `propensity_within_logit_smooth_error`: `formula` holds a smooth term.
#' * `propensity_within_logit_response_error`: the exposure is not binary.
#' * `propensity_within_logit_no_variation_error`: no cluster has treated and
#'   untreated units.
#' * `propensity_within_logit_too_few_clusters_error`: only one cluster has
#'   treated and untreated units, so the covariance of the coefficients cannot
#'   be estimated.
#' * `propensity_within_logit_constant_error`: a covariate, or a combination
#'   of covariates, is constant within every cluster.
#' * `propensity_within_logit_convergence_error`: the solver did not reach a
#'   maximum of the conditional likelihood, usually because a covariate
#'   separates the treated from the untreated units within the clusters.
#' * `propensity_within_logit_variance_error`: the covariance of the
#'   coefficients could not be computed at the maximum.
#' * `propensity_within_logit_large_cluster_message`: a message that the
#'   clusters are large enough to make the fit slow.
#'
#' The weight functions report the units with no propensity score with a
#' message of class `propensity_wt_within_dropped_message`. [ps_refit()]
#' refuses a `within_logit` fit with an error of class
#' `propensity_method_error`.
#'
#' @return An object of class `within_logit`, which holds the coefficients,
#'   their covariance, the propensity score of every unit (missing in a cluster
#'   with one exposure level), the cluster of every unit, the model frame, and
#'   the call. It has methods for [print()], [coef()], [vcov()], [fitted()],
#'   [model.frame()], [model.matrix()], [formula()], [nobs()], [tidy()], and
#'   [glance()]. `glance()` reports the number of units (`nobs`), the number of
#'   clusters (`n_clusters`), and the number of clusters with treated and
#'   untreated units (`n_clusters_used`). `tidy()` refers the coefficients to
#'   the t distribution with one fewer degree of freedom than the clusters with
#'   treated and untreated units, and with `conf.int = TRUE` it adds the
#'   bounds of an interval at `conf.level`, 0.95 by default, from the same
#'   distribution as `conf.low` and `conf.high`.
#'
#' @seealso [wt_ate()] and the other weight functions for weights from the
#'   fit, and [ipw-methods] for [ipw()] on it.
#'
#' @examples
#' set.seed(1)
#' n_hospitals <- 40
#' hospital <- rep(seq_len(n_hospitals), each = 15)
#' quality <- rnorm(n_hospitals)[hospital]
#' age <- rnorm(length(hospital))
#' trt <- rbinom(length(hospital), 1, plogis(0.5 * age + quality))
#' y <- 1 + 0.5 * trt + 0.3 * age + quality + rnorm(length(hospital))
#' dat <- data.frame(hospital, age, trt, y)
#'
#' ps_mod <- within_logit(trt ~ age, cluster = hospital, data = dat)
#' ps_mod
#'
#' dat$wts <- wt_ate(ps_mod)
#' outcome_mod <- lm(y ~ trt, data = dat, weights = wts)
#' ipw(ps_mod, outcome_mod)
#'
#' @export
within_logit <- function(formula, cluster, data, subset, na.action) {
  call <- match.call()
  if (missing(cluster)) {
    abort(
      c(
        "{.arg cluster} must be supplied.",
        i = "{.fun within_logit} compares each unit with the other units of \\
        its cluster, so it needs the cluster of every unit."
      ),
      error_class = "propensity_within_logit_cluster_error"
    )
  }
  cluster_expr <- within_logit_cluster(
    call$cluster,
    if (!missing(data)) data,
    parent.frame()
  )
  cluster_name <- deparse1(cluster_expr)

  formula <- stats::as.formula(formula)
  check_within_logit_smooth(formula)
  if (attr(stats::terms(formula), "intercept") == 0L) {
    formula <- stats::update(formula, . ~ . + 1)
  }

  frame_call <- call
  frame_call$formula <- formula
  frame_call$cluster <- cluster_expr
  keep <- match(
    c("formula", "data", "subset", "na.action", "cluster"),
    names(frame_call),
    0L
  )
  frame_call <- frame_call[c(1L, keep)]
  frame_call$drop.unused.levels <- TRUE
  frame_call[[1L]] <- quote(stats::model.frame)
  frame <- eval(frame_call, parent.frame())

  model_terms <- attr(frame, "terms")
  y <- within_logit_response(
    stats::model.response(frame),
    deparse1(formula[[2L]])
  )
  cluster_values <- frame[["(cluster)"]]

  design <- stats::model.matrix(model_terms, frame)
  assign <- attr(design, "assign")
  design_contrasts <- attr(design, "contrasts")
  intercept <- colnames(design) == "(Intercept)"
  X <- design[, !intercept, drop = FALSE]
  attr(X, "assign") <- assign[!intercept]
  attr(X, "contrasts") <- design_contrasts

  offset <- stats::model.offset(frame)
  has_offset <- !is.null(offset)
  offset <- if (has_offset) as.vector(offset) else rep(0, length(y))

  group <- match(cluster_values, unique(cluster_values))
  n_j <- tabulate(group)
  t_j <- as.vector(rowsum(y, group, reorder = TRUE))
  informative_cluster <- t_j > 0 & t_j < n_j
  informative <- informative_cluster[group]
  if (!any(informative)) {
    abort(
      "No cluster of {.code {cluster_name}} has treated and untreated units, \\
      so the within-cluster model has nothing to compare.",
      error_class = "propensity_within_logit_no_variation_error"
    )
  }

  columns <- check_within_logit_columns(
    X[informative, , drop = FALSE],
    group[informative],
    cluster_name
  )

  size <- list(
    operations = sum(
      n_j[informative_cluster] *
        pmin(t_j, n_j - t_j)[informative_cluster]
    ),
    largest_cluster = max(n_j[informative_cluster])
  )
  inform_within_large(size)

  fit <- within_logit_solve(
    columns,
    y[informative],
    group[informative],
    if (has_offset) offset[informative],
    cluster_name,
    n_clusters_used = sum(informative_cluster)
  )

  fitted_values <- rep(NA_real_, length(y))
  fitted_values[informative] <- within_logit_probabilities(
    columns$centered,
    fit$coefficients,
    y[informative],
    group[informative],
    offset[informative]
  )
  names(fitted_values) <- rownames(frame)

  structure(
    list(
      coefficients = fit$coefficients,
      vcov = fit$vcov,
      fitted.values = fitted_values,
      y = y,
      x = X,
      offset = if (has_offset) offset,
      cluster = cluster_values,
      cluster_name = cluster_name,
      cluster_expr = cluster_expr,
      informative = informative,
      n_clusters = length(n_j),
      n_clusters_used = sum(informative_cluster),
      operations = size$operations,
      largest_cluster = size$largest_cluster,
      family = stats::binomial(),
      model = frame,
      terms = model_terms,
      formula = formula,
      contrasts = design_contrasts,
      xlevels = stats::.getXlevels(model_terms, frame),
      na.action = attr(frame, "na.action"),
      call = call
    ),
    class = "within_logit"
  )
}

# The `cluster` argument as the expression `model.frame()` reads. A single
# string, written out or held in a variable, names a column of `data`, as it
# does for `.cluster` in `ipw()`. A vector whose length is not the number of
# rows of `data` is refused here, where the argument can be named, rather than
# by `model.frame()`. Anything that cannot be evaluated is left for
# `model.frame()` to report.
within_logit_cluster <- function(expr, data, env, call = rlang::caller_env()) {
  name <- NULL
  if (is.character(expr) && length(expr) == 1L) {
    name <- expr
  } else if (
    is.data.frame(data) &&
      is.symbol(expr) &&
      !as.character(expr) %in% names(data)
  ) {
    value <- tryCatch(eval(expr, env), error = function(e) NULL)
    if (is.character(value) && length(value) == 1L) {
      name <- value
    }
  }

  if (!is.null(name)) {
    if (is.data.frame(data) && !name %in% names(data)) {
      abort(
        c(
          "{.arg cluster} must name a column of {.arg data} or supply the \\
          cluster of each unit.",
          x = "There is no column {.val {name}} in {.arg data}."
        ),
        error_class = "propensity_within_logit_cluster_error",
        call = call
      )
    }
    return(as.name(name))
  }

  if (!is.data.frame(data)) {
    return(expr)
  }
  values <- tryCatch(eval(expr, data, env), error = function(e) NULL)
  if (!is.null(values) && length(values) != nrow(data)) {
    n_values <- length(values)
    n_rows <- nrow(data)
    abort(
      c(
        "{.arg cluster} must have one value per row of {.arg data}.",
        x = "{.arg cluster} has length {n_values}.",
        i = "{.arg data} has {n_rows} row{?s}."
      ),
      error_class = "propensity_within_logit_cluster_length_error",
      call = call
    )
  }
  expr
}

# The number of steps of the conditional probabilities, summed over the
# clusters, above which fitting the model is announced as slow. Each cluster
# costs its size times the number of treated or untreated units in it,
# whichever is fewer.
within_logit_large_operations <- function() {
  1e8
}

within_logit_smooth_constructors <- c("s", "te", "ti", "t2")

check_within_logit_smooth <- function(formula, call = rlang::caller_env()) {
  rhs <- formula[[length(formula)]]
  smooths <- within_logit_find_smooths(rhs)
  if (length(smooths) == 0L) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun within_logit} takes parametric terms only.",
      x = "{.arg formula} has the smooth {cli::qty(smooths)}term{?s} \\
      {.code {smooths}}.",
      i = "Write {cli::qty(smooths)}{?it/them} as parametric terms, such as a \\
      polynomial or a spline basis from {.fun splines::ns}."
    ),
    error_class = "propensity_within_logit_smooth_error",
    call = call
  )
}

# The calls to a smooth constructor in `expr`, deparsed.
within_logit_find_smooths <- function(expr) {
  if (!is.call(expr)) {
    return(character(0))
  }
  if (ipw_re_is_smooth_call(expr, within_logit_smooth_constructors)) {
    return(deparse1(expr))
  }
  unlist(lapply(as.list(expr)[-1L], within_logit_find_smooths))
}

# The exposure coded 0 and 1, read as `glm()` reads a binomial response: a
# logical is `TRUE` for the treated, and a factor of two levels has the
# treated as its second level.
within_logit_response <- function(y, name, call = rlang::caller_env()) {
  if (is.logical(y)) {
    return(as.double(y))
  }
  if (is.factor(y) && nlevels(y) == 2L) {
    return(as.double(y != levels(y)[[1L]]))
  }
  if (is.numeric(y) && is.null(dim(y)) && all(y %in% c(0, 1))) {
    return(as.double(y))
  }

  abort(
    c(
      "The exposure of {.fun within_logit} must be binary.",
      x = "{.var {name}} is {.obj_type_friendly {y}} that is not coded 0 and \\
      1.",
      i = "Code it 0 and 1, as a logical, or as a factor with two levels."
    ),
    error_class = "propensity_within_logit_response_error",
    call = call
  )
}

# Refuses a column of the design that has no variation left once each
# cluster's mean is taken out, read over the clusters with both exposure
# levels: a column constant within every cluster, and one that is a
# combination of others within every cluster. Neither has a coefficient in
# the conditional likelihood. Returns the centered columns, for the solve and
# fitted probabilities, with each column's within-cluster spread, which the
# solve uses to scale them. Cluster means cancel in the likelihood, but large
# means cost precision in the second derivatives.
check_within_logit_columns <- function(
  X,
  group,
  cluster_name,
  call = rlang::caller_env()
) {
  if (ncol(X) == 0L) {
    return(list(centered = X, scale = numeric(0)))
  }

  group <- match(group, unique(group))
  centered <- within_cluster_centered(X, group)
  size <- sqrt(colSums(centered^2))
  constant <- within_cluster_constant(X, group)

  collinear <- rep(FALSE, ncol(X))
  if (!all(constant)) {
    kept <- which(!constant)
    scaled <- sweep(centered[, kept, drop = FALSE], 2L, size[kept], "/")
    decomposition <- qr(scaled, tol = 1e-9)
    rank <- decomposition$rank
    if (rank < length(kept)) {
      dropped <- decomposition$pivot[seq.int(rank + 1L, length(kept))]
      collinear[kept[dropped]] <- TRUE
    }
  }

  if (!any(constant) && !any(collinear)) {
    # Compute the scale here so the solver always uses the same centered
    # columns for the scale and the score.
    return(list(centered = centered, scale = sqrt(colMeans(centered^2))))
  }

  names_of <- colnames(X)
  terms <- names_of[constant | collinear]
  constant_terms <- names_of[constant]
  collinear_terms <- names_of[collinear]
  abort(
    c(
      "{.fun within_logit} cannot estimate a coefficient for {.var {terms}}.",
      x = if (length(constant_terms) > 0L) {
        "{.var {constant_terms}} {cli::qty(constant_terms)}{?has/have} the \\
        same value for every unit of a cluster, in every cluster of \\
        {.code {cluster_name}}."
      },
      x = if (length(collinear_terms) > 0L) {
        "{.var {collinear_terms}} {cli::qty(collinear_terms)}{?is/are} a \\
        combination of the other covariates within every cluster of \\
        {.code {cluster_name}}."
      },
      i = "Units are compared only with others of the same cluster, so \\
      anything that differs only between clusters is already held fixed. \\
      Remove {cli::qty(terms)}{?it/them} from the formula."
    ),
    error_class = "propensity_within_logit_constant_error",
    call = call
  )
}

# The columns of `X` with each cluster's mean taken out.
within_cluster_centered <- function(X, group) {
  group <- match(group, unique(group))
  X -
    rowsum(X, group, reorder = TRUE)[group, , drop = FALSE] /
      tabulate(group)[group]
}

# Whether each column of `X` has the same value for every unit of a cluster,
# in every cluster of `group`, to within rounding of the column's size.
within_cluster_constant <- function(X, group) {
  centered <- within_cluster_centered(X, group)
  sqrt(colSums(centered^2)) <= 1e-9 * pmax(sqrt(colSums(X^2)), 1)
}

# The coefficients of the conditional likelihood and their cluster-robust
# covariance, solved by `deli` with the estimating functions summed by
# cluster. The units given are those of the clusters with both exposure
# levels, and `n_clusters_used` is the number of those clusters.
#
# The solve and the polish run on the centered columns divided by their spread
# within the clusters, so the solver's tolerance and the steps of the
# polish's numerical derivatives are measured on columns of one size, whatever
# units the covariates were recorded in. The coefficients are divided by the same
# spreads, and their covariance by the outer product of them, to return to the
# units of `X`.
within_logit_solve <- function(
  columns,
  y,
  group,
  offset,
  cluster_name,
  n_clusters_used,
  call = rlang::caller_env()
) {
  X <- columns$centered
  p <- ncol(X)
  if (p == 0L) {
    empty <- matrix(0, 0L, 0L, dimnames = list(character(0), character(0)))
    return(list(
      coefficients = stats::setNames(numeric(0), character(0)),
      vcov = empty
    ))
  }

  scale <- columns$scale
  X_scaled <- sweep(X, 2L, scale, "/")
  psi <- function(theta) {
    deli::aggregate_efuncs(
      deli::ee_clogit(
        theta,
        X = X_scaled,
        y = y,
        strata = group,
        offset = offset
      ),
      group = group
    )
  }
  estimate <- function(init, ...) {
    within_logit_estimate(
      deli::MEstimator(stacked_equations = psi, init = init),
      n_clusters_used = n_clusters_used,
      cluster_name = cluster_name,
      call = call,
      ...
    )
  }
  solved <- estimate(rep(0, p))

  theta <- solved$fit@theta
  if (!solved$unsolved && all(is.finite(theta))) {
    theta <- within_logit_polish(
      theta,
      function(th) {
        rowSums(deli::ee_clogit(
          th,
          X = X_scaled,
          y = y,
          strata = group,
          offset = offset
        ))
      }
    )
  }
  if (solved$unsolved || !all(is.finite(theta))) {
    abort(
      c(
        "{.fun within_logit} could not fit the within-cluster model.",
        x = "The conditional likelihood has no maximum that the solver could \\
        reach.",
        i = "A covariate that separates the treated from the untreated units \\
        within the clusters of {.code {cluster_name}} is the usual cause."
      ),
      error_class = "propensity_within_logit_convergence_error",
      call = call
    )
  }

  # The covariance at the polished coefficients: the estimator starts there
  # and its solver returns the start as it is. The derivative of the score is
  # taken exactly, by forward-mode differentiation through the conditional
  # probabilities, rather than by differences.
  at_root <- estimate(
    theta,
    solver = function(stacked_equations, init) init,
    deriv_method = "exact"
  )
  if (at_root$no_variance) {
    abort(
      c(
        "{.fun within_logit} could not compute the covariance of the \\
        coefficients.",
        x = "The derivative of the conditional likelihood's score is not \\
        finite at the maximum.",
        i = "A covariate that nearly separates the treated from the \\
        untreated units within the clusters of {.code {cluster_name}} is the \\
        usual cause."
      ),
      error_class = "propensity_within_logit_variance_error",
      call = call
    )
  }

  coef_names <- colnames(X)
  vcov <- matrix(
    as.vector(stats::vcov(at_root$fit)) / as.vector(outer(scale, scale)),
    p,
    p,
    dimnames = list(coef_names, coef_names)
  )
  list(
    coefficients = stats::setNames(as.vector(theta) / scale, coef_names),
    vcov = vcov
  )
}

# `ipw_solve()` on the estimator of a within-cluster model, with the CR1
# correction's refusal of a single cluster reported in terms of the clusters
# with both exposure levels. The correction also refuses a fit with no more
# units than coefficients, which cannot reach here: within the clusters, the
# columns that pass `check_within_logit_columns()` span at most the number of
# units less the number of clusters.
within_logit_estimate <- function(
  estimator,
  n_clusters_used,
  cluster_name,
  call,
  ...
) {
  tryCatch(
    ipw_solve(estimator, ...),
    deli_finite_correction_undefined = function(cnd) {
      abort(
        c(
          "{.fun within_logit} needs at least two clusters with treated and \\
          untreated units.",
          x = "Only {n_clusters_used} cluster of {.code {cluster_name}} has \\
          treated and untreated units.",
          i = "The covariance of the coefficients is estimated from the \\
          variation between those clusters."
        ),
        error_class = "propensity_within_logit_too_few_clusters_error",
        call = call
      )
    }
  )
}

# The root `theta` of the summed score `score`, refined by Newton steps with
# derivatives from central differences. The solver stops once its steps are
# small rather than once the score is, which leaves the coefficients about
# 1e-9 from the root; a step or two from there reaches it to the precision of
# the score. A step is taken only when it lowers the largest score, so a step
# to a score that is not finite keeps the coefficients where they were.
within_logit_polish <- function(theta, score, max_steps = 5L) {
  p <- length(theta)
  for (i in seq_len(max_steps)) {
    value <- score(theta)
    h <- 1e-5 * pmax(abs(theta), 1)
    jacobian <- vapply(
      seq_len(p),
      function(k) {
        up <- theta
        down <- theta
        up[[k]] <- up[[k]] + h[[k]]
        down[[k]] <- down[[k]] - h[[k]]
        (score(up) - score(down)) / (2 * h[[k]])
      },
      numeric(p)
    )
    step <- tryCatch(
      solve(matrix(jacobian, p, p), value),
      error = function(e) NULL
    )
    if (is.null(step) || !all(is.finite(step))) {
      return(theta)
    }
    candidate <- theta - step
    if (!isTRUE(max(abs(score(candidate))) < max(abs(value)))) {
      return(theta)
    }
    theta <- candidate
    if (max(abs(step) / pmax(abs(theta), 1)) < 1e-13) {
      break
    }
  }
  theta
}

# The probability that each unit is treated given its cluster's covariates
# and number of treated units. `deli::ee_clogit()` returns `y - pi` times the
# design, so with a design of ones and the linear predictor as the offset its
# row is `y - pi`.
within_logit_probabilities <- function(X, coefficients, y, group, offset) {
  eta <- offset
  if (length(coefficients) > 0L) {
    eta <- eta + as.vector(X %*% coefficients)
  }
  ones <- matrix(1, length(y), 1L)
  y - deli::ee_clogit(0, X = ones, y = y, strata = group, offset = eta)[1L, ]
}

#' @export
print.within_logit <- function(x, ...) {
  n_units <- length(x$y)
  n_used <- sum(x$informative)
  coefs <- stats::coef(x)
  coef_text <- if (length(coefs) == 0L) {
    "none"
  } else {
    paste(
      names(coefs),
      formatC(coefs, digits = 3, format = "fg"),
      collapse = ", "
    )
  }

  cat("Within-cluster propensity score model (conditional logistic)\n")
  cat(deparse1(x$formula), ", within ", x$cluster_name, "\n", sep = "")
  cat(
    x$n_clusters,
    " clusters, ",
    x$n_clusters_used,
    " with treated and untreated units (",
    n_used,
    " of ",
    n_units,
    " units)\n",
    sep = ""
  )
  cat("Coefficients: ", coef_text, "\n", sep = "")
  invisible(x)
}

#' @exportS3Method stats::vcov
vcov.within_logit <- function(object, ...) {
  object$vcov
}

#' @exportS3Method stats::fitted
fitted.within_logit <- function(object, ...) {
  stats::napredict(object$na.action, object$fitted.values)
}

#' @exportS3Method stats::model.frame
model.frame.within_logit <- function(formula, ...) {
  formula$model
}

#' @exportS3Method stats::model.matrix
model.matrix.within_logit <- function(object, ...) {
  object$x
}

#' @exportS3Method stats::formula
formula.within_logit <- function(x, ...) {
  x$formula
}

#' @exportS3Method stats::nobs
nobs.within_logit <- function(object, ...) {
  length(object$y)
}

#' @exportS3Method generics::tidy within_logit
tidy.within_logit <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  rlang::check_dots_empty()
  check_within_logit_tidy_args(conf.int, conf.level)
  estimate <- stats::coef(x)
  std_error <- sqrt(diag(stats::vcov(x)))
  statistic <- estimate / std_error
  df <- x$n_clusters_used - 1
  out <- tibble::tibble(
    term = names(estimate),
    estimate = unname(estimate),
    std.error = unname(std_error),
    statistic = unname(statistic),
    p.value = unname(2 * stats::pt(abs(statistic), df, lower.tail = FALSE))
  )
  if (conf.int) {
    critical <- stats::qt(1 - (1 - conf.level) / 2, df)
    out$conf.low <- out$estimate - critical * out$std.error
    out$conf.high <- out$estimate + critical * out$std.error
  }
  out
}

check_within_logit_tidy_args <- function(
  conf.int,
  conf.level,
  call = rlang::caller_env()
) {
  if (!rlang::is_bool(conf.int)) {
    abort(
      c(
        "{.arg conf.int} must be {.code TRUE} or {.code FALSE}.",
        x = "It is {.obj_type_friendly {conf.int}}."
      ),
      error_class = "propensity_type_error",
      call = call
    )
  }
  level_ok <- is.numeric(conf.level) &&
    length(conf.level) == 1L &&
    !is.na(conf.level) &&
    conf.level > 0 &&
    conf.level < 1
  if (!level_ok) {
    abort(
      c(
        "{.arg conf.level} must be a single number greater than 0 and less \\
        than 1.",
        x = if (is.numeric(conf.level) && length(conf.level) == 1L) {
          "It is {conf.level}."
        } else {
          "It is {.obj_type_friendly {conf.level}}."
        }
      ),
      error_class = "propensity_range_error",
      call = call
    )
  }
  invisible(TRUE)
}

#' @exportS3Method generics::glance within_logit
glance.within_logit <- function(x, ...) {
  rlang::check_dots_empty()
  tibble::tibble(
    nobs = stats::nobs(x),
    n_clusters = x$n_clusters,
    n_clusters_used = x$n_clusters_used
  )
}
