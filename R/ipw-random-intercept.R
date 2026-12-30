# The reading of a propensity score model with a random effect.
#
# An `mgcv::gam()` with a random-effect smooth, such as `s(g, bs = "re")`, a
# random slope `s(g, x, bs = "re")`, or a factor-smooth `s(x, g, bs = "fs")`,
# predicts an effect for each group of a factor. The units of a group share
# that effect and are dependent under the model, so the stacked system has to
# treat the group, rather than the unit, as what is independent.
#
# Each smooth is classed by its structure rather than by its name. A smooth is
# a term of the groups when every column of its design is non-zero in the rows
# of one group only and its penalty links no columns of two groups. It is
# shared when its columns reach several groups. A smooth whose columns each
# belong to one group but whose penalty ties groups together, such as a Markov
# random field, makes the groups dependent and is refused, as are random
# effects on two factors of which neither is nested in the other.
#
# The groups are those of the coarsest factor of the random-effect,
# factor-smooth, and Markov random field smooths, and every other such factor
# has to be nested in it.

# Entries of a penalty at or below this fraction of its largest entry are read
# as zero when deciding whether the penalty links two groups.
ipw_re_penalty_tolerance <- 1e-12

# The bootstrap remedy at the end of every refusal of a model with a random
# effect. Its units are dependent within a group, so the resampling has to be
# of whole clusters.
ipw_re_resample_hint <- function() {
  "propensity has no resampling method; bootstrap the whole fit yourself:
   resample whole clusters, refit the propensity score model, rebuild the
   weights with {.fn wt_ate}, and refit the outcome model on each resample."
}

# The classes every refusal of a model with a random effect carries beside its
# own, so that handlers written for the earlier refusals of these models keep
# working.
ipw_re_error_class <- function(class) {
  c(
    class,
    "propensity_ipw_se_method_unavailable_error",
    "propensity_method_error"
  )
}

# The names of the variables whose levels a smooth gives an effect to: the
# factor of a factor-smooth, and the factors among the variables of a
# random-effect or Markov random field smooth. `NULL` for any other smooth.
ipw_re_smooth_factors <- function(smooth, frame) {
  if (inherits(smooth, "fs.interaction")) {
    return(smooth$fterm)
  }
  if (!inherits(smooth, c("random.effect", "mrf.smooth"))) {
    return(NULL)
  }

  vars <- smooth$term
  is_factor <- vapply(
    vars,
    function(v) is.factor(frame[[v]]) || is.character(frame[[v]]),
    logical(1)
  )
  vars <- vars[is_factor]
  if (length(vars) == 0) NULL else vars
}

# The groups of one or more factors as integer codes, one per row of `frame`.
ipw_re_group_codes <- function(frame, vars) {
  values <- if (length(vars) == 1) {
    as.character(frame[[vars]])
  } else {
    do.call(paste, c(lapply(frame[vars], as.character), sep = "\r"))
  }
  match(values, unique(values))
}

# Whether every group of `fine` lies inside one group of `coarse`.
ipw_re_nested <- function(fine, coarse) {
  pairs <- unique(data.frame(fine = fine, coarse = coarse))
  !anyDuplicated(pairs$fine)
}

# The random-effect structure of `ps_mod`, or `NULL` for a fit that is not an
# additive model or has no smooth whose factor defines groups. A structure the
# stacked system cannot treat as independent clusters is refused here, for
# every standard error method: the units of a group are dependent whatever the
# standard errors are computed from.
#
# What comes back is the grouping factor, `group_vars` and `group_name`, with
# `group` the integer code of each row the fit was made to; `terms`, one entry
# for each smooth that is a term of the groups; and `shared`, one entry for
# each smooth whose columns reach several groups.
ipw_cluster_terms <- function(
  ps_mod,
  label = "wt_mod",
  role = "propensity score model",
  call = rlang::caller_env()
) {
  if (!inherits(ps_mod, "gam") || length(ps_mod$smooth) == 0) {
    return(NULL)
  }

  frame <- ps_mod$model
  smooth_factors <- lapply(ps_mod$smooth, ipw_re_smooth_factors, frame = frame)
  factor_sets <- unique(Filter(Negate(is.null), smooth_factors))
  if (length(factor_sets) == 0) {
    return(NULL)
  }

  codes <- lapply(factor_sets, ipw_re_group_codes, frame = frame)
  set_names <- vapply(factor_sets, paste, character(1), collapse = ":")

  # The coarsest factor is the one with the fewest groups, and it is the only
  # one every other factor can be nested in.
  n_groups <- vapply(codes, function(code) length(unique(code)), integer(1))
  coarsest <- which.min(n_groups)
  for (i in seq_along(codes)) {
    if (i != coarsest && !ipw_re_nested(codes[[i]], codes[[coarsest]])) {
      pair <- set_names[sort(c(i, coarsest))]
      abort_ipw_re_crossed(pair[[1]], pair[[2]], label, role, call)
    }
  }

  group <- codes[[coarsest]]
  group_vars <- factor_sets[[coarsest]]
  group_name <- set_names[[coarsest]]

  terms <- list()
  shared <- list()
  for (i in seq_along(ps_mod$smooth)) {
    smooth <- ps_mod$smooth[[i]]
    # A term written on an expression, such as `s(factor(id), bs = "re")`,
    # names a column of the model frame that its basis cannot be evaluated
    # from, so its columns cannot be read.
    reading <- tryCatch(
      ipw_re_smooth_reading(smooth, frame, group),
      error = function(e) NULL
    )
    if (is.null(reading)) {
      abort_ipw_re_term(smooth$label, label, role, call)
    }

    # A smooth that gives an effect to each group but whose columns reach
    # several groups has its effects tied together by a constraint, as the
    # sum-to-zero constraint of a Markov random field ties them.
    groups_smooth <- !is.null(smooth_factors[[i]])
    if (reading$linked || (groups_smooth && !reading$local)) {
      abort_ipw_re_linked(smooth$label, label, role, call)
    }

    entry <- list(
      label = smooth$label,
      index = i,
      first = smooth$first.para,
      last = smooth$last.para,
      fixed = isTRUE(smooth$fixed),
      sp = smooth$sp,
      factors = smooth_factors[[i]]
    )

    if (reading$local) {
      entry$kind <- ipw_re_term_kind(smooth, smooth_factors[[i]], group_vars)
      terms[[length(terms) + 1L]] <- entry
    } else {
      shared[[length(shared) + 1L]] <- entry
    }
  }

  list(
    group = group,
    group_vars = group_vars,
    group_name = group_name,
    n_groups = n_groups[[coarsest]],
    terms = terms,
    shared = shared
  )
}

# Whether a smooth is a term of the groups, and whether its penalty links two
# of them. Its design columns are evaluated over the rows the fit was made to.
ipw_re_smooth_reading <- function(smooth, frame, group) {
  X <- as.matrix(mgcv::PredictMat(smooth, frame))
  nonzero <- X != 0

  column_group <- rep(NA_integer_, ncol(X))
  for (j in seq_len(ncol(X))) {
    groups <- unique(group[nonzero[, j]])
    if (length(groups) > 1) {
      return(list(local = FALSE, linked = FALSE))
    }
    if (length(groups) == 1) {
      column_group[[j]] <- groups
    }
  }

  linked <- FALSE
  for (S in smooth$S) {
    S <- as.matrix(S)
    scale <- max(abs(S))
    if (scale == 0) {
      next
    }
    links <- which(abs(S) > ipw_re_penalty_tolerance * scale, arr.ind = TRUE)
    a <- column_group[links[, 1]]
    b <- column_group[links[, 2]]
    if (any(!is.na(a) & !is.na(b) & a != b)) {
      linked <- TRUE
      break
    }
  }

  list(local = TRUE, linked = linked)
}

# What a term of the groups is: a random intercept on the grouping factor or
# nested in it, a random slope, a factor-smooth, or another smooth whose
# columns each belong to one group, such as a smooth by the grouping factor.
ipw_re_term_kind <- function(smooth, factors, group_vars) {
  if (inherits(smooth, "fs.interaction")) {
    return("fs")
  }
  if (!inherits(smooth, "random.effect")) {
    return("smooth")
  }

  has_slope <- length(setdiff(smooth$term, factors)) > 0 ||
    !identical(smooth$by, "NA")
  if (has_slope) {
    return("slope")
  }

  if (identical(sort(factors), sort(group_vars))) "intercept" else "nested"
}

# The reading of a propensity score model with a random effect for the stacked
# system, or `NULL` for a model with none. `route` is the exposure the model is
# for. A family, link, class, or criterion the stacked system has no equations
# for with a random effect is refused here.
#
# What comes back is the structure `ipw_cluster_terms()` reads, with the
# family, the link, and the criterion the fit was made with.
ipw_random_intercept <- function(
  ps_mod,
  route = c("binary", "continuous"),
  terms = ipw_cluster_terms(ps_mod, label = label, role = role, call = call),
  label = "wt_mod",
  role = "propensity score model",
  call = rlang::caller_env()
) {
  route <- rlang::arg_match(route)
  if (is.null(terms)) {
    return(NULL)
  }

  binary <- identical(route, "binary")
  family <- ps_mod$family$family
  link <- ps_mod$family$link
  supported_family <- if (binary) "binomial" else "gaussian"
  supported_link <- if (binary) "logit" else "identity"

  if (!identical(family, supported_family)) {
    abort_ipw_re_family(family, supported_family, label, call)
  }
  if (binary && !all(ps_mod$y %in% c(0, 1))) {
    abort_ipw_re_response(label, call)
  }
  if (!identical(link, supported_link)) {
    abort_ipw_re_link(link, family, supported_link, label, role, call)
  }
  if (binary && inherits(ps_mod, "bam")) {
    abort_ipw_re_class(label, role, call)
  }

  if (binary) {
    for (term in terms$terms) {
      if (term$fixed && term$kind %in% c("intercept", "nested", "slope")) {
        abort_ipw_re_fixed(
          term$label,
          exposure = fmla_extract_left_chr(ps_mod),
          group = paste(term$factors, collapse = ":"),
          label = label,
          role = role,
          call = call
        )
      }
    }
  }

  criterion <- ipw_re_criterion(ps_mod, terms, label, call)

  c(
    terms,
    list(
      family = family,
      link = link,
      criterion = criterion
    )
  )
}

# The criterion the variances of the random effects were chosen by, or `NA`
# for a fit that chose none of them because every one was supplied. A
# criterion the stacked system has no rows for is refused.
ipw_re_criterion <- function(ps_mod, terms, label, call) {
  estimated <- vapply(
    terms$terms,
    function(term) !term$fixed && any(term$sp < 0),
    logical(1)
  )
  if (!any(estimated)) {
    return(NA_character_)
  }

  method <- ps_mod$method
  default <- method %in% c("GCV", "UBRE", "GCV.Cp")
  # mgcv records the criterion without the suffix the call is written with.
  shown <- if (default) {
    "GCV.Cp"
  } else if (identical(method, "GACV")) {
    "GACV.Cp"
  } else {
    method
  }

  if (!(method %in% c("REML", "ML", "fREML") || default)) {
    abort_ipw_re_method(
      shown,
      other = NULL,
      has_intercept = FALSE,
      bam = inherits(ps_mod, "bam"),
      label = label,
      call = call
    )
  }

  if (default) {
    other <- ipw_re_beyond_intercept(terms)
    if (!is.null(other)) {
      abort_ipw_re_method(
        shown,
        other,
        has_intercept = any(vapply(
          terms$terms,
          function(term) identical(term$kind, "intercept"),
          logical(1)
        )),
        bam = inherits(ps_mod, "bam"),
        label = label,
        call = call
      )
    }
  }

  gamma <- ipw_re_gamma(ps_mod)
  if (!is.null(gamma) && !isTRUE(all.equal(gamma$value, 1))) {
    abort_ipw_re_gamma(
      gamma$shown,
      resolved = !is.null(gamma$value),
      label,
      call
    )
  }

  method
}

# What a model has beside a single random intercept, as the refusal of a
# default fit names it, or `NULL` for a model with a random intercept alone.
ipw_re_beyond_intercept <- function(terms) {
  kinds <- vapply(terms$terms, function(term) term$kind, character(1))
  penalized_shared <- any(vapply(
    terms$shared,
    function(term) !term$fixed,
    logical(1)
  ))

  if (penalized_shared || "smooth" %in% kinds) {
    return("other smooth terms")
  }
  if ("slope" %in% kinds) {
    return("a random slope")
  }
  if ("nested" %in% kinds || sum(kinds == "intercept") > 1) {
    return("nested random intercepts")
  }
  if ("fs" %in% kinds) {
    return("a factor-smooth term")
  }

  NULL
}

# The `gamma` the criterion was scaled by, or `NULL` when the fit used the
# default. `mgcv::bam()` keeps it on the fit and `mgcv::gam()` only in its
# call. What comes back is the `value`, and the argument as written in the
# call, `shown`. An argument that does not evaluate to a number, such as the name of
# an argument of the function the fit was made in, has a `NULL` value: the
# fit's record does not show whether it was the default.
ipw_re_gamma <- function(ps_mod) {
  if (is.numeric(ps_mod$gamma)) {
    return(list(value = ps_mod$gamma, shown = format(ps_mod$gamma)))
  }

  expr <- ps_mod$call$gamma
  if (is.null(expr)) {
    return(NULL)
  }

  env <- environment(stats::formula(ps_mod))
  if (is.null(env)) {
    env <- globalenv()
  }
  value <- tryCatch(eval(expr, env), error = function(e) NULL)
  ok <- is.numeric(value) && length(value) == 1 && !is.na(value)

  list(value = if (ok) value, shown = deparse1(expr))
}

# ---- the cluster and the rows -------------------------------------------------

# The cluster record a model with a random effect is analyzed with. A
# `.cluster` that puts the units of one group in two clusters is refused: the
# model makes the units of a group dependent, so no partition that separates
# them gives independent pieces. A partition as fine as the groups, or coarser
# than them, is returned unchanged. Without a `.cluster` the groups themselves
# are the clusters, and a message says so.
#
# `group` is the group of each analyzed row where the caller has read it,
# from the columns of the random intercept in the design. Otherwise the groups
# are read from `data` when it holds the grouping factor, and from the frame
# the fit was made to when the analysis has as many rows as the fit has. `n`
# is the number of analyzed rows, which is read off the clusters when they are
# given. Groups that can be aligned to none of these are left to the route.
ipw_re_cluster <- function(
  cluster,
  re,
  data = NULL,
  group = NULL,
  n = NULL,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  if (is.null(re)) {
    return(cluster)
  }

  if (!is.null(cluster)) {
    n <- length(cluster$id)
  }
  if (is.null(group)) {
    group <- if (!is.null(data) && all(re$group_vars %in% names(data))) {
      ipw_re_group_codes(data, re$group_vars)
    } else if (!is.null(n) && length(re$group) == n) {
      re$group
    }
  }
  if (is.null(n) || length(group) != n) {
    return(cluster)
  }

  if (is.null(cluster)) {
    return(ipw_re_inferred_cluster(group, re$group_name, label))
  }

  clusters_per_group <- tapply(
    cluster$id,
    group,
    function(id) length(unique(id))
  )
  n_split <- sum(clusters_per_group > 1)
  if (n_split == 0) {
    return(cluster)
  }

  group_name <- re$group_name
  abort(
    c(
      "{.arg .cluster} must keep each group of {.code {group_name}} in one \\
      cluster.",
      x = "{n_split} group{?s} of {.code {group_name}} {cli::qty(n_split)}\\
      {?has/have} units in more than one cluster.",
      i = "Units in the same group are dependent under {.arg {label}}. Omit \\
      {.arg .cluster} to cluster on {.code {group_name}}, or name clusters \\
      that contain whole groups."
    ),
    error_class = c(
      "propensity_ipw_re_cluster_error",
      "propensity_ipw_cluster_arg_error"
    ),
    call = call
  )
}

# The cluster record of the groups of a random effect, for an analysis that
# names no `.cluster`. It has the shape `ipw_resolve_cluster()` gives. With a
# single group there is no variation between clusters to estimate a variance
# from. The penalized routes, whose rows are per unit, are then analyzed
# without clusters. The random-intercept route refuses such a fit before it
# is analyzed (`ipw_re_gaussian_block()`), because its rows are per group.
ipw_re_inferred_cluster <- function(group, group_name, label) {
  id <- match(group, unique(group))
  n_groups <- length(unique(id))
  if (n_groups < 2L) {
    return(NULL)
  }

  if (!be_quiet()) {
    inform(
      c(
        "Clustering on {.code {group_name}}, the grouping factor of the \\
        random intercept in {.arg {label}}.",
        i = "{.fun ipw} computed the standard errors with the {n_groups} \\
        groups of {.code {group_name}} as independent clusters. Pass \\
        {.arg .cluster} to cluster on a coarser grouping."
      ),
      message_class = "propensity_ipw_re_cluster_message"
    )
  }

  list(
    id = id,
    n_clusters = n_groups,
    correction = ipw_cluster_correction()
  )
}

# Refuse an analysis of fewer rows than a model with a random effect was fit
# to. The predicted effect of a group depends on all of its units, so the fit's
# parameters solve equations over rows that are not all analyzed, and the stack
# over the analyzed rows does not have the fit as its root.
#
# The rows analyzed are the outcome model's. A `.data` with a different number
# of rows from the models is an error in `.data`, which the route refuses on
# its own terms.
check_ipw_re_rows <- function(
  ps_mod,
  outcome_mod,
  re,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  if (is.null(re)) {
    return(invisible(TRUE))
  }

  n_fit <- length(ps_mod$y)
  n_used <- tryCatch(
    nrow(stats::model.frame(outcome_mod)),
    error = function(e) NULL
  )
  if (is.null(n_used) || n_used >= n_fit) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} needs every row {.arg {label}} was fit to when the model has \\
      a random effect.",
      x = "{.arg {label}} was fit to {n_fit} rows, and {n_used} of them are \\
      analyzed.",
      i = "The predicted effect of a cluster depends on all of its units. Fit \\
      {.arg {label}} to the rows you analyze.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class(c(
      "propensity_ipw_re_rows_error",
      "propensity_ipw_rows_mismatch_error"
    )),
    call = call
  )
}

# ---- the gaussian random intercept --------------------------------------------

# How far the fitted values may move, in residual standard deviations, between
# the fit and the optimum of its criterion for the fit to be stacked.
ipw_re_move_tolerance <- 0.01

# The most Newton steps taken from the fit toward the optimum of its criterion.
ipw_re_judge_steps <- 25L

# Whether a reading is the one the random-intercept stacks are written for: a
# single random intercept on the grouping factor, estimated rather than fixed,
# with nothing shared beside it, and a variance chosen by ML or REML or
# supplied through `sp`. `fREML`, the criterion of `mgcv::bam()`, is REML for
# a gaussian model, and a binomial `bam()` is refused before this is asked.
ipw_re_scalar <- function(re) {
  if (is.null(re) || length(re$terms) != 1L || length(re$shared) > 0L) {
    return(FALSE)
  }

  term <- re$terms[[1]]
  identical(term$kind, "intercept") &&
    !term$fixed &&
    (is.na(re$criterion) || re$criterion %in% c("REML", "ML", "fREML"))
}

# The offset of a fitted model over the rows it was fit to, or 0 for a fit
# without one.
ipw_re_fit_offset <- function(fit) {
  offset <- fit$offset
  if (length(offset) != length(fit$y)) {
    return(0)
  }
  as.double(offset)
}

# The offset of a design `mgcv` built, which it attaches to the design of the
# fit's own rows and to the one it predicts for new rows. `fallback` is used
# when the design carries none of the right length.
ipw_re_design_offset <- function(X, fallback = 0) {
  offset <- attr(X, "model.offset")
  if (length(offset) == nrow(X)) {
    return(as.double(offset))
  }
  if (length(fallback) == nrow(X)) {
    return(as.double(fallback))
  }
  0
}

# The group of each row of a design, read from the columns of the random
# intercept: each row is non-zero in the column of its own group alone. The
# groups are numbered in the order of the columns.
ipw_re_design_group <- function(X, columns) {
  indicator <- X[, columns, drop = FALSE] != 0
  group <- max.col(indicator, ties.method = "first")
  match(group, sort(unique(group)))
}

# The block of a gaussian dose model with one random intercept, read from the
# fit over the rows it was fit to. It holds the columns of the random
# intercept and the shared columns of the design (`intercept_columns` and
# `shared_columns`), the ratio of the variances the fit chose (`lambda`, its
# smoothing parameter on the scale of the penalty), and the variances
# themselves in the form the root of the criterion is read in:
#
#   sigma2 = (RSS + lambda sum_j b_j^2) / (n - p - k)   REML
#   sigma2 = (RSS + lambda sum_j b_j^2) / n             ML
#   tau2   = sigma2 / lambda
#
# mgcv's `sig2` is the first of these, and is not the ML root under ML. When
# the fit was given a scale, `sigma2` is held at that value. When the caller
# supplied the smoothing parameter, both variances are held at the fit's, with
# `held = "fixed"`. The weights depend on the variances only through `lambda`,
# so neither choice can move them.
#
# A shared column that is a combination of the others, such as a column of an
# interaction of two factors with an empty cell, has its coefficient held at
# zero by the fit, so it is not a parameter of the stack and is left out of
# `shared_columns`. `p`, the number of shared columns that remain, can be 0.
# The REML of `mgcv::gam()` and of `bam(method = "REML")` still counts each
# of the `k` aliased columns among the coefficients it integrates out, which
# adds `0.5 k log(sigma2)` to the criterion, so the block records `k` as
# `aliased` for those fits. The fREML of `bam()` does not count them, and ML
# integrates out no coefficients, so for those fits `aliased` is 0.
#
# `init` is the seed of the stack's propensity score block: the shared
# coefficients, then `re_var` and `resid_var` where they are estimated. The
# rule of `ipw_re_judge()` is applied here, so the block also records how far
# the fitted values are from those at the optimum (`move`), the variances at
# that optimum (`root`), and whether the variance is held at the boundary.
# `refusal` is `NA` for a fit the stack accepts, `"score"` for one the rule
# refuses, `"groups"` for one fit to a single group, which is a single
# cluster, and `"rank"` for one with a shared column that `qr()` finds
# dependent on the others but that has a coefficient in the fit. The fit and
# the stack then disagree about which columns are identified, and the names of
# those columns are recorded as `unidentified`. `"conditioning"` is a fit whose
# shared columns are identified but so close to a dependent set that the
# stack's standard errors cannot be computed in double precision (see
# `ipw_re_rcond_floor`).
ipw_re_gaussian_block <- function(ps_mod, re, design) {
  reading <- ipw_re_columns(ps_mod, re, design)
  if (!is.null(reading$refusal)) {
    return(ipw_re_refused(re, reading))
  }

  term <- re$terms[[1]]
  smooth <- ps_mod$smooth[[term$index]]
  columns <- reading$columns
  shared <- reading$shared
  dropped <- reading$dropped
  group <- reading$group
  coefs <- stats::coef(ps_mod)

  smoothing <- ipw_gam_smoothing_parameters(ps_mod)
  lambda <- smoothing[[1]] * as.matrix(smooth$S[[1]])[1, 1]

  criterion <- if (identical(re$criterion, "fREML")) "REML" else re$criterion
  aliased <- if (identical(re$criterion, "REML")) length(dropped) else 0L
  y <- as.double(ps_mod$y)
  offset <- ipw_re_fit_offset(ps_mod)
  n <- length(y)
  p <- length(shared)

  scale_fixed <- !isTRUE(ps_mod$scale.estimated)
  b <- coefs[columns]
  penalized_rss <- sum((y - as.double(ps_mod$fitted.values))^2) +
    lambda * sum(b^2)
  sigma2 <- if (scale_fixed) {
    as.double(ps_mod$scale)
  } else if (is.na(criterion)) {
    as.double(ps_mod$sig2)
  } else if (identical(criterion, "REML")) {
    penalized_rss / (n - p - aliased)
  } else {
    penalized_rss / n
  }
  tau2 <- sigma2 / lambda

  beta <- coefs[shared]
  stats <- ipw_re_gaussian_stats(
    design[, shared, drop = FALSE],
    y - offset,
    group,
    aliased
  )

  judged <- if (is.na(criterion)) {
    list(kind = "fixed", move = NA_real_, root = c(tau2, sigma2))
  } else {
    ipw_re_judge(stats, beta, tau2, sigma2, criterion, scale_fixed)
  }

  held <- switch(
    judged$kind,
    fixed = "fixed",
    boundary = "boundary",
    NA_character_
  )
  estimated <- is.na(held)
  init <- c(
    stats::setNames(as.double(beta), names(coefs)[shared]),
    if (estimated) c(re_var = tau2),
    if (estimated && !scale_fixed) c(resid_var = sigma2)
  )

  block <- list(
    criterion = criterion,
    intercept_columns = columns,
    shared_columns = shared,
    aliased = aliased,
    lambda = lambda,
    scale_fixed = scale_fixed,
    variance_fit = tau2,
    residual_variance_fit = sigma2,
    init = init,
    held = held,
    move = judged$move,
    root = judged$root,
    refusal = if (identical(judged$kind, "refuse")) "score" else NA_character_,
    tolerance = ipw_re_move_tolerance
  )
  re[names(block)] <- block
  re
}

# The columns of a fit with one random intercept, read from its design over
# the rows it was fit to: the columns of the random intercept, the shared
# columns the fit identifies, the shared columns it holds at zero
# (`dropped`), the names of those the fit gave a coefficient although `qr()`
# finds them dependent on the others (`unidentified`), the group of each row,
# and the conditioning of the shared columns. `refusal` is `"groups"`,
# `"rank"`, or `"conditioning"` for a fit refused for those reasons, as
# `ipw_re_gaussian_block()` describes, and `NULL` otherwise.
ipw_re_columns <- function(ps_mod, re, design) {
  term <- re$terms[[1]]
  columns <- term$first:term$last
  coefs <- stats::coef(ps_mod)
  candidates <- setdiff(seq_len(ncol(design)), columns)
  shared <- candidates[ipw_re_identified(
    design[, candidates, drop = FALSE],
    coefs[candidates]
  )]
  dropped <- setdiff(candidates, shared)
  unidentified <- names(coefs)[dropped[coefs[dropped] != 0]]

  group <- ipw_re_design_group(design, columns)
  conditioning <- ipw_re_design_rcond(design[, shared, drop = FALSE])
  refusal <- if (length(unique(group)) < 2L) {
    "groups"
  } else if (length(unidentified) > 0L) {
    "rank"
  } else if (conditioning < ipw_re_rcond_floor) {
    "conditioning"
  }

  list(
    columns = columns,
    shared = shared,
    dropped = dropped,
    unidentified = unidentified,
    group = group,
    conditioning = conditioning,
    refusal = refusal
  )
}

# The block of a fit refused for what `ipw_re_columns()` read, which records
# what the refusal names.
ipw_re_refused <- function(re, reading) {
  re[c(
    "refusal",
    "intercept_columns",
    "shared_columns",
    "unidentified",
    "conditioning",
    "conditioning_floor"
  )] <- list(
    reading$refusal,
    reading$columns,
    reading$shared,
    reading$unidentified,
    reading$conditioning,
    ipw_re_rcond_floor
  )
  re
}

# The shared columns of a design that the fit identifies, as positions among
# them. A column that is a combination of the columns before it is dropped,
# with the columns whose coefficient the fit holds at zero placed last, so
# that the column dropped is the one the fit gave no coefficient.
ipw_re_identified <- function(X, coefs) {
  if (ncol(X) == 0L) {
    return(integer(0))
  }

  placed <- order(coefs == 0)
  decomposition <- qr(X[, placed, drop = FALSE])
  sort(placed[decomposition$pivot[seq_len(decomposition$rank)]])
}

# The reciprocal condition number of the cross-product of a shared design with
# each column scaled to unit length, which is how far the design is from one
# whose columns depend on one another, whatever their units. A design with no
# column is as far as can be, 1.
ipw_re_design_rcond <- function(X) {
  if (ncol(X) == 0L) {
    return(1)
  }
  ipw_re_balanced_rcond(crossprod(X))
}

ipw_re_balanced_rcond <- function(A) {
  scale <- 1 / sqrt(diag(A))
  rcond(scale * t(scale * A))
}

# The floor on `ipw_re_design_rcond()` below which a fit is refused. The
# block's solves, and the derivatives used to solve the stack and to build its
# sandwich, lose about as many digits as this reciprocal condition number has
# below 1, and the rule of the optimum compares fitted values built from
# coefficients that cancel one another. The floor was set on gaussian
# random-intercept fits with a column `x + e z` beside `x`, raw powers of a
# calendar year and of an age, and a year or an income on its own. Between
# 1e-9 and 1e-8, about one fit in four was refused as away from its optimum,
# with a move made of rounding, the highest at 8.3e-9. None failed from 1e-8
# up, and there the standard error was within 0.3% of that of the same model
# with centered columns. A raw year and its square sit near 2e-12, and a raw
# quartic in an age near 1e-7. The floor leaves about 8 of the 16 digits of
# double precision.
ipw_re_rcond_floor <- 1e-8

# `solve(A, b)` for a symmetric positive definite `A`, with its rows and
# columns scaled to a unit diagonal first, so that a design whose columns are
# far from zero, such as an income in cents beside a calendar year, is
# inverted as precisely as the same design in other units. Without `b`, the inverse of `A`.
ipw_re_solve <- function(A, b) {
  scale <- 1 / sqrt(diag(A))
  scaled <- scale * t(scale * A)
  if (missing(b)) {
    return(scale * t(scale * solve(scaled)))
  }
  scale * solve(scaled, scale * b)
}

# The statistics of the groups that do not depend on the parameters: the
# shared design `X`, the dose less the offset `a`, the group of each row as
# codes 1 to G, the size of each group, the column sums of `X` within each
# group, the cross-product of `X`, and the number of aliased columns a REML
# criterion counts (see `ipw_re_gaussian_block()`).
ipw_re_gaussian_stats <- function(X, a, group, aliased = 0L) {
  list(
    X = X,
    a = a,
    group = group,
    aliased = aliased,
    n_j = tabulate(group),
    X1 = rowsum(X, group, reorder = TRUE),
    XtX = crossprod(X)
  )
}

# The score of each group's marginal log-likelihood in `(beta, tau2, sigma2)`,
# one row per group, with each group's marginal covariance
# `V_j = sigma2 I + tau2 1 1'` inverted in closed form. Under REML the variance
# rows gain the group's share of the derivative of `-0.5 log |H|`, where
# `H = sum_j X_j' V_j^-1 X_j`:
#
#   R_j[tau2]   = 0.5 x_j+' H^-1 x_j+ / d_j^2
#   R_j[sigma2] = 0.5 tr(H^-1 C_j) / sigma2^2
#                 - 0.5 tau2 (d_j + sigma2) / (sigma2^2 d_j^2) x_j+' H^-1 x_j+
#
# with `d_j = sigma2 + n_j tau2`, `x_j+` the column sums of the group's design,
# and `C_j` its cross-product. `H` depends on every group, so a group's share
# is not a function of its own data alone, but each share is O(1 / G) and the
# shares total O(1) against a score of O(G).
#
# `blup` is each group's predicted intercept at these parameters, the share
# `tau2 / d_j` of its summed residual.
#
# A model with no shared column has no coefficients to integrate out, so its
# REML criterion is the marginal likelihood and has no remainder. Each aliased
# column a REML criterion counts adds `0.5 / sigma2` to the summed residual
# variance row. It is spread evenly over the units, as the penalty of the
# penalized routes is, so a group's share is `n_j / n` of it.
ipw_re_gaussian_scores <- function(stats, beta, tau2, sigma2, reml) {
  X <- stats$X
  group <- stats$group
  n_j <- stats$n_j
  X1 <- stats$X1

  p <- ncol(X)
  r <- as.vector(stats$a - X %*% beta)
  S1 <- as.vector(rowsum(r, group, reorder = TRUE))
  S2 <- as.vector(rowsum(r^2, group, reorder = TRUE))
  Xr <- rowsum(X * r, group, reorder = TRUE)

  d <- sigma2 + n_j * tau2
  shrink <- tau2 / d

  s_beta <- (Xr - shrink * S1 * X1) / sigma2
  s_tau2 <- 0.5 * (S1^2 / d^2 - n_j / d)
  s_sigma2 <- -0.5 *
    ((n_j - 1) / sigma2 + 1 / d) +
    0.5 * S2 / sigma2^2 -
    0.5 * tau2 * S1^2 * (d + sigma2) / (sigma2^2 * d^2)

  if (reml && p > 0L) {
    H <- (stats$XtX - crossprod(X1, shrink * X1)) / sigma2
    H_inv <- ipw_re_solve(H)
    q <- rowSums((X1 %*% H_inv) * X1)
    t_j <- as.vector(rowsum(rowSums((X %*% H_inv) * X), group, reorder = TRUE))
    s_tau2 <- s_tau2 + 0.5 * q / d^2
    s_sigma2 <- s_sigma2 +
      0.5 * t_j / sigma2^2 -
      0.5 * tau2 * (d + sigma2) / (sigma2^2 * d^2) * q
  }
  if (reml && stats$aliased > 0L) {
    s_sigma2 <- s_sigma2 + 0.5 * stats$aliased / sigma2 * n_j / sum(n_j)
  }

  list(rows = cbind(s_beta, s_tau2, s_sigma2), blup = shrink * S1)
}

# The generalized least squares coefficients at given variances, which are the
# root of the coefficient rows of `ipw_re_gaussian_scores()`.
ipw_re_gaussian_gls <- function(stats, tau2, sigma2) {
  if (ncol(stats$X) == 0L) {
    return(numeric(0))
  }

  shrink <- tau2 / (sigma2 + stats$n_j * tau2)
  S_a <- as.vector(rowsum(stats$a, stats$group, reorder = TRUE))
  lhs <- stats$XtX - crossprod(stats$X1, shrink * stats$X1)
  rhs <- crossprod(stats$X, stats$a) - crossprod(stats$X1, shrink * S_a)
  as.vector(ipw_re_solve(lhs, rhs))
}

# Whether a fit is at the optimum of the criterion it was fit with, judged by
# what the weights read: the fitted values. From the fit's variances, Newton
# steps are taken on the summed variance rows with the coefficients profiled
# out by generalized least squares, which leaves the roots of the whole system
# unchanged.
#
# - The steps converge to a root with positive variances. `move` is the largest
#   change in a fitted value between the fit and the root, in residual
#   standard deviations of the fit, and the fit is accepted (`"interior"`) when
#   it is at most the tolerance.
# - The steps leave the positive variances or do not converge. The model
#   without the random intercept is fit by least squares, and the variance row
#   of the criterion is read at a variance of zero. If that row is not
#   positive, zero is the constrained optimum, and the fit is held at its
#   variances (`"boundary"`) when its fitted values are within the tolerance
#   of that model's.
# - Otherwise the fit is refused (`"refuse"`).
#
# When the fit was given a scale, `sigma2` is held at it, and the steps are
# taken in `tau2` alone.
ipw_re_judge <- function(stats, beta, tau2, sigma2, criterion, scale_fixed) {
  reml <- identical(criterion, "REML")
  X <- stats$X
  group <- stats$group
  n <- length(stats$a)
  p <- ncol(X)
  sd_fit <- sqrt(sigma2)

  variances <- function(v) {
    c(v[[1]], if (scale_fixed) sigma2 else v[[2]])
  }
  summed <- function(v) {
    vv <- variances(v)
    b <- ipw_re_gaussian_gls(stats, vv[[1]], vv[[2]])
    rows <- ipw_re_gaussian_scores(stats, b, vv[[1]], vv[[2]], reml)$rows
    colSums(rows)[p + seq_along(v)]
  }
  fitted <- function(b, tau2, sigma2) {
    blup <- ipw_re_gaussian_scores(stats, b, tau2, sigma2, reml = FALSE)$blup
    as.vector(X %*% b) + blup[group]
  }
  fitted_fit <- fitted(beta, tau2, sigma2)

  v <- if (scale_fixed) tau2 else c(tau2, sigma2)
  root <- NULL
  for (step in seq_len(ipw_re_judge_steps)) {
    delta <- tryCatch(
      as.vector(solve(ipw_re_jacobian(summed, v), summed(v))),
      error = function(e) NULL
    )
    if (is.null(delta)) {
      break
    }
    v_next <- v - delta
    if (!all(is.finite(v_next)) || any(v_next <= 0)) {
      break
    }
    v <- v_next
    if (max(abs(delta) / abs(v)) < 1e-10) {
      root <- v
      break
    }
  }

  if (!is.null(root)) {
    vv <- variances(root)
    b <- ipw_re_gaussian_gls(stats, vv[[1]], vv[[2]])
    move <- max(abs(fitted(b, vv[[1]], vv[[2]]) - fitted_fit)) / sd_fit
    kind <- if (isTRUE(move <= ipw_re_move_tolerance)) "interior" else "refuse"
    return(list(kind = kind, move = move, root = vv))
  }

  b0 <- if (p > 0L) as.vector(qr.coef(qr(X), stats$a)) else numeric(0)
  rss <- sum((stats$a - X %*% b0)^2)
  s2 <- if (scale_fixed) {
    sigma2
  } else if (reml) {
    rss / (n - p - stats$aliased)
  } else {
    rss / n
  }
  at_zero <- colSums(
    ipw_re_gaussian_scores(stats, b0, 0, s2, reml)$rows
  )[[p + 1L]]
  move <- max(abs(as.vector(X %*% b0) - fitted_fit)) / sd_fit
  boundary <- isTRUE(at_zero <= 0) && isTRUE(move <= ipw_re_move_tolerance)

  list(
    kind = if (boundary) "boundary" else "refuse",
    move = move,
    root = c(tau2, sigma2)
  )
}

# Derivatives of the summed variance rows by central differences, with a step
# relative to each variance.
ipw_re_jacobian <- function(f, v) {
  out <- matrix(0, length(v), length(v))
  for (k in seq_along(v)) {
    h <- 1e-6 * abs(v[[k]])
    up <- v
    down <- v
    up[[k]] <- up[[k]] + h
    down[[k]] <- down[[k]] - h
    out[, k] <- (f(up) - f(down)) / (2 * h)
  }
  out
}

# The functions the stacked system reads the block through, over the analyzed
# rows: `rows(th)`, the rows of the propensity score block with each group's
# score spread evenly over its units, so that a sum over whole groups recovers
# the group's score and the column sums are the equations; and `fitted(th)`,
# the conditional mean of each unit, its predicted intercept included. `th`
# holds the shared coefficients and the estimated variances, in the order of
# the block's `init`. A held variance is read from the block.
ipw_re_gaussian_fns <- function(block, X, exposure, group, offset) {
  stats <- ipw_re_gaussian_stats(
    X,
    exposure - offset,
    group,
    block$aliased
  )
  p <- ncol(X)
  n_j <- stats$n_j
  estimated <- is.na(block$held)
  reml <- identical(block$criterion, "REML")
  keep <- c(
    seq_len(p),
    if (estimated) p + 1L,
    if (estimated && !block$scale_fixed) p + 2L
  )

  unpack <- function(th) {
    tau2 <- block$variance_fit
    sigma2 <- block$residual_variance_fit
    if (estimated) {
      tau2 <- th[[p + 1L]]
      if (!block$scale_fixed) {
        sigma2 <- th[[p + 2L]]
      }
    }
    list(beta = th[seq_len(p)], tau2 = tau2, sigma2 = sigma2)
  }

  list(
    n_par = length(keep),
    group = group,
    n_j = n_j,
    rows = function(th) {
      u <- unpack(th)
      scores <- ipw_re_gaussian_scores(
        stats,
        u$beta,
        u$tau2,
        u$sigma2,
        reml = reml && estimated
      )
      t(scores$rows[group, keep, drop = FALSE] / n_j[group])
    },
    fitted = function(th) {
      u <- unpack(th)
      blup <- ipw_re_gaussian_scores(
        stats,
        u$beta,
        u$tau2,
        u$sigma2,
        reml = FALSE
      )$blup
      offset + as.vector(X %*% u$beta) + blup[group]
    }
  )
}

# The refusal of a fit that is not at the optimum of its criterion, glued
# where `check_ipw_continuous_model()` raises it, so it reads the label and the
# move off the entry. `units` is the scale the move is measured on.
ipw_re_score_reason <- function(units = "residual standard deviations") {
  c(
    "{.arg {entry$label}} is not at the optimum of the criterion it was fit \\
    with.",
    x = paste0(
      "Solving for the optimum would move a fitted value by ",
      "{signif(entry$re$move, 2)} ",
      units,
      ". {.fun ipw} accepts up to {entry$re$tolerance}."
    ),
    i = "The fit may have stopped early. Refit {.arg {entry$label}} with a \\
    tighter tolerance, such as \\
    {.code control = mgcv::gam.control(newton = list(conv.tol = 1e-10))}, \\
    and check that it converged.",
    i = ipw_re_resample_hint()
  )
}

# The refusal of a random intercept fit to a single group, glued where
# `check_ipw_continuous_model()` raises it. The groups are the independent
# clusters of the stack, and with one cluster there is no variation between
# clusters.
ipw_re_groups_reason <- function() {
  c(
    "{.fun ipw} needs at least two groups of {.code {entry$re$group_name}} \\
    in {.arg {entry$label}}.",
    x = "Every unit {.arg {entry$label}} was fit to is in the same group of \\
    {.code {entry$re$group_name}}.",
    i = "The groups of a random intercept are the independent clusters of the \\
    standard errors, and with a single cluster there is no variation between \\
    clusters to estimate a variance from. Fit {.arg {entry$label}} without \\
    the random intercept.",
    i = ipw_re_resample_hint()
  )
}

# The refusal of a fit with a shared column that `qr()` finds dependent on the
# others but that has a coefficient in the fit, glued where
# `check_ipw_continuous_model()` raises it.
ipw_re_rank_reason <- function() {
  c(
    "{.arg {entry$label}} must have a coefficient of zero for every column of \\
    its design that is a linear combination of the others.",
    x = "{.val {entry$re$unidentified}} {?is a/are} linear combination{?s} of \\
    the other columns to within the tolerance of {.fn qr}, but \\
    {?has a coefficient/have coefficients} in the fit.",
    i = "{.fun ipw} leaves a column out only when its coefficient in the fit \\
    is zero, and it cannot compute standard errors with a column this close \\
    to a combination of the others.",
    i = "Refit {.arg {entry$label}} without the redundant \\
    {cli::qty(length(entry$re$unidentified))}column{?s}, or combine \\
    {?it/them} with the column{?s} {?it nearly duplicates/they nearly \\
    duplicate}.",
    i = ipw_re_resample_hint()
  )
}

# The refusal of a fit whose shared columns are identified but so close to a
# dependent set that the standard errors cannot be computed, glued where
# `check_ipw_continuous_model()` raises it.
ipw_re_conditioning_reason <- function() {
  c(
    "The columns of {.arg {entry$label}} outside its random intercept are too \\
    close to a combination of one another for {.fun ipw} to compute \\
    standard errors.",
    x = "Scaled to unit length, their cross-product has a reciprocal \\
    condition number of {signif(entry$re$conditioning, 2)}. {.fun ipw} needs \\
    at least {entry$re$conditioning_floor}.",
    i = "A covariate whose values are far from zero and close together, such \\
    as a calendar year, is close to a multiple of the intercept, and its raw \\
    powers are close to combinations of one another. Center the covariate \\
    before using it or taking its powers, or use {.fn poly}.",
    i = "A column that nearly duplicates another, or a combination of \\
    others, is refused for the same reason. Refit {.arg {entry$label}} \\
    without it."
  )
}

# The warning for a variance held at the boundary.
warn_ipw_re_boundary <- function(label = "wt_mod", call = rlang::caller_env()) {
  warn(
    c(
      "The variance of the random intercept in {.arg {label}} is estimated at \\
      or near zero.",
      i = "The standard errors are computed as if it were known.",
      i = "The predicted intercepts are close to zero, so the weights are \\
      close to those of the same model without the random intercept."
    ),
    warning_class = "propensity_ipw_re_boundary_warning",
    call = call
  )
}

# The shrinkage share, averaged over units, below which `ipw()` warns that a
# random intercept leaves part of the confounding by its groups in the
# estimate. A share of 0.95 is not a point at which that confounding vanishes.
# In simulations with confounding by cluster, every fit with a share below it
# kept a tenth or more of the bias of a model with no cluster term, and every
# fit at or above it kept less.
ipw_re_shrinkage_threshold <- 0.95

# Warns when the predicted intercepts recorded in `record` are shrunk enough
# that the weights leave a sizable part of any confounding by the groups. One
# minus the share is a floor on the fraction of that confounding the estimate
# keeps, so the share is rounded up where the message prints it, and the floor
# the message gives is never above one minus the share. A variance held at the
# boundary has its own warning, which says that the predicted intercepts are
# close to zero, so it gets none from here. `route` is the exposure the model
# is for, which decides the within-cluster model the message names.
check_ipw_re_shrinkage <- function(
  record,
  ps_mod,
  route,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  if (identical(record$held, "boundary")) {
    return(invisible(FALSE))
  }
  if (!isTRUE(record$share < ipw_re_shrinkage_threshold)) {
    return(invisible(FALSE))
  }

  warn_ipw_re_shrinkage(
    record$share,
    record$group,
    deparse1(stats::formula(ps_mod$pterms)),
    route = route,
    label = label,
    call = call
  )
  invisible(TRUE)
}

# The warning itself. `fixed` is the formula of the model's fixed effects,
# from which the within-cluster model is written.
warn_ipw_re_shrinkage <- function(
  share,
  group,
  fixed,
  route,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  # Rounded to 8 places first, so that a share at a whole percentage is not
  # pushed up by rounding error.
  kept <- ceiling(round(100 * share, 8))
  remains <- 100 - kept
  remedy <- if (identical(route, "binary")) {
    within <- paste0("within_logit(", fixed, ", cluster = ", group, ")")
    "To remove it, fit the within-cluster model: {.code {within}}."
  } else {
    within <- paste0("lm(", fixed, " + factor(", group, "))")
    "To remove it, fit the within-cluster model: {.code {within}} with \\
    {.code .cluster = {group}}."
  }

  warn(
    c(
      "The intercepts of {.arg {label}} for the groups of {.code {group}} \\
      are shrunk toward their average, so confounding by {.code {group}} is \\
      only partly removed.",
      i = "On average {kept}% of a group's departure from the average is \\
      kept, so {remains}% or more of such confounding remains, however many \\
      groups there are.",
      i = remedy,
      i = "This is expected unless groups are large. If {.code {group}} is \\
      not a confounder, the bias that remains is small. See \\
      {.help propensity::ipw.glm} for how to silence this warning."
    ),
    warning_class = "propensity_ipw_re_shrinkage_warning",
    call = call
  )
}

# The shrinkage share of a logistic fit with a single random intercept and no
# other smooth, read at the fit and averaged over the rows it was fit to, or
# `NULL` for any other fit. The robust diagnostic stacks nothing about the
# model, so this is the share it warns from. `terms` is the fit's structure
# from `ipw_cluster_terms()`. Each group keeps `tau2 W_j / (tau2 W_j + 1)` of
# its summed residual, with `W_j` the group's summed binomial variance at the
# fit's predicted intercepts, as on the stacked route.
ipw_re_binary_fit_share <- function(ps_mod, terms) {
  if (is.null(terms) || length(terms$terms) != 1L) {
    return(NULL)
  }
  if (length(terms$shared) > 0L || length(ps_mod$smooth) != 1L) {
    return(NULL)
  }
  term <- terms$terms[[1]]
  if (!identical(term$kind, "intercept") || term$fixed) {
    return(NULL)
  }
  if (!identical(ps_mod$family$link, "logit")) {
    return(NULL)
  }

  smoothing <- ipw_gam_smoothing_parameters(ps_mod)
  e <- as.vector(ps_mod$fitted.values)
  group <- terms$group
  if (length(smoothing) != 1L || length(e) != length(group)) {
    return(NULL)
  }
  prior <- ps_mod$prior.weights
  if (length(prior) != length(e)) {
    prior <- 1
  }

  tau2 <- 1 / (smoothing[[1]] * as.matrix(ps_mod$smooth[[1]]$S[[1]])[1, 1])
  W <- as.vector(rowsum(prior * e * (1 - e), group, reorder = FALSE))
  kept <- tau2 * W / (tau2 * W + 1)
  mean(kept[match(group, unique(group))])
}

# What the result reports about the random intercept: the grouping factor and
# its number of groups, the variance at the stack's root and at the fit, its
# standard error, the residual variance of a dose model, the criterion,
# whether the variance was held, and the shrinkage share averaged over the
# analyzed units. The share of a dose model is `n_j / (n_j + sigma2 / tau2)`,
# and that of a binomial block is computed by `ipw_re_binary_fns()`. A held
# variance has no standard error.
ipw_re_record <- function(block, fns, ps_theta, ps_vcov) {
  held <- !is.na(block$held)
  variance <- if (held) block$variance_fit else ps_theta[["re_var"]]
  std_error <- if (held) {
    NA_real_
  } else {
    sqrt(ps_vcov[["re_var", "re_var"]])
  }

  record <- list(
    group = block$group_name,
    n_groups = block$n_groups,
    variance = variance,
    variance_fit = block$variance_fit,
    std.error = std_error
  )

  if (!is.null(fns$share)) {
    return(c(
      record,
      list(
        criterion = block$criterion,
        held = block$held,
        share = fns$share(ps_theta[seq_len(fns$n_par)])
      )
    ))
  }

  residual_variance <- if (held || block$scale_fixed) {
    block$residual_variance_fit
  } else {
    ps_theta[["resid_var"]]
  }
  n_unit <- fns$n_j[fns$group]
  c(
    record,
    list(
      residual_variance = residual_variance,
      criterion = block$criterion,
      held = block$held,
      share = mean(n_unit / (n_unit + residual_variance / variance))
    )
  )
}

# ---- the binomial random intercept --------------------------------------------

# The most Newton steps the search for the predicted intercepts takes, and the
# most times one of its steps is halved.
ipw_re_mode_iterations <- 100L
ipw_re_mode_halvings <- 30L

# The sums over the rows of each group of the columns of `x`, one row per
# group, for groups coded 1 to `n_groups` with every code present. A design
# with no column gives a matrix with no column.
ipw_re_group_sums <- function(x, group, n_groups) {
  if (is.matrix(x) && ncol(x) == 0L) {
    return(matrix(0, n_groups, 0L))
  }
  out <- rowsum(x, group, reorder = TRUE)
  if (is.matrix(x)) out else as.vector(out)
}

# The statistics of the groups of a logistic random-intercept model that do
# not depend on the parameters: the shared design `X`, the 0/1 exposure `z`,
# the offset, the group of each row as codes 1 to G with every code present,
# the number of groups and the size of each, and the label of each group and
# the name of the grouping factor, which the refusal of a failed search for a
# predicted intercept names.
ipw_re_binary_stats <- function(
  X,
  z,
  group,
  offset = 0,
  levels = NULL,
  group_name = "group"
) {
  n_groups <- max(group)
  if (is.null(levels)) {
    levels <- as.character(seq_len(n_groups))
  }
  z <- as.double(z)
  list(
    X = X,
    z = z,
    group = group,
    offset = rep_len(as.double(offset), length(z)),
    n_groups = n_groups,
    n_j = tabulate(group, n_groups),
    sum_z = ipw_re_group_sums(z, group, n_groups),
    levels = levels,
    group_name = group_name
  )
}

# The predicted intercept of each group at the shared coefficients `beta` and
# the variance `tau2`, which is the mode of the group's log posterior and the
# root of
#
#   g_j(b) = sum_i (z_i - e_i(b)) - b / tau2.
#
# The Newton step is written on `tau2 g_j`, whose derivative
# `-(tau2 W_j(b) + 1)` is negative wherever `tau2` is positive, so the mode is
# unique, and the form is finite at `tau2 = 0`, where every mode is 0. `W_j`
# is the group's summed binomial variance `sum_i e_i (1 - e_i)`.
#
# A step that lowers the group's log posterior is halved until it does not, at
# most `ipw_re_mode_halvings` times. Without the halving, the first step from
# zero in a large group whose units are nearly all treated, where the shared
# coefficients put the group's probabilities low, passes the mode by so far
# that the steps after it do not converge. The change in the log posterior
# over a step `s` is computed from the change in `log(1 + exp(eta_i))`, which
# is `log1p(e_i expm1(s))` where `e_i <= 1/2` and
# `s + log1p((1 - e_i) expm1(-s))` where `e_i > 1/2`, with `1 - e_i` computed
# from `-eta_i`. Both forms are accurate for a small step, and with the
# second, a step back from a unit whose probability rounds to 1 is not read as
# an infinite rise. A step within `sqrt(eps)` of its mode is taken whole: the
# next Newton step from there is below rounding, so the comparison would be
# decided by rounding.
#
# The search of a group stops when its step is within rounding of its mode,
# `4 eps (1 + |b_j|)`, or when it has taken two steps in a row within
# `sqrt(eps)` of it. The error after the first of those two is below rounding,
# and the steps of a large group, which carry the rounding of its sums, can
# stay above `4 eps` from there on. `start` holds the modes to start from, and
# zero is used without it. When a step is not finite, or after `iterations`
# steps with a group still searching, `ipw()` stops with an error that names
# that group.
ipw_re_binary_modes <- function(
  stats,
  beta,
  tau2,
  start = NULL,
  iterations = ipw_re_mode_iterations,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  n_groups <- stats$n_groups
  if (tau2 == 0) {
    return(numeric(n_groups))
  }

  group <- stats$group
  z <- stats$z
  eta0 <- stats$offset + as.vector(stats$X %*% beta)
  b <- if (is.null(start)) numeric(n_groups) else as.double(start)
  rounding <- 4 * .Machine$double.eps
  small <- sqrt(.Machine$double.eps)

  rise <- function(eta, e, step) {
    s <- step[group]
    unit <- log1p(e * expm1(s))
    upper <- e > 0.5
    if (any(upper)) {
      s_upper <- s[upper]
      unit[upper] <- s_upper +
        log1p(
          stats::plogis(eta[upper], lower.tail = FALSE) * expm1(-s_upper)
        )
    }
    change <- ipw_re_group_sums(unit, group, n_groups)
    tau2 * (step * stats$sum_z - change) - step * (2 * b + step) / 2
  }

  done <- rep(FALSE, n_groups)
  quiet <- integer(n_groups)
  finite <- TRUE
  for (iteration in seq_len(iterations)) {
    eta <- eta0 + b[group]
    e <- stats::plogis(eta)
    S <- ipw_re_group_sums(z - e, group, n_groups)
    W <- ipw_re_group_sums(e * (1 - e), group, n_groups)
    step <- (tau2 * S - b) / (tau2 * W + 1)
    step[done] <- 0
    if (!all(is.finite(step))) {
      finite <- FALSE
      break
    }

    if (tau2 > 0) {
      large <- abs(step) > small * (1 + abs(b))
      for (halving in seq_len(ipw_re_mode_halvings)) {
        if (!any(large)) {
          break
        }
        # A step whose change cannot be computed, such as one that
        # overflows, is halved as well.
        change <- rise(eta, e, step)
        lower <- large & (is.na(change) | change < 0)
        step[lower] <- step[lower] / 2
        large <- lower & abs(step) > small * (1 + abs(b))
      }
    }

    b <- b + step
    if (!all(is.finite(b))) {
      finite <- FALSE
      break
    }
    quiet <- ifelse(abs(step) <= small * (1 + abs(b)), quiet + 1L, 0L)
    done <- done | abs(step) <= rounding * (1 + abs(b)) | quiet >= 2L
    if (all(done)) {
      return(b)
    }
  }

  failed <- if (finite) !done else !is.finite(b) | !is.finite(step)
  abort_ipw_re_mode(
    stats$levels[[which(failed)[[1]]]],
    stats$group_name,
    if (finite) iterations else iteration,
    label,
    call,
    finite = finite
  )
}

# The pieces of each group at the modes `modes`: the probability `e`, the
# binomial variance `w = e (1 - e)`, and its derivative in the linear predictor
# `w1 = w (1 - 2 e)` of each unit, and for each group the sums
#
#   W = sum w,  W1 = sum w1,  S = sum (z - e),
#   q = sum w x,  q1 = sum w1 x,  u = sum (z - e) x,
#
# with `k = 1 / (tau2 W + 1)`, and the information of the shared coefficients
# with the modes profiled out, `M = sum_j (C_j - tau2 k_j q_j q_j')`, where
# `C_j = sum w x x'`.
ipw_re_binary_parts <- function(stats, beta, tau2, modes) {
  X <- stats$X
  group <- stats$group
  n_groups <- stats$n_groups
  e <- stats::plogis(
    stats$offset + as.vector(X %*% beta) + modes[group]
  )
  w <- e * (1 - e)
  w1 <- w * (1 - 2 * e)
  W <- ipw_re_group_sums(w, group, n_groups)
  k <- 1 / (tau2 * W + 1)
  q <- ipw_re_group_sums(X * w, group, n_groups)

  list(
    e = e,
    w = w,
    w1 = w1,
    W = W,
    W1 = ipw_re_group_sums(w1, group, n_groups),
    S = ipw_re_group_sums(stats$z - e, group, n_groups),
    k = k,
    q = q,
    q1 = ipw_re_group_sums(X * w1, group, n_groups),
    u = ipw_re_group_sums(X * (stats$z - e), group, n_groups),
    M = crossprod(X, w * X) - tau2 * crossprod(q, k * q)
  )
}

# The rows of each group in `(beta, tau2, delta)`, one row per group, at the
# modes `modes`, which have to be those of `beta` and `tau2`.
#
# The coefficients and the modes are the joint mode of the penalized
# likelihood, and the variance is chosen by the Laplace approximation to the
# marginal likelihood along that mode (ML), or to the restricted likelihood,
# which adds `-0.5 log |M|` (REML). The variance row is the total derivative
# of the criterion in `tau2`, so it needs the derivative of the joint mode in
# `tau2`. That derivative is `delta` for the shared coefficients, carried as
# parameters whose rows are the implicit derivative of the coefficient rows,
#
#   A_j delta + c_j,  A_j = -(C_j - tau2 k_j q_j q_j'),  c_j = -k_j S_j q_j,
#
# and `k_j (S_j - tau2 q_j' delta)` for the mode of group j. With `b_j =
# tau2 S_j` at the mode, each group's rows are
#
#   beta:   u_j
#   tau2:   S_j^2 / 2 - k_j (W_j + tau2 k_j W1_j S_j) / 2
#           + (u_j - tau2 k_j (q1_j - tau2 k_j W1_j q_j) / 2)' delta
#   delta:  A_j delta + c_j
#
# all finite at `tau2 = 0`. Under REML the variance row gains the group's
# share of the derivative of `-0.5 log |M|`, `-0.5 tr(M^-1 dM_j)`, where `dM_j`
# is the change in the group's term of `M` as `w` changes along the mode:
#
#   dw = w1 (x' delta - tau2 k q' delta + k S)
#   tr(M^-1 dM_j) = sum dw x' M^-1 x - 2 tau2 k q' M^-1 dq
#                   + q' M^-1 q (tau2^2 k^2 sum dw - k^2)
#
# with `dq = sum dw x`. `M` depends on every group, so a group's share is not
# a function of its own data alone, but each share is O(1 / G) and the shares
# total O(1) against a score of O(G). A binomial model has a known scale, so
# a shared column the fit holds at zero adds no term to either criterion, and
# a model with no shared column has no REML term.
ipw_re_binary_rows <- function(stats, beta, tau2, delta, reml, modes) {
  parts <- ipw_re_binary_parts(stats, beta, tau2, modes)
  X <- stats$X
  group <- stats$group
  n_groups <- stats$n_groups
  p <- ncol(X)

  W <- parts$W
  W1 <- parts$W1
  S <- parts$S
  k <- parts$k
  q <- parts$q
  q_delta <- as.vector(q %*% delta)
  X_delta <- as.vector(X %*% delta)

  kappa <- -0.5 * tau2 * k * (parts$q1 - tau2 * k * W1 * q)
  tau_row <- S^2 /
    2 -
    0.5 * k * (W + tau2 * k * W1 * S) +
    as.vector((parts$u + kappa) %*% delta)

  if (reml && p > 0L) {
    M_inv <- ipw_re_solve(parts$M)
    dw <- parts$w1 * (X_delta + (k * (S - tau2 * q_delta))[group])
    dW <- ipw_re_group_sums(dw, group, n_groups)
    dq <- ipw_re_group_sums(X * dw, group, n_groups)
    leverage <- rowSums((X %*% M_inv) * X)
    qM <- q %*% M_inv
    trace <- ipw_re_group_sums(dw * leverage, group, n_groups) -
      2 * tau2 * k * rowSums(qM * dq) +
      rowSums(qM * q) * (tau2^2 * k^2 * dW - k^2)
    tau_row <- tau_row - 0.5 * trace
  }

  delta_rows <- -ipw_re_group_sums(X * (parts$w * X_delta), group, n_groups) +
    (tau2 * k * q_delta - k * S) * q

  list(rows = cbind(parts$u, tau_row, delta_rows), parts = parts)
}

# The derivative of the shared coefficients of the joint mode in `tau2`, the
# root of the summed `delta` rows: `M delta = -sum_j k_j S_j q_j`.
ipw_re_binary_delta <- function(stats, beta, tau2, modes) {
  if (ncol(stats$X) == 0L) {
    return(numeric(0))
  }
  parts <- ipw_re_binary_parts(stats, beta, tau2, modes)
  as.vector(ipw_re_solve(parts$M, -colSums(parts$k * parts$S * parts$q)))
}

# Whether a binomial fit is at the optimum of the criterion it was fit with,
# by the rule of `ipw_re_judge()`, read on the scale of the linear predictor.
# At each variance the shared coefficients are profiled out by Newton's method
# with the information `M`, which at a variance of zero is the fit of the
# model without the random intercept, and Newton steps are taken on the summed
# variance row.
#
# - The steps converge to a positive variance. `move` is the largest change in
#   a linear predictor, the predicted intercept included, between the fit and
#   that root, and the fit is accepted (`"interior"`) when it is at most the
#   tolerance.
# - The steps leave the positive variances or do not converge. If the
#   variance row is not positive at a variance of zero, zero is the
#   constrained optimum, and the fit is held (`"boundary"`) when its linear
#   predictors are within the tolerance of those of the model without the
#   random intercept.
# - Otherwise the fit is refused (`"refuse"`).
ipw_re_binary_judge <- function(
  stats,
  beta,
  tau2,
  criterion,
  modes,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  reml <- identical(criterion, "REML")
  X <- stats$X
  group <- stats$group
  p <- ncol(X)
  linear <- function(b, m) {
    stats$offset + as.vector(X %*% b) + m[group]
  }
  eta_fit <- linear(beta, modes)

  # The coefficients and the modes of the last positive variance, which the
  # next profile starts from.
  current <- new.env(parent = emptyenv())
  current$beta <- beta
  current$modes <- modes
  profile <- function(v) {
    b <- current$beta
    m <- if (v > 0) current$modes else numeric(stats$n_groups)
    for (step in seq_len(50L)) {
      m <- ipw_re_binary_modes(stats, b, v, m, label = label, call = call)
      if (p == 0L) {
        break
      }
      parts <- ipw_re_binary_parts(stats, b, v, m)
      move <- as.vector(ipw_re_solve(parts$M, colSums(parts$u)))
      b <- b + move
      if (max(abs(move) / (1 + abs(b))) < 1e-12) {
        m <- ipw_re_binary_modes(stats, b, v, m, label = label, call = call)
        break
      }
    }
    if (v > 0) {
      current$beta <- b
      current$modes <- m
    }
    list(beta = b, modes = m)
  }
  summed <- function(v) {
    at <- profile(v)
    delta <- ipw_re_binary_delta(stats, at$beta, v, at$modes)
    rows <- ipw_re_binary_rows(stats, at$beta, v, delta, reml, at$modes)$rows
    sum(rows[, p + 1L])
  }

  v <- tau2
  root <- NULL
  for (step in seq_len(ipw_re_judge_steps)) {
    # A step whose system cannot be solved ends the search, but a failed
    # search for the predicted intercepts is an error of its own.
    change <- tryCatch(
      as.vector(solve(ipw_re_jacobian(summed, v), summed(v))),
      error = function(cnd) {
        if (inherits(cnd, "propensity_ipw_re_mode_error")) {
          rlang::cnd_signal(cnd)
        }
        NULL
      }
    )
    if (is.null(change)) {
      break
    }
    v_next <- v - change
    if (!all(is.finite(v_next)) || any(v_next <= 0)) {
      break
    }
    v <- v_next
    if (abs(change) / v < 1e-10) {
      root <- v
      break
    }
  }

  if (!is.null(root)) {
    at <- profile(root)
    move <- max(abs(linear(at$beta, at$modes) - eta_fit))
    kind <- if (isTRUE(move <= ipw_re_move_tolerance)) "interior" else "refuse"
    return(list(kind = kind, move = move, root = root))
  }

  at_zero <- profile(0)
  move <- max(abs(linear(at_zero$beta, at_zero$modes) - eta_fit))
  boundary <- isTRUE(summed(0) <= 0) && isTRUE(move <= ipw_re_move_tolerance)

  list(
    kind = if (boundary) "boundary" else "refuse",
    move = move,
    root = tau2
  )
}

# The block of a logistic propensity score model with one random intercept,
# read from the fit over the rows it was fit to. It holds what the gaussian
# block holds (see `ipw_re_gaussian_block()`) for the columns, the groups, and
# the refusals, with the variance the fit chose, `tau2 = 1 / lambda`, the
# predicted intercepts of the fit (`modes_fit`), and the label of each group.
# `init` is the seed of the stack's propensity score block: the shared
# coefficients, then, where the variance is estimated, `re_var` and the
# derivative of the joint mode in it, `delta`, at its root. The rule of
# `ipw_re_binary_judge()` is applied here.
ipw_re_binary_block <- function(
  ps_mod,
  re,
  design,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  reading <- ipw_re_columns(ps_mod, re, design)
  if (!is.null(reading$refusal)) {
    return(ipw_re_refused(re, reading))
  }

  term <- re$terms[[1]]
  smooth <- ps_mod$smooth[[term$index]]
  columns <- reading$columns
  shared <- reading$shared
  group <- reading$group
  coefs <- stats::coef(ps_mod)

  smoothing <- ipw_gam_smoothing_parameters(ps_mod)
  lambda <- smoothing[[1]] * as.matrix(smooth$S[[1]])[1, 1]
  tau2 <- 1 / lambda

  # The groups are numbered in the order of their columns, so the predicted
  # intercepts of the fit are those of the columns its rows use, in order.
  used <- sort(unique(max.col(design[, columns, drop = FALSE] != 0, "first")))
  modes <- unname(coefs[columns][used])
  first_row <- match(seq_along(used), group)
  levels <- ipw_re_group_labels(ps_mod$model, re$group_vars)[first_row]

  beta <- unname(coefs[shared])
  stats <- ipw_re_binary_stats(
    design[, shared, drop = FALSE],
    ps_mod$y,
    group,
    ipw_re_fit_offset(ps_mod),
    levels,
    re$group_name
  )

  criterion <- re$criterion
  judged <- if (is.na(criterion)) {
    list(kind = "fixed", move = NA_real_, root = tau2)
  } else {
    ipw_re_binary_judge(stats, beta, tau2, criterion, modes, label, call)
  }

  held <- switch(
    judged$kind,
    fixed = "fixed",
    boundary = "boundary",
    NA_character_
  )
  estimated <- is.na(held)
  names_shared <- names(coefs)[shared]
  init <- stats::setNames(beta, names_shared)
  if (estimated) {
    delta <- ipw_re_binary_delta(stats, beta, tau2, modes)
    init <- c(
      init,
      re_var = tau2,
      stats::setNames(delta, paste0("delta_", names_shared, recycle0 = TRUE))
    )
  }

  block <- list(
    criterion = criterion,
    intercept_columns = columns,
    shared_columns = shared,
    lambda = lambda,
    variance_fit = tau2,
    modes_fit = modes,
    group_levels = levels,
    init = init,
    held = held,
    move = judged$move,
    root = judged$root,
    refusal = if (identical(judged$kind, "refuse")) "score" else NA_character_,
    tolerance = ipw_re_move_tolerance
  )
  re[names(block)] <- block
  re
}

# The label of the group of each row of `frame`, from the factors `vars`.
ipw_re_group_labels <- function(frame, vars) {
  if (length(vars) == 1L) {
    return(as.character(frame[[vars]]))
  }
  do.call(paste, c(lapply(frame[vars], as.character), sep = ":"))
}

# The functions the stacked system reads a binomial block through, over the
# analyzed rows: `rows(th)`, the rows of the propensity score block with each
# group's rows spread evenly over its units; `fitted(th)`, the probability of
# each unit, its predicted intercept included; `modes(th)`, the predicted
# intercepts; and `share(th)`, the shrinkage share averaged over units,
# `tau2 W_j / (tau2 W_j + 1)`, which is the fraction of a group's summed
# residual its predicted intercept keeps. `th` holds the parameters in the
# order of the block's `init`. `helpers` are the positions of `delta` in it,
# which the result does not report. A held variance is read from the block.
#
# The modes are searched for from the fit's at the first evaluation and from
# the previous evaluation's at each later one, and the last evaluation is kept,
# because the rows and the probabilities are read at the same parameters.
ipw_re_binary_fns <- function(
  block,
  X,
  z,
  group,
  offset,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  stats <- ipw_re_binary_stats(
    X,
    z,
    group,
    offset,
    block$group_levels,
    block$group_name
  )
  p <- ncol(X)
  n_j <- stats$n_j
  estimated <- is.na(block$held)
  reml <- identical(block$criterion, "REML")
  n_par <- if (estimated) 2L * p + 1L else p

  unpack <- function(th) {
    if (!estimated) {
      return(list(beta = th[seq_len(p)], tau2 = block$variance_fit))
    }
    list(
      beta = th[seq_len(p)],
      tau2 = th[[p + 1L]],
      delta = th[p + 1L + seq_len(p)]
    )
  }

  last <- new.env(parent = emptyenv())
  last$th <- NULL
  last$modes <- block$modes_fit
  modes_at <- function(th) {
    if (!identical(th, last$th)) {
      u <- unpack(th)
      modes <- ipw_re_binary_modes(
        stats,
        u$beta,
        u$tau2,
        last$modes,
        label = label,
        call = call
      )
      last$th <- th
      last$modes <- modes
    }
    last$modes
  }

  list(
    n_par = n_par,
    group = group,
    n_j = n_j,
    helpers = if (estimated) p + 1L + seq_len(p) else integer(0),
    rows = function(th) {
      u <- unpack(th)
      modes <- modes_at(th)
      rows <- if (estimated) {
        ipw_re_binary_rows(stats, u$beta, u$tau2, u$delta, reml, modes)$rows
      } else {
        ipw_re_binary_parts(stats, u$beta, u$tau2, modes)$u
      }
      t(rows[group, , drop = FALSE] / n_j[group])
    },
    fitted = function(th) {
      u <- unpack(th)
      stats::plogis(
        stats$offset + as.vector(X %*% u$beta) + modes_at(th)[group]
      )
    },
    modes = modes_at,
    share = function(th) {
      u <- unpack(th)
      W <- ipw_re_binary_parts(stats, u$beta, u$tau2, modes_at(th))$W
      kept <- u$tau2 * W / (u$tau2 * W + 1)
      mean(kept[group])
    }
  )
}

abort_ipw_re_mode <- function(
  level,
  group_name,
  iterations,
  label,
  call,
  finite = TRUE
) {
  reason <- if (finite) {
    "did not converge in {iterations} iteration{?s}."
  } else {
    "reached a value that is not finite after {iterations} iteration{?s}."
  }
  abort(
    c(
      "{.fun ipw} could not compute the predicted intercepts of \\
      {.arg {label}}.",
      x = paste(
        "The search for the intercept of group {.val {level}} of",
        "{.code {group_name}}",
        reason
      ),
      i = "This should not happen for a model that has converged. Please \\
      report it with an example."
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_mode_error"),
    call = call
  )
}

# ---- numerator and joint models -----------------------------------------------

# The label of the first smooth of a fit that gives the groups of a factor an
# effect, as `ipw_re_smooth_factors()` reads it, or `NULL` for a fit with none.
# It reads the definition the recognizer uses, so a ridge penalty written with
# `bs = "re"` on a numeric covariate is not a random effect here either, but it
# evaluates no design and refuses no shape: a model that is refused for having
# a random effect at all is refused for that, whatever the shape.
ipw_re_term_label <- function(fit) {
  if (!inherits(fit, "gam")) {
    return(NULL)
  }

  for (smooth in fit$smooth) {
    if (!is.null(ipw_re_smooth_factors(smooth, fit$model))) {
      return(smooth$label)
    }
  }

  NULL
}

# Refuse a numerator model with a random effect. The stacked system has no
# block for one yet.
check_ipw_re_numerator <- function(
  numerator_model,
  call = rlang::caller_env()
) {
  term <- ipw_re_term_label(numerator_model)
  if (is.null(term)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} does not support a random effect in the numerator model of \\
      {.arg stabilize}.",
      x = "The numerator model has the term {.code {term}}.",
      i = "Use a numerator model without random effects.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_numerator_error"),
    call = call
  )
}

# Refuse a model of `joint_wt_models()` with a random effect. The stacked
# system has no block for one yet.
check_ipw_re_joint <- function(fits, call = rlang::caller_env()) {
  for (position in seq_along(fits)) {
    term <- ipw_re_term_label(fits[[position]])
    if (is.null(term)) {
      next
    }

    abort(
      c(
        "{.fun ipw} does not support a random effect in a model of \\
        {.fun joint_wt_models}.",
        x = "Model {position} has the term {.code {term}}.",
        i = "Fit that model without random effects.",
        i = ipw_re_resample_hint()
      ),
      error_class = ipw_re_error_class("propensity_ipw_re_joint_error"),
      call = call
    )
  }

  invisible(TRUE)
}

# ---- refusals ------------------------------------------------------------------

abort_ipw_re_crossed <- function(first, second, label, role, call) {
  abort(
    c(
      "{.fun ipw} needs the random effects of a {role} to split the data into \\
      independent clusters.",
      x = "{.arg {label}} has random effects for {.code {first}} and \\
      {.code {second}}, and neither is nested in the other.",
      i = "Units that share a level of either factor are dependent, so the \\
      data cannot be divided into independent clusters. Nested factors, such \\
      as wards within hospitals, are supported.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_crossed_error"),
    call = call
  )
}

abort_ipw_re_linked <- function(term, label, role, call) {
  abort(
    c(
      "{.fun ipw} needs the cluster effects of a {role} to be independent \\
      across clusters.",
      x = "The term {.code {term}} of {.arg {label}} ties the effects of \\
      neighboring clusters together.",
      i = "The standard error would have to allow for dependence between \\
      clusters, which {.fun ipw} does not do.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_linked_error"),
    call = call
  )
}

ipw_re_family_header <- function() {
  "{.fun ipw} supports a random effect in a {.val gaussian} model of a \\
  continuous exposure and a {.val binomial} model of a binary exposure."
}

abort_ipw_re_family <- function(family, supported, label, call) {
  quasi <- if (identical(family, "quasibinomial")) {
    " The {.val quasibinomial} family has no likelihood from which to \\
    estimate the variance of the random effect."
  }

  abort(
    c(
      ipw_re_family_header(),
      x = "{.arg {label}} was fit with the {.val {family}} family.",
      i = paste0(
        "Refit {.arg {label}} with {.code family = {supported}()}.",
        quasi
      ),
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_family_error"),
    call = call
  )
}

abort_ipw_re_response <- function(label, call) {
  abort(
    c(
      ipw_re_family_header(),
      x = "The response of {.arg {label}} is not a 0/1 exposure.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_family_error"),
    call = call
  )
}

abort_ipw_re_link <- function(link, family, supported, label, role, call) {
  abort(
    c(
      "{.fun ipw} supports a random effect in a {role} with the \\
      {.val {supported}} link.",
      x = "{.arg {label}} was fit with the {.val {link}} link.",
      i = "Refit {.arg {label}} with \\
      {.code family = {family}(link = \"{supported}\")}.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class(c(
      "propensity_ipw_re_link_error",
      "propensity_ipw_link_error"
    )),
    call = call
  )
}

abort_ipw_re_class <- function(label, role, call) {
  abort(
    c(
      "{.fun ipw} supports a random effect in a binomial {role} fit with \\
      {.fun mgcv::gam}.",
      x = "{.arg {label}} was fit with {.fun mgcv::bam}, which chooses the \\
      variance of the random effect by a different criterion.",
      i = "Refit {.arg {label}} with {.fun mgcv::gam} and \\
      {.code method = \"REML\"}.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_class_error"),
    call = call
  )
}

abort_ipw_re_fixed <- function(term, exposure, group, label, role, call) {
  abort(
    c(
      "{.fun ipw} does not support a logistic {role} with an unpenalized \\
      smooth for each cluster.",
      x = "The term {.code {term}} of {.arg {label}} was fit with \\
      {.code fx = TRUE}.",
      i = "Drop {.code fx = TRUE}, fit the fixed effects with \\
      {.code glm({exposure} ~ ... + factor({group}), family = binomial())}, \\
      or fit the within-cluster model with {.fun within_logit}.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_fixed_error"),
    call = call
  )
}

# `other` is what a default fit has beside a single random intercept, or
# `NULL` for a criterion refused outright.
abort_ipw_re_method <- function(
  method,
  other,
  has_intercept,
  bam,
  label,
  call
) {
  described <- if (is.null(other)) {
    "{.arg {label}} was fit with {.code method = \"{method}\"}."
  } else if (has_intercept) {
    "{.arg {label}} was fit with {.code method = \"{method}\"} and has \\
    {other} beside the random intercept."
  } else {
    "{.arg {label}} was fit with {.code method = \"{method}\"} and has \\
    {other}."
  }

  default <- if (identical(method, "GCV.Cp") && !bam) {
    " {.fun mgcv::gam} uses {.code \"GCV.Cp\"} unless told otherwise."
  }

  abort(
    c(
      "{.fun ipw} does not support the criterion {.arg {label}} was fit with \\
      for this model.",
      x = described,
      i = paste0(
        "Refit {.arg {label}} with {.code method = \"REML\"}.",
        default
      ),
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_method_error"),
    call = call
  )
}

# `resolved` is `FALSE` for a `gamma` the fit's record does not give the value
# of, which is shown as written in the call.
abort_ipw_re_gamma <- function(gamma, resolved, label, call) {
  described <- if (resolved) {
    "{.arg {label}} was fit with {.code gamma = {gamma}}, and {.fun ipw} \\
    supports the criterion only at its default."
  } else {
    "{.arg {label}} was fit with {.code gamma = {gamma}}, whose value \\
    {.fun ipw} cannot read from the fit, and {.fun ipw} supports the \\
    criterion only at its default."
  }

  remedy <- if (resolved) {
    "Refit {.arg {label}} with the default, {.code gamma = 1}."
  } else {
    "Refit {.arg {label}} without {.arg gamma}, or with its value written in \\
    the call, such as {.code gamma = 1}."
  }

  abort(
    c(
      "{.fun ipw} does not support the criterion {.arg {label}} was fit with \\
      for this model.",
      x = described,
      i = remedy,
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_method_error"),
    call = call
  )
}

abort_ipw_re_term <- function(term, label, role, call) {
  abort(
    c(
      "{.fun ipw} reads the random effects of a {role} from the columns of \\
      its data.",
      x = "The term {.code {term}} of {.arg {label}} is written on an \\
      expression rather than a column, and its columns could not be \\
      evaluated.",
      i = "Add the variable to the data as a column, such as \\
      {.code data$id <- factor(data$id)}, and refit {.arg {label}} with that \\
      column in the term.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_term_error"),
    call = call
  )
}
