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

    # With one group every column belongs to it, so a smooth without a
    # grouping factor of its own is shared rather than a term of the group.
    if (reading$local && (groups_smooth || n_groups[[coarsest]] > 1L)) {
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

    # The rows are written for GCV with the scale estimated from the data and
    # for UBRE with the scale known, which is how mgcv chooses between them
    # for these families unless `scale` says otherwise.
    expected <- if (identical(ps_mod$family$family, "binomial")) {
      "UBRE"
    } else {
      "GCV"
    }
    if (!identical(method, expected)) {
      abort_ipw_re_default_scale(ps_mod$scale.estimated, label, call)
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
    return(ipw_re_inferred_cluster(
      group,
      re$group_name,
      label,
      ipw_re_cluster_source(re)
    ))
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
#
# `source` is what the grouping factor is the factor of, as
# `ipw_re_cluster_source()` gives it.
ipw_re_inferred_cluster <- function(
  group,
  group_name,
  label,
  source = "the grouping factor of the random intercept"
) {
  id <- match(group, unique(group))
  n_groups <- length(unique(id))
  if (n_groups < 2L) {
    return(NULL)
  }

  if (!be_quiet()) {
    inform(
      c(
        "Clustering on {.code {group_name}}, {source} in {.arg {label}}.",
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
    correction = ipw_cluster_correction(),
    labels = unique(group),
    name = group_name
  )
}

# What the grouping factor a stack clusters on is the factor of: the random
# intercept for a model whose only cluster term is one, and otherwise the
# random effects, of which it is the coarsest grouping factor when they have
# several.
ipw_re_cluster_source <- function(re) {
  if (!is.null(re$source)) {
    return(re$source)
  }
  terms <- re$terms
  if (length(terms) == 1L && identical(terms[[1]]$kind, "intercept")) {
    return("the grouping factor of the random intercept")
  }
  factors <- unique(lapply(terms, function(term) sort(term$factors)))
  factors <- Filter(Negate(is.null), factors)
  if (length(factors) > 1L) {
    return("the coarsest grouping factor of the random effects")
  }
  "the grouping factor of the random effects"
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
# and a variance chosen by ML, REML, or mgcv's default criterion (GCV for a
# gaussian model, UBRE for a binomial one) or supplied through `sp`. Smooths
# whose columns reach several groups, such as `s(x)`, may sit beside it under
# ML and REML: their smoothing parameters are held at the fit's and their
# coefficients are shared. `fREML`, the criterion of `mgcv::bam()`, is REML
# for a gaussian model, and a binomial `bam()` is refused before this is
# asked. A default fit with other smooths is refused when the criterion is
# read.
ipw_re_scalar <- function(re) {
  if (is.null(re) || length(re$terms) != 1L) {
    return(FALSE)
  }

  term <- re$terms[[1]]
  identical(term$kind, "intercept") &&
    !term$fixed &&
    (is.na(re$criterion) ||
      re$criterion %in% c("REML", "ML", "fREML", "GCV", "UBRE"))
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
# smoothing parameter on the scale of the penalty), the penalty of the shared
# coefficients (`penalty`, from `ipw_re_penalty()`), and the variances
# themselves in the form the root of the criterion is read in:
#
#   sigma2 = (RSS + beta' S beta + lambda sum_j b_j^2) / (n - p - k + r)   REML
#   sigma2 = (RSS + beta' S beta + lambda sum_j b_j^2) / n                 ML
#   tau2   = sigma2 / lambda
#
# with `S` the penalty of the other smooths at the fit's smoothing parameters
# and `r` its rank, both zero for a model with no other smooth. mgcv's `sig2`
# is the first of these, and is not the ML root under ML. When the fit was
# given a scale, `sigma2` is held at that value. When the caller supplied the
# smoothing parameter of the random intercept, both variances are held at the
# fit's, with `held = "fixed"`. The weights depend on the variances only
# through `lambda`, so neither choice can move them.
#
# A shared column that is a combination of the others, such as a column of an
# interaction of two factors with an empty cell, has its coefficient held at
# zero by the fit, so it is not a parameter of the stack and is left out of
# `shared_columns`. `p`, the number of shared columns that remain, can be 0.
# The REML of `mgcv::gam()` and of `bam(method = "REML")` still counts each
# of the `k` aliased columns among the coefficients it integrates out, which
# adds `0.5 k log(sigma2)` to the criterion, so the block records `k` as
# `aliased` for those fits. The fREML of `bam()` does not count them, and ML
# integrates out only the coefficients the penalty reaches, which an aliased
# column is not among, so for those fits `aliased` is 0.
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

  if (identical(re$criterion, "GCV")) {
    return(ipw_re_gcv_block(ps_mod, re, reading, design))
  }

  columns <- reading$columns
  shared <- reading$shared
  dropped <- reading$dropped
  group <- reading$group
  penalty <- reading$penalty
  lambda <- reading$lambda
  coefs <- stats::coef(ps_mod)

  criterion <- if (identical(re$criterion, "fREML")) "REML" else re$criterion
  aliased <- if (identical(re$criterion, "REML")) length(dropped) else 0L
  y <- as.double(ps_mod$y)
  offset <- ipw_re_fit_offset(ps_mod)
  n <- length(y)
  p <- length(shared)

  scale_fixed <- !isTRUE(ps_mod$scale.estimated)
  b <- coefs[columns]
  beta <- coefs[shared]
  penalized_rss <- sum((y - as.double(ps_mod$fitted.values))^2) +
    ipw_re_penalty_value(penalty, beta) +
    lambda * sum(b^2)
  sigma2 <- if (scale_fixed) {
    as.double(ps_mod$scale)
  } else if (is.na(criterion)) {
    as.double(ps_mod$sig2)
  } else if (identical(criterion, "REML")) {
    penalized_rss / (n - p - aliased + penalty$rank)
  } else {
    penalized_rss / n
  }
  tau2 <- sigma2 / lambda

  stats <- ipw_re_gaussian_stats(
    design[, shared, drop = FALSE],
    y - offset,
    group,
    aliased,
    penalty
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
    penalty = penalty,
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
# the conditioning of the shared columns, the smoothing parameter of the
# random intercept on the scale of its penalty (`lambda`), and the penalty of
# the shared columns (`penalty`, see `ipw_re_penalty()`). `refusal` is
# `"groups"`, `"rank"`, or `"conditioning"` for a fit refused for those
# reasons, as `ipw_re_gaussian_block()` describes, and `NULL` otherwise.
#
# A column of a smooth beside the random intercept that is not identified by
# the design alone can be identified by the smooth's penalty, as in the fit,
# so the columns are read with the penalty appended to the design, and their
# conditioning is that of the cross-product with the penalty added. A model
# with no other smooth has no penalty, and both are read from the design
# alone. For a fit refused for its conditioning, `smoothing` is whether the
# size of the smoothing parameters is taken as the likely cause: whether the
# conditioning is above the floor with each smoothing parameter capped, as
# `ipw_re_penalty()` describes.
#
# For a fit whose cluster terms are blocks, `columns` are the columns of every
# cluster term and `group` the cluster of each row, which are read from the
# random intercept otherwise.
ipw_re_columns <- function(ps_mod, re, design, columns = NULL, group = NULL) {
  if (is.null(columns)) {
    term <- re$terms[[1]]
    columns <- term$first:term$last
  }
  coefs <- stats::coef(ps_mod)
  candidates <- setdiff(seq_len(ncol(design)), columns)
  penalty <- ipw_re_penalty(ps_mod, candidates, design)
  zero <- ipw_re_held_zero(
    design[, candidates, drop = FALSE],
    coefs[candidates]
  )
  identified <- ipw_re_identified(
    design[, candidates, drop = FALSE],
    zero,
    penalty$root
  )
  shared <- candidates[identified]
  penalty <- ipw_re_penalty_subset(penalty, identified)
  dropped <- setdiff(candidates, shared)
  unidentified <- names(coefs)[dropped[!zero[match(dropped, candidates)]]]

  if (is.null(group)) {
    group <- ipw_re_design_group(design, columns)
  }
  conditioning <- ipw_re_design_rcond(
    design[, shared, drop = FALSE],
    penalty$S
  )
  refusal <- if (length(unique(group)) < 2L) {
    "groups"
  } else if (length(unidentified) > 0L) {
    "rank"
  } else if (conditioning < ipw_re_rcond_floor) {
    "conditioning"
  }
  smoothing <- identical(refusal, "conditioning") &&
    penalty$rank > 0L &&
    ipw_re_design_rcond(design[, shared, drop = FALSE], penalty$capped) >=
      ipw_re_rcond_floor

  list(
    columns = columns,
    shared = shared,
    dropped = dropped,
    unidentified = unidentified,
    group = group,
    conditioning = conditioning,
    smoothing = smoothing,
    lambda = penalty$lambda,
    penalty = penalty,
    refusal = refusal
  )
}

# The relative size below which an eigenvalue of a penalty is read as zero
# when its rank and its range are found. The penalties are scaled to a largest
# entry of one first, so this compares eigenvalues of matrices of one size
# whatever their smoothing parameters. The smallest nonzero eigenvalue of such
# a penalty was between 4e-5 and 2e-3 of its largest for thin plate,
# cubic, and P-spline bases of up to 40 columns and for tensor products, and
# the null space of a thin plate basis sits near 1e-30.
ipw_re_rank_tolerance <- 1e-10

# The penalty of the smooths beside the random intercept, read over the
# columns `candidates` of the design: `S`, each penalty scaled by its
# smoothing parameter as the fit has it; `root`, a matrix `E` with
# `E' E = S`, appended to the design to add the penalty; `rank`, the rank of
# `S`; and `range`, an orthonormal basis of the columns of `S`. `lambda` is
# the random intercept's own smoothing parameter on the scale of its penalty.
#
# The rank and the range are read from the penalties scaled to a largest entry
# of one rather than from `S`, whose smoothing parameters can differ by many
# orders of magnitude between smooths. A penalty with a smoothing parameter of
# zero is itself zero and is left out. A model with no other smooth has a
# penalty of zero, of rank 0.
#
# `capped` is `S` with each smoothing parameter capped at the ratio of the
# trace of the cross-product of its smooth's columns in `design` to the trace
# of its penalty. At the cap, the penalty is no larger than the information
# about those columns in the data. The advice of a refusal for conditioning
# is chosen from the conditioning read with the capped penalty: below the
# floor, the advice is about the design; at or above it, about the size of
# the smoothing parameters. Columns identified by a penalty at the fit are
# identified by it at the cap too, so a design identified only by the penalty
# is read as it is in the fit. The rule relies on the columns of each smooth
# being of similar size: with one column far larger than the others of its
# smooth, the cap is higher, and the capped reading can be below the floor
# although the design is not the cause. Under the rule, the advice was as
# expected for the cases in the tests, a design near the floor, columns of
# unequal scales, several smooths, and binomial fits. Only the advice depends
# on the rule. The refusal and the reading it reports do not.
ipw_re_penalty <- function(ps_mod, candidates, design) {
  smoothing <- ipw_gam_smoothing_parameters(ps_mod)
  full <- ipw_gam_penalty(ps_mod, smoothing)
  term_columns <- setdiff(seq_len(ncol(full)), candidates)
  lambda <- full[term_columns[[1]], term_columns[[1]]]

  pattern <- matrix(0, ncol(full), ncol(full))
  capped <- pattern
  k <- 0L
  for (smooth in ps_mod$smooth) {
    idx <- smooth$first.para:smooth$last.para
    for (S in smooth$S) {
      k <- k + 1L
      S <- as.matrix(S)
      size <- max(abs(S))
      if (smoothing[[k]] > 0 && size > 0) {
        pattern[idx, idx] <- pattern[idx, idx] + S / size
        cap <- sum(design[, idx]^2) / sum(diag(S))
        capped[idx, idx] <- capped[idx, idx] + min(smoothing[[k]], cap) * S
      }
    }
  }

  S <- full[candidates, candidates, drop = FALSE]
  root <- matrix(0, 0L, length(candidates))
  if (any(S != 0)) {
    decomposition <- eigen(S, symmetric = TRUE)
    root <- sqrt(pmax(decomposition$values, 0)) * t(decomposition$vectors)
  }

  list(
    lambda = lambda,
    S = S,
    root = root,
    pattern = pattern[candidates, candidates, drop = FALSE],
    capped = capped[candidates, candidates, drop = FALSE]
  )
}

# The penalty of `ipw_re_penalty()` restricted to the shared columns at the
# positions `keep`, with its rank and range read there.
ipw_re_penalty_subset <- function(penalty, keep) {
  S <- penalty$S[keep, keep, drop = FALSE]
  pattern <- penalty$pattern[keep, keep, drop = FALSE]
  range <- matrix(0, length(keep), 0L)
  if (any(pattern != 0)) {
    decomposition <- eigen(pattern, symmetric = TRUE)
    values <- decomposition$values
    range <- decomposition$vectors[,
      values > ipw_re_rank_tolerance * max(values),
      drop = FALSE
    ]
  }

  list(
    lambda = penalty$lambda,
    S = S,
    root = penalty$root[, keep, drop = FALSE],
    rank = ncol(range),
    range = range,
    capped = penalty$capped[keep, keep, drop = FALSE]
  )
}

# The penalty `beta' S beta` of the shared coefficients `beta`.
ipw_re_penalty_value <- function(penalty, beta) {
  if (penalty$rank == 0L) {
    return(0)
  }
  sum(beta * as.vector(penalty$S %*% beta))
}

# The penalty of a model whose shared columns carry none, for the statistics
# of a model built without one.
ipw_re_no_penalty <- function(p) {
  list(
    lambda = NA_real_,
    S = matrix(0, p, p),
    root = matrix(0, 0L, p),
    rank = 0L,
    range = matrix(0, p, 0L)
  )
}

# The matrix the remainder of a criterion's variance rows is traced against,
# given the information of the shared coefficients with the penalty added,
# `Hs`. REML integrates every shared coefficient out, so the matrix is the
# inverse of `Hs`. ML integrates out only the coefficients the penalty
# reaches, so it is `Q (Q' Hs Q)^-1 Q'`, with `Q` an orthonormal basis of the
# range of the penalty. Under ML with no penalty nothing is integrated out,
# and the result is `NULL`, for a remainder of zero.
ipw_re_remainder_matrix <- function(Hs, penalty, reml) {
  if (ncol(Hs) == 0L) {
    return(NULL)
  }
  if (reml) {
    return(ipw_re_solve(Hs))
  }
  Q <- penalty$range
  if (ncol(Q) == 0L) {
    return(NULL)
  }
  Q %*% ipw_re_solve(crossprod(Q, Hs %*% Q), t(Q))
}

# The block of a fit refused for what `ipw_re_columns()` read, which records
# what the refusal names. `penalized` is whether the conditioning was read
# with the penalty of another smooth added, and `smoothing` whether that
# penalty is taken as the likely reason it is below the floor.
ipw_re_refused <- function(re, reading) {
  re[c(
    "refusal",
    "intercept_columns",
    "shared_columns",
    "unidentified",
    "conditioning",
    "conditioning_floor",
    "penalized",
    "smoothing"
  )] <- list(
    reading$refusal,
    reading$columns,
    reading$shared,
    reading$unidentified,
    reading$conditioning,
    ipw_re_rcond_floor,
    reading$penalty$rank > 0L,
    reading$smoothing
  )
  re
}

# Whether the fit holds each shared coefficient at zero. `gam()` sets the
# coefficient of an aliased parametric column to exactly zero, but when the
# column it duplicates belongs to a smooth, as the linear column of `s(x)`
# duplicates `x`, the coefficient it drops is the smooth's, and it comes back
# from the smooth's reparameterization within rounding of zero: about 1e-22 of
# the size of the linear predictor in the fits checked. A coefficient is read
# as held at zero when what its column adds to the linear predictor is at most
# `ipw_re_zero_tolerance` of the linear predictor's size. This only decides
# which column of a dependent set is dropped and whether that set is refused:
# `qr()` alone decides whether a column is dependent.
ipw_re_held_zero <- function(X, coefs) {
  if (ncol(X) == 0L) {
    return(logical(0))
  }
  coefs <- as.double(coefs)
  size <- sqrt(sum(as.vector(X %*% coefs)^2))
  sqrt(colSums(X^2)) * abs(coefs) <= ipw_re_zero_tolerance * size
}

ipw_re_zero_tolerance <- 1e-10

# The shared columns of a design that the fit identifies, as positions among
# them. A column that is a combination of the columns before it is dropped,
# with the columns whose coefficient the fit holds at zero (`zero`) placed
# last, so that the column dropped is the one the fit gave no coefficient.
# `root` is the penalty of the columns in the form `ipw_re_penalty()` gives
# it, appended below the design, so a column the penalty identifies is kept.
ipw_re_identified <- function(X, zero, root = matrix(0, 0L, ncol(X))) {
  if (ncol(X) == 0L) {
    return(integer(0))
  }

  placed <- order(zero)
  decomposition <- qr(rbind(X, root)[, placed, drop = FALSE])
  sort(placed[decomposition$pivot[seq_len(decomposition$rank)]])
}

# The reciprocal condition number of the cross-product of a shared design
# with its penalty `S` added, with each column scaled to unit length, which is
# how far the design is from one whose columns depend on one another,
# whatever their units. A design with no column is as far as can be, 1.
ipw_re_design_rcond <- function(X, S = 0) {
  if (ncol(X) == 0L) {
    return(1)
  }
  ipw_re_balanced_rcond(crossprod(X) + S)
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
# double precision. With other smooths beside the random intercept, the
# cross-product has their penalty added. For cubic regression, P-spline, and
# tensor product bases, its conditioning falls in proportion to the smoothing
# parameter once the penalty is most of it, so a smooth estimated as nearly a
# straight line, whose smoothing parameter is very large, can be below the
# floor. For an `s()` smooth with a thin plate basis it is bounded however
# large the smoothing parameter is, but not for a tensor product of thin plate
# marginals, for which it falls in the same way. For a basis with shrinkage,
# such as `bs = "cs"`, whose penalty has full rank, it is bounded for `s()`
# and for tensor products alike.
ipw_re_rcond_floor <- 1e-8

# `solve(A, b)` for a symmetric positive definite `A`, with its rows and
# columns scaled to a unit diagonal first, so that a design whose columns are
# far from zero, such as an income in cents beside a calendar year, is
# inverted as precisely as the same design in other units. Without `b`, the
# inverse of `A`.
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
# group, the cross-product of `X`, the number of aliased columns a REML
# criterion counts (see `ipw_re_gaussian_block()`), and the penalty of the
# shared coefficients from the smooths beside the random intercept (see
# `ipw_re_penalty()`), which is zero without them.
ipw_re_gaussian_stats <- function(
  X,
  a,
  group,
  aliased = 0L,
  penalty = ipw_re_no_penalty(ncol(X))
) {
  list(
    X = X,
    a = a,
    group = group,
    aliased = aliased,
    penalty = penalty,
    n_j = tabulate(group),
    X1 = rowsum(X, group, reorder = TRUE),
    XtX = crossprod(X)
  )
}

# The score of each group's marginal log-likelihood in `(beta, tau2, sigma2)`,
# one row per group, with each group's marginal covariance
# `V_j = sigma2 I + tau2 1 1'` inverted in closed form. The variance rows gain
# the group's share of the derivative of `-0.5 log |H_s|` over the
# coefficients the criterion integrates out, where
# `H_s = sum_j X_j' V_j^-1 X_j + S / sigma2` and `S` is the penalty of the
# smooths beside the random intercept:
#
#   R_j[tau2]   = 0.5 x_j+' P x_j+ / d_j^2
#   R_j[sigma2] = 0.5 tr(P C_j) / sigma2^2
#                 - 0.5 tau2 (d_j + sigma2) / (sigma2^2 d_j^2) x_j+' P x_j+
#
# with `d_j = sigma2 + n_j tau2`, `x_j+` the column sums of the group's design,
# `C_j` its cross-product, and `P` the matrix of
# `ipw_re_remainder_matrix()`: the inverse of `H_s` under REML, and its
# inverse over the range of `S` under ML. `H_s` depends on every group, so a
# group's share is not a function of its own data alone, but each share is
# O(1 / G) and the shares total O(1) against a score of O(G).
#
# With the penalty, `S beta / sigma2` is subtracted from the summed
# coefficient rows, and
#
#   beta' S beta / (2 sigma2^2) - rank(S) / (2 sigma2) + 0.5 tr(P S) / sigma2^2
#
# is added to the summed residual variance row. None of these belongs to a
# group, and each is O(1) against rows of O(G), so they are spread evenly over
# the units, as the penalty of the penalized routes is, and a group's share is
# `n_j / n` of each.
#
# `blup` is each group's predicted intercept at these parameters, the share
# `tau2 / d_j` of its summed residual.
#
# `criterion` is `"REML"`, `"ML"`, or `NA`, under which every term of the
# variance rows that comes from the criterion rather than from the marginal
# likelihood is left out, for a caller that reads only the coefficient rows or
# the predicted intercepts. A model with no shared column has no coefficients to
# integrate out, so its criterion has no remainder. Each aliased column a REML
# criterion counts adds `0.5 / sigma2` to the summed residual variance row,
# which is spread evenly over the units in the same way.
ipw_re_gaussian_scores <- function(stats, beta, tau2, sigma2, criterion) {
  X <- stats$X
  group <- stats$group
  n_j <- stats$n_j
  X1 <- stats$X1
  penalty <- stats$penalty
  share <- n_j / sum(n_j)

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

  penalized <- penalty$rank > 0L
  if (penalized) {
    S_beta <- as.vector(penalty$S %*% beta)
    s_beta <- s_beta - outer(share, S_beta) / sigma2
  }

  if (is.na(criterion)) {
    return(list(rows = cbind(s_beta, s_tau2, s_sigma2), blup = shrink * S1))
  }

  reml <- identical(criterion, "REML")
  P <- NULL
  if (p > 0L) {
    H <- (stats$XtX - crossprod(X1, shrink * X1) + penalty$S) / sigma2
    P <- ipw_re_remainder_matrix(H, penalty, reml)
  }
  if (!is.null(P)) {
    q <- rowSums((X1 %*% P) * X1)
    t_j <- as.vector(rowsum(rowSums((X %*% P) * X), group, reorder = TRUE))
    s_tau2 <- s_tau2 + 0.5 * q / d^2
    s_sigma2 <- s_sigma2 +
      0.5 * t_j / sigma2^2 -
      0.5 * tau2 * (d + sigma2) / (sigma2^2 * d^2) * q
  }
  if (penalized) {
    s_sigma2 <- s_sigma2 +
      share *
        (sum(beta * S_beta) /
          (2 * sigma2^2) -
          penalty$rank / (2 * sigma2) +
          0.5 * sum(P * penalty$S) / sigma2^2)
  }
  if (reml && stats$aliased > 0L) {
    s_sigma2 <- s_sigma2 + 0.5 * stats$aliased / sigma2 * share
  }

  list(rows = cbind(s_beta, s_tau2, s_sigma2), blup = shrink * S1)
}

# The penalized generalized least squares coefficients at given variances,
# which are the root of the coefficient rows of `ipw_re_gaussian_scores()`.
ipw_re_gaussian_gls <- function(stats, tau2, sigma2) {
  if (ncol(stats$X) == 0L) {
    return(numeric(0))
  }

  shrink <- tau2 / (sigma2 + stats$n_j * tau2)
  S_a <- as.vector(rowsum(stats$a, stats$group, reorder = TRUE))
  lhs <- stats$XtX - crossprod(stats$X1, shrink * stats$X1) + stats$penalty$S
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
#   without the random intercept is fit by least squares, penalized by the
#   other smooths at their fitted smoothing parameters, and the variance row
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
  penalty <- stats$penalty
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
    rows <- ipw_re_gaussian_scores(stats, b, vv[[1]], vv[[2]], criterion)$rows
    colSums(rows)[p + seq_along(v)]
  }
  fitted <- function(b, tau2, sigma2) {
    blup <- ipw_re_gaussian_scores(stats, b, tau2, sigma2, NA)$blup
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

  b0 <- numeric(0)
  if (p > 0L) {
    augmented <- qr(rbind(X, penalty$root))
    b0 <- as.vector(qr.coef(augmented, c(stats$a, numeric(nrow(penalty$root)))))
  }
  rss <- sum((stats$a - X %*% b0)^2) + ipw_re_penalty_value(penalty, b0)
  s2 <- if (scale_fixed) {
    sigma2
  } else if (reml) {
    rss / (n - p - stats$aliased + penalty$rank)
  } else {
    rss / n
  }
  at_zero <- colSums(
    ipw_re_gaussian_scores(stats, b0, 0, s2, criterion)$rows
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
    block$aliased,
    block$penalty
  )
  p <- ncol(X)
  n_j <- stats$n_j
  estimated <- is.na(block$held)
  criterion <- if (estimated) block$criterion else NA_character_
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
        criterion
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
        NA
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
#
# `local` is whether the cluster terms are blocks (see
# `ipw_re_local_terms()`), whose groups are those of the coarsest grouping
# factor.
ipw_re_groups_reason <- function(local = FALSE) {
  remedy <- if (local) {
    "The groups of the coarsest grouping factor of the random effects are the \\
    independent clusters of the standard errors, and with a single cluster \\
    there is no variation between clusters to estimate a variance from. Fit \\
    {.arg {entry$label}} without the random effects of \\
    {.code {entry$re$group_name}}."
  } else {
    "The groups of a random intercept are the independent clusters of the \\
    standard errors, and with a single cluster there is no variation between \\
    clusters to estimate a variance from. Fit {.arg {entry$label}} without \\
    the random intercept."
  }
  c(
    "{.fun ipw} needs at least two groups of {.code {entry$re$group_name}} \\
    in {.arg {entry$label}}.",
    x = "Every unit {.arg {entry$label}} was fit to is in the same group of \\
    {.code {entry$re$group_name}}.",
    i = remedy,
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
# `check_ipw_continuous_model()` raises it. `penalized` is whether the
# conditioning was read with the penalty of the other smooths added, and
# `smoothing` whether the conditioning is above the floor with each smoothing
# parameter capped, as `ipw_re_penalty()` describes, so that the likely cause
# is a smooth with a very large smoothing parameter.
ipw_re_conditioning_reason <- function(penalized = FALSE, smoothing = FALSE) {
  product <- if (isTRUE(penalized)) {
    "their cross-product with the penalty of the other smooths added"
  } else {
    "their cross-product"
  }
  reason <- c(
    "The columns of {.arg {entry$label}} outside its random intercept are too \\
    close to a combination of one another for {.fun ipw} to compute \\
    standard errors.",
    x = paste0(
      "Scaled to unit length, ",
      product,
      " has a reciprocal condition number of ",
      "{signif(entry$re$conditioning, 2)}. {.fun ipw} needs at least ",
      "{entry$re$conditioning_floor}."
    )
  )
  if (isTRUE(smoothing)) {
    return(c(
      reason,
      i = "The likely cause is a smooth estimated as nearly a straight line. \\
      It has a very large smoothing parameter, and the cross-product is then \\
      mostly its penalty. With a smaller smoothing parameter the columns are \\
      far enough from a combination of one another.",
      i = "Refit {.arg {entry$label}} with that term written as a linear \\
      term, or with {.code bs = \"cs\"} for it, for which the conditioning \\
      is bounded however large the smoothing parameter is."
    ))
  }
  c(
    reason,
    i = "A covariate whose values are far from zero and close together, such \\
    as a calendar year, is close to a multiple of the intercept, and its raw \\
    powers are close to combinations of one another. Center the covariate \\
    before using it or taking its powers, or use {.fn poly}.",
    i = "A column that nearly duplicates another, or a combination of \\
    others, is refused for the same reason. Refit {.arg {entry$label}} \\
    without it."
  )
}

# The warning for the variances of a block `re` held at the boundary, if any.
warn_ipw_re_held <- function(re, label = "wt_mod", call = rlang::caller_env()) {
  boundary <- re$held %in% "boundary"
  if (!any(boundary)) {
    return(invisible(FALSE))
  }
  if (identical(re$end, "unshrunk")) {
    warn_ipw_re_unshrunk(re$group_name, label, call)
    return(invisible(TRUE))
  }
  terms <- if (identical(re$route, "local")) names(re$held)[boundary]
  warn_ipw_re_boundary(label, terms, call)
  invisible(TRUE)
}

# The warning for a variance held at the boundary. `terms` holds the names of
# the variance parameters held there for a fit whose cluster terms are
# blocks, as mgcv names their smoothing parameters, and is `NULL` for a random
# intercept.
warn_ipw_re_boundary <- function(
  label = "wt_mod",
  terms = NULL,
  call = rlang::caller_env()
) {
  if (is.null(terms)) {
    message <- c(
      "The variance of the random intercept in {.arg {label}} is estimated at \\
      or near zero.",
      i = "The standard errors are computed as if it were known.",
      i = "The predicted intercepts are close to zero, so the weights are \\
      close to those of the same model without the random intercept."
    )
  } else {
    n_terms <- length(terms)
    message <- c(
      "The {cli::qty(n_terms)}variance{?s} of {.code {terms}} in \\
      {.arg {label}} {?is/are} estimated at or near zero.",
      i = "The standard errors are computed as if {cli::qty(n_terms)}\\
      {?it were/they were} known.",
      i = "The predicted effects of {cli::qty(n_terms)}{?that term are/those \\
      terms are} close to zero, so the weights are close to those of the same \\
      model without {?it/them}."
    )
  }
  warn(
    message,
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
#
# For a fit whose cluster terms are blocks, `local` holds the labels of those
# terms, which are left out of the within-cluster model, and the warning is
# given unless every variance is held at the boundary.
check_ipw_re_shrinkage <- function(
  record,
  ps_mod,
  route,
  label = "wt_mod",
  local = NULL,
  call = rlang::caller_env()
) {
  if (all(record$held %in% "boundary")) {
    return(invisible(FALSE))
  }
  if (!isTRUE(record$share < ipw_re_shrinkage_threshold)) {
    return(invisible(FALSE))
  }

  if (is.null(local)) {
    fixed <- ipw_re_fixed_formula(ps_mod, record$group)
    smooth <- length(ps_mod$smooth) > 1L
  } else {
    within <- ipw_re_local_formula(ps_mod, local)
    fixed <- within$formula
    smooth <- within$smooth
  }

  # `within_logit()` takes parametric terms only and refuses a term constant
  # within every group, so the model suggested for a binary exposure is
  # written without either, and the message says what was left out.
  constant <- character(0)
  if (identical(route, "binary")) {
    constant <- ipw_re_group_constant_terms(ps_mod, record$group)
    fixed <- ipw_re_within_terms(
      ps_mod,
      function(spec) "",
      drop = constant,
      drop_unread = TRUE
    )$formula
  }

  warn_ipw_re_shrinkage(
    record$share,
    record$group,
    fixed,
    route = route,
    smooth = smooth,
    block = !is.null(local),
    constant = constant,
    label = label,
    call = call
  )
  invisible(TRUE)
}

# The parametric terms of a fitted `gam` whose columns are constant within
# every group of `group` that has both exposure levels, the ones a
# within-cluster model has no coefficient for. None are found where the fit
# keeps no frame holding `group`.
ipw_re_group_constant_terms <- function(ps_mod, group) {
  frame <- ps_mod$model
  pterms <- ps_mod$pterms
  if (
    !is.data.frame(frame) ||
      !group %in% names(frame) ||
      is.null(pterms) ||
      length(ps_mod$y) != nrow(frame)
  ) {
    return(character(0))
  }
  labels <- attr(pterms, "term.labels")
  if (length(labels) == 0L) {
    return(character(0))
  }
  X <- tryCatch(
    stats::model.matrix(pterms, frame, contrasts.arg = ps_mod$contrasts),
    error = function(e) NULL
  )
  if (is.null(X)) {
    return(character(0))
  }

  id <- match(frame[[group]], unique(frame[[group]]))
  treated <- as.vector(rowsum(ps_mod$y, id, reorder = TRUE))
  informative <- (treated > 0 & treated < tabulate(id))[id]
  if (!any(informative)) {
    return(character(0))
  }
  constant <- within_cluster_constant(
    X[informative, , drop = FALSE],
    id[informative]
  )
  assign <- attr(X, "assign")
  is_constant <- vapply(
    seq_along(labels),
    function(k) any(assign == k) && all(constant[assign == k]),
    logical(1)
  )
  labels[is_constant]
}

# The formula of a model with its random intercept on `group` left out, from
# which the within-cluster model is written: the parametric terms, any other
# smooth, and any offset, as they are written in the formula, with `1` when
# no term is left and `- 1` or `0` for a model without an intercept. A term is
# the random intercept when it is a call to `s()` that gives a random-effect
# smooth of the grouping factor alone. Only calls to the smooth constructors
# are evaluated, so no parametric term is computed again.
ipw_re_fixed_formula <- function(ps_mod, group) {
  ipw_re_within_terms(ps_mod, function(spec) {
    if (
      inherits(spec, "re.smooth.spec") &&
        identical(spec$by, "NA") &&
        identical(paste(spec$term, collapse = ":"), group)
    ) {
      ""
    }
  })$formula
}

# The formula of a model with its cluster terms left out, for a fit whose
# cluster terms are blocks: each term whose fitted smooths have labels among
# `local` is left out, except that a factor-smooth is replaced by a smooth of
# its covariates alone, such as `s(x)` for `s(x, g, bs = "fs")`, so that the
# within-cluster model has the shape the factor-smooth gives every cluster.
# `smooth` is whether a smooth is left, in which case the within-cluster
# model of a dose is fit with `mgcv::gam()`.
ipw_re_local_formula <- function(ps_mod, local) {
  fitted <- ps_mod$smooth
  ipw_re_within_terms(ps_mod, function(spec) {
    from_spec <- Filter(function(s) ipw_re_smooth_of_spec(s, spec), fitted)
    labels <- vapply(from_spec, function(s) s$label, character(1))
    if (!any(labels %in% local)) {
      return(NULL)
    }
    smooth <- from_spec[[1]]
    if (!inherits(smooth, "fs.interaction")) {
      return("")
    }
    paste0(
      "s(",
      paste(setdiff(smooth$term, smooth$fterm), collapse = ", "),
      ")"
    )
  })
}

# Whether the fitted smooth `smooth` was built from the term specification
# `spec`. mgcv labels a fitted smooth with the label of its specification,
# followed, for a term with a `by` variable, by a colon and the name of that
# variable, and for a factor `by` by the level as well.
ipw_re_smooth_of_spec <- function(smooth, spec) {
  if (identical(spec$by, "NA")) {
    return(identical(smooth$label, spec$label))
  }
  level <- if (is.null(smooth$by.level)) "" else smooth$by.level
  identical(smooth$label, paste0(spec$label, ":", spec$by, level))
}

# The formula of a model with some of its smooth terms replaced, from which
# the within-cluster model is written, as `ipw_re_fixed_formula()` describes.
# `replace(spec)` is given the specification of each smooth term and returns
# `NULL` to keep the term, `""` to leave it out, or the term to write in its
# place. `smooth` is whether a smooth term is left. The parametric terms named
# in `drop` are left out, and with `drop_unread`, so is a smooth term whose
# specification cannot be read.
ipw_re_within_terms <- function(
  ps_mod,
  replace,
  drop = character(0),
  drop_unread = FALSE
) {
  formula <- stats::formula(ps_mod)
  model_terms <- stats::terms(formula)
  env <- environment(formula)
  if (is.null(env)) {
    env <- globalenv()
  }
  constructors <- c("s", "te", "ti", "t2")
  smooths <- new.env(parent = env)
  for (fn in constructors) {
    assign(fn, getExportedValue("mgcv", fn), envir = smooths)
  }

  labels <- attr(model_terms, "term.labels")
  is_smooth <- logical(length(labels))
  written <- labels
  for (i in seq_along(labels)) {
    call <- str2lang(labels[[i]])
    if (!ipw_re_is_smooth_call(call, constructors)) {
      if (labels[[i]] %in% drop) {
        written[[i]] <- ""
      }
      next
    }
    is_smooth[[i]] <- TRUE
    spec <- tryCatch(eval(call, smooths), error = function(e) NULL)
    if (is.null(spec)) {
      if (drop_unread) {
        written[[i]] <- ""
      }
      next
    }
    replacement <- replace(spec)
    if (!is.null(replacement)) {
      written[[i]] <- replacement
    }
  }
  left <- nzchar(written)

  offsets <- attr(model_terms, "offset")
  offset_calls <- vapply(
    as.list(attr(model_terms, "variables"))[offsets + 1L],
    deparse1,
    character(1)
  )
  kept <- c(written[left], offset_calls)
  has_intercept <- attr(model_terms, "intercept") == 1L
  rhs <- if (length(kept) == 0L) {
    if (has_intercept) "1" else "0"
  } else if (has_intercept) {
    paste(kept, collapse = " + ")
  } else {
    paste(paste(kept, collapse = " + "), "- 1")
  }

  response <- attr(model_terms, "response")
  lhs <- if (response > 0L) {
    deparse1(as.list(attr(model_terms, "variables"))[[response + 1L]])
  } else {
    ""
  }
  list(
    formula = paste(lhs, "~", rhs),
    smooth = any(is_smooth[left])
  )
}

# Whether `call` is a call to one of the smooth constructors `fns`, written
# alone or with the `mgcv::` prefix.
ipw_re_is_smooth_call <- function(call, fns) {
  if (!is.call(call)) {
    return(FALSE)
  }
  fn <- call[[1]]
  if (is.name(fn)) {
    return(as.character(fn) %in% fns)
  }
  is.call(fn) &&
    identical(fn[[1]], quote(`::`)) &&
    identical(as.character(fn[[2]]), "mgcv") &&
    as.character(fn[[3]]) %in% fns
}

# The warning itself. `fixed` is the formula of the model without its random
# intercept, from which the within-cluster model is written, and `smooth` is
# whether it has a smooth, in which case the within-cluster model of a dose is
# fit with `mgcv::gam()` rather than `lm()`. With `block`, the cluster terms
# are more than a random intercept, and the warning is about their random
# effects as a whole, without naming any term. For a binary exposure, `fixed`
# holds the parametric terms alone, and `constant` names the terms left out of
# it for being constant within every group; the message says why each smooth
# and each such term is missing.
warn_ipw_re_shrinkage <- function(
  share,
  group,
  fixed,
  route,
  smooth = FALSE,
  block = FALSE,
  constant = character(0),
  label = "wt_mod",
  call = rlang::caller_env()
) {
  subject <- if (block) "random effects" else "intercepts"
  # Rounded to 8 places first, so that a share at a whole percentage is not
  # pushed up by rounding error.
  kept <- ceiling(round(100 * share, 8))
  remains <- 100 - kept
  binary <- identical(route, "binary")
  remedy <- if (binary) {
    within <- paste0("within_logit(", fixed, ", cluster = ", group, ")")
    "To remove it, fit the within-cluster model: {.code {within}}."
  } else {
    fitter <- if (smooth) "mgcv::gam(" else "lm("
    within <- paste0(fitter, fixed, " + factor(", group, "))")
    "To remove it, fit the within-cluster model: {.code {within}} with \\
    {.code .cluster = {group}}."
  }

  warn(
    c(
      "The {subject} of {.arg {label}} for the groups of {.code {group}} \\
      are shrunk toward their average, so confounding by {.code {group}} is \\
      only partly removed.",
      i = "On average {kept}% of a group's departure from the average is \\
      kept, so {remains}% or more of such confounding remains, however many \\
      groups there are.",
      i = remedy,
      i = if (binary && smooth) {
        "{.fun within_logit} takes parametric terms only, so the smooth \\
        terms of {.arg {label}} are left out of it. Write them as parametric \\
        terms, such as polynomials, to keep them."
      },
      i = if (binary && length(constant) > 0L) {
        "{.var {constant}} {cli::qty(constant)}{?has/have} the same value for \\
        every unit of a group, so the within-cluster model holds \\
        {?it/them} fixed and leaves {?it/them} out."
      },
      i = "This is expected unless groups are large. If {.code {group}} is \\
      not a confounder, the bias that remains is small. See \\
      {.help propensity::ipw.glm} for how to silence this warning."
    ),
    warning_class = "propensity_ipw_re_shrinkage_warning",
    call = call
  )
}

# The shrinkage share of a logistic fit with a single random intercept, with
# or without other smooths beside it, read at the fit and averaged over the
# rows it was fit to, or `NULL` for any other fit. The robust diagnostic
# stacks nothing about the model, so this is the share it warns from. `terms`
# is the fit's structure from `ipw_cluster_terms()`. Each group keeps
# `tau2 W_j / (tau2 W_j + 1)` of its summed residual, with `W_j` the group's
# summed binomial variance at the fit's predicted intercepts, as on the
# stacked route.
#
# A fit whose cluster terms are blocks has its share read by
# `ipw_re_binary_local_fit_share()`.
ipw_re_binary_fit_share <- function(ps_mod, terms) {
  if (is.null(terms)) {
    return(NULL)
  }
  if (!is.null(ipw_re_local_labels(ps_mod, terms))) {
    return(ipw_re_binary_local_fit_share(ps_mod, terms))
  }
  if (length(terms$terms) != 1L) {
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
  if (is.null(smoothing) || length(e) != length(group)) {
    return(NULL)
  }
  prior <- ps_mod$prior.weights
  if (length(prior) != length(e)) {
    prior <- 1
  }

  penalty <- ipw_gam_penalty(ps_mod, smoothing)
  tau2 <- 1 / penalty[term$first, term$first]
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
#
# A fit chosen by GCV or UBRE is stacked in its smoothing parameter, so its
# variance is read through `fns$variance()`, with the standard error by the
# delta method. `ps_vcov` then has to hold the helpers, whose covariance with
# the smoothing parameter the variance of a GCV fit reads.
ipw_re_record <- function(block, fns, ps_theta, ps_vcov) {
  if (identical(block$route, "local")) {
    return(ipw_re_local_record(block, fns, ps_theta, ps_vcov))
  }
  held <- !is.na(block$held)
  smoothing <- !is.null(fns$variance)
  th <- ps_theta[seq_len(fns$n_par)]
  variance <- if (held) {
    block$variance_fit
  } else if (smoothing) {
    fns$variance(th)$value
  } else {
    ps_theta[["re_var"]]
  }
  std_error <- if (held) {
    NA_real_
  } else if (smoothing) {
    gradient <- fns$variance(th)$gradient
    position <- seq_len(fns$n_par)
    sqrt(sum(gradient * (ps_vcov[position, position] %*% gradient)))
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

  if (!is.null(fns$share) && is.null(fns$residual_variance)) {
    return(c(
      record,
      list(
        criterion = block$criterion,
        held = block$held,
        share = fns$share(th)
      )
    ))
  }

  residual_variance <- if (held || block$scale_fixed) {
    block$residual_variance_fit
  } else if (!is.null(fns$residual_variance)) {
    fns$residual_variance(th)
  } else {
    ps_theta[["resid_var"]]
  }
  n_unit <- fns$n_j[fns$group]
  share <- if (is.null(fns$share)) {
    mean(n_unit / (n_unit + residual_variance / variance))
  } else {
    fns$share(th)
  }
  c(
    record,
    list(
      residual_variance = residual_variance,
      criterion = block$criterion,
      held = block$held,
      share = share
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
# the number of groups and the size of each, the label of each group and the
# name of the grouping factor, which the refusal of a failed search for a
# predicted intercept names, and the penalty of the shared coefficients from
# the smooths beside the random intercept (see `ipw_re_penalty()`), which is
# zero without them.
ipw_re_binary_stats <- function(
  X,
  z,
  group,
  offset = 0,
  levels = NULL,
  group_name = "group",
  penalty = ipw_re_no_penalty(ncol(X))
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
    group_name = group_name,
    penalty = penalty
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
#
# With other smooths beside the random intercept, their penalty `S`, at the
# fit's smoothing parameters, enters in four places. The summed rows lose
# `S beta` (coefficients), `(S beta)' delta` (variance), and `S delta`
# (derivative), which are O(1) against rows of O(G), belong to no group, and
# are spread evenly over the units, a group's share being `n_j / n`. The
# remainder is traced against `P` of `ipw_re_remainder_matrix()` with
# `M + S` in the place of `M`, which under ML is not zero once there is a
# penalty: the inverse of `M + S` over the range of `S`. `reml` is `TRUE` for
# REML and `FALSE` for ML.
ipw_re_binary_rows <- function(stats, beta, tau2, delta, reml, modes) {
  parts <- ipw_re_binary_parts(stats, beta, tau2, modes)
  X <- stats$X
  group <- stats$group
  n_groups <- stats$n_groups
  p <- ncol(X)
  penalty <- stats$penalty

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

  P <- ipw_re_remainder_matrix(parts$M + penalty$S, penalty, reml)
  if (!is.null(P)) {
    dw <- parts$w1 * (X_delta + (k * (S - tau2 * q_delta))[group])
    dW <- ipw_re_group_sums(dw, group, n_groups)
    dq <- ipw_re_group_sums(X * dw, group, n_groups)
    leverage <- rowSums((X %*% P) * X)
    qP <- q %*% P
    trace <- ipw_re_group_sums(dw * leverage, group, n_groups) -
      2 * tau2 * k * rowSums(qP * dq) +
      rowSums(qP * q) * (tau2^2 * k^2 * dW - k^2)
    tau_row <- tau_row - 0.5 * trace
  }

  u <- parts$u
  delta_rows <- -ipw_re_group_sums(X * (parts$w * X_delta), group, n_groups) +
    (tau2 * k * q_delta - k * S) * q
  if (penalty$rank > 0L) {
    share <- stats$n_j / sum(stats$n_j)
    S_beta <- as.vector(penalty$S %*% beta)
    u <- u - outer(share, S_beta)
    tau_row <- tau_row - share * sum(S_beta * delta)
    delta_rows <- delta_rows - outer(share, as.vector(penalty$S %*% delta))
  }

  list(rows = cbind(u, tau_row, delta_rows), parts = parts)
}

# The rows of the shared coefficients of each group with the variance held,
# the binomial score less each group's share of the penalty of the other
# smooths, as `ipw_re_binary_rows()` spreads it.
ipw_re_binary_held_rows <- function(stats, beta, tau2, modes) {
  u <- ipw_re_binary_parts(stats, beta, tau2, modes)$u
  penalty <- stats$penalty
  if (penalty$rank == 0L) {
    return(u)
  }
  share <- stats$n_j / sum(stats$n_j)
  u - outer(share, as.vector(penalty$S %*% beta))
}

# The derivative of the shared coefficients of the joint mode in `tau2`, the
# root of the summed `delta` rows: `(M + S) delta = -sum_j k_j S_j q_j`, with
# `S` the penalty of the other smooths.
ipw_re_binary_delta <- function(stats, beta, tau2, modes) {
  if (ncol(stats$X) == 0L) {
    return(numeric(0))
  }
  parts <- ipw_re_binary_parts(stats, beta, tau2, modes)
  as.vector(ipw_re_solve(
    parts$M + stats$penalty$S,
    -colSums(parts$k * parts$S * parts$q)
  ))
}

# Whether a binomial fit is at the optimum of the criterion it was fit with,
# by the rule of `ipw_re_judge()`, read on the scale of the linear predictor.
# At each variance the shared coefficients are profiled out by Newton's method
# on the penalized score with the information `M + S`, which at a variance of
# zero is the fit of the model without the random intercept, penalized by the
# other smooths at their fitted smoothing parameters, and Newton steps are
# taken on the summed variance row.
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
  profile <- ipw_re_binary_profiler(stats, beta, modes, label, call)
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

# The joint mode of a logistic random intercept as a function of the variance,
# `profile(v)`, which gives the shared coefficients and the modes at `v` by
# Newton's method on the penalized score with the information `M + S`. At a
# variance of zero that is the fit of the model without the random intercept,
# penalized by the other smooths at their fitted smoothing parameters. Each
# profile starts from the coefficients and the modes of the last positive
# variance, and the first from `beta` and `modes`.
ipw_re_binary_profiler <- function(
  stats,
  beta,
  modes,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  p <- ncol(stats$X)
  current <- new.env(parent = emptyenv())
  current$beta <- beta
  current$modes <- modes
  function(v) {
    b <- current$beta
    m <- if (v > 0) current$modes else numeric(stats$n_groups)
    for (step in seq_len(50L)) {
      m <- ipw_re_binary_modes(stats, b, v, m, label = label, call = call)
      if (p == 0L) {
        break
      }
      parts <- ipw_re_binary_parts(stats, b, v, m)
      move <- as.vector(ipw_re_solve(
        parts$M + stats$penalty$S,
        colSums(parts$u) - as.vector(stats$penalty$S %*% b)
      ))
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
}

# The block of a logistic propensity score model with one random intercept,
# read from the fit over the rows it was fit to. It holds what the gaussian
# block holds (see `ipw_re_gaussian_block()`) for the columns, the groups, and
# the refusals, with the variance the fit chose, `tau2 = 1 / lambda`, the
# predicted intercepts of the fit (`modes_fit`), and the label of each group.
# `init` is the seed of the stack's propensity score block: the shared
# coefficients, then, where the variance is estimated, `re_var` and the
# derivative of the joint mode in it, `delta`, at its root. The rule of
# `ipw_re_binary_judge()` is applied here. A fit chosen by UBRE is stacked in
# its smoothing parameter instead, `re_sp`, with `delta` the derivative in
# that, and judged by `ipw_re_ubre_judge()`, which records the end a held
# fit is held at (`end`) and, for a fit refused because a group has one
# exposure, those groups (`single_exposure`).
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

  columns <- reading$columns
  shared <- reading$shared
  group <- reading$group
  penalty <- reading$penalty
  coefs <- stats::coef(ps_mod)

  lambda <- reading$lambda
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
    re$group_name,
    penalty
  )

  criterion <- re$criterion
  ubre <- identical(criterion, "UBRE")
  judged <- if (is.na(criterion)) {
    list(kind = "fixed", move = NA_real_, root = tau2)
  } else if (ubre) {
    ipw_re_ubre_judge(stats, beta, lambda, modes, label, call)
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
  delta_names <- paste0("delta_", names_shared, recycle0 = TRUE)
  init <- stats::setNames(beta, names_shared)
  if (estimated && ubre) {
    delta <- ipw_re_ubre_delta(stats, beta, lambda, modes)
    init <- c(init, re_sp = lambda, stats::setNames(delta, delta_names))
  } else if (estimated) {
    delta <- ipw_re_binary_delta(stats, beta, tau2, modes)
    init <- c(init, re_var = tau2, stats::setNames(delta, delta_names))
  }
  refusal <- switch(
    judged$kind,
    refuse = "score",
    single_exposure = "single_exposure",
    NA_character_
  )

  block <- list(
    criterion = criterion,
    intercept_columns = columns,
    shared_columns = shared,
    lambda = lambda,
    penalty = penalty,
    variance_fit = tau2,
    modes_fit = modes,
    group_levels = levels,
    init = init,
    held = held,
    end = if (is.null(judged$end)) NA_character_ else judged$end,
    move = judged$move,
    root = judged$root,
    refusal = refusal,
    tolerance = ipw_re_move_tolerance
  )
  if (identical(refusal, "single_exposure")) {
    block <- c(
      block,
      list(single_exposure = judged$single_exposure),
      ipw_re_single_exposure_names(judged$single_exposure),
      list(single_exposure_shrinkage = ipw_re_percent(1 - judged$share))
    )
  }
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
# Under UBRE, whose parameter is the smoothing parameter, `variance(th)` gives
# the variance `1 / lambda` with its gradient in `th`, for the result. Where
# the variance is estimated, `steps(th)` gives the steps the bread's columns of
# the block are taken with (see `ipw_re_steps()`).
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
    block$group_name,
    block$penalty
  )
  p <- ncol(X)
  n_j <- stats$n_j
  estimated <- is.na(block$held)
  reml <- identical(block$criterion, "REML")
  ubre <- identical(block$criterion, "UBRE")
  n_par <- if (estimated) 2L * p + 1L else p

  # Under UBRE the stack's parameter is the smoothing parameter, and the
  # variance is its inverse.
  unpack <- function(th) {
    if (!estimated) {
      return(list(beta = th[seq_len(p)], tau2 = block$variance_fit))
    }
    variance <- th[[p + 1L]]
    list(
      beta = th[seq_len(p)],
      tau2 = if (ubre) 1 / variance else variance,
      lambda = if (ubre) variance else 1 / variance,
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
    steps = if (estimated) {
      function(th) ipw_re_steps(th, X, p + 1L + seq_len(p))
    },
    rows = function(th) {
      u <- unpack(th)
      modes <- modes_at(th)
      rows <- if (estimated && ubre) {
        ipw_re_ubre_rows(stats, u$beta, u$lambda, u$delta, modes)$rows
      } else if (estimated) {
        ipw_re_binary_rows(stats, u$beta, u$tau2, u$delta, reml, modes)$rows
      } else {
        ipw_re_binary_held_rows(stats, u$beta, u$tau2, modes)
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
    },
    variance = if (ubre) {
      function(th) {
        gradient <- numeric(n_par)
        gradient[[p + 1L]] <- -1 / th[[p + 1L]]^2
        list(value = 1 / th[[p + 1L]], gradient = gradient)
      }
    }
  )
}

# `local` is whether the predicted effects are those of a block (see
# `ipw_re_local_terms()`) rather than of a random intercept.
abort_ipw_re_mode <- function(
  level,
  group_name,
  iterations,
  label,
  call,
  finite = TRUE,
  local = FALSE
) {
  reason <- if (finite) {
    "did not converge in {iterations} iteration{?s}."
  } else {
    "reached a value that is not finite after {iterations} iteration{?s}."
  }
  what <- if (local) "effects" else "intercepts"
  sought <- if (local) "effects" else "intercept"
  abort(
    c(
      "{.fun ipw} could not compute the predicted {what} of {.arg {label}}.",
      x = paste(
        "The search for the {sought} of group {.val {level}} of",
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
