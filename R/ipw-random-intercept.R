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

# Refuse a `.cluster` that puts the units of one group in two clusters. The
# model makes the units of a group dependent, so no partition that separates
# them gives independent pieces. A partition as fine as the groups, or coarser
# than them, is returned unchanged.
#
# The groups are read from `data` when it holds the grouping factor, and from
# the frame the fit was made to when the clusters describe as many rows as the
# fit has. Clusters that can be aligned to neither are left to the route.
ipw_re_cluster <- function(
  cluster,
  re,
  data = NULL,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  if (is.null(cluster) || is.null(re)) {
    return(cluster)
  }

  n <- length(cluster$id)
  group <- if (!is.null(data) && all(re$group_vars %in% names(data))) {
    ipw_re_group_codes(data, re$group_vars)
  } else if (length(re$group) == n) {
    re$group
  }
  if (length(group) != n) {
    return(cluster)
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
