# M-estimation engine for the binary ipw() path. Three targets, all unexported:
# ipw_spec_binary() builds the design-contract spec from a fitted propensity
# score model and a fitted weighted outcome model, reusing the same extraction
# that ipw() uses; ipw_check_weight_consistency() is a preflight that recomputes
# the weights at the seeded init and compares them to the weights that fit the
# outcome model; ipw_mestimation() drives the deli fit from the root-valued init
# and returns the estimates table alongside the fit. The psi builder and theta
# layout live in R/ipw-psi.R.

# ---- spec constructor -------------------------------------------------------

# Reject counterfactual designs the outcome model cannot use. The designs are
# built by setting the exposure to each level in turn, so the coding of the
# exposure decides whether a per-level marginal mean is estimable at all. Two
# ways it is not, checked in this order:
#
# A design that is identically zero. A numeric no-intercept coding such as
# `y ~ z - 1` leaves the design at the zero-coded level with no nonzero entry at
# all. The marginal mean there is then inv_link(0) for every unit, a constant
# fixed by the outcome link rather than a quantity estimated from the data (0.5
# for a logit or probit outcome link, 0 for a linear model), and every contrast
# formed against it is wrong with nothing signaled.
#
# A pair of designs that are elementwise identical. An indicator for a single
# level of a multi-level exposure, such as `y ~ as.numeric(z == "c") + x1`,
# leaves the designs at every other level agreeing in every column: the
# indicator is zero at all of them and the covariates are untouched. The model
# predicts one and the same outcome at both levels, so their contrast is zero to
# rounding error, its standard error degenerates to NaN, and the number reported
# says nothing about the exposure. The zero case is checked first because two
# all-zero designs are also identical to each other and the zero message is the
# more specific diagnosis.
#
# Neither condition is about the presence of an intercept. A saturated factor
# coding such as `y ~ 0 + zf` carries no intercept yet its dummy columns sum to
# one at every level and separate every pair, and `y ~ z + x1 - 1` still
# estimates the marginal mean from the covariate. Both are honest g-computation
# on the model as specified and are left alone.
check_ipw_counterfactual_designs <- function(
  designs,
  exposure_levels,
  exposure_name,
  call = rlang::caller_env()
) {
  degenerate <- vapply(designs, function(x) isTRUE(all(x == 0)), logical(1))

  if (any(degenerate)) {
    bad <- exposure_levels[degenerate]
    abort(
      c(
        "{.arg outcome_mod} must be able to represent the outcome at every \\
        exposure level.",
        x = "Setting {.arg {exposure_name}} to {.val {bad}} leaves the \\
        counterfactual design{?s} identically zero, which pins the marginal \\
        mean{?s} there to the outcome link's zero point instead of estimating \\
        {?it/them}.",
        i = "Include an intercept in {.arg outcome_mod}, or code the exposure \\
        as a factor, whose no-intercept coding is saturated and represents \\
        every level."
      ),
      error_class = "propensity_ipw_exposure_error",
      call = call
    )
  }

  # The designs are deterministic constructions from one terms object, so equal
  # entries are bit-for-bit equal and no tolerance is involved. Only the first
  # offending pair is reported: any fix is a recoding of the exposure, after
  # which the guard runs again over the new designs.
  bad <- first_identical_design_pair(designs)

  if (!is.null(bad)) {
    bad <- exposure_levels[bad]
    abort(
      c(
        "{.arg outcome_mod} must be able to distinguish every pair of \\
        exposure levels.",
        x = "Setting {.arg {exposure_name}} to {.val {bad}} produces identical \\
        counterfactual designs, so the model predicts the same outcome at both \\
        levels and the contrast between them is degenerate.",
        i = "Code the exposure so {.arg outcome_mod} separates every level, \\
        for example as a factor rather than an indicator for a single level."
      ),
      error_class = "propensity_ipw_exposure_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Require the counterfactual designs to be as wide as the design the outcome
# model was fit to. The marginal mean at each level is `X %*% beta`, a positional
# multiply that consults no names, so a design of the wrong width either fails to
# multiply at all or pairs each column with a coefficient that belongs to
# another. The width only ever moves when the designs are rebuilt from `.data`,
# because the model frame reproduces the fit exactly, which is the mirror of the
# check the propensity design gets in check_ipw_design_width().
#
# A column type that disagrees with the fit is rejected before this, so what
# reaches here is a categorical column whose observed levels differ from the ones
# the fit recorded: a level that `.data` collapses away, or one it declares that
# the fit never saw. Only the count is checked, for the same reason it is there:
# a covariate recoded to the same width carries the same numbers.
check_ipw_outcome_design_width <- function(
  designs,
  outcome_mod,
  call = rlang::caller_env()
) {
  n_fitted <- length(stats::coef(outcome_mod))
  widths <- vapply(designs, ncol, integer(1))
  bad <- which(widths != n_fitted)

  if (length(bad) == 0) {
    return(invisible(TRUE))
  }

  n_rebuilt <- widths[[bad[[1]]]]

  abort(
    c(
      "{.arg .data} must rebuild the design {.arg outcome_mod} was fit to.",
      x = "The counterfactual design rebuilt from {.arg .data} has \\
      {n_rebuilt} column{?s}.",
      x = "{.arg outcome_mod} was fit with {n_fitted} coefficient{?s}.",
      i = "A column whose levels differ from the fitting data is the usual \\
      cause: a factor contributes one design column per non-reference level."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# Require the values the binary counterfactual rebuild writes to carry the coding
# the outcome model holds the exposure under. The rebuild assigns one value to
# the whole exposure column, so a factor or logical column hands the rebuild a
# value that still knows every level while a character column hands it one
# string, which `model.frame()` levels on its own and reduces to a single level.
# That died inside `model.matrix()` as "contrasts can be applied only to factors
# with 2 or more levels".
#
# The check is on the value written rather than on the column supplied, which is
# why the type check cannot stand in for it: a character column and a factor
# column are the same design coding and differ only in what survives the
# assignment. It cannot arise without `.data`, where the exposure comes out of the
# propensity model's own frame.
#
# The categorical path has no counterpart because it resolves the exposure to a
# factor of the fitted levels before it writes anything.
check_ipw_binary_exposure_coding <- function(
  outcome_mod,
  exposure_name,
  exposure_values,
  call = rlang::caller_env()
) {
  data_classes <- attr(stats::terms(outcome_mod), "dataClasses")
  fit_class <- data_classes[exposure_name]
  categorical <- !is.na(fit_class) &&
    identical(ipw_design_coding(fit_class[[1]]), "categorical")

  if (!categorical || !is.character(exposure_values)) {
    return(invisible(TRUE))
  }

  fit_levels <- outcome_mod$xlevels[[exposure_name]]
  supplied_article <- ipw_class_articles[[stats::.MFclass(exposure_values)]]

  abort(
    c(
      "{.arg .data} must supply {.val {exposure_name}} as a column that \\
      carries its own levels.",
      x = "{.arg .data} has {.val {exposure_name}} as {supplied_article}.",
      x = "{.fun ipw} rebuilds the outcome design with {.val {exposure_name}} \\
      set to one value at a time, and that leaves {supplied_article} holding \\
      the single level it was set to rather than the levels \\
      {.val {fit_levels}} {.arg outcome_mod} was fit on.",
      i = "Supply {.val {exposure_name}} as a factor with those levels."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# The values a counterfactual design writes for each level of an exposure, in
# the coding the outcome model holds it under, read in level order from
# `exposure_values`, the sorted values of `exposure`. Each one is the value the
# outcome model's frame holds on the rows where `exposure` takes that level, as
# `rows_exposure_pairing()` pairs them, so the value the row checks accepted
# the pair on is the value written, and no label or position is read to find
# it. A factor is written on the outcome model's levels, which with the
# contrasts it recorded reproduces its coding; writing the propensity score
# model's value instead would hand `model.matrix()` a factor for a numeric
# term, coded under the contrasts in force at the call.
#
# Rows that do not pair are refused, with `propensity_ipw_rows_mismatch_error`
# as `check_model_rows()` refuses them. `refuse = FALSE` defers that on the
# binary route when `.data` was supplied: the row checks made once the weights
# are compared refuse such a pair then, by the same pairing, so a `.data` with a
# fault of its own is told about that fault first, and the designs are built in
# the meantime from the outcome model's own values in level order, which
# nothing reads: the list carries `placeholder = TRUE`, and the solve refuses
# designs built from it should the later check ever let them through. The
# joint route has no later check and refuses here.
#
# The binary route accepts only the codings its other routes read right as
# well, since the same check guards them. `values_only` accepts any pair whose
# levels each hold one value of their own in the outcome model's frame, such
# as 0/1 against -1/1 or against 1 - z, for a route that reads the exposure
# only through these designs, as the joint route does. Labels both fits hold
# but give to different arms are refused either way.
#
# An exposure the outcome model reads only through a call, such as
# `factor(z)`, has no column of its own in the frame to pair with; its value
# is written as it is and the call evaluated at it, which
# `check_ipw_exposure_rebuild()` vets.
ipw_counterfactual_exposure_values <- function(
  outcome_mod,
  exposure_name,
  exposure,
  exposure_values,
  data_supplied,
  refuse = !data_supplied,
  values_only = FALSE,
  call = rlang::caller_env()
) {
  fitted <- stats::model.frame(outcome_mod)[[exposure_name]]
  if (is.null(fitted)) {
    return(lapply(seq_along(exposure_values), function(k) exposure_values[k]))
  }

  pairing <- rows_exposure_pairing(exposure, fitted, by_label = data_supplied)
  values <- pairing$values
  accepted <- if (values_only) {
    !is.null(values) && !pairing$relabeled
  } else {
    pairing$accepted
  }
  paired <- accepted && identical(length(values), length(exposure_values))
  if (!paired && refuse) {
    abort_model_rows_differ(
      exposure_name,
      NROW(exposure),
      pairing$n_differ,
      is_exposure = TRUE,
      error_class = "propensity_ipw_rows_mismatch_error",
      data_supplied = data_supplied,
      problem = pairing$problem,
      route = if (values_only) "joint" else "binary",
      call = call
    )
  }
  placeholder <- !paired
  if (is.null(values) || !identical(length(values), length(exposure_values))) {
    own <- if (is.factor(fitted) || is.character(fitted)) {
      sort(unique(as.character(fitted[!is.na(fitted)])))
    } else {
      sort(unique(fitted[!is.na(fitted)]))
    }
    values <- as.list(rep_len(own, length(exposure_values)))
  }

  if (!is.factor(fitted) && !is.character(fitted)) {
    return(structure(values, placeholder = placeholder))
  }
  levs <- outcome_mod$xlevels[[exposure_name]]
  if (is.null(levs)) {
    levs <- if (is.factor(fitted)) levels(fitted) else sort(unique(fitted))
  }
  values <- lapply(values, function(value) {
    factor(as.character(value), levels = levs, ordered = is.ordered(fitted))
  })
  structure(values, placeholder = placeholder)
}

# Index pair of the first two designs that agree in every entry, or NULL if all
# of them differ. Pairs are visited in level order, so the pair reported is
# stable across calls.
first_identical_design_pair <- function(designs) {
  for (j in seq_along(designs)[-1]) {
    for (i in seq_len(j - 1)) {
      same_dim <- identical(dim(designs[[i]]), dim(designs[[j]]))
      if (same_dim && isTRUE(all(designs[[i]] == designs[[j]]))) {
        return(c(i, j))
      }
    }
  }

  NULL
}

# The links a binary propensity score model is stacked and linearized through.
# The score factor, the weight derivatives, and the link derivative are written
# for these three alone, so a fit through any other is refused by name, the
# same way on every method that reads the scores.
#
# `settable` is whether the route asking lets `ps_link` choose the link. The
# M-estimation route reads it in place of the fit's, so a link named there is
# one remedy. The linearization route refuses any `ps_link` other than the
# fit's own before asking here, so the one remedy it has is a refit.
check_ipw_binary_ps_link <- function(
  ps_link,
  settable = TRUE,
  call = rlang::caller_env()
) {
  ps_link_supported <- c("logit", "probit", "cloglog")
  if (!isTRUE(ps_link %in% ps_link_supported)) {
    remedy <- if (settable) {
      "Refit {.arg wt_mod} with a supported link, or set {.arg ps_link} to \\
      one of them."
    } else {
      "Refit {.arg wt_mod} with a supported link."
    }
    abort(
      c(
        "{.fun ipw} does not support the {.val {ps_link}} link for a binary \\
        propensity score model.",
        i = "Supported links: {.val {ps_link_supported}}.",
        i = remedy
      ),
      error_class = "propensity_ipw_link_error",
      call = call
    )
  }

  invisible(ps_link)
}

ipw_spec_binary <- function(
  ps_mod,
  outcome_mod,
  .data = NULL,
  estimand = NULL,
  ps_link = NULL,
  .by = NULL,
  .cluster = NULL,
  ps_gam = NULL,
  call = rlang::caller_env()
) {
  assert_class(ps_mod, c("glm", "within_logit"))
  assert_class(outcome_mod, c("glm", "lm"))
  check_ipw_ps_response(ps_mod, call = call)
  check_ipw_offset(outcome_mod, call = call)
  check_ipw_outcome_response(outcome_mod, call = call)
  check_ipw_outcome_family(outcome_mod, call = call)

  # A binary propensity model fit with case weights would need a weighted score
  # in the stacked system; the ee_glm ps block is unweighted, so the fitted
  # coefficients would not sit at the score root and the estimates would drift.
  # Which field holds the prior weights is the class's own business, which the
  # shared reader settles.
  ps_weights <- ipw_model_prior_weights(ps_mod)
  if (!is.null(ps_weights) && !all(ps_weights == 1)) {
    abort(
      c(
        "{.fun ipw} does not support a propensity score model fit with case \\
        weights.",
        x = "The propensity score model was fit with non-unit {.arg weights}.",
        i = "Refit the propensity score model without {.arg weights}."
      ),
      error_class = "propensity_ipw_ps_weights_error",
      call = call
    )
  }

  # An additive fit is stacked at its penalized score, and the design that
  # score is checked at is the one the system multiplies, so it is read once.
  # `ipw()` reads the fit before choosing a method and hands it on.
  if (is.null(ps_gam)) {
    ps_gam <- ipw_binary_gam_model(ps_mod, call = call)
  }
  check_ipw_re_rows(ps_mod, outcome_mod, ps_gam$re, call = call)

  exposure_name <- fmla_extract_left_chr(ps_mod)

  check_ipw_outcome_exposure(outcome_mod, exposure_name, call = call)

  # Read before the designs are built rather than with the rest of what the
  # weights record: a numerator model's design is rebuilt from `.data` alongside
  # them, so the columns it reads have to be among the ones the rebuild asks for
  # before it goes looking for them.
  wts <- extract_weights(outcome_mod)
  numerator_mod <- numerator_model(wts)

  extracted <- ipw_extract_ps_design(
    ps_mod,
    outcome_mod,
    .data = .data,
    exposure_name = exposure_name,
    exposure_type = "binary",
    check_exposure_levels = TRUE,
    ps_X = ps_gam$design,
    numerator_mod = numerator_mod,
    # The linearization reads no within-cluster model, so a refusal offers it
    # for none.
    linearization_hint = !identical(ps_gam$kind, "within") &&
      ipw_linearization_offered(
        outcome_mod,
        exposure_name,
        wts,
        estimand = estimand,
        .by = .by
      ),
    call = call
  )
  exposure <- extracted$exposure
  outcome <- extracted$outcome
  ps_X <- extracted$ps_X
  mm_data <- extracted$mm_data

  if (!identical(length(exposure), length(outcome))) {
    abort(
      c(
        "{.arg exposure} and {.arg outcome} must be the same length.",
        x = "{.arg exposure} is length {length(exposure)}",
        x = "{.arg outcome} is length {length(outcome)}"
      ),
      error_class = "propensity_length_error",
      call = call
    )
  }

  if (is.null(ps_link)) {
    ps_link <- ps_mod$family$link
  }

  # Restrict the resolved link, whether it came from `ps_link` or the model's
  # family, to the three links the binary propensity score is documented and
  # derived for. Without this the link reaches ipw_inv_link(), which serves
  # outcome-link reconstruction as well and so also accepts identity and log,
  # leaving an unsupported propensity model to be estimated without complaint.
  # Membership is all that is checked: a supported link whose weights disagree
  # with the fitted model is the weight-consistency preflight's business.
  check_ipw_binary_ps_link(ps_link, call = call)

  estimand <- check_estimand(wts, estimand, call = call)

  # A numerator model joins the stack the way the propensity score model does,
  # so it goes through the same guards and is refused on the same terms. Its
  # design is rebuilt from `.data` where the caller supplied one, over the rows
  # every other design here is built over.
  numerator_block <- ipw_binary_numerator_block(
    numerator_mod,
    .data = if (!is.null(.data)) mm_data,
    call = call
  )
  if (!is.null(numerator_block)) {
    check_ipw_numerator_model(
      numerator_mod,
      numerator_block,
      exposure_name,
      length(exposure),
      call = call
    )
  }

  exposure_values <- sort(unique(exposure))

  if (!isTRUE(length(exposure_values) == 2)) {
    abort(
      c(
        "{.fun ipw} currently only supports binary exposures.",
        x = "There are {length(exposure_values)} unique value{?s} of the \\
        exposure."
      ),
      error_class = "propensity_ipw_exposure_error",
      call = call
    )
  }

  z <- ipw_recode_binary_exposure(exposure)

  # A random intercept is stacked through its own block, read over the
  # analyzed rows: the shared columns of the design are the propensity score
  # design, the group of each row is read from the columns of the random
  # intercept, and the offset from the one `mgcv` attaches to the design. The
  # seed is the block's, with the variance and the derivative of the joint
  # mode in it beside the coefficients.
  re_fns <- NULL
  re_group <- NULL
  ps_coefs <- stats::coef(ps_mod)
  if (identical(ps_gam$kind, "gam_re")) {
    re <- ps_gam$re
    re_offset <- ipw_re_design_offset(ps_X, ipw_re_fit_offset(ps_mod))
    if (identical(re$route, "local")) {
      re_Z <- ps_X[, re$local_columns, drop = FALSE]
      re_group <- ipw_re_local_group(re_Z, re)
      ps_X <- ps_X[, re$shared_columns, drop = FALSE]
      re_fns <- ipw_re_binary_local_fns(
        re,
        ps_X,
        re_Z,
        z,
        re_group,
        re_offset,
        call = call
      )
    } else {
      re_group <- ipw_re_design_group(ps_X, re$intercept_columns)
      ps_X <- ps_X[, re$shared_columns, drop = FALSE]
      re_fns <- ipw_re_binary_fns(re, ps_X, z, re_group, re_offset, call = call)
    }
    ps_coefs <- re$init
    warn_ipw_re_held(re, call = call)
  } else if (identical(ps_gam$kind, "within")) {
    # A within-cluster model is stacked through its own block too, read over
    # the analyzed units: the conditional likelihood's score of each unit, and
    # the probability of each unit given its cluster's number of treated
    # units. The cluster and the offset of each unit are the fit's, or read
    # from `.data` where the design was rebuilt from it.
    within_rows <- ipw_within_rows(ps_mod, mm_data, from_data = !is.null(.data))
    re_group <- within_rows$group
    re_fns <- ipw_within_binary_fns(ps_X, z, re_group, within_rows$offset)
  }

  check_ipw_binary_exposure_coding(
    outcome_mod,
    exposure_name,
    exposure_values,
    call = call
  )

  # The rebuilt design multiplies the outcome model's coefficients positionally,
  # so it has to reproduce the coding those coefficients were fit under.
  # `contrasts.arg` carries it: setting the exposure column drops any contrasts
  # attribute it had, and a factor-free fit records NULL, which is the default.
  #
  # The value written is the exposure level in the outcome model's own coding
  # rather than the propensity score model's, so that a factor written where
  # the fit read a number does not take whatever contrasts the session has in
  # force at the call.
  out_terms <- stats::delete.response(stats::terms(outcome_mod))
  counterfactual_values <- ipw_counterfactual_exposure_values(
    outcome_mod,
    exposure_name,
    exposure,
    exposure_values,
    data_supplied = !is.null(.data),
    call = call
  )
  counterfactual_mm <- function(value) {
    d <- mm_data
    d[[exposure_name]] <- value
    ipw_counterfactual_design(
      outcome_mod,
      out_terms,
      d,
      rebuilt = !is.null(.data),
      call = call
    )
  }
  x1 <- counterfactual_mm(counterfactual_values[[2]])
  x0 <- counterfactual_mm(counterfactual_values[[1]])

  check_ipw_outcome_design_width(list(x0, x1), outcome_mod, call = call)
  check_ipw_counterfactual_designs(
    list(x0, x1),
    as.character(exposure_values),
    exposure_name,
    call = call
  )

  if (is_linear_regression(outcome_mod)) {
    family <- "gaussian"
    out_link <- "identity"
    contrasts <- "diff"
  } else {
    family <- "binomial"
    out_link <- outcome_mod$family$link
    contrasts <- c("rd", "log(rr)", "log(or)")
  }

  # The strata a `.by` request names, resolved from `.data` when the caller
  # supplied one and from the outcome model's own frame otherwise, which is what
  # `mm_data` already holds. It comes after the contrasts because the measures
  # reported within a stratum are taken from the ones reported for the whole
  # sample.
  by <- ipw_resolve_by(
    .by,
    data = mm_data,
    exposure = exposure,
    exposure_levels = exposure_values,
    exposure_name = exposure_name,
    outcome_mod = outcome_mod,
    contrasts = contrasts,
    wts = wts,
    call = call
  )

  ipw_spec_rows_check(
    list(
      exposure_type = "binary",
      estimand = estimand,
      n = length(z),
      exposure = z,
      # The levels the exposure was coded on, reference first. The reported rows
      # name them: one counterfactual mean per level, and the pair the contrast
      # rows compare.
      exposure_levels = as.character(exposure_values),
      ps = list(
        X = ps_X,
        link = ps_link,
        coefs = ps_coefs,
        k = 2L,
        penalty = ps_gam$penalty,
        re = re_fns
      ),
      stab = list(
        stabilized = is_stabilized(wts),
        score = stabilization_score(wts),
        # A numerator estimated by a model of the caller's is estimated again in
        # the stacked system, so the block carries the model's design, its score,
        # and the coefficients it was fit at rather than the probabilities they
        # evaluate to.
        model = numerator_block
      ),
      outcome = list(
        X = model.matrix(outcome_mod),
        y = ipw_outcome_numeric(outcome),
        family = family,
        link = out_link,
        coefs = stats::coef(outcome_mod),
        X_counterfactual = structure(
          list(X1 = x1, X0 = x0),
          placeholder = isTRUE(attr(counterfactual_values, "placeholder"))
        ),
        weights = as.double(wts)
      ),
      contrasts = contrasts,
      by = by,
      cluster = ipw_re_cluster(
        ipw_resolve_cluster(
          .cluster,
          mm_data,
          outcome_mod,
          from_data = !is.null(.data),
          data_rows = extracted$data_rows,
          call = call
        ),
        if (is.null(ps_gam$cluster_re)) ps_gam$re else ps_gam$cluster_re,
        data = mm_data,
        group = re_group,
        n = length(exposure),
        call = call
      ),
      focal_level = NULL,
      reference_level = NULL
    ),
    extracted
  )
}

# The stabilization block a binary exposure's numerator model contributes: the
# design its coefficients multiply, and the link its fitted probability is read
# back through. The score the block solves is the binomial score, which is what
# a numerator of a binary exposure is fit by, so the block needs nothing else.
#
# Every guard here is the guard the binary propensity score model meets, read
# for the argument the numerator model arrived in: the same family, the same
# three links, the same refusal of a penalized fit, the same refusal of case
# weights, the same rank requirement, and the same recovery of a design from a
# fit that keeps no model frame.
#
# `.data` is the frame every other design in the stack is rebuilt from, over the
# rows every model read, and this design is rebuilt from it alongside them.
# Without one the design is read off the fit itself.
#
# `component` names the component whose weights the numerator was built for on
# the joint route, where naming the argument alone would leave a caller with two
# stabilized components unable to tell which fit is refused.
ipw_binary_numerator_block <- function(
  numerator_model,
  .data = NULL,
  component = NULL,
  call = rlang::caller_env()
) {
  if (is.null(numerator_model)) {
    return(NULL)
  }

  labels <- ipw_numerator_labels(component)

  check_ipw_re_numerator(numerator_model, call = call)
  check_ipw_binary_gam(
    numerator_model,
    arg = "stabilize",
    what = "a binary numerator model",
    component = component,
    call = call
  )
  check_ipw_numerator_model_weights(
    numerator_model,
    component = component,
    call = call
  )

  # The block below multiplies the fitted coefficients against the design
  # positionally, as the propensity score block does, so the model needs a
  # coefficient for every column of its design. Without this the numerator comes
  # back missing at every value of theta, and the first report of it is the
  # weights the system rebuilds failing to match the ones the caller built.
  check_ipw_model_rank(
    stats::coef(numerator_model),
    "stabilize",
    component = component,
    call = call
  )

  link <- numerator_model[["family"]]$link
  supported <- c("logit", "probit", "cloglog")
  if (!isTRUE(link %in% supported)) {
    abort(
      c(
        "{.fun ipw} does not support the {.val {link}} link for a binary \\
        numerator model.",
        i = "Supported links: {.val {supported}}.",
        i = paste0(
          "Refit ",
          labels$numerator,
          " with a supported link and rebuild the weights from it."
        )
      ),
      error_class = "propensity_ipw_link_error",
      call = call
    )
  }

  numerator_design <- if (is.null(.data)) {
    # A `glm` usually keeps its model frame, but one fit with `model = FALSE`
    # keeps none and rebuilds it by re-evaluating the fitting call, which a fit
    # made inside a function whose frame is gone cannot do. That is the
    # denominator's recovery and the failure it can meet, so it is reported the
    # way the denominator's is, named for the argument this model arrived in.
    recovered <- tryCatch(
      stats::model.matrix(numerator_model),
      error = function(e) e
    )
    if (inherits(recovered, "error")) {
      abort_ipw_numerator_frame_gone(
        conditionMessage(recovered),
        component = component,
        call = call
      )
    }
    recovered
  } else {
    rebuilt <- ipw_rebuild_design(
      numerator_model,
      stats::delete.response(stats::terms(numerator_model)),
      .data,
      call = call
    )
    check_ipw_design_width(
      rebuilt,
      numerator_model,
      "stabilize",
      component = component,
      call = call
    )
    rebuilt
  }

  list(
    X = numerator_design,
    link = link,
    coefs = stats::coef(numerator_model)
  )
}

# The stabilization block a categorical exposure's numerator model contributes:
# the design its coefficients multiply, those coefficients flattened the way the
# propensity score block's are, and the number of levels the softmax reads them
# back over. The score the block solves is the multinomial score, which is what
# a numerator of a categorical exposure is fit by, so the block needs nothing
# else.
#
# Every guard here is the guard the multinomial propensity score model meets,
# read for the argument the numerator model arrived in: the same refusal of case
# weights, the same rank requirement, and the same recovery of a design from a
# fit that keeps no model frame. The level guard has no counterpart there,
# because the propensity score model's levels have nothing to agree with.
#
# `component` names the component whose weights the numerator was built for on
# the joint route, where naming the argument alone would leave a caller with two
# stabilized components unable to tell which fit is refused.
ipw_categorical_numerator_block <- function(
  numerator_model,
  ps_mod,
  .data = NULL,
  component = NULL,
  call = rlang::caller_env()
) {
  if (is.null(numerator_model)) {
    return(NULL)
  }

  check_ipw_numerator_model_weights(
    numerator_model,
    component = component,
    call = call
  )
  check_ipw_categorical_numerator_levels(
    numerator_model,
    ps_mod,
    component = component,
    call = call
  )

  # The block below multiplies the fitted coefficients against the design
  # positionally, as the propensity score block does, so the model needs a
  # coefficient for every column of its design. Without this the numerator comes
  # back missing at every value of theta, and the first report of it is the
  # weights the system rebuilds failing to match the ones the caller built.
  check_ipw_model_rank(
    stats::coef(numerator_model),
    "stabilize",
    component = component,
    call = call
  )

  numerator_design <- if (is.null(.data)) {
    # `nnet::multinom()` keeps no model frame, so the design is recovered by
    # re-evaluating the fitting call, which is what the denominator's recovery
    # does and what a fit made inside a function whose frame is gone cannot do.
    recovered <- tryCatch(
      ipw_recover_ps_data(numerator_model),
      error = function(e) e
    )
    if (inherits(recovered, "error")) {
      abort_ipw_numerator_frame_gone(
        conditionMessage(recovered),
        component = component,
        call = call
      )
    }
    recovered$ps_X
  } else {
    rebuilt <- ipw_rebuild_design(
      numerator_model,
      stats::delete.response(stats::terms(numerator_model)),
      .data,
      call = call
    )
    check_ipw_design_width(
      rebuilt,
      numerator_model,
      "stabilize",
      component = component,
      call = call
    )
    rebuilt
  }

  list(
    X = numerator_design,
    coefs = as.vector(t(stats::coef(numerator_model))),
    k = length(numerator_model$lev)
  )
}

# The levels a stacked categorical numerator model has to be fit to, order
# included. Everything the block contributes is positional: its coefficients are
# stacked level-major, the indicator matrix its score reads is laid out in the
# propensity score model's level order, and the softmax the numerator is rebuilt
# from takes the first level as the reference. Reordering the fit's columns
# cannot repair a mismatch, because releveling a multinomial moves the reference
# level and with it every coefficient, so the fit is refused instead.
#
# The weight side gathers the numerator by name and takes such a fit, which is
# why the refusal is made here, and why it names the order rather than leaving
# the mismatch to surface as the weight-consistency refusal, which is about how
# the weights were built.
#
# `component` names the component the numerator was built for where there is one
# to name, which is what the joint route has and the single-treatment route does
# not.
check_ipw_categorical_numerator_levels <- function(
  numerator_model,
  ps_mod,
  component = NULL,
  call = rlang::caller_env()
) {
  labels <- ipw_numerator_labels(component)

  numerator_levels <- as.character(numerator_model$lev)
  ps_levels <- as.character(ps_mod$lev)

  if (identical(numerator_levels, ps_levels)) {
    return(invisible(TRUE))
  }

  # A fit that declares no levels at all is not a multinomial fit. The weight
  # layer refuses one for a categorical exposure, so it arrives here only on
  # weights it was attached to, and a report of the levels it declares would
  # report an empty set. What is wrong is the class, so that is what is named.
  if (!length(numerator_levels)) {
    numerator_class <- class(numerator_model)[[1]]
    abort(
      c(
        paste0(
          "The model supplied to ",
          labels$numerator,
          " must be an {.fun nnet::multinom} fit of a categorical exposure."
        ),
        x = paste0(
          labels$numerator,
          " is {.cls {numerator_class}}, which declares no exposure levels."
        ),
        i = paste0(
          "The stacked numerator is the multinomial score of a fit over the ",
          "levels ",
          labels$model,
          " was fit to, {.val {ps_levels}}."
        ),
        i = paste0(
          "Refit ",
          labels$numerator,
          " with {.fun nnet::multinom}, and rebuild the weights from it."
        )
      ),
      error_class = "propensity_ipw_numerator_error",
      call = call
    )
  }

  abort(
    c(
      paste0(
        "The model supplied to ",
        labels$numerator,
        " must declare the exposure's levels in the level order ",
        labels$model,
        " declares them in."
      ),
      x = paste0(
        labels$numerator,
        " was fit to {.val {numerator_levels}} and ",
        labels$model,
        " to {.val {ps_levels}}."
      ),
      i = "A multinomial fit's coefficients are read against its own level \\
      order, the first level being the reference the others are contrasted \\
      with, so a fit made under another order is a different parameterization \\
      rather than a permutation of this one.",
      i = paste0(
        "Refit ",
        labels$numerator,
        " with the exposure factored on {.val {ps_levels}}, and rebuild the ",
        "weights from it."
      )
    ),
    error_class = "propensity_ipw_numerator_error",
    call = call
  )
}

# Extract the propensity score design and the exposure and outcome vectors,
# rebuilding from .data when it is supplied. A propensity model can lose the data
# behind its fitting call (nnet::multinom stores no model frame; an lm or glm can
# be fit in an environment that is later gone), so `ipw_recover_ps_data()` is
# wrapped and the user is directed to supply .data on failure. When .data is
# supplied the design is rebuilt from the model terms so no re-evaluation is
# needed.
#
# `exposure_type` is the route's: `"binary"`, `"categorical"`, or
# `"continuous"`. The row checks pair a binary or categorical exposure level by
# level, and compare a continuous one by value, since a dose has no levels.
#
# `counterfactual` says whether the caller goes on to rebuild the outcome design
# at each exposure value. The continuous path does not: it reports a coefficient
# from the fitted marginal structural model, so it writes no counterfactual
# column and the rebuild check would probe every distinct dose for nothing.
#
# `check_exposure_levels` says whether the exposure column supplied in `.data`
# has to carry the level order the propensity model was fit under. The binary
# path recodes on the order the column declares and so requires it; the
# categorical path resolves the column against `ps_mod$lev` instead and passes
# `FALSE`, as does the continuous path, whose exposure has no levels.
#
# `ps_design` says whether the propensity score design is wanted at all. Every
# route that stacks estimating equations multiplies that design by a block of
# theta and needs it; the resampling route refits the propensity score model
# instead and never forms it. What that saves is more than a matrix lookup for
# some fits: an additive model's design is a smooth basis the fit has to
# evaluate rather than the columns its formula names.
#
# `numerator_mod` is the model the weights were stabilized on, where there is
# one. Its design is rebuilt from `.data` alongside the others, so the columns
# it reads join the ones the rebuilds ask for before any of them goes looking.
#
# `integrated` says whether the weights record an integrated numerator, which
# only changes what a frame-gone propensity model is told to do about it. Every
# other design here takes `.data` as its remedy; that one does not.
ipw_extract_ps_design <- function(
  ps_mod,
  outcome_mod,
  .data,
  exposure_name,
  exposure_type,
  counterfactual = TRUE,
  check_exposure_levels = FALSE,
  ps_design = TRUE,
  ps_X = NULL,
  numerator_mod = NULL,
  integrated = FALSE,
  outcome_rows = c("refuse", "stack", "ignore"),
  linearization_hint = FALSE,
  call = rlang::caller_env()
) {
  outcome_rows <- rlang::arg_match(outcome_rows)

  # First, and independent of `.data`: the propensity model has to have a
  # coefficient for every column of the design that follows. Both routes below
  # produce the full design, and everything downstream multiplies the two
  # positionally.
  check_ipw_model_rank(stats::coef(ps_mod), "wt_mod", call = call)

  # A design the caller already holds is the design over the rows the model was
  # fit to, which is what the recovery below builds, so the recovery is asked
  # for the exposure alone. It is the rows that make this a reuse rather than a
  # substitution: a design supplied with `.data` would be read over the wrong
  # ones, so the branch that rebuilds from `.data` builds its own. A caller
  # wanting no design at all gets none, whatever it supplied.
  if (!ps_design) {
    ps_X <- NULL
  }
  recover_design <- ps_design && is.null(ps_X)

  ps_rows <- NULL
  rows_check <- NULL
  data_rows <- NULL

  if (is.null(.data)) {
    ps_extract <- tryCatch(
      ipw_recover_ps_data(ps_mod, ps_design = recover_design),
      error = function(e) e
    )
    if (inherits(ps_extract, "error")) {
      cause <- conditionMessage(ps_extract)

      # `.data` rebuilds this design and is the remedy for every numerator but
      # one. An integrated numerator is the conditional density averaged over
      # the rows this model was fit to, so it is read off the fit's own design
      # whatever `.data` says; a caller who supplied one would be refused again
      # by `ipw_integrated_fit_design()` and no closer to an answer. The remedy
      # that works there is the fit itself, so it is the one offered here.
      remedy <- if (integrated) {
        c(
          i = "{.arg numerator} = {.val integrated} averages the conditional \\
          density over the rows {.arg wt_mod} was fit to, so {.arg .data} \\
          cannot stand in for its design: it describes the rows about to be \\
          weighted, which need not be those rows.",
          i = "Refit {.arg wt_mod} where its data is available, or fit it with \\
          {.code model = TRUE} so the model frame is kept."
        )
      } else {
        c(
          i = "Supply {.arg .data} with the exposure, outcome, and covariates."
        )
      }

      abort(
        c(
          "Can't reconstruct the data behind {.arg wt_mod}.",
          x = "{cause}",
          remedy
        ),
        error_class = "propensity_ipw_data_error",
        call = call
      )
    }
    exposure <- ps_extract$exposure
    if (recover_design) {
      ps_X <- ps_extract$ps_X
    }

    # Without `.data` each model is read off its own fit, and the two are paired
    # row by row, so they have to hold the same units in the same order. A fit
    # that keeps no frame of its own has had it rebuilt just above, and that
    # one is read rather than rebuilt again.
    check_model_rows(
      ps_mod,
      outcome_mod,
      error_class = "propensity_ipw_rows_mismatch_error",
      exposure_type = exposure_type,
      wt_frame = ps_extract$frame,
      call = call
    )

    # Fits to different numbers of rows cannot be paired without a frame that
    # says which rows each kept. A route that would read the propensity score
    # model over the outcome model's rows refuses the pair outright, as it does
    # with `.data`; the others report the lengths further on.
    n_ps <- NROW(ps_mod$fitted.values)
    n_out <- NROW(outcome_mod$fitted.values)
    if (!identical(n_ps, n_out) && identical(outcome_rows, "refuse")) {
      abort_ipw_fewer_outcome_rows(
        ipw_fit_rows(ps_mod),
        n_out,
        linearization = linearization_hint,
        call = call
      )
    }

    # The outcome model's frame gets the same treatment. Every public `ipw()`
    # method reads the weights out of that frame before any design work, so a
    # frame-gone outcome model is rejected there first and never arrives here;
    # this guard is for callers that reach the spec constructors directly.
    outcome_extract <- tryCatch(
      list(
        outcome = fmla_extract_left_vctr(outcome_mod),
        mm_data = model.frame(outcome_mod)
      ),
      error = function(e) e
    )
    if (inherits(outcome_extract, "error")) {
      abort_outcome_frame_gone(conditionMessage(outcome_extract), call = call)
    }
    outcome <- outcome_extract$outcome
    mm_data <- outcome_extract$mm_data
    if (counterfactual) {
      check_ipw_exposure_rebuild(
        outcome_mod,
        exposure_name,
        exposure,
        mm_data,
        rebuilt = FALSE,
        call = call
      )
      # Runs second so a term the fit recorded levels for keeps the more
      # specific report above, which names the levels it was fit with.
      check_ipw_exposure_call_terms(outcome_mod, exposure_name, call = call)
    }
    check_exposure(mm_data, exposure_name, call = call)
  } else {
    # Every column the rebuilds read has to be there before any of them runs: a
    # covariate missing from `.data` otherwise surfaces as a raw
    # object-not-found from `model.matrix` rather than as the missing column it
    # is.
    required <- ipw_required_columns(
      ps_mod,
      outcome_mod,
      exposure_name,
      numerator_mod
    )
    assert_columns_exist(.data, required, call = call)

    # Everything downstream is sized to `.data` while the weights come from the
    # outcome model fit, so a row count that disagrees leaves the two to be
    # recycled against each other. Left alone it surfaces much later, as weights
    # that fail their consistency check, which reports a problem with how the
    # weights were built when the mistake was the data frame that was passed.
    #
    # Compare against the fitted model frame rather than `stats::nobs()`: the
    # model frame's row count is the length of the weights the outcome model was
    # fit with, which is what this reconciliation is really about, while `nobs()`
    # subtracts zero-weight observations and would reject a correct `.data` for a
    # fit that has any. The frame is already built before this point on every
    # path, by the weight extraction each `ipw()` method runs first, so asking
    # for it here cannot fail on its own.
    outcome_frame <- stats::model.frame(outcome_mod)
    n_fitted <- nrow(outcome_frame)
    data_full <- .data

    # A model fit to data holding a missing value in a column it reads analyzed
    # fewer rows than it was given, and the frame the caller has is the one the
    # models were given: under `na.action = na.exclude` that is the whole point
    # of the fit, since everything it predicts comes back at the length of that
    # frame. Restricting `.data` to the rows every model read reconciles the
    # two, and it happens before any design is built so that the designs, the
    # exposure, the outcome, and the weights are all sized to the rows the fits
    # used. A `.data` that is longer for any other reason has no such
    # restriction to make and keeps the report below.
    restricted <- restrict_ipw_data(.data, required, n_fitted)
    .data <- restricted$data
    data_rows <- restricted$rows

    if (!identical(nrow(.data), n_fitted)) {
      # A route that left rows out of `.data` before this point records how
      # many it was given, and the report counts those.
      n_given <- attr(data_full, "propensity_rows_given", exact = TRUE)
      if (is.null(n_given)) {
        n_given <- nrow(.data)
      }
      abort(
        c(
          "{.arg .data} must have one row per observation the models were fit \\
          to.",
          x = "{.arg .data} has {n_given} rows.",
          x = "{.arg outcome_mod} was fit to {n_fitted} observations.",
          i = "Supply the data the models were fit to, or omit {.arg .data}."
        ),
        error_class = "propensity_ipw_data_error",
        call = call
      )
    }

    check_ipw_data_types(
      .data,
      ipw_fit_args(
        wt_mod = ps_mod,
        outcome_mod = outcome_mod,
        stabilize = numerator_mod
      ),
      outcome_mod,
      call = call
    )

    exposure <- .data[[exposure_name]]

    if (check_exposure_levels) {
      check_ipw_exposure_levels(exposure, ps_mod, exposure_name, call = call)
    }

    if (counterfactual) {
      check_ipw_exposure_rebuild(
        outcome_mod,
        exposure_name,
        exposure,
        .data,
        rebuilt = TRUE,
        call = call
      )
    }

    # Evaluated rather than looked up, for the same reason the assert above reads
    # the response's variables: the response may be a transformation of a column
    # rather than a column itself, and it has to be computed the way the fit
    # computed it.
    outcome <- fmla_eval_left(outcome_mod, .data)
    check_ipw_response_levels(
      outcome,
      levels(stats::model.response(outcome_frame)),
      fmla_extract_left_chr(outcome_mod),
      call = call
    )
    mm_data <- .data

    # Last of the `.data` guards, and immediately before the first rebuild:
    # every design below is built with `model.frame()`, which drops a row
    # holding a missing value in any column it reads, while the weights, the
    # exposure, and the outcome values keep every row of `.data`. Each guard
    # above diagnoses one column on its own terms and is unaffected by missing
    # values in it, so they keep their place and this one covers what is left.
    check_ipw_data_complete(.data, required, call = call)

    # The frame now holds the rows the outcome model was fit to, and it has to
    # hold them in the order the fit holds them: every design below is read
    # against the coefficients the fits estimated, row by row. The check is
    # made once the weights have been compared with the scores rebuilt from
    # `.data`, so that a frame whose content moves the weights stays the weight
    # problem it is reported as, and this one reports the rows that disagree
    # with the outcome model alone.
    #
    # The exposure is compared on its own as well, against the outcome model's
    # frame: a coding of another type leaves the predictions with nothing to
    # compare, and the counterfactual designs would be written in a coding the
    # outcome model never read.
    rows_check <- list(
      outcome_mod = outcome_mod,
      data = .data,
      outcome = outcome,
      exposure_name = exposure_name,
      exposure_type = exposure_type,
      exposure = exposure,
      fitted_exposure = outcome_frame[[exposure_name]]
    )

    ps_X <- NULL
    if (ps_design) {
      ps_X <- ipw_rebuild_design(
        ps_mod,
        stats::delete.response(stats::terms(ps_mod)),
        .data,
        call = call
      )
      check_ipw_design_width(ps_X, ps_mod, call = call)
    }

    # A propensity score model fit to more rows than the outcome model, as when
    # the outcome is missing for some units, solved its equations over rows the
    # analysis has no outcome for. A route that stacks those equations reads
    # them over every row the model was fit to; one that would solve them again
    # over the rows with an outcome would report the estimate of another model,
    # and is refused. So is one fit to fewer rows than the outcome model, on
    # either route: its equations would be solved, or stacked, over rows it
    # never read, and the stacked variance would be too small. The refusal is
    # made with the row check, after every guard on what `.data` and the
    # weights supply, so that a frame with a fault of its own is told about
    # that fault.
    n_ps <- NROW(ps_mod$fitted.values)
    if (n_ps != n_fitted && identical(outcome_rows, "refuse")) {
      rows_check$fewer_outcome_rows <- c(ipw_fit_rows(ps_mod), n_fitted)
      rows_check$linearization <- linearization_hint
    } else if (n_ps < n_fitted && identical(outcome_rows, "stack")) {
      rows_check$fewer_outcome_rows <- c(n_ps, n_fitted)
      rows_check$se_method <- "linearization"
    } else if (n_ps > n_fitted && identical(outcome_rows, "stack")) {
      ps_rows <- ipw_ps_rows(
        ps_mod,
        data_full,
        required,
        exposure_name = exposure_name,
        n_ps = n_ps,
        n_fitted = n_fitted,
        ps_design = ps_design,
        call = call
      )
    }
  }

  list(
    exposure = exposure,
    outcome = outcome,
    ps_X = ps_X,
    mm_data = mm_data,
    data_rows = data_rows,
    ps_rows = ps_rows,
    rows_check = rows_check
  )
}

# Carries the `.data` row check the design extraction prepared to the point the
# stacked system has compared the weights, as an attribute so that the spec's
# own fields stay the ones every reader of it expects.
ipw_spec_rows_check <- function(spec, extracted) {
  attr(spec, "rows_check") <- extracted$rows_check
  spec
}

# The `.data` row checks prepared by the design extraction, made on their own
# terms: an outcome model fit to fewer rows than the propensity score model, on
# a route that refuses one, a `.data` whose rows are not the outcome model's,
# and an exposure `.data` holds in a coding the outcome model was not fit to.
# `rows_check` is `NULL` when no `.data` was supplied.
ipw_run_rows_check <- function(rows_check, call = rlang::caller_env()) {
  if (is.null(rows_check)) {
    return(invisible(TRUE))
  }

  counts <- rows_check$fewer_outcome_rows
  if (!is.null(counts)) {
    abort_ipw_fewer_outcome_rows(
      counts[[1]],
      counts[[2]],
      linearization = isTRUE(rows_check$linearization),
      se_method = if (is.null(rows_check$se_method)) {
        "mestimation"
      } else {
        rows_check$se_method
      },
      call = call
    )
  }

  if (is.null(rows_check$outcome_mod)) {
    return(invisible(TRUE))
  }

  # An exposure whose rows pair level by level, but in a coding the outcome
  # model was not fit to, is refused as the coding it is before the predictions
  # are compared, which would report every row as differing. One whose rows do
  # not pair at all is more likely a frame in another order, which the
  # predictions report on those terms, and is refused after them.
  check_data_exposure_coding(
    rows_check$exposure,
    rows_check$fitted_exposure,
    rows_check$exposure_name,
    error_class = "propensity_ipw_rows_mismatch_error",
    exposure_type = rows_check$exposure_type,
    paired_only = TRUE,
    call = call
  )

  check_outcome_data_rows(
    rows_check$outcome_mod,
    rows_check$data,
    rows_check$outcome,
    error_class = "propensity_ipw_data_mismatch_error",
    call = call
  )

  check_data_exposure_coding(
    rows_check$exposure,
    rows_check$fitted_exposure,
    rows_check$exposure_name,
    error_class = "propensity_ipw_rows_mismatch_error",
    exposure_type = rows_check$exposure_type,
    call = call
  )
}

# The rows of `.data` a propensity score model fit to more rows than the
# outcome model was fit to, and which of them the outcome model kept. A fit
# drops the rows missing a value it reads, so its rows are those complete over
# the columns it reads, the columns its case weights are read from among them;
# the outcome model's are those complete over every column the analysis reads,
# which is how `.data` was restricted to them. Those have to be among the
# propensity score model's, and the counts have to be the fits' own, or `.data`
# is not the frame the fits were made to.
ipw_ps_rows <- function(
  ps_mod,
  data_full,
  required,
  exposure_name,
  n_ps,
  n_fitted,
  ps_design = TRUE,
  call = rlang::caller_env()
) {
  ps_columns <- intersect(
    unique(c(
      all.vars(stats::terms(ps_mod)),
      all.vars(ps_mod$call$weights)
    )),
    names(data_full)
  )
  ps_complete <- stats::complete.cases(data_full[ps_columns])
  analysis <- stats::complete.cases(
    data_full[intersect(required, names(data_full))]
  )

  placed <- identical(sum(ps_complete), as.integer(n_ps)) &&
    identical(sum(analysis), as.integer(n_fitted)) &&
    !any(analysis & !ps_complete)
  if (!placed) {
    n_rows <- nrow(data_full)
    abort(
      c(
        "{.arg .data} must hold every row {.arg wt_mod} was fit to.",
        x = "{.arg wt_mod} was fit to {n_ps} observations and \\
        {.arg outcome_mod} to {n_fitted}; {.arg .data} has {n_rows} rows.",
        i = "The propensity score equations are read over every row \\
        {.arg wt_mod} was fit to, the rows with no outcome among them, so \\
        {.arg .data} has to hold those rows as well.",
        i = "Supply the data frame {.arg wt_mod} was fit to."
      ),
      error_class = "propensity_ipw_data_error",
      call = call
    )
  }

  ps_data <- data_full[ps_complete, , drop = FALSE]
  X <- NULL
  if (ps_design) {
    X <- ipw_rebuild_design(
      ps_mod,
      stats::delete.response(stats::terms(ps_mod)),
      ps_data,
      call = call
    )
    check_ipw_design_width(X, ps_mod, call = call)
  }

  list(
    data = ps_data,
    exposure = ps_data[[exposure_name]],
    X = X,
    observed = analysis[ps_complete],
    data_rows = ipw_data_rows_record(nrow(data_full), which(ps_complete))
  )
}

# The refusal for a route that would solve the propensity score equations again
# over the rows the outcome model was fit to, when those are not the rows the
# propensity score model was fit to. Its estimate would be that of a propensity
# score model fit to the outcome model's rows, which is not the model the
# weights came from, and its variance would be that other model's. Fewer rows
# are what a missing outcome leaves; more are what weights predicted for rows
# the propensity score model never read leave. `linearization` says whether
# `se_method = "linearization"` could take the call, as
# `ipw_linearization_offered()` reads it, and only when the outcome model has
# fewer rows. `se_method` is the
# route refusing the call, which for the linearization is only ever one whose
# outcome model has more rows.
abort_ipw_fewer_outcome_rows <- function(
  n_ps,
  n_fitted,
  linearization = FALSE,
  se_method = "mestimation",
  call = rlang::caller_env()
) {
  fewer <- n_fitted < n_ps
  abort(
    c(
      if (fewer) {
        "{.arg outcome_mod} must be fit to every row {.arg wt_mod} was fit to \\
        for {.val {se_method}} standard errors."
      } else {
        "{.arg wt_mod} must be fit to every row {.arg outcome_mod} was fit to \\
        for {.val {se_method}} standard errors."
      },
      x = "{.arg wt_mod} was fit to {n_ps} observations and \\
      {.arg outcome_mod} to {n_fitted}.",
      i = if (fewer) {
        "A missing outcome is the usual cause: the outcome model drops the \\
        row, and the propensity score model, which does not read the outcome, \\
        keeps it. Solving the propensity score equations again over the rows \\
        with an outcome would estimate another model than the one the weights \\
        came from."
      } else if (identical(se_method, "linearization")) {
        "Weights predicted from {.arg wt_mod} for rows it was not fit to are \\
        the usual cause. The linearization would read the propensity score \\
        equations over every row the outcome model was fit to, rows \\
        {.arg wt_mod} never read, and report standard errors that are too \\
        small."
      } else {
        "Weights predicted from {.arg wt_mod} for rows it was not fit to are \\
        the usual cause. Solving the propensity score equations over every row \\
        the outcome model was fit to would estimate another model than the one \\
        the weights came from."
      },
      i = if (fewer && linearization) {
        "{.code se_method = \"linearization\"}, with {.arg .data} holding \\
        every row {.arg wt_mod} was fit to, reads the propensity score model \\
        over its own rows."
      },
      i = "Refit {.arg wt_mod} on the rows {.arg outcome_mod} uses."
    ),
    error_class = "propensity_ipw_rows_mismatch_error",
    call = call
  )
}

# Whether a refusal may point to `se_method = "linearization"` for a binary
# exposure whose outcome model dropped rows: only where that call would run.
# It needs an outcome model it supports, no `.by`, an estimand it has influence
# functions for, and weights that are not stabilized, which it cannot rebuild
# over rows with no outcome. The estimand is read the way the call would read
# it, and one that cannot be read, which the call would refuse, offers nothing.
ipw_linearization_offered <- function(
  outcome_mod,
  exposure_name,
  wts,
  estimand = NULL,
  .by = NULL
) {
  if (
    !ipw_by_absent(.by) ||
      is_stabilized(wts) ||
      !is.null(numerator_model(wts)) ||
      !ipw_linearization_takes_outcome(outcome_mod, exposure_name)
  ) {
    return(FALSE)
  }
  resolved <- tryCatch(
    check_estimand(wts, estimand),
    error = function(e) NULL
  )
  isTRUE(resolved %in% c("ate", "att", "ato", "atm"))
}

# Whether `se_method = "linearization"` supports this outcome model: one of the
# exposure alone, with an intercept, as `check_ipw_linearization_outcome()`
# requires.
ipw_linearization_takes_outcome <- function(outcome_mod, exposure_name) {
  outcome_terms <- stats::terms(outcome_mod)
  identical(attr(outcome_terms, "term.labels"), exposure_name) &&
    identical(attr(outcome_terms, "intercept"), 1L)
}

# The exposure and the propensity score design, read off the fit rather than
# from a `.data` the caller supplied. Most classes keep their model frame, so
# the default reads each through the accessor that knows how to find it.
#
# `nnet::multinom()` keeps none: both `model.frame()` and `model.matrix()`
# rebuild one by re-evaluating the fitting call, so reading the two separately
# evaluates the fitting data twice. The method below builds the frame once and
# reads both from it, which matters whenever evaluating that call is expensive
# or has an effect of its own.
ipw_recover_ps_data <- function(ps_mod, ps_design = TRUE) {
  UseMethod("ipw_recover_ps_data")
}

#' @export
ipw_recover_ps_data.default <- function(ps_mod, ps_design = TRUE) {
  list(
    exposure = fmla_extract_left_vctr(ps_mod),
    ps_X = if (ps_design) model.matrix(ps_mod)
  )
}

#' @export
ipw_recover_ps_data.multinom <- function(ps_mod, ps_design = TRUE) {
  ps_frame <- stats::model.frame(ps_mod)

  list(
    exposure = ps_frame[[1]],
    frame = ps_frame,
    # The frame carries the terms it was built from, so the design comes out
    # of it without going back to the fitting call. The contrasts are the
    # fit's own, the way `model.matrix()` on a model that keeps its frame
    # takes them.
    ps_X = if (ps_design) {
      stats::model.matrix(
        stats::terms(ps_frame),
        ps_frame,
        contrasts.arg = ps_mod$contrasts
      )
    }
  )
}

# Terms per estimating equation in a fitted propensity model. A glm or lm has one
# equation and a coefficient vector as long as its design. nnet::multinom has one
# per non-reference level and returns a level-by-term matrix, except at two
# levels, where it returns that single row as a bare vector.
ipw_ps_terms_per_equation <- function(ps_mod) {
  coefs <- stats::coef(ps_mod)

  if (is.matrix(coefs)) ncol(coefs) else length(coefs)
}

# Variable names a model's right-hand side reads, so a rebuild from `.data` can
# be told which columns it needs before it goes looking for them.
#
# The cluster of a within-cluster model is read from `.data` as well.
ipw_model_covariates <- function(mod) {
  vars <- all.vars(stats::delete.response(stats::terms(mod)))
  if (inherits(mod, "within_logit")) {
    vars <- unique(c(vars, all.vars(mod$cluster_expr)))
  }
  vars
}

# The columns of `.data` the rebuilds read. Both models' covariates are needed,
# not just the exposure and the outcome: the designs are rebuilt from `.data`,
# and a covariate missing from it otherwise surfaces as a raw object-not-found
# from `model.matrix` rather than as the missing column it is.
#
# The outcome model's response contributes the variables it reads rather than
# the deparsed expression: a transformed response such as `log(y)` is computed
# from a column named `y`, and asking for one named `log` would report a column
# that could not exist under any correct `.data`.
#
# A numerator model is rebuilt from `.data` on the same terms, so the columns it
# reads join the set whenever the weights were stabilized on one.
ipw_required_columns <- function(
  ps_mod,
  outcome_mod,
  exposure_name,
  numerator_mod = NULL
) {
  unique(c(
    exposure_name,
    fmla_extract_left_vars(outcome_mod),
    ipw_model_covariates(ps_mod),
    ipw_model_covariates(outcome_mod),
    if (!is.null(numerator_mod)) ipw_model_covariates(numerator_mod)
  ))
}

# The rows of `.data` the models were fit to, when `.data` is the longer frame
# they were given. The columns the rebuilds read are the columns the model
# frames were built from, so the rows complete across all of them are the rows
# every fit kept. The restriction is made only when that count is exactly the
# number of observations the outcome model was fit to: a frame that is longer
# for any other reason is left as it arrived, for the row-count report to name.
#
# Matching counts also settle which rows those are. A model frame drops the rows
# incomplete over the columns that model reads, and those columns are among the
# ones swept here, so the rows dropped by the fit are among the rows dropped
# here; equal counts make the two sets the same.
#
# The result holds the frame as `data` and, beside it as `rows`, the record of
# which rows of `.data` it holds, so that a cluster vector as long as `.data`
# can be restricted to the same rows; see `ipw_data_rows_record()`. `rows` is
# `NULL` when no restriction was made.
restrict_ipw_data <- function(.data, columns, n_fitted) {
  unrestricted <- list(data = .data, rows = NULL)
  if (identical(nrow(.data), n_fitted)) {
    return(unrestricted)
  }

  present <- intersect(columns, names(.data))
  complete <- stats::complete.cases(.data[present])

  if (!identical(sum(complete), n_fitted)) {
    return(unrestricted)
  }

  list(
    data = .data[complete, , drop = FALSE],
    rows = ipw_data_rows_record(nrow(.data), which(complete))
  )
}

# Reject a `.data` that is missing values in a column the rebuilds read. Every
# design is rebuilt with `model.frame()`, which drops a row holding a missing
# value in any column it reads, while the weights come from the outcome model
# fit and the exposure and outcome values are read from `.data` itself, each
# keeping every row. The design and the vectors it multiplies then differ in
# length and are recycled against each other: base R warned twice that one
# object was not a multiple of the other, and the mismatch surfaced as weights
# that failed their consistency check, which reports how the weights were built
# when what was wrong was the frame that was passed.
#
# Only the columns the rebuilds read are swept. A column `.data` happens to
# carry and neither model consults is never in a model frame and cannot drop a
# row.
#
# A model fit on data with missing values dropped those rows itself, so its
# frame is shorter than the frame it was fit from and the row-count check above
# reports that first. This guard is for the `.data` that has the right number of
# rows and holes in it.
check_ipw_data_complete <- function(
  .data,
  columns,
  call = rlang::caller_env()
) {
  present <- intersect(columns, names(.data))
  missing_by_column <- vapply(
    present,
    function(nm) sum(is.na(.data[[nm]])),
    integer(1)
  )
  incomplete <- missing_by_column[missing_by_column > 0]

  if (length(incomplete) == 0) {
    return(invisible(TRUE))
  }

  cols <- names(incomplete)
  n_rows <- sum(Reduce(`|`, lapply(.data[cols], is.na)))

  abort(
    c(
      "{.arg .data} must have no missing values in the columns the models \\
      read.",
      x = "{.val {cols}} {?has/have} missing values in {.arg .data}.",
      x = "{n_rows} row{?s} of {.arg .data} {?is/are} incomplete, and the \\
      rebuilds drop {?it/them}.",
      i = "Every design {.fun ipw} rebuilds from {.arg .data} drops a row that \\
      is missing a value, while the weights, the exposure, and the outcome \\
      values keep every row, so the two are then recycled against each other.",
      i = "Supply the data the models were fit to, or drop the incomplete rows \\
      and refit both models on what is left."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# Reject a model whose design has columns it could not separate. `lm` and `glm`
# pivot such a column out of the fit and record `NA` for its coefficient, while
# `model.matrix()` keeps returning the column, so the coefficient vector and the
# design disagree in a way only the `NA` shows.
#
# The `NA` is what reaches `ipw()`, and it is the whole signal: nothing here
# measures the design's rank or its conditioning, because a fit that kept a
# coefficient for every column carries no `NA` however badly conditioned it is,
# and one that dropped a column carries one however the dependence arose. An
# exact duplicate and a copy perturbed below the pivot tolerance are both
# dropped, so both are caught.
#
# Untreated, the `NA` propagated differently per model and per path, and none of
# the reports named a model or a column. From the propensity model it reached
# the rebuilt propensity scores, and from there the count of saturated scores
# and an `if`, which stopped with "missing value where TRUE/FALSE needed"; on
# the linearization path it reached a solve, which reported an exactly singular
# system from LAPACK; for a continuous exposure it reached the recomputed
# weights, which disagreed with the supplied ones and were reported as a
# disagreement about the estimand. From the outcome model it reached the seeded
# starting values, and the M-estimator reported that `stacked_equations`
# returned non-finite values at `init`.
#
# `nnet::multinom` optimizes rather than pivots, so it returns finite
# coefficients for a dependent column and is passed here. Its design and its
# coefficient matrix still agree, which is what this guard is about.
#
# The coefficients are taken rather than the model, because the outcome model's
# are already read into the spec by the time this runs on that side.
#
# `arg` is the argument the model arrived in and `component`, where a route has
# one, is the component it was read for: two stabilized components both arrive
# in `stabilize`, so the argument alone would not say which fit is refused.
check_ipw_model_rank <- function(
  coefs,
  arg,
  component = NULL,
  call = rlang::caller_env()
) {
  if (is.matrix(coefs)) {
    dropped <- colnames(coefs)[apply(!is.finite(coefs), 2, any)]
  } else {
    dropped <- names(coefs)[!is.finite(coefs)]
  }

  if (length(dropped) == 0) {
    return(invisible(TRUE))
  }

  label <- ipw_model_arg_label(arg, component)

  consequence <- if (identical(arg, "wt_mod")) {
    "{.fun ipw} rebuilds the propensity scores by multiplying the fitted \\
    coefficients against that design, so a column with no coefficient leaves \\
    every score undefined."
  } else if (identical(arg, "stabilize")) {
    "{.fun ipw} rebuilds the numerator of the weights by multiplying the \\
    fitted coefficients against that design, so a column with no coefficient \\
    leaves every numerator undefined."
  } else {
    "{.fun ipw} estimates the marginal means by multiplying the fitted \\
    coefficients against that design, so a column with no coefficient leaves \\
    every predicted outcome undefined."
  }

  abort(
    c(
      paste0(
        label,
        " must have a coefficient for every column of its design."
      ),
      x = paste0(label, " has no fitted coefficient for {.val {dropped}}."),
      i = "A model reports that for a column its design cannot separate from \\
      the others: the column is a linear combination of them, exactly or to \\
      within the tolerance the fit pivots at, so the fit has no unique \\
      solution for it and drops it.",
      i = consequence,
      i = paste0(
        "Refit ",
        label,
        " without the redundant column{?s}, or combine {?it/them} with the \\
        column{?s} {?it duplicates/they duplicate}."
      )
    ),
    error_class = "propensity_ipw_rank_error",
    call = call
  )
}

# Require a design rebuilt from `.data` to be as wide as the one the model it
# belongs to was fit to. Everything downstream multiplies the two together
# positionally: the propensity scores, the numerator a stabilizing model
# reports, the stacked score blocks, and, for a categorical exposure, the
# coefficient names built by pairing each level with each design column. A width
# that disagrees produced a raw error about a names attribute or a
# non-conformable multiply, neither of which mentions `.data`.
#
# A column whose type differs between the fitting data and `.data` is rejected
# before this by check_ipw_data_types(), which names the column and both types
# and is the more specific diagnosis, and a factor supplied at levels the fit
# never saw is refused where it is re-leveled. What is left for a count to catch
# is a matrix-valued column, which the type sweep has no coding to compare and
# which carries no levels to be re-leveled against, so a frame holding one of
# another width reaches here as a design wider than the coefficients it
# multiplies.
#
# `arg` is the argument the model arrived in, the propensity score model and a
# numerator model reaching the same failure and needing the same report of it,
# each naming the fit the caller would have to look at. `component` names the
# component that fit was read for, which the joint route has and the
# single-treatment routes do not.
check_ipw_design_width <- function(
  design,
  mod,
  arg = "wt_mod",
  component = NULL,
  call = rlang::caller_env()
) {
  n_fitted <- ipw_ps_terms_per_equation(mod)

  if (!identical(ncol(design), n_fitted)) {
    label <- ipw_model_arg_label(arg, component)

    abort(
      c(
        paste0(
          "{.arg .data} must rebuild the design ",
          label,
          " was fit to."
        ),
        x = "The design rebuilt from {.arg .data} has {ncol(design)} \\
        column{?s}.",
        x = paste0(
          label,
          " was fit with {n_fitted} coefficient{?s} per equation."
        ),
        i = "A column whose type differs from the fitting data is the usual \\
        cause: a factor expands to one column per non-reference level where a \\
        numeric takes one."
      ),
      error_class = "propensity_ipw_data_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Reject a `.data` column whose type contradicts the type either model was fit
# on. A fit records each variable's class, and every design rebuilt from `.data`
# is rebuilt under the coding that class implies: a numeric column takes one
# design column, while a factor, ordered factor, character, or logical column
# expands into one column per non-reference level and carries the fit's contrast
# coding. Supplying the other kind therefore either fails to multiply the
# coefficients at all or, when the two happen to be the same width, multiplies
# them by different numbers with nothing signaled. Both directions died raw: a
# factor-fit column supplied as numeric as "contrasts apply only to factors", a
# numeric-fit column supplied as a factor as a non-conformable multiply, and a
# numeric-fit column supplied as a two-level factor or as a logical not at all.
#
# Both models are swept, and the outcome model's response with them. This runs
# before the propensity design is rebuilt and before the outcome model's
# counterfactual designs are built on every path, so an outcome-only covariate is
# caught on its way to the same failure. A numerator model is swept on the same
# terms, its design being rebuilt from `.data` as well: a column it alone reads
# has no other model to be compared through, and left out of the sweep it
# reached the rebuild as whatever type it arrived as.
#
# A name that is not a column of `.data`, `factor(x)` say, is skipped: it is a
# term recorded under a call rather than a variable this can compare, and the
# rebuild reaches it with the column it reads untouched.
#
# The exposure is swept too. Its fitted type comes from the propensity model,
# whose response it is, and the counterfactual rebuild overwrites the supplied
# column, so a type that disagrees is a mistake there for the same reason it is
# anywhere else. What the written value has to carry beyond its type is the
# binary path's own check.
#
# Only the first offending column is reported: the fix is a recoding of that
# column, after which the guard runs again over the rest.
# `models` is every fit whose design is rebuilt from `.data`, keyed by the
# argument each arrived in, which is what a report of a column names. The
# single-treatment routes name one propensity score model and one numerator
# model; the joint route names each treatment model by the treatment it fits,
# since a reader told to look at `wt_mod` there would be told to look at the
# container the models arrived in.
check_ipw_data_types <- function(
  .data,
  models,
  outcome_mod,
  call = rlang::caller_env()
) {
  fitted <- ipw_fitted_classes(models)
  fitted <- fitted[names(fitted) %in% names(.data)]
  response <- fmla_extract_left_chr(outcome_mod)

  for (column in names(fitted)) {
    fit_class <- fitted[[column]]
    supplied <- stats::.MFclass(.data[[column]])

    mismatch <- if (identical(column, response)) {
      # The response is not a design column. It is converted by
      # ipw_outcome_numeric(), which indicator-codes a factor against its first
      # level and uses the values themselves otherwise, so what has to agree is
      # which of those two conversions applies.
      !identical(
        fit_class %in% c("factor", "ordered"),
        supplied %in% c("factor", "ordered")
      ) ||
        !supplied %in% c("factor", "ordered", "numeric", "logical")
    } else {
      !ipw_types_interchangeable(fit_class, supplied)
    }

    if (mismatch) {
      abort_ipw_type_mismatch(
        column = column,
        fit_class = fit_class,
        supplied = .data[[column]],
        supplied_class = supplied,
        models = models,
        response = identical(column, response),
        call = call
      )
    }
  }

  invisible(TRUE)
}

# The fits a `.data` guard reads, keyed by the argument each arrived in and with
# the arguments that carry no model dropped. Order is the order the guards read
# them in, so it is the order a report of a column several fits read names them
# in.
ipw_fit_args <- function(...) {
  models <- list(...)

  models[!vapply(models, is.null, logical(1))]
}

# The class each model recorded for every variable it reads, keyed by variable
# name. The models arrive in the order the guard reads them, the propensity
# score models first so the exposure, which is one model's response, is
# described by the fit that owns it, and the numerator models last, so that they
# contribute the columns they alone read and describe no column another model
# already accounts for. Classes a design has no coding for are dropped rather
# than compared.
ipw_fitted_classes <- function(models) {
  classes <- do.call(
    c,
    unname(lapply(models, function(mod) {
      attr(stats::terms(mod), "dataClasses")
    }))
  )
  classes <- classes[!duplicated(names(classes))]

  classes[classes %in% names(ipw_class_nouns)]
}

# The levels a fit recorded for one variable, read across the fits in the order
# the guard reads them. A variable no fit recorded levels for has none, which is
# every numeric column and every column recorded under a call.
ipw_fitted_levels <- function(models, column) {
  for (mod in models) {
    levels <- mod$xlevels[[column]]

    if (!is.null(levels)) {
      return(levels)
    }
  }

  NULL
}

# Whether a `.data` column of class `supplied` rebuilds the design the fit
# recorded under `fit_class`.
#
# A fit that recorded levels for a column rebuilds it by re-leveling the values
# it is handed against the levels it recorded, so what a supplied column has to
# carry is values that name those levels. A factor, an ordered factor, and a
# character vector all do, and are interchangeable.
#
# A logical column does not, and it is rejected however its values line up. It
# has no levels to re-level, so `model.matrix()` codes it on its own terms,
# `FALSE` first, and the design lands on whichever mapping that gives. Against a
# two-level fitted factor the widths agree and nothing further notices: an
# aligned logical reproduces the fitted design by coincidence, while one whose
# `TRUE` marks the fit's first level silently swaps the two levels'
# coefficients and moves the estimates. The rejection is keyed on the type
# rather than on the values, because a logical column carries nothing that says
# which level its `TRUE` was meant to name.
#
# The same rejection runs the other way. A fit that recorded a logical column
# recorded no levels either, so it took `FALSE` as its reference and the design
# rebuilt from `.data` has to arrive on that same coding. A factor, an ordered
# factor, and a character vector all bring their own reference: the widths
# agree, and the design lands on whichever level sorts or declares first, which
# is the fitted coding only by coincidence. A factor declaring `TRUE` before
# `FALSE` reproduces the fitted design reversed and moves the estimates with
# nothing signaled, and a character column matches only when its values happen
# to sort the way `FALSE` and `TRUE` do.
#
# Everything else is compared by the coding its class implies, which is what
# decides how many design columns it takes.
ipw_types_interchangeable <- function(fit_class, supplied) {
  leveled <- c("factor", "ordered", "character")

  if (fit_class %in% leveled) {
    return(supplied %in% leveled)
  }

  if (identical(fit_class, "logical")) {
    return(identical(supplied, "logical"))
  }

  identical(ipw_design_coding(fit_class), ipw_design_coding(supplied))
}

# The design coding a class implies: one column, or one column per non-reference
# level.
ipw_design_coding <- function(class) {
  if (class %in% c("factor", "ordered", "character", "logical")) {
    "categorical"
  } else if (identical(class, "numeric")) {
    "numeric"
  } else {
    class
  }
}

ipw_class_nouns <- c(
  numeric = "numeric column",
  factor = "factor",
  ordered = "ordered factor",
  character = "character vector",
  logical = "logical vector"
)

ipw_class_articles <- c(
  numeric = "a numeric vector",
  factor = "a factor",
  ordered = "an ordered factor",
  character = "a character vector",
  logical = "a logical vector"
)

abort_ipw_type_mismatch <- function(
  column,
  fit_class,
  supplied,
  supplied_class,
  models,
  response,
  call = rlang::caller_env()
) {
  fit_noun <- ipw_class_nouns[[fit_class]]
  fit_article <- ipw_class_articles[[fit_class]]
  supplied_noun <- if (supplied_class %in% names(ipw_class_nouns)) {
    ipw_class_nouns[[supplied_class]]
  } else if (is.matrix(supplied) && identical(ncol(supplied), 1L)) {
    "one-column matrix"
  } else if (is.matrix(supplied)) {
    paste("matrix with", ncol(supplied), "columns")
  } else {
    paste(class(supplied)[[1]], "vector")
  }
  supplied_article <- if (supplied_class %in% names(ipw_class_articles)) {
    ipw_class_articles[[supplied_class]]
  } else {
    paste("a", supplied_noun)
  }

  if (response) {
    abort(
      c(
        "{.arg .data} must supply the outcome {.val {column}} as the \\
        {fit_noun} {.arg outcome_mod} was fit on.",
        x = "{.arg .data} has {.val {column}} as {supplied_article}.",
        x = "{.fun ipw} reads the outcome values from {.arg .data}: a factor \\
        response becomes an indicator for its non-first levels and any other \\
        response is used as its own values, so the two are not \\
        interchangeable.",
        i = "Supply {.val {column}} as that {fit_noun}."
      ),
      error_class = "propensity_ipw_data_error",
      call = call
    )
  }

  # The arguments the fits that read this column arrived in, so that a column
  # only one of them reads names the fit the caller would have to change rather
  # than the ones that never saw it. A route naming two models under one
  # argument, as the joint route's components name `stabilize`, reports that
  # argument once.
  reads_column <- vapply(
    models,
    function(mod) {
      column %in% names(attr(stats::terms(mod), "dataClasses"))
    },
    logical(1)
  )
  fit_args <- unique(names(models)[reads_column])
  fit_levels <- ipw_fitted_levels(models, column)

  recorded <- if (is.null(fit_levels)) {
    "{.arg {fit_args}} recorded {.val {column}} as {fit_article}, and the \\
    designs rebuilt from {.arg .data} use that coding."
  } else {
    "{.arg {fit_args}} recorded {.val {column}} as {fit_article} with the \\
    levels {.val {fit_levels}}, and the designs rebuilt from {.arg .data} use \\
    that coding."
  }

  abort(
    c(
      "{.arg .data} must supply {.val {column}} as the {fit_noun} the models \\
      were fit with.",
      x = "{.arg .data} has {.val {column}} as {supplied_article}.",
      x = recorded,
      i = "Supply {.val {column}} as that {fit_noun}, or refit the models on \\
      the {supplied_noun}."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# Clear the contrasts attribute from the named columns of a data frame. Only for
# rebuilds that pass the coding separately through `contrasts.arg`, where the
# attribute duplicates it. Columns not present are skipped, so a fit whose
# covariates are absent from the data still reaches the error model.matrix
# raises rather than one from here.
drop_contrasts_attrs <- function(data, cols) {
  for (nm in intersect(cols, names(data))) {
    attr(data[[nm]], "contrasts") <- NULL
  }

  data
}

# Rebuild a fitted model's design from a supplied data frame, under the levels
# the fit recorded. Left to itself, `model.matrix()` takes each categorical
# column's levels from the values in front of it: a character column is ordered
# alphabetically and a factor is taken at whatever order it declares. Either one
# pairs each level with another level's coefficient, which the multiply cannot
# see, so the fit's own `xlevels` decide instead. Its contrast coding is passed
# separately, because re-leveling a column drops the attribute that carries it,
# and the attribute on the supplied column is dropped first so the two cannot
# disagree. NULL, for a factor-free fit, is `contrasts.arg`'s default.
#
# The frame is built first and re-leveled afterwards rather than handing `xlev`
# to `model.frame()`, which does the same work but reports two situations in its
# own vocabulary: a value the fit never saw stops it with a message naming
# neither `.data` nor `ipw()`, and a column that is neither a factor nor a
# character vector makes it warn that a variable is not a factor, when what is
# wrong there is the column's type. A column the fit recorded levels for reaches
# this as a factor, an ordered factor, or a character vector, because
# check_ipw_data_types() rejects every other type for such a column and names
# both types when it does.
ipw_rebuild_design <- function(
  mod,
  mod_terms,
  data,
  call = rlang::caller_env()
) {
  # An additive fit's design is a smooth basis rather than the columns its
  # formula names, and the basis is a property of the fit rather than of the
  # rows in front of it, so the fit is asked to evaluate its own at the supplied
  # rows. `model.matrix()` on such a fit asks the same question of the rows it
  # was fit to, which is what makes the two routes the same design.
  if (inherits(mod, "gam")) {
    return(stats::predict(mod, newdata = data, type = "lpmatrix"))
  }

  frame <- stats::model.frame(
    mod_terms,
    data = drop_contrasts_attrs(data, names(mod$contrasts))
  )
  frame <- ipw_relevel_frame(frame, mod$xlevels, call = call)

  design <- model.matrix(mod_terms, data = frame, contrasts.arg = mod$contrasts)

  # A within-cluster model has no intercept, since its clusters take its
  # place, and its terms keep one only so that its factors are coded against
  # a reference level.
  if (inherits(mod, "within_logit")) {
    design <- design[, colnames(design) != "(Intercept)", drop = FALSE]
  }

  design
}

# Re-level the categorical columns of a rebuilt model frame to the levels the
# fit recorded, rejecting a value the fit never saw. A column the fit recorded
# levels for arrives as a factor, an ordered factor, or a character vector;
# anything else is left alone, because its type is the disagreement rather than
# its levels.
#
# A level the supplied column declares but no observation carries is dropped
# here, which is what the fits themselves do, so a column that declares one
# rebuilds the design the model was fit to. A level an observation does carry
# has no coefficient to multiply and is rejected.
#
# The frame is keyed by the fit's own variable names, which are the deparsed
# model variables, so a term recorded under a call rather than a column, such as
# `factor(x)`, is re-leveled here too: the call has been evaluated by the time
# the frame exists.
ipw_relevel_frame <- function(frame, xlev, call = rlang::caller_env()) {
  for (nm in intersect(names(xlev), names(frame))) {
    column <- frame[[nm]]

    if (!is.factor(column) && !is.character(column)) {
      next
    }

    levs <- xlev[[nm]]
    values <- as.character(column)
    unseen <- unique(values[!is.na(values) & !values %in% levs])

    if (length(unseen) > 0) {
      abort_ipw_new_levels(nm, unseen, levs, call = call)
    }

    frame[[nm]] <- factor(values, levels = levs, ordered = is.ordered(column))
  }

  frame
}

abort_ipw_new_levels <- function(
  term,
  unseen,
  levs,
  call = rlang::caller_env()
) {
  abort(
    c(
      "{.arg .data} must hold only the levels the models were fit on.",
      x = "{.code {term}} takes the value{?s} {.val {unseen}} in {.arg .data}.",
      x = "The models were fit with {.code {term}} at {.val {levs}}, and the \\
      designs rebuilt from {.arg .data} carry one column per non-reference \\
      level of that set, so a value outside it has no coefficient to multiply.",
      i = "Supply the data the models were fit to, or refit them on data that \\
      holds every level you want represented."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# Build one counterfactual outcome design. On the `.data` route the design is
# rebuilt from the supplied frame, so every term is re-evaluated at the exposure
# value written into it and re-leveled against the fit. Without `.data` the
# design comes from the outcome model's own model frame, which carries its terms
# attribute: `model.matrix()` then reads the columns already in it and evaluates
# nothing, so a term recorded under a call keeps its fitted values whatever is
# written beside them. check_ipw_exposure_rebuild() rejects such a term on that
# route for exactly that reason.
ipw_counterfactual_design <- function(
  outcome_mod,
  mod_terms,
  data,
  rebuilt,
  call = rlang::caller_env()
) {
  if (rebuilt) {
    return(ipw_rebuild_design(outcome_mod, mod_terms, data, call = call))
  }

  model.matrix(mod_terms, data = data, contrasts.arg = outcome_mod$contrasts)
}

# Require the response column supplied in `.data` to induce the coding the
# outcome model was fit under. ipw_outcome_numeric() indicator-codes a factor
# response against its first level, following `glm`, so the level the fit treats
# as the failure has to come first here as well. A response re-leveled the other
# way is the same values under the opposite coding: on the M-estimation path
# every estimate comes back with its sign reversed, and on the linearization
# path the point estimates stay, because they are the outcome model's own
# predictions, while the standard errors move with the response values that feed
# the influence functions.
#
# Only the first level decides the conversion, so only the first level is
# compared. A column that declares further levels the fit never saw, or that
# orders the rest differently, codes every observation the way the fit did.
#
# Silent for a fit whose response carries no levels, which covers a numeric or
# logical response and a response written as a transformation, and silent for a
# supplied response that is not a factor, whose type contradicts the fit and is
# rejected before this by check_ipw_data_types().
check_ipw_response_levels <- function(
  outcome,
  fit_levels,
  response_name,
  call = rlang::caller_env()
) {
  if (is.null(fit_levels) || !is.factor(outcome)) {
    return(invisible(TRUE))
  }

  supplied <- levels(outcome)

  # A factor that declares no levels holds nothing but missing values, so it has
  # no first level to compare and codes no observation at all. Left to the
  # comparison below it stopped as a subscript out of bounds.
  if (length(supplied) == 0) {
    abort(
      c(
        "{.arg .data} must supply the outcome {.val {response_name}} on the \\
        levels {.arg outcome_mod} was fit with.",
        x = "{.arg .data} has {.val {response_name}} as a factor that declares \\
        no levels, so every observation's outcome is missing.",
        i = "{.arg outcome_mod} was fit with {.val {fit_levels}}.",
        i = "Supply {.val {response_name}} as a factor on those levels, or \\
        supply the data the models were fit to."
      ),
      error_class = "propensity_ipw_data_error",
      call = call
    )
  }

  if (identical(supplied[[1L]], fit_levels[[1L]])) {
    return(invisible(TRUE))
  }

  fit_first <- fit_levels[[1L]]
  supplied_first <- supplied[[1L]]

  abort(
    c(
      "{.arg .data} must supply the outcome {.val {response_name}} with the \\
      level {.arg outcome_mod} was fit to treat as the failure first.",
      x = "{.arg .data} declares {.val {supplied_first}} first; \\
      {.arg outcome_mod} was fit with {.val {fit_first}} first.",
      x = "{.fun ipw} codes a factor outcome as an indicator for its non-first \\
      levels, following {.fun glm}, so the two orders describe opposite \\
      outcomes and every estimate reverses.",
      i = "Re-level {.val {response_name}} so {.val {fit_first}} comes first, \\
      or supply the data the models were fit to."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# Require the exposure column supplied in `.data` to carry the level order the
# propensity score model was fit under. The binary path takes the second sorted
# value of the exposure as the exposed group, which for a factor is the second
# level it declares, and the counterfactual designs, the recoded exposure, and
# the influence functions all read that coding. A column re-leveled the other
# way therefore contrasts the levels in the opposite direction. It did error,
# at the weight-consistency preflight, because weights recomputed under the
# reversed coding no longer match the ones that fit the outcome model, but that
# message is about how the weights were built rather than about `.data`.
#
# Levels the fit never saw are tolerated wherever they sit, since no observation
# carries them and `sort(unique())` cannot reach them. What has to hold is that
# the fitted levels keep their fitted order.
#
# The exposure is the propensity model's response, so `xlevels` never records
# it and the fitted frame is the only place its levels are kept; a model that
# cannot rebuild that frame leaves nothing to compare and is passed. A supplied
# column that is not a factor declares no order in levels of its own, so it is
# left to the route that reads it: on the binary path a numeric column is
# rejected by check_ipw_data_types() and a character one by
# check_ipw_binary_exposure_coding(), while the joint route, which writes no
# counterfactual exposure column and so can rebuild from either coding, compares
# the order such a column's values imply in
# check_ipw_joint_models_treatment_levels().
#
# The categorical path has no counterpart. It resolves the supplied column
# against `ps_mod$lev` before anything reads it, so the order it declares says
# nothing there.
#
# `arg` is the argument the model arrived in. The joint route names each
# component by the treatment it fits, since `wt_mod` there is the container the
# two treatment models arrived in and a reader sent to it would be sent to the
# wrong thing.
check_ipw_exposure_levels <- function(
  exposure,
  ps_mod,
  exposure_name,
  arg = "wt_mod",
  call = rlang::caller_env()
) {
  fit_levels <- ipw_fitted_response_levels(ps_mod)

  if (is.null(fit_levels) || !is.factor(exposure)) {
    return(invisible(TRUE))
  }

  supplied <- levels(exposure)

  if (identical(intersect(supplied, fit_levels), fit_levels)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg .data} must supply {.val {exposure_name}} on the levels \\
      {.arg {arg}} was fit with, in that order.",
      x = "{.arg .data} declares {.val {supplied}}; {.arg {arg}} was fit on \\
      {.val {fit_levels}}.",
      x = "{.fun ipw} treats the second level of a binary exposure as the \\
      exposed group, so a different order contrasts the levels the other way \\
      round.",
      i = "Re-level {.val {exposure_name}} to the order {.arg {arg}} was fit \\
      with, or supply the data the models were fit to."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# The levels a fitted model recorded for its response, or NULL if it has none or
# if the frame that holds them cannot be rebuilt. A response is not a design
# column, so `xlevels` never carries it.
ipw_fitted_response_levels <- function(mod) {
  frame <- tryCatch(stats::model.frame(mod), error = function(e) NULL)

  if (is.null(frame)) {
    return(NULL)
  }

  levels(stats::model.response(frame))
}

# Resolve the exposure to a factor whose levels are ordered the way the fitted
# multinomial model orders them. nnet::multinom records its training levels in
# `lev` and lays its coefficient rows out in that order, so that order governs
# the indicator matrix, the coefficient naming, the counterfactual designs, and
# the reference level. The exposure column reaching this point carries no such
# guarantee: a character column orders alphabetically and a factor can be
# releveled, either of which would silently disagree with the coefficients. A
# model that carries no `lev` leaves nothing to resolve against, so the column's
# own ordering is used, as it was before.
ipw_categorical_exposure_factor <- function(
  exposure,
  lev,
  exposure_name,
  call = rlang::caller_env()
) {
  if (is.null(lev)) {
    return(as.factor(exposure))
  }

  values <- as.character(exposure)
  unknown <- unique(values[!is.na(values) & !values %in% lev])
  if (length(unknown) > 0) {
    abort(
      c(
        "{.arg {exposure_name}} holds values the propensity score model was \\
        not fit on.",
        x = "{.val {unknown}} {?is/are} not among the model's levels.",
        i = "The model was fit on {.val {lev}}.",
        i = "Supply data whose {.arg {exposure_name}} holds only those levels."
      ),
      error_class = "propensity_ipw_exposure_error",
      call = call
    )
  }

  factor(values, levels = lev)
}

# The reference-first indicator matrix a multinomial score reads, one column per
# level in the factor's own order, which is the order the fit laid its
# coefficient rows out in. `deli::ee_mlogit()` reads the reference level from the
# first column, and the categorical weight reads each unit's denominator off the
# column belonging to the level it took, so both are written against this one
# coding rather than each building its own.
ipw_categorical_indicator <- function(exposure) {
  levs <- levels(exposure)

  vapply(
    levs,
    function(l) as.integer(exposure == l),
    integer(length(exposure))
  )
}

# The coefficients of a fitted multinomial, flattened the way the stacked system
# carries them: level-major and term-minor, under `<level>:<term>` names. That is
# the layout of `as.vector(t(coef()))` and the order `nnet::multinom()` names its
# own covariance in. At two levels the fit returns its single row as a bare
# vector, which carries the terms but not the level it belongs to, so the level
# is read off the fit.
ipw_multinom_coefs <- function(fit) {
  coefs <- stats::coef(fit)

  if (is.matrix(coefs)) {
    levs <- rownames(coefs)
    term_names <- colnames(coefs)
    values <- as.vector(t(coefs))
  } else {
    levs <- fit$lev[-1]
    term_names <- names(coefs)
    values <- unname(coefs)
  }

  stats::setNames(values, ipw_name_categorical_coefs(levs, term_names))
}

ipw_spec_categorical <- function(
  ps_mod,
  outcome_mod,
  .data = NULL,
  estimand = NULL,
  .focal_level = NULL,
  .by = NULL,
  .cluster = NULL,
  call = rlang::caller_env()
) {
  assert_class(ps_mod, "multinom")
  assert_class(outcome_mod, c("glm", "lm"))
  check_ipw_offset(outcome_mod, call = call)
  check_ipw_outcome_response(outcome_mod, call = call)
  check_ipw_outcome_family(outcome_mod, call = call)

  # A focal level names a single exposure level. Reject a longer argument here,
  # before the membership check reaches an `&&` on a non-scalar and raises a raw
  # coercion error. A length-1 character or factor level, or NULL (ate has no
  # focal level), is left to the resolution and membership logic below.
  if (!is.null(.focal_level) && length(.focal_level) != 1) {
    abort(
      c(
        "{.arg .focal_level} must be a single exposure level.",
        x = "{.arg .focal_level} has length {length(.focal_level)}."
      ),
      error_class = "propensity_focal_level_error",
      call = call
    )
  }

  # A multinom fit with case weights would need a weighted score in the stacked
  # system; the ee_mlogit block is unweighted, so the fitted coefficients would
  # not sit at the score root and the estimates would drift. Which field holds
  # the prior weights is the class's own business, which the shared reader
  # settles; a multinom always carries a length-n vector of them, unit for an
  # unweighted fit.
  ps_weights <- ipw_model_prior_weights(ps_mod)
  if (!is.null(ps_weights) && !all(ps_weights == 1)) {
    abort(
      c(
        "{.fun ipw} does not support a propensity score model fit with case \\
        weights.",
        x = "The propensity score model was fit with non-unit {.arg weights}.",
        i = "Refit the propensity score model without {.arg weights}."
      ),
      error_class = "propensity_ipw_ps_weights_error",
      call = call
    )
  }

  exposure_name <- fmla_extract_left_chr(ps_mod)

  check_ipw_outcome_exposure(outcome_mod, exposure_name, call = call)
  check_ipw_outcome_exposure_class(outcome_mod, exposure_name, call = call)
  check_ipw_outcome_exposure_levels(
    outcome_mod,
    exposure_name,
    ps_mod$lev,
    call = call
  )

  # Read before the designs are built rather than with the rest of what the
  # weights record: a numerator model's design is rebuilt from `.data` alongside
  # them, so the columns it reads have to be among the ones the rebuild asks for
  # before it goes looking for them.
  wts <- extract_weights(outcome_mod)
  numerator_mod <- numerator_model(wts)

  extracted <- ipw_extract_ps_design(
    ps_mod,
    outcome_mod,
    .data = .data,
    exposure_name = exposure_name,
    exposure_type = "categorical",
    numerator_mod = numerator_mod,
    call = call
  )
  exposure <- extracted$exposure
  outcome <- extracted$outcome
  ps_X <- extracted$ps_X
  mm_data <- extracted$mm_data

  if (!identical(length(exposure), length(outcome))) {
    abort(
      c(
        "{.arg exposure} and {.arg outcome} must be the same length.",
        x = "{.arg exposure} is length {length(exposure)}",
        x = "{.arg outcome} is length {length(outcome)}"
      ),
      error_class = "propensity_length_error",
      call = call
    )
  }

  # Read the declaration before the exposure is resolved to a plain factor of
  # the fitted levels, which is what the rest of the path works on and what the
  # resolution returns. A joint exposure is a factor subclass, so everything
  # downstream fits it exactly as it fits any exposure over the same cells; what
  # the declaration changes is which rows are reported.
  declared <- exposure

  exposure <- ipw_categorical_exposure_factor(
    exposure,
    ps_mod$lev,
    exposure_name,
    call = call
  )
  levs <- levels(exposure)
  k <- length(levs)

  # Reference-first indicator matrix in factor-level order, matching the column
  # order deli::ee_mlogit expects (reference level in the first column).
  z_ind <- ipw_categorical_indicator(exposure)

  ps_coefs <- as.vector(t(stats::coef(ps_mod)))

  # A numerator model joins the stack the way the propensity score model does,
  # so it goes through the same guards and is refused on the same terms. Its
  # design is rebuilt from `.data` where the caller supplied one, over the rows
  # every other design here is built over.
  numerator_block <- ipw_categorical_numerator_block(
    numerator_mod,
    ps_mod,
    .data = if (!is.null(.data)) mm_data,
    call = call
  )
  if (!is.null(numerator_block)) {
    check_ipw_numerator_model(
      numerator_mod,
      numerator_block,
      exposure_name,
      length(exposure),
      call = call
    )
  }

  # Estimand resolution mirrors the binary path: reconcile the psw estimand
  # attribute with an explicit `estimand` argument via check_estimand(), which
  # asks for `estimand` when the weights carry no attribute and none is supplied.
  estimand <- check_estimand(wts, estimand, call = call)

  # Before the focal level is resolved, so a declared crossing is refused on the
  # estimand it was weighted for rather than on a focal level it would never
  # use, and before the fit that would otherwise report the vs-reference rows
  # for it without a word.
  check_ipw_joint_estimand(declared, estimand, call = call)

  # Focal level resolution: an explicit argument overrides the focal_category
  # attribute the weights carry. The att and atu estimands require a focal
  # level; without one there is nothing to contrast the reference against.
  focal_level <- if (is.null(.focal_level)) {
    attr(wts, "focal_category")
  } else {
    .focal_level
  }
  if (!is.null(focal_level) && !focal_level %in% levs) {
    abort(
      c(
        "{.arg .focal_level} must be one of the levels of \\
        {.arg {exposure_name}}.",
        x = "{.val {focal_level}} is not an exposure level.",
        i = "Available levels: {.val {levs}}."
      ),
      error_class = "propensity_focal_level_error",
      call = call
    )
  }
  if (estimand %in% c("att", "atu") && is.null(focal_level)) {
    abort(
      c(
        "A focal level is required for the {.val {estimand}} estimand with a \\
        categorical exposure.",
        i = "Supply {.arg .focal_level}, or fit {.arg outcome_mod} with \\
        weights created with a focal level so it is recorded on the weights."
      ),
      error_class = "propensity_focal_required_error",
      call = call
    )
  }

  # One counterfactual design per level: set the exposure factor to that level,
  # preserving all levels, and rebuild the outcome model matrix. The replacement
  # is a bare factor carrying no contrasts attribute, and the design multiplies
  # the outcome model's coefficients positionally, so the fit's own coding has
  # to be supplied through `contrasts.arg`. It keys by column name and overrides
  # the column, which is what lets an ordered fit's polynomial coding be
  # reproduced here from an unordered replacement.
  out_terms <- stats::delete.response(stats::terms(outcome_mod))
  x_cf <- lapply(levs, function(l) {
    d <- mm_data
    d[[exposure_name]] <- factor(l, levels = levs)
    ipw_counterfactual_design(
      outcome_mod,
      out_terms,
      d,
      rebuilt = !is.null(.data),
      call = call
    )
  })
  names(x_cf) <- levs

  check_ipw_outcome_design_width(x_cf, outcome_mod, call = call)
  check_ipw_counterfactual_designs(x_cf, levs, exposure_name, call = call)

  if (is_linear_regression(outcome_mod)) {
    family <- "gaussian"
    out_link <- "identity"
    contrasts <- "diff"
  } else {
    family <- "binomial"
    out_link <- outcome_mod$family$link
    contrasts <- c("rd", "log(rr)", "log(or)")
  }

  # A declared crossing replaces the vs-reference rows with the joint surface,
  # written in the two treatments rather than in the cells. It comes after the
  # contrasts because the measures its rows report are the whole-sample ones
  # without the odds ratio, which the surface omits in favor of the
  # collapsible scales.
  joint <- ipw_joint_plan(declared, setdiff(contrasts, "log(or)"))

  # Before `.by` is resolved, so the combination is refused rather than
  # diagnosed: a modifier the request will not be answered under is not worth
  # reporting the outcome model's missing interaction term about.
  check_ipw_joint_by(
    causalgenerics::is_joint_exposure(declared),
    .by,
    remedy = "Drop {.arg .by} to report the joint surface, or drop the \\
    declaration with {.code factor(x)} to report each cell against the \\
    reference cell within each subgroup.",
    call = call
  )

  # The strata a `.by` request names, on the same terms the binary path resolves
  # them: from `.data` when the caller supplied one and from the outcome model's
  # own frame otherwise, and after the contrasts because the measures reported
  # within a stratum are taken from the ones reported for the whole sample.
  # Every exposure level has to appear in every stratum, not merely two of them,
  # since each stratum reports the full set of contrasts.
  by <- ipw_resolve_by(
    .by,
    data = mm_data,
    exposure = exposure,
    exposure_levels = levs,
    exposure_name = exposure_name,
    outcome_mod = outcome_mod,
    contrasts = contrasts,
    wts = wts,
    call = call
  )

  ipw_spec_rows_check(
    list(
      exposure_type = "categorical",
      estimand = estimand,
      n = length(exposure),
      exposure = z_ind,
      exposure_levels = levs,
      ps = list(
        X = ps_X,
        link = NULL,
        coefs = ps_coefs,
        k = k
      ),
      stab = list(
        stabilized = is_stabilized(wts),
        score = stabilization_score(wts),
        # A numerator estimated by a model of the caller's is estimated again in
        # the stacked system, so the block carries the model's design, its
        # coefficients, and the number of levels its softmax reads them over
        # rather than the probabilities they evaluate to.
        model = numerator_block
      ),
      outcome = list(
        X = model.matrix(outcome_mod),
        y = ipw_outcome_numeric(outcome),
        family = family,
        link = out_link,
        coefs = stats::coef(outcome_mod),
        X_counterfactual = x_cf,
        weights = as.double(wts)
      ),
      contrasts = contrasts,
      by = by,
      cluster = ipw_resolve_cluster(
        .cluster,
        mm_data,
        outcome_mod,
        from_data = !is.null(.data),
        data_rows = extracted$data_rows,
        call = call
      ),
      joint = joint,
      focal_level = focal_level,
      reference_level = levs[[1]]
    ),
    extracted
  )
}

# `stacked` says which route the spec is being built for. A route that stacks
# estimating equations needs a propensity score model whose score it can write
# and weights it can differentiate, so it holds both to the registry's
# `stackable` gate and to the density refusal that goes with it. Resampling asks
# the models for nothing but a refit and the weights for nothing but their
# value, so it lifts both gates and forms no propensity score design. Every
# other requirement, the response, the offset, the marginal structural model's
# terms, the estimand, and the spread the weights were built at, is a
# requirement of the estimator rather than of the variance, and holds either
# way.
ipw_spec_continuous <- function(
  ps_mod,
  outcome_mod,
  .data = NULL,
  .cluster = NULL,
  estimand = NULL,
  stacked = TRUE,
  ps_model = NULL,
  alone = FALSE,
  call = rlang::caller_env()
) {
  assert_class(ps_mod, c("glm", "lm"))
  assert_class(outcome_mod, c("glm", "lm"))
  check_ipw_ps_response(ps_mod, call = call)
  check_ipw_offset(outcome_mod, call = call)
  check_ipw_outcome_response(outcome_mod, call = call)
  check_ipw_outcome_family(outcome_mod, call = call)
  check_ipw_continuous_outcome_link(outcome_mod, call = call)

  # The propensity score model decides which score the stacked system carries
  # and how the conditional mean is read back from it. A model this path has no
  # score for is refused here, whether because no equation describes it or
  # because the class is not one this path knows at all.
  #
  # A caller that has already read the model through the registry, which every
  # route reaching this one has, hands its entry over rather than having the
  # model read twice.
  if (is.null(ps_model)) {
    ps_model <- ipw_continuous_model(ps_mod, call = call)
  }
  if (stacked) {
    check_ipw_continuous_model(ps_model, call = call)
  }

  # A propensity model fit with prior case weights would need a weighted score in
  # the stacked system; the ee_regression ps block is unweighted, so the fitted
  # coefficients would not sit at the score root and the estimates would drift.
  # Which field holds them is the class's own business, which the shared reader
  # settles.
  ps_weights <- ipw_model_prior_weights(ps_mod)
  if (!is.null(ps_weights) && !all(ps_weights == 1)) {
    abort(
      c(
        "{.fun ipw} does not support a propensity score model fit with case \\
        weights.",
        x = "The propensity score model was fit with non-unit {.arg weights}.",
        i = "Refit the propensity score model without {.arg weights}."
      ),
      error_class = "propensity_ipw_ps_weights_error",
      call = call
    )
  }
  random_intercept <- identical(ps_model$kind, "gam_re")
  if (stacked) {
    check_ipw_re_rows(ps_mod, outcome_mod, ps_model$re, call = call)
    if (random_intercept) {
      warn_ipw_re_held(ps_model$re, call = call)
    }
  }

  exposure_name <- fmla_extract_left_chr(ps_mod)

  # The exposure the propensity score model was fit against and the residuals it
  # left, both over the model's own rows. The spread the conditional density was
  # read at and the moments a marginal numerator is the normal density of were
  # computed from exactly these when the weights were built, and `.data` can
  # leave fewer rows than the fit was made over. Read again over the rows that
  # remain they are different numbers, so they are carried from here rather than
  # recomputed where the seeds are written.
  #
  # Both are read off the fit rather than out of its model frame, which a fit
  # made with `model = FALSE` in a function whose frame is gone has none of: the
  # exposure is the conditional mean plus the residual around it, and both are
  # kept whatever the frame is. Reading them on the response scale is what puts
  # their sum on the exposure's own scale under a link. A fit made under
  # `na.exclude` pads both out to the length of the frame it was given rather
  # than to the rows it analyzed, so the padding is dropped the way
  # `continuous_sigma()` drops it.
  ps_fit_residuals <- as.double(stats::residuals(ps_mod, type = "response"))
  ps_fit_exposure <- as.double(stats::fitted(ps_mod)) + ps_fit_residuals
  ps_fit_kept <- !is.na(ps_fit_residuals)
  ps_fit_residuals <- ps_fit_residuals[ps_fit_kept]
  ps_fit_exposure <- ps_fit_exposure[ps_fit_kept]

  # Read before the designs are built rather than with the rest of what the
  # weights record: a numerator model's design is rebuilt from `.data` alongside
  # them, so the columns it reads have to be among the ones the rebuild asks for
  # before it goes looking for them. A route that only refits the models writes
  # no numerator score and rebuilds no design for one, so it asks `.data` for
  # nothing on its behalf.
  wts <- extract_weights(outcome_mod)
  numerator_mod <- if (stacked) numerator_model(wts)

  # Read from the record rather than from the ratio built below, which is not
  # built until the design work above it has said how many rows it is about to
  # be read over. All this decides is which remedy a frame-gone propensity model
  # is offered, and only the stacked route reads a design off that fit.
  integrated <- stacked &&
    identical(density_meta(wts)$numerator, "integrated")

  extracted <- ipw_extract_ps_design(
    ps_mod,
    outcome_mod,
    .data = .data,
    exposure_name = exposure_name,
    exposure_type = "continuous",
    counterfactual = FALSE,
    ps_design = stacked,
    ps_X = ps_model$design,
    numerator_mod = numerator_mod,
    integrated = integrated,
    outcome_rows = if (stacked) "refuse" else "ignore",
    call = call
  )
  exposure <- as.double(extracted$exposure)
  outcome <- extracted$outcome
  ps_X <- extracted$ps_X
  mm_data <- extracted$mm_data

  if (!identical(length(exposure), length(outcome))) {
    abort(
      c(
        "{.arg exposure} and {.arg outcome} must be the same length.",
        x = "{.arg exposure} is length {length(exposure)}",
        x = "{.arg outcome} is length {length(outcome)}"
      ),
      error_class = "propensity_length_error",
      call = call
    )
  }

  # A random intercept is stacked through its own block, read over the
  # analyzed rows: the shared columns of the design are the propensity score
  # design, the group of each row is read from the columns of the random
  # intercept, and the offset from the one `mgcv` attaches to the design. The
  # seed is the block's, with the variances beside the coefficients.
  re_fns <- NULL
  re_group <- NULL
  ps_coefs <- stats::coef(ps_mod)
  if (random_intercept && stacked) {
    re <- ps_model$re
    re_offset <- ipw_re_design_offset(ps_X, ipw_re_fit_offset(ps_mod))
    if (identical(re$route, "local")) {
      re_Z <- ps_X[, re$local_columns, drop = FALSE]
      re_group <- ipw_re_local_group(re_Z, re)
      ps_X <- ps_X[, re$shared_columns, drop = FALSE]
      re_fns <- ipw_re_gaussian_local_fns(
        re,
        ps_X,
        re_Z,
        exposure,
        re_group,
        re_offset
      )
    } else {
      re_group <- ipw_re_design_group(ps_X, re$intercept_columns)
      ps_X <- ps_X[, re$shared_columns, drop = FALSE]
      fns <- if (identical(re$criterion, "GCV")) {
        ipw_re_gcv_fns
      } else {
        ipw_re_gaussian_fns
      }
      re_fns <- fns(re, ps_X, exposure, re_group, re_offset)
    }
    ps_coefs <- re$init
  }

  # What ratio of densities the weights are, which is what the stacked system
  # has to rebuild. The record travels on the weights; weights that carry none
  # are read as the ratio every earlier version of the package built.
  ratio <- ipw_continuous_ratio(
    wts,
    length(exposure),
    stacked = stacked,
    call = call
  )

  # An integrated numerator is the conditional density averaged over the units
  # the propensity score model was fit to, so the average has to be rebuilt over
  # that model's rows rather than over the rows `.data` restricted the design
  # above to. Where the caller supplied no frame the two designs are one design
  # and nothing extra is read.
  ps_fit_X <- if (
    stacked &&
      !random_intercept &&
      !is.null(.data) &&
      identical(ratio$numerator, "integrated")
  ) {
    ipw_integrated_fit_design(ps_mod, ps_model, "wt_mod", call = call)
  }

  # A numerator model joins the stack the way the propensity score model does,
  # so it goes through the same registry and is refused on the same terms. A
  # route that only refits the models asks nothing of its score and takes it as
  # it is. Its design is rebuilt from `.data` where the caller supplied one,
  # over the rows every other design here is built over.
  numerator_block <- if (stacked) {
    ipw_numerator_model_block(
      numerator_mod,
      ratio$density,
      .data = if (!is.null(.data)) mm_data,
      call = call
    )
  }

  if (!is.null(numerator_block)) {
    check_ipw_numerator_model(
      numerator_mod,
      numerator_block,
      exposure_name,
      length(exposure),
      call = call
    )
  }

  # Membership first, so that a value naming no estimand at all is reported as
  # that on this path too. The restriction below says the estimand asked for is
  # not available here, which of a value that is not an estimand anywhere read
  # as though it were one and merely unsupported for this exposure type.
  check_estimand_known(estimand, from_weights = FALSE, call = call)

  # A continuous exposure supports the ate, ato, and dose_overlap estimands.
  # This guard fires before check_estimand() so an unsupported request errors
  # with its own class rather than as an estimand-versus-weights mismatch.
  supported <- ipw_continuous_estimands
  if (!is.null(estimand) && !estimand %in% supported) {
    abort(
      c(
        "{.fun ipw} supports the {.val {supported}} estimands for a \\
        continuous exposure.",
        x = "The {.val {estimand}} estimand is not available for a continuous \\
        exposure.",
        i = "Use {.code estimand = \"ate\"}, {.code estimand = \"ato\"}, or \\
        {.code estimand = \"dose_overlap\"}, or omit {.arg estimand}."
      ),
      error_class = "propensity_ipw_estimand_error",
      call = call
    )
  }
  estimand <- check_estimand(wts, estimand, call = call)

  # Dose-overlap weights are rebuilt from the density record they carry, with
  # the marginal numerator.
  if (identical(estimand, "dose_overlap")) {
    check_ipw_dose_overlap_record(wts, ratio, call = call)
  }

  # Overlap weights are rebuilt from the dose range and the scale they
  # recorded, which nothing else can recover.
  tilt <- if (identical(estimand, "ato")) {
    ipw_continuous_tilt_spec(
      ratio,
      exposure,
      ipw_continuous_fit_response(ps_mod, ps_fit_exposure, exposure),
      call = call
    )
  }

  # Marginal structural model term detection. Every term of the outcome model
  # that reads the exposure must read the exposure and nothing else. What such a
  # model reports is its own exposure coefficients, and a term reading a
  # covariate as well contributes a coefficient whose value depends on that
  # covariate, which no row of the table could name.
  #
  # The boundary is variable membership rather than the shape of the function,
  # so a dose-response curve written as `A + I(A^2)` or as `A + sin(A)` is a
  # model of the exposure alone and each of its coefficients is a row.
  out_X <- model.matrix(outcome_mod)
  term_labels <- attr(stats::terms(outcome_mod), "term.labels")
  term_vars <- lapply(term_labels, function(label) all.vars(str2lang(label)))
  reads_exposure <- vapply(
    term_vars,
    function(vars) exposure_name %in% vars,
    logical(1)
  )
  reads_more <- vapply(
    term_vars,
    function(vars) length(setdiff(vars, exposure_name)) > 0,
    logical(1)
  )
  check_ipw_msm_terms(
    term_labels[reads_exposure & reads_more],
    exposure_name,
    call = call
  )

  exposure_cols <- which(attr(out_X, "assign") %in% which(reads_exposure))
  check_ipw_msm_reported(exposure_cols, exposure_name, call = call)

  if (is_linear_regression(outcome_mod)) {
    family <- "gaussian"
    out_link <- "identity"
  } else {
    family <- "binomial"
    out_link <- outcome_mod$family$link
  }

  cluster <- ipw_re_cluster(
    ipw_resolve_cluster(
      .cluster,
      mm_data,
      outcome_mod,
      from_data = !is.null(.data),
      data_rows = extracted$data_rows,
      call = call
    ),
    ps_model$re,
    data = mm_data,
    group = re_group,
    n = length(exposure),
    call = call
  )

  # A fixed effect per cluster, as in `lm(a ~ x + factor(g))`, whose levels
  # each lie inside one cluster is profiled out of the stack through its own
  # block: the dose model's parameters are its within-level coefficients and
  # its residual variance, and the fixed effects are the level means those
  # coefficients leave.
  ps_penalty <- ps_model$penalty
  ps_reread <- character()
  within <- NULL
  if (stacked && !random_intercept) {
    within <- ipw_within_dose_block(
      ps_mod,
      ps_X,
      ps_coefs,
      ps_penalty,
      exposure,
      cluster,
      data = if (!is.null(.data)) mm_data
    )
  }
  if (!is.null(within)) {
    ps_X <- within$X
    ps_coefs <- within$coefs
    ps_reread <- within$reread
    ps_penalty <- within$penalty
    re_fns <- within$fns
    ps_fit_X <- NULL
  }

  # A dose model restricted to the units with a weight, `alone`, has a column
  # for each level only the units left out held, all zero over the rest. Where
  # no fixed effect is profiled out, those columns are left out of the stack.
  if (is.null(within) && alone && stacked && !random_intercept) {
    reduced <- ipw_within_dose_reduced(ps_X, ps_coefs, ps_penalty)
    ps_X <- reduced$X
    ps_coefs <- reduced$coefs
    ps_reread <- reduced$reread
    ps_penalty <- reduced$penalty
    if (!is.null(ps_fit_X)) {
      ps_fit_X <- ps_fit_X[, reduced$cols, drop = FALSE]
    }
  }

  ipw_spec_rows_check(
    list(
      exposure_type = "continuous",
      estimand = estimand,
      n = length(exposure),
      exposure = exposure,
      ps = list(
        X = ps_X,
        kind = ps_model$kind,
        link = ps_model$link,
        psi_loss = ps_model$psi_loss,
        psi_k = ps_model$psi_k,
        penalty = ps_penalty,
        coefs = ps_coefs,
        re = re_fns,
        fit_exposure = ps_fit_exposure,
        fit_residuals = ps_fit_residuals,
        fit_X = ps_fit_X,
        k = NULL,
        reread = ps_reread
      ),
      within = within$record,
      stab = list(
        stabilized = is_stabilized(wts),
        score = stabilization_score(wts),
        # A numerator estimated by a model of the caller's is estimated again in
        # the stacked system, so the block carries the model's design, its score,
        # and the coefficients it was fit at rather than the numerator they
        # evaluate to.
        model = numerator_block
      ),
      density = ratio$density,
      numerator = ratio$numerator,
      sigma = ratio$sigma,
      tilt = tilt,
      outcome = list(
        X = out_X,
        y = ipw_outcome_numeric(outcome),
        family = family,
        link = out_link,
        coefs = stats::coef(outcome_mod),
        X_counterfactual = NULL,
        weights = as.double(wts)
      ),
      contrasts = NULL,
      coefficients = ipw_continuous_coefficient_rows(
        exposure_cols,
        colnames(out_X),
        out_link,
        slope = ipw_reports_dose_slope(
          outcome_mod,
          out_X,
          term_labels[reads_exposure],
          exposure_cols,
          exposure_name,
          exposure
        ),
        estimand = estimand,
        call = call
      ),
      cluster = cluster,
      focal_level = NULL,
      reference_level = NULL
    ),
    extracted
  )
}

# What the stacked system reads from overlap weights for a dose, which it
# rebuilds from their record rather than from anything it recomputes.
#
# - The dose range and the scale of the tilt are the numbers the weights were
#   built with. A range recomputed from the dose model's fitted values plus its
#   residuals, which are not bit for bit the exposure, could move a unit at a
#   limit to the other side of it.
# - The in-range set is read from the exposure of the analyzed rows against the
#   recorded range, once.
# - The quantile rows of the two limits are fixed apart from the limits: `p` is
#   the share of the analyzed units at or below each limit, so the row is at
#   its root at the recorded limit, and `fhat` the density at the quantile from
#   `tilt_quantile_density()`, read over the dose model's own rows. A limit
#   whose density is infinite is one many units share, and it is held at its
#   recorded value.
#
# Weights with the estimand and no record, such as a `psw()` written by hand or
# plain numeric weights with `estimand = "ato"`, are refused: the trimming
# level is not recoverable from them.
ipw_continuous_tilt_spec <- function(
  ratio,
  exposure,
  fit_exposure,
  call = rlang::caller_env()
) {
  if (is.null(ratio$alpha) || is.null(ratio$dose_range)) {
    abort(
      c(
        "{.fun ipw} can't rebuild overlap weights for a continuous exposure \\
        that record no dose range.",
        x = "The weights supplied to {.arg outcome_mod} have the {.val ato} \\
        estimand and no record of the dose range or the scale they were built \\
        with.",
        i = "The trimming level is part of the estimand and can't be \\
        recovered from the weights themselves.",
        i = "Build the weights with {.fun wt_ato}."
      ),
      error_class = "propensity_ipw_estimand_error",
      call = call
    )
  }

  check_ipw_overlap_numerator(ratio$numerator, "wt_ato", call = call)

  dose_range <- ratio$dose_range
  inside <- exposure >= dose_range[1] & exposure <= dose_range[2]
  tilt <- list(
    alpha = ratio$alpha,
    dose_range = dose_range,
    log_tilt_max = ratio$log_tilt_max,
    inside = inside,
    held = c(FALSE, FALSE)
  )

  if (all(is.finite(dose_range))) {
    below <- t(outer(exposure, dose_range, "<="))
    p <- rowMeans(below)
    fhat <- tilt_quantile_density(fit_exposure, ratio$alpha, call = call)
    held <- is.infinite(fhat)
    centered <- p - below
    centered[held, ] <- 0
    tilt$held <- held
    tilt$rows <- list(
      qhat = dose_range,
      centered = centered,
      fhat = ifelse(held, 0, fhat),
      held = held
    )
  }

  tilt
}

# Overlap weights for a dose are rebuilt with the marginal or the integrated
# numerator. The record names the function that built the weights, `fn`, in the
# remedy.
check_ipw_overlap_numerator <- function(
  numerator,
  fn,
  weights = "overlap weights",
  call = rlang::caller_env()
) {
  if (numerator %in% c("marginal", "integrated")) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} supports {weights} for a continuous exposure with \\
      the {.val marginal} or {.val integrated} numerator only.",
      x = "The weights supplied to {.arg outcome_mod} record the \\
      {.val {numerator}} numerator.",
      i = "Build the weights with {.fun {fn}} and its default \\
      {.arg numerator}."
    ),
    error_class = "propensity_ipw_estimand_error",
    call = call
  )
}

# What the stacked system reads from dose-overlap weights is their density
# record: the family, the spread, and the numerator. Weights with the estimand
# and no record, such as a `psw()` written by hand or plain numeric weights
# with `estimand = "dose_overlap"`, are refused, since how the weights were
# built can't be read from the weights themselves.
check_ipw_dose_overlap_record <- function(
  wts,
  ratio,
  call = rlang::caller_env()
) {
  if (is.null(density_meta(wts))) {
    abort(
      c(
        "{.fun ipw} can't rebuild dose-overlap weights for a continuous \\
        exposure without a record of their density.",
        x = "The weights supplied to {.arg outcome_mod} have the \\
        {.val dose_overlap} estimand and no record of the density they were \\
        built with.",
        i = "Build the weights with {.fun wt_dose_overlap}."
      ),
      error_class = "propensity_ipw_estimand_error",
      call = call
    )
  }

  check_ipw_overlap_numerator(
    ratio$numerator,
    "wt_dose_overlap",
    weights = "dose-overlap weights",
    call = call
  )
}

# The exposure the dose model was fit to, over its own rows, read exactly where
# it can be. The density at the quantiles reads whether doses are tied, which
# the fitted values plus the residuals, `fallback`, need not say exactly. So it
# reads, in order:
#
# - the response the model recorded, in `y` or in its model frame;
# - the exposure `ipw()` extracted, where it covers the model's rows in their
#   order, as it does when `.data` holds the rows the model was fit to, or when
#   the model keeps no frame and the exposure is read from where it was fit;
# - `fallback`, which is over the model's rows whatever rows are analyzed.
#
# A candidate is read only when it has one value for each of the model's rows
# and agrees with `fallback` to rounding. An exposure over a subset of the rows
# never does, so a subset analysis reads the density over the whole fit.
ipw_continuous_fit_response <- function(ps_mod, fallback, exposure = NULL) {
  agrees <- function(candidate) {
    candidate <- suppressWarnings(as.double(candidate))
    length(candidate) == length(fallback) &&
      !anyNA(candidate) &&
      all(abs(candidate - fallback) <= 1e-8 * pmax(1, abs(fallback)))
  }

  response <- ps_mod[["y"]]
  if (is.null(response) && is.data.frame(ps_mod[["model"]])) {
    response <- stats::model.response(ps_mod[["model"]])
  }

  if (agrees(response)) {
    as.double(response)
  } else if (agrees(exposure)) {
    as.double(exposure)
  } else {
    fallback
  }
}

# The rows a single-treatment continuous fit reports, which is one per exposure
# coefficient.
#
# An exposure entering through one column that is a straight line in the dose,
# which is the dose itself, shifted, or scaled, has a coefficient that is the
# slope of the dose response everywhere, per unit of that column. The row says
# so and names nothing further: a contrast column repeating one value down a
# one-row table would read as a contrast that was named. `slope` is whether the
# design has that one column, as `ipw_reports_dose_slope()` reads it. No other
# exposure coefficient is the slope, since a curve has a different slope at
# every dose, whether the curve is written in several columns or in one, such as
# `I(a^2)` or `log(a)`. Each of those rows is named after the coefficient it
# reports, and the scale word steps back to `coef`. A log odds ratio or a log
# risk ratio per unit of a column is one whatever the column is, so those words
# stay and the name says which column it is.
#
# Dose-overlap weights target a population that changes with the dose, so no
# coefficient of the curve they fit is an effect of the dose in one population,
# whatever the link. Every row is a `coef` named after its coefficient, as the
# coefficient surface of a product weight's dose names its rows.
ipw_continuous_coefficient_rows <- function(
  exposure_cols,
  column_names,
  link,
  slope,
  estimand = NULL,
  call = rlang::caller_env()
) {
  if (identical(estimand, "dose_overlap")) {
    # The link is still read, so that one no continuous fit supports is
    # refused as it is for every other estimand.
    ipw_effect_label(link, "coef", call = call)
    return(ipw_coefficient_rows(
      col = exposure_cols,
      effect = rep("coef", length(exposure_cols)),
      contrast = column_names[exposure_cols]
    ))
  }

  ipw_coefficient_rows(
    col = exposure_cols,
    effect = rep(
      ipw_effect_label(link, if (slope) "slope" else "coef", call = call),
      length(exposure_cols)
    ),
    contrast = if (!slope) column_names[exposure_cols]
  )
}

# Whether the exposure enters the outcome model through one column that is a
# straight line in the dose, as `a`, `I(a / 10)`, `I(a - 5)`, and `scale(a)`
# are. `out_X` is the outcome model's design, `term` the label of the one term
# that reads the exposure, and `dose` the exposure over the rows of the design.
#
# Two things have to be a straight line. One is the column of the design over
# the observed doses, which a term that changes one observed dose alone is not.
# The other is the term over doses it is given here, because a column over few
# distinct doses can't tell a curve from a line: at doses of -1, 0, and 1,
# `I(a^3)` is `a`. Those doses span the observed range and are unevenly spaced,
# so that a function of their ranks is not a line over them either. A term fit
# with parameters read from the data, such as `scale(a)` or a spline, is
# evaluated at the parameters it was fit with. A term that can't be evaluated
# alone is not taken for a line. The dose on its own needs neither check.
ipw_reports_dose_slope <- function(
  outcome_mod,
  out_X,
  term,
  exposure_cols,
  exposure_name,
  dose
) {
  if (length(exposure_cols) != 1L) {
    return(FALSE)
  }
  if (is.symbol(str2lang(term))) {
    return(TRUE)
  }
  dose <- as.double(dose)
  if (!is_line_in_dose(out_X[, exposure_cols], dose)) {
    return(FALSE)
  }

  model_terms <- stats::terms(outcome_mod)
  variable <- which(attr(model_terms, "factors")[, term] > 0)
  expressions <- attr(model_terms, "predvars")
  if (is.null(expressions)) {
    expressions <- attr(model_terms, "variables")
  }
  if (length(variable) != 1L) {
    return(FALSE)
  }

  limits <- range(dose)
  doses <- limits[[1]] + diff(limits) * seq(0, 1, length.out = 50)^2
  values <- tryCatch(
    evaluate_unseen(rows_as_column(eval(
      expressions[[variable + 1L]],
      stats::setNames(list(doses), exposure_name),
      environment(model_terms)
    ))),
    error = function(e) NULL
  )
  is_line_in_dose(values, doses)
}

# Whether `values` are a straight line in `dose` that is not flat: every one is
# on the line through the values at the lowest and the highest dose.
#
# Both are put on a scale from 0 to 1 first, so that a departure is read against
# the rise of the line. Read against the size of the values, a large constant
# would hide a curve, as it would in `I(a^2 + 1e9)`. The departure allowed is
# 1e-10 of the rise, plus the rounding of values and doses that are large beside
# their own range, as those of `I(a + 1e9)` or a dose in calendar years are.
# Shifting or scaling a dose rounds it by about one unit of
# `.Machine$double.eps` at their size, and four are allowed. Where four units
# come to more than a millionth of the range, the values can't show whether they
# are a line, and are not taken for one.
is_line_in_dose <- function(values, dose) {
  if (
    !is.numeric(values) ||
      length(values) != length(dose) ||
      !all(is.finite(values), is.finite(dose))
  ) {
    return(FALSE)
  }

  values <- as.double(values)
  low <- which.min(dose)
  high <- which.max(dose)
  rise <- values[[high]] - values[[low]]
  span <- dose[[high]] - dose[[low]]
  rounding <- 4 *
    .Machine$double.eps *
    (max(abs(values)) / abs(rise) + max(abs(dose)) / span)
  if (!isTRUE(rounding <= 1e-6)) {
    return(FALSE)
  }

  departure <- (values - values[[low]]) / rise - (dose - dose[[low]]) / span
  all(abs(departure) <= 1e-10 + rounding)
}

# The value of `expr`, with nothing else it does left for the user to see: its
# messages, warnings, and printed output are dropped, and the random number
# state is put back to what it was.
evaluate_unseen <- function(expr) {
  session <- globalenv()
  seed <- session[[".Random.seed"]]
  on.exit({
    if (!is.null(seed)) {
      session[[".Random.seed"]] <- seed
    } else if (!is.null(session[[".Random.seed"]])) {
      rm(".Random.seed", envir = session)
    }
  })
  utils::capture.output({
    value <- suppressWarnings(suppressMessages(expr))
  })
  value
}

# The marginal structural model refusals a coefficient-shaped surface makes. A
# term that reads the exposure and a covariate together is refused because the
# coefficient it contributes is not a causal effect on its own: it is the change
# in the effect per unit of the covariate, and the effect itself is then defined
# only at a value of that covariate the table does not name. Reading the whole
# coefficient vector off the fit is the way to have such a model estimated with
# the sandwich this path builds.
check_ipw_msm_terms <- function(
  mixed_terms,
  exposure_name,
  call = rlang::caller_env()
) {
  if (length(mixed_terms) == 0) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} requires a marginal structural model whose exposure terms \\
      read the exposure alone.",
      x = "{.code {mixed_terms}} {?is/are} not {?a term/terms} of \\
      {.val {exposure_name}} alone.",
      i = "A term reading anything else contributes a coefficient that depends \\
      on what it reads, so there is no one effect for a row to report.",
      i = "A term reading the exposure alone is admitted however it is \\
      written, so a curve such as \\
      {.code {exposure_name} + I({exposure_name}^2)} reports one row per \\
      coefficient.",
      i = "Read the full coefficient vector from the returned {.field fit} \\
      object for a model this surface cannot report."
    ),
    error_class = "propensity_ipw_msm_error",
    call = call
  )
}

# The other half of the same requirement: a marginal structural model that
# reports nothing at all. Reached when no term of the outcome model contributes
# a coefficient for the exposure, which is the case a model that mentions the
# exposure only inside a term the design dropped ends at.
check_ipw_msm_reported <- function(
  exposure_cols,
  exposure_name,
  call = rlang::caller_env()
) {
  if (length(exposure_cols) > 0) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg outcome_mod} must contribute a coefficient for the exposure \\
      {.val {exposure_name}}.",
      x = "No term of {.arg outcome_mod} contributes one.",
      i = "Refit {.arg outcome_mod} with {.val {exposure_name}} on the \\
      right-hand side of the formula."
    ),
    error_class = "propensity_ipw_msm_error",
    call = call
  )
}

# ---- weight-consistency preflight -------------------------------------------

# Reject a propensity score model that separates. A model whose covariates
# predict the exposure without error has no finite maximum likelihood estimate,
# and `glm` returns whatever its convergence criterion stopped at, which can be
# a linear predictor in the tens of thousands. Rebuilding the propensity scores
# from those coefficients gives probabilities of exactly zero or one, and a unit
# whose own probability is zero has no finite weight.
#
# Two things this guard has to be checked against, neither visible from the code.
#
# It is not redundant with the weight comparison that follows. `glm` never hands
# back an exact zero or one, because `binomial()$linkinv` clamps its argument, so
# the weights a user builds from a separated fit are finite and the comparison
# sees a mismatch rather than a singularity. Under `ate` that produced an error
# about the weights and the focal level, neither of which was the cause; under
# the other estimands the tilt cancels the singularity, the comparison passed,
# and the solver failed later with an error from deli. This runs first so the
# diagnosis names the model.
#
# The rebuild deliberately keeps using `plogis` rather than the fitted family's
# clamped inverse link. The clamp would flatten the psi derivatives past its
# threshold and quietly corrupt the sandwich variance, so the rebuild stays
# mathematically honest and a fit it cannot represent is rejected here instead.
#
# A continuous exposure has no saturating inverse link and needs no such check.
check_ipw_ps_separation <- function(n_saturated, call = rlang::caller_env()) {
  if (n_saturated > 0) {
    abort_ipw_ps_separation(
      n_saturated,
      lead = "Rebuilding the propensity scores",
      call = call
    )
  }

  invisible(TRUE)
}

# Both standard error methods refuse a saturated propensity fit at the same
# threshold, so both raise this error and only `lead` differs: the M-estimation
# path rebuilds the scores from a parameter vector, while the linearization path
# puts the fitted linear predictors back through the link's inverse. The
# diagnosis and the remedy are the same either way, and keeping the two messages
# one function apart is what keeps them the same shape. `lead` opens the sentence
# the `x` bullet completes, and the pluralization keys off `n_saturated` because
# it is the last quantity substituted before it.
abort_ipw_ps_separation <- function(
  n_saturated,
  lead,
  call = rlang::caller_env()
) {
  abort(
    c(
      "{.arg wt_mod} must not separate the exposure.",
      x = "{lead} gives a probability of exactly 0 or 1 for {n_saturated} \\
      observation{?s}, whose weight{?s} {?is/are} then undefined.",
      i = "This is usually separation: some covariate pattern predicts the \\
      exposure without error, so the fit has no finite maximum likelihood \\
      estimate. An extreme covariate pattern can saturate the scores even \\
      where the estimate is finite.",
      i = "Check overlap in {.arg wt_mod} rather than the weights. Dropping \\
      or combining the covariate that separates, or penalizing the fit, \\
      gives a model with finite coefficients."
    ),
    error_class = "propensity_ipw_separation_error",
    call = call
  )
}

# Recompute the weights implied by the spec at its seeded init, mirroring the
# weight computation each psi builder performs at theta = init.
ipw_weights_at_init <- function(spec, layout, call = rlang::caller_env()) {
  weight_fn <- ipw_weight_fn(spec$exposure_type, spec$estimand, spec$ps$types)
  init <- layout$init
  idx <- layout$idx
  th_ps <- init[idx$ps]
  th_stab <- init[idx$stab]
  score <- spec$stab$score

  switch(
    spec$exposure_type,
    binary = {
      e <- if (is.null(spec$ps$re)) {
        ipw_inv_link(spec$ps$link)(as.vector(spec$ps$X %*% th_ps))
      } else {
        spec$ps$re$fitted(th_ps)
      }
      check_ipw_ps_separation(sum(e == 0 | e == 1), call = call)
      stab_prob <- ipw_binary_stab_prob(spec$stab$model, th_stab)
      weight_fn(e, spec$exposure, list(stab_prob = stab_prob, score = score))
    },
    categorical = {
      k <- spec$ps$k
      ps_mat <- ipw_categorical_ps(spec$ps$X, th_ps, k)
      # Only the score at the level each unit was actually assigned divides the
      # weight. Separation drives a softmax row toward the corner at that level:
      # the assigned level's probability rounds to exactly 1 well before the
      # columns for the other levels underflow to an exact 0, which they do only
      # under stronger separation still. A denominator of 1 is harmless, and a
      # zero in a column for a level the unit was not assigned never reaches the
      # denominator at all, so firing on either would reject working fits.
      check_ipw_ps_separation(
        sum(rowSums(spec$exposure * ps_mat) == 0),
        call = call
      )
      focal_idx <- if (!is.null(spec$focal_level)) {
        match(spec$focal_level, names(spec$outcome$X_counterfactual))
      } else {
        NULL
      }
      stab_probs <- ipw_categorical_stab_probs(spec$stab, th_stab, k)
      weight_fn(
        ps_mat,
        spec$exposure,
        list(focal_idx = focal_idx, stab_probs = stab_probs, score = score)
      )
    },
    joint_models = {
      blocks <- ipw_joint_models_blocks(spec, th_ps, th_stab)
      # Only a discrete component has a probability to saturate. A dose divides
      # by a normal density, which is small at a badly fitted observation rather
      # than zero, and the weight it gives is finite wherever the density is.
      #
      # A categorical component is counted on the assigned-level rule the
      # single-treatment categorical route counts on, for the reason it does:
      # only the probability of the level a unit took reaches its denominator,
      # and a softmax reaching an exact 0 in a column for a level the unit did
      # not take says nothing about the weight.
      check_ipw_ps_separation(
        sum(vapply(
          seq_along(blocks),
          function(i) {
            block <- blocks[[i]]

            switch(
              block$type,
              continuous = 0L,
              categorical = sum(rowSums(spec$exposure[[i]] * block$ps) == 0),
              sum(block$ps == 0 | block$ps == 1)
            )
          },
          integer(1)
        )),
        call = call
      )
      weight_fn(
        lapply(blocks, function(block) block$ps),
        spec$exposure,
        lapply(blocks, function(block) block$extras)
      )
    },
    continuous = {
      # The same inputs the psi builder reads at the same theta, so the weights
      # compared here are the weights the solve differentiates.
      inputs <- ipw_continuous_inputs(
        spec,
        th_ps,
        th_stab,
        th_tilt = init[idx$tilt]
      )
      weight_fn(inputs$mu, spec$exposure, inputs$extras)
    }
  )
}

# `layout` defaults to the layout the spec implies, so a caller holding one
# already passes it rather than paying for a second identical partition of the
# same spec.
ipw_check_weight_consistency <- function(
  spec,
  observed_wts,
  layout = ipw_theta_layout(spec, call = call),
  call = rlang::caller_env()
) {
  ipw_compare_weights(
    ipw_weights_at_init(spec, layout, call = call),
    observed_wts,
    spec$exposure_type,
    spec$estimand,
    # A joint spec weights two treatments, and the causes a mismatch can have
    # depend on what each of them is rather than on the pair being joint.
    components = spec$ps$types,
    # What the weights were rebuilt as, so that a mismatch reports the ratio
    # that was taken rather than leaving the density and the numerator among the
    # unnamed possibilities. A dose records one whether it is the exposure or
    # the second component of a joint one; every other spec records none.
    ratio = if (!is.null(spec$density)) {
      spec[c("density", "numerator")]
    },
    # The components whose stabilizing numerator the system stood a marginal
    # one in for, which is the closest the preflight gets to naming the factor
    # that differs: the comparison sees the product alone, so which component
    # moved it cannot be read off the two vectors.
    stand_in = if (identical(spec$exposure_type, "joint_models")) {
      unlist(spec$names)[vapply(
        spec$stab$components,
        function(component) isTRUE(component$stand_in),
        logical(1)
      )]
    },
    call = call
  )
}

# Compare weights recomputed from the propensity score model against the ones
# the outcome model was actually fit with, and reject a disagreement. Shared by
# the M-estimation preflight above and the linearization path, which recomputes
# its weights from predicted propensity scores rather than from a spec but has
# to reach the same verdict and say the same thing when it fails.
ipw_compare_weights <- function(
  recomputed,
  observed_wts,
  exposure_type,
  estimand,
  components = NULL,
  ratio = NULL,
  stand_in = NULL,
  call = rlang::caller_env()
) {
  recomputed <- as.double(recomputed)
  observed <- as.double(observed_wts)

  consistent <- length(recomputed) == length(observed) &&
    isTRUE(all.equal(recomputed, observed, tolerance = 1e-6))

  if (!consistent) {
    # All this comparison establishes is that two vectors disagree. Weights that
    # are exactly right reach it, so the message reports the comparison and
    # offers the causes as possibilities rather than naming the weights as the
    # fault.
    #
    # Only a binary and a categorical exposure have a focal level, so the causes
    # bullet names one only for them. A dose has none, and a joint specification
    # targets the joint ate and resolves none, so naming it there would send the
    # reader after a setting the route never read.
    resolved_cause <- if (!exposure_type %in% c("binary", "categorical")) {
      "The estimand the weights were built for may differ from the one \\
      {.fun ipw} resolved."
    } else {
      "The estimand or the focal level the weights were built for may differ \\
      from the ones {.fun ipw} resolved."
    }
    # The focal level is a common cause of a mismatch, but for different reasons
    # per exposure type, so the specific hint is only offered where it applies: a
    # binary exposure has a fixed focal convention the weights can disagree with,
    # a categorical exposure takes its focal level from the weights or the
    # argument, and a continuous exposure has no focal level at all.
    focal_hint <- switch(
      exposure_type,
      binary = "A non-default {.arg .focal_level} or {.arg .reference_level} \\
      in the weights is one cause: {.fun ipw} treats the second sorted level \\
      of a binary exposure as focal.",
      categorical = "Weights built with a different {.arg .focal_level} than \\
      the one {.fun ipw} resolved are one cause.",
      NULL
    )
    # A dose is the only exposure whose weights carry a spread, and it is a dose
    # whether it is the exposure or the second component of a joint one. The
    # stacked system estimates a single spread, the one its family estimates, so
    # weights built on observation-level standard deviations are a different
    # function of the data and cannot be reproduced here at any parameter value.
    dose <- identical(exposure_type, "continuous") ||
      "continuous" %in% components
    sigma_hint <- if (dose) {
      "Weights built with an observation-level {.arg .sigma}, such as \\
      {.code influence(model)$sigma}, are one cause: {.fun ipw} models the \\
      conditional density with a single spread, the one its family estimates, \\
      which is what {.fun wt_ate} uses when no {.arg .sigma} is given."
    } else {
      NULL
    }
    # A joint weight is a product, and a product records each component's
    # stabilization score so the stacked system can hold it fixed the way the
    # single routes do. A record that keeps none says a component was
    # stabilized without saying what by, so the component's own marginal
    # numerator stands in and a score of the caller's is a different function of
    # the data that no parameter value reproduces. The components a numerator
    # was stood in for are named, which is as close to the fault as the
    # comparison gets: it sees the product alone and cannot say which factor of
    # it moved.
    score_hint <- if (length(stand_in)) {
      "A component built with a fixed {.arg stabilization_score} is one \\
      cause: the record on {.arg {stand_in}} keeps no score, so {.fun ipw} \\
      rebuilt {cli::qty(stand_in)}{?its/their} numerator from the exposure's \\
      own marginal distribution instead. A product assembled by hand, built by \\
      a version of this package that recorded no score, or subset after it was \\
      built, which drops a score held per observation, carries such a record."
    } else {
      NULL
    }
    # A dose's weights are a ratio, and the ratio the stacked system took is
    # read off what the weights record. Naming it keeps the message from
    # leaving the density and the numerator among the causes when they are the
    # two the system already agreed with, and names the substitution where
    # there was one: a joint dose stabilized by a fixed score is rebuilt from
    # the marginal moments, which is what the cause below explains.
    ratio_hint <- if (!is.null(ratio)) {
      "{.fun ipw} rebuilt these weights as a {.val {format(ratio$density)}} \\
      density with a {.val {ratio$numerator}} numerator."
    }
    msg <- c(
      "The {.val {estimand}} weights recomputed from {.arg wt_mod} differ \\
      from the weights supplied to {.arg outcome_mod} (compared at relative \\
      tolerance 1e-6).",
      i = resolved_cause
    )
    if (!is.null(ratio_hint)) {
      msg <- c(msg, i = ratio_hint)
    }
    if (!is.null(focal_hint)) {
      msg <- c(msg, i = focal_hint)
    }
    if (!is.null(sigma_hint)) {
      msg <- c(msg, i = sigma_hint)
    }
    if (!is.null(score_hint)) {
      msg <- c(msg, i = score_hint)
    }
    # On the joint route `wt_mod` is the container the two treatment models
    # arrived in rather than one propensity score model, so the remedy names
    # what it holds. A reader told to refit from "this propensity score model"
    # is being sent to a model the call never had.
    refit_hint <- if (identical(exposure_type, "joint_models")) {
      "Refit {.arg outcome_mod} with weights from the two treatment models \\
      {.arg wt_mod} holds, and this estimand, if the weights are the cause."
    } else {
      "Refit {.arg outcome_mod} with weights from this propensity score \\
      model and estimand if the weights are the cause."
    }
    msg <- c(
      msg,
      i = "Weights trimmed, truncated, or normalized after {.arg wt_mod} was \\
      fit differ from the ones rebuilt here, which come from that model \\
      alone.",
      i = "{.arg .data} values that differ from the data the models were fit \\
      to move the recomputed weights on their own and leave the supplied \\
      weights exactly right.",
      i = refit_hint
    )
    abort(
      msg,
      error_class = "propensity_ipw_weights_mismatch_error",
      call = call
    )
  }

  invisible(TRUE)
}

# ---- engine -----------------------------------------------------------------

# The checks a spec passes before its stacked system is solved, or before the
# variance of its outcome model alone is taken under `se_method = "robust"`,
# which accepts the fits M-estimation accepts and no others. Returns the layout
# of the parameters.
ipw_check_spec <- function(spec, call = rlang::caller_env()) {
  # The outcome model's turn at the rank guard the propensity model gets during
  # design extraction. It runs here rather than in the spec constructors so it
  # follows the checks those constructors make on the counterfactual designs
  # themselves: a term that is constant across the exposure levels leaves the
  # designs identical *and* leaves the fit without a coefficient for it, and
  # naming the identical designs is the more specific diagnosis of the two.
  check_ipw_model_rank(spec$outcome$coefs, "outcome_mod", call = call)

  layout <- ipw_theta_layout(spec, call = call)

  if (!is.null(spec$outcome$weights)) {
    ipw_check_weight_consistency(
      spec,
      spec$outcome$weights,
      layout = layout,
      call = call
    )
  }
  ipw_run_rows_check(attr(spec, "rows_check"), call = call)
  # Designs built from placeholder values, which the row checks refuse to let
  # reach this point, would solve to the wrong arms without a sign of it.
  if (isTRUE(attr(spec$outcome$X_counterfactual, "placeholder"))) {
    abort(
      "The counterfactual designs were built from placeholder values.",
      error_class = "propensity_internal_error",
      .internal = TRUE,
      call = call
    )
  }

  layout
}

ipw_mestimation <- function(
  spec,
  conf_level = 0.95,
  call = rlang::caller_env()
) {
  layout <- ipw_check_spec(spec, call = call)

  # Clustering sums each cluster's columns of the stacked equations into one,
  # which leaves their root and their bread where they were and forms the meat
  # from the cluster sums. The sums are taken inside the equations every solve
  # is handed, so the solve in balanced coordinates, which only rescales and
  # recombines the rows, reads the same clustered system as the direct one.
  # deli applies the CR1 correction to the meat of the summed equations on
  # either solve, so the variance the fit carries is already corrected.
  #
  # A propensity model with a fixed effect per cluster carries the sums of its
  # equations as well, taken from the structure of its design, which is what
  # keeps a fit with many clusters fast; see `ipw_fixed_effect_summed()`.
  build_psi <- function() {
    psi <- build_ipw_psi(spec, layout, call = call)
    ipw_attach_summed(ipw_cluster_psi(psi, spec$cluster), psi, spec$cluster)
  }

  # A single continuous exposure reports the delete-one-cluster variance in
  # place of the sandwich (see `ipw_jackknife_ladder()`), with each unit its
  # own cluster where there are no clusters. Binary and categorical exposures
  # keep the CR1 sandwich, and so does a joint treatment, whose stack holds
  # rows of both kinds. The record carries what the variance needs to say
  # about the fit across the solves that build it.
  record <- NULL
  if (identical(spec$exposure_type, "continuous")) {
    record <- new.env(parent = emptyenv())
    record$noun <- if (is.null(spec$cluster)) "unit" else "cluster"
  }

  solved <- ipw_solve_scaled(
    build_psi,
    layout$init,
    resolve = ipw_cluster_resolve(spec$cluster, layout),
    columns = ipw_re_bread_columns(spec$ps$re, layout),
    jackknife = record
  )

  # Before the estimates are read, because reading them is where a fit with no
  # variance dies: the standard errors come from the variance the solve did not
  # build.
  if (solved$no_variance) {
    abort_ipw_no_variance(spec, call = call)
  }
  if (isTRUE(solved$imprecise)) {
    abort_ipw_imprecise(
      flags = if (isTRUE(record$flags_unsettled)) record$noun,
      call = call
    )
  }

  estimates <- ipw_mestimation_estimates(
    spec,
    solved$fit,
    layout,
    conf_level,
    call = call
  )

  if (solved$unsolved) {
    warn_ipw_unsolved(estimates, call = call)
  } else {
    warn_ipw_degenerate_se(estimates, call = call)
  }

  # The blocks the component models are reported under. The stacked system
  # estimates the propensity score model, the outcome model, and the effects
  # together, so each model's covariance here accounts for the others having been
  # estimated from the same data and is not the one its own fitting routine
  # reports.
  vc <- stats::vcov(solved$fit)

  list(
    estimates = estimates,
    fit = solved$fit,
    ps_theta = stats::setNames(
      unname(stats::coef(solved$fit)[layout$idx$ps]),
      names(layout$init)[layout$idx$ps]
    ),
    ps_vcov = ipw_component_vcov(vc, layout, "ps"),
    outcome_vcov = ipw_component_vcov(vc, layout, "out"),
    jackknife = solved$jackknife,
    layout = layout
  )
}

# The component models an M-estimation result holds: the models the user
# supplied, each carrying its block of the joint sandwich, so that `vcov()` on
# either reports the covariance the stacked system implies rather than the one
# the model's own fitting routine does. Wrapping adds a class and an attribute
# and changes nothing else, so predictions, coefficients, and model frames are
# read from the wrapped model exactly as from the model itself. The models the
# user holds are untouched.
ipw_component_models <- function(wt_mod, outcome_mod, fit) {
  list(
    wt_mod = new_ipw_model(wt_mod, fit$ps_vcov),
    outcome_mod = new_ipw_model(outcome_mod, fit$outcome_vcov)
  )
}

# The stacked system, solved in coordinates in which it is well conditioned and
# read back in the ones it was written in.
#
# The equations mix quantities of every scale the data carry. An outcome in
# dollars puts the outcome coefficients, the counterfactual means, and the rows
# that solve for them near 1e5 while the propensity score rows stay near 1, and
# a covariate near 1e6 puts its coefficient and the intercept beside it in near
# cancellation. The matrix of derivatives the sandwich inverts is then singular
# to working precision even though the equations pin every parameter down, and
# a pseudo-inverse of it drops the small directions: the standard errors
# collapse toward zero, and the solver, judging convergence on the raw scale,
# reports equations it has in fact solved as unsolved.
#
# The remedy is a change of coordinates, which leaves the estimator what it
# was. With the derivatives `B0` read at the initial values, rows and columns
# are first balanced, `D_r B0 D_c`, and that balanced matrix is inverted where
# it can be. The equations are then solved as `R psi(init + T phi) = 0` over
# `phi`, with `R = D_r` and `T = D_c (D_r B0 D_c)^-1`, so that the derivatives
# of the system in `phi` are near the identity whatever the data's scale. The
# estimates and their variance are read back exactly: `theta = init + T phi`
# and `Var(theta) = T Var(phi) T'`, which is the sandwich of the original
# system, `B^-1 M B^-T`, computed where it can be computed. The derivatives in
# `phi` are taken along the columns of `T`, so a direction the original
# coordinates resolved only through cancellation is a single step here. Where
# no step resolves them, as with a covariate far from zero beside its spread,
# the fit is refused rather than reported (see `ipw_solve_variance()`).
#
# Where the balanced matrix cannot be inverted, or the solve in these
# coordinates does not settle, as when the equations really do leave a
# direction undetermined, the system is solved directly instead and reports
# what it always reported about such a system.
#
# `resolve` names the parameters whose standard errors the solve has to resolve
# (see `ipw_solve_variance()`), and `NULL` names every one of them. `columns`
# gives the steps of the derivatives of the parameters whose columns of the
# bread are taken in the coordinates the equations were written in (see
# `ipw_solve_columns()`), and `NULL` gives none. `jackknife`, the record of a
# fit whose variance is the delete-one-cluster one, asks for that variance on
# either solve (see `ipw_jackknife_ladder()`), and `NULL` keeps the sandwich.
ipw_solve_scaled <- function(
  build_psi,
  init,
  resolve = NULL,
  columns = NULL,
  jackknife = NULL
) {
  solve_directly <- function() {
    psi <- build_psi()
    solved <- ipw_solve(deli::MEstimator(
      stacked_equations = psi,
      init = init,
      summed_equations = attr(psi, "ipw_summed", exact = TRUE),
      check_summed_equations = FALSE
    ))
    solved$fit <- ipw_drop_summed(solved$fit)
    solved
  }

  # The attempt in balanced coordinates evaluates the equations at points the
  # direct solve never visits, and the reports they raise there are about those
  # points. They are held until the attempt is kept, and dropped with it
  # otherwise. The equations report each undefined contrast once, so the direct
  # solve gets equations of its own, and reports what it always reported.
  #
  # A fixed-effect system whose derivatives its structure gives is solved with
  # those derivatives first (see `ipw_solve_structured()`), on the same terms:
  # its reports are held, and an attempt that cannot stand in for the others
  # is dropped with them, and the solve in balanced coordinates gets equations
  # of its own.
  hold <- function(code) {
    held <- new.env(parent = emptyenv())
    held$warnings <- list()
    value <- withCallingHandlers(
      code,
      warning = function(cnd) {
        held$warnings[[length(held$warnings) + 1L]] <- cnd
        rlang::cnd_muffle(cnd)
      }
    )
    list(value = value, warnings = held$warnings)
  }
  replay <- function(attempt) {
    for (cnd in attempt$warnings) {
      warning(cnd)
    }
    attempt$value
  }

  psi <- NULL
  built <- hold({
    psi <- build_psi()
    if (!is.null(attr(psi, "ipw_jacobian", exact = TRUE))) {
      ipw_solve_structured(psi, init, resolve = resolve)
    }
  })
  if (!is.null(built$value)) {
    return(replay(built))
  }
  if (!is.null(attr(psi, "ipw_jacobian", exact = TRUE))) {
    built <- hold({
      psi <- build_psi()
      NULL
    })
  }

  attempt <- hold(ipw_solve_balanced(
    psi,
    init,
    resolve = resolve,
    columns = columns,
    jackknife = jackknife
  ))
  if (is.null(attempt$value)) {
    direct <- solve_directly()
    if (!is.null(jackknife) && is.null(columns)) {
      return(ipw_solve_direct_jackknife(
        direct,
        build_psi,
        hold,
        resolve = resolve,
        record = jackknife
      ))
    }
    return(ipw_solve_direct_columns(
      direct,
      build_psi,
      init,
      hold,
      resolve = resolve,
      columns = columns,
      jackknife = jackknife
    ))
  }
  attempt$warnings <- c(built$warnings, attempt$warnings)
  replay(attempt)
}

# A direct solve, `direct`, of a system with columns of the bread to take in
# the coordinates the equations were written in (see `ipw_solve_columns()`),
# with its variance built again in balanced coordinates at its root.
#
# The solve in balanced coordinates can leave the values its equations are
# defined on along the way to a root that the direct solve then reaches, as
# when mgcv stops a smoothing parameter well short of its root and a step
# takes it below zero. The direct solve's bread is deli's, with the short
# steps that `ipw_solve_columns()` exists to replace, and in coordinates that
# leave a covariate far from zero beside its spread unresolved. Solved again
# in balanced coordinates from the direct solve's root, the system is already
# at its root, and its variance is built as any other solve's in those
# coordinates is: checked along the step ladder and with those columns
# replaced. The fit keeps `init`, the seed the weights were checked at.
#
# The direct solve has reported what it found, so the reports raised by the
# second solve are dropped (`hold`, from `ipw_solve_scaled()`). A direct solve
# that left the equations unsolved or built no variance is returned as it is,
# for what it reports. One whose variance cannot be built again at its root,
# because the second solve fails, stops with an error, or finds no step that
# resolves the equations, is marked imprecise, since its own variance is the
# one with the short steps.
ipw_solve_direct_columns <- function(
  direct,
  build_psi,
  init,
  hold,
  resolve = NULL,
  columns = NULL,
  jackknife = NULL
) {
  theta <- direct$fit@theta
  if (
    is.null(columns) ||
      direct$unsolved ||
      direct$no_variance ||
      !all(is.finite(theta))
  ) {
    return(direct)
  }
  again <- tryCatch(
    hold(ipw_solve_balanced(
      build_psi(),
      stats::setNames(unname(theta), names(init)),
      resolve = resolve,
      columns = columns,
      jackknife = jackknife
    ))$value,
    error = function(e) NULL
  )
  if (is.null(again)) {
    direct$imprecise <- TRUE
    return(direct)
  }
  again$fit@init <- init
  again
}

# A direct solve, `direct`, of a system whose variance is the delete-one-
# cluster one, with that variance built at its root on the ladder of steps
# (see `ipw_jackknife_ladder()`).
#
# The differences are taken along the parameters themselves, each with a step
# in units of its scale, `max(1e-9 sqrt(G) s_k, 1e4 eps |theta_k|)` times the
# multiples of the ladder. `sqrt(G) s_k` is the scale of one cluster's
# influence on parameter k (see `ipw_jackknife_scales()`), which does not
# shrink as clusters are added, and a step in those units carries the same
# rounding in any units. A step that is a fixed size, or a fixed fraction of
# the parameter, is a different fraction of a coefficient in dollars than of
# one in thousands of dollars. The scales are read from the summed derivative
# at the root, inverted after the balancing of `ipw_solve_coordinates()`,
# whose row and column scales are also the coordinates the derivatives are
# handed on in, so that the rule reads a system near the identity.
#
# A direct solve that left the equations unsolved or built no variance is
# returned as it is, for what it reports, and so is one whose summed
# derivative cannot be inverted, which has no scales to step by; its variance
# is deli's. One whose ladder never agrees is marked imprecise. The reports
# raised while the variance is built are dropped (`hold`, from
# `ipw_solve_scaled()`), since the direct solve has reported what it found.
ipw_solve_direct_jackknife <- function(
  direct,
  build_psi,
  hold,
  resolve = NULL,
  record = NULL
) {
  theta <- unname(direct$fit@theta)
  if (direct$unsolved || direct$no_variance || !all(is.finite(theta))) {
    return(direct)
  }
  q <- length(theta)
  resolved <- hold({
    psi <- build_psi()
    summed <- ipw_dense_sums(psi)
    coordinates <- ipw_solve_coordinates(ipw_summed_jacobian(summed, theta))
    if (coordinates$inverted) {
      row_scale <- coordinates$row_scale
      col_scale <- coordinates$col_scale
      root <- psi(theta)
      inverse <- ipw_scale_cols(coordinates$T, row_scale)
      s <- ipw_jackknife_scales(inverse, root, diag(q), theta)
      step <- pmax(
        1e-9 * sqrt(ncol(root)) * s,
        1e4 * .Machine$double.eps * abs(theta)
      )
      psi_phi <- function(phi) {
        ipw_scale_rows(psi(theta + col_scale * phi), row_scale)
      }
      list(
        coordinates = coordinates,
        value = ipw_jackknife_ladder(
          psi_phi,
          rep(0, q),
          step / col_scale,
          diag(col_scale, q),
          theta,
          direct$fit@n_obs,
          resolve = resolve,
          record = record
        )
      )
    }
  })$value
  if (is.null(resolved)) {
    return(direct)
  }
  if (is.null(resolved$value)) {
    direct$imprecise <- TRUE
    return(direct)
  }

  dims <- list(names(direct$fit@theta), names(direct$fit@theta))
  bread <- ipw_scale_cols(
    ipw_scale_rows(resolved$value$bread, 1 / resolved$coordinates$row_scale),
    1 / resolved$coordinates$col_scale
  )
  dimnames(bread) <- dims
  variance <- resolved$value$variance
  dimnames(variance) <- dims
  fit <- direct$fit
  fit@bread <- bread
  if (!is.null(fit@applied_correction)) {
    fit@applied_correction <- "CR3"
  }
  fit@asymptotic_variance <- variance * fit@n_obs
  fit@variance <- variance
  direct$fit <- fit
  direct$jackknife <- resolved$value$jackknife
  direct
}

# The solve in balanced coordinates, or `NULL` where it cannot stand in for the
# direct one: a balanced matrix that cannot be inverted, or a solve that left
# the equations unsolved, wandered to values that are not finite, or built no
# variance. Those are systems whose equations leave a direction undetermined,
# which the direct solve diagnoses and reports in the terms the user reads.
#
# `jackknife`, the record of a fit whose variance is the delete-one-cluster
# one, asks for that variance in place of the sandwich (see
# `ipw_jackknife_ladder()`), and `NULL` keeps the sandwich. The record says
# afterwards whether the flags of the singular-cluster rule settled.
ipw_solve_balanced <- function(
  psi,
  init,
  resolve = NULL,
  columns = NULL,
  jackknife = NULL
) {
  p <- length(init)
  # The sums of the equations over the units, which are all the solver and the
  # derivatives read. A system with structure to exploit carries its own; see
  # `ipw_attach_summed()`. Any other is summed in full, as deli sums it.
  structured <- attr(psi, "ipw_summed", exact = TRUE)
  summed <- structured
  if (is.null(summed)) {
    summed <- ipw_dense_sums(psi)
  }
  jacobian <- ipw_summed_jacobian(summed, init)
  base <- unname(init)
  coordinates <- ipw_solve_coordinates(jacobian)
  if (!coordinates$inverted) {
    return(NULL)
  }
  coordinates <- ipw_solve_steps(coordinates, base)
  row_scale <- coordinates$row_scale
  Tm <- coordinates$T

  # The scaling keeps none of the attributes of the equations it rescales, and
  # the one `deli::aggregate_efuncs()` leaves on clustered equations is what
  # tells deli to apply the CR1 correction, so it is carried across. The meat
  # deli builds here is then corrected exactly as the direct solve's is, by a
  # scalar the change of coordinates passes through, and every variance read
  # off this fit below, deli's own or one rebuilt from its meat with longer
  # steps, is corrected once and alike.
  #
  # The solver and the bread read only the sums of the equations, scaled by
  # row as here. Where the system carries structured sums, deli is handed them
  # and evaluates the equations themselves only where it needs them unit by
  # unit: at the initial values and at the root. The sums agree with the row
  # sums of `psi_phi` to the last bit, so deli's own comparison of the two is
  # not repeated.
  psi_phi <- function(phi) {
    value <- psi(base + drop(Tm %*% phi))
    out <- ipw_scale_rows(value, row_scale)
    attr(out, "deli_n_units") <- attr(value, "deli_n_units", exact = TRUE)
    out
  }
  summed_phi <- function(phi) summed(base + drop(Tm %*% phi), row_scale)
  phi_init <- stats::setNames(rep(0, p), names(init))

  m <- deli::MEstimator(
    stacked_equations = psi_phi,
    init = phi_init,
    summed_equations = if (!is.null(structured)) summed_phi,
    check_summed_equations = FALSE
  )
  solved <- ipw_solve(m)
  if (
    solved$no_variance ||
      solved$unsolved ||
      !all(is.finite(solved$fit@theta)) ||
      is.null(solved$fit@variance)
  ) {
    return(NULL)
  }

  fit <- solved$fit
  theta <- base + drop(Tm %*% fit@theta)
  patch <- NULL
  per_cluster <- NULL
  if (!is.null(columns)) {
    if (is.null(jackknife)) {
      patch <- ipw_solve_columns(fit, summed, theta, columns, coordinates)
    } else {
      patch <- ipw_solve_cluster_columns(psi, theta, columns, coordinates)
      per_cluster <- patch
    }
    if (is.null(patch)) {
      solved$imprecise <- TRUE
      return(solved)
    }
  }
  resolved <- ipw_solve_variance(
    summed_phi,
    fit,
    Tm,
    theta = theta,
    resolve = resolve,
    patch = if (is.null(jackknife)) patch,
    jackknife = if (!is.null(jackknife)) {
      list(psi = psi_phi, patch = per_cluster, record = jackknife)
    }
  )
  if (is.null(resolved)) {
    solved$imprecise <- TRUE
    return(solved)
  }
  names(theta) <- names(init)
  dims <- list(names(init), names(init))
  row_unscale <- 1 / row_scale
  T_inv <- coordinates$T_inv
  transform_variance <- function(v) {
    if (is.null(v)) {
      return(v)
    }
    out <- Tm %*% v %*% t(Tm)
    dimnames(out) <- dims
    out
  }
  bread <- ipw_scale_rows(resolved$bread, row_unscale) %*% T_inv
  meat <- ipw_scale_cols(ipw_scale_rows(fit@meat, row_unscale), row_unscale)
  dimnames(bread) <- dims
  dimnames(meat) <- dims

  # The delete-one-cluster variance arrives in the parameters, settled. The
  # meat deli built is kept as the record of the clusters' sums, but the
  # variance is no longer read from it, and a clustered fit records the
  # delete-one-cluster form as the correction it carries.
  if (!is.null(jackknife)) {
    variance <- resolved$variance
    dimnames(variance) <- dims
    fit <- ipw_drop_summed(fit)
    fit@stacked_equations <- psi
    fit@init <- init
    fit@theta <- theta
    fit@bread <- bread
    fit@meat <- meat
    if (!is.null(fit@applied_correction)) {
      fit@applied_correction <- "CR3"
    }
    fit@asymptotic_variance <- variance * fit@n_obs
    fit@variance <- variance
    solved$fit <- fit
    solved$jackknife <- resolved$jackknife
    return(solved)
  }

  asymptotic_variance <- transform_variance(resolved$asymptotic_variance)

  # The parameters the solve did not compare can have a variance of zero, which
  # the product above leaves as rounding of either sign. Each one's rounding is
  # measured against the terms its entry is summed from, before they cancel.
  if (!is.null(resolve) && !is.null(asymptotic_variance)) {
    rounding_scale <- diag(
      abs(Tm) %*% abs(resolved$asymptotic_variance) %*% t(abs(Tm))
    )
    asymptotic_variance <- ipw_settle_unresolved(
      asymptotic_variance,
      others = setdiff(seq_len(p), resolve),
      scale = rounding_scale
    )$variance
  }

  # The fit is handed on in the coordinates the equations were written in, so
  # that everything downstream reads it as it would a direct solve.
  fit <- ipw_drop_summed(fit)
  fit@stacked_equations <- psi
  fit@init <- init
  fit@theta <- theta
  fit@bread <- bread
  fit@meat <- meat
  fit@asymptotic_variance <- asymptotic_variance
  fit@variance <- asymptotic_variance / fit@n_obs
  solved$fit <- fit
  solved
}

# The solve of a fixed-effect system with the derivatives its structure gives,
# or `NULL` where it cannot stand in for the solve in balanced coordinates.
#
# `psi` carries the sums of its equations, `ipw_structured_sums`, and a
# function that returns their Jacobian as an arrow, `ipw_jacobian` (see
# `ipw_fixed_effect_jacobian()`). With exact derivatives, Newton's method
# needs no change of coordinates: each step solves `J(theta) step = f(theta)`
# through the arrow, at a cost in proportion to the number of levels, and is
# the same step in any coordinates, so the scaling the balanced solve applies
# to keep its differences resolved has nothing to do here. The iteration
# stops when a step is within a few units in the last place of the largest
# parameter or stops shrinking, which is where rounding takes over, and is
# kept only when that step is below `1e-10` of the largest parameter.
#
# The fit is then built from the structure at that root, without forming the
# full matrix of equations: the bread `B = -J / n` from the arrow, the meat
# `M` from each cluster's sums (see `ipw_fixed_effect_meat()`), and the
# sandwich `n^2 J^-1 M J^-T`, solved through the arrow, with `n` the number of
# clusters for clustered equations and of units otherwise, as deli counts
# them. deli has no argument for a caller's derivatives, bread, or meat, and
# `deli::estimate()` would form the full matrix, its meat, and several dense
# products and factorizations of the bread, each of a cost that grows with
# the cube of the number of parameters. The checks deli makes there are made
# here in the terms of the structure: the solve must converge, and the arrow
# must factor, which it does not where a direction of the equations is
# undetermined. A system that fails either is left to the solve in balanced
# coordinates, where deli diagnoses it.
#
# `resolve` names the parameters whose variance is read as is, as the
# balanced solve reads it (see `ipw_solve_variance()`); the others can have a
# variance of zero, which the sandwich leaves as rounding of either sign, and
# are settled as there (see `ipw_settle_unresolved()`). The rounding of a
# diagonal entry of `n^2 J^-1 M J^-T` is measured against the size of the
# terms it sums, `n^2 sum_jk |J^-1_ij| |M_jk| |J^-1_ik|`, which is at most
# `(n sum_j |J^-1_ij| sqrt(M_jj))^2` since `M` is positive semi-definite. That
# bound is the scale used.
ipw_solve_structured <- function(psi, init, resolve = NULL) {
  jacobian <- attr(psi, "ipw_jacobian", exact = TRUE)
  summed <- attr(psi, "ipw_structured_sums", exact = TRUE)
  if (is.null(jacobian) || is.null(summed)) {
    return(NULL)
  }
  p <- length(init)
  theta <- unname(as.vector(init))

  previous <- Inf
  converged <- FALSE
  for (iteration in seq_len(50L)) {
    value <- summed(theta)
    arrow <- jacobian(theta)
    if (is.null(arrow) || !all(is.finite(value))) {
      return(NULL)
    }
    factored <- ipw_arrow_factor(arrow)
    if (is.null(factored)) {
      return(NULL)
    }
    step <- ipw_arrow_solve(factored, value)
    if (is.null(step)) {
      return(NULL)
    }
    step <- drop(step)
    if (!all(is.finite(step))) {
      return(NULL)
    }
    theta <- theta - step
    size <- max(abs(step))
    scale <- max(abs(theta))
    if (size <= 4 * .Machine$double.eps * scale) {
      converged <- TRUE
      break
    }
    if (iteration > 1L && size >= previous / 2) {
      converged <- size <= 1e-10 * scale
      break
    }
    previous <- size
  }
  if (!converged || !all(is.finite(theta))) {
    return(NULL)
  }

  arrow <- jacobian(theta)
  if (is.null(arrow)) {
    return(NULL)
  }
  factored <- ipw_arrow_factor(arrow)
  if (is.null(factored)) {
    return(NULL)
  }

  # The meat, the sum over clusters (or units) of the outer products of their
  # sums of the equations, from the structure (see `ipw_fixed_effect_meat()`),
  # over the number of columns of the clustered equations, with the CR1
  # correction deli applies to clustered equations unless it is switched off,
  # `G / (G - 1)` times `(N - 1) / (N - p)` for `G` clusters of `N` units in
  # all. A system the correction is not defined for is left to the other
  # solves, where deli reports it.
  sums <- attr(psi, "ipw_meat", exact = TRUE)(theta)
  if (is.null(sums)) {
    return(NULL)
  }
  n <- sums$n_obs
  meat <- sums$meat / n
  if (!is.null(sums$correction)) {
    if (n < 2 || sums$n_units <= p) {
      return(NULL)
    }
    meat <- meat * (n / (n - 1)) * ((sums$n_units - 1) / (sums$n_units - p))
  }
  if (!all(is.finite(meat))) {
    return(NULL)
  }

  left <- ipw_arrow_solve(factored, meat)
  right <- if (!is.null(left)) ipw_arrow_solve(factored, t(left))
  if (is.null(right)) {
    return(NULL)
  }
  asymptotic_variance <- n^2 * right
  asymptotic_variance <- (asymptotic_variance + t(asymptotic_variance)) / 2
  if (!all(is.finite(asymptotic_variance))) {
    return(NULL)
  }
  if (!is.null(resolve)) {
    inverse <- ipw_arrow_solve(factored, diag(p))
    if (is.null(inverse)) {
      return(NULL)
    }
    rounding_scale <- drop((n * abs(inverse)) %*% sqrt(pmax(diag(meat), 0)))^2
    asymptotic_variance <- ipw_settle_unresolved(
      asymptotic_variance,
      others = setdiff(seq_len(p), resolve),
      scale = rounding_scale
    )$variance
  }
  # A variance that comes out negative is one the solve did not resolve, and
  # the balanced solve is left to measure and report it.
  if (any(diag(asymptotic_variance) < 0, na.rm = TRUE)) {
    return(NULL)
  }

  dims <- list(names(init), names(init))
  bread <- -ipw_arrow_dense(arrow) / n
  dimnames(bread) <- dims
  dimnames(meat) <- dims
  dimnames(asymptotic_variance) <- dims

  # The fit is handed on as the other solves hand theirs on: a deli fit of
  # the stacked equations, holding what `deli::estimate()` would record.
  fit <- deli::MEstimator(stacked_equations = psi, init = init)
  fit@theta <- stats::setNames(theta, names(init))
  fit@n_obs <- as.integer(n)
  fit@applied_correction <- sums$correction
  fit@bread <- bread
  fit@meat <- meat
  fit@asymptotic_variance <- asymptotic_variance
  fit@variance <- asymptotic_variance / n
  list(fit = fit, unsolved = FALSE, no_variance = FALSE)
}

# The derivatives of the summed estimating equations at `theta`, by central
# differences, with the step deli takes by default: never smaller than ten
# thousand units in the last place of the parameter it moves. `summed` returns
# the sums of the equations over the units at a value of the parameters.
#
# Where that default step leaves the sums without a value, the step is
# shortened tenfold at a time, to no less than a thousandth of the parameter
# and at most twelve times. The variance of a dose measured in small units is
# such a parameter, 1e-12 for a dose in millionths, which a step of 1e-9 takes
# below zero, where the density it is the variance of has no value. A
# parameter at zero has no thousandth to stop at, so the count is what ends
# its shortening. The warnings raised at a step that is shortened are dropped
# with it. A step that is given is taken as it is.
ipw_summed_jacobian <- function(summed, theta, step = NULL) {
  theta <- unname(theta)
  p <- length(theta)
  shorten <- is.null(step)
  if (shorten) {
    step <- pmax(1e-9, 1e4 * .Machine$double.eps * abs(theta))
  }
  difference <- function(j, h) {
    upper <- theta
    upper[[j]] <- upper[[j]] + h
    lower <- theta
    lower[[j]] <- lower[[j]] - h
    (summed(upper) - summed(lower)) / (2 * h)
  }
  columns <- lapply(seq_len(p), function(j) {
    h <- step[[j]]
    if (!shorten) {
      return(difference(j, h))
    }
    held <- new.env(parent = emptyenv())
    shortest <- max(1e-3 * abs(theta[[j]]), .Machine$double.xmin)
    shortened <- 0L
    repeat {
      held$warnings <- list()
      column <- withCallingHandlers(
        difference(j, h),
        warning = function(cnd) {
          held$warnings[[length(held$warnings) + 1L]] <- cnd
          rlang::cnd_muffle(cnd)
        }
      )
      if (all(is.finite(column)) || h / 10 < shortest || shortened >= 12L) {
        break
      }
      h <- h / 10
      shortened <- shortened + 1L
    }
    for (cnd in held$warnings) {
      warning(cnd)
    }
    column
  })
  matrix(unlist(columns), nrow = p, ncol = p)
}

# ---- the delete-one-cluster variance ----------------------------------------

# The derivatives of the stacked equations within each cluster at `theta`, by
# central differences with the steps `step`. `psi` returns the equations with
# one column per cluster, or one per unit without clusters, so the difference
# along parameter k, `psi(theta + h e_k) - psi(theta - h e_k)`, holds column k
# of every cluster's derivative at once, and the sum of the result over the
# clusters is the derivative `ipw_summed_jacobian()` takes from the summed
# equations, for the same evaluations of `psi`. `clusters` keeps the
# derivatives of those clusters alone, which is how they are taken block by
# block when all of them would not fit in memory (see
# `ipw_jackknife_limit()`). The result is an array of one q-by-q matrix per
# cluster, indexed by cluster first: `out[j, r, k]` is the derivative of
# equation r of cluster j with respect to parameter k.
ipw_cluster_jacobians <- function(psi, theta, step, clusters = NULL) {
  theta <- unname(theta)
  q <- length(theta)
  out <- NULL
  for (k in seq_len(q)) {
    upper <- theta
    upper[[k]] <- upper[[k]] + step[[k]]
    lower <- theta
    lower[[k]] <- lower[[k]] - step[[k]]
    difference <- (psi(upper) - psi(lower)) / (2 * step[[k]])
    if (!is.null(clusters)) {
      difference <- difference[, clusters, drop = FALSE]
    }
    if (is.null(out)) {
      out <- array(0, c(ncol(difference), q, q))
    }
    out[,, k] <- t(difference)
  }
  out
}

# The number of entries the per-cluster derivatives may hold at once, 5e7
# doubles or 400 MB. Above it they are taken in blocks of clusters, each block
# differenced again (see `ipw_jackknife_blocks()`). A function rather than a
# constant so that the blocks can be reached in testing.
ipw_jackknife_limit <- function() {
  5e7
}

# The blocks of clusters the per-cluster derivatives of `G` clusters and `q`
# parameters are taken in: one block holding every cluster when the whole
# array fits within `ipw_jackknife_limit()`, and otherwise blocks of as many
# clusters as fit.
ipw_jackknife_blocks <- function(G, q) {
  size <- max(1, floor(ipw_jackknife_limit() / q^2))
  unname(split(seq_len(G), ceiling(seq_len(G) / size)))
}

# The multiples of the shortest step at which the delete-one-cluster variance
# is computed and compared (see `ipw_jackknife_ladder()`). A function rather
# than a constant so that the ladder can be started elsewhere in testing.
ipw_solve_ladder <- function() {
  10^(0:8)
}

# The scale of each parameter the singular-cluster rule reads its directions
# in: `s_k = sum_r |T A^-1|_kr w_r`, with `w_r` the root sum of squares of
# equation r over the clusters at the root. It is the size of the terms the
# clusters' influence on parameter k is summed from before they cancel, so it
# is at least the uncorrected cluster-robust standard error of the parameter,
# and it is in the parameter's own units: a change of the units of the
# parameters or of the equations multiplies it by the change of the
# parameter's units and does nothing else. `Ai` is the inverse of the summed
# derivative and `psi` the equations at the root, both in coordinates whose
# map to the parameters is `Tm`, with the equations rescaled by row, which
# cancels. A scale below the rounding of the parameter itself is not a scale,
# and it is raised to that rounding, and to 1 where that is zero too.
ipw_jackknife_scales <- function(Ai, psi, Tm, theta) {
  w <- sqrt(rowSums(psi^2))
  s <- drop(abs(Tm %*% Ai) %*% w)
  s <- pmax(s, 1e3 * .Machine$double.eps * abs(unname(theta)))
  s[is.na(s) | s <= 0] <- 1
  s
}

# The delete-one-cluster (CR3) variance of a stacked system at its root:
#
#   d_j = (A - A_j)^-1 psi_j    one Newton step from the estimate to the
#                               estimate without cluster j
#   V   = (G - 1) / G  sum_j d_j d_j'
#
# with `A` the summed derivative of the equations, `A_j` cluster j's part of
# it, and `psi_j` its sums at the root. Each unit is its own cluster where
# there are no clusters.
#
# Everything arrives in coordinates of the caller's: `psi` holds the equations
# at the root, one column per cluster, rescaled by row, and `jacobians` the
# per-cluster derivatives of those equations along coordinates that `Tm` maps
# to the parameters, `theta = theta_hat + Tm phi`, as `ipw_cluster_jacobians()`
# returns them. `jacobians` can instead be a function of a set of clusters that
# returns their part of that array, for derivatives taken block by block; `A`,
# the summed derivative in the same coordinates, is then best given, or it is
# summed from a first pass over the blocks. The variance is returned in the
# parameters. The rescaling of the rows cancels from every quantity below.
#
# A cluster that alone identifies some direction of the parameters leaves
# `A - A_j` singular, and the parameters that direction moves have no estimate
# once the cluster is deleted. The rule:
#
# - Whether a cluster is singular is read from the eigenvalues of
#   `B_j = I - A^-1 A_j`: it is when `k_j > 0` of them are at or below `tau` in
#   modulus. The eigenvalues are the same in any coordinates, any units, and
#   under any shift of a covariate, which recombines the parameters. A cluster
#   with `||A^-1 A_j||_F <= 1/2` has every eigenvalue of `B_j` at least 1/2 in
#   modulus and is solved directly without them, which is most clusters and
#   almost every unit (`shortcut`).
# - A singular cluster's `B_j` is taken to the scale coordinates, in which
#   parameter k is measured in units of its scale `s_k`
#   (`ipw_jackknife_scales()`), and decomposed by singular values. The `k_j`
#   smallest are left out of the solve, which is the Moore-Penrose inverse
#   without them. The largest left out must be at most `guard` of the smallest
#   kept, or the decomposition has not separated the lost directions from the
#   others, and the result says so in `separated`. When every direction is
#   lost nothing is kept, the cluster's step is zero, and every parameter is
#   flagged.
# - Parameter k is flagged when the right singular vectors left out, read in
#   the scale coordinates, have a row k of length more than `entry`. It has no
#   delete-one estimate, and its row and column of the variance are missing.
#   Any other parameter's step does not depend on which generalized inverse is
#   used, since the solutions of the delete-one equations differ by
#   combinations of the directions left out, which do not move it.
#
# With `scale = FALSE` the rule is applied in the caller's coordinates
# themselves, with the flags read from the directions mapped to the parameters
# by `Tm` against the rows of `Tm`. Those are the coordinates of the outcome
# model's information under `se_method = "robust"`, in which `B_j` is
# symmetric and nothing depends on the units.
#
# `tau`, `entry`, and `guard` were measured on the package's own derivatives:
# an exactly singular cluster came out at 1.4e-5 or less at the shortest step
# of the ladder and 8.8e-7 or less at the next, a cluster with 10 units of a
# level and one unit of it outside the cluster at 0.0999, and an ordinary one
# at 0.827 or more. The directions left out had an entry of 0.405 or more in a
# lost parameter and 3.2e-3 or less, at the longest step, in any other, and
# the largest singular value left out was at most 1.5e-5 of the smallest kept.
#
# Returns `NULL` where the summed derivative cannot be inverted. Otherwise a
# list of the variance in the parameters, the flagged parameters, the singular
# clusters with the positions each one flags, whether every singular
# cluster's directions were separated, the smallest eigenvalue modulus of each
# cluster's `B_j` (missing for a cluster the Frobenius bound cleared), the
# scales, and the summed derivative.
ipw_jackknife_variance <- function(
  jacobians,
  psi,
  theta,
  Tm = NULL,
  A = NULL,
  scale = TRUE,
  shortcut = TRUE,
  tau = 3e-4,
  entry = 1e-3,
  guard = 1e-2
) {
  psi <- matrix(as.double(psi), nrow = nrow(psi))
  q <- nrow(psi)
  G <- ncol(psi)
  if (is.null(Tm)) {
    Tm <- diag(q)
  }
  blocked <- is.function(jacobians)
  blocks <- if (blocked) ipw_jackknife_blocks(G, q) else list(seq_len(G))
  block <- function(clusters) {
    if (blocked) jacobians(clusters) else jacobians
  }
  if (is.null(A)) {
    A <- matrix(0, q, q)
    for (clusters in blocks) {
      A <- A + colSums(block(clusters), dims = 1)
    }
  }
  A <- matrix(A, q, q)
  Ai <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(Ai) || !all(is.finite(Ai))) {
    return(NULL)
  }

  # `C` takes the caller's coordinates to the rule's, and `rule` maps the
  # rule's coordinates to the parameters.
  s <- NULL
  if (scale) {
    s <- ipw_jackknife_scales(Ai, psi, Tm, theta)
    C <- Tm / s
    rule <- diag(s, q)
  } else {
    C <- diag(q)
    rule <- Tm
  }
  Ci <- tryCatch(solve(C), error = function(e) NULL)
  if (is.null(Ci)) {
    return(NULL)
  }
  rule_rows <- sqrt(rowSums(rule^2))
  newton <- Ai %*% psi

  steps <- matrix(0, G, q)
  flags <- matrix(FALSE, G, q)
  modulus <- rep(NA_real_, G)
  separated <- TRUE
  for (clusters in blocks) {
    J <- block(clusters)
    products <- Ai %*% matrix(aperm(J, c(2, 3, 1)), q)
    frobenius <- sqrt(colSums(matrix(colSums(products^2), q)))
    for (i in seq_along(clusters)) {
      j <- clusters[[i]]
      B <- diag(q) - products[, (i - 1L) * q + seq_len(q), drop = FALSE]
      lost <- 0L
      if (!shortcut || frobenius[[i]] > 0.5) {
        B_rule <- C %*% B %*% Ci
        moduli <- Mod(eigen(B_rule, only.values = TRUE)$values)
        modulus[[j]] <- min(moduli)
        lost <- sum(moduli <= tau)
      }
      if (lost == 0L) {
        step <- tryCatch(solve(B, newton[, j]), error = function(e) NULL)
        if (is.null(step)) {
          return(NULL)
        }
        steps[j, ] <- Tm %*% step
        next
      }
      if (lost == q) {
        flags[j, ] <- TRUE
        next
      }
      decomposed <- svd(B_rule)
      left_out <- seq_len(q) > q - lost
      kept <- !left_out
      if (max(decomposed$d[left_out]) > guard * min(decomposed$d[kept])) {
        separated <- FALSE
      }
      rhs <- crossprod(decomposed$u[, kept, drop = FALSE], C %*% newton[, j])
      steps[j, ] <- rule %*%
        (decomposed$v[, kept, drop = FALSE] %*% (rhs / decomposed$d[kept]))
      directions <- rule %*% decomposed$v[, left_out, drop = FALSE]
      flags[j, ] <- sqrt(rowSums(directions^2)) > entry * rule_rows
    }
  }

  variance <- crossprod(steps) * (G - 1) / G
  flagged <- colSums(flags) > 0
  variance[flagged, ] <- NA_real_
  variance[, flagged] <- NA_real_
  if (!is.null(names(theta))) {
    dimnames(variance) <- list(names(theta), names(theta))
  }
  singular <- lapply(which(rowSums(flags) > 0), function(j) {
    list(cluster = j, positions = which(flags[j, ]))
  })

  list(
    variance = variance,
    flagged = flagged,
    singular = singular,
    separated = separated,
    modulus = modulus,
    s = s,
    A = A
  )
}

# The delete-one-cluster variance of a solve, checked against the same
# variance taken with longer steps, as `ipw_solve_variance()` checks the
# sandwich.
#
# The per-cluster derivatives are taken along the coordinates `phi` of the
# solve, `theta = theta_hat + Tm phi`, from the equations in those coordinates,
# `psi(phi)`, with one column per cluster, at the root `phi`, and with steps
# `step` times each multiple `ipw_solve_ladder()` gives. Two neighboring steps
# agree when the singular-cluster rule separated its directions at both, they
# flag the same parameters, and their standard errors for the parameters in
# `resolve` that neither flags agree to within `tolerance`, as the sandwich's
# do; the longer of the first pair that agrees is used. So the standard errors
# that are checked are the ones reported, and so are the flags. A ladder with
# no agreeing pair returns `NULL`, and `record$flags_unsettled` says whether
# the flags or the separation were among what disagreed.
#
# Where all the per-cluster derivatives would not fit within
# `ipw_jackknife_limit()`, they are taken in blocks of clusters, twice: once
# for their sum, the summed derivative, and once for the rule. That is
# announced once per fit, through `record`.
# `patch`, where it is given, replaces some columns of each cluster's
# derivatives (see `ipw_solve_cluster_columns()`).
#
# A parameter that is neither compared nor flagged can have a variance of
# zero, as one in a clustered stack can, and its rounding is settled as the
# sandwich's is, against its squared scale (see `ipw_settle_unresolved()`).
#
# Returns the variance in the parameters, the bread, `-A / n_obs` in the
# coordinates of the solve, and what the rule found at the step used.
ipw_jackknife_ladder <- function(
  psi,
  phi,
  step,
  Tm,
  theta,
  n_obs,
  resolve = NULL,
  patch = NULL,
  record = NULL,
  tolerance = 5e-3
) {
  q <- length(phi)
  if (is.null(resolve)) {
    resolve <- seq_len(q)
  }
  root <- psi(phi)
  G <- ncol(root)
  blocked <- G * q^2 > ipw_jackknife_limit()
  if (blocked) {
    ipw_jackknife_announce_blocks(G, q, record)
  }

  at_step <- function(stretch) {
    h <- stretch * step
    tryCatch(
      {
        if (blocked) {
          jacobians <- function(clusters) {
            J <- ipw_cluster_jacobians(psi, phi, h, clusters)
            if (!is.null(patch)) {
              J <- patch(J, clusters)
            }
            J
          }
          ipw_jackknife_variance(jacobians, root, theta, Tm = Tm)
        } else {
          J <- ipw_cluster_jacobians(psi, phi, h)
          if (!is.null(patch)) {
            J <- patch(J)
          }
          ipw_jackknife_variance(J, root, theta, Tm = Tm)
        }
      },
      error = function(e) NULL
    )
  }
  se <- function(value, compared) {
    out <- sqrt(diag(value$variance))[compared]
    if (!all(is.finite(out))) {
      return(NULL)
    }
    out
  }
  scale <- max(abs(theta))
  agree <- function(a, b) {
    if (is.null(a) || is.null(b)) {
      return(FALSE)
    }
    floor <- 1e3 * .Machine$double.eps * max(scale, a, b)
    reported <- pmax(a, b) > floor
    !any(reported) ||
      max(abs(a - b)[reported] / pmax(a, b)[reported]) <= tolerance
  }

  stretches <- ipw_solve_ladder()
  previous <- at_step(stretches[[1]])
  for (stretch in stretches[-1]) {
    current <- at_step(stretch)
    if (!is.null(previous) && !is.null(current)) {
      settled <- previous$separated &&
        current$separated &&
        identical(previous$flagged, current$flagged)
      if (!settled) {
        if (!is.null(record)) {
          record$flags_unsettled <- TRUE
        }
      } else {
        compared <- setdiff(resolve, which(current$flagged))
        if (agree(se(previous, compared), se(current, compared))) {
          variance <- current$variance
          others <- setdiff(seq_len(q), c(resolve, which(current$flagged)))
          if (length(others) > 0L) {
            variance <- ipw_settle_unresolved(
              variance,
              others = others,
              scale = current$s^2
            )$variance
          }
          return(list(
            variance = variance,
            bread = -current$A / n_obs,
            jackknife = current
          ))
        }
      }
    }
    previous <- current
  }
  NULL
}

# Say once per fit that the per-cluster derivatives are taken block by block,
# because the fit takes longer for it. `record` is the fit's record, which
# remembers that it has been said; the noun it holds names what each unit of
# the delete-one variance is.
ipw_jackknife_announce_blocks <- function(G, q, record) {
  if (is.null(record) || isTRUE(record$blocks_announced)) {
    return(invisible(NULL))
  }
  record$blocks_announced <- TRUE
  if (be_quiet()) {
    return(invisible(NULL))
  }
  noun <- record$noun
  if (is.null(noun)) {
    noun <- "cluster"
  }
  n_blocks <- length(ipw_jackknife_blocks(G, q))
  size <- format(
    structure(8 * G * q^2, class = "object_size"),
    units = "auto",
    standard = "SI"
  )
  inform(
    c(
      "Computing the standard errors in {n_blocks} blocks of {noun}s.",
      i = "The derivatives for all {G} {noun}s at once would need {size} of \\
      memory, so they are taken block by block, which takes longer."
    ),
    message_class = "propensity_ipw_jackknife_blocks_message",
    call = NULL
  )
  invisible(NULL)
}

# The delete-one-cluster variance of a weighted outcome model with its weights
# held as known constants, which `se_method = "robust"` reports for a
# continuous exposure. With the weights held, the model's equations are
# `X' W r` in its working weights and residuals, and their derivative is
# `-X' W X`. In the coordinates of the Cholesky factor of that information,
# `X' W X = R' R`, the summed derivative is the identity and cluster j's part
# of it is `Z_j' W_j Z_j`, with `Z = X R^-1`. Each `B_j` is then symmetric, so
# its eigenvalues are its singular values, and none of it depends on the units
# of the data. Without clusters the eigenvalue of unit i is `1 - h_i`, with
# `h_i` its weighted leverage, and the variance is (n - 1) / n times HC3.
#
# `id` gives the cluster of each row of the model, numbered from 1, or is
# `NULL` for each row its own. The singular-cluster rule is applied in these
# coordinates (see `ipw_jackknife_variance()`), and the derivatives are taken
# in blocks of clusters above `ipw_jackknife_limit()`, which is announced
# through `record`. Returns `NULL` where the information cannot be factored.
ipw_robust_jackknife <- function(outcome_mod, id = NULL, record = NULL) {
  X <- stats::model.matrix(outcome_mod)
  W <- as.double(outcome_mod$weights)
  r <- as.double(outcome_mod$residuals)
  n <- nrow(X)
  k <- ncol(X)
  if (is.null(id)) {
    id <- seq_len(n)
  }
  G <- max(id)

  R <- tryCatch(chol(crossprod(X, W * X)), error = function(e) NULL)
  if (is.null(R)) {
    return(NULL)
  }
  Tm <- backsolve(R, diag(k))
  Z <- X %*% Tm
  psi <- t(rowsum(Z * (W * r), id, reorder = TRUE))
  products <- W *
    Z[, rep(seq_len(k), k), drop = FALSE] *
    Z[, rep(seq_len(k), each = k), drop = FALSE]
  jacobians <- function(clusters) {
    rows <- id %in% clusters
    per_cluster <- rowsum(products[rows, , drop = FALSE], id[rows])
    array(per_cluster, c(length(clusters), k, k))
  }
  if (length(ipw_jackknife_blocks(G, k)) > 1L) {
    ipw_jackknife_announce_blocks(G, k, record)
  }

  ipw_jackknife_variance(
    jacobians,
    psi,
    stats::coef(outcome_mod),
    Tm = Tm,
    A = diag(k),
    scale = FALSE
  )
}

# Say which coefficients the delete-one-cluster variance found estimated from
# one cluster alone, or from one unit alone without clusters (see
# `ipw_jackknife_variance()`). A reported row among them has no standard error,
# which is a warning; the others were held fixed in the standard errors of the
# rest, which is a message.
#
# `singular` is the rule's list of the clusters it found singular and the
# positions each flags, `labels` the name of each position, `models` the
# argument each position is a coefficient of (missing for a position of
# neither model), `roles` what each position of neither model belongs to, in
# words (missing where there is nothing to say), and `reported` the positions
# of the rows the result reports in the reading it records. `cluster` is the
# fit's cluster record, and `rows` names each unit where there are no clusters.
ipw_jackknife_conditions <- function(
  singular,
  labels,
  models,
  reported,
  roles = NULL,
  cluster = NULL,
  rows = NULL,
  call = rlang::caller_env()
) {
  if (length(singular) == 0L) {
    return(invisible(NULL))
  }

  units <- vapply(singular, function(s) as.integer(s$cluster), integer(1))
  clustered <- !is.null(cluster)
  if (clustered) {
    levels <- as.character(cluster$labels)[units]
    name <- cluster$name
  } else {
    levels <- if (is.null(rows)) as.character(units) else rows[units]
  }
  source <- function(i) {
    if (clustered) {
      paste0("cluster {.val {levels[[", i, "]]}} of {.code {name}}")
    } else {
      paste0("one observation (row {levels[[", i, "]]})")
    }
  }
  several <- length(singular) > 1L
  that <- if (clustered) "cluster" else "observation"

  held <- lapply(singular, function(s) setdiff(s$positions, reported))
  held_any <- sort(unique(unlist(held)))
  if (length(held_any) > 0L && !be_quiet()) {
    sets <- list()
    lines <- character()
    # A position of neither model is a parameter of the stack rather than a
    # coefficient, and is described by what it belongs to where that is known.
    if (is.null(roles)) {
      roles <- rep(NA_character_, length(labels))
    }
    for (i in which(lengths(held) > 0L)) {
      positions <- held[[i]]
      owners <- ifelse(
        is.na(models[positions]),
        paste0("role:", roles[positions]),
        paste0("model:", models[positions])
      )
      by_owner <- split(positions, factor(owners, levels = unique(owners)))
      for (k in seq_along(by_owner)) {
        sets[[length(sets) + 1L]] <- labels[by_owner[[k]]]
        m <- length(sets)
        first <- by_owner[[k]][[1]]
        model <- models[[first]]
        role <- roles[[first]]
        noun <- if (is.na(model)) "parameter" else "coefficient"
        of <- if (!is.na(model)) {
          paste0(" of {.arg ", model, "}")
        } else if (!is.na(role)) {
          paste0(" of ", role)
        } else {
          ""
        }
        lines <- c(
          lines,
          paste0(
            "{cli::qty(sets[[",
            m,
            "]])}The ",
            noun,
            "{?s} {.field {sets[[",
            m,
            "]]}}",
            of,
            " {?is/are} estimated from ",
            source(i),
            " alone."
          )
        )
      }
    }
    held_names <- labels[held_any]
    left_out <- if (several) {
      paste0("With each of those ", that, "s left out")
    } else {
      paste0("With that ", that, " left out")
    }
    inform(
      c(
        lines,
        i = paste0(
          left_out,
          " {cli::qty(held_names)}{?it has/they have} no estimate, so \\
          {?it was/they were} held fixed in the standard errors of the other \\
          estimates."
        )
      ),
      message_class = "propensity_ipw_jackknife_singular_message",
      call = NULL
    )
  }

  missing <- lapply(singular, function(s) intersect(s$positions, reported))
  missing_any <- sort(unique(unlist(missing)))
  if (length(missing_any) == 0L) {
    return(invisible(NULL))
  }
  missing_names <- labels[missing_any]
  reason <- if (clustered) {
    "a cluster-robust standard error cannot be estimated from one cluster"
  } else {
    "a standard error cannot be estimated from one observation"
  }
  with_rows <- which(lengths(missing) > 0L)
  if (length(with_rows) == 1L) {
    because <- c(
      x = paste0(
        "{cli::qty(missing_names)}{?It is/They are} estimated from ",
        source(with_rows),
        " alone, and ",
        reason,
        "."
      )
    )
  } else {
    sets <- lapply(missing, function(positions) labels[positions])
    because <- vapply(
      with_rows,
      function(i) {
        paste0(
          "{cli::qty(sets[[",
          i,
          "]])}{.field {sets[[",
          i,
          "]]}} {?is/are} estimated from ",
          source(i),
          " alone."
        )
      },
      character(1)
    )
    names(because) <- rep("x", length(because))
    because <- c(
      because,
      x = paste0(toupper(substring(reason, 1, 1)), substring(reason, 2), ".")
    )
  }
  warn(
    c(
      "{.fun ipw} cannot compute a standard error for {.field {missing_names}}.",
      because,
      i = "{cli::qty(missing_names)}The estimate{?s} {?is/are} reported with a \\
      missing standard error and interval. The other estimates are not \\
      affected."
    ),
    warning_class = "propensity_ipw_jackknife_unidentified_warning",
    call = call
  )
  invisible(NULL)
}

# The sums over the units of the stacked equations `psi`, each row first scaled
# by `row_scale` where one is given, as the solve in balanced coordinates
# scales them. This is the reduction deli takes of a stacked system it is
# handed no sums for, and the one every structured sum has to reproduce.
ipw_dense_sums <- function(psi) {
  function(theta, row_scale = NULL) {
    value <- psi(theta)
    if (!is.null(row_scale)) {
      value <- ipw_scale_rows(value, row_scale)
    }
    unname(rowSums(value))
  }
}

# A fit handed on with the sums it was solved through left off, so that it
# reads as one deli built from its stacked equations alone. The sums the solve
# in balanced coordinates reads are in its own coordinates, not those of the
# fit, and the two solves differ only in how fast they are taken.
ipw_drop_summed <- function(fit) {
  fit@summed_equations <- NULL
  fit@check_summed_equations <- TRUE
  fit
}

# The products `diag(scale) %*% x` and `x %*% diag(scale)`, taken as a scaling
# of the rows or columns of `x` rather than as a product with a matrix that is
# zero off its diagonal. Each entry of the product is then one multiplication
# instead of a sum over the whole row, which is what the matrix product costs,
# and since every term of that sum but one is zero, the two agree to the last
# bit for finite values. They differ where a value is not finite: the matrix
# product multiplies it by the zeros off the diagonal, which spreads NaN
# through its column of `diag(scale) %*% x` or its row of `x %*% diag(scale)`,
# and the solver and the bread read an evaluation as undefined for that
# reason. Input with such a value therefore takes the matrix product. The
# result carries the dimnames the matrix product gives and no other attribute.
ipw_scale_rows <- function(x, scale) {
  if (!all(is.finite(scale)) || !all(is.finite(x))) {
    return(diag(scale, nrow = length(scale)) %*% x)
  }
  ipw_scaled_product(scale * x, x, list(NULL, colnames(x)))
}

ipw_scale_cols <- function(x, scale) {
  if (!all(is.finite(scale)) || !all(is.finite(x))) {
    return(x %*% diag(scale, nrow = length(scale)))
  }
  ipw_scaled_product(
    x * rep(scale, each = nrow(x)),
    x,
    list(rownames(x), NULL)
  )
}

ipw_scaled_product <- function(out, x, dimnames) {
  attributes(out) <- list(dim = dim(x))
  if (!is.null(dimnames[[1]]) || !is.null(dimnames[[2]])) {
    dimnames(out) <- dimnames
  }
  out
}

# The derivatives and variance of a solve in balanced coordinates, checked
# against the same quantities taken with longer steps.
#
# deli differentiates with steps near `1e-9`, which resolve equations whose
# parameters sit near the scale of their spread. Data far from zero beside its
# spread, a covariate near `1e5` that varies by 1 or an outcome near `1e7`,
# leaves differences that short partly made of rounding, and the variance built
# from them can be off in its leading digits with nothing in it to say so. The
# variance is therefore rebuilt with steps ten times as long, then a hundred,
# and so on up to a hundred million. Rounding shrinks as the step grows and the
# curvature of the equations weighs more, so two neighbouring steps whose
# standard errors agree to within half a percent have resolved the equations
# to about that, and the longer of the two, which carries less rounding, is
# used. In a healthy fit the pair is deli's own step and ten times it, and the
# check costs one more set of derivatives. A ladder with no agreeing pair means
# no step resolves the equations in double precision, and the fit is reported
# as such rather than with standard errors that look like any others.
#
# `resolve` holds the positions of the parameters whose standard errors are
# compared, and `NULL` compares every one of them. A caller names the
# parameters it reports where the stack can hold others whose variance no step
# resolves, because it is zero: a clustered stack can, and the standard errors
# of those parameters are rounding of either sign at any step, which the
# comparison would read as a disagreement or a negative variance. The variance
# of the parameters left out is still read off the step the ladder settles on.
#
# `patch`, where it is given, replaces some columns of the bread at every step
# before its variance is built (see `ipw_solve_columns()`), so that the steps
# are compared, and the variance read, with those columns as the fit reports
# them. A step at which the equations cannot be evaluated is one that does not
# resolve them.
#
# `jackknife`, where it is given, asks for the delete-one-cluster variance in
# place of the sandwich, on the same ladder of steps (see
# `ipw_jackknife_ladder()`). It holds the equations in the coordinates of the
# solve with one column per cluster, `psi`, a replacement of some columns of
# their per-cluster derivatives, `patch`, and the fit's record, `record`. The
# variance is then returned in the parameters, beside the bread and what the
# singular-cluster rule found.
ipw_solve_variance <- function(
  summed_phi,
  fit,
  Tm,
  theta,
  tolerance = 5e-3,
  resolve = NULL,
  patch = NULL,
  jackknife = NULL
) {
  if (is.null(resolve)) {
    resolve <- seq_along(theta)
  }
  phi <- unname(fit@theta)
  own_step <- pmax(1e-9, 1e4 * .Machine$double.eps * abs(phi))
  if (!is.null(jackknife)) {
    return(ipw_jackknife_ladder(
      jackknife$psi,
      phi,
      own_step,
      Tm,
      theta,
      fit@n_obs,
      resolve = resolve,
      patch = jackknife$patch,
      record = jackknife$record,
      tolerance = tolerance
    ))
  }
  sandwich <- function(bread) {
    tryCatch(
      {
        inverse <- solve(bread)
        inverse %*% fit@meat %*% t(inverse)
      },
      error = function(e) NULL
    )
  }
  se <- function(v) {
    if (is.null(v) || !all(is.finite(v))) {
      return(NULL)
    }
    v <- diag(Tm %*% v %*% t(Tm))[resolve]
    if (any(v < 0)) {
      return(NULL)
    }
    sqrt(v)
  }
  # A standard error that collapsed with the equations along some direction
  # is rounding at any step, and is left to the degenerate report rather than
  # read as a disagreement.
  scale <- max(abs(theta))
  agree <- function(a, b) {
    if (is.null(a) || is.null(b)) {
      return(FALSE)
    }
    floor <- 1e3 * .Machine$double.eps * max(scale, a, b)
    reported <- pmax(a, b) > floor
    !any(reported) ||
      max(abs(a - b)[reported] / pmax(a, b)[reported]) <= tolerance
  }
  at_step <- function(stretch) {
    if (stretch == 1 && is.null(patch)) {
      v <- fit@asymptotic_variance
      return(list(bread = fit@bread, asymptotic_variance = v, se = se(v)))
    }
    bread <- if (stretch == 1) {
      fit@bread
    } else {
      tryCatch(
        -ipw_summed_jacobian(summed_phi, phi, stretch * own_step) / fit@n_obs,
        error = function(e) NULL
      )
    }
    if (is.null(bread)) {
      return(list(bread = NULL, asymptotic_variance = NULL, se = NULL))
    }
    if (!is.null(patch)) {
      bread <- patch(bread)
    }
    v <- sandwich(bread)
    list(bread = bread, asymptotic_variance = v, se = se(v))
  }

  previous <- at_step(1)
  for (stretch in 10^(1:8)) {
    current <- at_step(stretch)
    if (agree(previous$se, current$se)) {
      return(current[c("bread", "asymptotic_variance")])
    }
    previous <- current
  }
  NULL
}

# The replacement of some columns of the bread of a solve in balanced
# coordinates, `fit`, by the derivatives of the summed equations, `summed`,
# along some parameters in the coordinates the equations were written in, at
# the root `theta`. The derivatives are taken by central differences with one
# Richardson step along each of those parameters. `columns` holds their
# positions, `positions`, and `steps(theta)`, the step for each of them at
# `theta`.
#
# The steps of `ipw_solve_variance()` are short and move every parameter at
# once, which suits equations whose rounding error is small beside their
# change over such a step. The rows of a random intercept chosen by GCV or
# UBRE are sums over the groups of terms that cancel, and with a small
# smoothing parameter their rounding error is too large for those steps, so
# the standard error of the smoothing parameter can be off by a factor of
# several. Where a covariate sits far from zero beside its spread, the same
# rounding reaches the standard errors of the effects, and no step of the
# ladder resolves them. Steps of a fixed fraction of each parameter, taken one
# parameter at a time, are long enough for that rounding error, and the
# Richardson step keeps the error of the difference itself small. Only those
# columns change. The equations of these parameters do not depend on the
# others, so the directions of the balanced coordinates that move the others
# move none of these, and the other columns are free of that rounding error.
#
# The derivatives are taken once. What is returned is a function of a bread
# in balanced coordinates, one step of the ladder's, that returns it with
# those columns replaced, still in balanced coordinates, where it is
# inverted. `NULL` when a derivative cannot be computed, which leaves the
# ladder's breads with the short steps, so the caller marks the fit imprecise
# rather than report it.
ipw_solve_columns <- function(fit, summed, theta, columns, coordinates) {
  row_scale <- coordinates$row_scale
  Tm <- coordinates$T
  T_inv <- coordinates$T_inv
  positions <- columns$positions
  steps <- columns$steps(theta)
  n <- fit@n_obs

  difference <- function(k, step) {
    upper <- theta
    upper[[k]] <- upper[[k]] + step
    lower <- theta
    lower[[k]] <- lower[[k]] - step
    (summed(upper) - summed(lower)) / (2 * step)
  }
  derivatives <- lapply(seq_along(positions), function(i) {
    k <- positions[[i]]
    step <- steps[[i]]
    tryCatch(
      (4 * difference(k, step / 2) - difference(k, step)) / 3,
      error = function(e) NA_real_
    )
  })
  if (!all(is.finite(unlist(derivatives)))) {
    return(NULL)
  }
  replaced <- -matrix(unlist(derivatives), ncol = length(positions)) / n

  function(bread) {
    original <- ipw_scale_rows(bread, 1 / row_scale) %*% T_inv
    original[, positions] <- replaced
    ipw_scale_rows(original, row_scale) %*% Tm
  }
}

# The same replacement for the per-cluster derivatives of the delete-one-cluster
# variance (see `ipw_jackknife_ladder()`): the derivatives of each cluster's
# equations, `psi` with one column per cluster, along the parameters at
# `columns$positions`, in the coordinates the equations were written in, by
# central differences with one Richardson step. They are taken once, for every
# cluster.
#
# What is returned is a function of an array of per-cluster derivatives in
# balanced coordinates, those of the clusters at `clusters` or of every
# cluster, that returns it with those columns replaced in each cluster, still
# in balanced coordinates. `NULL` when a derivative cannot be computed.
ipw_solve_cluster_columns <- function(psi, theta, columns, coordinates) {
  row_scale <- coordinates$row_scale
  Tm <- coordinates$T
  T_inv <- coordinates$T_inv
  positions <- columns$positions
  steps <- columns$steps(theta)

  difference <- function(k, step) {
    upper <- theta
    upper[[k]] <- upper[[k]] + step
    lower <- theta
    lower[[k]] <- lower[[k]] - step
    (psi(upper) - psi(lower)) / (2 * step)
  }
  derivatives <- lapply(seq_along(positions), function(i) {
    k <- positions[[i]]
    step <- steps[[i]]
    tryCatch(
      (4 * difference(k, step / 2) - difference(k, step)) / 3,
      error = function(e) NA_real_
    )
  })
  if (!all(is.finite(unlist(derivatives)))) {
    return(NULL)
  }
  # One matrix per cluster of the replaced columns, indexed by cluster first.
  replaced <- aperm(
    array(unlist(derivatives), c(dim(derivatives[[1]]), length(positions))),
    c(2, 1, 3)
  )

  function(J, clusters = NULL) {
    new <- if (is.null(clusters)) {
      replaced
    } else {
      replaced[clusters, , , drop = FALSE]
    }
    for (b in seq_len(dim(J)[[1]])) {
      original <- ipw_scale_rows(J[b, , ], 1 / row_scale) %*% T_inv
      original[, positions] <- new[b, , ]
      J[b, , ] <- ipw_scale_rows(original, row_scale) %*% Tm
    }
    J
  }
}

# Settle the variances of the parameters a solve did not compare, at the
# positions `others`. Such a parameter can have a variance of zero, as one in a
# clustered stack can, and reading the variance back from the coordinates it
# was solved in leaves that zero as rounding of either sign. `scale` holds, for
# every parameter, the size of the terms its diagonal entry is summed from
# before they cancel, `diag(abs(T) %*% abs(V) %*% t(abs(T)))` for a variance
# `V` read back through `T`, and its rounding is relative to that size. It does
# not depend on the units of the parameter or of any other.
#
# An entry within `tolerance` times its scale of zero, of either sign, is
# stored as zero, along with the rest of its row and column, so that the
# matrix stays a covariance: a parameter with no variance has no covariance
# with any other. An entry that is negative beyond that, or not finite, is not
# a variance any step resolved. Its row and column are stored as missing rather
# than as numbers nothing supports, and its position is returned in
# `unsettled`. The compared parameters are left as they are.
ipw_settle_unresolved <- function(
  variance,
  others,
  scale,
  tolerance = 1e3 * .Machine$double.eps
) {
  v <- diag(variance)[others]
  floor <- tolerance * abs(scale[others])
  zero <- is.finite(v) & is.finite(floor) & abs(v) <= floor
  unsettled <- others[!is.finite(v) | (!zero & v < 0)]
  settled <- others[zero]

  variance[settled, ] <- 0
  variance[, settled] <- 0
  variance[unsettled, ] <- NA_real_
  variance[, unsettled] <- NA_real_

  list(variance = variance, unsettled = unsettled)
}

# The coordinates `ipw_solve_balanced()` solves in. Rows and columns are balanced
# by repeated division by the square roots of their largest entries, which
# brings every row and column of the result to a largest entry near 1 and is
# exact in floating point up to the rounding of the scales themselves. The
# balanced matrix is inverted when its reciprocal condition number leaves room
# to; one that does not is a system whose equations leave a direction
# undetermined, which is solved directly.
ipw_solve_coordinates <- function(jacobian, iterations = 20L) {
  p <- nrow(jacobian)
  row_scale <- rep(1, p)
  col_scale <- rep(1, p)
  finite <- all(is.finite(jacobian))

  if (finite) {
    for (i in seq_len(iterations)) {
      balanced <- row_scale * t(t(jacobian) * col_scale)
      row_max <- apply(abs(balanced), 1, max)
      row_max[row_max == 0] <- 1
      row_scale <- row_scale / sqrt(row_max)
      balanced <- row_scale * t(t(jacobian) * col_scale)
      col_max <- apply(abs(balanced), 2, max)
      col_max[col_max == 0] <- 1
      col_scale <- col_scale / sqrt(col_max)
    }
  }

  balanced <- row_scale * t(t(jacobian) * col_scale)
  inverse <- NULL
  if (finite && rcond(balanced) > ipw_solve_rcond_floor) {
    inverse <- tryCatch(solve(balanced), error = function(e) NULL)
  }

  if (is.null(inverse)) {
    return(list(inverted = FALSE))
  }

  list(
    row_scale = row_scale,
    col_scale = col_scale,
    T = col_scale * inverse,
    T_inv = ipw_scale_cols(balanced, 1 / col_scale),
    inverted = TRUE
  )
}

# The coordinates rescaled so that the step deli differentiates by, `dx` in
# each coordinate near zero, is one the differences can resolve.
#
# Two things set that step. A step along a column of `T` must move the
# parameters by at least the `dx` deli would have stepped them by directly, or
# the differences are made of rounding the original coordinates never had.
# And a parameter near `1e8` is held only to about `1e-8`, which the
# coordinates inherit as noise of about `eps |T^-1| |theta|` in each, so each
# step is kept ten thousand times its coordinate's noise, the margin deli keeps
# over a parameter's own rounding. Stretching columns changes no pivot the
# solve of the derivatives makes, so the coordinates stay as well conditioned
# as they were. What rounding the steps still leave is measured afterwards, by
# `ipw_solve_variance()`.
ipw_solve_steps <- function(coordinates, theta, dx = 1e-9) {
  noise <- drop(abs(coordinates$T_inv) %*% abs(theta))
  reach <- apply(abs(coordinates$T), 2, max)
  reach[!is.finite(reach) | reach == 0] <- 1
  step <- pmax(dx / reach, 1e4 * .Machine$double.eps * noise)
  stretch <- step / dx
  coordinates$T <- ipw_scale_cols(coordinates$T, stretch)
  coordinates$T_inv <- ipw_scale_rows(coordinates$T_inv, 1 / stretch)
  coordinates
}

# The reciprocal condition number below which the balanced derivatives are read
# as singular rather than inverted.
ipw_solve_rcond_floor <- 1e-13

# Run the solve, holding back the two reports deli makes about it in its own
# vocabulary. The first is that it could not pin the solution down, signaled as
# a `deli_solver_not_converged` warning whose text talks about
# `stacked_equations`, redundant parameters, and rank deficiency in the
# estimating equations, none of which the user wrote. The second is that the
# matrix of derivatives it differentiates those equations into came back holding
# values that are not finite, signaled as a `deli_bread_na` warning about a
# bread matrix that cannot be inverted. Both are muffled here and re-raised in
# `ipw()`'s terms: the first once the estimates exist, which is what it takes to
# say which of them the report applies to, and the second immediately, since a
# fit with no variance has no inference to report and the estimates are never
# built. This follows the treatment `ipw_contrast_reporter()` already gives base
# R's unclassed "NaNs produced" from the contrast transforms: the foreign
# condition is replaced rather than chained, so the user reads one message in
# one vocabulary.
#
# Each flag records only that the condition was raised. Neither carries data
# beyond its message, so nothing more can be read off them.
#
# A `deli_bread_na` and a variance that was not built are the same event: deli
# raises the warning exactly where it abandons the sandwich, so the flag stands
# in for the missing variance and nothing here reaches into the fit to ask.
#
# Anything in `...` is passed to `deli::estimate()`, such as a solver.
ipw_solve <- function(m, ...) {
  seen <- new.env(parent = emptyenv())
  seen$unsolved <- FALSE
  seen$no_variance <- FALSE

  fit <- withCallingHandlers(
    deli::estimate(m, ...),
    deli_solver_not_converged = function(cnd) {
      seen$unsolved <- TRUE
      rlang::cnd_muffle(cnd)
    },
    deli_bread_na = function(cnd) {
      seen$no_variance <- TRUE
      rlang::cnd_muffle(cnd)
    }
  )

  list(fit = fit, unsolved = seen$unsolved, no_variance = seen$no_variance)
}

# The scale a table of estimates is measured on: the largest magnitude anything
# in it reports, over the estimates and the standard errors alike. A table's
# rows are all built from one pair of models fitted to one sample, so a number
# many orders below this is small relative to the fit it belongs to rather than
# small in units of its own.
ipw_estimate_scale <- function(estimate, std.err) {
  values <- c(abs(estimate), std.err)
  values <- values[is.finite(values)]

  if (length(values) == 0L) {
    return(0)
  }

  max(values)
}

# A standard error the solve did not really produce, vectorized over the rows of
# one estimates table. When the estimating equations have no unique root, the
# sandwich variance along the unidentified direction collapses instead of
# growing: the zero-events fixture reports a risk difference of 0.66 with a
# standard error of 1.5e-44, a p-value of zero, and an interval of no width.
#
# The signature is the size of the standard error against the scale of the table
# it sits in, which is free of the units the outcome is measured in. An absolute
# floor is not: an outcome measured in nanomolar units gives a healthy fit an
# estimate of 6e-10 and a standard error of 1e-10, and any floor near machine
# precision reports that fit, whose test statistic is 6, as carrying no
# information. Multiplying a whole table by a constant leaves every row's
# verdict where it was.
#
# The scale is the table's rather than the row's because a row can be pinned at
# zero: a counterfactual mean the fit puts at zero comes back a few multiples of
# machine precision away from it with a standard error an order or two further
# down, and the ratio of one numerical zero to another is whatever the
# arithmetic left behind. On the constant-outcome fixture that ratio is 20,
# indistinguishable from an ordinary estimate read on its own. Every row of a
# table comes from one pair of models fitted to one sample, so what the fit is
# measured in is a property of the table.
#
# The threshold is a million units in the last place, about 2.2e-10, applied
# to that scale. Measured across the exposure types and both standard
# error paths, healthy fits keep every standard error within a factor of 36 of
# the scale of their own table, including outcomes rescaled by 1e-9; the
# degenerate fixtures sit between 4.5e16 and 4.1e27 below theirs, below a
# single unit in the last place. An outcome shifted far from zero is the
# healthy fit that comes nearest: an outcome near 1e7 that varies by 1 reports
# counterfactual means near 1e7 with standard errors near 0.06, about 6e-9 of
# the scale, which a threshold at the square root of machine epsilon reported
# as carrying no information. The threshold clears that fit until the shift is
# about 4.5e9 times its standard errors, the healthy fits above by eight orders
# of magnitude, and the degenerate fixtures by seven.
#
# A standard error of exactly zero is degenerate whatever the estimate is, and
# is taken on its own: it is what an outcome that is constant at zero in both
# arms reports, and it is degenerate even in a table whose scale is zero too.
ipw_degenerate_se <- function(estimate, std.err) {
  reported <- !is.na(estimate) & !is.na(std.err)
  scale <- ipw_estimate_scale(estimate[reported], std.err[reported])

  (reported & std.err == 0) |
    (reported & std.err < scale * 1e6 * .Machine$double.eps)
}

# The rows of an estimates table whose standard errors carry that signature,
# labeled as the table labels them: the effect and the contrast it names
# together, where the contrast is the level a counterfactual mean belongs to or
# the pair of levels an effect measure compares. A grouped table repeats each
# measure across its subgroups, so the subgroup completes the label wherever the
# row is one of those; the whole-sample rows keep the label they carry in a
# table with no groups at all.
ipw_degenerate_se_rows <- function(estimates) {
  degenerate <- ipw_degenerate_se(estimates$estimate, estimates$std.err)

  labels <- if (is.null(estimates$contrast)) {
    estimates$effect
  } else {
    paste(estimates$effect, "for", estimates$contrast)
  }

  if (!is.null(estimates$group)) {
    grouped <- estimates$group != ipw_overall_group
    labels[grouped] <- paste(
      labels[grouped],
      "in",
      estimates$group[grouped]
    )
  }

  labels[degenerate]
}

# Report standard errors that collapsed on a fit nothing else has anything to
# say about. The signature was consulted only where the solver had already
# reported a solve it could not pin down, which left the same collapse silent
# wherever the numbers came back cleanly: an outcome that does not vary within
# an exposure arm returns its contrast with an interval of no width and a
# p-value of zero, and said so on both standard error paths without a word.
#
# Raised from the seam each path finishes its estimates at, so it fires once per
# fit. The M-estimation path raises it only where `warn_ipw_unsolved()` does not,
# which is the more specific report of the two and already names these rows.
#
# The wording is neutral about how the numbers were arrived at, because the
# linearization path has no solver and no estimating equations to speak of.
warn_ipw_degenerate_se <- function(estimates, call = rlang::caller_env()) {
  affected <- ipw_degenerate_se_rows(estimates)

  if (length(affected) == 0) {
    return(invisible(FALSE))
  }

  warn(
    c(
      "The standard error{?s} reported for {.val {affected}} {?is/are} not \\
      meaningful.",
      x = "{cli::qty(affected)}{?It is/They are} zero, or so small beside the \\
      estimate{?s} {?it accompanies/they accompany} that the test statistic{?s} \\
      and the interval{?s} built from {?it/them} carry no information.",
      i = "An exposure group the outcome does not vary within is one cause: \\
      its counterfactual mean, and any contrast built on that mean, is then a \\
      fixed value rather than a quantity with any spread. Check the outcome \\
      within each level of the exposure.",
      i = "An outcome far from zero beside its spread is another: the \\
      standard errors are then below what double precision resolves beside \\
      the estimates. Center or rescale the outcome before fitting.",
      i = "The estimates are reported as they were computed."
    ),
    warning_class = "propensity_ipw_degenerate_se_warning",
    call = call
  )

  invisible(TRUE)
}

# Report a solve the equations do not pin down, naming the rows whose standard
# errors came back degenerate and saying that the others, read from the same
# variance, are no more reliable. The estimates stay in the output: they are the
# values the solver returned and remain the g-computation point estimates, and
# it is the inference around them that is empty.
#
# The row labels come from the estimates table rather than from the spec, so a
# categorical exposure names the effect and the contrast together and the other
# exposure types name the effect alone.
warn_ipw_unsolved <- function(estimates, call = rlang::caller_env()) {
  affected <- ipw_degenerate_se_rows(estimates)

  degenerate_bullet <- if (length(affected) > 0) {
    c(
      x = "The standard error{?s} reported for {.val {affected}} {?is/are} not \\
      meaningful: {?it collapsed/they collapsed} to essentially zero, which \\
      makes the test statistic{?s} and the interval{?s} built from {?it/them} \\
      meaningless too."
    )
  } else {
    NULL
  }

  warn(
    c(
      "The estimating equations behind these estimates have no unique root at \\
      the values the solver returned.",
      degenerate_bullet,
      x = "No standard error in the table is reliable, since every one of \\
      them is read from the same variance.",
      i = "At least one direction in the parameter space leaves the equations \\
      unchanged, so the sandwich variance along it is not identified.",
      i = "An exposure level in which every outcome is an event, or none is, \\
      is one cause: the outcome model has no finite fit within it. Check the \\
      outcome within each level of the exposure, and both designs for columns \\
      that duplicate one another.",
      i = "A covariate or outcome far from zero beside its spread is another: \\
      double precision cannot then resolve the equations near their root. \\
      Center or rescale such a covariate, and center such an outcome, before \\
      fitting both models.",
      i = "The estimates are reported as the solver returned them."
    ),
    warning_class = "propensity_ipw_solver_warning",
    call = call
  )
}

# The exposure arms the outcome can be looked at within, as a named list of the
# outcome values in each. A binary exposure has the two the contrasts compare, a
# categorical exposure has one per level, and a continuous exposure has none:
# its dose is not a grouping, so there is nothing to look within and this
# derives nothing.
ipw_exposure_arms <- function(spec) {
  y <- spec$outcome$y

  switch(
    spec$exposure_type,
    binary = list(
      "the unexposed group" = y[spec$exposure == 0],
      "the exposed group" = y[spec$exposure == 1]
    ),
    categorical = stats::setNames(
      lapply(
        seq_len(ncol(spec$exposure)),
        function(i) y[spec$exposure[, i] == 1]
      ),
      paste("the", colnames(spec$exposure), "level")
    ),
    NULL
  )
}

# How the outcome is degenerate within an arm, phrased for the coding it is
# read under. A binomial outcome is an indicator, so a constant one is every
# observation an event or none, and any other outcome is described by the single
# value it takes. An arm with no observations in it is degenerate for the same
# reason and is described as the empty arm it is.
ipw_degenerate_arm_label <- function(values, family) {
  if (length(values) == 0) {
    return("holds no observations")
  }

  value <- values[[1]]

  if (identical(family, "binomial") && value %in% c(0, 1)) {
    if (value == 0) {
      return("holds no events")
    }

    return("holds nothing but events")
  }

  paste0("holds the single outcome value ", format(value))
}

# Refuse a fit whose sandwich variance double precision cannot resolve. The
# derivatives behind it moved in their leading digits with the length of the
# step they were taken over, which is what data far from zero beside its spread
# does to them, and what a few extreme outcome values can do. The remedy for a
# covariate, centering or rescaling it, changes neither the weights nor the
# effects; centering an outcome or an offset leaves the weights and the
# contrasts of a linear outcome model alone but moves the means, so the report
# claims nothing about the effects. An error, for the reason the no-variance
# report below is one: standard errors that are wrong in their leading digits
# look like any others once they are printed.
#
# `flags` names what each unit of a delete-one variance is, a cluster or a
# unit, where the coefficients that variance found estimated from one of them
# alone changed from one step to the next, which the report then says too.
abort_ipw_imprecise <- function(flags = NULL, call = rlang::caller_env()) {
  flag_line <- NULL
  if (!is.null(flags)) {
    single <- if (identical(flags, "unit")) "observation" else flags
    flag_line <- c(
      x = "{.fun ipw} could not tell which coefficients are estimated from a \\
      single {single}, because the answer changed from one step length to the \\
      next."
    )
  }
  abort(
    c(
      "Can't compute standard errors for this fit in double precision.",
      x = "The derivatives of the estimating equations change in their \\
      leading digits with the step they are taken over, so the variance built \\
      from them is not determined.",
      flag_line,
      i = "A variable whose values sit far from zero beside their spread is \\
      the usual cause, such as a covariate near a million that varies by a few \\
      units, or an outcome or an offset shifted far from zero.",
      i = "Center or rescale such a covariate, and center such an outcome or \\
      offset, before fitting both models, or check for extreme outcome values. \\
      The weights are unchanged, and the equations become ones double \\
      precision can resolve."
    ),
    error_class = "propensity_ipw_precision_error",
    call = call
  )
}

# Report a fit whose variance could not be built, in the terms of the fit the
# user handed over rather than of the matrix deli could not invert. Three things
# arrive here. One is an outcome that never varies within an exposure arm, which
# leaves the outcome model with no finite fit inside that arm and the equations
# without a finite derivative at the solution; the fit carries that structure
# and it is read off and named. Another is a design the fits kept every
# coefficient for but that all but repeats itself, whose derivatives are not
# finite at the solution without any arm being degenerate, and the third a
# covariate so far from zero beside its spread that the same happens. Nothing
# in the fit names either of those, so the report says what is true of all of
# them and where to look.
#
# Only the first degenerate arm is named: the fix is to drop it or to remodel
# the outcome, after which the fit runs again and finds the next.
#
# This is an error rather than a warning because there is nothing to return: the
# standard errors, the intervals, and the p-values all come from the variance,
# and `ipw()` reports estimates with inference or not at all.
abort_ipw_no_variance <- function(spec, call = rlang::caller_env()) {
  arms <- ipw_exposure_arms(spec)
  degenerate <- vapply(
    arms,
    function(values) length(unique(values)) <= 1,
    logical(1)
  )

  if (any(degenerate)) {
    arm <- names(arms)[degenerate][[1]]
    described <- ipw_degenerate_arm_label(
      arms[degenerate][[1]],
      spec$outcome$family
    )
    diagnosis <- c(
      x = "The outcome does not vary within {arm}, which {described}.",
      i = "The outcome model has no finite fit within an arm whose outcome \\
      never varies, so the stacked estimating equations have no finite \\
      derivative at the values the solver returned and there is no variance to \\
      build from them.",
      i = "Drop that arm and estimate the effect among the ones that are left, \\
      or model an outcome that varies within every arm."
    )
  } else {
    diagnosis <- c(
      i = "The stacked estimating equations have no finite derivative at the \\
      values the solver returned, so there is no variance to build from them.",
      i = "Check the outcome within each level of the exposure, and both \\
      designs for columns that all but duplicate one another: a column the fit \\
      kept a coefficient for can still leave the equations flat enough here \\
      that their derivatives are not finite.",
      i = "A covariate far from zero beside its spread does the same, as the \\
      intercept and its coefficient cancel. Center or rescale it before \\
      fitting both models; the weights and the effects are unchanged."
    )
  }

  abort(
    c(
      "Can't compute a variance for this fit.",
      diagnosis,
      i = "{.fun ipw} reports estimates with inference or not at all, so no \\
      estimates are returned."
    ),
    error_class = "propensity_ipw_variance_error",
    call = call
  )
}

# The scale a reported coefficient is on, taken from the outcome-model link.
# Only the identity link needs the caller's help. A coefficient of a logit model
# is a log odds ratio per unit of the column it multiplies and one of a log
# model is a log risk ratio, whatever that column is, so those words are honest
# of every row this package reports and are fixed here.
#
# At an identity link the word depends on what the row claims, which is the
# caller's to know: `diff` where the row is a contrast of two treatment levels,
# `slope` where it is a per-unit change in a dose, shifted or scaled or not, and
# `coef` where the row is named after its own coefficient and claims nothing
# further. The three are kept apart because `diff` and `slope` each carry an
# evaluated-at claim, and reusing one of them for a basis coefficient would make
# the same word mean two things.
ipw_effect_label <- function(link, identity, call = rlang::caller_env()) {
  switch(
    link,
    identity = identity,
    logit = "log(or)",
    log = "log(rr)",
    abort(
      "Unsupported outcome link {.val {link}} for a continuous exposure.",
      error_class = "propensity_ipw_link_error",
      call = call
    )
  )
}

# The description of a coefficient-shaped surface: which columns of the outcome
# design carry causal content, and how each of them is named. A surface
# described this way reports the outcome block of theta directly and
# standardizes nothing, so what it reports are the weighted fit's own
# coefficients. `contrast` and `group` are each present only where they name
# something, since a column repeating one value down the table would read as a
# contrast, or a group, that was named.
ipw_coefficient_rows <- function(col, effect, contrast = NULL, group = NULL) {
  list(col = col, effect = effect, contrast = contrast, group = group)
}

# Build the estimates table from the solved rows of theta, mirroring the column
# layout that calculate_estimates() produces on the linearization path so the
# two SE methods return the same shape. The rows are addressed by their theta
# positions, not by name: theta names are not unique across blocks (a ps or
# outcome covariate can share a contrast label such as "rd" or "diff"), so name
# subsetting could silently return the wrong row.
ipw_mestimation_estimates <- function(
  spec,
  fit,
  layout,
  conf_level,
  call = rlang::caller_env()
) {
  co <- stats::coef(fit)
  vc <- stats::vcov(fit)
  se <- sqrt(diag(vc))

  # A coefficient-shaped surface reports coefficients of the marginal structural
  # model, addressed by their outcome-block theta positions; the cell-shaped
  # surfaces report the contrast rows. Positions are used, not names, since
  # theta names are not unique across blocks.
  contrast <- NULL
  group <- NULL

  if (!is.null(spec$coefficients)) {
    idx <- layout$idx$out[spec$coefficients$col]
    effect <- spec$coefficients$effect
    contrast <- spec$coefficients$contrast
    group <- spec$coefficients$group
  } else {
    # The counterfactual mean at each exposure level is a reported row, and the
    # means are already the mu block, so the reported rows read it alongside the
    # contrasts built over it. A declared joint exposure reports its cell means
    # the same way but has no stratum blocks, `.by` being refused for it.
    idx <- if (is.null(spec$joint)) {
      c(
        layout$idx$mu[ipw_mu_order(spec)],
        layout$idx$contrast,
        layout$idx$by_mu[ipw_by_mu_order(spec)],
        layout$idx$by_contrast
      )
    } else {
      c(layout$idx$mu, layout$idx$contrast)
    }
    rows <- ipw_estimate_rows(spec)
    effect <- rows$effect
    contrast <- rows$contrast
    group <- rows$group
  }

  out <- ipw_estimates_frame(
    effect = effect,
    contrast = contrast,
    group = group,
    estimate = unname(co[idx]),
    std.err = unname(se[idx]),
    conf_level = conf_level,
    df = ipw_cluster_reference_df(spec$cluster)
  )

  # The covariance of the reported effects, taken from the same rows and columns
  # of the sandwich the standard errors came from. The effect measures are
  # transformations of one another's marginal means, so they covary, and that
  # part of the fit is recoverable from nowhere else in the result. The block
  # arrives under the theta names, which are not unique across blocks and read as
  # seeds rather than as effects, so it is relabeled the way every surface of the
  # result labels its rows.
  attr(out, "ipw_vcov") <- ipw_vcov_block(vc, idx, ipw_effect_labels(out))

  out
}

# The estimates table itself: the reported rows, the Wald interval around each
# of them, and the columns that name them, in the layout every `ipw()` route
# returns. What differs between routes is where the estimate and the standard
# error come from, so that is all a route supplies. The interval and the p-value
# are read against the standard normal, or against t on `df` degrees of freedom
# for a clustered result (see `ipw_cluster_reference_df()`), which is what
# `tidy()` and `pool_ipw()` read.
ipw_estimates_frame <- function(
  effect,
  contrast,
  group,
  estimate,
  std.err,
  conf_level,
  df = NULL
) {
  z <- estimate / std.err
  z_val <- ipw_critical_value(conf_level, df)

  out <- data.frame(
    effect = effect,
    estimate = estimate,
    std.err = std.err,
    z = z,
    ci.lower = estimate - z_val * std.err,
    ci.upper = estimate + z_val * std.err,
    conf.level = conf_level,
    p.value = ipw_p_value(z, df)
  )

  # The columns that name a row lead the table, in the order a label pastes
  # them: the effect measure, then the contrast a categorical exposure compares,
  # then the subgroup a `.by` request reports within. Each of the last two is
  # present only where it names something, since a column repeating one value
  # down the table would read as a contrast, or a subgroup, that was named. They
  # are inserted together rather than one after the other, because inserting
  # each immediately after effect would leave them in the reverse order.
  keys <- out["effect"]
  if (!is.null(contrast)) {
    keys$contrast <- contrast
  }
  if (!is.null(group)) {
    keys$group <- group
  }
  if (length(keys) > 1L) {
    out <- cbind(keys, out[setdiff(names(out), "effect")])
  }

  out
}

# The labels every surface of a result keys its effects by: the effect measure,
# then the contrast where a categorical exposure reports one row per contrast,
# then the subgroup where a `.by` request reports one row per subgroup. Each
# column a frame carries narrows the label, and a frame carrying neither is
# keyed by the measure alone.
#
# causalgenerics holds a function of the same name and the same rule, and the
# duplication is deliberate: that copy labels what the accessors present, and
# this one labels what is stored, so the block a result carries is keyed the
# moment it is built rather than at whatever later point something reads it.
# That copy also reads the column a result stored under either name, because it
# reads frames built by any version of this package; this one reads only frames
# this package has just built, so it reads the one name they carry.
ipw_effect_labels <- function(estimates) {
  parts <- list(estimates$effect)

  for (column in c("contrast", "group")) {
    if (!is.null(estimates[[column]])) {
      parts <- c(parts, list(estimates[[column]]))
    }
  }

  do.call(paste, parts)
}

# A square block of the joint sandwich, relabeled on both margins. Blocks are
# addressed by position because theta names are not unique across blocks, and
# the labels a block is read under belong to whatever reads it rather than to
# the seed the solver was started from.
ipw_vcov_block <- function(vc, idx, labels) {
  block <- vc[idx, idx, drop = FALSE]
  dimnames(block) <- list(labels, labels)
  block
}

# The block of the joint sandwich belonging to one component model, under the
# names that model calls its own parameters. Those names come from the layout,
# which seeds each block from the fitted model it stands for, rather than from
# the solved fit.
ipw_component_vcov <- function(vc, layout, block) {
  idx <- layout$idx[[block]]
  ipw_vcov_block(vc, idx, names(layout$init)[idx])
}

# Number of contrast blocks the estimates table holds: one per non-reference
# level for a categorical exposure, a single block otherwise.
ipw_n_contrasts <- function(spec) {
  if (identical(spec$exposure_type, "categorical")) {
    spec$ps$k - 1L
  } else {
    1L
  }
}
