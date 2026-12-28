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

# ---- sampling weights -------------------------------------------------------

# The sampling weights a binary, categorical, or continuous propensity score
# model was fit with, one per unit of the rows every other vector in the spec
# covers, or `NULL` for a model fit without case weights. They are the model's
# own prior weights: the documented way to bring sampling weights to `ipw()` is
# to fit the propensity score model with them as case weights and hand the same
# vector to the weight function, so the model is the one place they are
# recorded. A fit whose prior weights are all one is a fit without them, which
# keeps every route that never had sampling weights on the code it ran before.
#
# The prior weights cover the rows the model analyzed. Without `.data` those
# are the rows the exposure and the design are read over. With `.data`,
# `data_rows` holds the rows of it the extraction kept, and a fit made under
# `na.exclude` is padded to the frame it was given before those rows are taken,
# the way its scores are. Whatever is left has to have one value per unit, or
# the weights belong to other rows than the ones `.data` describes.
#
# A propensity score model fit to other rows than the outcome model is refused
# by the row check the stacked system makes once the weights are compared, and
# its case weights are read here only where they can be placed on the rows of
# `.data`. Where they cannot, as for a fit made under `na.omit` beside an
# outcome model that dropped rows it kept, that refusal is made here instead,
# since no other report applies to such a pair. `linearization` says whether
# the refusal may point to `se_method = "linearization"`, as
# `ipw_linearization_offered()` reads it.
ipw_ps_sampling_weights <- function(
  ps_mod,
  n,
  data_rows = NULL,
  linearization = FALSE,
  call = rlang::caller_env()
) {
  s <- ipw_model_prior_weights(ps_mod)
  if (is.null(s)) {
    return(NULL)
  }

  s <- as.double(s)
  if (all(s == 1)) {
    return(NULL)
  }
  n_fit <- length(s)

  if (!is.null(data_rows)) {
    padded <- pad_dropped_rows(ps_mod, s)
    if (length(padded) == length(data_rows)) {
      s <- padded[data_rows]
    }
  }

  if (length(s) != n || anyNA(s)) {
    n_ps <- NROW(ps_mod$fitted.values)
    if (!identical(as.integer(n_ps), as.integer(n))) {
      abort_ipw_fewer_outcome_rows(
        n_ps,
        n,
        linearization = linearization,
        call = call
      )
    }

    # The size of `.data` itself, which the restriction to the rows every model
    # read may have cut down to `n`. Both are reported when they differ, since
    # the caller knows the first and the case weights were matched to the
    # second.
    data_n <- if (is.null(data_rows)) n else length(data_rows)
    found <- if (identical(as.integer(data_n), as.integer(n))) {
      "{.arg wt_mod} was fit with {n_fit} case weight{?s}, read as sampling \\
      weights, and {.arg .data} has {data_n} row{?s}."
    } else {
      "{.arg wt_mod} was fit with {n_fit} case weight{?s}, read as sampling \\
      weights, and {.arg .data} has {data_n} row{?s}, {n} of them complete in \\
      every column the models read."
    }

    abort(
      c(
        "The case weights of {.arg wt_mod} must cover the rows of \\
        {.arg .data}.",
        x = found,
        i = "Supply the data the models were fit to, or omit {.arg .data}."
      ),
      error_class = "propensity_ipw_data_error",
      call = call
    )
  }

  s
}

# Weights described by sampling weights: the balancing weights times them. A
# unit of sampling weight zero takes no part in the population the weights
# describe, so its weight is exactly zero, whatever its balancing weight comes
# to at the value of theta being evaluated. A balancing weight can be infinite
# or undefined there, at a propensity score of exactly 0 or 1 that the solver
# passes through, and multiplying it by zero would carry that into the rows.
ipw_sampling_product <- function(w, s) {
  if (is.null(s)) {
    return(w)
  }

  ws <- w * s
  ws[s == 0] <- 0
  ws
}

# A block of estimating functions, one column per unit, with the columns of the
# units of sampling weight zero set to exactly zero. Every block that is a sum
# over units is multiplied by the sampling weights, either through the `weights`
# argument of the deli equation that builds it or by `ipw_sampling_rows()`
# below, and this is what makes a unit of weight zero contribute nothing to
# either side of the sandwich even where a factor of its row is not finite.
ipw_sampled_rows <- function(rows, s) {
  if (is.null(s) || is.null(rows)) {
    return(rows)
  }

  rows[, s == 0] <- 0
  rows
}

# A block of estimating functions written without the sampling weights, with
# each unit's column multiplied by its sampling weight.
ipw_sampling_rows <- function(rows, s) {
  if (is.null(s) || is.null(rows)) {
    return(rows)
  }

  ipw_sampled_rows(sweep(rows, 2L, s, `*`), s)
}

# The weights the marginal means standardize the counterfactual predictions
# over: the estimand's tilt times the sampling weights. Either can be absent,
# the tilt for ate, whose tilt is the constant one, and the sampling weights
# for a fit made without them; with neither the means are plain means, which is
# the seed and the row an unweighted ate has always had.
ipw_population_weight <- function(tilt, s) {
  if (is.null(s)) {
    return(tilt)
  }

  if (is.null(tilt)) s else tilt * s
}

ipw_spec_binary <- function(
  ps_mod,
  outcome_mod,
  .data = NULL,
  estimand = NULL,
  ps_link = NULL,
  .by = NULL,
  censoring = NULL,
  call = rlang::caller_env()
) {
  assert_class(ps_mod, "glm")
  assert_class(outcome_mod, c("glm", "lm"))
  check_ipw_ps_response(ps_mod, call = call)
  check_ipw_offset(outcome_mod, call = call)
  check_ipw_outcome_response(outcome_mod, call = call)
  check_ipw_outcome_family(outcome_mod, call = call)

  exposure_name <- fmla_extract_left_chr(ps_mod)

  check_ipw_outcome_exposure(outcome_mod, exposure_name, call = call)

  # Read before the designs are built rather than with the rest of what the
  # weights record: a numerator model's design is rebuilt from `.data` alongside
  # them, so the columns it reads have to be among the ones the rebuild asks for
  # before it goes looking for them.
  wts <- extract_weights(outcome_mod)
  numerator_mod <- numerator_model(wts)

  linearization_hint <- ipw_linearization_offered(
    outcome_mod,
    exposure_name,
    wts,
    estimand = estimand,
    .by = .by
  )
  extracted <- ipw_extract_ps_design(
    ps_mod,
    outcome_mod,
    .data = .data,
    exposure_name = exposure_name,
    exposure_type = "binary",
    check_exposure_levels = TRUE,
    numerator_mod = numerator_mod,
    linearization_hint = linearization_hint,
    outcome_rows = if (!is.null(censoring)) "uncensored" else "refuse",
    censoring = censoring,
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

  # A propensity score model fit with case weights is read as one fit with
  # sampling weights, and every estimating function below is multiplied by
  # them. Which field holds the prior weights is the class's own business,
  # which the shared reader settles.
  sampling_weights <- ipw_ps_sampling_weights(
    ps_mod,
    length(exposure),
    data_rows = extracted$data_rows,
    linearization = linearization_hint,
    call = call
  )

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
  ps_link_supported <- c("logit", "probit", "cloglog")
  if (!isTRUE(ps_link %in% ps_link_supported)) {
    abort(
      c(
        "{.fun ipw} does not support the {.val {ps_link}} link for a binary \\
        propensity score model.",
        i = "Supported links: {.val {ps_link_supported}}.",
        i = "Refit {.arg wt_mod} with a supported link, or set {.arg ps_link} \\
        to one of them."
      ),
      error_class = "propensity_ipw_link_error",
      call = call
    )
  }

  estimand <- check_estimand(
    wts,
    estimand,
    call = call,
    censoring = !is.null(censoring)
  )

  # A numerator model joins the stack the way the propensity score model does,
  # so it goes through the same guards and is refused on the same terms. Its
  # design is rebuilt from `.data` where the caller supplied one, over the rows
  # every other design here is built over.
  numerator_block <- ipw_binary_numerator_block(
    numerator_mod,
    .data = if (!is.null(.data)) mm_data,
    ps_weights = ipw_padded_prior_weights(ps_mod),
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
    ipw_outcome_model_rows(exposure, extracted),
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
  check_ipw_by_sampled_levels(
    by,
    exposure,
    exposure_values,
    exposure_name,
    sampling_weights,
    call = call
  )

  spec <- ipw_spec_rows_check(
    list(
      exposure_type = "binary",
      estimand = estimand,
      n = length(z),
      # The sampling weights every unit's estimating functions are multiplied
      # by, or `NULL` for a propensity score model fit without case weights.
      sampling_weights = sampling_weights,
      exposure = z,
      # The levels the exposure was coded on, reference first. The reported rows
      # name them: one counterfactual mean per level, and the pair the contrast
      # rows compare.
      exposure_levels = as.character(exposure_values),
      ps = list(
        X = ps_X,
        link = ps_link,
        coefs = stats::coef(ps_mod),
        k = 2L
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
        weights = as.double(wts),
        sampling_weighted = is_sampling_weighted(wts)
      ),
      contrasts = contrasts,
      by = by,
      focal_level = NULL,
      reference_level = NULL
    ),
    extracted
  )
  ipw_censoring_spec(spec, extracted, censoring, outcome, wts)
}

# The stabilization block a binary exposure's numerator model contributes: the
# design its coefficients multiply, and the link its fitted probability is read
# back through. The score the block solves is the binomial score, which is what
# a numerator of a binary exposure is fit by, so the block needs nothing else.
#
# Every guard here is the guard the binary propensity score model meets, read
# for the argument the numerator model arrived in: the same family, the same
# three links, the same refusal of a penalized fit, the same rank requirement,
# and the same recovery of a design from a fit that keeps no model frame. Its
# case weights have to be the propensity score model's: none where that model
# has none, and the same sampling weights where it was fit with them.
#
# `.data` is the frame every other design in the stack is rebuilt from, over the
# rows every model read, and this design is rebuilt from it alongside them.
# Without one the design is read off the fit itself.
#
# `component` names the component whose weights the numerator was built for on
# the joint route, where naming the argument alone would leave a caller with two
# stabilized components unable to tell which fit is refused.
#
# `ps_weights` are the propensity score model's prior weights, padded to the
# frame it was given, which the numerator model's are held to. The joint route
# passes none, since it refuses case weights on every model it stacks.
ipw_binary_numerator_block <- function(
  numerator_model,
  .data = NULL,
  component = NULL,
  ps_weights = NULL,
  call = rlang::caller_env()
) {
  if (is.null(numerator_model)) {
    return(NULL)
  }

  labels <- ipw_numerator_labels(component)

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
    ps_weights = ps_weights,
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
# read for the argument the numerator model arrived in: the same reading of case
# weights, held to the propensity score model's as the binary block holds its
# own, the same rank requirement, and the same recovery of a design from a fit
# that keeps no model frame. The level guard has no counterpart there, because
# the propensity score model's levels have nothing to agree with.
#
# `component` names the component whose weights the numerator was built for on
# the joint route, where naming the argument alone would leave a caller with two
# stabilized components unable to tell which fit is refused.
ipw_categorical_numerator_block <- function(
  numerator_model,
  ps_mod,
  .data = NULL,
  component = NULL,
  ps_weights = NULL,
  call = rlang::caller_env()
) {
  if (is.null(numerator_model)) {
    return(NULL)
  }

  check_ipw_numerator_model_weights(
    numerator_model,
    component = component,
    ps_weights = ps_weights,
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
  outcome_rows = c("refuse", "stack", "ignore", "uncensored"),
  linearization_hint = FALSE,
  censoring = NULL,
  call = rlang::caller_env()
) {
  outcome_rows <- rlang::arg_match(outcome_rows)

  # First, and independent of `.data`: the propensity model has to have a
  # coefficient for every column of the design that follows. Every route below
  # produces the full design, and everything downstream multiplies the two
  # positionally.
  check_ipw_model_rank(stats::coef(ps_mod), "wt_mod", call = call)

  # Weights times a censoring factor are read over every unit the treatment
  # model was fit to, censored units included, with the outcome model's rows
  # placed among them by the censoring record.
  if (identical(outcome_rows, "uncensored") && !is.null(.data)) {
    return(ipw_extract_censored_design(
      ps_mod,
      outcome_mod,
      .data,
      exposure_name = exposure_name,
      exposure_type = exposure_type,
      counterfactual = counterfactual,
      check_exposure_levels = check_exposure_levels,
      ps_design = ps_design,
      numerator_mod = numerator_mod,
      censoring = censoring,
      call = call
    ))
  }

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

  # The rows of a supplied `.data` the restriction below keeps, which the
  # result reports so that what a caller reads per unit off a fit can be
  # restricted to the same rows. `NULL` keeps every row, as it does without
  # `.data`, where every vector here is the fit's own.
  data_rows <- NULL
  ps_rows <- NULL
  rows_check <- NULL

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
        n_ps,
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
    data_rows <- ipw_restricted_rows(.data, required, n_fitted)
    if (!is.null(data_rows)) {
      .data <- .data[data_rows, , drop = FALSE]
    }

    if (!identical(nrow(.data), n_fitted)) {
      abort(
        c(
          "{.arg .data} must have one row per observation the models were fit \\
          to.",
          x = "{.arg .data} has {nrow(.data)} rows.",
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
      rows_check$fewer_outcome_rows <- c(n_ps, n_fitted)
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

  check_ipw_censoring_design(rows_check$censoring_design, call = call)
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
    observed = analysis[ps_complete]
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
# over rows with no outcome, and that carry no sampling weights, which it has
# no influence functions for. The estimand is read the way the call would read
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
      is_sampling_weighted(wts) ||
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
# exposure alone, with an intercept. `check_ipw_linearization_outcome()` refuses
# exactly the models this rejects.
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
ipw_model_covariates <- function(mod) {
  all.vars(stats::delete.response(stats::terms(mod)))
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
restrict_ipw_data <- function(.data, columns, n_fitted) {
  kept <- ipw_restricted_rows(.data, columns, n_fitted)
  if (is.null(kept)) {
    return(.data)
  }

  .data[kept, , drop = FALSE]
}

# Which rows of `.data` the restriction above keeps, as a logical vector over
# the rows `.data` arrived with, or `NULL` where it keeps them all. Anything
# else read per unit off a fit rather than off `.data`, such as the case weights
# of a propensity score model fit under `na.exclude`, is padded to the frame the
# fit was given and then restricted by the same rows.
ipw_restricted_rows <- function(.data, columns, n_fitted) {
  if (identical(nrow(.data), n_fitted)) {
    return(NULL)
  }

  present <- intersect(columns, names(.data))
  complete <- stats::complete.cases(.data[present])

  if (!identical(sum(complete), n_fitted)) {
    return(NULL)
  }

  complete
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

  model.matrix(mod_terms, data = frame, contrasts.arg = mod$contrasts)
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
  censoring = NULL,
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
    outcome_rows = if (!is.null(censoring)) "uncensored" else "refuse",
    censoring = censoring,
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

  # A multinom fit with case weights is read as one fit with sampling weights,
  # on the terms the binary route reads its model. A multinom always carries a
  # length-n vector of prior weights, unit for an unweighted fit, which the
  # reader takes as no sampling weights at all.
  sampling_weights <- ipw_ps_sampling_weights(
    ps_mod,
    length(exposure),
    data_rows = extracted$data_rows,
    call = call
  )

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
    ps_weights = ipw_padded_prior_weights(ps_mod),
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
  estimand <- check_estimand(
    wts,
    estimand,
    call = call,
    censoring = !is.null(censoring)
  )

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
  check_ipw_by_sampled_levels(
    by,
    exposure,
    levs,
    exposure_name,
    sampling_weights,
    call = call
  )

  spec <- ipw_spec_rows_check(
    list(
      exposure_type = "categorical",
      estimand = estimand,
      n = length(exposure),
      sampling_weights = sampling_weights,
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
        weights = as.double(wts),
        sampling_weighted = is_sampling_weighted(wts)
      ),
      contrasts = contrasts,
      by = by,
      joint = joint,
      focal_level = focal_level,
      reference_level = levs[[1]]
    ),
    extracted
  )
  ipw_censoring_spec(spec, extracted, censoring, outcome, wts)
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
  estimand = NULL,
  stacked = TRUE,
  ps_model = NULL,
  censoring = NULL,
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
    check_ipw_rlm_case_weights(ps_mod, call = call)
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

  # The sampling weights over the same rows, which are the case weights the fit
  # was made with: those cover the rows it analyzed, which are the rows left
  # once the padding is dropped. The spread, the marginal moments, and the
  # integrated numerator's average were read with them when the weights were
  # built, so the seeds read them too. A fit whose case weights are all one
  # carries none.
  ps_fit_weights <- ipw_model_prior_weights(ps_mod)
  if (!is.null(ps_fit_weights)) {
    ps_fit_weights <- as.double(ps_fit_weights)
    if (all(ps_fit_weights == 1)) {
      ps_fit_weights <- NULL
    }
  }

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
    outcome_rows = if (!is.null(censoring)) {
      "uncensored"
    } else if (stacked) {
      "refuse"
    } else {
      "ignore"
    },
    censoring = censoring,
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

  # The same case weights over the rows the stack analyzes, which every unit's
  # estimating functions are multiplied by. They are read on the terms the
  # binary route reads its model's, so they follow `.data` the same way.
  sampling_weights <- ipw_ps_sampling_weights(
    ps_mod,
    length(exposure),
    data_rows = extracted$data_rows,
    call = call
  )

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
    stacked && !is.null(.data) && identical(ratio$numerator, "integrated")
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
      ps_weights = ipw_padded_prior_weights(ps_mod),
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
  #
  # Weights with a censoring factor may be asked for by their whole label, such
  # as `"ate, uncensored"`, so it is the treatment part of the label that is
  # checked here.
  requested <- estimand
  if (!is.null(censoring) && is.character(estimand) && length(estimand) == 1L) {
    requested <- split_censoring_estimand(estimand)$treatment
  }
  check_estimand_known(requested, from_weights = FALSE, call = call)

  # A continuous exposure supports only the ate estimand. This guard fires before
  # check_estimand() so an unsupported request errors with its own class rather
  # than as an estimand-versus-weights mismatch.
  if (!is.null(requested) && !identical(requested, "ate")) {
    abort(
      c(
        "{.fun ipw} only supports the {.val ate} estimand for a continuous \\
        exposure.",
        x = "The {.val {estimand}} estimand is not available for a continuous \\
        exposure.",
        i = "Use {.code estimand = \"ate\"} or omit {.arg estimand}."
      ),
      error_class = "propensity_ipw_estimand_error",
      call = call
    )
  }
  estimand <- check_estimand(
    wts,
    estimand,
    call = call,
    censoring = !is.null(censoring)
  )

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

  spec <- ipw_spec_rows_check(
    list(
      exposure_type = "continuous",
      estimand = estimand,
      n = length(exposure),
      # The sampling weights every unit's estimating functions are multiplied
      # by, or `NULL` for a propensity score model fit without case weights.
      sampling_weights = sampling_weights,
      exposure = exposure,
      ps = list(
        X = ps_X,
        kind = ps_model$kind,
        link = ps_model$link,
        psi_loss = ps_model$psi_loss,
        psi_k = ps_model$psi_k,
        penalty = ps_model$penalty,
        coefs = stats::coef(ps_mod),
        fit_exposure = ps_fit_exposure,
        fit_residuals = ps_fit_residuals,
        fit_X = ps_fit_X,
        fit_sampling_weights = ps_fit_weights,
        k = NULL
      ),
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
      outcome = list(
        X = out_X,
        y = ipw_outcome_numeric(outcome),
        family = family,
        link = out_link,
        coefs = stats::coef(outcome_mod),
        X_counterfactual = NULL,
        weights = as.double(wts),
        sampling_weighted = is_sampling_weighted(wts)
      ),
      contrasts = NULL,
      coefficients = ipw_continuous_coefficient_rows(
        exposure_cols,
        colnames(out_X),
        out_link,
        call = call
      ),
      focal_level = NULL,
      reference_level = NULL
    ),
    extracted
  )
  ipw_censoring_spec(spec, extracted, censoring, outcome, wts)
}

# The rows a single-treatment continuous fit reports, which is one per exposure
# coefficient.
#
# An exposure entering through one column is the whole of the dose response, so
# its coefficient is the slope of that response everywhere and the row says so,
# naming nothing further: a contrast column repeating one value down a one-row
# table would read as a contrast that was named. An exposure entering through
# several columns has no such row. No one of those coefficients is the slope,
# since a curve has a different slope at every dose, so each row is named after
# the coefficient it reports and the scale word steps back to `coef`.
ipw_continuous_coefficient_rows <- function(
  exposure_cols,
  column_names,
  link,
  call = rlang::caller_env()
) {
  named <- length(exposure_cols) > 1L

  ipw_coefficient_rows(
    col = exposure_cols,
    effect = rep(
      ipw_effect_label(link, if (named) "coef" else "slope", call = call),
      length(exposure_cols)
    ),
    contrast = if (named) column_names[exposure_cols]
  )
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
# weight computation each psi builder performs at theta = init. These are the
# balancing weights alone; a spec with sampling weights is compared against
# them times its sampling weights.
ipw_weights_at_init <- function(spec, layout, call = rlang::caller_env()) {
  weight_fn <- ipw_weight_fn(spec$exposure_type, spec$estimand, spec$ps$types)
  init <- layout$init
  idx <- layout$idx
  th_ps <- init[idx$ps]
  th_stab <- init[idx$stab]
  score <- spec$stab$score

  # The censoring factor is the one factor beside the balancing weights a spec
  # can carry here; the consistency check applies the sampling weights itself.
  w <- switch(
    spec$exposure_type,
    binary = {
      inv_ps <- ipw_inv_link(spec$ps$link)
      e <- inv_ps(as.vector(spec$ps$X %*% th_ps))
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
      inputs <- ipw_continuous_inputs(spec, th_ps, th_stab)
      weight_fn(inputs$mu, spec$exposure, inputs$extras)
    }
  )
  ipw_censoring_factor(spec, init, w)
}

# `layout` defaults to the layout the spec implies, so a caller holding one
# already passes it rather than paying for a second identical partition of the
# same spec.
#
# `linearization_accepts` is handed on to the hint below: a function answering
# whether `se_method = "linearization"` accepts the call, or `NULL`.
ipw_check_weight_consistency <- function(
  spec,
  observed_wts,
  layout = ipw_theta_layout(spec, call = call),
  linearization_accepts = NULL,
  call = rlang::caller_env()
) {
  # The weights the system rebuilds are the balancing weights times the
  # sampling weights, which is what the weight functions return when handed
  # `.sampling_weights`. The weights the same function returns without them
  # say which of the two factors a mismatch is missing, and are rebuilt only
  # once there is a mismatch to explain.
  balancing <- ipw_weights_at_init(spec, layout, call = call)
  recomputed <- ipw_sampling_product(balancing, spec$sampling_weights)

  ipw_compare_weights(
    recomputed,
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
    # Read only once the comparison has failed: the weights without the
    # sampling weights take a second rebuild, which a fit whose weights agree
    # has no use for.
    sampling_hint = function() {
      ipw_sampling_weights_hint(
        ipw_weights_without_sampling(spec, layout, balancing, call = call),
        recomputed,
        observed_wts,
        spec$sampling_weights,
        sampled_outcome = isTRUE(spec$outcome$sampling_weighted),
        exposure_type = spec$exposure_type,
        linearization_accepts = linearization_accepts
      )
    },
    call = call
  )
}

# The weights a weight function returns from a model fit with case weights
# when it is not handed `.sampling_weights`, or `NULL` for a spec without
# sampling weights. These are the balancing weights the system rebuilds, except
# that the default stabilizer of a binary or categorical exposure is the
# unweighted share of each level rather than the sampling-weighted one the
# system estimates: without sampling weights the weight function has only the
# unweighted share to stabilize by; a dose differs further, as the branch for
# it below says. A numerator model carries its own case weights, which the
# system already holds to the propensity score model's, and a stabilization
# score is used as given, so neither moves here, and the balancing weights
# already rebuilt are the answer.
ipw_weights_without_sampling <- function(
  spec,
  layout,
  balancing,
  call = rlang::caller_env()
) {
  if (is.null(spec$sampling_weights)) {
    return(NULL)
  }

  # A dose's weights built without sampling weights read every spread, the
  # marginal moments, and the integrated numerator's average without them, so
  # the seeds are read again without them and the weights rebuilt there. Those
  # weights read every unit's densities, a unit of sampling weight zero's
  # included, and a density that cannot be read there leaves this reading with
  # nothing to say rather than replacing the mismatch it was asked to explain.
  if (identical(spec$exposure_type, "continuous")) {
    unsampled <- spec
    unsampled$sampling_weights <- NULL
    unsampled$ps$fit_sampling_weights <- NULL

    return(tryCatch(
      ipw_weights_at_init(
        unsampled,
        ipw_theta_layout(unsampled, call = call),
        call = call
      ),
      propensity_error = function(e) NULL
    ))
  }

  stab <- spec$stab
  default_stabilizer <- isTRUE(stab$stabilized) &&
    is.null(stab$score) &&
    is.null(stab$model) &&
    length(layout$idx$stab) > 0
  share <- if (default_stabilizer) {
    switch(
      spec$exposure_type,
      binary = ipw_default_stab_seed(spec$exposure),
      categorical = ipw_categorical_stab_seed(spec$exposure)[-1],
      NULL
    )
  }
  if (is.null(share)) {
    return(balancing)
  }

  layout$init[layout$idx$stab] <- share
  ipw_weights_at_init(spec, layout, call = call)
}

# What a mismatch between the rebuilt weights and the outcome model's says
# about sampling weights, where it says anything. Three readings are specific
# enough to name:
#
# * the outcome weights are the balancing weights alone, though `wt_mod` was
#   fit with case weights: the weight function was not handed them, and it
#   never reads them off a model on its own. With the default stabilizer the
#   weights it builds then stabilize by the unweighted share of each level,
#   which is what `unsampled` holds. Such weights can also be meant for the
#   unweighted sample, which the linearization reads for a binary exposure
#   where it accepts the call, as `linearization_accepts()` answers;
# * the outcome weights are a constant multiple of the rebuilt ones: the weight
#   function was handed sampling weights proportional to the case weights,
#   which it accepts, while `ipw()` reads the case weights themselves;
# * `wt_mod` was fit without case weights, but the outcome weights record that
#   they carry sampling weights: the propensity score model has to be fit with
#   them too. Only the routes that read sampling weights off the model offer
#   this remedy, each with the fit it reads.
#
# Anything else is left to the causes the mismatch already lists. A fit with no
# sampling weights anywhere reads none of this.
ipw_sampling_weights_hint <- function(
  unsampled,
  recomputed,
  observed,
  sampling_weights,
  sampled_outcome,
  exposure_type,
  # A function answering whether `se_method = "linearization"` accepts the
  # call, or `NULL` on a route that has no such call to offer. It is asked only
  # once the outcome weights read as the unweighted sample.
  linearization_accepts = NULL
) {
  observed <- as.double(observed)
  agrees <- function(rebuilt) {
    rebuilt <- as.double(rebuilt)
    length(rebuilt) == length(observed) &&
      isTRUE(all.equal(rebuilt, observed, tolerance = 1e-6))
  }

  if (!is.null(sampling_weights)) {
    if (agrees(unsampled)) {
      # Weights without the case weights describe the unweighted sample, which
      # is an analysis of its own rather than a mistake, and for a binary
      # exposure the linearization reads it. The linearization refuses a good
      # many calls, each with a pointer back to M-estimation, so it is named
      # only where it would accept this one.
      linearization_reads <- identical(exposure_type, "binary") &&
        is.function(linearization_accepts) &&
        isTRUE(linearization_accepts())
      unweighted_sample <- if (linearization_reads) {
        " To describe the unweighted sample instead, keep these weights and \\
        use {.code se_method = \"linearization\"}, which carries the case \\
        weights into its correction for the estimated propensity scores."
      }
      return(paste0(
        "{.arg wt_mod} was fit with case weights, which {.fun ipw} reads as \\
        sampling weights, but the weights supplied to {.arg outcome_mod} are \\
        the balancing weights without them. Pass the same sampling weights \\
        to the weight function through {.arg .sampling_weights}, which \\
        multiplies them in.",
        unweighted_sample
      ))
    }

    ratio <- as.double(recomputed) / observed
    ratio <- ratio[is.finite(ratio) & ratio > 0]
    if (
      length(ratio) &&
        length(recomputed) == length(observed) &&
        isTRUE(all.equal(ratio, rep(ratio[[1]], length(ratio)))) &&
        !isTRUE(all.equal(ratio[[1]], 1))
    ) {
      return(
        "The weights supplied to {.arg outcome_mod} are a constant multiple \\
        of the ones rebuilt here. Sampling weights proportional to the case \\
        weights of {.arg wt_mod} are one cause: {.fun ipw} reads the case \\
        weights themselves as the sampling weights, so pass the same vector \\
        to the model and to {.arg .sampling_weights}."
      )
    }

    return(NULL)
  }

  if (
    sampled_outcome &&
      exposure_type %in% c("binary", "categorical", "continuous")
  ) {
    # The hint is interpolated where the message is assembled, so the example
    # fit is written into it here rather than named as a variable.
    example <- switch(
      exposure_type,
      binary = "glm(..., weights = s)",
      categorical = "nnet::multinom(..., weights = s)",
      continuous = "lm(..., weights = s)"
    )

    return(paste0(
      "The weights supplied to {.arg outcome_mod} carry sampling weights, but \\
      {.arg wt_mod} was fit without case weights, and {.fun ipw} reads the \\
      sampling weights off the propensity score model. Fit the propensity \\
      score model with the sampling weights as case weights, as in {.code ",
      example,
      "}, and build the weights from that fit."
    ))
  }

  NULL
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
  # A string, or a function returning one or `NULL`, called only when the
  # weights disagree.
  sampling_hint = NULL,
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
    # A reading specific to sampling weights names the factor the two vectors
    # differ by, which is the most specific diagnosis the comparison has, so it
    # comes before the general causes.
    if (is.function(sampling_hint)) {
      sampling_hint <- sampling_hint()
    }
    if (!is.null(sampling_hint)) {
      msg <- c(msg, i = sampling_hint)
    }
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

# `linearization_accepts` is a function answering whether the same call with
# `se_method = "linearization"` would run, which a refusal of the outcome
# weights reads before pointing to it; see `ipw_linearization_accepts()`. Routes
# with no such call leave it `NULL`.
ipw_mestimation <- function(
  spec,
  conf_level = 0.95,
  linearization_accepts = NULL,
  call = rlang::caller_env()
) {
  # The outcome model's turn at the rank guard the propensity model gets during
  # design extraction. It runs here rather than in the spec constructors so it
  # follows the checks those constructors make on the counterfactual designs
  # themselves: a term that is constant across the exposure levels leaves the
  # designs identical *and* leaves the fit without a coefficient for it, and
  # naming the identical designs is the more specific diagnosis of the two.
  check_ipw_model_rank(spec$outcome$coefs, "outcome_mod", call = call)

  layout <- ipw_theta_layout(spec, call = call)
  build_psi <- function() {
    ipw_censoring_psi(build_ipw_psi(spec, layout, call = call), spec)
  }

  if (!is.null(spec$outcome$weights)) {
    ipw_check_weight_consistency(
      spec,
      spec$outcome$weights,
      layout = layout,
      linearization_accepts = linearization_accepts,
      call = call
    )
  }

  # The row check reports an outcome model fit to fewer rows than the
  # propensity score model, and can point to the linearization, which reads the
  # propensity score model over its own rows. Outcome weights that passed the
  # comparison above while the propensity score model carries case weights are
  # the balancing weights times those case weights, which makes them sampling
  # weights, and the linearization refuses those. Whether the outcome weights
  # carry them is known only now, so the pointer prepared with the row check is
  # withdrawn here.
  rows_check <- attr(spec, "rows_check")
  if (!is.null(rows_check) && !is.null(spec$sampling_weights)) {
    rows_check$linearization <- FALSE
  }
  ipw_run_rows_check(rows_check, call = call)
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

  solved <- ipw_solve_scaled(build_psi, layout$init)

  # Before the estimates are read, because reading them is where a fit with no
  # variance dies: the standard errors come from the variance the solve did not
  # build.
  if (solved$no_variance) {
    abort_ipw_no_variance(spec, call = call)
  }
  if (isTRUE(solved$imprecise)) {
    abort_ipw_imprecise(call = call)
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
    ps_vcov = ipw_component_vcov(vc, layout, "ps"),
    outcome_vcov = ipw_component_vcov(vc, layout, "out"),
    censoring_vcov = ipw_censoring_vcov(vc, layout)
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
ipw_solve_scaled <- function(build_psi, init) {
  solve_directly <- function() {
    ipw_solve(deli::MEstimator(stacked_equations = build_psi(), init = init))
  }

  # The attempt in balanced coordinates evaluates the equations at points the
  # direct solve never visits, and the reports they raise there are about those
  # points. They are held until the attempt is kept, and dropped with it
  # otherwise. The equations report each undefined contrast once, so the direct
  # solve gets equations of its own, and reports what it always reported.
  held <- new.env(parent = emptyenv())
  held$warnings <- list()
  attempt <- withCallingHandlers(
    ipw_solve_balanced(build_psi(), init),
    warning = function(cnd) {
      held$warnings[[length(held$warnings) + 1L]] <- cnd
      rlang::cnd_muffle(cnd)
    }
  )
  if (is.null(attempt)) {
    return(solve_directly())
  }
  for (cnd in held$warnings) {
    warning(cnd)
  }
  attempt
}

# The solve in balanced coordinates, or `NULL` where it cannot stand in for the
# direct one: a balanced matrix that cannot be inverted, or a solve that left
# the equations unsolved, wandered to values that are not finite, or built no
# variance. Those are systems whose equations leave a direction undetermined,
# which the direct solve diagnoses and reports in the terms the user reads.
ipw_solve_balanced <- function(psi, init) {
  p <- length(init)
  jacobian <- ipw_summed_jacobian(psi, init)
  base <- unname(init)
  coordinates <- ipw_solve_coordinates(jacobian)
  if (!coordinates$inverted) {
    return(NULL)
  }
  coordinates <- ipw_solve_steps(coordinates, base)
  R <- coordinates$R
  Tm <- coordinates$T

  psi_phi <- function(phi) {
    R %*% psi(base + drop(Tm %*% phi))
  }
  phi_init <- stats::setNames(rep(0, p), names(init))

  m <- deli::MEstimator(stacked_equations = psi_phi, init = phi_init)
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
  resolved <- ipw_solve_variance(
    psi_phi,
    fit,
    Tm,
    theta = base + drop(Tm %*% fit@theta)
  )
  if (is.null(resolved)) {
    solved$imprecise <- TRUE
    return(solved)
  }
  theta <- base + drop(Tm %*% fit@theta)
  names(theta) <- names(init)
  dims <- list(names(init), names(init))
  R_inv <- diag(1 / diag(R), nrow = p)
  T_inv <- coordinates$T_inv
  transform_variance <- function(v) {
    if (is.null(v)) {
      return(v)
    }
    out <- Tm %*% v %*% t(Tm)
    dimnames(out) <- dims
    out
  }
  bread <- R_inv %*% resolved$bread %*% T_inv
  meat <- R_inv %*% fit@meat %*% t(R_inv)
  dimnames(bread) <- dims
  dimnames(meat) <- dims
  asymptotic_variance <- transform_variance(resolved$asymptotic_variance)

  # The fit is handed on in the coordinates the equations were written in, so
  # that everything downstream reads it as it would a direct solve.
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

# The derivatives of the summed estimating equations at `theta`, by central
# differences, with the step deli takes by default: never smaller than ten
# thousand units in the last place of the parameter it moves.
ipw_summed_jacobian <- function(
  psi,
  theta,
  step = pmax(1e-9, 1e4 * .Machine$double.eps * abs(theta))
) {
  theta <- unname(theta)
  p <- length(theta)
  columns <- lapply(seq_len(p), function(j) {
    upper <- theta
    upper[[j]] <- upper[[j]] + step[[j]]
    lower <- theta
    lower[[j]] <- lower[[j]] - step[[j]]
    (rowSums(psi(upper)) - rowSums(psi(lower))) / (2 * step[[j]])
  })
  matrix(unlist(columns), nrow = p, ncol = p)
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
ipw_solve_variance <- function(psi_phi, fit, Tm, theta, tolerance = 5e-3) {
  phi <- unname(fit@theta)
  own_step <- pmax(1e-9, 1e4 * .Machine$double.eps * abs(phi))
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
    v <- diag(Tm %*% v %*% t(Tm))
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
    if (stretch == 1) {
      v <- fit@asymptotic_variance
      return(list(bread = fit@bread, asymptotic_variance = v, se = se(v)))
    }
    bread <- -ipw_summed_jacobian(psi_phi, phi, stretch * own_step) /
      fit@n_obs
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
    R = diag(row_scale, nrow = p),
    T = col_scale * inverse,
    T_inv = balanced %*% diag(1 / col_scale, nrow = p),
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
  p <- length(stretch)
  coordinates$T <- coordinates$T %*% diag(stretch, nrow = p)
  coordinates$T_inv <- diag(1 / stretch, nrow = p) %*% coordinates$T_inv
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
ipw_solve <- function(m) {
  seen <- new.env(parent = emptyenv())
  seen$unsolved <- FALSE
  seen$no_variance <- FALSE

  fit <- withCallingHandlers(
    deli::estimate(m),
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
  read <- ipw_uncensored_units(spec)

  switch(
    spec$exposure_type,
    binary = list(
      "the unexposed group" = y[spec$exposure == 0 & read],
      "the exposed group" = y[spec$exposure == 1 & read]
    ),
    categorical = stats::setNames(
      lapply(
        seq_len(ncol(spec$exposure)),
        function(i) y[spec$exposure[, i] == 1 & read]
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
abort_ipw_imprecise <- function(call = rlang::caller_env()) {
  abort(
    c(
      "Can't compute standard errors for this fit in double precision.",
      x = "The derivatives of the estimating equations change in their \\
      leading digits with the step they are taken over, so the variance built \\
      from them is not determined.",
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
# `slope` where it is a per-unit change in a dose, and `coef` where the row is
# named after its own coefficient and claims nothing further. The three are kept
# apart because `diff` and `slope` each carry an evaluated-at claim, and reusing
# one of them for a basis coefficient would make the same word mean two things.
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
    conf_level = conf_level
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

# The estimates table itself: the reported rows, the normal-approximation
# interval around each of them, and the columns that name them, in the layout
# every `ipw()` route returns. What differs between routes is where the estimate
# and the standard error come from, so that is all a route supplies. The
# interval is the normal approximation on every one of them, which is what
# `tidy()` and `pool_ipw()` read.
ipw_estimates_frame <- function(
  effect,
  contrast,
  group,
  estimate,
  std.err,
  conf_level
) {
  z <- estimate / std.err
  z_val <- stats::qnorm(1 - (1 - conf_level) / 2)

  out <- data.frame(
    effect = effect,
    estimate = estimate,
    std.err = std.err,
    z = z,
    ci.lower = estimate - z_val * std.err,
    ci.upper = estimate + z_val * std.err,
    conf.level = conf_level,
    p.value = 2 * stats::pnorm(abs(z), lower.tail = FALSE)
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
