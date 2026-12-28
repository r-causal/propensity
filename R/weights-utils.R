abort_no_method <- function(.propensity, call = rlang::caller_env()) {
  abort(
    paste0(
      "No method for objects of class ",
      paste(class(.propensity), collapse = ", ")
    ),
    call = call,
    error_class = "propensity_method_error"
  )
}

# The propensity score modifiers hold their vector route in a default method, so
# an object with no method of its own arrives there. The shapes that route reads
# are a vector of scores and, where the modifier accepts one, a data frame of
# them; anything else, a fitted model of a class the package has no method for
# among it, carries no scores to read and is reported as such rather than as a
# value out of range or a type the modifier cannot use.
#
# A vector that is atomic and holds something other than numbers is refused here
# as well. The range check compares the scores against the two bounds, and a
# character vector is coerced on the way there, so the values the caller wrote
# are reported as missing scores rather than as an argument of a type the
# modifiers have no score to read from.
check_ps_method <- function(.propensity, call = rlang::caller_env()) {
  if (!is.atomic(.propensity) && !is.data.frame(.propensity)) {
    abort_no_method(.propensity, call = call)
  }

  numeric_scores <- is.data.frame(.propensity) ||
    is.numeric(.propensity) ||
    is.logical(.propensity)

  if (!numeric_scores) {
    abort(
      c(
        "{.arg .propensity} must be a numeric vector.",
        x = "It is {.cls {class(.propensity)[[1]]}}, which holds no score to
             read.",
        i = "Pass the propensity scores as numbers between 0 and 1."
      ),
      error_class = "propensity_type_error",
      call = call
    )
  }

  invisible(NULL)
}

# lifecycle decides whether a deprecation belongs to the caller or to the
# package that raised it from `user_env`, and says so: one it judges indirect
# carries a bullet naming this package and asking the reader to report an issue
# against it. A helper that signals a deprecation on another function's behalf
# therefore has to name the frame that function was called from, which is one
# further out than its own caller. That is the frame the default names, which is
# also the default lifecycle's own signalling functions carry. A route that
# reaches this helper from deeper than the function whose argument was
# deprecated names the frame it was entered on, the way it already names `call`.
handle_focal_deprecation <- function(
  .focal_level,
  .reference_level,
  .treated,
  .untreated,
  fn_name,
  user_env = rlang::caller_env(2)
) {
  # Handle deprecation warnings and parameter mapping
  if (!is.null(.treated)) {
    lifecycle::deprecate_warn(
      "0.1.0",
      paste0(fn_name, "(.treated)"),
      paste0(fn_name, "(.focal_level)"),
      user_env = user_env
    )
    if (is.null(.focal_level)) {
      .focal_level <- .treated
    }
  }

  if (!is.null(.untreated)) {
    lifecycle::deprecate_warn(
      "0.1.0",
      paste0(fn_name, "(.untreated)"),
      paste0(fn_name, "(.reference_level)"),
      user_env = user_env
    )
    if (is.null(.reference_level)) {
      .reference_level <- .untreated
    }
  }

  list(.focal_level = .focal_level, .reference_level = .reference_level)
}

# The categorical path reads one column of propensity scores per exposure level
# and never resolves a focal level, so an argument naming one describes a coding
# it does not use. Dropping such an argument silently leaves the caller believing
# the modification honored it.
check_no_focal_levels <- function(
  .focal_level,
  .reference_level,
  .treated,
  .untreated,
  call = rlang::caller_env()
) {
  supplied <- c(
    ".focal_level" = !is.null(.focal_level),
    ".reference_level" = !is.null(.reference_level),
    ".treated" = !is.null(.treated),
    ".untreated" = !is.null(.untreated)
  )

  if (!any(supplied)) {
    return(invisible(NULL))
  }

  named <- names(supplied)[supplied]
  abort(
    c(
      "{.arg {named}} {?is/are} not supported for categorical exposures.",
      x = "A categorical exposure is described by one column of scores per
           level, so no level is treated as focal and none as reference.",
      i = "Drop {.arg {named}}, or supply a binary exposure and a single column
           of scores."
    ),
    error_class = "propensity_unsupported_arg_error",
    call = call
  )
}

# The propensity score argument was named `ps` in ps_trim(), ps_trunc(),
# ps_calibrate(), and ps_tilt() before it was standardized as `.propensity`, the
# name the weight functions already read it under. The two spellings are
# resolved here: a call that supplies both is refused, the old one signals its
# deprecation, and the scores come back either way.
handle_propensity_deprecation <- function(
  .propensity,
  ps,
  fn_name,
  call = rlang::caller_env(),
  user_env = rlang::caller_env(2)
) {
  if (!lifecycle::is_present(ps)) {
    # Neither name was supplied, so there are no scores to modify. Dispatch
    # would report the formal it could not evaluate, which names an argument the
    # caller may have written under the other spelling.
    if (rlang::is_missing(.propensity)) {
      abort(
        c(
          "{.arg .propensity} must be supplied.",
          i = "It holds the propensity scores {.fun {fn_name}} modifies."
        ),
        error_class = "propensity_missing_arg_error",
        call = call
      )
    }

    return(.propensity)
  }

  if (!rlang::is_missing(.propensity)) {
    abort(
      c(
        "The propensity scores must be supplied once.",
        x = "They arrived under both {.arg .propensity} and {.arg ps}.",
        i = "{.arg ps} is deprecated; supply the scores as {.arg .propensity}.",
        i = "An argument given by position binds to {.arg .propensity}, so a \\
        call that names {.arg ps} must name the arguments after it as well."
      ),
      error_class = "propensity_duplicate_arg_error",
      call = call
    )
  }

  lifecycle::deprecate_warn(
    "0.2.0",
    paste0(fn_name, "(ps)"),
    paste0(fn_name, "(.propensity)"),
    user_env = user_env
  )

  ps
}

# `UseMethod()` matches the arguments of the original call against the formals
# of the method, so scores the generic read out of the deprecated `ps` do not
# reach the method under `.propensity`. Each method reads the old name for
# itself, and silently: the generic has already signaled the deprecation for
# this call and refused one that names the scores twice.
read_method_propensity <- function(.propensity, ps) {
  if (lifecycle::is_present(ps)) {
    return(ps)
  }

  .propensity
}

# A named level is one level. Both the binary coding and the categorical column
# lookup compare the exposure against the level elementwise, so a level holding
# more than one value recycles across the observations and sorts them into
# groups nobody named: on the binary route two levels alternate down the
# exposure, and on the categorical route the comparison is answered for the
# first value alone. Checked before either route reads the levels, so both give
# the same refusal.
check_focal_levels <- function(
  .focal_level,
  .reference_level,
  call = rlang::caller_env()
) {
  check_focal_level_scalar(.focal_level, ".focal_level", call = call)
  check_focal_level_scalar(.reference_level, ".reference_level", call = call)

  invisible(TRUE)
}

check_focal_level_scalar <- function(level, arg, call = rlang::caller_env()) {
  if (is.null(level) || length(level) == 1) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg {arg}} must name a single level of {.arg .exposure}.",
      x = "It holds {length(level)} value{?s}.",
      i = "Supply one level; the units on the other side of the split are
           whatever {.arg .exposure} takes besides it."
    ),
    call = call,
    error_class = "propensity_focal_level_error"
  )
}

transform_exposure_binary <- function(
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL,
  call = rlang::caller_env()
) {
  # A matrix or data frame survives every branch below unchanged, because
  # comparison and coercion are elementwise, and only fails much later where the
  # weights are given their class. Refuse it here, where the shape is still
  # attached to the argument that carries it.
  if (!is.null(dim(.exposure))) {
    abort(
      c(
        "{.arg .exposure} must be a vector.",
        x = "It is {.cls {class(.exposure)[[1]]}} with \\
        {length(dim(.exposure))} dimension{?s}.",
        i = "Supply one value per observation."
      ),
      call = call,
      error_class = "propensity_binary_transform_error"
    )
  }

  if (!is.null(.focal_level)) {
    check_named_binary_level(
      .exposure,
      .focal_level,
      arg = ".focal_level",
      call = call
    )
    return(ifelse(.exposure == .focal_level, 1, 0))
  }

  if (!is.null(.reference_level)) {
    check_named_binary_level(
      .exposure,
      .reference_level,
      arg = ".reference_level",
      call = call
    )
    return(ifelse(.exposure != .reference_level, 1, 0))
  }

  # With no level named, an exposure that already carries the 0/1 coding, or a
  # logical one, is taken at face value and needs no announcement.
  if (is_binary(.exposure)) {
    return(.exposure)
  }

  if (is.logical(.exposure)) {
    return(as.numeric(.exposure))
  }

  if (causalgenerics::has_two_levels(.exposure)) {
    levels <- binary_exposure_levels(.exposure)
    alert_info("Setting focal level to {.val {levels[[2]]}}")
    return(ifelse(.exposure == levels[[2]], 1, 0))
  } else {
    abort(
      c(
        "Don't know how to transform `.exposure` to 0/1 binary variable.",
        i = "Specify `.focal_level` and `.reference_level`."
      ),
      call = call,
      error_class = "propensity_binary_transform_error"
    )
  }
}

# A level named as focal or as reference has to be one the exposure takes.
# Naming one it never takes sorts every unit into a single group without a word:
# a focal level nobody holds leaves every unit reference, and a reference level
# nobody holds leaves every unit focal. The categorical path already refuses
# this, and the binary path owes the same refusal whatever the exposure's
# storage. Membership is tested with the comparison the coding itself makes, so
# a level is accepted exactly when it would select the units the caller means.
check_named_binary_level <- function(
  .exposure,
  level,
  arg,
  call = rlang::caller_env()
) {
  if (any(.exposure == level, na.rm = TRUE)) {
    return(invisible(TRUE))
  }

  # An exposure that is missing everywhere takes no levels, so the hint that
  # lists the levels present has nothing to list. Report the emptiness itself,
  # which is the thing the caller has to correct.
  levels_present <- binary_exposure_levels(.exposure)
  if (length(levels_present) == 0) {
    abort(
      c(
        "{.arg {arg}} must be a level that {.arg .exposure} takes.",
        x = "{.arg .exposure} has no observed values, so it takes no levels.",
        i = "Every observation is missing. Supply an exposure with observed
             values."
      ),
      call = call,
      error_class = "propensity_focal_level_error"
    )
  }

  abort(
    c(
      "{.arg {arg}} must be a level that {.arg .exposure} takes.",
      x = "No observation takes the value {.val {level}}.",
      i = "Levels present: {.val {levels_present}}."
    ),
    call = call,
    error_class = "propensity_focal_level_error"
  )
}

# The exposure level `transform_exposure_binary()` actually codes as 1. A named
# level always wins; only when neither is named does the coding fall back to the
# exposure's own ordering, which is 1 for a 0/1 exposure and `TRUE` for a
# logical one. Mirrors that function's branching in the same order.
effective_binary_focal_level <- function(
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL
) {
  if (!is.null(.focal_level)) {
    return(.focal_level)
  }

  if (!is.null(.reference_level)) {
    # Every level other than the reference is coded as focal, so a single focal
    # level is named only when the exposure takes exactly one other value.
    # Missing values are dropped first: `!=` returns NA rather than FALSE for
    # them, so an NA would survive the subscript and count as a second remaining
    # value, leaving a two-level exposure with no focal level recorded.
    observed <- .exposure[!is.na(.exposure)]
    remaining <- unique(observed[observed != .reference_level])
    if (length(remaining) != 1) {
      return(NULL)
    }
    return(as_focal_label(remaining))
  }

  if (is_binary(.exposure)) {
    return(1)
  }

  if (is.logical(.exposure)) {
    return(TRUE)
  }

  if (!causalgenerics::has_two_levels(.exposure)) {
    return(NULL)
  }

  binary_exposure_levels(.exposure)[[2]]
}

# Subsetting a factor yields a factor; record its label, which is what the
# categorical path stores and what comparisons against exposure values expect.
as_focal_label <- function(x) {
  if (is.factor(x)) as.character(x) else x
}

# Whether the named levels leave the focal level where the default coding puts
# it. Both sides come from `effective_binary_focal_level()`, so this agrees with
# `transform_exposure_binary()` by construction. A level that cannot be resolved
# counts as the default, leaving the exposure to be handled downstream as it is
# today. That covers a reference level with more than one level left beside it,
# and an exposure that does not take exactly two values. Missing values are not
# values, so an exposure that carries them is answered on the levels it takes.
resolved_focal_is_default <- function(
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL
) {
  resolved <- effective_binary_focal_level(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level
  )
  default <- effective_binary_focal_level(.exposure)

  if (is.null(resolved) || is.null(default)) {
    return(TRUE)
  }

  # `==` rather than `identical()`, matching how `transform_exposure_binary()`
  # compares the exposure against a named level: 1 and 1L are the same level.
  isTRUE(resolved == default)
}

# Binary att and atu weights are mirror images of one another: att weights built
# on one exposure level are numerically identical to atu weights built on the
# other, so nothing in the values records which level they target. Store the
# level under the attribute name the categorical path uses, but only when the
# caller named one; with no level named there is no intent to check against.
record_binary_focal_level <- function(
  psw_obj,
  .exposure,
  exposure_type,
  .focal_level = NULL,
  .reference_level = NULL
) {
  level_supplied <- !is.null(.focal_level) || !is.null(.reference_level)
  if (!identical(exposure_type, "binary") || !level_supplied) {
    return(psw_obj)
  }

  attr(psw_obj, "focal_category") <- effective_binary_focal_level(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level
  )

  psw_obj
}

is_binary <- function(.exposure) {
  is.numeric(.exposure) &&
    identical(sort(unique(as.double(.exposure))), c(0, 1))
}

check_refit <- function(.propensity, call = rlang::caller_env()) {
  if (!is_refit(.propensity)) {
    warn(
      c(
        "It appears you trimmed your propensity score but did not refit the model.",
        i = "Use {.code ps_refit()} for more accurate re-estimation."
      ),
      warning_class = "propensity_no_refit_warning",
      call = call
    )
  }
}

# `call` is plumbing. Each route into a weight function, and into the
# categorical trimming and truncation methods, binds the frame it was dispatched
# into and hands it down, so that a condition raised several frames below the
# surface still names the function the user called. The generics pass their dots
# to their methods, so the argument is reachable from user code, and a value the
# condition system cannot read as a call would turn the next guard that fires
# into a report of rlang's internals. Checked where the value arrives, before
# anything is done with it.
check_call_arg <- function(call, error_call = rlang::caller_env()) {
  if (is.null(call) || rlang::is_environment(call) || rlang::is_call(call)) {
    return(invisible(call))
  }

  abort(
    c(
      "{.arg call} must be a call or an environment.",
      x = "It has class {.cls {class(call)}}.",
      i = "{.arg call} names the frame a condition is attributed to. Leave it
           unset unless you are wrapping a function from this package."
    ),
    error_class = "propensity_call_arg_error",
    call = error_call
  )
}

# The refusal names `.propensity`, which is what every function that reads
# propensity scores calls the argument they arrive in.
check_ps_range <- function(ps, call = rlang::caller_env()) {
  if (is.matrix(ps) || is.data.frame(ps)) {
    # For matrices/data frames, check all values
    ps_vals <- as.numeric(as.matrix(ps))
    # Check only non-NA values
    non_na_vals <- ps_vals[!is.na(ps_vals)]
    if (
      length(non_na_vals) > 0 &&
        any(non_na_vals <= 0 | non_na_vals >= 1 | !is.finite(non_na_vals))
    ) {
      abort(
        c(
          "All propensity scores must be between 0 and 1.",
          i = "The range of values in {.arg .propensity} is \\
        {format(range(ps_vals, na.rm = TRUE), nsmall = 1, digits = 1)}"
        ),
        call = call,
        error_class = "propensity_range_error"
      )
    }
  } else {
    ps <- as.numeric(ps)
    # Check only non-NA values
    non_na_vals <- ps[!is.na(ps)]
    if (
      length(non_na_vals) > 0 &&
        any(non_na_vals <= 0 | non_na_vals >= 1 | !is.finite(non_na_vals))
    ) {
      abort(
        c(
          "The propensity score must be between 0 and 1.",
          i = "The range of {.arg .propensity} is \\
        {format(range(ps, na.rm = TRUE), nsmall = 1, digits = 1)}"
        ),
        call = call,
        error_class = "propensity_range_error"
      )
    }
  }

  invisible(TRUE)
}

# The default for `stabilize` is read from the exposure type rather than fixed
# once. A continuous exposure is weighted by a density ratio whose denominator
# carries the exposure's own units, so only the stabilized form of those weights
# is recommended, and it is what an unnamed `stabilize` asks for. A binary or
# categorical exposure is weighted by a probability ratio that needs no such
# numerator, so it stays unstabilized, as it always has been. An explicit `TRUE`
# or `FALSE` is passed through untouched, and a fitted numerator model is a
# request to stabilize on what that model estimates, the conditional density of
# a dose or the conditional probability of a binary exposure, so it resolves to
# `TRUE` and the model itself travels beside it.
#
# Anything else is refused rather than read as one of the two answers. Every
# consumer of the resolved value asks `isTRUE()` of it, so a value naming no
# answer at all would otherwise be carried as `FALSE` and the weights would come
# back unstabilized without a word.
resolve_stabilize <- function(
  stabilize,
  exposure_type,
  call = rlang::caller_env()
) {
  if (is.null(stabilize)) {
    return(identical(exposure_type, "continuous"))
  }

  if (is_numerator_model(stabilize)) {
    return(TRUE)
  }

  if (rlang::is_bool(stabilize)) {
    return(stabilize)
  }

  abort(
    c(
      "{.arg stabilize} must be {.code TRUE}, {.code FALSE}, {.code NULL}, or
       a fitted model of the exposure.",
      x = "It is {.obj_type_friendly {stabilize}}.",
      i = "A fitted model stabilizes the weights on the numerator it estimates:
           a conditional density for a dose, the conditional probability of
           the level each unit took for a binary exposure, and that same
           probability read across every level for a categorical one. To
           stabilize on a numerator you computed yourself, set
           {.code stabilize = TRUE} and pass it as
           {.arg stabilization_score}."
    ),
    error_class = "propensity_stabilize_error",
    call = call
  )
}

# The models a numerator can be fit with: everything [lm()] covers and
# everything built on it, a [glm()] of any family included, and
# [nnet::multinom()], which is the one fit reporting a probability for every
# level of an exposure and so the one a categorical numerator is read from. What
# the weights ask of such a model is its fitted values, and the residuals around
# them where a density is spread by those, so a subclass is read as an `lm`
# here, the way `.propensity` is; a `multinom` inherits from neither `lm` nor
# `glm` and is named on its own. Which class answers for which exposure is
# `check_numerator_model()`'s question rather than this one's: a model that is
# not the right one for the exposure is refused there, by the same check the
# propensity score model of that exposure meets.
is_numerator_model <- function(x) {
  inherits(x, "lm") || inherits(x, "multinom")
}

# The fitted model a `stabilize` argument names, or NULL for one that names an
# answer instead. Read once in the weight function and carried alongside the
# resolved logical, so that every route reads the same argument the same way.
as_numerator_model <- function(stabilize) {
  if (is_numerator_model(stabilize)) stabilize else NULL
}

# The conditional spread of a continuous exposure, checked where the exposure
# type it belongs to is known. `.sigma` is read straight into a normal density,
# so a value that is not a number reaches the density as though it were one, and
# a length that neither matches nor divides the exposure recycles into weights
# nobody asked for. `.sigma` also sits in the third position, which is where an
# exposure type supplied without a name arrives; a binary or categorical
# exposure has no conditional spread to set, so a score that reaches one is
# reported rather than absorbed.
check_sigma <- function(
  .sigma,
  exposure_type,
  n,
  call = rlang::caller_env()
) {
  if (is.null(.sigma)) {
    return(invisible(NULL))
  }

  if (!is.numeric(.sigma)) {
    abort(
      c(
        "{.arg .sigma} must be numeric or {.code NULL}.",
        x = "It has class {.cls {class(.sigma)}}.",
        i = "{.arg .sigma} is the third argument, so a value meant for
             {.arg exposure_type} arrives here when it is supplied by position.
             Name the argument you mean."
      ),
      error_class = "propensity_sigma_error",
      call = call
    )
  }

  # A standard deviation scales the density one observation at a time, so a
  # shape the exposure does not have is refused rather than flattened.
  if (!is.null(dim(.sigma))) {
    shape <- paste(dim(.sigma), collapse = " x ")
    abort(
      c(
        "{.arg .sigma} must not have dimensions.",
        x = "It is {shape}.",
        i = "Supply a single standard deviation, or one for each observation."
      ),
      error_class = "propensity_sigma_error",
      call = call
    )
  }

  if (length(.sigma) != 1 && length(.sigma) != n) {
    abort(
      c(
        "{.arg .sigma} must hold one value or one value per observation.",
        x = "It holds {length(.sigma)} value{?s}.",
        x = "{.arg .exposure} has {n} observation{?s}.",
        i = "Supply a single standard deviation to spread every conditional
             density alike, or one for each observation."
      ),
      error_class = "propensity_sigma_error",
      call = call
    )
  }

  if (!identical(exposure_type, "continuous")) {
    abort(
      c(
        "{.arg .sigma} applies only to continuous exposures.",
        x = "{.arg .exposure} is being treated as {exposure_type}.",
        i = "{.arg .sigma} spreads the conditional density of a continuous
             exposure. Leave it unset for a {exposure_type} exposure."
      ),
      error_class = "propensity_sigma_error",
      call = call
    )
  }

  # The density reads the spread as it arrives, so a value that cannot scale one
  # is reported rather than evaluated: a negative spread comes back as `NaN`
  # under a base R warning about them, a zero comes back infinite, and an
  # unbounded one comes back as no density at all. A spread that is missing for
  # one observation leaves that observation's weight missing, the way a missing
  # score does; one missing for every observation describes no density anywhere.
  absent <- is.na(.sigma) & !is.nan(.sigma)
  if (all(absent)) {
    abort(
      c(
        "{.arg .sigma} must hold at least one standard deviation.",
        x = "Every value is missing.",
        i = "{.arg .sigma} spreads the conditional density of the exposure,
             which needs a width to be evaluated at."
      ),
      error_class = "propensity_sigma_error",
      call = call
    )
  }

  supplied <- .sigma[!absent]
  unusable <- supplied[!is.finite(supplied) | supplied <= 0]
  if (length(unusable) > 0) {
    abort(
      c(
        "{.arg .sigma} must hold positive, finite standard deviations.",
        x = "It holds {.val {unique(unusable)}}.",
        i = "{.arg .sigma} spreads the conditional density of the exposure, and
             a width at or below zero, or without a bound, spreads nothing."
      ),
      error_class = "propensity_sigma_error",
      call = call
    )
  }

  invisible(.sigma)
}

# A matrix of one column per exposure level holds what the equivalent data frame
# holds, so a binary exposure reads it the same way: the column carrying the
# probability of the resolved focal level. A matrix left as it is survives every
# check elementwise, because comparison and coercion are elementwise, and only
# fails where the weights are given their class, several frames below the
# argument that carries the shape.
resolve_binary_propensity <- function(
  .propensity,
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL,
  call = rlang::caller_env()
) {
  if (!is.matrix(.propensity)) {
    return(.propensity)
  }

  extract_propensity_from_df(
    as.data.frame(.propensity),
    .propensity_col_quo = rlang::quo(NULL),
    .exposure = .exposure,
    exposure_type = "binary",
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    call = call
  )
}

# `lower` and `upper` are read into comparisons that decide which units to keep
# or pin, and a missing bound answers neither `TRUE` nor `FALSE`, so the first
# comparison it reaches raises a bare error about a missing value and names
# nothing the caller wrote.
check_bounds_not_missing <- function(
  lower,
  upper,
  call = rlang::caller_env()
) {
  missing_bounds <- c("lower", "upper")[c(anyNA(lower), anyNA(upper))]

  if (length(missing_bounds) == 0) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg {missing_bounds}} must not be missing.",
      i = "Each bound is read into the comparison that decides what happens to a
           propensity score, and a missing bound decides nothing.",
      i = "Supply a value, or leave the argument unset to take the default for
           this method."
    ),
    call = call,
    error_class = "propensity_missing_value_error"
  )
}

check_lower_upper <- function(
  lower,
  upper,
  hint = NULL,
  call = rlang::caller_env()
) {
  check_bounds_not_missing(lower, upper, call = call)

  if (lower >= upper) {
    abort(
      c(
        "{.arg lower} must be smaller than {.arg upper}",
        x = "{.arg lower} is {lower} and {.arg upper} is {upper}",
        i = hint
      ),
      call = call,
      error_class = "propensity_range_error"
    )
  }

  invisible(TRUE)
}

# The percentile methods read their cutoffs off `quantile()`, whose `probs`
# argument is not one `ps_trim()` or `ps_trunc()` takes. A bound outside the unit
# interval is refused here so the caller is told about the argument they wrote
# rather than about one they cannot reach.
check_quantile_probs <- function(lower, upper, call = rlang::caller_env()) {
  check_bounds_not_missing(lower, upper, call = call)

  in_unit_interval <- function(x) x >= 0 && x <= 1

  if (in_unit_interval(lower) && in_unit_interval(upper)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "For {.code method = 'pctl'}, {.arg lower} and {.arg upper} must be
       between 0 and 1.",
      x = "{.arg lower} is {lower} and {.arg upper} is {upper}.",
      i = "The bounds are quantile probabilities rather than propensity scores,
           so each must lie in [0, 1]."
    ),
    call = call,
    error_class = "propensity_range_error"
  )
}

# A cutoff read off the exposure groups is undefined for a unit that belongs to
# neither, and the rule then comes out missing rather than absent: every score
# compares as outside a missing bound, or as inside one, so the whole sample is
# trimmed or the recorded bounds are never applied. The missing exposure is
# reported instead.
#
# `observed` marks the units that hold a propensity score. A unit without one
# takes no part in working the cutoffs out and is left as it arrived, so its
# exposure has nothing to leave undefined. That is the shape a model fit under
# `na.action = na.exclude` reports: the rows it dropped come back missing on
# both sides at once.
check_exposure_complete <- function(
  .exposure,
  method,
  observed = TRUE,
  call = rlang::caller_env()
) {
  n_missing <- sum(is.na(.exposure) & observed)

  if (n_missing == 0) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg .exposure} must not have missing values for method {.val {method}}.",
      x = "{n_missing} exposure value{?s} {?is/are} missing.",
      i = "The cutoffs are read off the exposure groups, and a unit that belongs
           to neither leaves them undefined.",
      i = "Remove or impute the missing exposure values."
    ),
    call = call,
    error_class = "propensity_missing_value_error"
  )
}

# The common range runs from the lowest score among the focal units to the
# highest among the reference units, so each bound needs at least one observed
# score in its own group. Over none of them `min()` returns `Inf` and `max()`
# returns `-Inf`, both under a base R warning, and the bounds then cross: the
# group with no scores to read a bound off is reported as distributions that do
# not overlap, or leaves a range no unit falls inside.
check_cr_groups_observed <- function(
  focal_scores,
  reference_scores,
  call = rlang::caller_env()
) {
  empty <- c(
    "focal" = length(focal_scores) == 0,
    "reference" = length(reference_scores) == 0
  )

  if (!any(empty)) {
    return(invisible(TRUE))
  }

  groups <- names(empty)[empty]
  abort(
    c(
      "For {.code method = 'cr'}, every exposure group must hold at least one
       observed propensity score.",
      x = "No score is observed among the {groups} units.",
      i = "The bounds are the lowest score among the focal units and the highest
           among the reference units, and a group with no observed score has
           neither to give.",
      i = "Remove or impute the missing propensity scores, or bound the scores
           with {.code method = 'ps'} or {.code method = 'pctl'}."
    ),
    call = call,
    error_class = "propensity_no_data_error"
  )
}

# The same requirement in the population the sampling weights describe, where a
# unit of sampling weight zero stands for no one: each group needs a scored unit
# of positive sampling weight to read its bound off.
check_cr_groups_sampled <- function(
  focal_scores,
  reference_scores,
  call = rlang::caller_env()
) {
  empty <- c(
    "focal" = length(focal_scores) == 0,
    "reference" = length(reference_scores) == 0
  )

  if (!any(empty)) {
    return(invisible(TRUE))
  }

  groups <- names(empty)[empty]
  abort(
    c(
      "For {.code method = 'cr'}, every exposure group must hold a unit with a
       positive sampling weight.",
      x = "Every {groups} unit with an observed score has a sampling weight of
           zero.",
      i = "A unit of sampling weight zero stands for no one, so the {groups}
           group holds no unit to read its bound off. Check the sampling
           weights, or bound the scores with {.code method = 'ps'}."
    ),
    call = call,
    error_class = "propensity_sampling_weights_error"
  )
}

# The preference score centers each score on the proportion exposed, and in the
# population the sampling weights describe that proportion is 0 or 1 when one
# exposure group holds no unit of positive sampling weight. Every preference
# score is then 1 or 0 whatever the propensity score, so the bounds either keep
# or set aside every unit, and the default ones set aside every unit without
# saying why. `exposure` holds the 0/1 exposure of the units the proportion is
# read over, those of positive sampling weight.
check_pref_groups_sampled <- function(exposure, call = rlang::caller_env()) {
  empty <- c(
    "focal" = !any(exposure == 1),
    "reference" = !any(exposure == 0)
  )

  if (!any(empty)) {
    return(invisible(TRUE))
  }

  groups <- names(empty)[empty]
  prevalence <- if (empty[["focal"]]) 0 else 1
  preference <- 1 - prevalence
  abort(
    c(
      "For {.code method = 'pref'}, every exposure group must hold a unit with
       a positive sampling weight.",
      x = "Every {groups} unit has a sampling weight of zero.",
      i = "A unit of sampling weight zero stands for no one, so the proportion
           exposed in the population is {prevalence}, and every preference
           score is {preference} whatever the propensity score, so the bounds
           cannot tell the units apart. Check the sampling weights, or bound
           the scores with {.code method = 'ps'}."
    ),
    call = call,
    error_class = "propensity_sampling_weights_error"
  )
}

# The shape a continuous exposure's `.propensity` has to have. The weights are
# a ratio of densities evaluated at one conditional mean for each unit, and the
# arithmetic that evaluates them vectorizes over whatever it is handed, so a
# matrix of means yields a weight for every cell rather than a weight for every
# unit. Anything holding more than one mean for each unit is refused here,
# rather than left to produce a result of the wrong length.
#
# A one-column matrix and a one-dimensional array hold one mean for each unit,
# which is the shape the weights are built from, so the dimension is dropped and
# the scores are read as the vector they are. `ps_calibrate()` drops a
# single dimension for the same reason. The scores are returned rather than
# checked in place, since the route that reads them has to read the shape this
# settled on.
check_continuous_ps_shape <- function(
  .propensity,
  call = rlang::caller_env()
) {
  dims <- dim(.propensity)

  if (is.null(dims)) {
    return(.propensity)
  }

  if (length(dims) == 1L || (length(dims) == 2L && dims[[2]] == 1L)) {
    dim(.propensity) <- NULL

    return(.propensity)
  }

  shape <- paste(dims, collapse = " by ")

  abort(
    c(
      "Weights for a continuous exposure need one conditional mean for each
       unit.",
      x = "{.arg .propensity} is {shape} and of class
           {.cls {class(.propensity)[[1]]}}.",
      i = "Pass a numeric vector of conditional means, such as the single
           column of {.arg .propensity} that holds the mean of this exposure."
    ),
    call = call,
    error_class = "propensity_ps_shape_error"
  )
}

check_lengths_match <- function(
  .propensity,
  .exposure,
  call = rlang::caller_env()
) {
  # Handle matrix/data.frame inputs
  if (is.matrix(.propensity) || is.data.frame(.propensity)) {
    len_prop <- nrow(.propensity)
  } else {
    len_prop <- length(.propensity)
  }

  len_exp <- length(.exposure)

  if (len_prop != len_exp) {
    abort(
      c(
        "{.arg .propensity} and {.arg .exposure} must have the same length.",
        i = "{.arg .propensity} has {if (is.matrix(.propensity) || is.data.frame(.propensity)) 'rows' else 'length'} {len_prop}",
        i = "{.arg .exposure} has length {len_exp}"
      ),
      call = call,
      error_class = "propensity_length_error"
    )
  }

  invisible(TRUE)
}

transform_exposure_categorical <- function(
  .exposure,
  .focal_level = NULL,
  call = rlang::caller_env()
) {
  # Convert to factor if not already
  if (!is.factor(.exposure)) {
    .exposure <- as.factor(.exposure)
  }

  # Check if we have more than 2 levels
  n_levels <- nlevels(.exposure)
  if (n_levels <= 2) {
    abort(
      c(
        "Categorical exposure must have more than 2 levels.",
        i = "Found {n_levels} levels.",
        i = "Use binary exposure methods for 2-level exposures."
      ),
      call = call,
      error_class = "propensity_categorical_levels_error"
    )
  }

  # Validate focal category if provided
  if (!is.null(.focal_level)) {
    if (!.focal_level %in% levels(.exposure)) {
      abort(
        c(
          "Focal category must be one of the exposure levels.",
          i = "Focal category: {.val {(.focal_level)}}",
          i = "Available levels: {.val {levels(.exposure)}}"
        ),
        call = call,
        error_class = "propensity_focal_category_error"
      )
    }
  }

  .exposure
}

# `closed` widens the range check to the closed interval, for the one caller
# whose job is to pull a score at an endpoint back inside: the categorical
# matrix route of `ps_trunc()`. Everywhere else a score of exactly 0 or 1
# leaves a weight undefined and is refused.
check_ps_matrix <- function(
  ps_matrix,
  .exposure,
  closed = FALSE,
  call = rlang::caller_env()
) {
  # Convert to matrix if data frame first
  if (is.data.frame(ps_matrix)) {
    ps_matrix <- as.matrix(ps_matrix)
  }

  # Check if it's a matrix
  if (!is.matrix(ps_matrix)) {
    abort(
      "For categorical exposures, `.propensity` must be a matrix or data frame.",
      call = call,
      error_class = "propensity_matrix_type_error"
    )
  }

  # The row sums are read before the range is, and `rowSums()` answers a matrix
  # that is not made of numbers with base R's own refusal, which names neither
  # the argument the scores arrived in nor this package. The range check refuses
  # the same matrix on its own, so the type is settled once, here, ahead of both.
  if (!is.numeric(ps_matrix) && !is.logical(ps_matrix)) {
    abort(
      "{.arg .propensity} must be numeric.",
      call = call,
      error_class = "propensity_matrix_type_error"
    )
  }

  # Check dimensions
  n_obs <- length(.exposure)
  n_cats <- nlevels(.exposure)

  if (nrow(ps_matrix) != n_obs) {
    abort(
      c(
        "Number of rows in propensity score matrix must match number of observations.",
        i = "Matrix rows: {nrow(ps_matrix)}",
        i = "Observations: {n_obs}"
      ),
      call = call,
      error_class = "propensity_matrix_dims_error"
    )
  }

  if (ncol(ps_matrix) != n_cats) {
    abort(
      c(
        "Number of columns in propensity score matrix must match number of exposure categories.",
        i = "Matrix columns: {ncol(ps_matrix)}",
        i = "Categories: {n_cats}"
      ),
      call = call,
      error_class = "propensity_matrix_dims_error"
    )
  }

  check_ps_matrix_rowsums(ps_matrix, call = call)
  check_ps_matrix_range(ps_matrix, closed = closed, call = call)

  # Ensure columns are in the same order as factor levels
  # This is critical for correct weight calculation
  exp_levels <- levels(.exposure)

  # Check if columns have names
  if (!is.null(colnames(ps_matrix))) {
    # Try to match column names to factor levels
    # Handle both plain names (A, B, C) and parsnip-style names (.pred_A, .pred_B, .pred_C)
    col_names <- colnames(ps_matrix)

    # Names that already cover the levels are matched as they arrive, and the
    # ".pred_" prefix comes off only when they do not. The prefix is a
    # convention of the columns a fitted parsnip model predicts into, not a
    # reserved string, so an exposure is allowed levels that begin with it, and
    # stripping first would report those levels as missing from columns that
    # name them exactly.
    clean_names <- col_names
    if (!setequal(clean_names, exp_levels)) {
      clean_names <- gsub("^\\.pred_", "", col_names)
    }

    # Check if clean names match factor levels
    if (setequal(clean_names, exp_levels)) {
      # Reorder columns to match factor levels
      if (!identical(clean_names, exp_levels)) {
        col_order <- match(exp_levels, clean_names)
        ps_matrix <- ps_matrix[, col_order, drop = FALSE]
        # Update column names to match
        colnames(ps_matrix) <- col_names[col_order]
      }
    } else {
      # Column names don't match factor levels
      abort(
        c(
          "Column names of propensity score matrix must match exposure levels.",
          i = "Expected levels: {.val {exp_levels}}",
          i = "Found columns: {.val {clean_names}}"
        ),
        call = call,
        error_class = "propensity_matrix_names_error"
      )
    }
  } else {
    # No column names - assume they're in factor level order
    # Issue a warning as this is risky
    warn(
      c(
        "Propensity score matrix has no column names.",
        i = "Assuming columns are in factor level order: {.val {exp_levels}}",
        i = "This may lead to incorrect results if columns are misaligned."
      ),
      warning_class = "propensity_matrix_no_names_warning",
      call = call
    )
  }

  ps_matrix
}

# Each row of a categorical propensity score matrix is a probability vector.
# Shared with ps_tilt(), which reads a matrix with no exposure beside it and so
# cannot run the rest of check_ps_matrix().
check_ps_matrix_rowsums <- function(ps_matrix, call = rlang::caller_env()) {
  # A row holding a missing score has a missing sum, which is not a number to
  # compare against 1, so such a row is passed over rather than refused. The
  # sums are read once and every question below is asked of them.
  row_sums <- rowSums(ps_matrix, na.rm = FALSE)
  ROW_SUM_TOLERANCE <- 1e-6 # Tolerance for floating point comparison

  # `min()` and `max()` have no extreme to report for a matrix with no rows in
  # it, so that case is answered before any of them run.
  if (length(row_sums) == 0) {
    return(invisible(TRUE))
  }

  # Every row sum sits within the tolerance exactly when the smallest and the
  # largest of them do, so the extremes settle the whole matrix. An infinite
  # sum is a number outside the tolerance on the side it is infinite on, so the
  # extremes catch it as well.
  #
  # Each extreme is asked the question every row was asked, the distance from 1
  # against the tolerance, rather than the equivalent-looking one of whether it
  # falls between `1 - ROW_SUM_TOLERANCE` and `1 + ROW_SUM_TOLERANCE`. Neither
  # of those bounds is a double exactly one tolerance from 1, so a sum landing
  # on one of them is admitted or refused by which way the bound rounded rather
  # than by how far the sum is from 1.
  #
  # The extremes are taken plainly first. A missing sum propagates through both
  # of them, so this reading accepts only a matrix that holds no missing sum
  # and no sum outside the tolerance, which is strictly less than the reading
  # below accepts; everything else falls through to that one unchanged. Taking
  # them this way spares the usual matrix, the one with nothing missing in it,
  # a separate `anyNA()` pass whose only job was to decide whether the
  # reductions after it needed `na.rm`, which costs them nothing.
  lowest <- min(row_sums)
  highest <- max(row_sums)

  if (
    !is.na(lowest) &&
      !is.na(highest) &&
      abs(lowest - 1) <= ROW_SUM_TOLERANCE &&
      abs(highest - 1) <= ROW_SUM_TOLERANCE
  ) {
    return(invisible(TRUE))
  }

  # From here a sum is missing, or one is out of tolerance, or both. `min()`
  # and `max()` skip the missing sums without copying them, but they have no
  # extreme to report when every sum is missing, so that case is answered
  # before they run again.
  if (anyNA(row_sums) && all(is.na(row_sums))) {
    return(invisible(TRUE))
  }

  lowest <- min(row_sums, na.rm = TRUE)
  highest <- max(row_sums, na.rm = TRUE)

  if (
    abs(lowest - 1) <= ROW_SUM_TOLERANCE &&
      abs(highest - 1) <= ROW_SUM_TOLERANCE
  ) {
    return(invisible(TRUE))
  }

  # The refusal names the rows the caller has to go and look at, which the
  # extremes do not say, so the comparison over every row is built here rather
  # than on the way in. `which()` passes over the missing sums, and the
  # positions it returns are positions in the matrix the caller handed over.
  bad_rows <- which(abs(row_sums - 1) > ROW_SUM_TOLERANCE)

  abort(
    c(
      "Propensity score matrix rows must sum to 1.",
      i = "Problem rows: {bad_rows[1:min(5, length(bad_rows))]}{if (length(bad_rows) > 5) ' ...' else ''}"
    ),
    call = call,
    error_class = "propensity_matrix_sum_error"
  )
}

# The bounds are the same open interval that check_ps_range() enforces on the
# binary path. A score of exactly 0 for a unit's observed level divides by zero
# in the weight calculation, so the endpoints are rejected rather than carried
# through as infinite weights.
#
# The refusal names `.propensity`, the argument every function that reads
# propensity scores takes them in; reporting a bare range says nothing about
# what the caller has to correct.
#
# `closed` reads the interval as [0, 1] instead, for a caller that bounds the
# endpoints back inside rather than dividing by them. Anything outside the unit
# interval is refused either way: a negative score and a score above one are not
# probabilities, and no bound pulls them back into one.
check_ps_matrix_range <- function(
  ps_matrix,
  closed = FALSE,
  call = rlang::caller_env()
) {
  # `min()` and `max()` compare strings rather than numbers, so a matrix that
  # is not made of numbers has to be refused before the bounds are read.
  if (!is.numeric(ps_matrix) && !is.logical(ps_matrix)) {
    abort(
      "{.arg .propensity} must be numeric.",
      call = call,
      error_class = "propensity_matrix_type_error"
    )
  }

  # Missing values are not scores, so they neither decide the bounds nor are
  # refused. `min()` and `max()` have no bounds to report for a matrix with
  # nothing in it, so that case is answered before any of them run.
  if (length(ps_matrix) == 0) {
    return(invisible(TRUE))
  }

  # The bounds are read plainly first. A missing score propagates through both
  # reductions, so this reading accepts only a matrix that holds no missing
  # score and no score outside the interval, which is strictly less than the
  # reading below accepts; everything else falls through to that one unchanged.
  # Taking them this way spares the usual matrix, the one with nothing missing
  # in it, a separate `anyNA()` pass over all of its cells, whose only job was
  # to decide whether the reductions after it needed `na.rm`, which costs them
  # nothing.
  lower <- min(ps_matrix)
  upper <- max(ps_matrix)

  if (!is.na(lower) && !is.na(upper)) {
    in_bounds <- if (closed) {
      lower >= 0 && upper <= 1
    } else {
      lower > 0 && upper < 1
    }

    if (in_bounds) {
      return(invisible(TRUE))
    }
  }

  # From here a score is missing, or one is out of bounds, or both. `min()` and
  # `max()` skip the missing scores without copying the matrix, but they have
  # no bounds to report when every score is missing, so that case is answered
  # before they run again.
  if (anyNA(ps_matrix) && all(is.na(ps_matrix))) {
    return(invisible(TRUE))
  }

  lower <- min(ps_matrix, na.rm = TRUE)
  upper <- max(ps_matrix, na.rm = TRUE)

  # An infinite score is out of bounds on the side it is infinite on, so the
  # bounds alone catch it.
  out_of_bounds <- if (closed) {
    lower < 0 || upper > 1
  } else {
    lower <= 0 || upper >= 1
  }

  if (out_of_bounds) {
    bound_bullet <- if (closed) {
      "The bounds are inclusive here: a score of exactly 0 or 1 is one that
       truncation bounds, but a score outside the interval is not a
       probability."
    } else {
      "The bounds are exclusive: a score of exactly 0 or 1 leaves the \\
      weight undefined."
    }

    abort(
      c(
        "All propensity scores must be between 0 and 1.",
        i = bound_bullet,
        i = "The range of values in {.arg .propensity} is \\
        {format(as.numeric(c(lower, upper)), nsmall = 1, digits = 1)}"
      ),
      call = call,
      error_class = "propensity_range_error"
    )
  }

  invisible(TRUE)
}

# Helper for ps_trim and ps_trunc methods
calculate_weight_from_modified_ps <- function(
  .propensity,
  .exposure,
  weight_fn,
  modification_type = c("trim", "trunc", "calib"),
  ...,
  density_supplied = TRUE,
  call = rlang::caller_env(),
  user_env = rlang::caller_env(2)
) {
  # `weight_fn` is a numeric method invoked through a local symbol, so its own
  # frame deparses as `weight_fn()`. The default is the dispatching method's
  # frame, which is handed down so that conditions raised inside the weight
  # machinery name the weight function the user called. `user_env` is handed
  # down for the same reason: the numeric method is reached from here rather
  # than from the caller who wrote the deprecated argument, so its own caller
  # would attribute the deprecation to this package.
  check_call_arg(call, error_call = rlang::caller_env())

  modification_type <- rlang::arg_match(modification_type)

  # An argument of several types is either the method's own unmatched set of
  # choices or malformed. It is matched against the choices the numeric method
  # matches it against, so a malformed one is refused as the plain score's
  # route refuses it, before anything is read from the score.
  exposure_type <- list(...)[["exposure_type"]]
  if (length(exposure_type) > 1) {
    exposure_type <- rlang::arg_match(
      exposure_type,
      eval(formals(weight_fn)[["exposure_type"]]),
      error_call = call
    )
  }

  # Read before the refit check, so that a pairing that is refused outright is
  # not also advised to refit.
  check_modified_ps_exposure(
    .propensity,
    .exposure,
    weight_fn = weight_fn,
    modification_type = modification_type,
    exposure_type = exposure_type,
    call = call
  )

  # Only check refit for trim. A trim read in one population and weights read
  # in another are refused first, since the reminder to refit would describe
  # weights that are never built. A kernel density takes no sampling weights
  # at any step, so that refusal comes before either. A truncation or a
  # calibration of a trim read with sampling weights keeps that part of the
  # trim's record, and is held to it the same way.
  trim_meta <- switch(
    modification_type,
    trim = attr(.propensity, "ps_trim_meta"),
    trunc = kept_trim_sampling_meta(ps_trunc_meta(.propensity)),
    calib = kept_trim_sampling_meta(ps_calib_meta(.propensity))
  )
  if (modification_type == "trim" || !is.null(trim_meta)) {
    sampling_weights <- list(...)[[".sampling_weights"]]
    if (!is.null(sampling_weights)) {
      sampling_weights <- check_sampling_weights(
        sampling_weights,
        .exposure = .exposure,
        call = call
      )
      if (!is.null(trim_meta$density)) {
        check_sampling_weights_density(
          sampling_weights,
          trim_meta$density,
          call = call
        )
      }
    }
    check_trim_sampling_weights(
      trim_meta,
      sampling_weights,
      product = "weights",
      call = call
    )
  }
  if (modification_type == "trim") {
    check_refit(.propensity, call = call)
  }

  # Handle matrix or vector propensity scores
  if (inherits(.propensity, c("ps_trim_matrix", "ps_trunc_matrix"))) {
    # For matrix propensity scores, pass them directly
    # The weight function should handle the matrix appropriately
    base_wt <- weight_fn(
      .propensity,
      .exposure = .exposure,
      call = call,
      user_env = user_env,
      ...
    )
  } else if (is_density_trim_record(attr(.propensity, "ps_trim_meta"))) {
    base_wt <- weight_from_density_trim(
      .propensity,
      .exposure = .exposure,
      weight_fn = weight_fn,
      ...,
      density_supplied = density_supplied,
      call = call,
      user_env = user_env
    )
  } else {
    # Convert to numeric for vector propensity scores
    numeric_ps <- as.numeric(.propensity)

    # Call the weight function with the numeric propensity scores
    base_wt <- weight_fn(
      numeric_ps,
      .exposure = .exposure,
      call = call,
      user_env = user_env,
      ...
    )
  }

  # Update estimand
  if (modification_type == "trim") {
    old_est <- estimand(base_wt)
    estimand(base_wt) <- paste0(old_est, "; trimmed")
    attr(base_wt, "trimmed") <- TRUE
    attr(base_wt, "ps_trim_meta") <- attr(.propensity, "ps_trim_meta")
  } else if (modification_type == "trunc") {
    estimand(base_wt) <- paste0(estimand(base_wt), "; truncated")
    attr(base_wt, "truncated") <- TRUE
    attr(base_wt, "ps_trunc_meta") <- ps_trunc_meta(.propensity)
  } else {
    # calib
    estimand(base_wt) <- paste0(estimand(base_wt), "; calibrated")
    attr(base_wt, "calibrated") <- TRUE
    attr(base_wt, "ps_calib_meta") <- ps_calib_meta(.propensity)
  }

  # Trimming and truncation read the scores a calibrated object holds and record
  # the calibration in their own metadata, so weights built from one were built
  # from calibrated scores. The record travels to the weights the way it does on
  # the calibrated route, since `is_ps_calibrated()` reads it off the `psw`
  # rather than off the score the weights were built from. There is no
  # `ps_calib_meta` to carry: the calibration's own record is dropped with the
  # class when the score is trimmed or bounded.
  if (modification_type != "calib" && is_ps_calibrated(.propensity)) {
    estimand(base_wt) <- paste0(estimand(base_wt), "; calibrated")
    attr(base_wt, "calibrated") <- TRUE
  }

  note_censoring_modification(base_wt)
}

# The weights a density trim of a dose model describes. The record holds the
# family and the spread the trim was decided at, and the weights are read under
# both, so that the retained units and the density ratio describe the same
# density. A family or a spread the caller also supplies is a second instruction
# about the same quantity and is refused rather than silently set aside; a
# family that agrees with the record changes nothing. `density_supplied` says
# whether the caller wrote `.density`, since the method's default is not an
# instruction.
weight_from_density_trim <- function(
  .propensity,
  .exposure,
  weight_fn,
  ...,
  density_supplied,
  call,
  user_env
) {
  meta <- attr(.propensity, "ps_trim_meta")
  args <- rlang::list2(...)

  if (!is.null(args$.sigma)) {
    abort(
      c(
        "{.arg .sigma} cannot be used with a density-trimmed dose model.",
        x = "The trimming record holds the spread the conditional density was
             read at, and {.arg .sigma} would be a second spread for the same
             density.",
        i = "Drop {.arg .sigma}. To read the density at a spread of your own,
             pass it to {.fun ps_trim} when trimming, and {.fun ps_refit}
             keeps it."
      ),
      error_class = "propensity_sigma_error",
      call = call
    )
  }

  if (density_supplied && !is.null(args$.density)) {
    density <- as_density_spec(args$.density, arg = ".density", call = call)
    if (!density_specs_agree(density, meta$density)) {
      recorded <- density_record_label(meta$density)
      supplied <- density_record_label(density)
      abort(
        c(
          "{.arg .density} must be the density the dose model was trimmed
           under.",
          x = "The trimming record holds {recorded}, and {.arg .density} is
               {supplied}.",
          i = "The units were kept by how plausible their dose is under the
               recorded density, so the weights are read under it too. Drop
               {.arg .density}, or trim the dose model again under the density
               you want."
        ),
        error_class = "propensity_density_error",
        call = call
      )
    }
  }

  args$.sigma <- meta$sigma
  args$.density <- meta$density
  args$sigma_source <- meta$sigma_kind

  rlang::inject(weight_fn(
    as.numeric(.propensity),
    .exposure = .exposure,
    call = call,
    user_env = user_env,
    !!!args
  ))
}

# A density as a refusal names it: the constructor call that builds it, with the
# estimator of its scale when the specification names one, since two
# specifications of one family can differ in that alone.
density_record_label <- function(density) {
  constructor <- switch(
    density$family,
    normal = "dens_normal",
    t = "dens_t",
    laplace = "dens_laplace",
    kernel = "dens_kernel",
    "function" = "dens_fn",
    density$family
  )
  arguments <- if (identical(density$family, "function")) {
    "<function>"
  } else if (length(density$params) > 0) {
    paste0(
      names(density$params),
      " = ",
      vapply(density$params, format_density_param, character(1))
    )
  }
  if (!is.null(density$sigma_method)) {
    arguments <- c(
      arguments,
      paste0(
        "sigma_method = ",
        encodeString(density$sigma_method, quote = "\"")
      )
    )
  }
  label <- paste0(constructor, "(", paste(arguments, collapse = ", "), ")")
  cli::format_inline("{.code {label}}")
}

# Whether a modified score and the exposure it is weighted against describe the
# same route. A continuous exposure has no propensity score, so a trimmed,
# truncated, or calibrated vector weighted against one was a conditional mean
# modified as if it were a probability, which selects or moves units by their
# predicted dose and says nothing about positivity. The one record that does
# describe a dose is a density trim of a dose model, which in turn describes no
# binary or categorical exposure.
#
# Only the ATE and censoring weights read a continuous exposure, so only they
# are gated here; the other estimands refuse a continuous exposure on their own.
# The type is the resolved one, since `"auto"` reaches continuous from a numeric
# exposure of many values. It is resolved quietly because the numeric method
# resolves it again and announces it there, and resolved against every type
# because an unsupported one is refused by the method that does not support it.
check_modified_ps_exposure <- function(
  .propensity,
  .exposure,
  weight_fn,
  modification_type,
  exposure_type,
  call = rlang::caller_env()
) {
  fn <- if (identical(weight_fn, wt_ate.numeric)) {
    "wt_ate"
  } else if (identical(weight_fn, wt_cens.numeric)) {
    "wt_cens"
  }

  if (is.null(fn) || is.null(exposure_type)) {
    return(invisible(NULL))
  }

  # The argument arrives matched when it held several types. A single value
  # that names no type at all is left for the numeric method to refuse, where
  # every other malformed argument is refused.
  exposure_types <- c("auto", "binary", "categorical", "continuous")
  if (!rlang::is_string(exposure_type) || !exposure_type %in% exposure_types) {
    return(invisible(NULL))
  }

  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    announce = FALSE,
    call = call
  )

  meta <- if (identical(modification_type, "trim")) {
    attr(.propensity, "ps_trim_meta")
  }
  density_record <- isTRUE(meta$method %in% c("density", "resid"))
  continuous <- identical(exposure_type, "continuous")

  if (continuous && !density_record) {
    verb <- switch(
      modification_type,
      trim = "trimmed",
      trunc = "truncated",
      calib = "calibrated"
    )
    modifier <- switch(
      modification_type,
      trim = "ps_trim",
      trunc = "ps_trunc",
      calib = "ps_calibrate"
    )

    abort(
      c(
        "Weights for a continuous exposure cannot be built from {verb}
         propensity scores.",
        x = "A continuous exposure has no propensity score, so the values
             {.fun {modifier}} {verb} were conditional means rather than
             probabilities.",
        i = "Trim the dose model itself with
             {.code ps_trim(method = \"density\")}, or build weights from the
             dose model with {.fun {fn}} and hold down extreme weights with
             {.fun wt_trunc}."
      ),
      error_class = "propensity_modified_continuous_error",
      call = call
    )
  }

  if (!continuous && density_record) {
    abort(
      c(
        "Weights for a {exposure_type} exposure cannot be built from a
         density-trimmed dose model.",
        x = "The trimming record holds conditional means and a density family,
             not propensity scores.",
        i = "Pass the dose as {.arg .exposure}, or trim a propensity score
             model for the {exposure_type} exposure instead."
      ),
      error_class = "propensity_modified_continuous_error",
      call = call
    )
  }

  invisible(NULL)
}

# What the weights record about the exposure they were built for. The type is
# the one the weight function resolved, and the density record is read off the
# weights the formula returned: only the continuous ATE formula writes one, and
# only there is a weight a ratio of densities.
record_exposure_attrs <- function(psw_obj, wts, exposure_type) {
  attr(psw_obj, "exposure_type") <- exposure_type
  attr(psw_obj, "density_meta") <- attr(wts, "density_meta")
  # A binary or categorical exposure's numerator model is recorded on its own,
  # there being no density record for it to sit inside. A continuous exposure's
  # sits in the density record, and `numerator_model()` reads them back as one.
  attr(psw_obj, "numerator_model") <- attr(wts, "numerator_model")

  psw_obj
}

# Sampling weights ----

# The sampling weights a weight function was handed, checked and returned as a
# bare double vector, or `NULL` when none were. A sampling weight says how many
# units of the target population a sampled unit stands for, so it is a
# non-negative, finite number for every unit, one for each unit of `.exposure`.
# A zero is allowed: such a unit stands for no one, carries a weight of zero,
# and takes no part in any share the weights are built from. They cannot all be
# zero over the units whose exposure is observed, since those are the units the
# shares are read over, and a population of none of them is no population.
#
# `units` names what `.exposure` holds, for the refusals to name. The trimming
# routes hold the sampling weights against the propensity scores they trim,
# which read no exposure, and a unit counts there when its score is observed.
check_sampling_weights <- function(
  .sampling_weights,
  .exposure,
  units = c("exposure", "propensity"),
  call = rlang::caller_env()
) {
  if (is.null(.sampling_weights)) {
    return(NULL)
  }

  units <- rlang::arg_match(units)
  n <- length(.exposure)

  if (!is.numeric(.sampling_weights)) {
    abort(
      c(
        "{.arg .sampling_weights} must be a numeric vector.",
        x = "It is {.cls {class(.sampling_weights)[[1]]}}."
      ),
      error_class = "propensity_sampling_weights_error",
      call = call
    )
  }

  dims <- dim(.sampling_weights)
  one_column <- length(dims) == 2L && dims[[2]] == 1L
  if (length(dims) > 1L && !one_column) {
    abort(
      c(
        "{.arg .sampling_weights} must hold one value per unit.",
        x = "It is an array of dimensions {paste(dims, collapse = ' x ')},
             which holds more than one column."
      ),
      error_class = "propensity_sampling_weights_error",
      call = call
    )
  }

  if (length(.sampling_weights) != n) {
    found <- if (identical(units, "exposure")) {
      "It has {length(.sampling_weights)} value{?s}, and the exposure has {n}
       unit{?s}."
    } else {
      "It has {length(.sampling_weights)} value{?s}, and the propensity scores
       have {n} unit{?s}."
    }
    abort(
      c(
        "{.arg .sampling_weights} must hold one value per unit.",
        x = found
      ),
      error_class = "propensity_sampling_weights_error",
      call = call
    )
  }

  s <- as.double(.sampling_weights)

  abort_sampling_weights_values <- function(
    problem,
    bad,
    found,
    remedy = NULL
  ) {
    n_bad <- sum(bad)
    positions <- utils::head(which(bad), 5)
    abort(
      c(
        problem,
        x = "{n_bad} value{?s} {?is/are} {found}, at position{?s}
             {.val {positions}}{if (n_bad > 5) ' and more' else ''}.",
        i = remedy
      ),
      error_class = "propensity_sampling_weights_error",
      call = call
    )
  }

  if (anyNA(s)) {
    abort_sampling_weights_values(
      "{.arg .sampling_weights} must not be missing.",
      is.na(s),
      found = "missing",
      remedy = "Give a unit that should carry no weight a sampling weight of 0."
    )
  }

  if (any(is.infinite(s))) {
    abort_sampling_weights_values(
      "{.arg .sampling_weights} must be finite.",
      is.infinite(s),
      found = "infinite"
    )
  }

  if (any(s < 0)) {
    abort_sampling_weights_values(
      "{.arg .sampling_weights} must not be negative.",
      s < 0,
      found = "negative"
    )
  }

  # With no exposure observed there is no unit to read, and the weight
  # functions report that case as they do without sampling weights.
  observed <- !is.na(.exposure)
  if (any(observed) && all(s[observed] == 0)) {
    found <- if (identical(units, "exposure")) {
      "Every unit with an observed exposure has a sampling weight of zero, so
       the weights would describe no population."
    } else {
      "Every unit with an observed propensity score has a sampling weight of
       zero, so the trim would describe no population."
    }
    abort(
      c(
        "{.arg .sampling_weights} must not all be zero.",
        x = found
      ),
      error_class = "propensity_sampling_weights_error",
      call = call
    )
  }

  s
}

# A continuous exposure's population quantities are read over the units with
# both an exposure and a fitted mean, which can be fewer than those with an
# exposure: a trim or a model that dropped rows leaves no mean at some of them.
# Sampling weights that are zero at every unit left would make each spread and
# each moment a ratio of nothing to nothing, so they are refused as sampling
# weights that are zero at every observed exposure are. With no such unit at all
# there is nothing to read, and the weights are built as they are without
# sampling weights.
check_continuous_sampling_weights <- function(
  sampling_weights,
  kept,
  call = rlang::caller_env()
) {
  if (is.null(sampling_weights) || !any(kept)) {
    return(invisible(NULL))
  }

  if (any(sampling_weights[kept] > 0)) {
    return(invisible(NULL))
  }

  abort(
    c(
      "{.arg .sampling_weights} must not all be zero.",
      x = "Every unit with an observed exposure and a fitted conditional mean
           has a sampling weight of zero, so the weights would describe no
           population."
    ),
    error_class = "propensity_sampling_weights_error",
    call = call
  )
}

# The same refusal for a numerator model supplied to `stabilize`, whose spread
# is read over the units it has a residual for. Under `na.exclude` those can be
# fewer than the units the propensity score model kept, and sampling weights
# that are zero at every one of them leave the numerator's spread a ratio of
# nothing to nothing, which would reach every weight as a missing value rather
# than as a refusal. A model with no residual at all is left to the checks that
# read it without sampling weights.
check_numerator_sampling_weights <- function(
  sampling_weights,
  numerator_model,
  call = rlang::caller_env()
) {
  if (is.null(sampling_weights)) {
    return(invisible(NULL))
  }

  residuals <- as.numeric(stats::residuals(numerator_model, type = "response"))
  has_residual <- !is.na(residuals)
  if (!any(has_residual) || any(sampling_weights[has_residual] > 0)) {
    return(invisible(NULL))
  }

  abort(
    c(
      "{.arg .sampling_weights} must not all be zero.",
      x = "Every unit with a residual from the model supplied to
           {.arg stabilize} has a sampling weight of zero, so the spread of
           its residuals would describe no population.",
      i = "A model fit under {.code na.action = na.exclude} has no residual at
           the rows it dropped. Fit the numerator model on rows that hold
           sampling weight."
    ),
    error_class = "propensity_sampling_weights_error",
    call = call
  )
}

# A spread read in the sampling-weighted population is zero when every unit with
# a positive sampling weight sits exactly where the spread is measured from, and
# a density of no width leaves every weight built from it undefined. Without
# sampling weights that is a property of the data and is left as it always
# was. With them it can also be a property of the sampling weights alone: a
# unit of sampling weight zero takes no part in the spread, so one that does
# not sit there cannot widen it. That case is refused here, in terms of the
# sampling weights that caused it, rather than as a density that is zero
# everywhere, which is how it would otherwise reach the caller.
#
# `deviations` are what the spread was read from, lined up with
# `sampling_weights`: the residuals of the model of the exposure for the
# conditional density, the deviations of the exposure from its mean for the
# marginal density, and the residuals of the numerator model for a numerator
# model.
check_sampling_weighted_spread <- function(
  sigma,
  deviations,
  sampling_weights,
  kind = c("conditional", "marginal", "model"),
  call = rlang::caller_env()
) {
  if (
    is.null(sampling_weights) ||
      length(sigma) != 1L ||
      is.na(sigma) ||
      sigma != 0
  ) {
    return(invisible(NULL))
  }

  away <- sampling_weights == 0 & !is.na(deviations) & deviations != 0
  if (!any(away)) {
    return(invisible(NULL))
  }

  n_away <- sum(away)
  kind <- rlang::arg_match(kind)
  message <- switch(
    kind,
    conditional = c(
      "The spread of the conditional density must not be zero among the units
       with a positive sampling weight.",
      x = "Every unit with a positive sampling weight has a residual of exactly
           zero, and only {n_away} unit{?s} of sampling weight zero
           {?has/have} one.",
      i = "A unit of sampling weight zero takes no part in the spread, and a
           density of no width leaves every weight undefined. Check the
           sampling weights, or supply a spread with {.arg .sigma}."
    ),
    marginal = c(
      "The spread of the marginal density must not be zero among the units
       with a positive sampling weight.",
      x = "Every unit with a positive sampling weight has the same exposure,
           and only {n_away} unit{?s} of sampling weight zero
           {?differs/differ} from it.",
      i = "A unit of sampling weight zero takes no part in the spread, and a
           density of no width leaves every weight undefined. Check the
           sampling weights, or use {.code stabilize = FALSE}."
    ),
    model = c(
      "The spread of the numerator model's residuals must not be zero among
       the units with a positive sampling weight.",
      x = "Every unit with a positive sampling weight has a residual of exactly
           zero from the model supplied to {.arg stabilize}, and only
           {n_away} unit{?s} of sampling weight zero {?has/have} one.",
      i = "A unit of sampling weight zero takes no part in the spread, and a
           density of no width leaves every weight undefined. Check the
           sampling weights, or stabilize on a model that does not reproduce
           the exposure."
    )
  )

  abort(
    message,
    error_class = c(
      "propensity_sampling_weights_error",
      "propensity_density_error"
    ),
    call = call
  )
}

# A kernel density is fit to the residuals as a sample, and reading it in the
# population the sampling weights describe would mean fitting it with them,
# which this version does not do. It is refused rather than fit unweighted, so
# the weights never mix a population spread with a sample-shaped density.
check_sampling_weights_density <- function(
  sampling_weights,
  density,
  call = rlang::caller_env()
) {
  if (is.null(sampling_weights) || !identical(density$family, "kernel")) {
    return(invisible(NULL))
  }

  abort(
    c(
      "{.arg .sampling_weights} cannot be used with a kernel density.",
      x = "A kernel density is fit to the residuals of the sample, and is not
           yet estimated in the population the sampling weights describe.",
      i = "Use a parametric family such as {.fun dens_normal},
           {.fun dens_t}, or {.fun dens_laplace}, or leave
           {.arg .sampling_weights} unset."
    ),
    error_class = c(
      "propensity_sampling_weights_density_error",
      "propensity_sampling_weights_error",
      "propensity_density_error"
    ),
    call = call
  )
}

# A modification of the propensity scores that takes no sampling weights takes
# the arguments its generic names and nothing else, so an argument it does not
# know is refused rather than dropped. Sampling weights are named on their own:
# the weight functions and `ps_trim()` take them, and a caller who passes them
# to a function that does not expects them read. `found` says why they would
# change nothing, and `remedy` what to do with them instead.
#
# `.sampling_weights = NULL` asks for no sampling weights, which is what these
# functions use, and it is what a wrapper forwarding an optional argument it
# was not given passes, so it is accepted. Only the other arguments are then
# held to being empty, and they are reported as the caller wrote them.
check_modifier_dots <- function(
  ...,
  fn,
  found,
  remedy,
  call = rlang::caller_env()
) {
  if (!".sampling_weights" %in% ...names()) {
    rlang::check_dots_empty(call = call)
    return(invisible(NULL))
  }

  dots <- rlang::enquos(...)
  named_s <- names(dots) == ".sampling_weights"
  supplied <- vapply(
    dots[named_s],
    function(quo) !is.null(rlang::eval_tidy(quo)),
    logical(1)
  )
  if (any(supplied)) {
    abort(
      c(
        "{.fun {fn}} does not take {.arg .sampling_weights}.",
        x = found,
        i = remedy
      ),
      error_class = c(
        "propensity_sampling_weights_unsupported_error",
        "propensity_sampling_weights_error"
      ),
      call = call
    )
  }

  rest <- lapply(dots[!named_s], rlang::quo_get_expr)
  check_rest <- function(...) rlang::check_dots_empty(call = call)
  rlang::inject(check_rest(!!!rest))
  invisible(NULL)
}

# Weights described by sampling weights are the balancing weights times the
# sampling weights. The product keeps the attributes the formula wrote on the
# balancing weights, since the sampling weights arrive as a bare vector.
apply_sampling_weights <- function(wts, sampling_weights) {
  if (is.null(sampling_weights)) {
    return(wts)
  }

  wts * sampling_weights
}

# The type 7 quantile of `x`, the default of `stats::quantile()`, with each
# value counting for its sampling weight. Type 7 places the k-th of n sorted
# values at (k - 1) / (n - 1) and reads the quantile off the line through those
# points. The weighted form places each sorted value at the middle of its own
# share of the weight, `c_k = S_k - w_k / 2` with `S_k` the cumulative weight
# of the first k values, and rescales those middles so the first value sits at
# 0 and the last at 1: `(c_k - c_1) / (c_n - c_1)`. Equal weights give
# (k - 1) / (n - 1) again. A value whose weight is large sits at the middle of
# its share rather than at its start, so a quantile read against one dominant
# unit is that unit.
#
# A missing value and a value of sampling weight zero are set aside, the second
# because it stands for no one. Weights that are then all equal give the type 7
# quantile itself, which is computed by `stats::quantile()` rather than through
# the cumulative sums, so that sampling weights of one, or of any one constant,
# reproduce the unweighted quantile exactly rather than to rounding.
sampling_weighted_quantile <- function(x, probs, weights = NULL) {
  if (!is.null(weights)) {
    counted <- !is.na(x) & weights > 0
    x <- x[counted]
    weights <- weights[counted]
  }

  if (is.null(weights) || length(x) < 2 || all(weights == weights[[1]])) {
    return(unname(stats::quantile(x, probs = probs, na.rm = TRUE, type = 7)))
  }

  ord <- order(x)
  x <- x[ord]
  weights <- weights[ord]
  # Positions are ratios of weights, so the same weights read relative to the
  # largest of them give the same quantile. Only weights whose total overflows
  # are rescaled, which leaves every other set of weights read exactly as it
  # is.
  if (!is.finite(sum(weights))) {
    weights <- weights / max(weights)
  }
  middles <- cumsum(weights) - weights / 2
  positions <- (middles - middles[[1]]) / (middles[[length(x)]] - middles[[1]])

  # Positions can tie in floating point: beside a weight many orders of
  # magnitude larger, a small weight is below the spacing of the doubles, and
  # the middles of the values that follow it coincide. Tied positions are a
  # step in the quantile function, which `ties = "ordered"` reads as one,
  # interpolating toward the first of the tied values from below and away from
  # the last of them above, so the largest value is still read at 1. `cummax()`
  # holds the positions to the order that reading assumes, which rounding can
  # otherwise break by the last digit.
  stats::approx(cummax(positions), x, xout = probs, ties = "ordered")$y
}

# Whether a fitted model was fit with the sampling weights as its case weights.
# A model fit without case weights is accepted, since it estimates the same
# scores the weights are built from whatever sampling weights they are then
# multiplied by. A model fit with prior weights proportional to the sampling
# weights estimates the same coefficients as one fit with the sampling weights
# themselves, every likelihood these classes maximize being unchanged by a
# constant multiple of the weights. Anything else is a fit in some other
# population, or a binomial fit whose weights count trials, and is not what the
# sampling weights describe.
#
# The prior weights cover the rows the model analyzed, and the sampling weights
# the rows it reports scores for, so under `na.exclude` the prior weights are
# padded the way the scores are and compared where the model kept a row.
model_prior_weights_match <- function(model, sampling_weights) {
  prior <- ipw_model_prior_weights(model)
  if (is.null(prior)) {
    return(TRUE)
  }

  prior <- as.double(prior)
  if (all(prior == 1)) {
    return(TRUE)
  }

  # Prior weights for some other number of units belong to a model of other
  # rows, which is not a question about the sampling weights: the check that
  # holds the scores against the exposure reports it, by its own class.
  prior <- pad_dropped_rows(model, prior)
  if (length(prior) != length(sampling_weights)) {
    return(TRUE)
  }

  kept <- !is.na(prior)
  sampling_weights_proportional(prior[kept], sampling_weights[kept])
}

# Whether `x` is a constant multiple of the sampling weights `s`, which is what
# makes two sets of weights describe one population: every share, mean, spread,
# and quantile read with them is a ratio of weighted sums, unchanged by the
# constant. The tolerance is absolute, at the root of machine precision times
# the largest value of `x`.
sampling_weights_proportional <- function(x, s) {
  if (sum(s) <= 0) {
    return(FALSE)
  }

  ratio <- sum(x) / sum(s)
  all(abs(x - ratio * s) <= sqrt(.Machine$double.eps) * max(abs(x)))
}

check_model_sampling_weights <- function(
  model,
  sampling_weights,
  call = rlang::caller_env()
) {
  if (is.null(sampling_weights)) {
    return(invisible(NULL))
  }

  if (model_prior_weights_match(model, sampling_weights)) {
    check_model_rlm_case_weights(model, call = call)
    return(invisible(NULL))
  }

  abort(
    c(
      "The propensity score model must be fit with {.arg .sampling_weights}
       as its case weights, or without case weights.",
      x = "It was fit with {.arg weights} that are not proportional to
           {.arg .sampling_weights}, so its scores describe another
           population.",
      i = "Refit the model with {.code weights} set to the sampling weights."
    ),
    error_class = c(
      "propensity_sampling_weights_model_error",
      "propensity_sampling_weights_error"
    ),
    call = call
  )
}

# A robust fit reads its weights as case weights only under
# `wt.method = "case"`. Under its default, `"inv.var"`, it reads them as inverse
# variances, scaling each residual by the root of its weight before the psi
# function clips it, which solves another equation than the case-weighted one
# and gives a fit in no population the sampling weights describe, even when the
# weights are theirs. `ipw()` refuses such a fit for the same reason, so it is
# refused here too rather than accepted by the weight function and refused only
# once the weights reach `ipw()`. Weights of one are no weights at all, and the
# two readings of them agree.
#
# A numerator model supplied to `stabilize` is read with the sampling weights
# the way the propensity score model is, so it is held to the same reading, and
# its refusal also carries the class every other numerator refusal carries.
check_model_rlm_case_weights <- function(
  model,
  numerator = FALSE,
  call = rlang::caller_env()
) {
  if (!inherits(model, "rlm")) {
    return(invisible(NULL))
  }

  prior <- ipw_model_prior_weights(model)
  if (is.null(prior) || all(prior == 1)) {
    return(invisible(NULL))
  }

  wt_method <- ipw_rlm_wt_method(model)
  if (identical(wt_method, "case")) {
    return(invisible(NULL))
  }

  found <- if (is.null(wt_method)) {
    "It was fit with {.arg weights} under a {.arg wt.method} that cannot be
     read off its call."
  } else {
    "It was fit with {.arg weights} under {.code wt.method = \"inv.var\"},
     which reads them as inverse variances rather than as case weights."
  }

  headline <- if (numerator) {
    "A {.cls rlm} model supplied to {.arg stabilize} and fit with
     {.arg .sampling_weights} must read them as case weights."
  } else {
    "A {.cls rlm} propensity score model fit with {.arg .sampling_weights}
     must read them as case weights."
  }

  abort(
    c(
      headline,
      x = found,
      i = "Refit the model with {.code wt.method = \"case\"}."
    ),
    error_class = c(
      "propensity_sampling_weights_model_error",
      "propensity_sampling_weights_error",
      if (numerator) "propensity_numerator_error"
    ),
    call = call
  )
}

# Helper to preserve categorical attributes on psw objects
preserve_categorical_attrs <- function(psw_obj, wts, exposure_type) {
  if (exposure_type == "categorical") {
    attr(psw_obj, "n_categories") <- attr(wts, "n_categories")
    attr(psw_obj, "category_names") <- attr(wts, "category_names")
    # focal_category might not always exist
    if (!is.null(attr(wts, "focal_category"))) {
      attr(psw_obj, "focal_category") <- attr(wts, "focal_category")
    }
  }
  psw_obj
}

# The exposure levels the binary coding resolves against, in the order it
# resolves them: the levels a factor takes, or the sorted values anything else
# takes. A factor answers for every level it declares, whether or not any
# observation holds it, so a declared level nobody holds would otherwise sit
# between the two real ones and be coded as focal, returning weights for an
# exposure nobody has. `sort()` and `droplevels()` both leave missing values
# out, which is what keeps an NA from counting as a level of its own.
binary_exposure_levels <- function(.exposure) {
  if (is.factor(.exposure)) {
    levels(droplevels(.exposure))
  } else {
    sort(unique(.exposure))
  }
}

# Position of the column holding the probability of the resolved focal level,
# or NULL when the column names cannot answer the question. The names must
# cover every exposure level before any of them is trusted, so that a lone
# coincidental match cannot redirect the selection. A reference level that
# leaves more than one candidate resolves to no focal level at all, which is
# likewise unanswerable.
#
# Names that cover the levels as they arrive are read as they arrive, and the
# `.pred_` prefix comes off only when they do not. The prefix is a convention
# of the frames a fitted parsnip model predicts into, not a reserved string, so
# an exposure is allowed levels that begin with it; stripping first would match
# such levels against the halves of their own names and select the other
# column.
match_focal_level_column <- function(
  .propensity,
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL,
  call = rlang::caller_env()
) {
  exposure_levels <- as.character(binary_exposure_levels(.exposure))
  column_levels <- names(.propensity)
  if (!all(exposure_levels %in% column_levels)) {
    column_levels <- level_column_names(column_levels)
  }
  if (!all(exposure_levels %in% column_levels)) {
    return(NULL)
  }

  focal_level <- effective_binary_focal_level(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level
  )
  if (is.null(focal_level)) {
    return(NULL)
  }

  col_pos <- match(as.character(focal_level), column_levels)
  if (is.na(col_pos)) {
    return(NULL)
  }

  warn_ambiguous_focal_column(
    .propensity,
    focal_level = focal_level,
    col_pos = col_pos,
    column_levels = column_levels,
    call = call
  )

  col_pos
}

# `match()` takes the first column of a given name, and a data frame is allowed
# more than one column of the same name. The selection is then made on nothing
# the caller expressed, between columns that may hold different numbers, and the
# one it lands on is as likely to be the wrong one. That the columns might also
# be copies of each other is not worth checking for: the ambiguity is in the
# names, and a caller who meant one of two identically named columns is owed the
# same report as one whose columns differ. Only the selected name is at issue: a
# name repeated elsewhere in the frame leaves this column unambiguous.
warn_ambiguous_focal_column <- function(
  .propensity,
  focal_level,
  col_pos,
  column_levels = names(.propensity),
  call = rlang::caller_env()
) {
  focal_name <- as.character(focal_level)
  # A data frame is allowed a missing column name, which compares to the focal
  # name as `NA` rather than as no match. Left in, that `NA` reaches the
  # comparison below and stops the call on a frame this function has nothing to
  # say about.
  n_matching <- sum(column_levels == focal_name, na.rm = TRUE)
  if (n_matching < 2) {
    return(invisible(FALSE))
  }

  warn(
    c(
      "{.arg .propensity} has {n_matching} columns holding the probability of \\
      {.val {focal_name}}, the level resolved as focal.",
      i = "Read column {col_pos}, the first of them.",
      i = "Give the columns distinct names, or set {.arg .propensity_col}, to \\
      select the column you mean."
    ),
    warning_class = "propensity_df_duplicate_column_warning",
    call = call
  )

  invisible(TRUE)
}

# Helper function to extract propensity scores from data frames
# This consolidates the logic used across multiple weight functions
extract_propensity_from_df <- function(
  .propensity,
  .propensity_col_quo = NULL,
  .exposure = NULL,
  exposure_type = NULL,
  .focal_level = NULL,
  .reference_level = NULL,
  call = rlang::caller_env()
) {
  if (!rlang::quo_is_null(.propensity_col_quo)) {
    col_pos <- tryCatch(
      tidyselect::eval_select(
        .propensity_col_quo,
        data = .propensity
      ),
      error = function(e) {
        abort(
          paste0("Column selection failed: ", e$message),
          call = call,
          error_class = "propensity_df_column_error"
        )
      }
    )

    if (length(col_pos) != 1) {
      abort(
        "`.propensity_col` must select exactly one column.",
        call = call,
        error_class = "propensity_df_column_error"
      )
    }

    return(.propensity[[col_pos]])
  }

  if (ncol(.propensity) == 0) {
    abort(
      "`.propensity` data frame must have at least one column.",
      call = call,
      error_class = "propensity_df_ncol_error"
    )
  }

  # A binary exposure names its levels, so a frame of scores can be read
  # against them and the column holding the focal level's probability found. A
  # continuous exposure names nothing: several columns of conditional means
  # offer no way to tell which one the weights are meant to be built from, and
  # one taken by position is as likely to be the wrong one. Whether the other
  # columns are numeric makes no difference to that, so the count is of columns
  # rather than of candidates.
  if (identical(exposure_type, "continuous") && ncol(.propensity) > 1) {
    abort(
      c(
        "Can't tell which column of {.arg .propensity} holds the conditional
         mean of the exposure.",
        x = "{.arg .propensity} has {ncol(.propensity)} columns, and a
             continuous exposure has no levels to read them against.",
        i = "Set {.arg .propensity_col} to the column of conditional means."
      ),
      call = call,
      error_class = "propensity_df_ambiguous_column_error"
    )
  }

  is_binary_exposure <- identical(exposure_type, "binary")

  if (is_binary_exposure) {
    col_pos <- match_focal_level_column(
      .propensity,
      .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
    if (!is.null(col_pos)) {
      return(.propensity[[col_pos]])
    }
  }

  # Default behavior: use second column if available, otherwise first
  col_pos <- if (ncol(.propensity) >= 2) 2L else 1L

  # A single column is the caller supplying the probability of the focal level
  # directly, so there is nothing to choose between and nothing to report.
  level_named <- !is.null(.focal_level) || !is.null(.reference_level)
  if (is_binary_exposure && level_named && ncol(.propensity) > 1) {
    warn(
      c(
        "Can't tell which column of {.arg .propensity} holds the probability of the focal level.",
        i = "Selected {.val {names(.propensity)[[col_pos]]}} by position.",
        i = "Name the columns after the levels of {.arg .exposure}, or set {.arg .propensity_col}, to select the column by name."
      ),
      warning_class = "propensity_df_column_warning",
      call = call
    )
  }

  .propensity[[col_pos]]
}

# Where a fitted model keeps the probability of a binary exposure. Most classes
# report it through `predict(type = "response")`; a class whose `predict()`
# method offers no such type, such as `nnet::multinom()`, has a method of its
# own. The family check runs first, so a method here is only ever handed a
# model that fits probabilities.
extract_binary_ps <- function(model, call = rlang::caller_env()) {
  UseMethod("extract_binary_ps")
}

#' @export
extract_binary_ps.default <- function(model, call = rlang::caller_env()) {
  stats::predict(model, type = "response")
}

# The probability of a binary exposure a fitted model predicts for `newdata`,
# the counterpart of `extract_binary_ps()` for rows the model was not read over.
predict_binary_ps <- function(model, newdata) {
  UseMethod("predict_binary_ps")
}

#' @export
predict_binary_ps.default <- function(model, newdata) {
  drop_1d_dim(stats::predict(model, newdata = newdata, type = "response"))
}

# Some classes, such as `mgcv::gam()`, report one value per unit as a
# one-dimensional array. The score classes are built on plain doubles, so the
# dimension is dropped and the unit names it carried are kept as names.
drop_1d_dim <- function(x) {
  if (length(dim(x)) != 1L) {
    return(x)
  }
  stats::setNames(as.vector(x), names(x))
}

# The propensity score a fitted model reports, read according to the exposure it
# is a model of. A binary exposure needs the probability of the exposure, which
# only the binomial families fit; a continuous exposure needs a conditional mean
# with a single spread, which `extract_continuous_ps()` reads from the classes
# that fit one; a categorical exposure needs a probability for every level,
# which `extract_categorical_ps()` reads from the classes that fit one per
# level.
#
# `exposure_levels` carries the levels of the exposure being weighted, so that a
# categorical model fit to some other set of them is reported against the model
# rather than against the shape of what it returns.
#
# `remedy` and `problem` replace the advice and the statement of need in the
# binary family refusal when they are supplied, so that a route that reads a
# probability for some other purpose than weighting, such as bounding it, can
# say what it needed and what works instead. Left `NULL`, the refusal keeps the
# wording written for the weight functions.
extract_model_propensity <- function(
  model,
  exposure_type,
  exposure_levels = NULL,
  remedy = NULL,
  problem = NULL,
  call = rlang::caller_env()
) {
  if (identical(exposure_type, "binary")) {
    family_text <- list(remedy = remedy, problem = problem)
    rlang::exec(
      check_binary_model_family,
      model,
      !!!family_text[!vapply(family_text, is.null, logical(1))],
      call = call
    )

    return(drop_1d_dim(extract_binary_ps(model, call = call)))
  }

  if (identical(exposure_type, "continuous")) {
    return(drop_1d_dim(extract_continuous_ps(model, call = call)$mu))
  }

  extract_categorical_ps(model, exposure_levels, call = call)
}

# Helper function to handle common data frame method pattern
# This encapsulates the logic used across all weight function data.frame methods
#
# The deprecated arguments are resolved here rather than downstream, for the
# same reason as in `prepare_model_weight_args()`: the resolved focal level
# decides which column carries `.propensity`, and mapping it twice would emit
# the deprecation warning twice, so the numeric method receives the mapped
# levels and no deprecated arguments.
handle_data_frame_weight_calculation <- function(
  weight_fn_numeric,
  .propensity,
  .exposure,
  exposure_type,
  valid_exposure_types = c("auto", "binary", "categorical", "continuous"),
  .propensity_col_quo,
  .focal_level = NULL,
  .reference_level = NULL,
  .treated = NULL,
  .untreated = NULL,
  fn_name,
  ...,
  density_supplied = TRUE,
  call = rlang::caller_env(),
  user_env = rlang::caller_env(2)
) {
  # The default is the frame of the data frame method this was called from,
  # which is the frame the generic dispatched into and so the one that names the
  # weight function the user called. A caller may name another frame, and the
  # generics' dots deliver it here rather than to the numeric method, so that
  # the whole route is attributed to the same place. A value that cannot be
  # read as a call is reported against the method rather than against itself.
  check_call_arg(call, error_call = rlang::caller_env())

  # Validate inputs
  if (!is.data.frame(.propensity)) {
    abort(
      "`.propensity` must be a data frame.",
      call = call,
      error_class = "propensity_matrix_type_error"
    )
  }

  # Read before the exposure type is resolved: a frame of predicted classes
  # holds no scores on any route, so there is nothing for the resolution to
  # decide and nothing to announce.
  check_predicted_class_column(.propensity, call = call)

  # Check exposure type
  exposure_type_check <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    valid_exposure_types,
    announce = !be_quiet(),
    call = call
  )

  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    fn_name,
    user_env = user_env
  )
  check_focal_levels(
    focal_params$.focal_level,
    focal_params$.reference_level,
    call = call
  )

  # The resolved type is what the numeric method is handed, not the argument it
  # was resolved from. Resolving it twice makes the same decision twice and
  # announces it twice, once for a call that made one decision.
  if (exposure_type_check == "categorical") {
    # A frame of trimmed or truncated score columns is the matrix it was made
    # from, and takes that matrix's route so its record reaches the weights.
    modified <- frame_as_modified_score_matrix(.propensity, call = call)
    if (!is.null(modified)) {
      return(calculate_weight_from_modified_ps(
        .propensity = modified$scores,
        .exposure = .exposure,
        weight_fn = weight_fn_numeric,
        modification_type = modified$modification_type,
        exposure_type = exposure_type_check,
        .focal_level = focal_params$.focal_level,
        .reference_level = focal_params$.reference_level,
        ...,
        density_supplied = density_supplied,
        call = call
      ))
    }

    # For categorical exposures, pass the whole data frame
    return(weight_fn_numeric(
      .propensity = .propensity,
      .exposure = .exposure,
      exposure_type = exposure_type_check,
      .focal_level = focal_params$.focal_level,
      .reference_level = focal_params$.reference_level,
      call = call,
      ...
    ))
  }

  # For non-categorical exposures, extract single column
  ps_vec <- extract_propensity_from_df(
    .propensity,
    .propensity_col_quo,
    .exposure = .exposure,
    exposure_type = exposure_type_check,
    .focal_level = focal_params$.focal_level,
    .reference_level = focal_params$.reference_level,
    call = call
  )

  # A column keeps the class of the score it holds, so a trimmed, truncated,
  # or calibrated column takes the route that score takes on its own: its
  # record travels to the weights, and it is refused for an exposure it does
  # not describe.
  modification_type <- if (inherits(ps_vec, "ps_trim")) {
    "trim"
  } else if (inherits(ps_vec, "ps_trunc")) {
    "trunc"
  } else if (inherits(ps_vec, "ps_calib")) {
    "calib"
  }

  if (!is.null(modification_type)) {
    return(calculate_weight_from_modified_ps(
      .propensity = ps_vec,
      .exposure = .exposure,
      weight_fn = weight_fn_numeric,
      modification_type = modification_type,
      exposure_type = exposure_type_check,
      .focal_level = focal_params$.focal_level,
      .reference_level = focal_params$.reference_level,
      ...,
      density_supplied = density_supplied,
      call = call
    ))
  }

  # The numeric method is reached by value here, so its own frame deparses as
  # `weight_fn_numeric()`. Hand it the call the route was entered on.
  weight_fn_numeric(
    .propensity = ps_vec,
    .exposure = .exposure,
    exposure_type = exposure_type_check,
    .focal_level = focal_params$.focal_level,
    .reference_level = focal_params$.reference_level,
    call = call,
    ...
  )
}

# Helper functions for extracting information from GLM formulas
# (moved from ipw.R to be shared across the package)
fmla_extract_left_vctr <- function(mod) {
  .data <- mod |>
    model.frame()

  .data[[1]]
}

fmla_extract_left_chr <- function(mod) {
  as.character(formula(mod)[[2]])
}

# Variables a model's left-hand side reads. `fmla_extract_left_chr()` deparses
# the whole expression, so a transformed response such as `log(y)` gives back the
# function name alongside its argument; a rebuild from a supplied data frame needs
# the columns the response is computed from, which is what `all.vars()` gives and
# what the user can actually supply.
fmla_extract_left_vars <- function(mod) {
  all.vars(formula(mod)[[2]])
}

# Evaluate a model's left-hand side against a data frame. A response written as a
# transformation has to be computed rather than looked up by name, and the
# functions and constants it reads resolve from the formula's environment, the
# same way they did when the model was fit.
#
# The formula's environment is the enclosure, so a column absent from `data` is
# taken from there instead of reported. Every caller asserts the columns the
# response reads are present before reaching this, which is what keeps a
# `.data` missing the response from being answered out of the enclosure. That
# ordering is the whole protection and is pinned as such.
#
# `scale()` and friends return a one-column matrix; drop that dimension so the
# result is an ordinary vector. The model-frame route reads its response through
# `fmla_extract_left_vctr()` and keeps the matrix, so the two shapes are not the
# same here; they converge at `ipw_outcome_numeric()`, whose `as.double()`
# flattens either.
fmla_eval_left <- function(mod, data) {
  fmla <- formula(mod)
  left <- eval(fmla[[2]], data, environment(fmla))

  if (is.matrix(left) && ncol(left) == 1L) {
    left <- drop(left)
  }

  left
}

# The exposure a fitted model was fit to. Most classes keep it in their model
# frame, which is what the default method reads; a class that has to rebuild its
# frame from the fitting call, and so cannot when that call is no longer
# reachable, has a method of its own.
extract_model_exposure <- function(model) {
  UseMethod("extract_model_exposure")
}

#' @export
extract_model_exposure.default <- function(model) {
  pad_dropped_rows(model, fmla_extract_left_vctr(model))
}

# A fitted model records only the rows it analyzed, and under
# `na.action = na.exclude` reports everything it predicts back at the length of
# the data it was given, missing where a row was dropped. The exposure is read
# off the recorded side and the scores off the predicted one, so the exposure is
# padded to the same length before anything is computed from the two together.
# The weights are then as long as the data the model was given, missing at
# exactly the rows it dropped, which is what a caller who supplied the exposure
# themselves already gets. `stats::naresid()` pads for `na.exclude` and returns
# everything else unchanged, `na.omit` and a fit with nothing dropped included.
pad_dropped_rows <- function(model, x) {
  stats::naresid(model$na.action, x)
}

# Helper function to handle optional exposure in the model methods
extract_exposure_from_model <- function(
  model,
  .exposure = NULL
) {
  if (is.null(.exposure)) {
    # Extract the exposure from the model's response
    .exposure <- extract_model_exposure(model)
    exposure_name <- fmla_extract_left_chr(model)
    alert_info(
      "Using exposure variable {.val {exposure_name}} from the propensity score model"
    )
  }
  .exposure
}

# Shared preparation for the model methods of the weight functions.
#
# Fitted values report the probability of the level the response's default
# coding treats as focal: the second factor level, or the second sorted value.
# The weight formulas read `.propensity` as the probability of the level
# actually resolved as focal, so naming the other level means the fitted values
# must be inverted before the numeric method sees them.
#
# The deprecated arguments are resolved here rather than downstream. The
# resolved focal level is needed to decide whether to invert, and mapping it
# twice would emit the deprecation warning twice, so the numeric method
# receives the mapped levels and no deprecated arguments.
prepare_model_weight_args <- function(
  model,
  .exposure,
  exposure_type,
  valid_exposure_types,
  .focal_level,
  .reference_level,
  .treated,
  .untreated,
  .sampling_weights = NULL,
  fn_name,
  call = rlang::caller_env(),
  user_env = rlang::caller_env(2)
) {
  .exposure <- extract_exposure_from_model(model, .exposure)
  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    valid_exposure_types,
    announce = !be_quiet(),
    call = call
  )

  # Sampling weights are read against the units the model reports scores for,
  # which under `na.exclude` include the rows it dropped.
  sampling_weights <- check_sampling_weights(
    .sampling_weights,
    .exposure = .exposure,
    call = call
  )

  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    fn_name,
    user_env = user_env
  )
  check_focal_levels(
    focal_params$.focal_level,
    focal_params$.reference_level,
    call = call
  )

  # The levels a categorical model has to report a probability for are the
  # levels of the exposure it is weighting, read the way the categorical path
  # reads them. The other exposure types have no levels to compare.
  exposure_levels <- if (identical(exposure_type, "categorical")) {
    levels(as.factor(.exposure))
  }

  ps_vec <- extract_model_propensity(
    model,
    exposure_type,
    exposure_levels = exposure_levels,
    call = call
  )

  # Read once the model is known to fit the scores the weights need, so that a
  # model of the wrong family is reported as that rather than as a model
  # weighted by something else.
  check_model_sampling_weights(model, sampling_weights, call = call)

  invert <- identical(exposure_type, "binary") &&
    !resolved_focal_is_default(
      .exposure,
      .focal_level = focal_params$.focal_level,
      .reference_level = focal_params$.reference_level
    )

  if (invert) {
    ps_vec <- 1 - ps_vec
  }

  list(
    propensity = ps_vec,
    exposure = .exposure,
    exposure_type = exposure_type,
    focal_level = focal_params$.focal_level,
    reference_level = focal_params$.reference_level,
    sampling_weights = sampling_weights
  )
}

# Shared preparation for the model methods of the propensity score modifiers.
#
# A modifier reads a fitted model the way the weight functions read one, and
# the extraction is the same: the scores come off the fit, and so does the
# exposure when the modification needs one. What differs is that a modifier has
# no exposure type to resolve. Which route a fit takes is a property of the fit
# itself, read by `model_fits_levels()`, so a call that needs no exposure never
# reads one off the model and is not told about an exposure it makes no use of.
#
# `needs_exposure` is what the modification itself requires: trimming to the
# preference scale or to a common range reads the exposure, trimming a matrix of
# scores reads it to hold the columns against the levels, and calibration always
# does, while a tilt and a trimming to a fixed threshold read none. A named focal
# level requires it too, because the fitted values report the probability of the
# level the response's default coding treats as focal, so naming the other level
# means inverting them, exactly as `prepare_model_weight_args()` does.
#
# `remedy` and `problem` are handed to the binary family refusal, so that a
# modifier refusing a model of a conditional mean can say what it needed the
# probability for and name the routes that work for a dose.
prepare_model_ps <- function(
  model,
  .exposure = NULL,
  needs_exposure = FALSE,
  .focal_level = NULL,
  .reference_level = NULL,
  .treated = NULL,
  .untreated = NULL,
  fn_name,
  remedy = NULL,
  problem = NULL,
  call = rlang::caller_env(),
  user_env = rlang::caller_env(2)
) {
  # The deprecated arguments are resolved here rather than downstream, for the
  # same reason as in `prepare_model_weight_args()`: the resolved focal level
  # decides whether the fitted values are inverted, and mapping it twice would
  # emit the deprecation warning twice, so the route below receives the mapped
  # levels and no deprecated arguments.
  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    fn_name,
    user_env = user_env
  )
  check_focal_levels(
    focal_params$.focal_level,
    focal_params$.reference_level,
    call = call
  )

  if (model_fits_levels(model)) {
    # The levels a categorical model has to report a probability for are the
    # levels of the exposure being modified, read the way the categorical path
    # reads them. A modification that reads no exposure has nothing to hold the
    # columns against, and recovering one anyway would announce a reading that
    # never happened, so the levels are taken off the fit, which records them.
    if (needs_exposure || !is.null(.exposure)) {
      .exposure <- extract_exposure_from_model(model, .exposure)
      exposure_levels <- levels(as.factor(.exposure))
    } else {
      exposure_levels <- model_levels(model)
    }

    return(list(
      propensity = extract_model_propensity(
        model,
        "categorical",
        exposure_levels = exposure_levels,
        call = call
      ),
      exposure = .exposure,
      exposure_type = "categorical",
      focal_level = focal_params$.focal_level,
      reference_level = focal_params$.reference_level
    ))
  }

  # Read before the exposure, so that a fit whose scores cannot be read at all
  # is reported as such rather than after an announcement about an exposure
  # nothing goes on to use.
  ps_vec <- extract_model_propensity(
    model,
    "binary",
    remedy = remedy,
    problem = problem,
    call = call
  )

  focal_named <- !is.null(focal_params$.focal_level) ||
    !is.null(focal_params$.reference_level)

  if (needs_exposure || focal_named) {
    .exposure <- extract_exposure_from_model(model, .exposure)
  }

  invert <- !is.null(.exposure) &&
    !resolved_focal_is_default(
      .exposure,
      .focal_level = focal_params$.focal_level,
      .reference_level = focal_params$.reference_level
    )

  if (invert) {
    ps_vec <- 1 - ps_vec
  }

  list(
    propensity = ps_vec,
    exposure = .exposure,
    exposure_type = "binary",
    focal_level = focal_params$.focal_level,
    reference_level = focal_params$.reference_level,
    focal_inverted = invert
  )
}
