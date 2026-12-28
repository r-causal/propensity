# The conditional density family for continuous-exposure weights. A
# specification records the family, the parameters that identify it, and, for
# every family but the kernel, the function that evaluates it. The kernel has no
# function until the residuals it is fit on are known, so it carries its
# `stats::density()` controls and is fit by `density_eval()`.

# The bandwidth selectors `stats::density()` accepts by name.
density_bw_rules <- c("nrd0", "nrd", "ucv", "bcv", "SJ", "SJ-ste", "SJ-dpi")

# The kernels `stats::density()` accepts, read from the function itself so that
# the two stay in step.
density_kernels <- function() {
  eval(formals(stats::density.default)$kernel)
}

new_density_spec <- function(
  family,
  params = list(),
  fn = NULL,
  sigma_method = NULL
) {
  spec <- list(family = family, params = params, fn = fn)

  # How the spread of the standardized residuals is estimated is not a parameter
  # of the density: `t(df = 4)` is the same density however its scale was
  # arrived at. It sits beside the parameters, and only for a family that offers
  # a choice, so a family with one estimator carries no field saying which.
  if (!is.null(sigma_method)) {
    spec$sigma_method <- sigma_method
  }

  structure(spec, class = "propensity_density")
}

#' Density specifications for continuous exposures
#'
#' @description
#' Weights for a continuous exposure are built from the conditional density of
#' the exposure given the covariates, the generalized propensity score, and by
#' default from the marginal density of the exposure as well. A density
#' specification names the family those densities are read in. Each family is
#' written on a standardized scale rather than on the scale of the exposure: the
#' conditional density is evaluated at the standardized residual
#' \eqn{z_i = (A_i - \mu_i) / \sigma}, where \eqn{A_i} is the observed
#' exposure, \eqn{\mu_i} its fitted conditional mean, and \eqn{\sigma} the
#' residual scale. The default marginal numerator instead standardizes the
#' observed exposure by its own mean and scale; see **Continuous exposures** in
#' [wt_ate()].
#'
#' Each constructor returns a specification to pass to the `.density` argument
#' of [wt_ate()], [wt_cens()], or [ps_trim()]. Those arguments also accept the
#' strings `"normal"`, `"laplace"`, and `"kernel"`, which stand for
#' `dens_normal()`, `dens_laplace()`, and `dens_kernel()` with their default
#' arguments, and a bare function, which is wrapped with `dens_fn()`. Any
#' function of at least one argument is accepted: the standardized values are
#' passed as its first argument, and nothing is passed to the others.
#'
#' * `dens_normal()` specifies the standard normal density, the default.
#' * `dens_laplace()` specifies the standard Laplace density,
#'   \eqn{\exp(-|z|) / 2}, which has heavier tails than the normal. By default
#'   its scale is estimated by maximum likelihood, which for the Laplace is the
#'   mean absolute residual; `sigma_method = "rms"` uses the root mean square
#'   of the residuals instead.
#' * `dens_t()` specifies Student's t density with `df` degrees of freedom.
#'   Smaller values of `df` give heavier tails. By default its scale is
#'   estimated by maximum likelihood; `sigma_method = "rms"` uses the root mean
#'   square of the residuals instead.
#' * `dens_kernel()` specifies a kernel density estimate of the standardized
#'   residuals, fit with [stats::density()] and interpolated at each
#'   observation. It assumes no parametric family. The estimate is computed by
#'   binning the residuals on a grid whose range depends on the residuals and
#'   interpolating linearly between the grid points, so it is not a smooth
#'   function of the model's parameters even at a fixed numeric `bw`, and a
#'   bandwidth chosen by rule depends on the residuals as well. [ipw()]
#'   therefore refuses weights built from it with an error of class
#'   `propensity_ipw_se_method_unavailable_error`. To put an interval around
#'   such an estimate, bootstrap the whole procedure: refit the exposure model,
#'   rebuild the weights, and refit the outcome model in each resample.
#' * `dens_fn()` specifies a density you write yourself. The function is called
#'   with a vector of standardized values as its first argument and must return
#'   one non-negative, finite density value for each of them, not all of them
#'   zero.
#'
#' @param df Degrees of freedom for Student's t, a single positive, finite
#'   number.
#' @param sigma_method How the scale of the conditional density is estimated
#'   from the residuals of the exposure model. `"mle"`, the default, estimates
#'   it by maximum likelihood under the family itself. `"rms"` uses the root
#'   mean square of the residuals. See **The scale of the conditional density**
#'   below.
#' @param bw The bandwidth passed to [stats::density()]: a single positive
#'   number, or the name of one of its selection rules
#'   (`"nrd0"`, `"nrd"`, `"ucv"`, `"bcv"`, `"SJ"`, `"SJ-ste"`, or `"SJ-dpi"`).
#'   A number is a bandwidth on the standardized scale the kernel is fit on.
#' @param adjust A single positive number that multiplies the bandwidth, as in
#'   [stats::density()]. Values greater than 1 smooth the estimate more.
#' @param kernel The smoothing kernel, one of the kernels [stats::density()]
#'   accepts.
#' @param n A whole number of at least 2: the number of grid points at which
#'   [stats::density()] evaluates the estimate. The estimate is interpolated
#'   linearly between them, so a larger `n` gives a finer interpolation; it
#'   does not change how much the estimate is smoothed.
#' @param f A function whose first argument is a vector of standardized values,
#'   returning one non-negative, finite density value for each of them.
#'
#' @return A density specification of class `propensity_density`, a list with
#'   the elements:
#'   * `family`: the name of the family, one of `"normal"`, `"laplace"`, `"t"`,
#'     `"kernel"`, or `"function"`.
#'   * `params`: a list of the parameters that identify the family, empty for a
#'     family that takes none.
#'   * `fn`: the function that evaluates the density, or `NULL` for
#'     `dens_kernel()`, whose density is fit when the residuals are known.
#'   * `sigma_method`: the scale estimator, present only for `dens_t()` and
#'     `dens_laplace()`.
#'
#' @section The scale of the conditional density:
#'
#' The conditional density is evaluated at residuals standardized by a scale
#' \eqn{\sigma}, which is estimated from the residuals of the exposure model
#' unless `.sigma` supplies it. A family with no scale estimator of its own
#' uses the root mean square of those residuals,
#' \eqn{\sqrt{\mathrm{mean}(r_i^2)}}, which is the maximum likelihood estimate
#' of the scale of a normal density centered at the fitted means.
#'
#' For the Laplace and Student's t families the root mean square is not the
#' maximum likelihood estimate of the scale. The Laplace density, and a t
#' density with more than two degrees of freedom, has a standard deviation
#' larger than its scale parameter, and a t density with two or fewer degrees of
#' freedom has no finite variance at all. The root mean square is also pulled
#' upward by the large residuals that a heavy tail produces, which are the
#' residuals these families are chosen to accommodate.
#'
#' Both `dens_laplace()` and `dens_t()` therefore use `sigma_method = "mle"` by
#' default, which estimates the scale parameter by maximum likelihood under the
#' family itself. For `dens_laplace()` the estimate is the mean absolute
#' residual. For `dens_t()` it is the root of
#' \eqn{\sum_i \left[(\nu + 1) r_i^2 / (\nu \sigma^2 + r_i^2)\right] = n},
#' where \eqn{r_i} is the residual of observation \eqn{i}, \eqn{\nu} is `df`,
#' and \eqn{n} is the number of residuals. Each residual contributes a bounded
#' term to that sum, so a residual far out in the tail moves the estimate less
#' than it moves the root mean square. As `df` grows, the t density approaches
#' the normal and its maximum likelihood scale approaches the root mean square.
#' When so many residuals are exactly zero that the likelihood has no maximum at
#' a positive scale, which takes a share of at least \eqn{\nu / (\nu + 1)} of
#' them, the estimate is refused with an error of class
#' `propensity_density_error`; use `sigma_method = "rms"` or supply `.sigma`
#' instead.
#'
#' `dens_normal()`, `dens_kernel()`, and `dens_fn()` take no `sigma_method` and
#' always use the root mean square. For the normal it is already the maximum
#' likelihood estimate. A density you write yourself names no family an
#' estimator could be derived from. A kernel is fit to the standardized
#' residuals and divided by the same scale. Under one of the bandwidth selection
#' rules the bandwidth scales with the residuals, so the scale cancels up to the
#' grid the estimate is interpolated on; a numeric `bw` is a bandwidth on the
#' standardized scale, and there the scale does change the estimate.
#'
#' The same estimator is used for the default marginal numerator. The marginal
#' density is read at the mean of the exposure and at the scale the same
#' estimator gives for the exposure's deviations from that mean, so the marginal
#' scale and the conditional scale are estimated the same way from different
#' quantities, and generally differ in value. A scale estimated by maximum
#' likelihood is recorded by [density_meta()] as `sigma = "mle"`, and [ipw()]
#' estimates it alongside the exposure model's coefficients, solving the
#' equation it is the root of as part of its stacked system so that the standard
#' errors account for it. A `.sigma` you supply replaces the estimate, so it
#' cannot be combined with `sigma_method = "mle"`.
#'
#' @examples
#' dens_normal()
#'
#' # Student's t with four degrees of freedom
#' dens_t(df = 4)
#'
#' # The scale estimator is recorded beside the parameters: maximum likelihood
#' # by default, or the root mean square of the residuals
#' dens_t(df = 4)$sigma_method
#' dens_t(df = 4, sigma_method = "rms")$sigma_method
#' dens_laplace(sigma_method = "rms")$sigma_method
#'
#' # A kernel estimate smoothed more than the default bandwidth rule
#' dens_kernel(adjust = 1.5)
#'
#' # A density you write yourself
#' dens_fn(function(z) stats::dt(z, df = 4))
#'
#' @name dens_normal
#' @export
dens_normal <- function() {
  new_density_spec("normal", fn = function(z) stats::dnorm(z))
}

#' @rdname dens_normal
#' @export
dens_laplace <- function(sigma_method = c("mle", "rms")) {
  sigma_method <- rlang::arg_match(sigma_method)

  new_density_spec(
    "laplace",
    fn = function(z) exp(-abs(z)) / 2,
    sigma_method = sigma_method
  )
}

#' @rdname dens_normal
#' @export
dens_t <- function(df, sigma_method = c("mle", "rms")) {
  check_density_number(df, "df")
  sigma_method <- rlang::arg_match(sigma_method)
  force(df)

  new_density_spec(
    "t",
    params = list(df = df),
    fn = function(z) stats::dt(z, df = df),
    sigma_method = sigma_method
  )
}

#' @rdname dens_normal
#' @export
dens_kernel <- function(
  bw = "nrd0",
  adjust = 1,
  kernel = "gaussian",
  n = 512
) {
  bw <- check_density_bw(bw)
  check_density_number(adjust, "adjust")
  kernel <- rlang::arg_match0(kernel, density_kernels(), arg_nm = "kernel")
  check_density_n(n)

  new_density_spec(
    "kernel",
    params = list(bw = bw, adjust = adjust, kernel = kernel, n = n)
  )
}

#' @rdname dens_normal
#' @export
dens_fn <- function(f) {
  check_density_fn(f, arg = "f")

  new_density_spec("function", fn = f)
}

#' @export
format.propensity_density <- function(x, ...) {
  if (length(x$params) == 0) {
    return(x$family)
  }

  arguments <- paste0(
    names(x$params),
    " = ",
    vapply(x$params, format_density_param, character(1))
  )

  paste0(x$family, "(", paste(arguments, collapse = ", "), ")")
}

#' @export
print.propensity_density <- function(x, ...) {
  cat("<density: ", format(x), ">\n", sep = "")

  invisible(x)
}

# Two specifications describe the same density when they name the same family
# with the same parameters. The function is left out of the comparison for the
# families that build one: each constructor writes a fresh closure, so two
# specifications built the same way in two calls hold functions that evaluate
# alike and are not `identical()`. A density the user wrote has no parameters to
# be told apart by, and the function on it is the object the user supplied
# rather than one a constructor built, so there it is the comparison.
density_specs_agree <- function(x, y) {
  if (
    !identical(x$family, y$family) ||
      !identical(x$params, y$params) ||
      !identical(x$sigma_method, y$sigma_method)
  ) {
    return(FALSE)
  }

  !identical(x$family, "function") || identical(x$fn, y$fn)
}

# A parameter reads back the way it was written: a rule or kernel name in
# quotes, a number bare.
format_density_param <- function(value) {
  if (is.character(value)) {
    encodeString(value, quote = "\"")
  } else {
    format(value)
  }
}

# Coerce whatever the user supplied to `.density` into a specification. A
# specification is handed back as it came, so the object the user built is the
# object that is recorded.
as_density_spec <- function(
  x,
  arg = ".density",
  call = rlang::caller_env()
) {
  if (inherits(x, "propensity_density")) {
    return(x)
  }

  if (is.character(x)) {
    # Checked ahead of the match, which describes a longer vector in terms of
    # its own argument rather than the one the user wrote.
    if (length(x) != 1) {
      abort(
        c(
          "{.arg {arg}} must be a single string.",
          x = "It has length {length(x)}.",
          i = "Supply {.val normal}, {.val laplace}, or {.val kernel}."
        ),
        error_class = "propensity_density_error",
        call = call
      )
    }

    family <- rlang::arg_match0(
      x,
      c("normal", "laplace", "kernel"),
      arg_nm = arg,
      error_call = call
    )

    return(switch(
      family,
      normal = dens_normal(),
      laplace = dens_laplace(),
      kernel = dens_kernel()
    ))
  }

  if (is.function(x)) {
    # Checked here as well as in `dens_fn()` so that the refusal names the
    # argument the user wrote rather than the constructor it routes through.
    check_density_fn(x, arg = arg, call = call)

    return(dens_fn(x))
  }

  abort(
    c(
      "{.arg {arg}} must be a density specification, a function, or a string.",
      x = "It has class {.cls {class(x)}}.",
      i = "Supply {.val normal}, {.val laplace}, or {.val kernel}, one of
           {.fun dens_normal}, {.fun dens_laplace}, {.fun dens_t},
           {.fun dens_kernel}, or {.fun dens_fn}, or a function of the
           standardized residual."
    ),
    error_class = "propensity_density_error",
    call = call
  )
}

# A density other than the default describes a continuous exposure and has
# nothing to say about any other kind, so it is refused there the way
# `check_sigma()` refuses a spread. The default is accepted for every type and
# ignored outside the continuous route, so that a caller who writes out the
# family they were getting anyway is not refused for saying so.
check_density_arg <- function(
  spec,
  exposure_type,
  call = rlang::caller_env()
) {
  if (
    identical(exposure_type, "continuous") || identical(spec$family, "normal")
  ) {
    return(invisible(NULL))
  }

  abort(
    c(
      "{.arg .density} applies only to continuous exposures.",
      x = "{.arg .exposure} is being treated as {exposure_type}.",
      i = "{.arg .density} chooses the family of the conditional density a
           continuous exposure's weights are a ratio of. A {exposure_type}
           exposure has a probability rather than a density, so leave
           {.arg .density} unset for one."
    ),
    error_class = "propensity_density_error",
    call = call
  )
}

# What a numerator has to be able to be. The default is accepted for every
# exposure type and ignored outside the continuous route, so a caller who writes
# out the numerator the weights were getting anyway is not refused for saying
# so. An integrated numerator marginalizes the conditional density a continuous
# exposure's weights divide by, and each of the settings refused below leaves it
# with no such density to marginalize.
check_numerator <- function(
  numerator,
  exposure_type,
  stabilize,
  stabilization_score,
  .sigma,
  numerator_model = NULL,
  call = rlang::caller_env()
) {
  if (!identical(numerator, "integrated")) {
    return(invisible(NULL))
  }

  if (!identical(exposure_type, "continuous")) {
    abort(
      c(
        "{.arg numerator} = {.val integrated} applies only to continuous
         exposures.",
        x = "{.arg .exposure} is being treated as {exposure_type}.",
        i = "An integrated numerator averages the conditional density of a
             continuous exposure over the units. A {exposure_type} exposure has
             a probability rather than a density, so leave {.arg numerator}
             unset for one."
      ),
      error_class = "propensity_numerator_error",
      call = call
    )
  }

  if (!is.null(numerator_model)) {
    abort(
      c(
        "{.arg numerator} = {.val integrated} cannot be used with a model
         supplied to {.arg stabilize}.",
        x = "A model you supply estimates the numerator of the weights itself.",
        i = "Set {.code stabilize = TRUE} to stabilize on the marginalized
             conditional density, or leave {.arg numerator} unset to keep the
             numerator the model estimates."
      ),
      error_class = "propensity_numerator_error",
      call = call
    )
  }

  if (!isTRUE(stabilize)) {
    abort(
      c(
        "{.arg numerator} = {.val integrated} needs stabilized weights.",
        x = "{.arg stabilize} is {.code FALSE}, so the weights carry no
             numerator at all.",
        i = "Set {.code stabilize = TRUE} to stabilize the weights on the
             marginalized conditional density, or leave {.arg numerator} unset."
      ),
      error_class = "propensity_numerator_error",
      call = call
    )
  }

  if (!is.null(stabilization_score)) {
    abort(
      c(
        "{.arg numerator} = {.val integrated} cannot be used with
         {.arg stabilization_score}.",
        x = "A score you supply is itself the numerator of the weights.",
        i = "Drop {.arg stabilization_score} to stabilize on the marginalized
             conditional density, or leave {.arg numerator} unset to keep the
             numerator you wrote."
      ),
      error_class = "propensity_numerator_error",
      call = call
    )
  }

  if (!is.null(.sigma)) {
    abort(
      c(
        "{.arg numerator} = {.val integrated} cannot be used with
         {.arg .sigma}.",
        x = "The marginalization reads the conditional density the propensity
             model estimated at every unit's fitted mean, and {.arg .sigma}
             replaces the spread of that density with one of your own.",
        i = "Leave {.arg .sigma} unset to spread the conditional density by the
             estimator its family asks for, or use {.arg numerator} =
             {.val marginal}, which takes a spread you supply."
      ),
      error_class = "propensity_numerator_error",
      call = call
    )
  }

  invisible(NULL)
}

# What a fitted numerator model has to be able to be. The model estimates the
# numerator of the weights given whatever it reads: the conditional density of
# a dose, the conditional probability of a binary exposure, or the probability
# of the level each unit took when the exposure has more than two of them. The
# weights it stabilizes are the ratio of that quantity to the one the propensity
# score model estimates, so every requirement here is a requirement of that
# ratio.
#
# The checks below run in a deliberate order. Two numerators supplied at once is
# a contradiction about what the weights are being divided by whatever the
# exposure is, so it is reported before the exposure type decides anything else,
# and the case weights a fit was made under are read on the same terms.
check_numerator_model <- function(
  numerator_model,
  exposure_type,
  n,
  stabilization_score,
  sampling_weights = NULL,
  call = rlang::caller_env()
) {
  if (is.null(numerator_model)) {
    return(invisible(NULL))
  }

  if (!is.null(stabilization_score)) {
    abort(
      c(
        "A model supplied to {.arg stabilize} cannot be used with
         {.arg stabilization_score}.",
        x = "A score you supply is itself the numerator of the weights, and the
             model estimates a second one.",
        i = "Drop {.arg stabilization_score} to stabilize on the density the
             model estimates, or set {.code stabilize = TRUE} to keep the
             numerator you wrote."
      ),
      error_class = "propensity_numerator_error",
      call = call
    )
  }

  # Prior case weights, refused for every exposure type the model route serves.
  # The numerator is a quantity in the sample the weights are being built for,
  # and a fit made under case weights reports it for a reweighted one. The
  # weights also record the model rather than the numbers it evaluated to, so
  # that `ipw()` can rebuild the numerator at every value of theta, and the
  # equations stacked for that are the model's unweighted score, which a
  # weighted fit is not at the root of. `ipw()` refuses such a fit again where
  # it stacks it, for weights built by hand or by an older version, but a caller
  # who builds the weights here is told in the call that supplied the model.
  # With sampling weights the rule is a different one, read at the end once the
  # model is known to describe these observations.
  numerator_weights <- ipw_model_prior_weights(numerator_model)
  if (
    is.null(sampling_weights) &&
      !is.null(numerator_weights) &&
      !all(numerator_weights == 1)
  ) {
    abort(
      c(
        "A model supplied to {.arg stabilize} cannot be fit with case weights.",
        x = "It was fit with non-unit {.arg weights}, so what it estimates is
             the numerator in a reweighted sample rather than in this one.",
        i = "Refit the model without {.arg weights} and stabilize on that fit."
      ),
      error_class = "propensity_numerator_error",
      call = call
    )
  }

  # The numerator model is held to the class the propensity score model of the
  # same exposure is held to, and by the same check, read from the other side
  # of the ratio: a dose's numerator is a density around a conditional mean
  # with one spread, a binary exposure's numerator is the probability of the
  # level each unit took, and a categorical exposure's is that probability read
  # across every level. A model of the wrong exposure's numerator is therefore
  # reported as the wrong model for the ratio rather than as a model where none
  # is taken, which is what it is.
  if (identical(exposure_type, "categorical")) {
    check_categorical_model_family(
      numerator_model,
      arg = "stabilize",
      remedy = "The numerator is the fitted probability of the level each unit
                took, so fit it with {.fun nnet::multinom} of the exposure on
                the terms you are stabilizing over.",
      call = call
    )
  } else {
    check_numerator_model_not_multinom(numerator_model, exposure_type, call)

    if (identical(exposure_type, "binary")) {
      check_binary_model_family(
        numerator_model,
        arg = "stabilize",
        remedy = "The numerator is the fitted probability of the level each
                  unit took, so refit it with
                  {.code stats::glm(family = stats::binomial())}.",
        call = call
      )
    } else {
      check_continuous_model_family(
        numerator_model,
        arg = "stabilize",
        remedy = "The numerator is a density read at the model's fitted mean
                  and the spread of its residuals, so refit it with
                  {.fun stats::lm} or
                  {.code stats::glm(family = gaussian())}.",
        call = call
      )
    }
  }

  # A multinomial fit reports a row of probabilities for each unit and a column
  # for each level, so what is counted against the observations there is its
  # rows. Every other numerator model fits one value per unit.
  fitted <- stats::fitted(numerator_model)
  n_fitted <- if (identical(exposure_type, "categorical")) {
    nrow(fitted)
  } else {
    length(as.numeric(fitted))
  }

  if (!identical(as.integer(n_fitted), as.integer(n))) {
    abort(
      c(
        "The model supplied to {.arg stabilize} must have one fitted value for
         each observation.",
        x = "It has {n_fitted} fitted value{?s} and {.arg .exposure} has
             {n} observation{?s}.",
        i = "Fit the numerator model on the data the weights are being built
             for."
      ),
      error_class = "propensity_length_error",
      call = call
    )
  }

  # Sampling weights change which sample the numerator is a quantity in. With
  # them, the weights describe the population the sample stands for, and a
  # numerator fit with the sampling weights as its case weights, or with
  # weights proportional to them, estimates the numerator there. An unweighted
  # fit is accepted as well, the same way an unweighted propensity score model
  # is. Any other case weights describe some third population and are refused.
  # They are read only after the length check above, so a fit to other rows is
  # reported as that rather than as case weights that disagree. A robust fit
  # whose weights are the sampling weights must also have read them as case
  # weights, as a robust propensity score model must.
  if (!is.null(sampling_weights)) {
    if (!model_prior_weights_match(numerator_model, sampling_weights)) {
      abort(
        c(
          "A model supplied to {.arg stabilize} must be fit with
           {.arg .sampling_weights} as its case weights, or without case
           weights.",
          x = "It was fit with {.arg weights} that are not proportional to
               {.arg .sampling_weights}, so what it estimates is the numerator
               in another population.",
          i = "Refit the model with {.code weights} set to the sampling
               weights, and stabilize on that fit."
        ),
        error_class = c(
          "propensity_sampling_weights_model_error",
          "propensity_sampling_weights_error",
          "propensity_numerator_error"
        ),
        call = call
      )
    }

    check_model_rlm_case_weights(numerator_model, numerator = TRUE, call = call)
  }

  invisible(NULL)
}

# A `multinom` supplied where a binary or a continuous exposure's numerator
# goes. It is refused here rather than by the family check each of those types
# runs, which would read a two-level fit as a binary probability and pass it:
# what the binary route does with a numerator model afterwards is read off the
# model's own response and its family link, and what the continuous route does
# is read off the residuals around a conditional mean, none of which a
# `multinom` carries.
check_numerator_model_not_multinom <- function(
  numerator_model,
  exposure_type,
  call = rlang::caller_env()
) {
  if (!inherits(numerator_model, "multinom")) {
    return(invisible(NULL))
  }

  remedy <- if (identical(exposure_type, "binary")) {
    "The numerator is the fitted probability of the level each unit took, so
     refit it with {.code stats::glm(family = stats::binomial())}."
  } else {
    "The numerator is a density read at the model's fitted mean and the spread
     of its residuals, so refit it with {.fun stats::lm}."
  }

  abort(
    c(
      "A model supplied to {.arg stabilize} must estimate the numerator of the
       exposure being weighted.",
      x = "{.arg stabilize} is {.cls {class(numerator_model)[[1]]}}, which fits
           a probability for every level of the exposure it was fit to, and
           {.arg .exposure} is being treated as {exposure_type}.",
      i = remedy
    ),
    error_class = "propensity_model_family_error",
    call = call
  )
}

# What the numerator model contributes to the ratio: the conditional mean it
# fits for each unit and the spread of its residuals around them, taken about
# zero rather than about their mean because the fitted mean is what the ratio
# reads the density at. The spread is read by the estimator the family asks
# for, which is the estimator the conditional density was spread by, so both
# densities of the ratio are spread by one estimator applied to each model's
# own residuals and are densities of the same width.
#
# `weights` are sampling weights, one per unit, or `NULL` for none. The spread
# is then the one the residuals have in the population the sample stands for,
# whether the model was fit with the sampling weights or without them: the fit
# decides the conditional mean, and the population decides the spread around
# it. Under `na.action = na.exclude` the residuals are padded to every unit, so
# they line up with the sampling weights.
numerator_model_moments <- function(
  numerator_model,
  density,
  weights = NULL,
  call = rlang::caller_env()
) {
  mu <- as.numeric(stats::fitted(numerator_model))
  residuals <- as.numeric(stats::residuals(numerator_model, type = "response"))

  list(
    mu = mu,
    sigma = density_scale_estimate(
      residuals,
      density,
      weights = weights,
      call = call
    )
  )
}

# What a binary exposure's numerator model contributes to the ratio: the fitted
# probability of the level each unit actually took, which is P(Z = z_i | V_i)
# for the modifiers V the model reads.
#
# It is read against the model's own response rather than against the exposure
# the weights are being built for, because the two can be coded against
# different levels: `.focal_level` recodes the exposure so the focal level is
# 1, while the model's fitted values are the probability of whichever level its
# own response codes as a success. Reading both sides in the model's coding
# leaves the numerator the same quantity under either labelling, since
# `y p + (1 - y)(1 - p)` is unchanged when `y` and `p` are both complemented.
numerator_model_probability <- function(numerator_model) {
  p <- as.numeric(stats::fitted(numerator_model))
  y <- numerator_model[["y"]]

  # A `glm()` fit with `y = FALSE` keeps no response, so it is read back out of
  # the model frame and coded the way a binomial fit codes it: the first level
  # of a factor is the failure and every other level the success.
  if (is.null(y)) {
    y <- ipw_outcome_numeric(
      stats::model.response(stats::model.frame(numerator_model))
    )
  }

  # Under `na.action = na.exclude` the fitted values are padded to every unit
  # the model was given, missing at the rows it dropped, while the response
  # holds only the rows it kept. The response is padded the same way, so that
  # each unit's numerator is read from its own fitted value and its own level.
  y <- pad_dropped_rows(numerator_model, as.numeric(y))

  y * p + (1 - y) * (1 - p)
}

# An infinite exposure or fitted value, refused where it arrives. A missing
# value is a unit with nothing to weight and leaves that unit's weight missing,
# which is a local answer to a local gap. An infinite one is not local: the
# pooled spread computed from it is infinite, so every weight comes back
# missing however few units carry the infinity, and under a kernel the
# residuals it leaves are reported as residuals that do not vary, which they
# do. Neither report names the value that caused it, so the value is named
# here, before anything is computed from it.
check_continuous_finite <- function(x, arg, call = rlang::caller_env()) {
  unusable <- !is.na(x) & !is.finite(x)

  if (!any(unusable)) {
    return(invisible(NULL))
  }

  abort(
    c(
      "Weights for a continuous exposure cannot be computed from an infinite
       value.",
      x = "{sum(unusable)} value{?s} of {.arg {arg}} {?is/are} infinite.",
      i = "An infinite value leaves the spread of the conditional density
           infinite, so every weight is missing rather than that unit's alone.
           Drop those observations before weighting."
    ),
    error_class = "propensity_density_error",
    call = call
  )
}

# The spread of the conditional density: the one the caller supplied, or the one
# the residuals leave under the family that reads them. The supplied spread and
# the estimator are the whole of the resolution, so nothing here can answer a
# different question from the estimator every other reader of the spread comes
# through.
#
# `weights` are sampling weights, one per unit, and are read only by the
# estimator: a spread the caller supplied is used as given.
continuous_sigma <- function(
  exposure,
  mu,
  .sigma = NULL,
  density = NULL,
  weights = NULL,
  call = rlang::caller_env()
) {
  if (!is.null(.sigma)) {
    return(.sigma)
  }

  density_scale_estimate(exposure - mu, density, weights = weights, call = call)
}

# The spread a density is read at, estimated from the residuals it is read
# against: the uncentered root mean square unless the density asks to be fit
# under itself, and then that family's own estimator. The root mean square is
# uncentered because the residuals of a fitted model already average to zero,
# and because the estimating equation `ipw()` solves for the same quantity is
# the uncentered moment.
#
# Every spread estimated from residuals comes through here, the conditional
# density's and the marginal one's alike, so the two halves of a ratio cannot be
# spread by different estimators. What is asked is what the density asked for
# rather than what family it names: a family with an estimator of its own that
# was asked for the root mean square is spread by the root mean square on both
# halves.
#
# `weights` are sampling weights, one per residual, or `NULL` for none. With
# them each residual counts for the units of the population it stands for, so
# every estimator is the root of its estimating equation in
# `density_scale_row()` once each unit's row is multiplied by its sampling
# weight: the root mean square is `sqrt(sum(s r^2) / sum(s))`, the Laplace scale
# `sum(s |r|) / sum(s)`, and the t scale the root of the weighted score. A
# residual that is missing takes no part, and neither does its weight.
density_scale_estimate <- function(
  residuals,
  density,
  weights = NULL,
  call = rlang::caller_env()
) {
  if (!density_sigma_is_mle(density)) {
    return(sqrt(sampling_weighted_mean(residuals^2, weights)))
  }

  switch(
    density$family,
    t = t_sigma_mle(
      residuals,
      density$params$df,
      weights = weights,
      call = call
    ),
    laplace = laplace_sigma_mle(residuals, weights = weights),
    abort_no_scale_estimator(density, call = call)
  )
}

# The mean of the values that are there, each counting for its sampling weight
# when there are sampling weights. Without them it is the plain mean, computed
# exactly as it always was, so a caller that passes none reads the number it
# read before sampling weights existed.
#
# A unit of sampling weight zero stands for no one, so it is set aside before
# the mean rather than multiplied by its weight: a value of it can be infinite,
# such as the square of a residual far out in the tail, and zero times an
# infinite value is undefined. This is the rule the t scale's estimator follows.
# The units that remain are then read as unweighted units when their weights
# are all equal, so that sampling weights of one, or of any one constant,
# reproduce the unweighted mean exactly rather than to rounding.
sampling_weighted_mean <- function(x, weights = NULL) {
  if (is.null(weights)) {
    return(mean(x, na.rm = TRUE))
  }

  sampled <- weights != 0
  weights <- equal_weights_as_none(weights[sampled])
  if (is.null(weights)) {
    return(mean(x[sampled], na.rm = TRUE))
  }

  stats::weighted.mean(x[sampled], weights, na.rm = TRUE)
}

# Weights that are all equal weight every unit alike, which is no weighting at
# all, so they are returned as none. Every estimator that takes sampling weights
# reads `NULL` as the unweighted estimator it was before sampling weights
# existed.
equal_weights_as_none <- function(weights) {
  if (length(weights) == 0 || all(weights == weights[[1]])) {
    return(NULL)
  }

  weights
}

# The moments the marginal density of a continuous exposure is read at: the
# exposure's mean and the spread around it, read by the estimator the family
# asks for, which is the estimator the conditional density is spread by. With
# sampling weights both are the population's, and both are the roots of the
# marginal rows of the stacked system once each row is multiplied by the unit's
# sampling weight: `sum(s (a - mu_a)) = 0` and the scale row of `a - mu_a`.
# `exposure` holds the units the marginal density is read over, with `weights`
# lined up with them.
continuous_marginal_moments <- function(
  exposure,
  density,
  weights = NULL,
  call = rlang::caller_env()
) {
  mu <- sampling_weighted_mean(exposure, weights)

  list(
    mu = mu,
    sigma = density_scale_estimate(
      exposure - mu,
      density,
      weights = weights,
      call = call
    )
  )
}

# The maximum likelihood scale of a Laplace density fit to the residuals that
# are there, which is their mean absolute value in closed form, so it needs
# neither a search nor a refusal. It is zero only where every residual is zero,
# which is where the root mean square is zero too, so the two estimators agree
# on the degenerate case. With sampling weights it is the weighted mean
# absolute value, the maximum of the likelihood in which each residual counts
# for its sampling weight.
laplace_sigma_mle <- function(residuals, weights = NULL) {
  sampling_weighted_mean(abs(residuals), weights)
}

# A specification that asks to be fit under itself while naming a family with no
# estimator of its own. Only `dens_t()` and `dens_laplace()` take
# `sigma_method`, so nothing a user writes reaches this; a specification built
# by hand does, and it is refused rather than spread by nothing, which would
# leave every weight missing and the stacked system solving an equation no
# weight was built at.
abort_no_scale_estimator <- function(density, call = rlang::caller_env()) {
  family <- density$family

  abort(
    c(
      "The scale of a {.val {family}} density cannot be estimated by maximum
       likelihood.",
      x = "{.code sigma_method = \"mle\"} asks for an estimator this package
           has only for {.fun dens_t} and {.fun dens_laplace}.",
      i = "Build the density with {.fun dens_t} or {.fun dens_laplace}, or
           leave its scale to the root mean square of the residuals."
    ),
    error_class = "propensity_density_error",
    call = call
  )
}

# Whether a density asks for its scale to be estimated under itself rather than
# by the root mean square every family otherwise takes. Only `dens_t()` and
# `dens_laplace()` record the field, so every other specification answers no,
# and so does no density at all.
density_sigma_is_mle <- function(density) {
  identical(density$sigma_method, "mle")
}

# Where the spread of the conditional density came from, as the record keeps it.
# A spread the caller supplied is the caller's whatever the family would have
# estimated, so it is read first, and it is the pairing `check_sigma_method()`
# refuses.
density_sigma_source <- function(.sigma, density) {
  if (!is.null(.sigma)) {
    return("supplied")
  }

  if (density_sigma_is_mle(density)) {
    return("mle")
  }

  "pooled"
}

# The maximum likelihood scale of a Student's t with `df` degrees of freedom fit
# to the residuals that are there. A missing exposure or fitted value leaves a
# unit with no residual for the likelihood to read, exactly as it leaves that
# unit out of the root mean square.
#
# The score for the scale, multiplied through by the scale so that it is a mean
# of bounded terms, is the function below. It falls the whole way as the scale
# grows, from `(df + 1)` times the share of residuals that are not zero, less
# one, at a scale of nothing, to -1 as the scale grows without bound, so the
# root is bracketed rather than searched for and the equation is solved on the
# log of the scale, where a bracket of any width is read to the same relative
# precision. The upper end is the root mean square scaled by enough to put the
# score below zero for any degrees of freedom: the mean is at most
# `(df + 1) / df` times the squared root mean square over the squared scale.
#
# `weights` are sampling weights, one per residual, or `NULL` for none. With
# them the score is the weighted mean of the same terms, so the scale is the
# root of `density_scale_row()` once each unit's row is multiplied by its
# sampling weight, and every bound below holds with the weighted root mean
# square and the weighted share of residuals that are not zero in place of the
# unweighted ones. A unit of sampling weight zero counts for no one and is
# dropped with the missing residuals, so it cannot move the bracket either, and
# weights that are then all equal are read as none, which gives the unweighted
# scale of the units that remain exactly.
t_sigma_mle <- function(
  residuals,
  df,
  weights = NULL,
  call = rlang::caller_env()
) {
  present <- !is.na(residuals)
  if (!is.null(weights)) {
    present <- present & weights > 0
    weights <- equal_weights_as_none(weights[present])
  }
  residuals <- residuals[present]
  rms <- sqrt(sampling_weighted_mean(residuals^2, weights))

  # Nothing to fit on, or residuals a model reproduced exactly. Neither leaves a
  # likelihood with a maximum to find, and both are the number the root mean
  # square returns for them, so the two estimators agree on the degenerate cases
  # and whatever the ratio does with such a spread it does either way.
  if (!is.finite(rms) || rms == 0) {
    return(rms)
  }

  # A residual of exactly zero contributes nothing to the score at any positive
  # scale, so the sum runs over the rest and stays a number however small the
  # scale gets. `total` is what the score's sum is divided by and `held` the
  # part of it the residuals that are not zero hold: the counts without sampling
  # weights, and the sampling weight with them.
  nonzero_at <- residuals != 0
  nonzero <- residuals[nonzero_at]
  n <- length(residuals)
  if (is.null(weights)) {
    total <- n
    held <- length(nonzero)
    nonzero_weights <- NULL
  } else {
    total <- sum(weights)
    held <- sum(weights[nonzero_at])
    nonzero_weights <- weights[nonzero_at]
  }

  score <- function(sigma) {
    terms <- (df + 1) * nonzero^2 / (df * sigma^2 + nonzero^2)
    if (!is.null(nonzero_weights)) {
      terms <- nonzero_weights * terms
    }
    sum(terms) / total - 1
  }

  # Where the score starts. The likelihood has no maximum at a positive scale
  # when it starts at or below zero, because the score only falls from there:
  # the fit is degenerate rather than merely tight, and how many exact zeros it
  # takes to get there is a question the degrees of freedom answer.
  score_at_zero <- (df + 1) * held / total - 1

  if (score_at_zero <= 0) {
    n_zero <- n - length(nonzero)
    found <- if (is.null(weights)) {
      "{n_zero} of the {n} residuals of the model of the exposure {?is/are}
       exactly zero, and with {df} degrees of freedom that leaves the
       likelihood no maximum at a positive scale."
    } else {
      share <- round(100 * (1 - held / total))
      "{n_zero} of the {n} residuals of the model of the exposure {?is/are}
       exactly zero and hold {share}% of the sampling weight, and with {df}
       degrees of freedom that leaves the likelihood no maximum at a positive
       scale."
    }
    abort(
      c(
        "The scale of a {.val t} density cannot be estimated by maximum
         likelihood from these residuals.",
        x = found,
        i = "Use {.code sigma_method = \"rms\"}, or supply a spread with
             {.arg .sigma}."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  upper <- rms * max(50, 2 * sqrt((df + 1) / df))

  # A model that all but interpolates its exposure has a scale far below the
  # spread its residuals average to, so the lower end is taken below the root
  # mean square and below a scale the score is positive at whatever the fit: at
  # `min(|r|) * sqrt(score_at_zero / (2 * df))` every term is at least
  # `(df + 1) / (1 + score_at_zero / 2)`, which leaves the mean above one.
  reach <- min(abs(nonzero)) * sqrt(score_at_zero / (2 * df))
  lower <- min(rms / 1e4, reach)

  exp(
    stats::uniroot(
      function(log_sigma) score(exp(log_sigma)),
      interval = log(c(lower, upper)),
      tol = .Machine$double.eps^0.75
    )$root
  )
}

# A spread the caller supplied and a spread estimated under the density are two
# instructions about the same quantity, and the second is not a family the
# weights take but an estimator that is then not run. They are refused together
# the way an integrated numerator refuses a `.sigma`, and for the same reason.
check_sigma_method <- function(.sigma, density, call = rlang::caller_env()) {
  if (is.null(.sigma) || !density_sigma_is_mle(density)) {
    return(invisible(NULL))
  }

  family <- density$family

  abort(
    c(
      "{.code sigma_method = \"mle\"} cannot be used with {.arg .sigma}.",
      x = "{.code sigma_method = \"mle\"} estimates the scale of the
           {.val {family}} conditional density from the residuals of the
           model of the exposure, and {.arg .sigma} is a spread of your own
           that replaces it.",
      i = "A {.val {family}} density is spread by its own estimator unless you
           ask for another, so {.code sigma_method = \"mle\"} is what it
           carries whether or not you wrote it.",
      i = "Drop {.arg .sigma} to estimate the scale under the {.val {family}}
           density, or build the density with {.code sigma_method = \"rms\"}
           to spread the one you supplied."
    ),
    error_class = "propensity_density_error",
    call = call
  )
}

# The density ratio a continuous exposure's weights are. Both densities are
# evaluated on a standardized residual and divided by the spread that
# standardized it, which is the Jacobian that puts each back on the exposure's
# own scale, so the normal family returns exactly what a normal density in the
# exposure's units returns.
#
# The numerator is the marginal density of the exposure, the conditional density
# marginalized over the units, the conditional density a second model estimates,
# a stabilization score the caller supplied, or nothing at all. `grid` is the
# evaluation grid an integrated numerator averages the conditional density over,
# and is built from the exposure when it is not supplied; `mu_avg` are the
# conditional means it averages the density of, and are the weighted units' own
# when they are not supplied. `mu_n` and `sigma_n` are the conditional mean and
# the residual spread of the numerator model, which stand where `mu_a` and
# `sigma_a` stand for the marginal density. `avg_weights` are the sampling
# weights the integrated numerator averages with, lined up with `mu_avg` when
# it is supplied and with the weighted units otherwise, and `NULL` for a plain
# average.
#
# `idle` marks the units of sampling weight zero, one flag per unit, and is
# `NULL` without sampling weights. Such a unit stands for no one: its weight is
# the balancing weight times a sampling weight of zero, which is zero whatever
# the densities are at its exposure. So neither density is read there, nothing
# found there can refuse the call, and a ratio of zero is returned for it,
# since a density of exactly zero far out in a tail would otherwise make the
# product zero over zero. A unit with no residual is missing, as it is under
# any other reading. The grid an integrated numerator is interpolated from is
# still built from every exposure with a residual, the idle units' included, so
# it is the grid it would be if they were read, and the one WeightIt builds.
continuous_density_ratio <- function(
  exposure,
  mu,
  sigma,
  density,
  numerator = c("marginal", "integrated", "none", "score", "model"),
  mu_a = NULL,
  sigma_a = NULL,
  mu_n = NULL,
  sigma_n = NULL,
  score = NULL,
  grid = NULL,
  mu_avg = NULL,
  avg_weights = NULL,
  idle = NULL,
  call = rlang::caller_env()
) {
  numerator <- rlang::arg_match(numerator, error_call = call)

  if (!is.null(idle)) {
    has_residual <- !is.na((exposure - mu) / sigma)
    idle <- idle & has_residual
  }

  if (any(idle)) {
    if (identical(numerator, "integrated") && is.null(grid)) {
      grid <- continuous_grid(exposure[has_residual])
    }

    # The idle units are read the way a unit with no residual is read, with
    # their fitted means set aside, and are then given the ratio of zero they
    # stand for.
    mu[idle] <- NA_real_
    if (!is.null(mu_n)) {
      mu_n[idle] <- NA_real_
    }

    wt <- continuous_density_ratio(
      exposure = exposure,
      mu = mu,
      sigma = sigma,
      density = density,
      numerator = numerator,
      mu_a = mu_a,
      sigma_a = sigma_a,
      mu_n = mu_n,
      sigma_n = sigma_n,
      score = score,
      grid = grid,
      mu_avg = mu_avg,
      avg_weights = avg_weights,
      call = call
    )
    wt[idle] <- 0

    return(wt)
  }

  if (identical(numerator, "integrated")) {
    return(continuous_integrated_ratio(
      exposure = exposure,
      mu = mu,
      sigma = sigma,
      density = density,
      grid = grid,
      mu_avg = mu_avg,
      avg_weights = avg_weights,
      call = call
    ))
  }

  z <- (exposure - mu) / sigma
  f_den <- density_eval_present(density, z, call = call) / sigma
  check_density_denominator(f_den, z, call = call)

  if (identical(numerator, "none")) {
    return(1 / f_den)
  }

  if (identical(numerator, "score")) {
    return(score / f_den)
  }

  # A numerator model estimates a conditional density of its own, read at its
  # own fitted mean and its own residual spread, so it is standardized by those
  # the way the marginal density is standardized by the exposure's moments.
  if (identical(numerator, "model")) {
    z_n <- (exposure - mu_n) / sigma_n
    f_num <- density_eval_present(density, z_n, call = call) / sigma_n

    return(f_num / f_den)
  }

  # The marginal density is the same family read at the exposure's own center
  # and spread, so it is standardized by those rather than by the conditional
  # spread. A kernel numerator is therefore fit on its own values, and only on
  # those of the units the conditional density reads: a unit with no fitted
  # mean, such as one a trim set aside, is outside the population the moments
  # were read over and carries no weight, so it has no part in the fit either.
  z_a <- (exposure - mu_a) / sigma_a
  z_a[is.na(z)] <- NA_real_
  f_num <- density_eval_present(density, z_a, call = call) / sigma_a

  f_num / f_den
}

# The number of points an integrated numerator marginalizes the conditional
# density over. It is the grid WeightIt uses, which is what the agreement with
# it is written against. A grid four times as long removed the negative
# interpolated densities the simulation study behind the default saw in its
# heavy-tailed cell, and changed nothing else it measured.
continuous_grid_n <- 50L

# The grid an integrated numerator averages the conditional density over: that
# many points spanning the exposures it is built from.
continuous_grid <- function(exposure) {
  seq(min(exposure), max(exposure), length.out = continuous_grid_n)
}

# Whether a vector holds one number, to within the arithmetic that produced it.
# Fitted values that ought to be identical seldom are: an intercept-only model
# reaches each of them through a decomposition, and the last few bits differ, so
# counting distinct doubles would find several where the model means one.
#
# `scale` is the size the spread of `x` is read against, and is the spread of
# the residuals wherever this is called from. A density ratio is the same
# number whatever unit the exposure is measured in, so the test that decides
# which ratio to return has to be the same number too: a fixed floor of one
# would read an exposure in nanograms as a single value and return weights of
# one for a model that conditions on covariates.
#
# `abs(mean(x))` is a second floor, for values that are large and constant: an
# offset of a billion leaves the last bits of the arithmetic differing by about
# 1e-6, which is a spread of nothing at that offset but far more than the
# residuals' own floor allows. It carries a much smaller coefficient than the
# scale term, because it is measuring the arithmetic rather than the model: at
# the coefficient the scale term uses, fitted means that differ by a unit or
# two at that offset read as one number, and a model that conditions on a
# covariate silently returns a weight of one for every unit.
is_constant <- function(x, scale) {
  diff(range(x)) <= max(sqrt(.Machine$double.eps) * scale, 1e-12 * abs(mean(x)))
}

# The density ratio under an integrated numerator, which is the conditional
# density in both places: the denominator reads it at each unit's own fitted
# mean, and the numerator reads the average of it over the units.
#
# A unit whose exposure or fitted mean is missing has no standardized residual,
# so it is not read by the average, its exposure does not reach the ends of the
# grid, and its weight is missing, exactly as it is under any other numerator.
#
# Which units the average runs over and where the grid begins and ends are both
# properties of a set of rows rather than of the ratio, so both are arguments a
# caller weighting one set of rows with a numerator read over another can set:
# `mu_avg` are the conditional means averaged at each grid point, and `grid` the
# points themselves. Left alone, both are the weighted units' own, which is the
# reading `wt_ate()` takes.
#
# `avg_weights` are sampling weights for the units the average runs over, lined
# up with `mu_avg` when it is supplied and with the weighted units when it is
# not, and are dropped with the same units the means are. With them the
# numerator is the conditional density averaged over the population the sample
# stands for. A unit of sampling weight zero never reaches here: the caller
# sets it aside and gives it a ratio of zero, and supplies the grid it would
# have reached, since the grid is where the average is interpolated from
# rather than a quantity of the population, and spans every exposure with a
# fitted mean.
continuous_integrated_ratio <- function(
  exposure,
  mu,
  sigma,
  density,
  grid = NULL,
  mu_avg = NULL,
  avg_weights = NULL,
  call = rlang::caller_env()
) {
  z <- (exposure - mu) / sigma
  present <- !is.na(z)

  exposure <- exposure[present]
  mu <- mu[present]
  z <- z[present]

  averaged <- if (is.null(mu_avg)) present else !is.na(mu_avg)
  mu_avg <- if (is.null(mu_avg)) mu else mu_avg[averaged]
  if (!is.null(avg_weights)) {
    avg_weights <- avg_weights[averaged]
  }

  wt <- rep(NA_real_, length(present))

  # With nothing to condition on, every unit's conditional density is the same
  # density, the average of it over the units is that density again, and the
  # ratio is one. Sending it through the grid and the interpolation instead
  # returns values near but not equal to one, so the case is answered directly
  # rather than to within the grid's error.
  #
  # The fitted values of an intercept-only model are constant to within the
  # arithmetic that produced them rather than exactly, so the case is read from
  # the spread of the fitted means rather than from how many distinct doubles
  # they are. Fitted means that vary by that little leave weights of one either
  # way; this returns the ones the model means. How little that is depends on
  # the units the exposure is measured in, so the spread of the fitted means is
  # read against the spread of the residuals rather than against one.
  #
  # The means asked about are the ones the average runs over, since they are the
  # ones the numerator is a density of. They cover the weighted units' own
  # wherever the two differ, so means constant over them are constant over those
  # units too and the ratio is one there for the reason above.
  if (length(mu) == 0 || is_constant(mu_avg, scale = sigma)) {
    wt[present] <- 1
    return(wt)
  }

  if (is.null(grid)) {
    grid <- continuous_grid(exposure)
  }

  # An exposure that takes one value leaves the grid no width, and the
  # interpolation nowhere to run. `stats::spline()` reaches that as a base
  # warning about collapsing tied points and then returns the density at the one
  # point for every unit; it is refused here instead, in terms of the exposure
  # the grid was built from.
  if (grid[[length(grid)]] <= grid[[1]]) {
    abort(
      c(
        "{.arg numerator} = {.val integrated} cannot marginalize over an
         exposure that does not vary.",
        x = "Every exposure with a fitted conditional mean is
             {.val {grid[[1]]}}, so the grid the conditional density is
             averaged over has no width.",
        i = "The integrated numerator reads the conditional density at points
             spanning {.arg .exposure}. Use {.arg numerator} = {.val marginal}
             for an exposure that takes one value."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  # The conditional density of each unit read at each grid point, on the
  # standardized scale the family is written on. The spread is a single number
  # here, which is why an integrated numerator refuses a `.sigma` of one per
  # observation.
  standardized <- outer(grid, mu_avg, "-") / sigma

  # A kernel is one estimate answering for both densities, so it is fit on the
  # standardized residuals over a range that covers them and the whole
  # standardized grid, which reaches further than they do. The parametric
  # families have no fit and ignore both, so the range is read only for a
  # kernel: the grid holds one value per unit per grid point, and concatenating
  # it with the residuals to take their range would copy all of it.
  span <- if (identical(density$family, "kernel")) {
    range(range(z), range(standardized))
  } else {
    NULL
  }

  f_den <- density_eval(
    density,
    z,
    fit_on = z,
    range = span,
    call = call
  ) /
    sigma

  check_density_denominator(f_den, z, index = which(present), call = call)

  f_num <- continuous_numerator_integrated(
    exposure = exposure,
    z = z,
    grid = grid,
    standardized = standardized,
    sigma = sigma,
    density = density,
    span = span,
    avg_weights = avg_weights,
    call = call
  )

  wt[present] <- f_num / f_den
  wt
}

# The integrated numerator: the conditional density averaged over the units at
# each grid point, \eqn{f_A(t_j) = n^{-1} \sum_i g((t_j - \mu_i) / \sigma) /
# \sigma}, interpolated back to each observed exposure with a cubic spline.
# With sampling weights the average is the weighted one, \eqn{\sum_i s_i
# g((t_j - \mu_i) / \sigma) / (\sigma \sum_i s_i)}, which is the numerator
# WeightIt marginalizes over with its `s.weights`.
#
# The interpolation is the reason the result is checked rather than trusted. A
# spline through points that come close to zero can undershoot below it, which
# is a property of the interpolation and not of the family, so the values are
# held to the same rules any density is held to before they become weights.
continuous_numerator_integrated <- function(
  exposure,
  z,
  grid,
  standardized,
  sigma,
  density,
  span,
  avg_weights = NULL,
  call = rlang::caller_env()
) {
  conditional <- matrix(
    density_eval(
      density,
      as.vector(standardized),
      fit_on = z,
      range = span,
      call = call
    ),
    nrow = length(grid)
  )

  # Equal weights average the units alike, so they are read as none and give
  # the unweighted average exactly rather than to rounding.
  avg_weights <- equal_weights_as_none(avg_weights)
  on_grid <- if (is.null(avg_weights)) {
    rowMeans(conditional)
  } else {
    drop(conditional %*% avg_weights) / sum(avg_weights)
  }
  on_grid <- on_grid / sigma

  values <- stats::spline(grid, on_grid, xout = exposure, method = "fmm")$y

  check_density_values(
    values,
    length(exposure),
    what = "The integrated numerator",
    what_is_arg = FALSE,
    z = z,
    remedy = "The marginalized density is interpolated back to the exposure
              with a cubic spline, which can dip below zero where the density
              on the grid comes close to it. Use {.arg numerator} =
              {.val marginal}, or a density with a heavier tail, to stabilize
              on a density that is positive everywhere.",
    call = call
  )

  values
}

# A density is asked only about the observations it can answer for. A missing
# exposure, fitted value, or spread leaves a missing standardized residual, and
# the weight there is missing for that reason rather than for anything the
# density did: a propensity score trimmed away is the ordinary case. Asking only
# about the residuals that are present also lets a kernel be fit on the
# observations that have one.
density_eval_present <- function(spec, z, call = rlang::caller_env()) {
  present <- !is.na(z)

  if (all(present)) {
    return(density_eval(spec, z, call = call))
  }

  values <- rep(NA_real_, length(z))

  # Nothing is present to ask about, so nothing is asked. Every family returns
  # a missing value at a missing residual, and a kernel asked to fit on no
  # residuals at all would instead be refused for the sample size, describing a
  # density that was never the reason the weights are missing.
  if (!any(present)) {
    return(values)
  }

  values[present] <- density_eval(spec, z[present], call = call)

  values
}

# Evaluate a specification at the standardized residuals `z`. A kernel is fit
# once on `fit_on`, bounded by `range`, and interpolated to `z`, so `range` must
# cover every point the density is asked for: a point outside it interpolates to
# a missing value, which the output check refuses.
density_eval <- function(
  spec,
  z,
  fit_on = z,
  # Qualified because the argument's own name would otherwise shadow the
  # function the default calls.
  range = base::range(z),
  call = rlang::caller_env()
) {
  values <- if (identical(spec$family, "kernel")) {
    check_density_kernel_fit(fit_on, range, call = call)

    fit <- stats::density(
      fit_on,
      bw = spec$params$bw,
      adjust = spec$params$adjust,
      kernel = spec$params$kernel,
      n = spec$params$n,
      from = range[1],
      to = range[2]
    )

    stats::approxfun(fit$x, fit$y)(z)
  } else {
    # A density written with matrix arithmetic returns its values with a
    # dimension attached. The values are what is wanted, one per observation, so
    # the shape is dropped rather than held against the function.
    as.vector(spec$fn(z))
  }

  check_density_values(values, length(z), z = z, call = call)

  values
}

# What a kernel needs before it can be fit at all. `stats::density()` and
# `stats::approxfun()` each refuse some of these on their own terms, in messages
# written about their own arguments rather than about the exposure the residuals
# came from, and a range of zero width reaches `approxfun()` as a warning before
# it reaches it as an error. They are refused here instead, once, in the terms
# the caller supplied them in.
check_density_kernel_fit <- function(
  fit_on,
  range,
  call = rlang::caller_env()
) {
  # The sample size is read first because the range a kernel is fit over
  # defaults to the range of the residuals, and `base::range()` of nothing at
  # all warns about its missing arguments twice before it returns a pair of
  # infinities. Nothing is learned from that pair, and the count below says
  # everything there is to say about it.
  if (length(fit_on) < 2) {
    abort(
      c(
        "{.arg .density} cannot fit a kernel on fewer than two standardized
         residuals.",
        x = "It was given {length(fit_on)} to fit on.",
        i = "The bandwidth is chosen from the spread of the residuals, which
             takes at least two of them. Use a parametric family, such as
             {.fun dens_normal}, on a sample this small."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  # A residual that is infinite is refused alongside one that is missing. An
  # infinite residual among the values the ends of the estimate are read from
  # reaches `stats::density()` as an error about its own `from` and `to`; one
  # that arrives only in `fit_on` reaches nothing at all, and leaves a kernel
  # fit over a range its residuals overflow, which integrates to less than one
  # with nothing said.
  if (!all(is.finite(fit_on))) {
    n_unusable <- sum(!is.finite(fit_on))
    abort(
      c(
        "{.arg .density} cannot fit a kernel on missing or infinite
         standardized residuals.",
        x = "{n_unusable} of them {?is/are} missing or infinite.",
        i = "A missing exposure or fitted value leaves a missing residual, and
             an infinite exposure or a spread of zero leaves an infinite one.
             Drop those observations before weighting."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  # The two ends are read one at a time below, so there have to be two of them.
  # A range of some other length was indexed for an end it does not have.
  if (length(range) != 2L) {
    abort(
      c(
        "{.arg .density} fits a kernel between the two ends of a range.",
        x = "It was given {length(range)} end{?s} rather than two.",
        i = "A kernel is fit from the lower end of the range to the upper one.
             Give both ends, in that order."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  if (anyNA(range)) {
    abort(
      c(
        "{.arg .density} cannot fit a kernel over a missing range.",
        x = "The range a kernel is fit over is read from the standardized
             residuals, and at least one of them is missing.",
        i = "A missing exposure or fitted value leaves a missing residual.
             Drop those observations before weighting."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  # An infinite end passed the missingness test and reached `stats::density()`
  # as an error about its own `from` and `to`. A kernel is fit between two
  # numbers, so it is refused here in terms of the range it was given.
  if (!all(is.finite(range))) {
    abort(
      c(
        "{.arg .density} cannot fit a kernel over an infinite range.",
        x = "The range it was given runs from {.val {range[[1]]}} to
             {.val {range[[2]]}}.",
        i = "A kernel is fit between two finite ends. An infinite end comes
             from an infinite exposure or fitted value; drop those
             observations before weighting."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  # Ends given the wrong way round are a range the caller wrote backwards, not
  # residuals that do not vary, and are said to be that.
  if (range[[2]] < range[[1]]) {
    abort(
      c(
        "{.arg .density} cannot fit a kernel over a reversed range.",
        x = "The range it was given runs from {.val {range[[1]]}} down to
             {.val {range[[2]]}}.",
        i = "A kernel is fit from the lower end of the range to the upper one.
             Give the ends in that order."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  if (range[[2]] == range[[1]]) {
    abort(
      c(
        "{.arg .density} cannot fit a kernel on standardized residuals that do
         not vary.",
        x = "They are every one {.val {range[[1]]}}, so the estimate has no
             range to be fit over.",
        i = "A model that fits the exposure exactly, or an exposure that is
             constant, leaves residuals a kernel cannot smooth. Use a
             parametric family, such as {.fun dens_normal}."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  invisible(TRUE)
}

# The output check every density passes, whoever wrote it. `what` names the
# thing the values came from: an argument the caller wrote, styled as one, or,
# under `what_is_arg = FALSE`, a noun phrase for a density the package computed
# itself. `z` is the standardized residuals the density was evaluated at, and is
# used only to say how extreme the exposure was where the density failed.
# `remedy` is how to fix a density that came back negative, which a family the
# caller chose and a density read off an interpolation are fixed in different
# ways.
check_density_values <- function(
  p,
  n,
  what = ".density",
  what_is_arg = TRUE,
  z = NULL,
  remedy = "A density is non-negative everywhere. Check that {.arg {what}}
            returns a density rather than a log density or a distribution
            function.",
  call = rlang::caller_env()
) {
  # Styled once, here, rather than by each message below: a template cannot
  # interpolate markup that arrives in a value, so the subject reaches the
  # messages already written the way it reads. The styling is deferred until a
  # message is built, because the check almost always succeeds and formatting
  # the subject costs more than every test below it put together.
  delayedAssign(
    "subject",
    if (what_is_arg) cli::format_inline("{.arg {what}}") else what
  )

  if (!is.numeric(p)) {
    abort(
      c(
        "{subject} must return a numeric vector.",
        x = "It returned {.cls {class(p)}}.",
        i = "A density returns one number for each standardized residual it is
             given."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  if (length(p) != n) {
    abort(
      c(
        "{subject} must return one value for each observation.",
        x = "It returned {length(p)} value{?s} for {n} observation{?s}.",
        i = "The density is evaluated on the whole vector of standardized
             residuals at once, so it must be vectorized over its argument."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  if (anyNA(p)) {
    n_missing <- sum(is.na(p))
    abort(
      c(
        "{subject} must not return missing values.",
        x = "It returned {n_missing} missing value{?s}.",
        i = density_range_hint(z),
        i = "The density must be defined at every standardized residual, and a
             kernel density is defined only over the range it was fit on."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  unusable <- !is.finite(p) | p < 0
  if (any(unusable)) {
    n_unusable <- sum(unusable)
    abort(
      c(
        "{subject} must return finite, non-negative values.",
        x = "It returned {n_unusable} value{?s} that {?is/are} negative or not
             finite.",
        i = density_range_hint(z, unusable),
        i = remedy
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  if (length(p) > 0 && all(p == 0)) {
    abort(
      c(
        "{subject} must not be zero everywhere.",
        x = "Every one of the {length(p)} value{?s} it returned is zero.",
        i = density_range_hint(z),
        i = "Every weight built from a density that is zero at every
             observation is infinite. Check that the family matches the scale
             of the standardized residuals."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Stabilized normal density-ratio weights have a finite second moment only while
# the marginal variance of the exposure stays below twice the variance of the
# conditional density. Past that boundary the weights have infinite variance,
# and estimates built from them are erratic however large the sample is, so the
# boundary is reported rather than left for the reader to work out.
#
# It is a property of the normal family read against the exposure's own marginal
# density, so it is reported for that configuration alone: the normal family, a
# marginal numerator, and one conditional spread describing every unit. A
# heavier-tailed family sits at a different boundary, an integrated numerator
# and a supplied stabilization score are not the marginal density, and a spread
# for each observation is not a single conditional variance the marginal
# variance can be read against.
#
# The report is a message rather than a refusal because the weights are still
# the weights the estimand asks for; what fails is the precision of anything
# built from them. And it is a message rather than a warning because the
# boundary is reached exactly when the model explains at least half of the
# exposure's variance, which is a well-fitting model doing what it was asked
# to do: the reader should know where the weights sit, but nothing went wrong.
check_density_variance <- function(
  density,
  sigma,
  sigma_a,
  numerator,
  call = rlang::caller_env()
) {
  reportable <- identical(numerator, "marginal") &&
    identical(density$family, "normal") &&
    length(sigma) == 1L &&
    length(sigma_a) == 1L &&
    !is.na(sigma) &&
    !is.na(sigma_a)

  if (!reportable || sigma_a^2 < 2 * sigma^2) {
    return(invisible(TRUE))
  }

  var_a <- signif(sigma_a^2, 3)
  var_d <- signif(sigma^2, 3)

  inform(
    c(
      "Stabilized normal weights have no finite variance for this exposure.",
      x = "The marginal variance of the exposure is {var_a}, which is at least
           twice the conditional variance {var_d}.",
      i = "The second moment of a stabilized normal density ratio exists only
           while the marginal variance stays below twice the conditional one.
           The weights are returned, but estimates built from them are erratic
           however large the sample is.",
      i = "The boundary tightens as the model explains more of the exposure,
           since a better fit lowers the conditional variance while the
           marginal variance is fixed by the data. A family with heavier
           tails, such as {.fun dens_t}, has a different boundary, and an
           unstabilized weight has none."
    ),
    message_class = "propensity_density_variance_message",
    call = call
  )

  invisible(TRUE)
}

# The conditional density is what a continuous exposure's weights divide by, so
# a unit whose own exposure falls where that density is exactly zero has a
# weight of infinity. It is the continuous form of a propensity score of exactly
# 0 or 1, and is refused for the same reason: an infinite weight leaves every
# estimate built from it undefined.
#
# Only the denominator is held to this. A zero in the numerator is a marginal
# density that gives the unit no weight, which is a legitimate weight of zero.
#
# `index` maps the positions of `f_den` back to the observations they came from,
# for a caller that dropped the missing units before evaluating the density.
check_density_denominator <- function(
  f_den,
  z,
  index = NULL,
  call = rlang::caller_env()
) {
  zero <- !is.na(f_den) & f_den == 0
  if (!any(zero)) {
    return(invisible(TRUE))
  }

  units <- if (is.null(index)) which(zero) else index[zero]

  abort(
    c(
      "The conditional density is zero where the weight would divide by it.",
      x = "It is zero at {length(units)} observation{?s}: {units}.",
      i = density_range_hint(z, zero),
      i = "A weight built from a conditional density of zero is infinite. Use a
           family with heavier tails, such as {.fun dens_t} or
           {.fun dens_kernel}."
    ),
    error_class = "propensity_density_error",
    call = call
  )
}

# How extreme the standardized residuals were, over all of them or over the
# subset the density failed at. Written as plain text so that it can be passed
# to `abort()` as a bullet without being interpolated a second time.
density_range_hint <- function(z, at = NULL) {
  if (!is.numeric(z) || length(z) == 0) {
    return(NULL)
  }

  if (!is.null(at)) {
    if (length(at) != length(z)) {
      return(NULL)
    }

    z <- z[at]
  }

  z <- z[is.finite(z)]
  if (length(z) == 0) {
    return(NULL)
  }

  lowest <- signif(min(z), 3)
  highest <- signif(max(z), 3)

  if (lowest == highest) {
    return(paste0(
      if (is.null(at)) {
        "The standardized residual is "
      } else {
        "It failed at the standardized residual "
      },
      lowest,
      "."
    ))
  }

  paste0(
    if (is.null(at)) {
      "The standardized residuals run from "
    } else {
      "It failed at standardized residuals from "
    },
    lowest,
    " to ",
    highest,
    "."
  )
}

# A single positive, finite number: the shape both `df` and `adjust` take.
check_density_number <- function(x, arg, call = rlang::caller_env()) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x <= 0) {
    abort(
      c(
        "{.arg {arg}} must be a single positive, finite number.",
        x = density_value_bullet(x),
        i = "Supply one number, greater than zero."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  invisible(TRUE)
}

# The grid size, hardwired to `dens_kernel()`'s `n` because that is the only
# argument that takes this shape. The value keeps the name the bullet helper
# writes its templates against.
check_density_n <- function(x, call = rlang::caller_env()) {
  usable <- is.numeric(x) &&
    length(x) == 1 &&
    is.finite(x) &&
    x == trunc(x) &&
    x >= 2

  if (!usable) {
    abort(
      c(
        "{.arg n} must be a single whole number of at least 2.",
        x = density_value_bullet(x),
        i = "{.arg n} is the number of points {.fun stats::density} evaluates
             the estimate at before it is interpolated."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  invisible(TRUE)
}

# A bandwidth is either a number or the name of a selection rule. The names are
# matched the way an argument is, so a near miss is corrected; a number is held
# to the same shape as the other numeric controls.
check_density_bw <- function(bw, call = rlang::caller_env()) {
  if (is.character(bw)) {
    return(rlang::arg_match0(
      bw,
      density_bw_rules,
      arg_nm = "bw",
      error_call = call
    ))
  }

  check_density_number(bw, "bw", call = call)

  bw
}

check_density_fn <- function(x, arg, call = rlang::caller_env()) {
  if (!is.function(x)) {
    abort(
      c(
        "{.arg {arg}} must be a function.",
        x = density_value_bullet(x),
        i = "Supply a function of the standardized residual, such as
             {.code function(z) dnorm(z)}."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  # `args()` gives a primitive its formals, which it does not otherwise have.
  if (length(formals(args(x))) == 0) {
    abort(
      c(
        "{.arg {arg}} must be a function of at least one argument.",
        x = "It takes no arguments.",
        i = "The density is called on the standardized residuals, so its first
             argument is the vector it is evaluated at."
      ),
      error_class = "propensity_density_error",
      call = call
    )
  }

  invisible(TRUE)
}

# What was supplied, described the way it went wrong. The bullet is a template
# interpolated in the frame that raises the error, so every validator holds the
# value it is checking in a local named `x`.
density_value_bullet <- function(x) {
  if (!is.numeric(x)) {
    "It has class {.cls {class(x)}}."
  } else if (length(x) != 1) {
    "It has length {length(x)}."
  } else {
    "It is {.val {x}}."
  }
}
