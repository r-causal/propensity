# The overlap tilt of a continuous exposure. For unit i with conditional
# density f(a | x_i) and marginal density f(a), the tilt is h_i = 1 / I_i with
#
#   I_i = integral over [q_lo, q_hi] of f(a)^2 / f(a | x_i) da,
#
# where q_lo and q_hi are the `alpha` and `1 - alpha` quantiles of the exposure.
# Everything here works with log I_i, because when the conditional density is
# much narrower than the marginal one, I_i runs far past the largest double and
# h_i far below the smallest. Nothing in this file is exported.
#
# The integral is computed by tanh-sinh quadrature on nodes every unit shares,
# refined level by level until every unit has converged. The Laplace family has
# a closed form on any range, and so does the normal family over the whole line;
# Student's t over the whole line is integrated on the quantile scale, where its
# integrand tends to a constant at both ends.

# The steps of the quadrature's levels, coarsest first: 52, 103, 205, and 410
# nodes. Each level holds every node of the one before it.
tilt_steps <- 2^-(3:6)

# The nodes are equally spaced in t on [-3.2, 3.2]. At 3.2 the outermost node
# is within 2e-17 of the end of the range, relative to its width, and its weight
# is far below the smallest relative change a double can carry.
tilt_t_max <- 3.2

# A unit has converged when the log of its integral changes by at most this
# much between two levels.
tilt_tolerance <- 1e-9

# The largest remaining change accepted, with a warning, for a density the
# caller wrote as a function. Such a density can have a kink, which slows the
# quadrature without making its value unusable.
tilt_fn_tolerance <- 1e-4

# The most cells, nodes times units, the conditional log density is evaluated
# over at once.
tilt_block_cells <- 2e6

# ---- log densities -----------------------------------------------------------

# The log of the standardized density of a specification at `z`. The integrand
# of the tilt reaches far into the tails, beyond 38 standard deviations, where
# `stats::dnorm()` underflows to zero, so the families with a log density of
# their own are read on the log scale.
#
# A density function has no log form, so its values are read and their log
# taken: one that underflows to zero is read as zero density. A kernel is read
# through `density_eval()`, whose arguments it passes on in `...`. The tilt
# integral refuses a kernel, so one is read only at the units' own residuals,
# and at one dose for `ps_tilt()` with `.at`.
density_log_eval <- function(spec, z, ..., call = rlang::caller_env()) {
  present <- !is.na(z)

  if (all(present)) {
    return(density_log_present(spec, z, ..., call = call))
  }

  values <- rep(NA_real_, length(z))
  if (any(present)) {
    values[present] <- density_log_present(spec, z[present], ..., call = call)
  }

  values
}

density_log_present <- function(spec, z, ..., call = rlang::caller_env()) {
  switch(
    spec$family,
    normal = stats::dnorm(z, log = TRUE),
    t = stats::dt(z, df = spec$params$df, log = TRUE),
    laplace = -abs(z) - log(2),
    kernel = log(density_eval(spec, z, ..., call = call)),
    `function` = {
      values <- as.vector(spec$fn(z))
      check_density_values(
        values,
        length(z),
        z = z,
        zero_everywhere_ok = TRUE,
        call = call
      )
      log(values)
    }
  )
}

# ---- the dose range ----------------------------------------------------------

# The range the tilt integrates over: the type 7 quantiles of the exposure at
# `alpha` and `1 - alpha`, over the units that have one. With `alpha = 0`
# nothing is trimmed and the range is the whole line.
#
# The quantiles are empirical rather than those of the fitted marginal density,
# so that the range holds the share `1 - 2 * alpha` of the doses whether or not
# the working marginal model is right.
tilt_dose_range <- function(exposure, alpha, call = rlang::caller_env()) {
  check_tilt_alpha(alpha, call = call)

  kept <- exposure[!is.na(exposure)]
  if (length(kept) == 0) {
    abort(
      c(
        "The overlap tilt needs at least one unit with an exposure.",
        x = "The exposure is missing for all {length(exposure)} unit{?s}.",
        i = "The dose range is read from the observed doses. Check that the
             exposure was supplied and that its values are not all missing."
      ),
      error_class = "propensity_tilt_exposure_error",
      call = call
    )
  }

  if (alpha == 0) {
    return(c(-Inf, Inf))
  }

  range <- stats::quantile(
    kept,
    c(alpha, 1 - alpha),
    type = 7,
    names = FALSE
  )

  if (!isTRUE(range[1] < range[2])) {
    lower <- alpha
    upper <- 1 - alpha
    abort(
      c(
        "The dose range for the overlap tilt has no width.",
        x = "The {lower} and {upper} quantiles of the exposure are both
             {.val {range[1]}}.",
        i = "The exposure has too few distinct values between its {.arg alpha}
             and {.code 1 - alpha} quantiles. Use a smaller {.arg alpha}, or
             check that the exposure is continuous."
      ),
      error_class = "propensity_tilt_alpha_error",
      call = call
    )
  }

  # With few units and `alpha` close to 0.5, both quantiles can fall between the
  # same two doses, which leaves no unit for the weights to describe.
  if (!any(kept >= range[1] & kept <= range[2])) {
    lower <- alpha
    upper <- 1 - alpha
    abort(
      c(
        "The dose range for the overlap tilt holds no unit.",
        x = "No unit's dose lies inside the range from {.val {range[1]}} to
             {.val {range[2]}}, the {lower} and {upper} quantiles of the
             exposure.",
        i = "Use a smaller {.arg alpha}."
      ),
      error_class = "propensity_tilt_alpha_error",
      call = call
    )
  }

  range
}

# The density of the exposure at the `alpha` and `1 - alpha` quantiles, which
# the quantile rows of `ipw()` read as the slope of each limit's equation. It is
# a difference quotient of type 7 empirical quantiles at the Hall and Sheather
# bandwidth,
#
#   d = n^(-1/3) qnorm(0.975)^(2/3) (1.5 dnorm(z)^2 / (2 z^2 + 1))^(1/3),
#
# with z = qnorm(alpha), read over [max(p - d, 0), min(p + d, 1)] at each of
# p = alpha and p = 1 - alpha. No working model enters it: the working marginal
# density can be far from the true one in the tail, and a kernel estimate
# overstates a density that is convex there. `d` has no units, so rescaling the
# dose rescales the density exactly.
#
# The bandwidth is the same at both quantiles, since `dnorm(z)` and `z^2` are
# even in `z`, and it is computed once from `alpha`. Computed from `1 - alpha`
# it would be wrong for an `alpha` so small that `1 - alpha` rounds to 1, where
# `qnorm()` is infinite. For a smaller `alpha` still, `d` is below the spacing
# of doubles near 1, and `1 - alpha - d` rounds to 1 as well: the upper interval
# then has no width and there is no quotient to take, which is refused.
#
# Where both ends of the interval are the same dose, which heaped doses give,
# the quotient is infinite: the empirical quantile does not move when units are
# removed. `ipw()` holds such a limit fixed.
tilt_quantile_density <- function(
  exposure,
  alpha,
  call = rlang::caller_env()
) {
  exposure <- exposure[!is.na(exposure)]
  n <- length(exposure)
  z <- stats::qnorm(alpha)
  d <- n^(-1 / 3) *
    stats::qnorm(0.975)^(2 / 3) *
    (1.5 * stats::dnorm(z)^2 / (2 * z^2 + 1))^(1 / 3)

  p <- c(alpha, 1 - alpha)
  lower <- pmax(p - d, 0)
  upper <- pmin(p + d, 1)
  if (any(upper <= lower)) {
    abort(
      c(
        "{.fun ipw} can't estimate the density of the exposure at the limits \
        of the dose range for {.code alpha = {alpha}}.",
        x = "The density is read over an interval of probabilities around \
        each limit, and at this {.arg alpha} and {n} unit{?s} the interval is \
        too narrow to be represented in double precision.",
        i = "Use {.code alpha = 0} to keep every dose, or a larger \
        {.arg alpha}."
      ),
      error_class = "propensity_tilt_alpha_error",
      call = call
    )
  }

  q_lower <- stats::quantile(exposure, lower, type = 7, names = FALSE)
  q_upper <- stats::quantile(exposure, upper, type = 7, names = FALSE)
  (upper - lower) / (q_upper - q_lower)
}

check_tilt_alpha <- function(alpha, call = rlang::caller_env()) {
  valid <- is.numeric(alpha) &&
    length(alpha) == 1 &&
    is.finite(alpha) &&
    alpha >= 0 &&
    alpha < 0.5

  if (valid) {
    return(invisible(TRUE))
  }

  # The name the value bullet's templates are written against.
  x <- alpha

  abort(
    c(
      "{.arg alpha} must be a single number at least 0 and less than 0.5.",
      x = density_value_bullet(alpha),
      i = "The dose range runs from the {.arg alpha} to the {.code 1 - alpha}
           quantile of the exposure, so {.arg alpha} is a proportion below one
           half. Use 0 for no trimming."
    ),
    error_class = "propensity_tilt_alpha_error",
    call = call
  )
}

# `alpha` trims the range of a continuous exposure, so a binary or categorical
# exposure has no use for it. The default is let through, since a caller who
# wrote nothing did not ask for a dose range.
check_tilt_alpha_unused <- function(
  alpha,
  exposure_type,
  call = rlang::caller_env()
) {
  if (identical(alpha, 0.01)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg alpha} applies only to a continuous exposure.",
      x = "It is {.val {alpha}}, and the exposure is {exposure_type}.",
      i = "Overlap weights for a binary or categorical exposure use no dose
           range. Leave {.arg alpha} at its default."
    ),
    error_class = "propensity_tilt_alpha_error",
    call = call
  )
}

# ---- refusals ----------------------------------------------------------------

# A kernel estimate is read through `stats::approxfun()` on a fit by
# `stats::density()`, and beyond about eight bandwidths from the residuals it was
# fit on, the estimate is rounding error of the fast Fourier transform: values
# near 1e-17, and exact zeros. The tilt integral divides by the conditional
# density over the whole dose range, which for many units reaches that far.
check_tilt_density <- function(density, call = rlang::caller_env()) {
  if (!identical(density$family, "kernel")) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "Overlap weights for a continuous exposure do not support a kernel
       density.",
      x = "The tilt integrates the conditional density over the whole dose
           range, far beyond the residuals a kernel estimate is fit on.",
      i = "Use a parametric family such as {.fun dens_normal} or
           {.fun dens_t}, or {.fun wt_dose_overlap}, which reads the density at
           observed doses only."
    ),
    error_class = "propensity_tilt_kernel_error",
    call = call
  )
}

# With `alpha = 0` the tilt integrates over every dose, and the integral is
# finite only where the tail of f(a)^2 / f(a | x) is integrable. That is read
# from the family's tails rather than numerically: integrating over wider and
# wider ranges cannot tell a slowly diverging integral from a converging one.
#
# - Normal: finite while the marginal variance is below twice every unit's
#   conditional variance (Lemma 1).
# - Student's t: always, since the heavy tails cancel.
# - Laplace: finite while the marginal scale is below twice every unit's
#   conditional scale.
# - A density function: its tails are unknown.
# - The integrated numerator: the marginal is a finite mixture of the
#   conditionals. For the normal, t, and Laplace families the integral is then
#   finite in every sample whether or not it is finite in the population. A
#   density function that is zero on part of the line, such as a uniform one,
#   can make it infinite in the sample too. Neither tells the population's
#   integral, so the case is refused whatever the family.
check_tilt_divergence <- function(
  density,
  numerator,
  sigma,
  sigma_a,
  call = rlang::caller_env()
) {
  check_tilt_density(density, call = call)

  header <- "The overlap tilt does not exist without trimming for this
             exposure."
  remedy <- "Use {.arg alpha} greater than 0, such as the default 0.01. The
             trimming level is part of the estimand."

  if (identical(numerator, "integrated")) {
    abort(
      c(
        header,
        x = "With {.arg numerator} = {.val integrated} the package cannot tell
             whether the integral over every dose is finite.",
        i = "The integrated marginal density is an average of the conditional
             densities. For the normal, t, and Laplace families that makes the
             integral finite in every sample, whether or not it is finite in
             the population. A density that is zero on part of the line can
             make it infinite.",
        i = remedy
      ),
      error_class = "propensity_tilt_divergent_error",
      call = call
    )
  }

  narrowest <- min(sigma, na.rm = TRUE)

  # With one scale for every unit, the ratio of the conditional variance to the
  # marginal one is the share of the exposure's variance the dose model leaves
  # unexplained. With a scale per unit, the narrowest scale is only the one
  # that decides whether the integral is finite.
  varying <- length(unique(sigma[!is.na(sigma)])) > 1
  which_scale <- if (varying) "the smallest conditional" else "the conditional"

  if (identical(density$family, "normal")) {
    if (sigma_a^2 < 2 * narrowest^2) {
      return(invisible(TRUE))
    }

    var_a <- signif(sigma_a^2, 3)
    var_d <- signif(narrowest^2, 3)
    r2 <- round(100 * (1 - narrowest^2 / sigma_a^2))

    why <- if (varying) {
      "With {.code alpha = 0} the tilt integrates over every dose, and that
       integral is finite only while the marginal variance stays below twice
       every unit's conditional variance."
    } else {
      "With {.code alpha = 0} the tilt integrates over every dose, and that
       integral is finite only while the marginal variance stays below twice
       the conditional one. The dose model explains {r2}% of the exposure's
       variance; the limit is 50%."
    }

    abort(
      c(
        header,
        x = "The marginal variance of the exposure is {var_a}, which is at
             least twice {which_scale} variance {var_d}.",
        i = why,
        i = remedy
      ),
      error_class = "propensity_tilt_divergent_error",
      call = call
    )
  }

  if (identical(density$family, "laplace")) {
    if (sigma_a < 2 * narrowest) {
      return(invisible(TRUE))
    }

    scale_a <- signif(sigma_a, 3)
    scale_d <- signif(narrowest, 3)
    each <- if (varying) {
      "every unit's conditional scale"
    } else {
      "the conditional one"
    }
    laplace_why <- paste(
      "With {.code alpha = 0} the tilt integrates over every dose, and under",
      "the Laplace family that integral is finite only while the marginal",
      "scale stays below twice",
      paste0(each, ".")
    )

    abort(
      c(
        header,
        x = "The marginal scale of the exposure is {scale_a}, which is at least
             twice {which_scale} scale {scale_d}.",
        i = laplace_why,
        i = remedy
      ),
      error_class = "propensity_tilt_divergent_error",
      call = call
    )
  }

  if (identical(density$family, "t")) {
    return(invisible(TRUE))
  }

  abort(
    c(
      header,
      x = "The package cannot tell whether the integral over every dose is
           finite for a density written as a function.",
      i = "With {.code alpha = 0} the tilt integrates over every dose. Whether
           that integral is finite depends on the tails of the density, which
           the package can read only for the normal, t, and Laplace families.",
      i = remedy
    ),
    error_class = "propensity_tilt_divergent_error",
    call = call
  )
}

# A unit whose conditional density is zero somewhere in the range where the
# marginal density is not has an infinite integral and a tilt of zero: it has
# no chance of some doses in the range, and its weight is zero. When that is
# true of every unit, there is nothing left to weight.
#
# An integral of zero is the opposite case. The integrand is zero only where
# the marginal density is, so an integral of zero means the marginal density is
# zero over the whole range, and the tilt is infinite for every unit.
check_tilt_support <- function(log_i, dose_range, call = rlang::caller_env()) {
  known <- log_i[!is.na(log_i)]

  where <- if (all(is.finite(dose_range))) {
    lower <- signif(dose_range[1], 3)
    upper <- signif(dose_range[2], 3)
    paste("from", lower, "to", upper)
  } else {
    "over every dose"
  }

  if (any(known == -Inf)) {
    abort(
      c(
        "The overlap tilt is infinite.",
        x = "The marginal density of the exposure is zero over the whole dose
             range, {where}.",
        i = "The tilt divides by an integral of the squared marginal density
             over the range, which is zero. The marginal density is read in
             the same family as the conditional one, at the mean and standard
             deviation of the exposure. Use a family whose support covers the
             observed doses."
      ),
      error_class = "propensity_tilt_support_error",
      call = call
    )
  }

  if (length(known) == 0 || !all(known == Inf)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "The overlap tilt is zero for every unit.",
      x = "No unit has a positive conditional density over the whole dose
           range, {where}.",
      i = "A unit whose conditional density is zero at some dose in the range
           has no chance of that dose, and its tilt is zero. Use a family with
           heavier tails, or a larger {.arg alpha} to narrow the range."
    ),
    error_class = "propensity_tilt_support_error",
    call = call
  )
}

# ---- the integral ------------------------------------------------------------

# The log of the integral for each unit. `mu` and `sigma` are the conditional
# means and scales (`sigma` one number or one per unit), `mu_a` and `sigma_a`
# the location and scale of the marginal density in the same family, and
# `dose_range` the range from `tilt_dose_range()`.
#
# `mu_avg` switches to the integrated numerator: the marginal density is then
# the average of the conditional densities at the fitted means `mu_avg`, with
# the one scale `sigma`, and `mu_a` and `sigma_a` are not read. The average is
# evaluated exactly wherever the integral reads it.
#
# `step` freezes the quadrature at one level instead of refining it until every
# unit has converged. A caller that evaluates the integral again at nearby
# parameters needs one rule throughout, or the difference between two
# evaluations would carry the change of rule.
#
# Returns `log_i`, missing for a unit with no fitted mean, and `step`, the step
# of the last level the quadrature reached, or `NULL` for a closed form.
tilt_log_integral <- function(
  mu,
  sigma,
  density,
  mu_a,
  sigma_a,
  dose_range,
  step = NULL,
  mu_avg = NULL,
  call = rlang::caller_env()
) {
  check_tilt_density(density, call = call)

  integrated <- !is.null(mu_avg)
  whole_line <- all(is.infinite(dose_range))
  if (whole_line) {
    numerator <- if (integrated) "integrated" else "marginal"
    check_tilt_divergence(density, numerator, sigma, sigma_a, call = call)
  }

  out <- if (integrated && identical(density$family, "laplace")) {
    list(
      log_i = tilt_log_integral_laplace_mixture(mu, sigma, mu_avg, dose_range),
      step = NULL
    )
  } else if (identical(density$family, "laplace")) {
    list(
      log_i = tilt_log_integral_laplace(mu, sigma, mu_a, sigma_a, dose_range),
      step = NULL
    )
  } else if (whole_line && identical(density$family, "normal")) {
    list(
      log_i = tilt_log_integral_normal_line(mu, sigma, mu_a, sigma_a),
      step = NULL
    )
  } else {
    tilt_quadrature(
      mu,
      sigma,
      density,
      mu_a,
      sigma_a,
      dose_range,
      step = step,
      mu_avg = mu_avg,
      call = call
    )
  }

  check_tilt_support(out$log_i, dose_range, call = call)

  out
}

# The quadrature, level by level. The first level reads every node; each later
# level halves the step and reads only the nodes it adds, since a node's weight
# is proportional to the step and the sum over the old nodes at the new step is
# half their sum at the old one.
#
# Every unit is read at every level until all have converged, and every unit's
# value is the one from the last level reached. So the integral comes from one
# rule for all units, which a caller can then freeze with `step`.
tilt_quadrature <- function(
  mu,
  sigma,
  density,
  mu_a,
  sigma_a,
  dose_range,
  step = NULL,
  mu_avg = NULL,
  call = rlang::caller_env()
) {
  n <- length(mu)
  sigma_avg <- sigma[1]
  sigma <- rep_len(sigma, n)
  present <- !is.na(mu) & !is.na(sigma)

  steps <- if (is.null(step)) tilt_steps else tilt_steps[tilt_steps >= step]

  log_i <- NULL
  change <- NULL
  for (level in steps) {
    nodes <- tilt_nodes(
      level,
      dose_range,
      density,
      mu_a,
      sigma_a,
      new_only = !is.null(log_i),
      mu_avg = mu_avg,
      sigma_avg = sigma_avg
    )
    sums <- tilt_log_sums(
      nodes$dose,
      nodes$log_const,
      mu[present],
      sigma[present],
      density,
      call = call
    )

    if (is.null(log_i)) {
      log_i <- sums
      next
    }

    previous <- log_i
    log_i <- log_add_exp(previous + log(0.5), sums)

    if (is.null(step)) {
      change <- tilt_change(previous, log_i)
      if (all(change <= tilt_tolerance)) {
        break
      }
    }
  }

  if (!is.null(change) && any(change > tilt_tolerance)) {
    tilt_unconverged(change, density, call = call)
  }

  out <- rep(NA_real_, n)
  out[present] <- log_i

  list(log_i = out, step = level)
}

# The change in each unit's log integral between two levels. A unit whose
# integral is infinite at both has settled, though the difference of the two is
# not a number.
tilt_change <- function(previous, current) {
  change <- abs(current - previous)
  change[is.infinite(current) & current == previous] <- 0
  change
}

# A unit still changing after the last level. A built-in family has a smooth
# density, so any remaining change means the rule did not resolve the
# integrand. A density function may have a kink, which slows the quadrature
# but leaves its value usable up to `tilt_fn_tolerance`.
tilt_unconverged <- function(change, density, call = rlang::caller_env()) {
  n_units <- sum(change > tilt_tolerance)
  worst <- format(signif(max(change), 2))
  nodes <- length(seq(-tilt_t_max, tilt_t_max, by = min(tilt_steps)))
  written <- identical(density$family, "function")

  if (written && max(change) <= tilt_fn_tolerance) {
    warn(
      c(
        "The overlap tilt integral is accurate only to about {worst} in the
         log for {n_units} unit{?s}.",
        i = "The integral is refined until the log of each unit's integral
             changes by at most 1e-9. For a density written as a function, a
             remaining change of up to 1e-4 is accepted.",
        i = "A density with a kink converges slowly. A smooth density gives the
             tilt to full precision."
      ),
      warning_class = "propensity_tilt_accuracy_warning",
      call = call
    )
    return(invisible(FALSE))
  }

  remedy <- if (written) {
    "A density with a kink or a jump converges slowly. Use a smooth density,
     or a built-in family such as {.fun dens_laplace}, whose integral is
     computed exactly."
  } else if (identical(density$family, "t")) {
    "The conditional density is so much narrower than the dose range that
     the integral lies in a layer too thin for the quadrature. A t density
     with fewer degrees of freedom has heavier tails, which widen it."
  } else {
    "The conditional density is so much narrower than the dose range that
     the integral lies in a layer too thin for the quadrature. A family with
     heavier tails, such as {.fun dens_t}, widens it."
  }

  abort(
    c(
      "The overlap tilt integral did not converge.",
      x = "The log of the integral changed by up to {worst} for {n_units}
           unit{?s} between the last two levels of the quadrature.",
      i = "The integral is refined to {nodes} nodes, until the log of every
           unit's integral changes by at most 1e-9.",
      i = remedy
    ),
    error_class = "propensity_tilt_quadrature_error",
    call = call
  )
}

# The nodes of one level of the rule, with the log of each node's weight on the
# dose scale and `log_const`, the part of the log integrand every unit shares:
# the log weight plus twice the log marginal density.
#
# On a finite range the rule is tanh-sinh on [lo, hi]. The node for t is placed
# at its distance from the nearer end, never as a difference from the far end,
# so that nodes close to an end do not cancel to the end itself. The nodes
# crowd toward both ends at a double-exponential rate, which resolves the
# boundary layer the integrand has when the conditional density is much
# narrower than the marginal one.
#
# Over the whole line, for Student's t, the same rule runs on the quantile scale
# p in (0, 1), where the integrand f(a) / f(a | x) tends to a constant at both
# ends. A node above the middle comes from the upper tail of the distribution at
# its distance from 1, since 1 minus that distance can round to exactly 1 and
# put the node at infinity. The weight on the dose scale is the weight in p
# divided by f(a).
#
# `new_only` returns only the nodes this level adds to the one before it. With
# `mu_avg` the marginal density at each node is the exact average of the
# conditional densities at the fitted means `mu_avg`, with the scale
# `sigma_avg`; the whole line never reaches the rule with it.
tilt_nodes <- function(
  step,
  dose_range,
  density,
  mu_a,
  sigma_a,
  new_only = FALSE,
  mu_avg = NULL,
  sigma_avg = NULL
) {
  t <- seq(-tilt_t_max, tilt_t_max, by = step)
  if (new_only) {
    t <- t[c(FALSE, TRUE)]
  }

  u <- (pi / 2) * sinh(t)
  share <- 1 / (1 + exp(2 * abs(u)))
  log_unit_weight <- log(pi / 4) + log(cosh(t)) - 2 * log(cosh(u)) + log(step)

  if (all(is.finite(dose_range))) {
    lo <- dose_range[1]
    hi <- dose_range[2]
    width <- hi - lo

    dose <- ifelse(t < 0, lo + width * share, hi - width * share)
    log_weight <- log(width) + log_unit_weight
    log_f_a <- if (is.null(mu_avg)) {
      density_log_eval(density, (dose - mu_a) / sigma_a) - log(sigma_a)
    } else {
      tilt_log_mixture(dose, mu_avg, sigma_avg, density)
    }

    return(list(
      dose = dose,
      log_weight = log_weight,
      log_const = log_weight + 2 * log_f_a
    ))
  }

  df <- density$params$df
  quantile <- ifelse(
    t < 0,
    stats::qt(share, df),
    stats::qt(share, df, lower.tail = FALSE)
  )
  log_f_a <- density_log_eval(density, quantile) - log(sigma_a)

  list(
    dose = mu_a + sigma_a * quantile,
    log_weight = log_unit_weight - log_f_a,
    log_const = log_unit_weight + log_f_a
  )
}

# The log of the sum over the nodes of exp(log_const - log f(a | x_i)) for each
# unit, summed on the log scale. The conditional density is evaluated over the
# nodes and a block of units at a time, so that no block holds more than
# `tilt_block_cells` cells.
#
# Where the marginal density is zero the integrand is zero whatever the
# conditional density is, and where the conditional density alone is zero the
# integrand is infinite, so the unit's integral is too.
tilt_log_sums <- function(
  dose,
  log_const,
  mu,
  sigma,
  density,
  call = rlang::caller_env()
) {
  n <- length(mu)
  out <- numeric(n)
  if (n == 0) {
    return(out)
  }

  k <- length(dose)
  sigma <- rep_len(sigma, n)
  no_mass <- log_const == -Inf
  block <- max(1, floor(tilt_block_cells / k))

  for (first in seq(1, n, by = block)) {
    units <- first:min(n, first + block - 1)
    scale <- rep(sigma[units], each = k)

    z <- outer(dose, mu[units], "-") / scale
    log_cond <- density_log_eval(density, as.vector(z), call = call) -
      log(scale)

    terms <- log_const - matrix(log_cond, nrow = k)
    terms[no_mass, ] <- -Inf

    out[units] <- col_log_sum_exp(terms)
  }

  out
}

# The log of the integrated marginal density at each dose: the average over the
# fitted means `mu_avg` of the conditional density with the one scale `sigma`,
# summed on the log scale. The density is evaluated over the doses and a block
# of means at a time, so that no block holds more than `tilt_block_cells`
# cells.
tilt_log_mixture <- function(dose, mu_avg, sigma, density) {
  k <- length(dose)
  n <- length(mu_avg)
  block <- max(1, floor(tilt_block_cells / k))

  out <- rep(-Inf, k)
  for (first in seq(1, n, by = block)) {
    means <- mu_avg[first:min(n, first + block - 1)]
    z <- outer(means, dose, function(m, a) (a - m) / sigma)
    log_dens <- matrix(
      density_log_eval(density, as.vector(z)),
      nrow = length(means)
    )
    out <- log_add_exp(out, col_log_sum_exp(log_dens))
  }

  out - log(n) - log(sigma)
}

# The log of the column sums of exp(m), taken against each column's largest
# value so that nothing overflows or underflows. A column whose largest value is
# infinite sums to that infinity.
col_log_sum_exp <- function(m) {
  top <- m[1, ]
  for (r in seq_len(nrow(m))[-1]) {
    top <- pmax(top, m[r, ])
  }

  out <- top
  finite <- is.finite(top)
  if (any(finite)) {
    shifted <- m[, finite, drop = FALSE] - rep(top[finite], each = nrow(m))
    out[finite] <- top[finite] + log(colSums(exp(shifted)))
  }

  out
}

# log(exp(x) + exp(y)), elementwise, without overflow.
log_add_exp <- function(x, y) {
  top <- pmax(x, y)
  out <- top
  finite <- is.finite(top)
  out[finite] <- top[finite] +
    log(exp(x[finite] - top[finite]) + exp(y[finite] - top[finite]))
  out
}

# ---- closed forms ------------------------------------------------------------

# The normal family over the whole line, Lemma 1's closed form with its
# constant. With d_i = mu_i - mu_a,
#
#   log I_i = 2 log(sigma) - log(sigma_a) - log(2 sigma^2 - sigma_a^2) / 2
#             + d_i^2 / (2 sigma^2 - sigma_a^2),
#
# defined while the marginal variance is below twice the conditional one, which
# `check_tilt_divergence()` has established.
tilt_log_integral_normal_line <- function(mu, sigma, mu_a, sigma_a) {
  gap <- 2 * sigma^2 - sigma_a^2
  d <- mu - mu_a

  2 * log(sigma) - log(sigma_a) - 0.5 * log(gap) + d^2 / gap
}

# The Laplace family, on a finite range or the whole line. The log integrand
#
#   L_i(a) = -2 |a - mu_a| / sigma_a + |a - mu_i| / sigma + c_i
#
# is piecewise linear with kinks at mu_a and mu_i, so the range splits into at
# most three pieces, on each of which the integral of exp(L_i) is exact. The
# quadrature is not used: a kink would slow it to a crawl.
tilt_log_integral_laplace <- function(mu, sigma, mu_a, sigma_a, dose_range) {
  n <- length(mu)
  sigma <- rep_len(sigma, n)
  lo <- dose_range[1]
  hi <- dose_range[2]

  log_integrand <- function(a) {
    -2 *
      abs(a - mu_a) /
      sigma_a +
      abs(a - mu) / sigma +
      log(2 * sigma) -
      2 * log(2 * sigma_a)
  }

  first <- pmin(pmax(pmin(mu, mu_a), lo), hi)
  second <- pmin(pmax(pmax(mu, mu_a), lo), hi)

  piece <- function(from, to) {
    width <- to - from

    # A point inside the piece, where the signs of a - mu_a and a - mu_i are
    # those of the whole piece.
    inside <- ifelse(
      is.finite(from) & is.finite(to),
      (from + to) / 2,
      ifelse(is.finite(from), from + 1, to - 1)
    )
    slope <- -2 * sign(inside - mu_a) / sigma_a + sign(inside - mu) / sigma

    # The integral of an exponential in the dose, written against the end of
    # the piece where the integrand is largest. An infinite piece has its
    # largest value at its finite end, since the integral over the line exists.
    end <- ifelse(slope > 0, to, from)
    sloped <- log_integrand(end) +
      log(-expm1(-abs(slope) * width)) -
      log(abs(slope))
    flat <- log_integrand(inside) + log(width)

    ifelse(width > 0, ifelse(slope == 0, flat, sloped), -Inf)
  }

  log_add_exp(
    log_add_exp(piece(rep(lo, n), first), piece(first, second)),
    piece(second, rep(hi, n))
  )
}

# The Laplace family with the integrated numerator, on a finite range. The
# conditional densities share the scale `sigma`, so with
# F(a) = mean_j exp(-|a - m_j| / sigma) over the fitted means m_j in `mu_avg`,
#
#   I_i = (1 / 2) integral of exp(|a - mu_i| / sigma) F(a)^2 da / sigma.
#
# The means inside the range split it into segments on none of which F has a
# kink. On a segment of width x sigma, with u = (a - left end) / sigma,
# F = A exp(-u) + B exp(u), and the integral of F^2 against exp(u) or exp(-u)
# is exact. A unit's own kink at mu_i splits one more segment, so each
# integral is a sum of exact pieces, taken on the log scale: the quadrature
# would crawl across one kink for every mean in the range.
tilt_log_integral_laplace_mixture <- function(mu, sigma, mu_avg, dose_range) {
  lo <- dose_range[1]
  hi <- dose_range[2]
  log_n <- log(length(mu_avg))

  inside <- mu_avg[mu_avg > lo & mu_avg < hi]
  knots <- sort(unique(inside))
  ends <- c(lo, knots, hi)
  k <- length(ends) - 1
  left <- ends[-(k + 1)]
  width <- diff(ends) / sigma

  # The means at each interior end, which join F's left half as a segment
  # passes them and leave its right half.
  log_at <- log(tabulate(match(inside, knots), length(knots))) - log_n

  # log A on each segment, read at its left end, and log B', read at its right
  # end, so that B = B' exp(-x).
  log_a <- numeric(k)
  log_a[1] <- log_mean_exp(ifelse(mu_avg <= lo, (mu_avg - lo) / sigma, -Inf))
  for (j in seq_len(k)[-1]) {
    log_a[j] <- log_add_exp(log_a[j - 1] - width[j - 1], log_at[j - 1])
  }

  log_b_end <- numeric(k)
  log_b_end[k] <- log_mean_exp(
    ifelse(mu_avg >= hi, (hi - mu_avg) / sigma, -Inf)
  )
  for (j in rev(seq_len(k))[-1]) {
    log_b_end[j] <- log_add_exp(log_b_end[j + 1] - width[j + 1], log_at[j])
  }
  log_b <- log_b_end - width

  # Each segment whole, against exp(-u) and against exp(u), accumulated from
  # the left for the doses below a unit's mean and from the right for those
  # above it. Each term is written against the range's end it accumulates
  # from.
  down <- laplace_segment_log(log_a, log_b, width, rising = FALSE)
  up <- laplace_segment_log(log_a, log_b, width, rising = TRUE)
  from_lo <- laplace_log_cumsum(down - (left - lo) / sigma)
  from_hi <- rev(laplace_log_cumsum(rev(up - (hi - left) / sigma)))

  n <- length(mu)
  out <- rep(NA_real_, n)
  present <- !is.na(mu)
  m <- mu[present]

  kink <- pmin(pmax(m, lo), hi)
  seg <- pmin(findInterval(kink, ends), k)
  offset <- (kink - left[seg]) / sigma
  rest <- width[seg] - offset

  terms <- cbind(
    (m - lo) / sigma + c(-Inf, from_lo)[seg],
    (m - left[seg]) /
      sigma +
      laplace_segment_log(log_a[seg], log_b[seg], offset, rising = FALSE),
    (kink - m) /
      sigma +
      laplace_segment_log(
        log_a[seg] - offset,
        log_b[seg] + offset,
        rest,
        rising = TRUE
      ),
    (hi - m) / sigma + c(from_hi, -Inf)[seg + 1]
  )

  out[present] <- col_log_sum_exp(t(terms)) - log(2)
  out
}

# The log of the integral over u in [0, x] of (A exp(-u) + B exp(u))^2 against
# exp(u) (`rising`) or exp(-u), from log A and log B.
laplace_segment_log <- function(log_a, log_b, x, rising) {
  terms <- if (rising) {
    cbind(
      2 * log_a + log1mexp(x),
      log(2) + log_a + log_b + x + log1mexp(x),
      2 * log_b + 3 * x + log1mexp(3 * x) - log(3)
    )
  } else {
    cbind(
      2 * log_a + log1mexp(3 * x) - log(3),
      log(2) + log_a + log_b + log1mexp(x),
      2 * log_b + x + log1mexp(x)
    )
  }

  col_log_sum_exp(t(terms))
}

# log(1 - exp(-x)) for x >= 0, which is -Inf at 0.
log1mexp <- function(x) {
  ifelse(x > log(2), log1p(-exp(-x)), log(-expm1(-x)))
}

# The running log of the sum of exp(x).
laplace_log_cumsum <- function(x) {
  out <- x
  for (j in seq_along(x)[-1]) {
    out[j] <- log_add_exp(out[j - 1], x[j])
  }
  out
}
