# References for the tests of the overlap tilt of a continuous exposure. None of
# them shares code with the package: the integral is checked against a
# brute-force rule and against closed forms written out here, so a mistake in
# the package's quadrature cannot be repeated in the value it is measured
# against.

# The nodes and weights of the five-point Gauss-Legendre rule on [-1, 1].
gauss_legendre_5 <- local({
  inner <- sqrt(5 - 2 * sqrt(10 / 7)) / 3
  outer <- sqrt(5 + 2 * sqrt(10 / 7)) / 3
  w_inner <- (322 + 13 * sqrt(70)) / 900
  w_outer <- (322 - 13 * sqrt(70)) / 900

  list(
    x = c(-outer, -inner, 0, inner, outer),
    w = c(w_outer, w_inner, 128 / 225, w_inner, w_outer)
  )
})

# The log of the integral of `exp(log_integrand(a))` over [lo, hi], by the
# composite five-point Gauss-Legendre rule with `panels` panels, summed on the
# log scale so that an integrand far below the smallest double is still read.
# `log_integrand` is a function of a vector of doses for one unit.
#
# With 2^15 panels its error in the log of the integral was at most 3.5e-8 in
# every scenario the design measured, and 1e-13 or less in all but the one with
# a conditional scale of 0.05.
ref_log_integral <- function(log_integrand, lo, hi, panels = 2^15) {
  edges <- seq(lo, hi, length.out = panels + 1)
  mid <- (edges[-1] + edges[-(panels + 1)]) / 2
  half_width <- (hi - lo) / panels / 2

  a <- as.vector(outer(gauss_legendre_5$x * half_width, mid, "+"))
  log_w <- log(rep(gauss_legendre_5$w * half_width, times = panels))

  terms <- log_integrand(a) + log_w
  top <- max(terms)
  top + log(sum(exp(terms - top)))
}

# The log integrand of the overlap tilt for one unit under the normal family:
# twice the log marginal density less the log conditional density.
normal_log_integrand <- function(mu_i, sigma, mu_a, sigma_a) {
  force(mu_i)
  function(a) {
    2 *
      stats::dnorm(a, mu_a, sigma_a, log = TRUE) -
      stats::dnorm(a, mu_i, sigma, log = TRUE)
  }
}

# The closed form of the log integral under the normal family, which exists
# while the marginal variance is below twice the conditional one. Over the whole
# line it is the closed form of Lemma 1 with its constant; over [lo, hi] the
# integrand is a normal density times a constant, so the integral over the range
# adds the log of that density's mass there.
closed_log_integral_normal <- function(
  mu,
  sigma,
  mu_a,
  sigma_a,
  lo = -Inf,
  hi = Inf
) {
  stopifnot(all(sigma_a^2 < 2 * sigma^2))

  gap <- 2 * sigma^2 - sigma_a^2
  d <- mu - mu_a
  line <- 2 * log(sigma) - log(sigma_a) - 0.5 * log(gap) + d^2 / gap

  if (is.infinite(lo) && is.infinite(hi)) {
    return(line)
  }

  center <- mu_a - d * sigma_a^2 / gap
  spread <- sqrt(sigma^2 * sigma_a^2 / gap)

  line +
    log(stats::pnorm(hi, center, spread) - stats::pnorm(lo, center, spread))
}

# Three of the paper's four data-generating models
# (`scripts/sim_cow_full.py`), the homoscedastic ones: the exposure is linear in
# five standard normal covariates with normal errors of standard deviation
# `sigma`. `b` is the standard deviation of the true conditional mean and `tau`
# the marginal standard deviation of the exposure, which is normal.
paper_model <- function(name) {
  coef <- switch(
    name,
    poor = c(2, 2, 1, 0, 0),
    moderate = c(1.2, 1.2, 0.6, 0, 0),
    good = c(0.5, 0.5, 0, 0, 0),
    stop("Unknown scenario ", name, call. = FALSE)
  )
  sigma <- switch(name, poor = 0.4, moderate = 1, good = 1.5)
  b <- sqrt(sum(coef^2))

  list(coef = coef, sigma = sigma, b = b, tau = sqrt(b^2 + sigma^2))
}

# Seven fitted means from the center of a normal distribution of means with
# standard deviation `b` to its far tail: the units the design measured the rule
# on.
tilt_units <- function(b) {
  c(0, stats::qnorm(c(0.75, 0.9, 0.99, 0.999, 0.9999)), 4) * b
}

# A sample from one of the paper's four data-generating models
# (`scripts/sim_cow_full.py`): five standard normal covariates, an exposure
# linear in them, and the paper's outcome. `poor`, `moderate`, and `good` have
# normal errors of a fixed standard deviation; `mis` has the moderate scenario's
# mean with an error standard deviation of 0.5 + 0.7 |x1|.
paper_scenario <- function(name, n, seed) {
  withr::with_seed(seed, {
    x <- matrix(stats::rnorm(n * 5), n, 5)
    colnames(x) <- paste0("x", 1:5)

    if (identical(name, "mis")) {
      coef <- paper_model("moderate")$coef
      sd <- 0.5 + 0.7 * abs(x[, 1])
    } else {
      model <- paper_model(name)
      coef <- model$coef
      sd <- model$sigma
    }

    a <- drop(x %*% coef) + sd * stats::rnorm(n)
    y <- 1 +
      0.6 * a +
      0.4 * a * x[, 1] +
      x[, 2] -
      0.3 * x[, 3]^2 +
      stats::rnorm(n)

    data.frame(x, a = a, y = y)
  })
}

# The overlap weights of a continuous exposure under the normal family, written
# out from the formula with no code shared with the package beyond the integral
# itself: the in-range indicator, the tilt relative to its largest in-range
# value, and the ratio of the marginal density to the conditional one, all on
# the log scale. `mu` are the fitted means, and the scales are the pooled root
# mean squares the package estimates by default, unless `sigma` fixes the
# conditional one, as one number or one per unit.
hand_ato_normal <- function(a, mu, alpha = 0.01, sigma = NULL) {
  kept <- !is.na(a) & !is.na(mu)
  if (is.null(sigma)) {
    sigma <- sqrt(mean((a - mu)[kept]^2))
  }
  mu_a <- mean(a[kept])
  sigma_a <- sqrt(mean((a[kept] - mu_a)^2))
  range <- if (alpha == 0) {
    c(-Inf, Inf)
  } else {
    stats::quantile(a[kept], c(alpha, 1 - alpha), type = 7, names = FALSE)
  }
  inside <- kept & a >= range[1] & a <= range[2]

  log_i <- rep(NA_real_, length(a))
  log_i[inside] <- tilt_log_integral(
    mu[inside],
    if (length(sigma) == 1) sigma else sigma[inside],
    dens_normal(),
    mu_a,
    sigma_a,
    range
  )$log_i
  log_tilt_max <- max(-log_i[inside])

  log_w <- -log_i -
    log_tilt_max +
    stats::dnorm(a, mu_a, sigma_a, log = TRUE) -
    stats::dnorm(a, mu, sigma, log = TRUE)

  w <- rep(NA_real_, length(a))
  w[kept] <- 0
  w[inside] <- exp(log_w[inside])

  list(
    weights = w,
    inside = inside,
    log_i = log_i,
    log_tilt_max = log_tilt_max,
    dose_range = range,
    sigma = sigma,
    mu_a = mu_a,
    sigma_a = sigma_a
  )
}
