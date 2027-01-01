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

# ---- the stacked system of ipw() ---------------------------------------------

# The data of the design's hand-built stack (`gen()` of `s2-stack.R`), copied
# so that a seed named in a test is the seed the design measured: five standard
# normal covariates, the first exponential less one in the skewed scenario, a
# dose linear in them with normal errors, the paper's outcome, and `G` clusters
# of `m` units in order.
tilt_stack_data <- function(
  seed,
  scenario = c("good", "r35", "moderate", "skew"),
  G = 100,
  m = 10
) {
  scenario <- rlang::arg_match(scenario)
  base <- c(1.2, 1.2, 0.6, 0, 0)
  setting <- switch(
    scenario,
    good = list(coef = c(0.5, 0.5, 0, 0, 0), s = 1.5, skew = FALSE),
    r35 = list(coef = 0.4 * base, s = 1, skew = FALSE),
    moderate = list(coef = base, s = 1, skew = FALSE),
    skew = list(coef = c(1.2, 0.5, 0, 0, 0), s = 1, skew = TRUE)
  )

  withr::with_seed(seed, {
    n <- G * m
    x <- matrix(
      stats::rnorm(n * 5),
      n,
      5,
      dimnames = list(NULL, paste0("x", 1:5))
    )
    if (setting$skew) {
      x[, 1] <- stats::rexp(n) - 1
    }
    a <- drop(x %*% setting$coef) + setting$s * stats::rnorm(n)
    y <- 1 +
      0.6 * a +
      0.4 * a * x[, 1] +
      x[, 2] -
      0.3 * x[, 3]^2 +
      stats::rnorm(n)

    data.frame(x, a = a, y = y, g = rep(seq_len(G), each = m))
  })
}

# The log tilt of the normal family for every unit, from a tanh-sinh rule of
# fixed step on [lo, hi] (`log_h()` of `s2-stack.R`), written out here with no
# code shared with the package. With `integrated`, the marginal density at
# each node is the average of the conditional densities of every unit there.
tilt_stack_log_h <- function(
  mu,
  s,
  lo,
  hi,
  mu_a,
  sigma_a,
  h = 1 / 16,
  integrated = FALSE
) {
  t <- seq(-3.2, 3.2, by = h)
  u <- (pi / 2) * sinh(t)
  half <- (hi - lo) / 2
  d <- half * 2 / (1 + exp(2 * abs(u)))
  nodes <- ifelse(t < 0, lo + d, hi - d)
  log_w <- log(half * (pi / 2) * cosh(t) / cosh(u)^2 * h)

  z2 <- outer(mu, nodes, "-")^2 / (2 * s^2)
  log_f <- if (integrated) {
    log(colMeans(exp(-z2))) - log(s) - 0.5 * log(2 * pi)
  } else {
    stats::dnorm(nodes, mu_a, sigma_a, log = TRUE)
  }
  terms <- z2 +
    rep(2 * log_f + log_w + log(s) + 0.5 * log(2 * pi), each = length(mu))
  top <- terms[cbind(seq_along(mu), max.col(terms, "first"))]
  -(top + log(rowSums(exp(terms - top))))
}

# One fit of the hand-built stack (`ato_fit()` of `s2-stack.R`): the dose model
# `a ~ x1 + ... + x5`, the pooled conditional scale, the marginal moments, the
# dose range at `alpha`, the in-range set, and the slope of `y ~ a` under the
# overlap weights. `q` and `inside` hold the range and the set where given.
#
# With `integrated`, the marginal density is the average of the conditional
# densities: exact at the nodes of the tilt integral, and at each unit's own
# dose the average on a 50-point grid spanning the doses, interpolated by the
# `"fmm"` spline (`mix_spline()` of `s2-stack.R`).
tilt_stack_fit <- function(
  data,
  q = NULL,
  inside = NULL,
  alpha = 0.01,
  integrated = FALSE
) {
  fit <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  mu <- unname(stats::fitted(fit))
  s <- sqrt(mean(stats::residuals(fit)^2))
  mu_a <- mean(data$a)
  sigma_a <- sqrt(mean((data$a - mu_a)^2))
  if (is.null(q)) {
    q <- stats::quantile(
      data$a,
      c(alpha, 1 - alpha),
      type = 7,
      names = FALSE
    )
  }
  if (is.null(inside)) {
    inside <- data$a >= q[1] & data$a <= q[2]
  }

  log_h <- tilt_stack_log_h(
    mu,
    s,
    q[1],
    q[2],
    mu_a,
    sigma_a,
    integrated = integrated
  )
  f_a <- if (integrated) {
    hand_integrated_marginal(data$a, mu, s)
  } else {
    stats::dnorm(data$a, mu_a, sigma_a)
  }
  w <- inside *
    exp(log_h - max(log_h[inside])) *
    f_a /
    stats::dnorm(data$a, mu, s)
  slope <- stats::coef(stats::lm(y ~ a, data = data, weights = w))[["a"]]

  list(slope = slope, weights = w, q = q, inside = inside)
}

# The brute-force delete-one-cluster jackknife of the slope, refitting the
# stack without each cluster of `g` in turn. `hold` says what is held at its
# full-sample value in every refit: the in-range set (`"limits"`), the set and
# the dose range (`"frozen"`), or nothing (`"none"`).
tilt_refit_jackknife <- function(
  data,
  hold = c("limits", "frozen", "none"),
  alpha = 0.01,
  integrated = FALSE
) {
  hold <- rlang::arg_match(hold)
  full <- tilt_stack_fit(data, alpha = alpha, integrated = integrated)
  clusters <- sort(unique(data$g))

  slopes <- vapply(
    clusters,
    function(j) {
      keep <- data$g != j
      switch(
        hold,
        limits = tilt_stack_fit(
          data[keep, ],
          inside = full$inside[keep],
          alpha = alpha,
          integrated = integrated
        ),
        frozen = tilt_stack_fit(
          data[keep, ],
          q = full$q,
          inside = full$inside[keep],
          alpha = alpha,
          integrated = integrated
        ),
        none = tilt_stack_fit(
          data[keep, ],
          alpha = alpha,
          integrated = integrated
        )
      )$slope
    },
    numeric(1)
  )

  n_g <- length(clusters)
  sqrt((n_g - 1) / n_g * sum((slopes - mean(slopes))^2))
}

# The integrated marginal density of the normal family at each dose `a`, as
# the weights read it: the average of the conditional densities of the units
# `mu`, of scale `s`, on a grid of 50 points from the smallest dose to the
# largest, interpolated at each dose by the `"fmm"` spline. `exact` takes the
# average at each dose instead.
hand_integrated_marginal <- function(a, mu, s, exact = FALSE) {
  if (exact) {
    return(vapply(
      a,
      function(dose) mean(stats::dnorm(dose, mu, s)),
      numeric(1)
    ))
  }

  grid <- seq(min(a), max(a), length.out = 50)
  on_grid <- vapply(
    grid,
    function(dose) mean(stats::dnorm(dose, mu, s)),
    numeric(1)
  )
  stats::spline(grid, on_grid, xout = a, method = "fmm")$y
}

# Doses and fitted means a long way from zero, with the Laplace density ratio
# under the integrated numerator built by hand. The fitted means span about 0.39
# against a residual scale near 0.15, so they vary by a great deal relative to
# that scale, but by less than 1e-12 of their mean once `shift` is 2^40. Every
# mean and every residual is a multiple of 1 / 512, and the shift is a power of
# two, so each difference between two of them is exact at either offset. The
# ratio is the average of the conditional densities on a grid of 50 points from
# the smallest dose to the largest, interpolated at each dose by the `"fmm"`
# spline, over the conditional density at the unit's own mean.
shifted_laplace_data <- function(shift = 0) {
  withr::with_seed(12, {
    mu <- seq(-100, 99) / 512
    a <- mu + sample((-10:10) / 32, 200, replace = TRUE)
  })
  mu <- mu + shift
  a <- a + shift

  s <- mean(abs(a - mu))
  laplace <- function(z) exp(-abs(z) / s) / (2 * s)
  grid <- seq(min(a), max(a), length.out = 50)
  average <- stats::spline(
    grid,
    rowMeans(laplace(outer(grid, mu, "-"))),
    xout = a,
    method = "fmm"
  )$y

  list(mu = mu, a = a, ratio = average / laplace(a - mu))
}

# An intercept-only `lm()` of 500 doses centered at `offset` with standard
# deviation `spread`, and the Laplace density ratio under the integrated
# numerator with no grid: the conditional densities at every fitted mean are
# averaged directly at each unit's own dose, over the conditional density at
# the unit's own fitted mean. The fitted values differ in their last bits at
# these offsets, so the ratio departs from one by that rounding, about 1e-7.
offset_intercept_data <- function(offset, spread) {
  data <- withr::with_seed(1, {
    a <- offset + spread * stats::rnorm(500)
    data.frame(a = a, y = stats::rnorm(500))
  })
  fit <- stats::lm(a ~ 1, data = data)

  a <- data$a
  mu <- as.numeric(stats::fitted(fit))
  s <- mean(abs(a - mu))
  ratio <- rowMeans(exp(-abs(outer(a, mu, "-")) / s)) / exp(-abs(a - mu) / s)

  list(data = data, fit = fit, ratio = ratio)
}

# The two offsets the intercept-only tests read: seconds since 1970, which put
# a dose near 1.7e9, and a dose near 1e7 with a unit spread.
offset_intercept_cases <- list(
  list(offset = 1.7e9, spread = 100),
  list(offset = 1e7, spread = 1)
)

# The density at the `alpha` and `1 - alpha` quantiles of `a` that the quantile
# rows of the stack read: the difference quotient of type-7 empirical quantiles
# at the Hall and Sheather bandwidth, written out from the formula. The
# bandwidth is the same at both quantiles and is computed from `alpha`.
hand_quantile_density <- function(a, alpha) {
  n <- length(a)
  z <- stats::qnorm(alpha)
  d <- n^(-1 / 3) *
    stats::qnorm(0.975)^(2 / 3) *
    (1.5 * stats::dnorm(z)^2 / (2 * z^2 + 1))^(1 / 3)
  vapply(
    c(alpha, 1 - alpha),
    function(p) {
      lo <- max(p - d, 0)
      hi <- min(p + d, 1)
      q <- stats::quantile(a, c(lo, hi), type = 7, names = FALSE)
      (hi - lo) / (q[2] - q[1])
    },
    numeric(1)
  )
}

# The delete-one-cluster standard error of a limit of the dose range that its
# quantile row alone implies: deleting cluster j moves the limit by
# `sum_{i in j} (p - 1{A_i <= q}) / ((n - n_j) f)`.
hand_quantile_se <- function(a, g, q, f) {
  n <- length(a)
  p <- mean(a <= q)
  n_j <- tapply(a, g, length)
  moved <- tapply(p - (a <= q), g, sum) / ((n - n_j) * f)
  n_g <- length(n_j)
  sqrt((n_g - 1) / n_g * sum(moved^2))
}

# ---- dose-overlap weights ------------------------------------------------------

# The slope of `y ~ a` under dose-overlap weights for the normal family,
# written out from the formula with no code shared with the package: the dose
# model `a ~ x1 + ... + x5`, the pooled conditional scale, the marginal
# moments, and the weight `f(A) / (f(A | x) + f(A))`, taken on the log scale.
dose_overlap_stack_fit <- function(data) {
  fit <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  mu <- unname(stats::fitted(fit))
  s <- sqrt(mean(stats::residuals(fit)^2))
  mu_a <- mean(data$a)
  sigma_a <- sqrt(mean((data$a - mu_a)^2))
  w <- stats::plogis(
    stats::dnorm(data$a, mu_a, sigma_a, log = TRUE) -
      stats::dnorm(data$a, mu, s, log = TRUE)
  )
  # The weighted least squares fit is written against the columns, so that a
  # column of `data` named like a local variable is never read in its place.
  slope <- stats::lm.wfit(cbind(1, data$a), data$y, w)$coefficients[[2]]

  list(slope = slope, weights = w)
}

# The brute-force delete-one-cluster jackknife of that slope, refitting
# everything without each cluster of `g` in turn.
dose_overlap_refit_jackknife <- function(data) {
  clusters <- sort(unique(data$g))
  slopes <- vapply(
    clusters,
    function(j) dose_overlap_stack_fit(data[data$g != j, ])$slope,
    numeric(1)
  )

  n_g <- length(clusters)
  sqrt((n_g - 1) / n_g * sum((slopes - mean(slopes))^2))
}

# ---- the paper's targets -------------------------------------------------------

# The doses at which the paper's simulation compares each estimator with its
# target.
paper_doses <- c(-2, 0, 2)

# The paper's targets (`targets()` of `scripts/sim_cow_full.py`) in one of its
# three homoscedastic scenarios, with the true densities and the true quantiles
# of the exposure: `mu_h`, the dose-response curve of the population the
# covariate overlap tilt targets, and `mu_J`, the curve of the bounded joint
# tilt, each at `paper_doses`.
#
# The script averages over 150,000 draws of the covariates. Here each average is
# an integral over one number instead, with no Monte Carlo error. Both tilts
# read the covariates only through the true conditional mean `m = x' coef`,
# which is normal with standard deviation `b`, and given `m` the covariate `x_j`
# is normal with mean `coef_j m / b^2` and variance `1 - coef_j^2 / b^2`. So for
# an average `E_w` under a tilt `w(m)`,
#
#   E_w[x_j]   = coef_j E_w[m] / b^2,
#   E_w[x_j^2] = 1 - coef_j^2 / b^2 + coef_j^2 E_w[m^2] / b^4,
#
# and the paper's outcome has the mean
#
#   mu_w(a) = 1 + 0.6 a + 0.4 a E_w[x_1] + E_w[x_2] - 0.3 E_w[x_3^2].
#
# The integrals over `m` use the composite five-point Gauss-Legendre rule on
# `m_panels` panels from -10 b to 10 b, and the log of the covariate overlap
# tilt at each node is the closed form where it exists and `ref_log_integral()`
# on `panels` panels otherwise. The result is cached, since the slow tests read
# it several times.
paper_targets <- function(name, alpha = 0.01, m_panels = 200, panels = 2^12) {
  key <- paste(name, alpha, m_panels, panels)
  if (!is.null(paper_target_cache[[key]])) {
    return(paper_target_cache[[key]])
  }

  model <- paper_model(name)
  b <- model$b
  s <- model$sigma
  tau <- model$tau
  dose_range <- stats::qnorm(c(alpha, 1 - alpha), 0, tau)

  edges <- seq(-10 * b, 10 * b, length.out = m_panels + 1)
  mid <- (edges[-1] + edges[-(m_panels + 1)]) / 2
  half_width <- (edges[2] - edges[1]) / 2
  m <- as.vector(outer(gauss_legendre_5$x * half_width, mid, "+"))
  log_base <- stats::dnorm(m, 0, b, log = TRUE) +
    log(rep(gauss_legendre_5$w * half_width, times = m_panels))

  # The averages of `m` and `m^2` under the tilt whose log is `log_tilt`.
  tilt_moments <- function(log_tilt) {
    terms <- log_tilt + log_base
    p <- exp(terms - max(terms))
    p <- p / sum(p)
    c(sum(p * m), sum(p * m^2))
  }

  # The curve of the paper's outcome in a population with those moments.
  curve <- function(a, moments) {
    e_x <- model$coef * moments[[1]] / b^2
    e_x2 <- 1 - model$coef^2 / b^2 + model$coef^2 * moments[[2]] / b^4
    1 + 0.6 * a + 0.4 * a * e_x[[1]] + e_x[[2]] - 0.3 * e_x2[[3]]
  }

  log_i <- if (tau^2 < 2 * s^2) {
    closed_log_integral_normal(m, s, 0, tau, dose_range[1], dose_range[2])
  } else {
    vapply(
      m,
      function(mu_i) {
        ref_log_integral(
          normal_log_integrand(mu_i, s, 0, tau),
          dose_range[1],
          dose_range[2],
          panels = panels
        )
      },
      numeric(1)
    )
  }
  tilt <- tilt_moments(-log_i)

  # The joint tilt at dose `a` is `f(a) plogis(log f(a | m) - log f(a))`, and
  # `f(a)` does not depend on `m`.
  mu_j <- vapply(
    paper_doses,
    function(a) {
      log_joint <- stats::plogis(
        stats::dnorm(a, m, s, log = TRUE) - stats::dnorm(a, 0, tau, log = TRUE),
        log.p = TRUE
      )
      curve(a, tilt_moments(log_joint))
    },
    numeric(1)
  )

  out <- list(
    mu_h = curve(paper_doses, tilt),
    mu_j = mu_j,
    tilt_moments = tilt,
    model = model,
    dose_range = dose_range
  )
  paper_target_cache[[key]] <- out
  out
}

paper_target_cache <- new.env(parent = emptyenv())

# The root mean squared errors of the paper's table for the covariate overlap
# tilt (`ato`) and the bounded joint tilt (`dose_overlap`) at `paper_doses`,
# from 300 replicates of 2,000 units.
paper_rmse <- list(
  good = list(
    ato = c(0.088, 0.045, 0.081),
    dose_overlap = c(0.078, 0.047, 0.082)
  ),
  moderate = list(
    ato = c(0.363, 0.064, 0.228),
    dose_overlap = c(0.088, 0.058, 0.074)
  ),
  poor = list(dose_overlap = c(0.104, 0.072, 0.082))
)

# The paper's estimator of a curve at the dose `a0`: the local-linear
# regression of `y` on `a` with a Gaussian kernel of bandwidth 0.7, each unit
# weighted by its weight times its kernel weight (`loclin()` of the script).
paper_local_linear <- function(a0, a, y, w, bandwidth = 0.7) {
  k <- w * exp(-0.5 * ((a - a0) / bandwidth)^2)
  stats::lm.wfit(cbind(1, a - a0), y, k)$coefficients[[1]]
}
