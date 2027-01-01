# Tests for the integral behind the overlap tilt of a continuous exposure,
#
#   log I_i = log integral over [q_lo, q_hi] of f(a)^2 / f(a | x_i) da,
#
# computed by `tilt_log_integral()`: tanh-sinh quadrature on nodes every unit
# shares, refined level by level, with closed forms for the Laplace family and
# for the normal family over the whole line, and a rule on the quantile scale
# for Student's t over the whole line. Also tested here are the log densities
# the integrand is built from, the dose range, and the refusals of the
# integral's arguments.
#
# Every value is measured against a reference that shares no code with the
# package: the closed forms and the brute-force Gauss-Legendre rule of
# `helper-tilt.R`, or `stats::integrate()` where it resolves the integrand. Each
# tolerance carries the figure the design measured beside it.
#
# The functions are internal, and are called by name the way the rest of the
# suite calls internals.

alpha <- 0.01
gamma <- 1 - 2 * alpha

# The dose range of a normal exposure with mean 0 and standard deviation `tau`:
# its own `alpha` and `1 - alpha` quantiles.
normal_range <- function(tau, level = alpha) {
  stats::qnorm(c(level, 1 - level), 0, tau)
}

# The log integral of the units `mu` under the normal family, with the marginal
# density of mean 0 and standard deviation `tau`.
normal_log_i <- function(mu, sigma, tau, dose_range = normal_range(tau), ...) {
  tilt_log_integral(
    mu = mu,
    sigma = sigma,
    density = dens_normal(),
    mu_a = 0,
    sigma_a = tau,
    dose_range = dose_range,
    ...
  )
}

# The log integral by `stats::integrate()` for one unit, with `log_integrand` a
# function of the dose and the range split at `breaks`.
integrate_log_i <- function(log_integrand, breaks) {
  pieces <- vapply(
    seq_len(length(breaks) - 1),
    function(k) {
      stats::integrate(
        function(a) exp(log_integrand(a)),
        breaks[k],
        breaks[k + 1],
        rel.tol = 1e-12
      )$value
    },
    numeric(1)
  )

  log(sum(pieces))
}

# The log integrand under one family read at its own location and scale for
# the conditional density and for the marginal one.
family_log_integrand <- function(log_g, mu_i, sigma, mu_a, sigma_a) {
  force(mu_i)
  function(a) {
    2 *
      (log_g((a - mu_a) / sigma_a) - log(sigma_a)) -
      (log_g((a - mu_i) / sigma) - log(sigma))
  }
}

log_t4 <- function(z) stats::dt(z, df = 4, log = TRUE)
log_laplace <- function(z) -abs(z) - log(2)

# ---- density_log_eval() ------------------------------------------------------

test_that("density_log_eval() is the log of each family's density", {
  z <- c(-3, -0.5, 0, 1.2, 4)

  expect_equal(density_log_eval(dens_normal(), z), stats::dnorm(z, log = TRUE))
  expect_equal(density_log_eval(dens_t(4), z), stats::dt(z, 4, log = TRUE))
  expect_equal(density_log_eval(dens_laplace(), z), -abs(z) - log(2))
  expect_equal(
    density_log_eval(dens_fn(function(z) stats::dlogis(z)), z),
    stats::dlogis(z, log = TRUE)
  )
})

test_that("density_log_eval() reads the normal family past where dnorm() underflows", {
  z <- c(-50, 40, 100)

  expect_identical(stats::dnorm(z), c(0, 0, 0))
  expect_equal(density_log_eval(dens_normal(), z), -z^2 / 2 - log(2 * pi) / 2)
  expect_true(all(is.finite(density_log_eval(dens_normal(), z))))
})

test_that("density_log_eval() reads a density function's zero as zero density", {
  spec <- dens_fn(function(z) stats::dunif(z, -1, 1))

  expect_identical(
    density_log_eval(spec, c(-2, 0, 3)),
    c(-Inf, log(0.5), -Inf)
  )
  # Every value zero is still a density of zero, not a malformed density.
  expect_identical(density_log_eval(spec, c(-5, 5)), c(-Inf, -Inf))
})

test_that("density_log_eval() reads a kernel at the residuals it was fit on", {
  z <- withr::with_seed(5, stats::rnorm(60))
  spec <- dens_kernel()

  expect_equal(density_log_eval(spec, z), log(density_eval(spec, z)))
})

test_that("density_log_eval() leaves a missing residual missing", {
  expect_identical(
    density_log_eval(dens_fn(function(z) stats::dnorm(z)), c(NA, 0))[1],
    NA_real_
  )
  expect_identical(density_log_eval(dens_normal(), c(NA, 0))[1], NA_real_)
})

test_that("density_log_eval() holds a density function to the output check", {
  expect_error(
    density_log_eval(dens_fn(function(z) -stats::dnorm(z)), c(0, 1)),
    class = "propensity_density_error"
  )
})

# ---- 10.2.1 and 10.2.2: the normal family on a finite range -----------------

test_that("the normal integral agrees with its closed form under good overlap", {
  model <- paper_model("good")
  mu <- tilt_units(model$b)
  range <- normal_range(model$tau)

  out <- normal_log_i(mu, model$sigma, model$tau)
  closed <- closed_log_integral_normal(
    mu,
    model$sigma,
    0,
    model$tau,
    range[1],
    range[2]
  )

  # Measured: 5.1e-14 at step 1/8.
  expect_lt(max(abs(out$log_i - closed)), 1e-10)
})

test_that("the normal integral agrees with the reference under moderate and poor overlap", {
  for (name in c("moderate", "poor")) {
    model <- paper_model(name)
    mu <- tilt_units(model$b)
    range <- normal_range(model$tau)

    out <- normal_log_i(mu, model$sigma, model$tau)
    ref <- vapply(
      mu,
      function(m) {
        ref_log_integral(
          normal_log_integrand(m, model$sigma, 0, model$tau),
          range[1],
          range[2]
        )
      },
      numeric(1)
    )

    # Measured: 1.9e-13 (moderate) and 7.4e-12 (poor) at the level the rule
    # stops at.
    expect_lt(max(abs(out$log_i - ref)), 1e-8, label = name)
  }
})

test_that("the normal integral agrees with the reference for a conditional scale of 0.05", {
  b <- 3
  sigma <- 0.05
  tau <- sqrt(b^2 + sigma^2)
  mu <- tilt_units(b)
  range <- normal_range(tau)

  out <- normal_log_i(mu, sigma, tau)
  ref <- vapply(
    mu,
    function(m) {
      ref_log_integral(
        normal_log_integrand(m, sigma, 0, tau),
        range[1],
        range[2]
      )
    },
    numeric(1)
  )

  # The reference's own error here is 3.5e-8.
  expect_lt(max(abs(out$log_i - ref)), 1e-6)
})

# ---- 10.2.3: Student's t and a density function ------------------------------

test_that("the t integral and a density function equal to it agree with integrate()", {
  model <- paper_model("good")
  mu <- tilt_units(model$b)
  range <- normal_range(model$tau)

  t_out <- tilt_log_integral(
    mu,
    model$sigma,
    dens_t(4),
    0,
    model$tau,
    range
  )
  fn_out <- tilt_log_integral(
    mu,
    model$sigma,
    dens_fn(function(z) stats::dt(z, df = 4)),
    0,
    model$tau,
    range
  )
  ref <- vapply(
    mu,
    function(m) {
      integrate_log_i(
        family_log_integrand(log_t4, m, model$sigma, 0, model$tau),
        range
      )
    },
    numeric(1)
  )

  expect_lt(max(abs(t_out$log_i - ref)), 1e-8)
  expect_lt(max(abs(fn_out$log_i - ref)), 1e-8)
  expect_lt(max(abs(t_out$log_i - fn_out$log_i)), 1e-12)
})

# ---- 10.2.4: the Laplace closed form -----------------------------------------

test_that("the Laplace closed form agrees with integrate() split at the kinks", {
  model <- paper_model("good")
  mu <- c(tilt_units(model$b), -1.3)
  range <- normal_range(model$tau)

  out <- tilt_log_integral(
    mu,
    model$sigma,
    dens_laplace(),
    0,
    model$tau,
    range
  )
  ref <- vapply(
    mu,
    function(m) {
      kinks <- c(0, m)
      kinks <- kinks[kinks > range[1] & kinks < range[2]]
      integrate_log_i(
        family_log_integrand(log_laplace, m, model$sigma, 0, model$tau),
        sort(unique(c(range, kinks)))
      )
    },
    numeric(1)
  )

  # Both are exact up to rounding.
  expect_lt(max(abs(out$log_i - ref)), 1e-10)
  expect_null(out$step)
})

test_that("the Laplace closed form takes a scale for each unit", {
  mu <- c(-0.5, 0.2, 1)
  sigma <- c(0.8, 1.1, 1.4)
  range <- c(-2.5, 2.5)

  out <- tilt_log_integral(mu, sigma, dens_laplace(), 0.1, 1.2, range)
  ref <- vapply(
    seq_along(mu),
    function(i) {
      kinks <- c(0.1, mu[i])
      integrate_log_i(
        family_log_integrand(log_laplace, mu[i], sigma[i], 0.1, 1.2),
        sort(unique(c(range, kinks)))
      )
    },
    numeric(1)
  )

  expect_lt(max(abs(out$log_i - ref)), 1e-10)
})

# ---- 10.2.5: the kernel ------------------------------------------------------

test_that("the integral refuses a kernel density", {
  expect_error(
    tilt_log_integral(0, 1, dens_kernel(), 0, 1.2, c(-2, 2)),
    class = "propensity_tilt_kernel_error"
  )
  expect_propensity_error(check_tilt_density(dens_kernel()))
  expect_no_error(check_tilt_density(dens_normal()))
})

# ---- 10.2.6: Proposition 1 ---------------------------------------------------

test_that("the categorical overlap tilt over quantile bins tends to the continuous one", {
  b <- 0.8
  sigma <- 0.9
  tau <- sqrt(b^2 + sigma^2)
  mu_i <- b * 1
  k <- 5000

  edges <- stats::qnorm(alpha + gamma * (0:k) / k, 0, tau)
  e_k <- diff(stats::pnorm(edges, mu_i, sigma))
  lhs <- k^2 * ps_tilt_categorical(matrix(e_k, nrow = 1), "ato")
  rhs <- gamma^2 * exp(-normal_log_i(mu_i, sigma, tau)$log_i)

  # Measured: 6.7e-6.
  expect_lt(abs(lhs / rhs - 1), 1e-4)
})

# ---- 10.2.7: the bound -------------------------------------------------------

test_that("the tilt is at most 1 / gamma^2 for every unit", {
  # The bound holds when the range holds the share gamma of the marginal
  # density, so each family is read over its own quantiles.
  own_range <- list(
    normal = function(tau) stats::qnorm(c(alpha, 1 - alpha)) * tau,
    t = function(tau) stats::qt(c(alpha, 1 - alpha), df = 4) * tau,
    laplace = function(tau) c(log(2 * alpha), -log(2 * alpha)) * tau
  )
  densities <- list(
    normal = dens_normal(),
    t = dens_t(4),
    laplace = dens_laplace()
  )

  for (name in c("good", "moderate", "poor")) {
    model <- paper_model(name)
    mu <- tilt_units(model$b)

    for (family in names(densities)) {
      out <- tilt_log_integral(
        mu,
        model$sigma,
        densities[[family]],
        0,
        model$tau,
        own_range[[family]](model$tau)
      )
      expect_true(
        all(exp(-out$log_i) <= 1 / gamma^2),
        label = paste(name, family)
      )
    }
  }
})

test_that("the tilt is 1 / gamma when the two densities agree and the range holds gamma", {
  out <- normal_log_i(0, 1, 1, dose_range = stats::qnorm(c(alpha, 1 - alpha)))

  expect_lt(abs(exp(-out$log_i) - 1 / gamma), 1e-10)
})

# ---- 10.2.8: underflow -------------------------------------------------------

test_that("the tilt is computed where its natural scale underflows", {
  b <- 3
  sigma <- 0.4
  tau <- sqrt(b^2 + sigma^2)
  mu <- withr::with_seed(1, stats::rnorm(2000, 0, b))
  range <- normal_range(tau)

  # The tilt on its own scale, from dnorm(), on the package's nodes at step
  # 1/16: tiny for every unit and exactly zero for some.
  nodes <- tilt_nodes(1 / 16, range, dens_normal(), 0, tau)
  w <- exp(nodes$log_weight)
  natural <- vapply(
    mu,
    function(m) {
      1 /
        sum(
          w *
            stats::dnorm(nodes$dose, 0, tau)^2 /
            stats::dnorm(nodes$dose, m, sigma)
        )
    },
    numeric(1)
  )
  # Measured: largest 1.4e-62, zero for 15 of 2,000.
  expect_true(all(natural <= 1e-60))
  expect_true(any(natural == 0))

  log_h <- -normal_log_i(mu, sigma, tau)$log_i
  relative <- exp(log_h - max(log_h))

  expect_identical(max(relative), 1)
  expect_false(anyNA(relative))
  expect_true(all(is.finite(log_h)))
  expect_true(all(relative >= 0 & relative <= 1))
})

# ---- 10.2.9: alpha = 0 -------------------------------------------------------

test_that("the normal closed form over the line matches the quadrature over a 1e-12 range", {
  model <- paper_model("good")
  wide <- normal_range(model$tau, level = 1e-12)

  line <- normal_log_i(0, model$sigma, model$tau, dose_range = c(-Inf, Inf))
  quad <- normal_log_i(0, model$sigma, model$tau, dose_range = wide)

  # Measured: 5.5e-10.
  expect_lt(abs(line$log_i - quad$log_i), 1e-8)
  expect_null(line$step)

  # Away from the center the two differ by the integrand's mass outside the
  # range, which the finite-range closed form adds back.
  mu <- c(1, 2, 3) * model$b
  line <- normal_log_i(mu, model$sigma, model$tau, dose_range = c(-Inf, Inf))
  quad <- normal_log_i(mu, model$sigma, model$tau, dose_range = wide)
  mass <- closed_log_integral_normal(
    mu,
    model$sigma,
    0,
    model$tau,
    wide[1],
    wide[2]
  ) -
    closed_log_integral_normal(mu, model$sigma, 0, model$tau)

  expect_lt(max(abs(line$log_i + mass - quad$log_i)), 1e-8)
})

test_that("the normal closed form over the line is Lemma 1 with its constant", {
  out <- normal_log_i(c(0, 0.4), c(1, 1.3), 1, dose_range = c(-Inf, Inf))

  expect_equal(
    out$log_i,
    closed_log_integral_normal(c(0, 0.4), c(1, 1.3), 0, 1),
    tolerance = 1e-14
  )
  expect_identical(normal_log_i(0, 1, 1, dose_range = c(-Inf, Inf))$log_i, 0)
})

test_that("the t rule over the line agrees with integrate() at every level", {
  mu_i <- 0.7
  sigma <- 1
  sigma_a <- 1.3
  ref <- log(
    stats::integrate(
      function(a) {
        exp(family_log_integrand(log_t4, mu_i, sigma, 0, sigma_a)(a))
      },
      -Inf,
      Inf,
      rel.tol = 1e-12
    )$value
  )

  for (step in 2^-(3:6)) {
    nodes <- tilt_nodes(step, c(-Inf, Inf), dens_t(4), 0, sigma_a)
    log_integrand <- nodes$log_const -
      (density_log_eval(dens_t(4), (nodes$dose - mu_i) / sigma) - log(sigma))

    expect_true(all(is.finite(nodes$dose)), label = paste("step", step))
    expect_true(all(is.finite(log_integrand)), label = paste("step", step))

    out <- tilt_log_integral(
      mu_i,
      sigma,
      dens_t(4),
      0,
      sigma_a,
      c(-Inf, Inf),
      step = step
    )

    # Measured: 7e-16.
    expect_lt(abs(out$log_i - ref), 1e-10, label = paste("step", step))
  }

  adaptive <- tilt_log_integral(
    mu_i,
    sigma,
    dens_t(4),
    0,
    sigma_a,
    c(-Inf, Inf)
  )
  expect_lt(abs(adaptive$log_i - ref), 1e-10)
})

test_that("the Laplace closed form over the line agrees with integrate()", {
  mu <- c(-0.6, 0, 0.9)
  sigma <- 1
  sigma_a <- 1.5

  out <- tilt_log_integral(mu, sigma, dens_laplace(), 0, sigma_a, c(-Inf, Inf))
  ref <- vapply(
    mu,
    function(m) {
      integrate_log_i(
        family_log_integrand(log_laplace, m, sigma, 0, sigma_a),
        c(-Inf, sort(unique(c(0, m))), Inf)
      )
    },
    numeric(1)
  )

  expect_lt(max(abs(out$log_i - ref)), 1e-10)
})

# ---- 10.2.10: the scale of the exposure --------------------------------------

test_that("rescaling the exposure does not change the tilt", {
  model <- paper_model("moderate")
  mu <- tilt_units(model$b)
  base <- normal_log_i(mu, model$sigma, model$tau)$log_i

  for (k in c(1000, 1e-6)) {
    scaled <- normal_log_i(
      mu * k,
      model$sigma * k,
      model$tau * k,
      dose_range = normal_range(model$tau) * k
    )$log_i

    # Measured on the hand-built weights: 1.8e-13 and 4.9e-13.
    expect_lt(max(abs(exp(base - scaled) - 1)), 1e-9, label = paste("k =", k))
  }
})

test_that("rescaling the exposure does not change the tilt under any family", {
  model <- paper_model("good")
  mu <- tilt_units(model$b)
  range <- normal_range(model$tau)
  smooth <- dens_fn(function(z) stats::dt(z, df = 4))

  for (density in list(dens_t(4), dens_laplace(), smooth)) {
    base <- tilt_log_integral(mu, model$sigma, density, 0, model$tau, range)

    for (k in c(1000, 1e-6)) {
      scaled <- tilt_log_integral(
        mu * k,
        model$sigma * k,
        density,
        0,
        model$tau * k,
        range * k
      )

      # Measured: at most 3.6e-15, for the Laplace family at k = 1000.
      expect_lt(
        max(abs(exp(base$log_i - scaled$log_i) - 1)),
        1e-9,
        label = paste(density$family, "k =", k)
      )
    }
  }
})

# ---- 10.2.11: bounded support ------------------------------------------------

test_that("a marginal density of zero on part of the range adds nothing there", {
  # A density with compact support and a smooth edge: its integrand vanishes to
  # high order at the edge of the marginal density's support, so the rule
  # converges. Beyond 1.2 scales from its mean the conditional density is zero
  # as well, and the integrand there is zero rather than zero over zero.
  k <- 1 / stats::integrate(function(z) (1 - z^2)^8, -1, 1)$value
  g <- function(z) ifelse(abs(z) < 1, k * pmax(1 - z^2, 0)^8, 0)
  mu <- c(0, 0.1, -0.15)

  out <- tilt_log_integral(mu, 1.2, dens_fn(g), 0, 1, c(-2, 2))
  reference <- vapply(
    mu,
    function(m) {
      integrate_log_i(
        function(a) 2 * log(g(a)) - log(g((a - m) / 1.2) / 1.2),
        c(-1, 1)
      )
    },
    numeric(1)
  )

  expect_true(all(is.finite(out$log_i)))
  # Measured: 1.7e-14.
  expect_equal(out$log_i, reference, tolerance = 1e-10)
})

test_that("a marginal density of zero over the whole range is refused", {
  spec <- dens_fn(function(z) stats::dunif(z, -1, 1))

  expect_error(
    tilt_log_integral(c(0, 0.5), 3, spec, 10, 1, c(-2, 2)),
    class = "propensity_tilt_support_error"
  )
  expect_propensity_error(
    tilt_log_integral(c(0, 0.5), 3, spec, 10, 1, c(-2, 2))
  )
})

test_that("a unit whose conditional density misses part of the range has tilt 0", {
  spec <- dens_fn(function(z) stats::dunif(z, -2, 2))
  # Each conditional density covers its mean plus or minus 1.2, so it covers
  # the range from -1 to 1 only for a mean within 0.2 of zero.
  mu <- c(0, 0.1, -0.15, 0.5, -1)

  out <- tilt_log_integral(mu, 0.6, spec, 0, 1, c(-1, 1))

  # On the covered units the integrand is the constant (1/4)^2 / (1/2.4).
  expect_equal(out$log_i[1:3], rep(log(0.3), 3), tolerance = 1e-12)
  expect_identical(out$log_i[4:5], c(Inf, Inf))
  expect_identical(exp(-out$log_i[4:5]), c(0, 0))
})

test_that("a conditional density that covers the range for no unit is refused", {
  spec <- dens_fn(function(z) stats::dunif(z, -2, 2))

  expect_error(
    tilt_log_integral(c(0.5, -1, 2), 0.6, spec, 0, 1, c(-1, 1)),
    class = "propensity_tilt_support_error"
  )
  expect_propensity_error(
    tilt_log_integral(c(0.5, -1, 2), 0.6, spec, 0, 1, c(-1, 1))
  )
})

# ---- 10.2.12: slow convergence -----------------------------------------------

test_that("a density function with a mild kink converges with a warning", {
  spec <- dens_fn(function(z) {
    stats::dnorm(z) * (1 + 0.002 * abs(z)) / (1 + 0.002 * sqrt(2 / pi))
  })
  mu <- c(-1, -0.3, 0, 0.5, 1.2)

  expect_warning(
    out <- tilt_log_integral(mu, 1, spec, 0, 1.3, c(-3, 3)),
    class = "propensity_tilt_accuracy_warning"
  )
  expect_true(all(is.finite(out$log_i)))
  expect_identical(out$step, 1 / 64)

  expect_propensity_warning(tilt_log_integral(mu, 1, spec, 0, 1.3, c(-3, 3)))
})

test_that("a density function that does not converge to 1e-4 is refused", {
  spec <- dens_fn(function(z) exp(-abs(z)) / 2)
  mu <- c(-1, -0.3, 0, 0.5, 1.2)

  expect_error(
    tilt_log_integral(mu, 1, spec, 0, 1.3, c(-3, 3)),
    class = "propensity_tilt_quadrature_error"
  )
  expect_propensity_error(tilt_log_integral(mu, 1, spec, 0, 1.3, c(-3, 3)))
})

test_that("the remedy for a t family that has not converged is not another t family", {
  expect_error(
    tilt_unconverged(c(1e-3, 0), dens_t(4)),
    class = "propensity_tilt_quadrature_error"
  )
  cnd <- rlang::catch_cnd(tilt_unconverged(c(1e-3, 0), dens_t(4)))
  expect_no_match(conditionMessage(cnd), "such as `dens_t()`", fixed = TRUE)
  expect_propensity_error(tilt_unconverged(c(1e-3, 0), dens_t(4)))

  normal <- rlang::catch_cnd(tilt_unconverged(c(1e-3, 0), dens_normal()))
  expect_match(conditionMessage(normal), "dens_t()", fixed = TRUE)
})

test_that("a built-in family that has not converged at the last level is refused", {
  b <- 3
  sigma <- 0.002
  tau <- sqrt(b^2 + sigma^2)
  mu <- tilt_units(b)

  expect_error(
    normal_log_i(mu, sigma, tau),
    class = "propensity_tilt_quadrature_error"
  )
  expect_propensity_error(normal_log_i(mu, sigma, tau))
})

# ---- 10.2.13: one level for every unit ---------------------------------------

test_that("every unit's value comes from the last level reached", {
  # Under the poor scenario's marginal density, the units with a conditional
  # scale of 2 have converged after two levels and those with the scenario's
  # own scale of 0.4 have not, so the units reach the criterion at different
  # levels.
  model <- paper_model("poor")
  mu <- tilt_units(model$b)
  sigma <- c(rep(2, 4), rep(model$sigma, 3))

  at_8 <- normal_log_i(mu, sigma, model$tau, step = 1 / 8)$log_i
  at_16 <- normal_log_i(mu, sigma, model$tau, step = 1 / 16)$log_i
  expect_true(all(abs(at_16 - at_8)[1:4] <= 1e-9))
  expect_true(all(abs(at_16 - at_8)[5:7] > 1e-9))

  real_sums <- tilt_log_sums
  seen <- new.env()
  seen$units <- integer()
  seen$nodes <- integer()
  local_mocked_bindings(
    tilt_log_sums = function(dose, log_const, mu, ...) {
      seen$units <- c(seen$units, length(mu))
      seen$nodes <- c(seen$nodes, length(dose))
      real_sums(dose, log_const, mu, ...)
    }
  )

  out <- normal_log_i(mu, sigma, model$tau)
  final_nodes <- length(seq(-3.2, 3.2, by = out$step))

  # Every unit is in every evaluation, so the nodes each unit was read at add
  # up to the node count of the last level.
  expect_true(all(seen$units == length(mu)))
  expect_identical(sum(seen$nodes), final_nodes)
  expect_identical(final_nodes, 205L)

  # And the values are those of that level for every unit, the ones that had
  # converged earlier included.
  frozen <- normal_log_i(mu, sigma, model$tau, step = out$step)$log_i
  expect_identical(out$log_i, frozen)
})

test_that("the levels of the rule are nested", {
  range <- c(-1.7, 2.3)
  for (step in 2^-(4:6)) {
    coarse <- tilt_nodes(2 * step, range, dens_normal(), 0, 1)
    fine <- tilt_nodes(step, range, dens_normal(), 0, 1)
    new <- tilt_nodes(step, range, dens_normal(), 0, 1, new_only = TRUE)

    expect_length(fine$dose, length(coarse$dose) + length(new$dose))
    expect_equal(sort(fine$dose), sort(c(coarse$dose, new$dose)))
  }
  expect_length(tilt_nodes(1 / 8, range, dens_normal(), 0, 1)$dose, 52)
  expect_length(tilt_nodes(1 / 64, range, dens_normal(), 0, 1)$dose, 410)
})

test_that("the rule reads units in blocks without changing their values", {
  mu <- withr::with_seed(3, stats::rnorm(40, 0, 1.8))
  range <- normal_range(sqrt(3.24 + 1))

  whole <- normal_log_i(mu, 1, sqrt(4.24))$log_i
  local_mocked_bindings(tilt_block_cells = 300)
  blocked <- normal_log_i(mu, 1, sqrt(4.24))$log_i

  expect_identical(blocked, whole)
})

test_that("the rule takes a scale for each unit", {
  mu <- c(-1, 0, 1.5)
  sigma <- c(0.9, 1.2, 1.5)
  range <- c(-3, 3)

  out <- tilt_log_integral(mu, sigma, dens_normal(), 0.2, 1.2, range)
  closed <- closed_log_integral_normal(mu, sigma, 0.2, 1.2, range[1], range[2])

  expect_lt(max(abs(out$log_i - closed)), 1e-10)
})

test_that("a unit with no scale has a missing integral", {
  out <- normal_log_i(c(0, 0.5, 1), c(1.5, NA, 1.5), 1.66)

  expect_identical(is.na(out$log_i), c(FALSE, TRUE, FALSE))
  expect_equal(out$log_i[-2], normal_log_i(c(0, 1), 1.5, 1.66)$log_i)
})

test_that("a unit infinite at two levels has settled", {
  expect_identical(
    tilt_change(c(Inf, -Inf, 1), c(Inf, -Inf, 1.5)),
    c(0, 0, 0.5)
  )
  expect_identical(tilt_change(-Inf, 2), Inf)
})

test_that("the Laplace closed form integrates a flat piece", {
  # With the marginal scale twice the conditional one, the log integrand is
  # flat above both kinks.
  mu <- c(-0.5, 0, 0.7)
  out <- tilt_log_integral(mu, 1, dens_laplace(), 0.2, 2, c(-3, 4))

  reference <- vapply(
    mu,
    function(m) {
      integrate_log_i(
        family_log_integrand(log_laplace, m, 1, 0.2, 2),
        sort(unique(c(-3, m, 0.2, 4)))
      )
    },
    numeric(1)
  )

  # Measured: 3.3e-16.
  expect_equal(out$log_i, reference, tolerance = 1e-10)
})

test_that("a unit with no fitted mean has a missing integral", {
  out <- normal_log_i(c(0, NA, 1), 1.5, 1.66)

  expect_identical(is.na(out$log_i), c(FALSE, TRUE, FALSE))
  expect_equal(out$log_i[-2], normal_log_i(c(0, 1), 1.5, 1.66)$log_i)
})

# ---- alpha = 0: when the integral over the line exists -----------------------

test_that("alpha = 0 is refused for the normal family past the 50% limit", {
  model <- paper_model("moderate")

  expect_error(
    normal_log_i(0, model$sigma, model$tau, dose_range = c(-Inf, Inf)),
    class = "propensity_tilt_divergent_error"
  )
  expect_propensity_error(
    check_tilt_divergence(dens_normal(), "marginal", model$sigma, model$tau)
  )
  expect_no_error(check_tilt_divergence(dens_normal(), "marginal", 1.5, 1.66))
})

test_that("alpha = 0 is refused for the normal family when any unit's scale is past the limit", {
  expect_error(
    check_tilt_divergence(dens_normal(), "marginal", c(1.5, 0.9), 1.66),
    class = "propensity_tilt_divergent_error"
  )

  # The scales differ by unit, so the narrowest one says nothing about how much
  # of the exposure's variance the model explains, and the message does not
  # claim it does.
  cnd <- rlang::catch_cnd(
    check_tilt_divergence(dens_normal(), "marginal", c(1.5, 0.9), 1.66)
  )
  expect_no_match(conditionMessage(cnd), "explains", fixed = TRUE)
  expect_propensity_error(
    check_tilt_divergence(dens_normal(), "marginal", c(1.5, 0.9), 1.66)
  )
  expect_propensity_error(
    check_tilt_divergence(dens_laplace(), "marginal", c(1.5, 0.9), 2)
  )
})

test_that("alpha = 0 is refused for Laplace when the marginal scale is twice the conditional one", {
  expect_error(
    tilt_log_integral(0, 1, dens_laplace(), 0, 2, c(-Inf, Inf)),
    class = "propensity_tilt_divergent_error"
  )
  expect_propensity_error(
    check_tilt_divergence(dens_laplace(), "marginal", 1, 2.5)
  )
  expect_no_error(check_tilt_divergence(dens_laplace(), "marginal", 1, 1.9))
})

test_that("alpha = 0 is refused for a density function and for the integrated numerator", {
  spec <- dens_fn(function(z) stats::dt(z, df = 4))

  expect_error(
    tilt_log_integral(0, 1, spec, 0, 1.2, c(-Inf, Inf)),
    class = "propensity_tilt_divergent_error"
  )
  expect_propensity_error(check_tilt_divergence(spec, "marginal", 1, 1.2))
  expect_propensity_error(
    check_tilt_divergence(dens_normal(), "integrated", 1, 1.2)
  )
})

test_that("alpha = 0 is accepted for Student's t whatever the scales", {
  expect_no_error(check_tilt_divergence(dens_t(4), "marginal", 0.1, 10))
})

# ---- the dose range ----------------------------------------------------------

test_that("tilt_dose_range() is the type 7 quantiles of the exposure", {
  a <- withr::with_seed(11, stats::rnorm(137))

  expect_identical(
    tilt_dose_range(a, 0.01),
    stats::quantile(a, c(0.01, 0.99), type = 7, names = FALSE)
  )
  expect_identical(
    tilt_dose_range(c(a, NA), 0.05),
    stats::quantile(a, c(0.05, 0.95), type = 7, names = FALSE)
  )
})

test_that("tilt_dose_range() is the whole line for alpha = 0", {
  expect_identical(tilt_dose_range(c(1, 2, 5), 0), c(-Inf, Inf))
})

test_that("tilt_dose_range() refuses a range of zero width", {
  # Three distinct values, with the middle one at both quantiles.
  a <- c(0, rep(1, 200), 2)

  expect_error(
    tilt_dose_range(a, 0.01),
    class = "propensity_tilt_alpha_error"
  )
  expect_propensity_error(tilt_dose_range(a, 0.01))
})

test_that("alpha must be a single number in [0, 0.5)", {
  for (bad in list(-0.1, 0.5, NA, NA_real_, c(0.01, 0.05), "a", Inf)) {
    expect_error(
      check_tilt_alpha(bad),
      class = "propensity_tilt_alpha_error",
      label = deparse(bad)
    )
  }
  expect_error(
    tilt_dose_range(c(1, 2, 3), 0.5),
    class = "propensity_tilt_alpha_error"
  )

  expect_propensity_error(check_tilt_alpha(0.5))
  expect_propensity_error(check_tilt_alpha("a"))
  expect_propensity_error(check_tilt_alpha(c(0.01, 0.05)))

  expect_no_error(check_tilt_alpha(0))
  expect_no_error(check_tilt_alpha(0.49))
})

test_that("alpha other than the default is refused for an exposure that is not continuous", {
  expect_error(
    check_tilt_alpha_unused(0.05, "binary"),
    class = "propensity_tilt_alpha_error"
  )
  expect_propensity_error(check_tilt_alpha_unused(0.05, "categorical"))
  expect_no_error(check_tilt_alpha_unused(0.01, "binary"))

  # Values on either side of the default, and no trimming, are all refused.
  for (supplied in c(0, 0.005, 0.02)) {
    expect_error(
      check_tilt_alpha_unused(supplied, "binary"),
      class = "propensity_tilt_alpha_error",
      label = format(supplied)
    )
  }
})

test_that("tilt_dose_range() refuses an exposure missing for every unit", {
  for (level in c(0.01, 0)) {
    expect_error(
      tilt_dose_range(rep(NA_real_, 5), level),
      class = "propensity_tilt_exposure_error"
    )
  }
  expect_propensity_error(tilt_dose_range(rep(NA_real_, 5), 0.01))
})

# ---- the integrated numerator ------------------------------------------------
#
# Under `numerator = "integrated"` the marginal density in the integral is the
# average of the conditional densities of the units `mu_avg`, read exactly at
# each node. The references below average the densities themselves.

# The log integrand for one unit under an integrated marginal density, with
# `log_g` the log of the standardized family and `s` the common scale.
mixture_log_integrand <- function(log_g, mu_i, mu_avg, s) {
  force(mu_i)
  function(a) {
    log_f <- vapply(
      a,
      function(dose) log(mean(exp(log_g((dose - mu_avg) / s)))) - log(s),
      numeric(1)
    )
    2 * log_f - (log_g((a - mu_i) / s) - log(s))
  }
}

# The same integrand on the log scale for the Laplace family, where the
# integrand can be far larger than the largest double.
laplace_mixture_log_integrand <- function(mu_i, mu_avg, s) {
  force(mu_i)
  function(a) {
    log_f <- vapply(
      a,
      function(dose) {
        terms <- log_laplace((dose - mu_avg) / s)
        top <- max(terms)
        top + log(mean(exp(terms - top))) - log(s)
      },
      numeric(1)
    )
    2 * log_f - (log_laplace((a - mu_i) / s) - log(s))
  }
}

# The log integral by `stats::integrate()` of an integrand given on the log
# scale, split at `breaks`, with the integrand on each piece divided by its
# largest value on a grid there so that nothing overflows.
integrate_log_i_scaled <- function(log_integrand, breaks) {
  pieces <- vapply(
    seq_len(length(breaks) - 1),
    function(k) {
      top <- max(log_integrand(seq(breaks[k], breaks[k + 1], length.out = 201)))
      value <- stats::integrate(
        function(a) exp(log_integrand(a) - top),
        breaks[k],
        breaks[k + 1],
        rel.tol = 1e-12
      )$value
      top + log(value)
    },
    numeric(1)
  )

  top <- max(pieces)
  top + log(sum(exp(pieces - top)))
}

test_that("the integral under the integrated numerator agrees with the reference", {
  # The design's accuracy target for the quadrature is 1e-8 in the log of the
  # integral; the reference is the composite Gauss-Legendre rule with the
  # average of the conditional densities taken at every point.
  for (scenario in c("good", "moderate")) {
    dat <- paper_scenario(scenario, 150, 21)
    mu <- unname(stats::fitted(stats::lm(a ~ x1 + x2 + x3, data = dat)))
    s <- sqrt(mean((dat$a - mu)^2))
    range <- stats::quantile(dat$a, c(alpha, 1 - alpha), names = FALSE)
    units <- order(mu)[c(1, 40, 75, 110, 150)]

    out <- tilt_log_integral(
      mu[units],
      s,
      dens_normal(),
      NULL,
      NULL,
      range,
      mu_avg = mu
    )
    ref <- vapply(
      units,
      function(i) {
        ref_log_integral(
          mixture_log_integrand(
            function(z) stats::dnorm(z, log = TRUE),
            mu[i],
            mu,
            s
          ),
          range[1],
          range[2],
          panels = 2^10
        )
      },
      numeric(1)
    )

    expect_lt(max(abs(out$log_i - ref)), 1e-8, label = scenario)
    expect_false(is.null(out$step))
  }
})

test_that("a marginal average of identical densities is that density", {
  # Every unit has the same fitted mean, so the average of their conditional
  # densities is the one normal density, and the integral is the one under the
  # marginal numerator with that density. Both read the same nodes.
  mu <- c(-1, 0.3, 2)
  range <- c(-2.5, 2.5)
  integrated <- tilt_log_integral(
    mu,
    1.2,
    dens_normal(),
    NULL,
    NULL,
    range,
    mu_avg = rep(0.4, 30)
  )
  marginal <- tilt_log_integral(mu, 1.2, dens_normal(), 0.4, 1.2, range)

  expect_lt(max(abs(integrated$log_i - marginal$log_i)), 1e-12)
})

test_that("the t integral and a density function under the integrated numerator agree", {
  dat <- paper_scenario("good", 120, 22)
  mu <- unname(stats::fitted(stats::lm(a ~ x1 + x2 + x3, data = dat)))
  s <- sqrt(mean((dat$a - mu)^2))
  range <- stats::quantile(dat$a, c(alpha, 1 - alpha), names = FALSE)
  units <- order(mu)[c(1, 60, 120)]

  t_out <- tilt_log_integral(
    mu[units],
    s,
    dens_t(4),
    NULL,
    NULL,
    range,
    mu_avg = mu
  )
  fn_out <- tilt_log_integral(
    mu[units],
    s,
    dens_fn(function(z) stats::dt(z, df = 4)),
    NULL,
    NULL,
    range,
    mu_avg = mu
  )
  ref <- vapply(
    units,
    function(i) {
      ref_log_integral(
        mixture_log_integrand(log_t4, mu[i], mu, s),
        range[1],
        range[2],
        panels = 2^10
      )
    },
    numeric(1)
  )

  expect_lt(max(abs(t_out$log_i - ref)), 1e-8)
  expect_lt(max(abs(fn_out$log_i - ref)), 1e-8)
  expect_lt(max(abs(t_out$log_i - fn_out$log_i)), 1e-12)
})

test_that("the Laplace integral under the integrated numerator is exact", {
  # The integrand has a kink at every unit's fitted mean, where the quadrature
  # would converge slowly, so the Laplace family is integrated in closed form.
  # Units below, inside, and above the range, and one at the fitted mean of
  # another, are each compared with integrate() split at every kink.
  mu_avg <- withr::with_seed(23, sort(stats::rnorm(25, 0.2, 1.1)))
  range <- c(-1.8, 2.1)
  mu <- c(-3, -1.8, mu_avg[7], 0.05, 1.4, 2.1, 3.2)
  s <- 0.9

  out <- tilt_log_integral(
    mu,
    s,
    dens_laplace(),
    NULL,
    NULL,
    range,
    mu_avg = mu_avg
  )
  ref <- vapply(
    mu,
    function(m) {
      kinks <- c(mu_avg, m)
      kinks <- kinks[kinks > range[1] & kinks < range[2]]
      integrate_log_i_scaled(
        laplace_mixture_log_integrand(m, mu_avg, s),
        sort(unique(c(range, kinks)))
      )
    },
    numeric(1)
  )

  expect_lt(max(abs(out$log_i - ref)), 1e-10)
  expect_null(out$step)
})

test_that("the Laplace integral under the integrated numerator holds on the log scale", {
  # A conditional scale of 0.005 on a range 6 wide puts the log of the
  # integral near 1,200 for the units at the ends, far past the largest
  # double, so each piece of the closed form has to be assembled on the log
  # scale.
  mu_avg <- c(-2.9, -1, 0.5, 2.8)
  range <- c(-3, 3)
  mu <- c(-3, 0, 3)
  s <- 0.005

  out <- tilt_log_integral(
    mu,
    s,
    dens_laplace(),
    NULL,
    NULL,
    range,
    mu_avg = mu_avg
  )
  ref <- vapply(
    mu,
    function(m) {
      kinks <- c(mu_avg, m)
      kinks <- kinks[kinks > range[1] & kinks < range[2]]
      integrate_log_i_scaled(
        laplace_mixture_log_integrand(m, mu_avg, s),
        sort(unique(c(range, kinks)))
      )
    },
    numeric(1)
  )

  expect_true(all(is.finite(out$log_i)))
  expect_gt(max(out$log_i), 1000)
  expect_lt(max(abs(out$log_i - ref) / abs(ref)), 1e-10)
})

test_that("the integral under the integrated numerator is refused over every dose", {
  expect_error(
    tilt_log_integral(
      c(0, 1),
      1,
      dens_normal(),
      NULL,
      NULL,
      c(-Inf, Inf),
      mu_avg = c(-0.5, 0, 0.5)
    ),
    class = "propensity_tilt_divergent_error"
  )
})
