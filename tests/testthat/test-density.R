# Tests for the density specifications that choose the conditional density
# family for continuous-exposure weights: the exported `dens_*()` constructors,
# the internal coercion `as_density_spec()`, the shared output check
# `check_density_values()`, and `density_eval()`, which evaluates a spec at the
# standardized residuals.
#
# The parametric families are measured against the stats functions they are
# named for, and the kernel family against a `stats::density()` fit and its
# interpolation written out by hand, so each test compares a spec against the
# density it claims to be rather than against itself.
#
# `as_density_spec()`, `check_density_values()`, and `density_eval()` are
# internal, and are called here by name the way the rest of the suite calls
# internals.

density_z <- function(n = 40, seed = 2024) {
  withr::with_seed(seed, stats::rnorm(n))
}

# The kernel evaluation as `density_eval()` is specified to perform it: one
# `stats::density()` fit on `fit_on`, bounded by `range`, interpolated to `z`.
kernel_oracle <- function(
  z,
  fit_on = z,
  # Qualified because the argument's own name would otherwise shadow the
  # function the default calls.
  range = base::range(z),
  bw = "nrd0",
  adjust = 1,
  kernel = "gaussian",
  n = 512
) {
  fit <- stats::density(
    fit_on,
    bw = bw,
    adjust = adjust,
    kernel = kernel,
    n = n,
    from = range[1],
    to = range[2]
  )

  stats::approxfun(fit$x, fit$y)(z)
}

# ---- constructors -----------------------------------------------------------

test_that("dens_normal() is the standard normal density", {
  z <- density_z()
  spec <- dens_normal()

  expect_s3_class(spec, "propensity_density")
  expect_type(spec, "list")
  expect_named(spec, c("family", "params", "fn"))
  expect_identical(spec$family, "normal")
  expect_identical(spec$params, list())
  expect_type(spec$fn, "closure")
  expect_equal(spec$fn(z), stats::dnorm(z))
})

test_that("dens_laplace() is the standard Laplace density", {
  z <- density_z()
  spec <- dens_laplace()

  expect_s3_class(spec, "propensity_density")
  expect_named(spec, c("family", "params", "fn", "sigma_method"))
  expect_identical(spec$family, "laplace")
  expect_identical(spec$params, list())
  expect_equal(spec$fn(z), exp(-abs(z)) / 2)
})

test_that("dens_t() records its degrees of freedom", {
  z <- density_z()
  spec <- dens_t(df = 4)

  expect_s3_class(spec, "propensity_density")
  expect_named(spec, c("family", "params", "fn", "sigma_method"))
  expect_identical(spec$family, "t")
  expect_named(spec$params, "df")
  expect_equal(spec$params$df, 4)
  expect_equal(spec$fn(z), stats::dt(z, df = 4))
  expect_equal(dens_t(df = 12)$fn(z), stats::dt(z, df = 12))
})

test_that("dens_t() records how its scale is estimated", {
  # The scale of the standardized residuals is estimated by maximum likelihood
  # under the t itself, which is the default, or by the root mean square. It is
  # not a parameter of the density: `t(df = 4)` is the same density however its
  # scale was arrived at, so the choice sits beside the parameters rather than
  # among them, and the printed density is what it was.
  expect_identical(dens_t(df = 4)$sigma_method, "mle")
  expect_identical(dens_t(df = 4, sigma_method = "rms")$sigma_method, "rms")
  expect_identical(dens_t(df = 4, sigma_method = "mle")$sigma_method, "mle")

  expect_identical(dens_t(df = 4, sigma_method = "mle")$params, list(df = 4))
  expect_identical(format(dens_t(df = 4, sigma_method = "mle")), "t(df = 4)")
})

test_that("dens_t() refuses a scale estimator it does not have", {
  expect_error(
    dens_t(df = 4, sigma_method = "median"),
    class = "rlang_error"
  )
})

test_that("dens_laplace() records how its scale is estimated", {
  skip_on_cran()
  # The Laplace has a scale of its own, and the same choice of estimator for it
  # that the t has: the root mean square that spreads every other family, or
  # maximum likelihood under the Laplace itself, which is the default. It is
  # recorded where the t records it, beside the parameters rather than among
  # them, because `laplace` is the same density however its scale was arrived
  # at.
  spec <- dens_laplace()

  expect_named(spec, c("family", "params", "fn", "sigma_method"))
  expect_identical(spec$sigma_method, "mle")
  expect_identical(dens_laplace(sigma_method = "mle")$sigma_method, "mle")
  expect_identical(dens_laplace(sigma_method = "rms")$sigma_method, "rms")

  # The estimator is not a parameter, so it reaches neither the parameters nor
  # the printed density.
  expect_identical(dens_laplace(sigma_method = "rms")$params, list())
  expect_identical(format(dens_laplace(sigma_method = "rms")), "laplace")
  expect_equal(
    dens_laplace(sigma_method = "rms")$fn(density_z()),
    exp(-abs(density_z())) / 2
  )
})

test_that("dens_laplace() refuses a scale estimator it does not have", {
  expect_error(
    dens_laplace(sigma_method = "median"),
    class = "rlang_error"
  )
})

test_that("dens_kernel() records its stats::density() controls", {
  spec <- dens_kernel()

  expect_s3_class(spec, "propensity_density")
  expect_named(spec, c("family", "params", "fn"))
  expect_identical(spec$family, "kernel")
  expect_named(spec$params, c("bw", "adjust", "kernel", "n"))
  expect_identical(spec$params$bw, "nrd0")
  expect_equal(spec$params$adjust, 1)
  expect_identical(spec$params$kernel, "gaussian")
  expect_equal(spec$params$n, 512)
  expect_null(spec$fn)

  tuned <- dens_kernel(bw = 0.5, adjust = 1.5, kernel = "epanechnikov", n = 64)

  expect_equal(tuned$params$bw, 0.5)
  expect_equal(tuned$params$adjust, 1.5)
  expect_identical(tuned$params$kernel, "epanechnikov")
  expect_equal(tuned$params$n, 64)
})

test_that("dens_fn() carries the user's function", {
  z <- density_z()
  f <- function(r) stats::dt(r, df = 7)
  spec <- dens_fn(f)

  expect_s3_class(spec, "propensity_density")
  expect_named(spec, c("family", "params", "fn"))
  expect_identical(spec$family, "function")
  expect_identical(spec$params, list())
  expect_equal(spec$fn(z), stats::dt(z, df = 7))
})

# ---- constructor validation -------------------------------------------------

test_that("dens_t() requires a single positive finite df", {
  skip_on_cran()
  expect_error(dens_t(df = -1), class = "propensity_density_error")
  expect_error(dens_t(df = 0), class = "propensity_density_error")
  expect_error(dens_t(df = Inf), class = "propensity_density_error")
  expect_error(dens_t(df = NA_real_), class = "propensity_density_error")
  expect_error(dens_t(df = c(2, 4)), class = "propensity_density_error")
  expect_error(dens_t(df = "4"), class = "propensity_density_error")
  expect_error(dens_t(df = NULL), class = "propensity_density_error")
})

test_that("a propensity_density_error is a propensity_error", {
  skip_on_cran()
  expect_error(dens_t(df = -1), class = "propensity_error")
})

test_that("dens_kernel() requires a usable bandwidth", {
  skip_on_cran()
  expect_error(dens_kernel(bw = -1), class = "propensity_density_error")
  expect_error(dens_kernel(bw = 0), class = "propensity_density_error")
  expect_error(
    dens_kernel(bw = c(0.5, 1)),
    class = "propensity_density_error"
  )
  expect_error(dens_kernel(bw = NA_real_), class = "propensity_density_error")

  # A name that is not one of the rules is refused against the rules, however
  # the refusal is worded.
  expect_error(dens_kernel(bw = "silverman"), regexp = "nrd0")

  for (rule in c("nrd0", "nrd", "ucv", "bcv", "SJ", "SJ-ste", "SJ-dpi")) {
    expect_identical(dens_kernel(bw = rule)$params$bw, rule)
  }
})

test_that("dens_kernel() requires a single positive adjust", {
  skip_on_cran()
  expect_error(dens_kernel(adjust = -1), class = "propensity_density_error")
  expect_error(dens_kernel(adjust = 0), class = "propensity_density_error")
  expect_error(
    dens_kernel(adjust = c(1, 2)),
    class = "propensity_density_error"
  )
  expect_error(
    dens_kernel(adjust = NA_real_),
    class = "propensity_density_error"
  )
  expect_error(dens_kernel(adjust = "1"), class = "propensity_density_error")
})

test_that("dens_kernel() matches kernel against stats::density()", {
  skip_on_cran()
  kernels <- eval(formals(stats::density.default)$kernel)

  for (kernel in kernels) {
    expect_identical(dens_kernel(kernel = kernel)$params$kernel, kernel)
  }

  # A typo is corrected against the list of valid names rather than passed on
  # to `stats::density()`.
  expect_error(dens_kernel(kernel = "gausian"), regexp = "gaussian")
  expect_error(dens_kernel(kernel = "nonesuch"), regexp = "epanechnikov")
})

test_that("dens_kernel() requires an integer-valued n of at least 2", {
  skip_on_cran()
  expect_error(dens_kernel(n = 1), class = "propensity_density_error")
  expect_error(dens_kernel(n = 0), class = "propensity_density_error")
  expect_error(dens_kernel(n = -512), class = "propensity_density_error")
  expect_error(dens_kernel(n = 512.5), class = "propensity_density_error")
  expect_error(dens_kernel(n = c(256, 512)), class = "propensity_density_error")
  expect_error(dens_kernel(n = NA_integer_), class = "propensity_density_error")
  expect_error(dens_kernel(n = "512"), class = "propensity_density_error")

  expect_equal(dens_kernel(n = 2)$params$n, 2)
  expect_equal(dens_kernel(n = 1024L)$params$n, 1024)
})

test_that("dens_fn() requires a function of at least one argument", {
  skip_on_cran()
  expect_error(dens_fn(1), class = "propensity_density_error")
  expect_error(dens_fn("dnorm"), class = "propensity_density_error")
  expect_error(dens_fn(NULL), class = "propensity_density_error")
  expect_error(
    dens_fn(function() 1),
    class = "propensity_density_error"
  )
})

# ---- as_density_spec() ------------------------------------------------------

test_that("as_density_spec() maps strings to the matching spec", {
  z <- density_z()

  from_string <- as_density_spec("normal")
  expect_identical(from_string$family, "normal")
  expect_identical(from_string$params, list())
  expect_equal(from_string$fn(z), stats::dnorm(z))

  from_string <- as_density_spec("laplace")
  expect_identical(from_string$family, "laplace")
  expect_equal(from_string$fn(z), exp(-abs(z)) / 2)

  from_string <- as_density_spec("kernel")
  expect_identical(from_string$family, "kernel")
  expect_identical(from_string$params, dens_kernel()$params)
  expect_null(from_string$fn)
})

test_that("as_density_spec() corrects a mistyped string", {
  skip_on_cran()
  expect_error(as_density_spec("kernal"), regexp = "kernel")
  expect_error(as_density_spec("gaussian"), regexp = "normal")
  expect_error(as_density_spec("dt_4"), regexp = "laplace")
})

test_that("as_density_spec() passes a spec through unchanged", {
  for (spec in list(
    dens_normal(),
    dens_laplace(),
    dens_t(df = 4),
    dens_kernel(adjust = 1.5),
    dens_fn(function(r) stats::dnorm(r))
  )) {
    expect_identical(as_density_spec(spec), spec)
  }
})

test_that("as_density_spec() wraps a bare function", {
  z <- density_z()
  spec <- as_density_spec(function(r) stats::dt(r, df = 3))

  expect_s3_class(spec, "propensity_density")
  expect_identical(spec$family, "function")
  expect_equal(spec$fn(z), stats::dt(z, df = 3))

  # The wrap is `dens_fn()`, so it refuses what `dens_fn()` refuses.
  expect_error(
    as_density_spec(function() 1),
    class = "propensity_density_error"
  )
})

test_that("as_density_spec() refuses more than one string", {
  skip_on_cran()
  expect_error(
    as_density_spec(c("normal", "laplace")),
    class = "propensity_density_error"
  )
  expect_error(
    as_density_spec(character(0)),
    class = "propensity_density_error"
  )
})

test_that("as_density_spec() refuses anything else", {
  skip_on_cran()
  expect_error(
    as_density_spec(1),
    class = "propensity_density_error"
  )
  expect_error(
    as_density_spec(NULL),
    class = "propensity_density_error"
  )
  expect_error(
    as_density_spec(NA),
    class = "propensity_density_error"
  )
  expect_error(
    as_density_spec(list(family = "normal")),
    class = "propensity_density_error"
  )
})

# ---- check_density_values() -------------------------------------------------

test_that("check_density_values() accepts a usable density", {
  expect_no_error(check_density_values(c(0.1, 0.2, 0.3), 3))
  # A zero is allowed as long as the density is not zero everywhere.
  expect_no_error(check_density_values(c(0, 0.2), 2))
})

test_that("check_density_values() refuses a malformed result", {
  skip_on_cran()
  expect_error(
    check_density_values("a", 1),
    class = "propensity_density_error"
  )
  expect_error(
    check_density_values(list(1, 2), 2),
    class = "propensity_density_error"
  )
  expect_error(
    check_density_values(c(0.1, NA, 0.3), 3),
    class = "propensity_density_error"
  )
  expect_error(
    check_density_values(c(0.1, 0.2), 3),
    class = "propensity_density_error"
  )
  expect_error(
    check_density_values(numeric(0), 3),
    class = "propensity_density_error"
  )
})

test_that("check_density_values() refuses non-finite or negative values", {
  skip_on_cran()
  expect_error(
    check_density_values(c(0.1, Inf), 2),
    class = "propensity_density_error"
  )
  expect_error(
    check_density_values(c(0.1, -Inf), 2),
    class = "propensity_density_error"
  )
  expect_error(
    check_density_values(c(0.1, -0.2), 2),
    class = "propensity_density_error"
  )
})

test_that("check_density_values() refuses an everywhere-zero density", {
  skip_on_cran()
  expect_error(
    check_density_values(c(0, 0, 0), 3),
    class = "propensity_density_error"
  )
})

test_that("check_density_values() names the argument it is checking", {
  skip_on_cran()
  expect_error(
    check_density_values(c(-1, 1), 2, what = ".numerator"),
    regexp = "numerator"
  )
})

# ---- density_eval() ---------------------------------------------------------

test_that("density_eval() reproduces the parametric densities", {
  z <- density_z()

  expect_equal(
    density_eval(dens_normal(), z),
    stats::dnorm(z)
  )
  expect_equal(
    density_eval(dens_laplace(), z),
    exp(-abs(z)) / 2
  )
  expect_equal(
    density_eval(dens_t(df = 4), z),
    stats::dt(z, df = 4)
  )
  expect_equal(
    density_eval(dens_fn(function(r) stats::dt(r, df = 9)), z),
    stats::dt(z, df = 9)
  )
})

test_that("density_eval() ignores fit_on and range for parametric families", {
  z <- density_z()

  expect_equal(
    density_eval(
      dens_normal(),
      z,
      fit_on = density_z(seed = 99),
      range = c(-10, 10)
    ),
    stats::dnorm(z)
  )
})

test_that("density_eval() fits the kernel with the spec's controls", {
  skip_on_cran()
  z <- density_z(n = 200)

  expect_equal(
    density_eval(dens_kernel(), z),
    kernel_oracle(z)
  )
  expect_equal(
    density_eval(dens_kernel(adjust = 1.5), z),
    kernel_oracle(z, adjust = 1.5)
  )
  expect_equal(
    density_eval(dens_kernel(bw = 0.4, n = 64), z),
    kernel_oracle(z, bw = 0.4, n = 64)
  )
  expect_equal(
    density_eval(dens_kernel(kernel = "epanechnikov"), z),
    kernel_oracle(z, kernel = "epanechnikov")
  )

  # The controls are not decoration: a wider bandwidth is a different density.
  expect_false(isTRUE(all.equal(
    density_eval(dens_kernel(adjust = 3), z),
    density_eval(dens_kernel(), z)
  )))
})

test_that("density_eval() fits the kernel on fit_on over the given range", {
  fit_on <- density_z(n = 200)
  grid <- seq(min(fit_on), max(fit_on), length.out = 50)
  range <- range(c(fit_on, grid))

  values <- density_eval(
    dens_kernel(),
    grid,
    fit_on = fit_on,
    range = range
  )

  expect_equal(values, kernel_oracle(grid, fit_on = fit_on, range = range))
  expect_length(values, length(grid))
  expect_false(anyNA(values))
  expect_true(all(is.finite(values)))
  expect_true(all(values >= 0))
})

test_that("density_eval() covers the whole supplied range without NA", {
  fit_on <- density_z(n = 200)
  range <- c(min(fit_on) - 1, max(fit_on) + 1)
  grid <- seq(range[1], range[2], length.out = 101)

  values <- density_eval(
    dens_kernel(),
    grid,
    fit_on = fit_on,
    range = range
  )

  expect_length(values, length(grid))
  expect_false(anyNA(values))
  expect_true(all(is.finite(values)))
})

test_that("density_eval() refuses a point outside the kernel's range", {
  skip_on_cran()
  fit_on <- density_z(n = 200)

  expect_error(
    density_eval(
      dens_kernel(),
      c(fit_on, max(fit_on) + 1),
      fit_on = fit_on,
      range = range(fit_on)
    ),
    class = "propensity_density_error"
  )
})

test_that("density_eval() checks what a user function returns", {
  skip_on_cran()
  z <- density_z(n = 10)

  expect_error(
    density_eval(dens_fn(function(r) -stats::dnorm(r)), z),
    class = "propensity_density_error"
  )
  expect_error(
    density_eval(dens_fn(function(r) rep(0, length(r))), z),
    class = "propensity_density_error"
  )
  expect_error(
    density_eval(dens_fn(function(r) 1), z),
    class = "propensity_density_error"
  )
  expect_error(
    density_eval(dens_fn(function(r) rep(NA_real_, length(r))), z),
    class = "propensity_density_error"
  )
  expect_error(
    density_eval(dens_fn(function(r) rep(Inf, length(r))), z),
    class = "propensity_density_error"
  )
  expect_error(
    density_eval(
      dens_fn(function(r) as.character(stats::dnorm(r))),
      z
    ),
    class = "propensity_density_error"
  )
})

test_that("density_eval() refuses a kernel it cannot fit", {
  skip_on_cran()
  z <- density_z(n = 10)

  # Residuals that do not vary leave the estimate no range to be fit over,
  # which `stats::approxfun()` reaches as a warning before it reaches it as an
  # error.
  expect_error(
    density_eval(dens_kernel(), rep(0.5, 10)),
    class = "propensity_density_error"
  )

  # A bandwidth is read from the spread of at least two residuals.
  expect_error(
    density_eval(dens_kernel(), 0.5),
    class = "propensity_density_error"
  )

  # A missing residual is refused here rather than by `stats::density()`,
  # whichever of the two arguments it arrives in.
  expect_error(
    density_eval(dens_kernel(), c(z[-1], NA)),
    class = "propensity_density_error"
  )
  expect_error(
    density_eval(dens_kernel(), c(z, NA), fit_on = z),
    class = "propensity_density_error"
  )
})

test_that("density_eval() refuses an infinite standardized residual", {
  skip_on_cran()
  z <- density_z(n = 10)

  # An infinite residual leaves the estimate an infinite end to be fit to,
  # which `stats::density()` reaches as an error about its own arguments.
  expect_error(
    density_eval(dens_kernel(), c(z, Inf)),
    class = "propensity_density_error"
  )

  # An infinite residual in `fit_on` alone never reaches the ends of the
  # estimate, so the kernel is fit over a range the residuals overflow and the
  # density it estimates integrates to less than one, with nothing said.
  expect_error(
    density_eval(dens_kernel(), z, fit_on = c(z, Inf), range = range(z)),
    class = "propensity_density_error"
  )
})

test_that("density_eval() refuses an empty kernel fit before reading a range", {
  skip_on_cran()
  # The range a kernel is fit over defaults to the range of the residuals, and
  # `base::range()` of nothing is a pair of warnings about missing arguments
  # before it is a pair of infinities. The sample size is refused first.
  expect_no_warning(
    expect_error(
      density_eval(dens_kernel(), numeric(0)),
      class = "propensity_density_error"
    )
  )
})

test_that("density_eval() tells a reversed range from a range of no width", {
  skip_on_cran()
  z <- density_z(n = 10)

  # A range whose ends are the wrong way round is a range the caller wrote
  # backwards, not residuals that do not vary.
  expect_error(
    density_eval(dens_kernel(), z, range = c(2, -2)),
    class = "propensity_density_error",
    regexp = "reversed"
  )

  constant <- expect_error(
    density_eval(dens_kernel(), z, range = c(2, 2)),
    class = "propensity_density_error"
  )

  expect_false(grepl("reversed", conditionMessage(constant)))
})

test_that("density_eval() refuses a range that is not two finite ends", {
  skip_on_cran()
  z <- density_z(n = 10)

  # The guard reads the ends of the range it was handed, so it has to hold that
  # there are two of them and that each is a number a kernel can be fit to. An
  # infinite end passed the missingness test and reached `stats::density()` as
  # an error about its own `from` and `to`; a range of the wrong length was
  # indexed for an end it does not have.
  expect_error(
    density_eval(dens_kernel(), z, range = c(-Inf, 2)),
    class = "propensity_density_error"
  )
  expect_error(
    density_eval(dens_kernel(), z, range = c(-2, Inf)),
    class = "propensity_density_error"
  )
  expect_error(
    density_eval(dens_kernel(), z, range = 2),
    class = "propensity_density_error"
  )
  expect_error(
    density_eval(dens_kernel(), z, range = c(-2, 0, 2)),
    class = "propensity_density_error"
  )

  # A missing end is still refused as the missing end it is.
  expect_error(
    density_eval(dens_kernel(), z, range = c(NA_real_, 2)),
    class = "propensity_density_error"
  )

  expect_propensity_error(density_eval(dens_kernel(), z, range = c(-Inf, 2)))
  expect_propensity_error(density_eval(dens_kernel(), z, range = 2))
})

test_that("density_eval() drops the shape of a matrix result", {
  skip_on_cran()
  z <- density_z(n = 10)

  expect_equal(
    density_eval(dens_fn(function(r) matrix(stats::dnorm(r), ncol = 1)), z),
    stats::dnorm(z)
  )

  # A matrix that holds more than one value per observation is still the wrong
  # length, whatever its shape.
  expect_error(
    density_eval(
      dens_fn(function(r) cbind(stats::dnorm(r), stats::dnorm(r))),
      z
    ),
    class = "propensity_density_error"
  )
})

# ---- the scale a density is read at -----------------------------------------

# `density_scale_estimate()` is the one estimator of the spread both densities
# of a continuous exposure's ratio are read at, and `laplace_sigma_mle()` is the
# closed form it reaches for the Laplace. The equation the estimate is the root
# of lives beside the stacked system that solves it, and is tested in
# tests/testthat/test-ipw-psi.R. All three are internal, and are called here by
# name the way the rest of the suite calls internals.

# Residuals from a law with tails heavier than a normal's, so that the mean
# absolute residual and the root mean square stand about a factor of sqrt(2)
# apart and no test below can pass on one where it meant the other.
density_scale_residuals <- withr::with_seed(20260902, {
  u <- stats::runif(200) - 0.5

  -sign(u) * log(1 - 2 * abs(u))
})

test_that("laplace_sigma_mle() is the mean absolute residual", {
  residuals <- density_scale_residuals

  # The oracle maximizes the Laplace likelihood itself rather than evaluating
  # the closed form, so what is under test is that the closed form is where the
  # likelihood is maximized. The tolerance is the search's rather than the
  # estimator's: a maximum found by search settles to about the square root of
  # the machine epsilon.
  expect_equal(
    laplace_sigma_mle(residuals),
    laplace_scale_mle(residuals),
    tolerance = 1e-6
  )
  expect_equal(laplace_sigma_mle(residuals), mean(abs(residuals)))

  # It is the estimator the root mean square is not.
  expect_false(isTRUE(all.equal(
    laplace_sigma_mle(residuals),
    sqrt(mean(residuals^2)),
    tolerance = 0.1
  )))

  # A residual that is not there is one the likelihood cannot read, exactly as
  # it is one the root mean square does not average.
  gappy <- residuals
  gappy[c(3, 17)] <- NA

  expect_equal(laplace_sigma_mle(gappy), mean(abs(residuals[-c(3, 17)])))
})

test_that("density_scale_estimate() takes the root mean square by default", {
  skip_on_cran()
  residuals <- density_scale_residuals
  rms <- sqrt(mean(residuals^2))

  # A density that names no estimator, and every family that carries no
  # `sigma_method` at all, is spread by the moment estimator, which is the
  # maximum likelihood scale of the normal and the spread every family has
  # always been read at.
  expect_equal(density_scale_estimate(residuals, NULL), rms)
  expect_equal(density_scale_estimate(residuals, dens_normal()), rms)
  expect_equal(density_scale_estimate(residuals, dens_kernel()), rms)
  expect_equal(
    density_scale_estimate(residuals, dens_fn(function(z) stats::dnorm(z))),
    rms
  )

  # A family that has an estimator of its own and was asked not to use it is
  # read at the moment estimator too. The estimator follows what the density
  # asks for, not the family it names.
  expect_equal(
    density_scale_estimate(residuals, dens_laplace(sigma_method = "rms")),
    rms
  )
  expect_equal(
    density_scale_estimate(residuals, dens_t(4, sigma_method = "rms")),
    rms
  )
})

test_that("density_scale_estimate() reads the family a density is fit under", {
  residuals <- density_scale_residuals

  expect_equal(
    density_scale_estimate(residuals, dens_laplace()),
    laplace_scale_mle(residuals),
    tolerance = 1e-6
  )
  expect_equal(
    density_scale_estimate(residuals, dens_laplace(sigma_method = "mle")),
    mean(abs(residuals))
  )
  expect_equal(
    density_scale_estimate(residuals, dens_t(4, sigma_method = "mle")),
    t_scale_mle(residuals, df = 4),
    tolerance = 1e-8
  )

  # The Laplace answer is the mean absolute residual rather than the moment
  # estimator, which these residuals put about 40 percent away from it, so an
  # estimate that reached the moment estimator could not pass the assertions
  # above. The t answer is not separated here and is not asked to be: a t with
  # four degrees of freedom fit to Laplace residuals lands within a thousandth
  # of their mean absolute deviation, so what tells the two estimators apart is
  # the oracle each is held against rather than a gap between their answers.
  expect_false(isTRUE(all.equal(
    density_scale_estimate(residuals, dens_laplace()),
    density_scale_estimate(residuals, dens_normal()),
    tolerance = 0.05
  )))
})

test_that("density_scale_estimate() reads the residuals that are there", {
  residuals <- density_scale_residuals
  gappy <- residuals
  gappy[c(3, 17)] <- NA
  present <- residuals[-c(3, 17)]

  expect_equal(
    density_scale_estimate(gappy, dens_laplace()),
    mean(abs(present))
  )
  expect_equal(
    density_scale_estimate(gappy, dens_normal()),
    sqrt(mean(present^2))
  )
})

test_that("a scale estimator the package does not have is refused", {
  skip_on_cran()
  # Only the t and the Laplace can ask to be fit under themselves, because no
  # other constructor takes `sigma_method`. A specification that asks anyway is
  # one the package cannot build, and it is refused rather than passed over for
  # a spread of nothing, which would leave every weight missing and the stacked
  # system solving an equation no weight was built at.
  spec <- new_density_spec(
    "normal",
    fn = function(z) stats::dnorm(z),
    sigma_method = "mle"
  )

  expect_error(
    density_scale_estimate(density_scale_residuals, spec),
    class = "propensity_density_error"
  )

  # The refusal reads against the function the user called rather than against
  # the estimator, which is internal.
  cnd <- rlang::catch_cnd(
    density_scale_estimate(
      density_scale_residuals,
      spec,
      call = rlang::call2("wt_ate")
    ),
    classes = "propensity_density_error"
  )

  expect_identical(conditionCall(cnd), quote(wt_ate()))
})

test_that("density_specs_agree() tells the scale estimators apart", {
  skip_on_cran()
  # Two Laplace weights built with different scale estimators are ratios of
  # densities of different widths, so the records they carry do not agree and
  # the weights do not combine silently.
  expect_true(density_specs_agree(dens_laplace(), dens_laplace()))
  expect_true(density_specs_agree(
    dens_laplace(sigma_method = "rms"),
    dens_laplace(sigma_method = "rms")
  ))
  expect_true(density_specs_agree(
    dens_laplace(sigma_method = "mle"),
    dens_laplace()
  ))

  expect_false(density_specs_agree(
    dens_laplace(sigma_method = "mle"),
    dens_laplace(sigma_method = "rms")
  ))

  # The family still tells them apart on its own, whatever the estimator.
  expect_false(density_specs_agree(dens_laplace(), dens_normal()))
  expect_false(density_specs_agree(
    dens_laplace(sigma_method = "rms"),
    dens_t(4, sigma_method = "rms")
  ))
})

# ---- print and format -------------------------------------------------------

# The printed forms are pinned as exact text here rather than by snapshot: the
# constructors do not exist yet in this round, so a snapshot would record the
# absence rather than the format.

test_that("format() writes the family and its parameters", {
  expect_identical(format(dens_normal()), "normal")
  expect_identical(format(dens_laplace()), "laplace")
  expect_identical(format(dens_t(df = 4)), "t(df = 4)")
  expect_identical(
    format(dens_kernel()),
    'kernel(bw = "nrd0", adjust = 1, kernel = "gaussian", n = 512)'
  )
  expect_identical(
    format(dens_kernel(bw = 0.5, adjust = 1.5, kernel = "cosine", n = 64)),
    'kernel(bw = 0.5, adjust = 1.5, kernel = "cosine", n = 64)'
  )
  expect_identical(format(dens_fn(function(r) stats::dnorm(r))), "function")
})

test_that("print() wraps the format in angle brackets", {
  expect_output(print(dens_normal()), "<density: normal>", fixed = TRUE)
  expect_output(print(dens_laplace()), "<density: laplace>", fixed = TRUE)
  expect_output(print(dens_t(df = 4)), "<density: t(df = 4)>", fixed = TRUE)
  expect_output(
    print(dens_kernel()),
    '<density: kernel(bw = "nrd0", adjust = 1, kernel = "gaussian", n = 512)>',
    fixed = TRUE
  )
  expect_output(
    print(dens_fn(function(r) stats::dnorm(r))),
    "<density: function>",
    fixed = TRUE
  )
})

# ---- refusal messages -------------------------------------------------------

# What each refusal says, and the class it carries. A name-like argument is
# matched with `rlang::arg_match()`, which corrects a near miss against the list
# of names and raises rlang's own error, so the bandwidth rule names and the
# kernel names are refused the same way the family strings are. A value-shaped
# argument is refused with `propensity_density_error`.

test_that("the constructors say what they refuse", {
  skip_on_cran()
  expect_propensity_error(dens_t(df = -1))
  expect_propensity_error(dens_t(df = c(2, 4)))
  expect_propensity_error(dens_t(df = "4"))
  expect_propensity_error(dens_kernel(bw = 0))
  expect_propensity_error(dens_kernel(bw = "silverman"))
  expect_propensity_error(dens_kernel(adjust = "1"))
  expect_propensity_error(dens_kernel(kernel = "gausian"))
  expect_propensity_error(dens_kernel(n = 512.5))
  expect_propensity_error(dens_fn("dnorm"))
  expect_propensity_error(dens_fn(function() 1))
})

test_that("as_density_spec() says what it refuses", {
  skip_on_cran()
  expect_propensity_error(as_density_spec("kernal"))
  expect_propensity_error(as_density_spec(1))
})

test_that("check_density_values() says what went wrong", {
  skip_on_cran()
  z <- density_z(n = 4)

  expect_propensity_error(check_density_values("a", 4))
  expect_propensity_error(check_density_values(c(0.1, 0.2), 4))
  expect_propensity_error(check_density_values(c(0.1, NA, 0.3, 0.4), 4, z = z))
  expect_propensity_error(
    check_density_values(c(0.1, -0.2, Inf, 0.4), 4, z = z)
  )
  expect_propensity_error(check_density_values(rep(0, 4), 4, z = z))
  expect_propensity_error(
    check_density_values(c(-1, 1, 1, 1), 4, what = ".numerator", z = z)
  )
})

test_that("a kernel that cannot be fit says why", {
  skip_on_cran()
  z <- density_z(n = 10)

  expect_propensity_error(density_eval(dens_kernel(), rep(0.5, 10)))
  expect_propensity_error(density_eval(dens_kernel(), 0.5))
  expect_propensity_error(density_eval(dens_kernel(), c(z[-1], NA)))
  expect_propensity_error(density_eval(dens_kernel(), c(z, NA), fit_on = z))
  expect_propensity_error(density_eval(dens_kernel(), c(z, Inf)))
  expect_propensity_error(density_eval(dens_kernel(), z, range = c(2, -2)))
})

test_that("as_density_spec() says what it refuses more than one of", {
  skip_on_cran()
  expect_propensity_error(as_density_spec(c("normal", "laplace")))
})

test_that("a refusal names the function the density was supplied to", {
  skip_on_cran()
  z <- density_z(n = 5)
  weight_from_density <- function(.density) {
    density_eval(as_density_spec(.density), z)
  }

  expect_propensity_error(weight_from_density("kernal"))
  expect_propensity_error(weight_from_density(function(r) -stats::dnorm(r)))
  expect_propensity_error(weight_from_density(dens_fn(function(r) r)))
})
