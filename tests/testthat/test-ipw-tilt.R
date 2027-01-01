# ipw() with overlap weights for a continuous exposure
#
# The weights are `w_i = 1{q_lo <= A_i <= q_hi} h_i f(A_i) / f(A_i | x_i)`,
# with `h_i` the tilt of `tilt_log_integral()` and `q_lo`, `q_hi` the dose
# range. The stacked system carries the two limits as parameters with
# linearized quantile rows, recomputes the tilt at every evaluation on one
# quadrature rule, and holds the in-range set and the normalizing constant at
# the values the weights recorded. The delete-one-cluster variance is then the
# one a continuous `"ate"` fit reports. Several tests name a seed of
# `tilt_stack_data()`: those are the seeds the design measured on its
# hand-built stack, and the figure beside each bound is that measurement.

# ---- fits ---------------------------------------------------------------------

# The dose model of the hand-built stack, overlap weights built from it, and a
# marginal structural model of the outcome on the dose.
tilt_fits <- function(
  data,
  alpha = 0.01,
  .density = "normal",
  formula = y ~ a,
  numerator = "marginal"
) {
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  data$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ato(dm, .density = .density, alpha = alpha, numerator = numerator)
  )
  om <- stats::lm(formula, data = data, weights = w)

  list(dm = dm, om = om, data = data, w = data$w)
}

# `ipw()` on those fits, clustered on `g` unless `clustered` is false.
tilt_ipw <- function(fits, clustered = TRUE, ...) {
  if (clustered) {
    ipw(fits$dm, fits$om, .data = fits$data, .cluster = g, ...)
  } else {
    ipw(fits$dm, fits$om, ...)
  }
}

# The same with the solve in balanced coordinates refused, so that the system
# is solved directly.
tilt_ipw_direct <- function(fits, clustered = TRUE, ...) {
  with_mocked_bindings(
    tilt_ipw(fits, clustered, ...),
    ipw_solve_balanced = function(...) NULL
  )
}

# The standard error of the dose slope, the one row a model `y ~ a` reports.
slope_se <- function(result) {
  result$estimates$std.err[[1]]
}

# The standard error of a parameter of the stack, by its label.
theta_se <- function(result, label) {
  theta <- result$fit@theta
  pos <- match(label, names(theta))
  sqrt(diag(result$fit@variance))[[pos]]
}

# The weights the stacked system rebuilds at its seed, the seed itself, and the
# stacked equations evaluated there.
tilt_seed <- function(fits, .data = NULL) {
  spec <- ipw_spec_continuous(fits$dm, fits$om, .data = .data)
  layout <- ipw_theta_layout(spec)
  list(
    spec = spec,
    layout = layout,
    weights = as.double(ipw_weights_at_init(spec, layout)),
    psi = build_ipw_psi(spec, layout)(layout$init)
  )
}

# The largest relative difference between two sets of weights over the units
# with a positive weight, and whether the two have their zeros in the same
# places.
expect_same_weights <- function(got, expected, tolerance) {
  expect_identical(got == 0, expected == 0)
  positive <- expected > 0
  expect_lte(max(abs(got[positive] / expected[positive] - 1)), tolerance)
}

# ---- the weights at the seed ------------------------------------------------

test_that("the weights ipw() rebuilds at the seed are the weights wt_ato() gave", {
  # Both sides read one quadrature level for every unit, and the range and the
  # constant the weights recorded, so what is left is rounding in the exposure
  # the dose model's fit carries, which reached 2.2e-16 in the density ratio.
  # Without trimming the normal family's integral is a closed form, which
  # exists only while the marginal variance is below twice the conditional
  # one, as it is in good overlap and not in moderate overlap.
  cases <- list(
    list(scenario = "moderate", alpha = 0.01, density = "normal"),
    list(scenario = "good", alpha = 0, density = "normal"),
    list(scenario = "moderate", alpha = 0.01, density = dens_t(5)),
    list(scenario = "moderate", alpha = 0.01, density = "laplace")
  )

  for (case in cases) {
    fits <- tilt_fits(
      tilt_stack_data(1, case$scenario),
      alpha = case$alpha,
      .density = case$density
    )
    seed <- tilt_seed(fits)

    expect_same_weights(seed$weights, as.double(fits$w), 1e-10)

    # Every row is at its root at the seed, the quantile rows included.
    expect_false(anyNA(seed$psi))
    expect_lt(max(abs(rowSums(seed$psi))) / ncol(seed$psi), 1e-10)
  }
})

test_that("the tilt block holds the recorded dose range as q_lo and q_hi", {
  data <- tilt_stack_data(1, "good")
  fits <- tilt_fits(data)
  seed <- tilt_seed(fits)
  idx <- seed$layout$idx

  expect_named(
    idx,
    c("ps", "stab", "tilt", "out", "mu", "contrast", "by_mu", "by_contrast")
  )
  tilt <- seed$layout$init[idx$tilt]
  expect_named(tilt, c("q_lo", "q_hi"))
  expect_identical(unname(tilt), density_meta(fits$w)$dose_range)

  # The quantile rows are the two rows of the block.
  expect_identical(nrow(seed$psi), length(seed$layout$init))

  # Without trimming there are no limits to estimate.
  untrimmed <- tilt_seed(tilt_fits(data, alpha = 0))
  expect_length(untrimmed$layout$idx$tilt, 0L)
  expect_false(any(c("q_lo", "q_hi") %in% names(untrimmed$layout$init)))
})

test_that("the layout of an ate fit is unchanged", {
  data <- tilt_stack_data(1, "good")
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  data$w <- wt_ate(dm, stabilize = TRUE)
  om <- stats::lm(y ~ a, data = data, weights = w)
  layout <- ipw_theta_layout(ipw_spec_continuous(dm, om))

  expect_named(
    layout$idx,
    c("ps", "stab", "out", "mu", "contrast", "by_mu", "by_contrast")
  )
})

test_that("a dose equal to a limit of the range keeps its weight in ipw()", {
  skip_on_cran()
  # At n = 1001 and alpha = 0.01, (n - 1) alpha is a whole number, so the lower
  # limit is the 11th smallest dose exactly. A limit recomputed from the dose
  # model's fitted values plus residuals can differ from it in the last bit,
  # which would move that unit out of the range.
  data <- tilt_stack_data(1, "good", G = 1001, m = 1)
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  range <- stats::quantile(data$a, c(0.01, 0.99), type = 7, names = FALSE)
  expect_identical(range[1], sort(data$a)[11])
  at_limit <- match(range, data$a)

  quietly <- function(code) {
    withr::with_options(list(propensity.quiet = TRUE), code)
  }
  routes <- list(
    model = quietly(wt_ato(dm)),
    means = quietly(wt_ato(as.double(stats::fitted(dm)), .exposure = data$a))
  )

  for (route in names(routes)) {
    data$w <- routes[[route]]
    om <- stats::lm(y ~ a, data = data, weights = w)
    fits <- list(dm = dm, om = om, data = data, w = data$w)

    expect_identical(density_meta(fits$w)$dose_range, range, label = route)
    seed <- tilt_seed(fits)
    expect_true(all(seed$weights[at_limit] > 0), label = route)

    expect_no_error(tilt_ipw(fits, clustered = FALSE))
    expect_no_error(ipw(dm, om, .data = data))
  }
})

test_that("a subset of the rows reads the range and the constant from the record", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good", G = 1001, m = 1)
  # The covariate the outcome model reads is missing for 40 units, so the
  # analyzed rows are fewer than the rows the weights were built on.
  data$v <- stats::rnorm(nrow(data))
  data$v[seq(5, nrow(data), by = 25)] <- NA

  # The unit inside the range with the largest tilt sets the constant the
  # weights are scaled by, and it is among the units left out. Recomputed over
  # the units that remain, the constant would change every weight by more than
  # the tolerance below, so agreement shows the recorded one is read.
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  inside <- withr::with_options(list(propensity.quiet = TRUE), wt_ato(dm)) > 0
  tilt <- as.double(ps_tilt(dm, estimand = "ato"))
  largest <- which.max(ifelse(inside, tilt, -Inf))
  data$v[largest] <- NA
  kept <- !is.na(data$v)
  expect_gt(1 - max(tilt[inside & kept]) / max(tilt[inside]), 1e-8)

  fits <- tilt_fits(data, formula = y ~ a + v)

  # The quadrature level is chosen again over the units that remain, so the
  # weights agree to the accuracy of the quadrature rather than bit for bit.
  seed <- tilt_seed(fits, .data = fits$data)
  expect_same_weights(seed$weights, as.double(fits$w)[kept], 1e-9)
  expect_identical(
    unname(seed$layout$init[seed$layout$idx$tilt]),
    density_meta(fits$w)$dose_range
  )
})

# ---- the variance against refits ---------------------------------------------

test_that("the standard error of the slope agrees with a delete-one-cluster refit", {
  skip_on_cran()

  # Good overlap: measured 0.989 to 1.007 on the hand-built stack over seeds 1
  # to 12. Moderate overlap: measured 0.894 to 1.058. The gap there is the
  # one-step approximation at an effective sample size of 8 to 126, not the
  # quantile rows: without the rows, against the refit with the range also
  # held, it was 0.891 to 0.998.
  bounds <- list(good = 0.05, moderate = 0.15)
  ratios <- list()
  for (scenario in names(bounds)) {
    for (seed in 1:4) {
      data <- tilt_stack_data(seed, scenario)
      result <- tilt_ipw(tilt_fits(data))
      refit <- tilt_refit_jackknife(data, hold = "limits")
      ratio <- slope_se(result) / refit
      ratios[[scenario]] <- c(ratios[[scenario]], ratio)
      expect_lte(
        abs(ratio - 1),
        bounds[[scenario]],
        label = paste(scenario, "seed", seed)
      )
    }
  }

  # The refit that also re-estimates the in-range set is larger than the one
  # that holds it in at least one of the seeds in good overlap, where the
  # units at the boundary have ordinary weights: measured 1.01, 1.31, 1.03,
  # and 1.58 on seeds 1 to 4. In moderate overlap they agreed in all four, so
  # nothing is asserted there.
  moved <- vapply(
    1:4,
    function(seed) {
      data <- tilt_stack_data(seed, "good")
      tilt_refit_jackknife(data, hold = "none") /
        tilt_refit_jackknife(data, hold = "limits")
    },
    numeric(1)
  )
  expect_true(any(moved > 1.05))
})

test_that("the quantile rows move the standard error where overlap is moderate", {
  skip_on_cran()
  without_rows <- function(code) {
    with_mocked_bindings(code, ipw_tilt_quantile_rows = function() FALSE)
  }

  # Good overlap: the rows change the slope's standard error by less than 2%
  # (measured 0.992 to 1.007 over 12 seeds).
  for (seed in 1:2) {
    fits <- tilt_fits(tilt_stack_data(seed, "good"))
    with_rows <- tilt_ipw(fits)
    without <- without_rows(tilt_ipw(fits))
    expect_false("q_lo" %in% names(without$fit@theta))
    expect_lt(abs(slope_se(without) / slope_se(with_rows) - 1), 0.02)
  }

  # Moderate overlap at seed 2: at least 5% smaller without them (measured
  # 0.133 against 0.153). The rows do not always raise the standard error, so
  # no direction is asserted in general.
  fits <- tilt_fits(tilt_stack_data(2, "moderate"))
  expect_lt(
    slope_se(without_rows(tilt_ipw(fits))),
    0.95 * slope_se(tilt_ipw(fits))
  )
})

# ---- coverage -------------------------------------------------------------------

# The share of 300 data sets of `scenario`, 100 clusters of 10, in which the 95%
# interval for the slope of `y ~ a` under overlap weights covers 0.6. The
# tilt is symmetric in x1, so the curve of the overlap population is a line of
# slope 0.6 in the paper's outcome model. The seeds are the first 300 of the
# 1,000 measured beforehand on a hand-built stack.
#
# The clusters are supplied as a vector, without `.data`, because `ipw()` would
# refuse the correct `.data` in 37 of the 300 moderate data sets. It checks the
# rows by rebuilding the outcome model's fitted values to 1e-10, and `lm()` is
# less exact than that for a unit in one of the first two rows whose weight is
# 1e-7 or less.
#
# The three tests take about 1,000 seconds of processor time together, so they
# are skipped on CI as well as on CRAN. Run them locally before a release.
tilt_coverage <- function(scenario) {
  covered <- vapply(
    5000 + seq_len(300),
    function(seed) {
      fits <- tilt_fits(tilt_stack_data(seed, scenario))
      result <- ipw(fits$dm, fits$om, .cluster = fits$data$g)
      estimates <- result$estimates
      estimates$ci.lower[[1]] <= 0.6 && 0.6 <= estimates$ci.upper[[1]]
    },
    logical(1)
  )
  mean(covered)
}

# This is a smoke test. With 300 data sets a method that covers 0.90 passes the
# first band about one time in seven, and a few percent in the standard error,
# which is what the quantile rows contribute, would go unseen. The tests of the
# standard error against refits, of the quantile rows, and of the density in
# them carry those.
test_that("the interval for the slope covers 0.6 under good overlap", {
  skip_on_cran()
  skip_on_ci()
  # Measured on the hand-built stack: 0.955 over 1,000 data sets. The binomial
  # standard error at 300 is 0.012, so the band is 2.9 below and 2.1 above.
  coverage <- tilt_coverage("good")
  expect_gte(coverage, 0.92)
  expect_lte(coverage, 0.98)
})

test_that("the interval for the slope covers 0.6 when a third of the dose is explained", {
  skip_on_cran()
  skip_on_ci()
  # Measured on the hand-built stack: 0.946 over 1,000 data sets.
  coverage <- tilt_coverage("r35")
  expect_gte(coverage, 0.91)
  expect_lte(coverage, 0.975)
})

test_that("the interval for the slope undercovers no more than measured under moderate overlap", {
  skip_on_cran()
  skip_on_ci()
  # Measured on the hand-built stack: 0.921 over 1,000 data sets, binomial
  # standard error 0.016 at 300. This cell records the undercoverage the
  # documentation states: the assertion is that the build is no worse than the
  # hand-built stack.
  coverage <- tilt_coverage("moderate")
  expect_gte(coverage, 0.87)
  expect_lte(coverage, 0.96)
})

# ---- the density in the quantile rows ------------------------------------------

test_that("the density at the quantiles is the Hall and Sheather difference quotient", {
  for (n in c(200, 1000, 5000)) {
    a <- withr::with_seed(n, stats::rexp(n))
    expect_equal(
      tilt_quantile_density(a, 0.01),
      hand_quantile_density(a, 0.01),
      tolerance = 1e-12
    )
  }

  # Rescaling the dose rescales the density exactly.
  a <- withr::with_seed(1, stats::rnorm(1000))
  expect_equal(
    tilt_quantile_density(a * 1e3, 0.01) * 1e3,
    tilt_quantile_density(a, 0.01),
    tolerance = 1e-12
  )
})

test_that("the bandwidth of the density is computed once from alpha", {
  # At alpha = 1e-17, 1 - alpha rounds to 1. A bandwidth recomputed there
  # would be 0, and the upper density 0 / 0.
  a <- withr::with_seed(1, stats::rnorm(1001))
  f <- tilt_quantile_density(a, 1e-17)
  expect_true(all(is.finite(f) & f > 0))
  expect_equal(f, hand_quantile_density(a, 1e-17), tolerance = 1e-12)

  # At alpha = 1e-25 and this size the bandwidth is about 3e-18, narrower
  # than the spacing of doubles just below 1, so the upper interval has no
  # width.
  expect_error(
    tilt_quantile_density(a, 1e-25),
    class = "propensity_tilt_alpha_error"
  )
})

test_that("ipw() fits overlap weights at a very small alpha", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good", G = 1001, m = 1)
  result <- tilt_ipw(tilt_fits(data, alpha = 1e-17), clustered = FALSE)
  expect_true(is.finite(theta_se(result, "q_lo")))
  expect_true(is.finite(theta_se(result, "q_hi")))
  expect_true(all(is.finite(result$estimates$std.err)))

  fits <- tilt_fits(data, alpha = 1e-25)
  expect_snapshot(
    tilt_ipw(fits, clustered = FALSE),
    error = TRUE,
    cnd_class = TRUE
  )
})

test_that("the standard error of a limit is the one its quantile row implies", {
  skip_on_cran()
  # The quantile row depends on its limit alone, so the stack and the formula
  # differ only by the differencing.
  data <- tilt_stack_data(1, "skew")
  fits <- tilt_fits(data)
  result <- tilt_ipw(fits)

  range <- density_meta(fits$w)$dose_range
  f <- hand_quantile_density(data$a, 0.01)
  expect_equal(
    theta_se(result, "q_lo"),
    hand_quantile_se(data$a, data$g, range[1], f[1]),
    tolerance = 1e-6
  )
  expect_equal(
    theta_se(result, "q_hi"),
    hand_quantile_se(data$a, data$g, range[2], f[2]),
    tolerance = 1e-6
  )
})

test_that("the standard error of a limit tracks the spread of the empirical quantile", {
  skip_on_cran()
  # Measured over 2,000 data sets of the skewed scenario: 1.12 for the lower
  # limit and 1.17 for the upper. The working marginal density gives 0.61 and
  # 2.88, and a kernel estimate 0.81 and 0.89, so the band fails both.
  draws <- vapply(
    1:300,
    function(seed) {
      data <- tilt_stack_data(seed, "skew")
      range <- stats::quantile(
        data$a,
        c(0.01, 0.99),
        type = 7,
        names = FALSE
      )
      f <- tilt_quantile_density(data$a, 0.01)
      c(
        q_lo = range[1],
        q_hi = range[2],
        se_lo = hand_quantile_se(data$a, data$g, range[1], f[1]),
        se_hi = hand_quantile_se(data$a, data$g, range[2], f[2])
      )
    },
    numeric(4)
  )

  ratio_lo <- mean(draws["se_lo", ]) / stats::sd(draws["q_lo", ])
  ratio_hi <- mean(draws["se_hi", ]) / stats::sd(draws["q_hi", ])
  expect_gte(ratio_lo, 0.95)
  expect_lte(ratio_lo, 1.40)
  expect_gte(ratio_hi, 0.95)
  expect_lte(ratio_hi, 1.40)
})

test_that("a limit that many units share is held fixed in the standard errors", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good")
  data$a <- round(data$a)
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  data$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ato(dm, exposure_type = "continuous")
  )
  om <- stats::lm(y ~ a, data = data, weights = w)
  fits <- list(dm = dm, om = om, data = data, w = data$w)

  range <- density_meta(fits$w)$dose_range
  expect_true(all(range %in% data$a))
  held <- is.infinite(tilt_quantile_density(data$a, 0.01))
  expect_true(any(held))

  # The message is said once for the fit, with its class.
  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(result <- tilt_ipw(fits), cnd_class = TRUE)

  for (limit in c("q_lo", "q_hi")[held]) {
    expect_identical(theta_se(result, limit), 0, label = limit)
  }
  outcome <- utils::tail(sqrt(diag(result$fit@variance)), 2L)
  expect_true(all(is.finite(outcome) & outcome > 0))
  expect_true(all(is.finite(result$estimates$std.err)))
})

test_that("a shared limit is held whether or not the dose model keeps its frame", {
  skip_on_cran()
  # Every dose below 0.1 is set to 0.1, so the lower limit is a value many
  # units share. A dose model fit with `model = FALSE` records no response,
  # and its fitted values plus residuals need not repeat the shared value
  # exactly: here they gave a finite density at the lower limit, near 1e14.
  # The doses in the supplied data cover the model's rows in order, so those
  # are read instead, and the limit is held as it is with the frame.
  data <- tilt_stack_data(2, "good")
  data$a <- pmax(0.1, data$a + 1.5)
  framed <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  data$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ato(framed, exposure_type = "continuous")
  )
  om <- stats::lm(y ~ a, data = data, weights = w)
  expect_identical(density_meta(data$w)$dose_range[[1]], 0.1)

  results <- list()
  for (frame in c(TRUE, FALSE)) {
    label <- paste("model =", frame)
    dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data, model = frame)
    seen <- jk_conditions(ipw(dm, om, .data = data, .cluster = g))
    expect_identical(
      sum(seen$classes == "propensity_ipw_dose_range_held_message"),
      1L,
      label = label
    )
    expect_identical(theta_se(seen$value, "q_lo"), 0, label = label)
    results[[label]] <- sqrt(diag(seen$value$fit@variance))
  }
  expect_equal(results[[2]], results[[1]], tolerance = 1e-8)
})

test_that("the density at the quantiles is read over the dose model's rows", {
  skip_on_cran()
  # A subset of the rows does not cover the dose model's fit, so the density
  # at the quantiles is read from that fit, with or without its frame.
  data <- tilt_stack_data(1, "good")
  data$v <- stats::rnorm(nrow(data))
  data$v[seq(5, nrow(data), by = 5)] <- NA
  fits <- tilt_fits(data, formula = y ~ a + v)
  full <- tilt_quantile_density(data$a, 0.01)
  subset <- tilt_quantile_density(data$a[!is.na(data$v)], 0.01)
  expect_gt(max(abs(subset / full - 1)), 1e-3)

  for (frame in c(TRUE, FALSE)) {
    fits$dm <- stats::lm(
      a ~ x1 + x2 + x3 + x4 + x5,
      data = data,
      model = frame
    )
    spec <- ipw_spec_continuous(fits$dm, fits$om, .data = fits$data)
    expect_equal(
      spec$tilt$rows$fhat,
      full,
      tolerance = 1e-10,
      label = paste("model =", frame)
    )
  }
})

# ---- units ----------------------------------------------------------------------

test_that("the estimates and standard errors do not depend on the units of the dose", {
  skip_on_cran()
  # The tolerances of the continuous ate fit's test of units, whose measured
  # changes were 5.5e-8 on the direct solve and 4.3e-5 on the balanced one.
  # What the overlap weights add was measured on the hand-built stack: the
  # weights changed by at most 4.9e-13, the density at the quantiles by
  # 1.9e-15, and the standard errors by at most 1.1e-11. So a failure here at
  # 1e-6 on the direct solve points at the overlap weights.
  #
  # A dose in millionths is checked under "robust" only. On the stacked
  # solves the bread's finite differences give the dose model's equations no
  # finite derivative at that scale, for the continuous ate fit as well, so
  # neither fit returns estimates there.
  fit_at <- function(data, scale, path) {
    data$a <- data$a * scale
    fits <- tilt_fits(data)
    switch(
      path,
      balanced = jk_capture(tilt_ipw(fits)),
      direct = jk_capture(tilt_ipw_direct(fits)),
      robust = list(result = tilt_ipw(fits, se_method = "robust"))
    )
  }
  tolerances <- c(balanced = 5e-4, direct = 1e-6, robust = 1e-6)

  for (scenario in c("good", "moderate")) {
    data <- tilt_stack_data(1, scenario)
    for (path in names(tolerances)) {
      base <- fit_at(data, 1, path)
      scales <- if (identical(path, "robust")) c(1e3, 1e-6) else 1e3
      for (scale in scales) {
        label <- paste(scenario, path, scale)
        scaled <- fit_at(data, scale, path)

        expect_equal(
          scaled$result$estimates$estimate * scale,
          base$result$estimates$estimate,
          tolerance = 1e-9,
          label = label
        )
        expect_equal(
          scaled$result$estimates$std.err * scale,
          base$result$estimates$std.err,
          tolerance = tolerances[[path]],
          label = label
        )
        if (!identical(path, "robust")) {
          accepted <- function(captured) {
            captured$values[[length(captured$values)]]
          }
          expect_identical(
            accepted(scaled)$flagged,
            accepted(base)$flagged,
            label = label
          )
          # The clusters the rule singles out, and the positions of the
          # parameters it flags in each.
          expect_identical(
            accepted(scaled)$singular,
            accepted(base)$singular,
            label = label
          )
        }
      }
    }
  }
})

# ---- smoothness -----------------------------------------------------------------

test_that("the standard errors agree between the accepted step and the one before", {
  skip_on_cran()
  # Measured on the hand-built stack at steps of 1e-9 and 1e-8: 0.9e-7 to
  # 1.9e-7 over 12 samples, which is rounding in the differences and not
  # curvature, far inside the ladder's own 5e-3.
  for (scenario in c("good", "moderate")) {
    captured <- jk_capture(tilt_ipw(tilt_fits(tilt_stack_data(1, scenario))))
    steps <- length(captured$values)
    expect_gte(steps, 2L)

    se_at <- function(i) sqrt(diag(captured$values[[i]]$variance))
    longer <- se_at(steps)
    shorter <- se_at(steps - 1L)
    finite <- is.finite(longer) & longer > 0
    expect_lte(
      max(abs(longer[finite] - shorter[finite]) / longer[finite]),
      1e-5,
      label = scenario
    )
  }
})

test_that("at seed 2, an in-range set that follows the limits leaves the ladder no agreeing pair", {
  skip_on_cran()
  # The negative control for the test above. At n = 1001 a dose equals each
  # limit, and a set that moved with the limits changed the standard errors
  # by a factor of 10 between every pair of steps in three of three samples,
  # where the set held fixed changed them by 0.9e-7 to 1.0e-7. In seeds 1, 3,
  # and 5 the moving set still found a pair that agreed at the top of the
  # ladder. At seed 1 the slope's standard errors at the last two steps were
  # 1688 and 1683, against 0.039 with the set held fixed, more than 4e4 times
  # as large. The ladder does not reject every such jump, so the control uses
  # seed 2, where no pair agrees.
  fits <- tilt_fits(tilt_stack_data(2, "good", G = 1001, m = 1))
  captured <- jk_capture(
    with_mocked_bindings(
      tilt_ipw(fits, clustered = FALSE),
      ipw_tilt_set_follows_limits = function() TRUE
    ),
    catch = "propensity_ipw_precision_error"
  )

  expect_s3_class(captured$result, "propensity_ipw_precision_error")
  expect_gte(length(captured$values), 2L)
  first <- sqrt(diag(captured$values[[1]]$variance))
  second <- sqrt(diag(captured$values[[2]]$variance))
  finite <- is.finite(first) & is.finite(second) & second > 0
  expect_gt(max(abs(first[finite] - second[finite]) / second[finite]), 1e-5)

  # The same fit with the set held fixed is precise.
  expect_no_error(tilt_ipw(fits, clustered = FALSE))
})

# ---- what is reported ------------------------------------------------------------

test_that("an overlap fit is reported as a continuous ate fit is", {
  skip_on_cran()
  fits <- tilt_fits(tilt_stack_data(1, "good"))
  result <- tilt_ipw(fits)

  expect_identical(result$estimand, "ato")
  expect_identical(result$estimates$effect, "slope")
  expect_identical(result$readings, c("marginal", "conditional"))
  expect_equal(
    result$estimates$estimate,
    unname(stats::coef(fits$om)[["a"]]),
    tolerance = 1e-8
  )
  expect_identical(result$cluster_correction, "CR3")
})

test_that("an overlap fit records the dose range and the effective sample size", {
  skip_on_cran()
  fits <- tilt_fits(tilt_stack_data(1, "good"))
  result <- tilt_ipw(fits)
  meta <- density_meta(fits$w)
  w <- as.double(fits$w)
  inside <- w > 0

  expect_s3_class(result, "ipw_overlap")
  expect_identical(result$overlap$alpha, 0.01)
  expect_identical(result$overlap$dose_range, meta$dose_range)
  expect_identical(result$overlap$n_outside, sum(!inside))
  expect_identical(result$overlap$n_inside, sum(inside))
  expect_equal(
    result$overlap$ess,
    sum(w[inside])^2 / sum(w[inside]^2),
    tolerance = 1e-12
  )

  glanced <- glance(result)
  expect_named(
    glanced,
    c(
      "estimand",
      "nobs",
      "df.residual",
      "n_clusters",
      "alpha",
      "dose_lower",
      "dose_upper",
      "ess"
    )
  )
  expect_identical(glanced$alpha, 0.01)
  expect_identical(glanced$dose_lower, meta$dose_range[1])
  expect_identical(glanced$dose_upper, meta$dose_range[2])
  expect_identical(glanced$ess, result$overlap$ess)
})

test_that("print() shows the dose range under the estimand", {
  skip_on_cran()
  fits <- tilt_fits(tilt_stack_data(1, "good"))
  result <- tilt_ipw(fits)
  printed <- utils::capture.output(print(result))

  range <- signif(density_meta(fits$w)$dose_range, 3)
  line <- paste0(
    "Overlap population, doses from ",
    range[1],
    " to ",
    range[2],
    " (alpha = 0.01); effective sample size ",
    round(result$overlap$ess),
    " of ",
    result$overlap$n_inside,
    " units in the range"
  )
  at <- match(line, printed)
  expect_false(is.na(at))
  expect_match(printed[at - 1L], "^Estimand: ATO")

  # The rest of what an ipw result prints is still there, the clustered
  # standard errors included.
  expect_true(any(grepl("^Clustered standard errors", printed)))

  untrimmed <- tilt_ipw(tilt_fits(tilt_stack_data(1, "good"), alpha = 0))
  expect_true(any(grepl(
    "^Overlap population, every dose \\(alpha = 0\\); effective sample size",
    utils::capture.output(print(untrimmed))
  )))
})

test_that("an ate fit prints and glances as it did", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good")
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  data$w <- wt_ate(dm, stabilize = TRUE)
  om <- stats::lm(y ~ a, data = data, weights = w)
  result <- ipw(dm, om)

  expect_false(inherits(result, "ipw_overlap"))
  expect_null(result$overlap)
  expect_named(glance(result), c("estimand", "nobs", "df.residual"))
  expect_false(any(grepl(
    "Overlap population",
    utils::capture.output(print(result))
  )))
})

# ---- se_method = "robust" ----------------------------------------------------

test_that("robust standard errors are available for overlap weights", {
  skip_on_cran()
  fits <- tilt_fits(tilt_stack_data(1, "good"))
  robust <- tilt_ipw(fits, se_method = "robust")
  mest <- tilt_ipw(fits)

  expect_identical(robust$effects, "marginal")
  expect_s3_class(robust, "ipw_overlap")
  expect_s3_class(robust, "ipw_diagnostic_se")
  printed <- utils::capture.output(print(robust))
  expect_true(any(grepl("^Overlap population, doses from", printed)))
  expect_true(any(grepl("^Standard errors: robust", printed)))

  # The weights are read as known, which in this scenario costs a few percent.
  # Measured on the hand-built stack: 1.10 at this seed, 0.999 to 1.132 over
  # seeds 1 to 12.
  ratio <- slope_se(robust) / slope_se(mest)
  expect_gte(ratio, 1.05)
  expect_lte(ratio, 1.15)
})

test_that("robust standard errors are refused for overlap weights and a dose basis", {
  skip_on_cran()
  fits <- tilt_fits(
    tilt_stack_data(1, "good"),
    formula = y ~ splines::ns(a, df = 3)
  )
  expect_error(
    tilt_ipw(fits, se_method = "robust"),
    class = "propensity_method_error"
  )
  expect_propensity_error(tilt_ipw(fits, se_method = "robust"))
})

# ---- refusals ----------------------------------------------------------------

test_that("ipw() names the estimands a continuous exposure supports", {
  fits <- tilt_fits(tilt_stack_data(1, "good"))
  expect_error(
    ipw(fits$dm, fits$om, estimand = "atm"),
    class = "propensity_ipw_estimand_error"
  )
  expect_propensity_error(ipw(fits$dm, fits$om, estimand = "atm"))
})

test_that("overlap weights for a dose with no record of their range are refused", {
  data <- tilt_stack_data(1, "good")
  fits <- tilt_fits(data)

  data$hand <- psw(as.double(fits$w), "ato")
  hand <- stats::lm(y ~ a, data = data, weights = hand)
  expect_error(
    ipw(fits$dm, hand),
    class = "propensity_ipw_estimand_error"
  )
  expect_propensity_error(ipw(fits$dm, hand))

  data$plain <- as.double(fits$w)
  plain <- stats::lm(y ~ a, data = data, weights = plain)
  expect_error(
    ipw(fits$dm, plain, estimand = "ato"),
    class = "propensity_ipw_estimand_error"
  )
  expect_propensity_error(ipw(fits$dm, plain, estimand = "ato"))
})

test_that("overlap weights with a numerator other than the marginal or integrated one are refused", {
  data <- tilt_stack_data(1, "good")
  fits <- tilt_fits(data)
  w <- fits$w
  meta <- density_meta(w)
  meta$numerator <- "none"
  attr(w, "density_meta") <- meta
  data$w <- w
  om <- stats::lm(y ~ a, data = data, weights = w)

  expect_error(ipw(fits$dm, om), class = "propensity_ipw_estimand_error")
  expect_propensity_error(ipw(fits$dm, om))
})

test_that("overlap weights ipw() cannot rebuild are refused as other weights are", {
  data <- tilt_stack_data(1, "good")
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  quietly <- function(code) {
    withr::with_options(list(propensity.quiet = TRUE), code)
  }

  # A spread for each unit.
  data$w1 <- quietly(wt_ato(dm, .sigma = rep(1.4, nrow(data))))
  om1 <- stats::lm(y ~ a, data = data, weights = w1)
  expect_error(ipw(dm, om1), class = "propensity_ipw_sigma_error")
  expect_propensity_error(ipw(dm, om1))

  # Weights bounded with wt_trunc().
  data$w2 <- wt_trunc(quietly(wt_ato(dm)), method = "wt", upper = 0.5)
  om2 <- stats::lm(y ~ a, data = data, weights = w2)
  expect_error(ipw(dm, om2), class = "propensity_ipw_wt_truncated_error")
  expect_propensity_error(ipw(dm, om2))

  # A product with censoring weights.
  uncensored <- withr::with_seed(2, stats::runif(nrow(data)) > 0.1)
  cens <- wt_cens(
    stats::glm(uncensored ~ x1, family = stats::binomial(), data = data)
  )
  data$w3 <- suppressWarnings(quietly(wt_ato(dm)) * cens)
  om3 <- stats::lm(y ~ a, data = data, weights = w3)
  expect_error(ipw(dm, om3), class = "propensity_ipw_estimand_error")
  expect_propensity_error(ipw(dm, om3))
})

# ---- dose-overlap weights ------------------------------------------------------
#
# The weights are `w_i = f(A_i) / (f(A_i | x_i) + f(A_i))`, with no integral,
# no dose range, and no parameter of their own, so the stacked system is the
# one a continuous `"ate"` fit builds with the weights rebuilt by `plogis()`.
# The population they weight to changes with the dose, so the fit has the
# conditional reading alone and no coefficient is reported as an effect.

# The dose model of the hand-built stack, dose-overlap weights built from it,
# and a marginal structural model of the outcome on the dose.
dose_overlap_fits <- function(
  data,
  .density = "normal",
  formula = y ~ a,
  numerator = "marginal",
  family = NULL
) {
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  data$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_dose_overlap(dm, .density = .density, numerator = numerator)
  )
  om <- if (is.null(family)) {
    stats::lm(formula, data = data, weights = w)
  } else {
    stats::glm(
      formula,
      data = data,
      weights = w,
      family = family,
      control = stats::glm.control(epsilon = 1e-14, maxit = 200)
    )
  }

  list(dm = dm, om = om, data = data, w = data$w)
}

# A refusal of the marginal reading by the result class, asserted by its
# classes, since the words are causalgenerics'.
expect_marginal_refused <- function(expr) {
  err <- expect_error(
    expr,
    class = "causalgenerics_unsupported_reading_marginal"
  )
  expect_s3_class(err, "causalgenerics_unsupported_reading")
  invisible(err)
}

test_that("the weights ipw() rebuilds at the seed are the weights wt_dose_overlap() gave", {
  # Both sides are one computation on the log scale, so what is left is
  # rounding in the exposure the dose model's fit carries.
  cases <- list(
    list(scenario = "good", density = "normal"),
    list(scenario = "moderate", density = "normal"),
    list(scenario = "moderate", density = dens_t(5)),
    list(scenario = "moderate", density = "laplace")
  )

  for (case in cases) {
    fits <- dose_overlap_fits(
      tilt_stack_data(1, case$scenario),
      .density = case$density
    )
    seed <- tilt_seed(fits)

    expect_same_weights(seed$weights, as.double(fits$w), 1e-10)
    expect_false(anyNA(seed$psi))
    expect_lt(max(abs(rowSums(seed$psi))) / ncol(seed$psi), 1e-10)
  }
})

test_that("a dose-overlap fit has the layout of an ate fit", {
  fits <- dose_overlap_fits(tilt_stack_data(1, "good"))
  seed <- tilt_seed(fits)

  expect_named(
    seed$layout$idx,
    c("ps", "stab", "out", "mu", "contrast", "by_mu", "by_contrast")
  )
  expect_false(any(c("q_lo", "q_hi") %in% names(seed$layout$init)))
  expect_null(seed$spec$tilt)
})

test_that("the registry rebuilds dose-overlap weights with plogis()", {
  data <- tilt_stack_data(1, "moderate")
  mu <- data$x1 + data$x2
  extras <- list(
    sigma2_d = 1.3,
    mu_a = 0.2,
    sigma2_a = 4,
    density = dens_normal(),
    numerator = "marginal"
  )
  got <- ipw_weight_fn("continuous", "dose_overlap")(mu, data$a, extras)
  expected <- 1 /
    (1 +
      stats::dnorm(data$a, mu, sqrt(1.3)) / stats::dnorm(data$a, 0.2, 2))
  expect_equal(got, expected, tolerance = 1e-12)

  expect_error(
    ipw_weight_fn("binary", "dose_overlap"),
    class = "propensity_ipw_estimand_error"
  )
  expect_error(
    ipw_weight_fn("categorical", "dose_overlap"),
    class = "propensity_ipw_estimand_error"
  )
})

test_that("a dose-overlap fit reports every exposure coefficient as coef", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good")

  # One dose coefficient at the identity link.
  fits <- dose_overlap_fits(data)
  result <- tilt_ipw(fits)
  expect_identical(result$estimand, "dose_overlap")
  expect_identical(result$estimates$effect, "coef")
  expect_identical(result$estimates$contrast, "a")
  expect_identical(result$effects, "conditional")
  expect_identical(result$readings, "conditional")
  expect_equal(
    result$estimates$estimate,
    unname(stats::coef(fits$om)[["a"]]),
    tolerance = 1e-8
  )
  expect_true(all(is.finite(result$estimates$std.err)))

  # The estimand named in the call is the one the weights record.
  named <- tilt_ipw(fits, estimand = "dose_overlap")
  expect_identical(named$estimates$std.err, result$estimates$std.err)

  # A curve.
  spline <- tilt_ipw(
    dose_overlap_fits(data, formula = y ~ splines::ns(a, df = 3))
  )
  expect_identical(spline$estimates$effect, rep("coef", 3))
  expect_identical(
    spline$estimates$contrast,
    paste0("splines::ns(a, df = 3)", 1:3)
  )

  # The logit link, where an ate fit reports log(or).
  data$yb <- withr::with_seed(
    4,
    stats::rbinom(nrow(data), 1, stats::plogis(0.3 * data$a + 0.5 * data$x2))
  )
  logit <- tilt_ipw(
    dose_overlap_fits(data, formula = yb ~ a, family = stats::quasibinomial())
  )
  expect_identical(logit$estimates$effect, "coef")
  expect_identical(logit$estimates$contrast, "a")

  # The log link, where an ate fit reports log(rr).
  data$yc <- withr::with_seed(8, stats::rbinom(nrow(data), 1, 0.3))
  log_link <- tilt_ipw(
    dose_overlap_fits(
      data,
      formula = yc ~ a,
      family = stats::quasibinomial(link = "log")
    )
  )
  expect_identical(log_link$estimates$effect, "coef")
  expect_identical(log_link$estimates$contrast, "a")
})

test_that("a dose-overlap fit announces the reading it reports", {
  skip_on_cran()
  fits <- dose_overlap_fits(tilt_stack_data(1, "good"))

  withr::with_options(
    list(propensity.quiet = FALSE),
    expect_snapshot(result <- tilt_ipw(fits))
  )

  # Naming the reading silences it.
  withr::with_options(
    list(propensity.quiet = FALSE),
    expect_no_message(tilt_ipw(fits, effects = "conditional"))
  )
})

test_that("a dose-overlap fit refuses the marginal reading", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good")

  # The estimand's own text, whether the dose enters through one term or
  # several: for `y ~ a` the dose basis's text would be false.
  linear <- dose_overlap_fits(data)
  expect_error(
    tilt_ipw(linear, effects = "marginal"),
    class = "propensity_ipw_effects_error"
  )
  expect_propensity_error(tilt_ipw(linear, effects = "marginal"))

  spline <- dose_overlap_fits(data, formula = y ~ splines::ns(a, df = 3))
  expect_error(
    tilt_ipw(spline, effects = "marginal"),
    class = "propensity_ipw_effects_error"
  )
  expect_propensity_error(tilt_ipw(spline, effects = "marginal"))

  # Every other door into the marginal reading is refused by the result.
  result <- tilt_ipw(linear)
  expect_marginal_refused(causalgenerics::as_marginal(result))
  expect_marginal_refused(coef(result, effects = "marginal"))
  expect_marginal_refused(vcov(result, effects = "marginal"))
  expect_marginal_refused(confint(result, effects = "marginal"))
  expect_marginal_refused(tidy(result, effects = "marginal"))
})

test_that("print() says the target population changes with the dose", {
  skip_on_cran()
  fits <- dose_overlap_fits(tilt_stack_data(1, "good"))
  result <- tilt_ipw(fits)
  printed <- utils::capture.output(print(result))
  w <- as.double(fits$w)
  ess <- sum(w)^2 / sum(w^2)

  curve <- paste(
    "Dose-overlap curve: the target population changes with the dose, so",
    "differences between doses are not effects of the dose alone."
  )
  at <- match(curve, printed)
  expect_false(is.na(at))
  expect_match(printed[at - 1L], "^Estimand:")
  expect_identical(
    printed[at + 1L],
    paste0(
      "Effective sample size ",
      format(round(ess), big.mark = ","),
      " of ",
      format(length(w), big.mark = ","),
      " units"
    )
  )
  expect_false(any(grepl("Overlap population", printed)))
  expect_true(any(grepl("^Clustered standard errors", printed)))

  expect_s3_class(result, "ipw_overlap")
  expect_identical(result$overlap$n, length(w))
  expect_equal(result$overlap$ess, ess, tolerance = 1e-12)
  expect_null(result$overlap$alpha)

  glanced <- glance(result)
  expect_named(
    glanced,
    c("estimand", "nobs", "df.residual", "n_clusters", "ess")
  )
  expect_identical(glanced$ess, result$overlap$ess)
})

test_that("robust standard errors are refused for dose-overlap weights", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good")

  # The estimand is checked first, so a curve gets this text and not the
  # dose basis's.
  for (formula in list(y ~ a, y ~ splines::ns(a, df = 3))) {
    fits <- dose_overlap_fits(data, formula = formula)
    err <- expect_error(
      tilt_ipw(fits, se_method = "robust"),
      class = "propensity_ipw_se_method_unavailable_error"
    )
    expect_s3_class(err, "propensity_method_error")
    expect_propensity_error(tilt_ipw(fits, se_method = "robust"))
  }
})

test_that("dose-overlap weights ipw() cannot rebuild are refused", {
  data <- tilt_stack_data(1, "good")
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  quietly <- function(code) {
    withr::with_options(list(propensity.quiet = TRUE), code)
  }
  w <- quietly(wt_dose_overlap(dm))

  # No record of how they were built.
  data$hand <- psw(as.double(w), "dose_overlap")
  hand <- stats::lm(y ~ a, data = data, weights = hand)
  expect_error(ipw(dm, hand), class = "propensity_ipw_estimand_error")
  expect_propensity_error(ipw(dm, hand))

  data$plain <- as.double(w)
  plain <- stats::lm(y ~ a, data = data, weights = plain)
  expect_error(
    ipw(dm, plain, estimand = "dose_overlap"),
    class = "propensity_ipw_estimand_error"
  )

  # A spread for each unit.
  data$w1 <- quietly(wt_dose_overlap(dm, .sigma = rep(1.4, nrow(data))))
  om1 <- stats::lm(y ~ a, data = data, weights = w1)
  expect_error(ipw(dm, om1), class = "propensity_ipw_sigma_error")

  # Weights bounded with wt_trunc().
  data$w2 <- wt_trunc(w, method = "wt", upper = 0.5)
  om2 <- stats::lm(y ~ a, data = data, weights = w2)
  expect_error(ipw(dm, om2), class = "propensity_ipw_wt_truncated_error")

  # A product with censoring weights.
  uncensored <- withr::with_seed(2, stats::runif(nrow(data)) > 0.1)
  cens <- wt_cens(
    stats::glm(uncensored ~ x1, family = stats::binomial(), data = data)
  )
  data$w3 <- suppressWarnings(w * cens)
  om3 <- stats::lm(y ~ a, data = data, weights = w3)
  expect_error(ipw(dm, om3), class = "propensity_ipw_estimand_error")

  # A kernel density.
  data$w4 <- quietly(wt_dose_overlap(dm, .density = "kernel"))
  om4 <- stats::lm(y ~ a, data = data, weights = w4)
  err <- expect_error(
    ipw(dm, om4),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_s3_class(err, "propensity_method_error")
})

test_that("a binary exposure does not take the dose_overlap estimand", {
  data <- tilt_stack_data(1, "good")
  data$z <- as.integer(data$a > 0)
  pm <- stats::glm(z ~ x1 + x2, data = data, family = stats::binomial())
  data$w <- as.double(wt_ate(pm))
  om <- stats::lm(y ~ z, data = data, weights = w)

  expect_error(
    ipw(pm, om, estimand = "dose_overlap"),
    class = "propensity_ipw_estimand_error"
  )
  expect_propensity_error(ipw(pm, om, estimand = "dose_overlap"))
})

test_that("a binary exposure refuses dose_overlap for every standard error method", {
  # No method takes the estimand for this exposure, so the refusal names the
  # estimand rather than sending the caller to another method.
  data <- tilt_stack_data(1, "good")
  data$z <- as.integer(data$a > 0)
  pm <- stats::glm(z ~ x1 + x2, data = data, family = stats::binomial())
  data$w <- as.double(wt_ate(pm))
  om <- stats::lm(y ~ z, data = data, weights = w)

  for (se_method in c("robust", "linearization")) {
    err <- expect_error(
      ipw(pm, om, estimand = "dose_overlap", se_method = se_method),
      class = "propensity_ipw_estimand_error"
    )
    expect_no_match(conditionMessage(err), "mestimation", fixed = TRUE)
  }
  expect_propensity_error(
    ipw(pm, om, estimand = "dose_overlap", se_method = "robust")
  )
  expect_propensity_error(
    ipw(pm, om, estimand = "dose_overlap", se_method = "linearization")
  )
})

test_that("a named estimand is read as the string it holds", {
  skip_on_cran()
  quietly <- function(code) {
    withr::with_options(list(propensity.quiet = TRUE), code)
  }
  data <- tilt_stack_data(1, "good")
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)

  # Numeric ate weights pass the rebuild an ate fit makes, so a name that hid
  # the estimand from the dispatch would report an ate slope under the
  # dose-overlap label. Read as "dose_overlap", they have no density record.
  data$ate <- as.double(quietly(wt_ate(dm, stabilize = FALSE)))
  om <- stats::lm(y ~ a, data = data, weights = ate)
  expect_error(
    ipw(dm, om, estimand = c(target = "dose_overlap")),
    class = "propensity_ipw_estimand_error"
  )

  # Alongside weights that record the estimand, a named value fits as the
  # bare one does.
  fits <- dose_overlap_fits(data)
  bare <- tilt_ipw(fits, clustered = FALSE, estimand = "dose_overlap")
  named <- tilt_ipw(
    fits,
    clustered = FALSE,
    estimand = c(target = "dose_overlap")
  )
  expect_identical(named$estimand, "dose_overlap")
  expect_identical(named$estimates, bare$estimates)

  # So does a name on the estimand the weights record.
  recorded <- fits
  attr(recorded$data$w, "estimand") <- c(target = "dose_overlap")
  recorded$om <- stats::lm(y ~ a, data = recorded$data, weights = w)
  from_weights <- tilt_ipw(recorded, clustered = FALSE)
  expect_identical(from_weights$estimand, "dose_overlap")
  expect_identical(from_weights$estimates, bare$estimates)

  # The other estimands of a continuous exposure and of a binary one.
  ato <- tilt_fits(data)
  expect_identical(
    tilt_ipw(ato, clustered = FALSE, estimand = c(target = "ato"))$estimates,
    tilt_ipw(ato, clustered = FALSE, estimand = "ato")$estimates
  )

  data$z <- as.integer(data$a > 0)
  pm <- stats::glm(z ~ x1 + x2, data = data, family = stats::binomial())
  data$wz <- wt_ate(pm)
  omz <- stats::lm(y ~ z, data = data, weights = wz)
  for (se_method in c("mestimation", "linearization", "robust")) {
    binary <- ipw(
      pm,
      omz,
      estimand = c(target = "ate"),
      se_method = se_method
    )
    expect_identical(binary$estimand, "ate")
    expect_identical(
      binary$estimates,
      ipw(pm, omz, estimand = "ate", se_method = se_method)$estimates
    )
  }
})

test_that("the standard error of a dose-overlap slope agrees with a delete-one-cluster refit", {
  skip_on_cran()
  # The weights are bounded and smooth in every parameter, so the one-step
  # delete-one-cluster variance is close to a refit of everything without
  # each cluster. Measured over seeds 1 to 3: 1.0001 to 1.0004 in good overlap
  # and 1.0003 to 1.0008 in moderate overlap.
  bounds <- list(good = 0.01, moderate = 0.01)
  for (scenario in names(bounds)) {
    for (seed in 1:2) {
      data <- tilt_stack_data(seed, scenario)
      result <- tilt_ipw(dose_overlap_fits(data))
      ratio <- slope_se(result) / dose_overlap_refit_jackknife(data)
      expect_lte(
        abs(ratio - 1),
        bounds[[scenario]],
        label = paste(scenario, "seed", seed)
      )
    }
  }
})

test_that("a dose-overlap fit does not depend on the units of the dose", {
  skip_on_cran()
  # The tolerances of the continuous ate fit's test of units, whose measured
  # changes were 5.5e-8 on the direct solve and 4.3e-5 on the balanced one.
  # A dose in millionths is not fit on the stacked solves for an ate fit
  # either, and "robust" is refused for these weights, so only a dose in
  # thousands is checked.
  fit_at <- function(data, scale, path) {
    data$a <- data$a * scale
    fits <- dose_overlap_fits(data)
    switch(
      path,
      balanced = jk_capture(tilt_ipw(fits)),
      direct = jk_capture(tilt_ipw_direct(fits))
    )
  }
  tolerances <- c(balanced = 5e-4, direct = 1e-6)
  accepted <- function(captured) {
    captured$values[[length(captured$values)]]
  }

  for (scenario in c("good", "moderate")) {
    data <- tilt_stack_data(1, scenario)
    for (path in names(tolerances)) {
      label <- paste(scenario, path)
      base <- fit_at(data, 1, path)
      scaled <- fit_at(data, 1e3, path)

      expect_equal(
        scaled$result$estimates$estimate * 1e3,
        base$result$estimates$estimate,
        tolerance = 1e-9,
        label = label
      )
      expect_equal(
        scaled$result$estimates$std.err * 1e3,
        base$result$estimates$std.err,
        tolerance = tolerances[[path]],
        label = label
      )
      expect_identical(
        accepted(scaled)$flagged,
        accepted(base)$flagged,
        label = label
      )
      expect_identical(
        accepted(scaled)$singular,
        accepted(base)$singular,
        label = label
      )
    }
  }
})

# ---- the integrated numerator ----------------------------------------------------
#
# Under `numerator = "integrated"` the marginal density is the average of the
# conditional densities over the dose model's rows, a function of the dose
# block and the data. The stacked system has no block for the marginal
# density: the average is rebuilt at every evaluation, exactly at the nodes of
# the tilt integral and from the 50-point grid and spline at each unit's own
# dose, as the weight functions read it.

test_that("the weights ipw() rebuilds at the seed are the integrated weights the functions gave", {
  # As for the marginal numerator, what is left is rounding in the exposure the
  # dose model's fit carries. Supplying `.data` rebuilds the average over the
  # dose model's own design, read from the frame.
  cases <- list(
    list(estimand = "ato", scenario = "good", density = "normal"),
    list(estimand = "ato", scenario = "moderate", density = "normal"),
    list(estimand = "ato", scenario = "moderate", density = dens_t(5)),
    list(estimand = "ato", scenario = "moderate", density = "laplace"),
    list(estimand = "dose_overlap", scenario = "good", density = "normal"),
    list(estimand = "dose_overlap", scenario = "moderate", density = "laplace")
  )

  for (case in cases) {
    label <- paste(case$estimand, case$scenario, format(case$density))
    data <- tilt_stack_data(1, case$scenario)
    fits <- if (identical(case$estimand, "ato")) {
      tilt_fits(data, .density = case$density, numerator = "integrated")
    } else {
      dose_overlap_fits(data, .density = case$density, numerator = "integrated")
    }

    for (frame in list(NULL, fits$data)) {
      seed <- tilt_seed(fits, .data = frame)

      expect_identical(seed$spec$numerator, "integrated", label = label)
      expect_length(seed$layout$idx$stab, 0L)
      expect_same_weights(seed$weights, as.double(fits$w), 1e-10)
      expect_false(anyNA(seed$psi), label = label)
      expect_lt(
        max(abs(rowSums(seed$psi))) / ncol(seed$psi),
        1e-10,
        label = label
      )
    }
  }
})

test_that("ipw() rebuilds the integrated weights of an intercept-only dose model far from zero", {
  # The stacked system reads the dose model's mean from its design, which is
  # one number for every unit of an intercept-only fit, and the weight
  # functions read it the same way. Measured before they did, one weight
  # differed between the two by 3.4 percent.
  for (case in offset_intercept_cases) {
    dat <- offset_intercept_data(case$offset, case$spread)
    data <- dat$data
    for (estimand in c("ato", "dose_overlap")) {
      label <- paste(estimand, "at offset", case$offset)
      data$w <- withr::with_options(
        list(propensity.quiet = TRUE),
        if (identical(estimand, "ato")) {
          wt_ato(
            dat$fit,
            numerator = "integrated",
            alpha = 0.1,
            .density = "laplace"
          )
        } else {
          wt_dose_overlap(
            dat$fit,
            numerator = "integrated",
            .density = "laplace"
          )
        }
      )
      om <- stats::lm(y ~ a, data = data, weights = w)
      seed <- tilt_seed(list(dm = dat$fit, om = om))

      # What is left is rounding in the doses, whose spacing at these offsets
      # is about 2e-9 of the residual scale. The tilt integral reads it, and
      # the largest relative difference measured was 5e-10.
      expect_identical(seed$spec$numerator, "integrated", label = label)
      expect_same_weights(seed$weights, as.double(data$w), 1e-8)
    }
  }
})

test_that("an integrated overlap fit keeps the tilt block", {
  fits <- tilt_fits(tilt_stack_data(1, "good"), numerator = "integrated")
  seed <- tilt_seed(fits)

  expect_named(
    seed$layout$idx,
    c("ps", "stab", "tilt", "out", "mu", "contrast", "by_mu", "by_contrast")
  )
  expect_identical(
    unname(seed$layout$init[seed$layout$idx$tilt]),
    density_meta(fits$w)$dose_range
  )
})

test_that("the integrated standard error of the slope agrees with a delete-one-cluster refit", {
  skip_on_cran()

  # Good overlap: measured 0.982 to 1.001 on the hand-built stack over seeds 1
  # to 6. Moderate overlap: measured 0.898 to 1.032. The refit removes each
  # deleted cluster from the average the marginal density is, which the
  # one-step variance does not; the measured ratios include that difference.
  bounds <- list(good = 0.05, moderate = 0.15)
  for (scenario in names(bounds)) {
    for (seed in 1:4) {
      data <- tilt_stack_data(seed, scenario)
      result <- tilt_ipw(tilt_fits(data, numerator = "integrated"))
      refit <- tilt_refit_jackknife(data, hold = "limits", integrated = TRUE)
      ratio <- slope_se(result) / refit
      expect_lte(
        abs(ratio - 1),
        bounds[[scenario]],
        label = paste(scenario, "seed", seed)
      )
    }
  }
})

test_that("an integrated dose-overlap fit runs and reports its conditional reading", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good")
  fits <- dose_overlap_fits(data, numerator = "integrated")
  result <- tilt_ipw(fits, effects = "conditional")

  expect_identical(result$estimand, "dose_overlap")
  expect_identical(result$estimates$effect, "coef")
  expect_true(is.finite(slope_se(result)))
  expect_gt(slope_se(result), 0)
})

test_that("robust standard errors are available for integrated overlap weights", {
  skip_on_cran()
  fits <- tilt_fits(tilt_stack_data(1, "good"), numerator = "integrated")
  robust <- tilt_ipw(fits, se_method = "robust")

  expect_true(is.finite(slope_se(robust)))
  expect_gt(slope_se(robust), 0)
  expect_equal(
    robust$estimates$estimate,
    tilt_ipw(fits)$estimates$estimate,
    tolerance = 1e-8
  )
})

# ---- clusters -------------------------------------------------------------------

# Overlap fits of a dose take the delete-one-cluster variance every continuous
# exposure does, so the tests here are about what the overlap weights add to
# it: units with weight 0 outside the dose range, whose clusters still count,
# and the two limits of the range, which the rule for a cluster that alone
# identifies a coefficient must not flag.

test_that("overlap fits use t(G - 1) with clusters and the standard normal without", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good")
  fit_sets <- list(
    ato = tilt_fits(data),
    dose_overlap = dose_overlap_fits(data)
  )

  for (estimand in names(fit_sets)) {
    fits <- fit_sets[[estimand]]
    clustered <- tilt_ipw(fits, effects = "conditional")
    unclustered <- tilt_ipw(fits, clustered = FALSE, effects = "conditional")
    expect_identical(clustered$estimand, estimand)
    expect_identical(df.residual(clustered), 99L, label = estimand)

    for (case in list(
      list(result = clustered, q = stats::qt(0.975, 99), p = function(z) {
        2 * stats::pt(-abs(z), 99)
      }),
      list(result = unclustered, q = stats::qnorm(0.975), p = function(z) {
        2 * stats::pnorm(-abs(z))
      })
    )) {
      est <- case$result$estimates
      expect_equal(
        est$ci.upper,
        est$estimate + case$q * est$std.err,
        tolerance = 1e-12,
        label = estimand
      )
      expect_equal(
        est$ci.lower,
        est$estimate - case$q * est$std.err,
        tolerance = 1e-12,
        label = estimand
      )
      expect_equal(
        est$p.value,
        case$p(est$estimate / est$std.err),
        tolerance = 1e-10,
        label = estimand
      )
    }
  }
})

test_that("a cluster of units outside the dose range keeps its dose model and quantile rows", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good")
  fits <- tilt_fits(data)
  w <- as.double(fits$w)
  outside <- w == 0
  expect_identical(sum(outside), 20L)

  # Every unit outside the range, below it or above it, is moved into a
  # cluster of its own, and no other cluster is emptied by that.
  fits$data$g <- ifelse(outside, 0L, fits$data$g)
  expect_identical(length(unique(fits$data$g)), 101L)
  result <- tilt_ipw(fits)
  expect_identical(df.residual(result), 100L)

  # At the estimate, the units of that cluster have outcome rows of exactly
  # zero, since their weight is 0, and rows of the dose model and of both
  # limits that are not.
  spec <- ipw_spec_continuous(fits$dm, fits$om, .data = fits$data)
  layout <- ipw_theta_layout(spec)
  psi <- build_ipw_psi(spec, layout)(unname(result$fit@theta))
  sums <- rowSums(psi[, outside, drop = FALSE])
  expect_true(all(psi[layout$idx$out, outside] == 0))
  expect_true(all(abs(sums[layout$idx$ps]) > 0))
  expect_length(layout$idx$tilt, 2L)
  expect_true(all(abs(sums[layout$idx$tilt]) > 0))

  # The limits' standard errors are the ones their quantile rows imply over
  # the 101 clusters, the one outside the range included. That cluster holds
  # every unit below the lower limit and every unit above the upper one, so
  # its delete-one move of each limit is most of the variance: the same sum
  # over the other 100 clusters alone is less than half as large.
  range <- density_meta(fits$w)$dose_range
  f <- hand_quantile_density(data$a, 0.01)
  n <- length(data$a)
  n_j <- tapply(data$a, fits$data$g, length)
  for (k in 1:2) {
    label <- c("q_lo", "q_hi")[[k]]
    expected <- hand_quantile_se(data$a, fits$data$g, range[k], f[k])
    expect_equal(theta_se(result, label), expected, tolerance = 1e-6)

    p <- mean(data$a <= range[k])
    moved <- tapply(p - (data$a <= range[k]), fits$data$g, sum) /
      ((n - n_j) * f[k])
    others <- names(moved) != "0"
    without <- sqrt(100 / 101 * sum(moved[others]^2))
    expect_gt(theta_se(result, label), 2 * without)
  }
})

test_that("a level of the outcome model held by one cluster in the range has a missing standard error", {
  skip_on_cran()
  # As for a continuous ate fit, a coefficient that one cluster alone
  # identifies has no delete-one estimate. Here the level `lev` is held by
  # every in-range unit of cluster 7 and by the units outside the range in
  # other clusters, whose weight is 0, so cluster 7 alone identifies it.
  data <- tilt_stack_data(1, "good")
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  data$w <- withr::with_options(list(propensity.quiet = TRUE), wt_ato(dm))
  outside <- as.double(data$w) == 0
  expect_false(all(outside[data$g == 7]))
  expect_true(any(outside[data$g != 7]))
  data$lev <- as.numeric(data$g == 7 | outside)
  data$y <- data$y + data$lev
  om <- stats::lm(y ~ a + x1 + lev, data = data, weights = w)
  fit <- function(...) ipw(dm, om, .data = data, .cluster = g, ...)

  marginal <- jk_conditions(fit())
  expect_identical(
    marginal$classes,
    "propensity_ipw_jackknife_singular_message"
  )
  expect_true(all(is.finite(marginal$value$estimates$std.err)))

  conditional <- jk_conditions(fit(effects = "conditional"))
  expect_identical(
    conditional$classes,
    "propensity_ipw_jackknife_unidentified_warning"
  )
  table <- tidy(conditional$value, conf.int = TRUE)
  row <- table$term == "lev"
  expect_true(is.finite(table$estimate[row]))
  for (column in c(
    "std.error",
    "statistic",
    "p.value",
    "conf.low",
    "conf.high"
  )) {
    expect_true(is.na(table[[column]][row]), label = column)
    expect_true(all(is.finite(table[[column]][!row])), label = column)
  }
  expect_equal(
    table$std.error[table$term == "a"],
    marginal$value$estimates$std.err,
    tolerance = 1e-10
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(invisible(fit(effects = "conditional")))
})

test_that("a level held by one cluster in the range has a missing standard error with dose-overlap weights", {
  skip_on_cran()
  data <- tilt_stack_data(1, "good")
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
  data$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_dose_overlap(dm)
  )
  data$lev <- as.numeric(data$g == 7)
  data$y <- data$y + data$lev
  om <- stats::lm(y ~ a + x1 + lev, data = data, weights = w)

  seen <- jk_conditions(
    ipw(dm, om, .data = data, .cluster = g, effects = "conditional")
  )
  expect_identical(
    seen$classes,
    "propensity_ipw_jackknife_unidentified_warning"
  )
  table <- tidy(seen$value)
  expect_true(is.na(table$std.error[table$term == "lev"]))
  expect_true(all(is.finite(table$std.error[table$term != "lev"])))
})

test_that("a cluster that alone holds every unit below the dose range flags nothing", {
  skip_on_cran()
  # Deleting such a cluster moves the lower limit up by the first-order change
  # of the sample quantile, and the limit's row keeps a factor of
  # `1 - n_j / n` in that cluster's step, far from the rule's threshold.
  data <- tilt_stack_data(1, "good")
  fits <- tilt_fits(data)
  range <- density_meta(fits$w)$dose_range
  below <- data$a < range[1]
  expect_identical(sum(below), 10L)
  fits$data$g <- ifelse(below, 0L, fits$data$g)

  for (effects in c("marginal", "conditional")) {
    seen <- jk_conditions(tilt_ipw(fits, effects = effects))
    expect_identical(seen$classes, character(), label = effects)
    se <- sqrt(diag(seen$value$fit@variance))
    expect_true(all(is.finite(se) & se > 0), label = effects)
  }

  captured <- jk_capture(tilt_ipw(fits))
  accepted <- captured$values[[length(captured$values)]]
  expect_length(accepted$flagged, length(captured$result$fit@theta))
  expect_false(any(accepted$flagged))
  expect_length(accepted$singular, 0L)
})

# ---- a random-intercept dose model --------------------------------------------

# The weights of a random-intercept dose model are rebuilt through the same
# registry function as those of any other dose model, from the fitted means and
# the scale its stack carries.

test_that("a random-intercept dose model rebuilds and fits both overlap weights", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  dat <- sim_re_dose(11, n_clusters = 30, sizes = 10, tau = 0.5)
  fit <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  builders <- list(ato = wt_ato, dose_overlap = wt_dose_overlap)

  for (estimand in names(builders)) {
    dat$w <- withr::with_options(
      list(propensity.quiet = TRUE),
      builders[[estimand]](fit)
    )
    om <- stats::lm(y ~ dose, data = dat, weights = w)

    # Without `.cluster` the stack clusters on the groups, which it says
    # unless it is told to be quiet.
    seed <- withr::with_options(
      list(propensity.quiet = TRUE),
      tilt_seed(list(dm = fit, om = om), .data = dat)
    )
    expect_same_weights(seed$weights, as.double(dat$w), 1e-10)

    result <- re_ipw(
      fit,
      om,
      .data = dat,
      .cluster = g,
      effects = "conditional"
    )
    expect_identical(result$estimand, estimand)
    expect_identical(df.residual(result), 29L)
    expect_true(all(is.finite(result$estimates$std.err)))
    expect_true(all(result$estimates$std.err > 0))
    expect_true("re_var" %in% names(result$fit@theta))

    if (identical(estimand, "ato")) {
      # The limits are seeded at the recorded range, and their linear rows
      # leave them there up to rounding.
      range <- density_meta(dat$w)$dose_range
      expect_identical(unname(seed$layout$init[seed$layout$idx$tilt]), range)
      expect_equal(
        unname(result$fit@theta[c("q_lo", "q_hi")]),
        range,
        tolerance = 1e-12
      )
      # The range is read over every unit, all of which have a fitted mean:
      # 2 * ceiling(299 * 0.01) of the 300 are outside it.
      expect_identical(result$overlap$n_outside, 6L)
    }
  }
})

test_that("robust standard errors are refused for both overlap weights of a random-intercept dose model", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  dat <- sim_re_dose(11, n_clusters = 30, sizes = 10, tau = 0.5)
  fit <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  robust <- function() {
    om <- stats::lm(y ~ dose, data = dat, weights = w)
    re_ipw(fit, om, .data = dat, .cluster = g, se_method = "robust")
  }

  dat$w <- withr::with_options(list(propensity.quiet = TRUE), wt_ato(fit))
  expect_error(robust(), class = "propensity_method_error")
  expect_snapshot(robust(), error = TRUE, cnd_class = TRUE)

  dat$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_dose_overlap(fit)
  )
  err <- expect_error(
    robust(),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_s3_class(err, "propensity_method_error")
  expect_snapshot(robust(), error = TRUE, cnd_class = TRUE)
})

# ---- a within-cluster dose model ------------------------------------------------

# With a fixed effect per cluster in the dose model and `.cluster` holding
# those clusters, `ipw()` profiles the dummies out of the stack. A unit alone
# in its cluster is fit exactly, has no weight, and is left out.

# The dose model `a ~ x + factor(g)` of `dat`, the overlap weights `estimand`
# built from it, and the outcome model `y ~ a` weighted by them.
within_tilt_fits <- function(dat, estimand, numerator = "marginal") {
  builder <- list(ato = wt_ato, dose_overlap = wt_dose_overlap)[[estimand]]
  dm <- stats::lm(a ~ x + factor(g), data = dat)
  dat$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    builder(dm, numerator = numerator)
  )
  om <- stats::lm(y ~ a, data = dat, weights = w)
  list(dm = dm, om = om, data = dat, w = dat$w)
}

# `ipw()` on those fits, clustered on `g`.
within_tilt_ipw <- function(fits, ...) {
  ipw(
    fits$dm,
    fits$om,
    .data = fits$data,
    .cluster = g,
    effects = "conditional",
    ...
  )
}

test_that("a within-cluster dose model rebuilds and fits both overlap weights", {
  skip_on_cran()
  dat <- sim_within_dose_far()
  alone <- within_dose_alone(dat)
  used <- droplevels(dat[!alone, ])

  for (estimand in c("ato", "dose_overlap")) {
    for (numerator in c("marginal", "integrated")) {
      label <- paste(estimand, numerator)
      fits <- within_tilt_fits(dat, estimand, numerator)

      # The stack holds the 150 units with a score, and rebuilds the weight the
      # weight function gave each of them.
      left <- ipw_within_dose_units(fits$dm, fits$om, fits$data, rlang::quo(g))
      spec <- ipw_spec_continuous(
        left$fit,
        fits$om,
        .data = left$data,
        .cluster = left$cluster
      )
      layout <- ipw_theta_layout(spec)
      rebuilt <- as.double(ipw_weights_at_init(spec, layout))
      expect_length(rebuilt, 150L)
      expect_same_weights(rebuilt, as.double(fits$w)[!alone], 1e-10)

      result <- within_tilt_ipw(fits)
      expect_identical(result$estimand, estimand, label = label)
      expect_identical(df.residual(result), 29L, label = label)
      expect_identical(result$within_cluster$n_clusters, 33L, label = label)
      expect_identical(
        result$within_cluster$n_clusters_used,
        30L,
        label = label
      )
      expect_identical(
        result$within_cluster$n_units_dropped,
        3L,
        label = label
      )

      # The root and the delete-one-cluster standard errors are those of the
      # stack written out by hand over those units.
      hand <- within_dose_tilt_stack(
        used,
        estimand,
        integrated = identical(numerator, "integrated")
      )
      reference <- hand_jackknife(hand$contributions, hand$theta)
      expect_equal(
        unname(result$fit@theta),
        hand$theta,
        tolerance = 1e-8,
        label = label
      )
      expect_equal(
        unname(sqrt(diag(result$fit@variance))),
        reference$se,
        tolerance = 1e-6,
        label = label
      )

      # So are those of a fit to the data without the three units.
      without <- within_tilt_ipw(within_tilt_fits(used, estimand, numerator))
      expect_equal(
        result$estimates$estimate,
        without$estimates$estimate,
        tolerance = 1e-8,
        label = label
      )
      expect_equal(
        result$estimates$std.err,
        without$estimates$std.err,
        tolerance = 1e-6,
        label = label
      )
    }
  }
})

test_that("a unit alone in its cluster is in no part of the dose range ipw() reads", {
  skip_on_cran()
  dat <- sim_within_dose_far()
  alone <- within_dose_alone(dat)
  a <- dat$a[!alone]
  fits <- within_tilt_fits(dat, "ato")
  result <- within_tilt_ipw(fits)

  range <- stats::quantile(a, c(0.01, 0.99), type = 7, names = FALSE)
  limits <- unname(result$fit@theta[c("q_lo", "q_hi")])
  expect_equal(limits, range, tolerance = 1e-12)
  # 2 * ceiling(149 * 0.01) of the 150 units with a score are outside it. The
  # three without one, at doses of -20, 15, and 20, are not counted.
  expect_identical(result$overlap$n_outside, 4L)

  # The shares and the densities of the quantile rows are read over the same
  # units.
  f <- hand_quantile_density(a, 0.01)
  g <- droplevels(dat$g[!alone])
  for (k in 1:2) {
    expect_equal(
      theta_se(result, c("q_lo", "q_hi")[[k]]),
      hand_quantile_se(a, g, range[k], f[k]),
      tolerance = 1e-6
    )
  }
})

test_that("the within-cluster overlap slope agrees with a delete-one-cluster refit", {
  skip_on_cran()
  # For `"ato"` each refit holds the units in the range at the full sample's,
  # as the variance does, and moves everything else, the limits included.
  # Measured over seeds 5101 to 5108, the standard error is from -1.0% to 1.6%
  # of that refit's for `"ato"`, and 1.5% at this one.
  dat <- sim_within_dose()
  for (estimand in c("ato", "dose_overlap")) {
    result <- within_tilt_ipw(within_tilt_fits(dat, estimand))
    dat$inside <- within_dose_tilt_stack(dat, estimand)$inside
    refit <- brute_jackknife(dat, dat$g, function(d, j) {
      hand <- within_dose_tilt_stack(d, estimand, inside = d$inside)
      hand$theta[[match("a", hand$names)]]
    })
    expect_equal(
      result$estimates$std.err,
      refit$se,
      tolerance = 0.03,
      label = estimand
    )
  }
})

test_that("print() names the levels used and the dose range of a within-cluster overlap fit", {
  skip_on_cran()
  result <- within_tilt_ipw(within_tilt_fits(sim_within_dose_far(), "ato"))
  expect_snapshot(print(result))
})

test_that("robust standard errors of a within-cluster dose model run for ato and not for dose_overlap", {
  skip_on_cran()
  dat <- sim_within_dose_far()
  alone <- within_dose_alone(dat)

  # The weights are read as known, as for an `"ate"` fit of the same model.
  fits <- within_tilt_fits(dat, "ato")
  result <- within_tilt_ipw(fits, se_method = "robust")
  used <- fits$data[!alone, ]
  V <- hand_robust_jackknife(
    stats::lm(y ~ a, data = used, weights = w),
    droplevels(used$g)
  )
  expect_equal(
    result$estimates$std.err,
    sqrt(V[["a", "a"]]),
    tolerance = 1e-8
  )
  expect_identical(result$within_cluster$n_units_dropped, 3L)
  expect_identical(result$overlap$n_outside, 4L)

  err <- expect_error(
    within_tilt_ipw(
      within_tilt_fits(dat, "dose_overlap"),
      se_method = "robust"
    ),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_s3_class(err, "propensity_method_error")
})
