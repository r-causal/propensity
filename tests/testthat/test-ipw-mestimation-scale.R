skip_on_cran()

# Data far from the scale of its spread
#
# The stacked equations mix the propensity score model, the outcome model, and
# the effects, so an outcome measured in large units puts some parameters near
# 1e8 while others stay near 1, and a covariate far from zero puts its
# coefficient and the intercept beside it in near cancellation. These tests pin
# that M-estimation reports the same inference whatever units the outcome is
# measured in, and that where double precision cannot resolve the equations it
# says so rather than reporting standard errors wrong in their leading digits.

scale_data <- function(seed = 5) {
  withr::local_seed(seed)
  n <- 600
  d <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
  d$z <- rbinom(n, 1, plogis(0.4 * d$x - 0.5 * d$v))
  d$y <- rnorm(n, 0.8 * d$z + 0.6 * d$x + 0.4 * d$v)
  d$a <- 0.5 * d$x + rnorm(n)
  d$yc <- rnorm(n, 0.5 * d$a + d$x)
  d$g <- factor(sample(c("a", "b", "c"), n, TRUE))
  d$yg <- rnorm(n, as.integer(d$g) + d$x)
  d$z2 <- rbinom(n, 1, plogis(0.3 * d$z - 0.3 * d$x))
  d$yb <- rbinom(n, 1, plogis(-0.3 + 0.8 * d$z + 0.6 * d$x))
  d
}

scale_weights <- function(...) {
  withr::with_options(list(propensity.quiet = TRUE), wt_ate(...))
}

# Each exposure type with the outcome column its fit reads.
scale_specs <- list(
  binary = list(
    outcome = "y",
    fit = function(d, se_method = "mestimation") {
      ps <- glm(z ~ x + v, data = d, family = binomial())
      d$w <- scale_weights(ps)
      ipw(ps, lm(y ~ z, data = d, weights = w), se_method = se_method)
    }
  ),
  continuous = list(
    outcome = "yc",
    fit = function(d, se_method = "mestimation") {
      ps <- lm(a ~ x + v, data = d)
      d$w <- scale_weights(ps)
      ipw(ps, lm(yc ~ a, data = d, weights = w), se_method = se_method)
    }
  ),
  categorical = list(
    outcome = "yg",
    fit = function(d, se_method = "mestimation") {
      ps <- nnet::multinom(g ~ x + v, data = d, trace = FALSE)
      d$w <- scale_weights(ps)
      ipw(ps, lm(yg ~ g, data = d, weights = w), se_method = se_method)
    }
  ),
  joint = list(
    outcome = "y",
    fit = function(d, se_method = "mestimation") {
      pa <- glm(z ~ x + v, data = d, family = binomial())
      pz <- glm(z2 ~ z + x, data = d, family = binomial())
      d$w <- wt_joint(scale_weights(pa), scale_weights(pz))
      ipw(
        joint_wt_models(z = pa, z2 = pz),
        lm(y ~ z * z2, data = d, weights = w),
        se_method = se_method
      )
    }
  )
)

test_that("M-estimation inference follows an outcome rescaled by any power of ten", {
  d <- scale_data()
  for (spec in names(scale_specs)) {
    s <- scale_specs[[spec]]
    reference <- as.data.frame(s$fit(d)$estimates)
    for (k in c(7, 12)) {
      dk <- d
      dk[[s$outcome]] <- dk[[s$outcome]] * 10^k
      label <- paste0(spec, ", outcome times 1e", k)
      out <- expect_no_warning(s$fit(dk))
      got <- as.data.frame(out$estimates)
      expect_equal(
        got$estimate / 10^k,
        reference$estimate,
        tolerance = 1e-8,
        label = label
      )
      # The standard errors come from numerical derivatives, which are
      # stepped on the scale of the data, so they follow it to far better
      # than their own precision of a part in a few hundred.
      expect_lt(
        max(abs(got$std.err / 10^k / reference$std.err - 1)),
        1e-6,
        label = label
      )
    }
  }
})

test_that("M-estimation inference is unchanged by an outcome shifted far from zero", {
  # The counterfactual means sit near 1e7 with standard errors near 0.06, far
  # below the estimates beside them but well within what the data resolve.
  d <- scale_data()
  s <- scale_specs$binary
  reference <- as.data.frame(s$fit(d)$estimates)
  shifted <- d
  shifted$y <- shifted$y + 1e7

  for (se_method in c("mestimation", "linearization")) {
    out <- expect_no_warning(s$fit(shifted, se_method))
    expect_equal(
      as.data.frame(out$estimates)$std.err,
      as.data.frame(s$fit(d, se_method)$estimates)$std.err,
      tolerance = 1e-3,
      label = se_method
    )
  }
  expect_equal(
    as.data.frame(s$fit(shifted)$estimates)$std.err,
    reference$std.err,
    tolerance = 1e-3
  )
})

test_that("M-estimation inference is unchanged by a covariate shifted by 1e4", {
  d <- scale_data()
  shifted <- d
  shifted$x <- shifted$x + 1e4
  for (spec in names(scale_specs)) {
    s <- scale_specs[[spec]]
    reference <- as.data.frame(s$fit(d)$estimates)
    out <- expect_no_warning(s$fit(shifted))
    expect_equal(
      as.data.frame(out$estimates)$std.err,
      reference$std.err,
      tolerance = 1e-2,
      label = spec
    )
  }
})

test_that("M-estimation refuses standard errors double precision cannot resolve", {
  # A covariate near 1e6 that varies by 1 leaves the derivatives behind the
  # sandwich made partly of rounding; reported, the standard error of the
  # difference came back 42 times its value at the unshifted covariate.
  d <- scale_data()
  d$x <- d$x + 1e6
  err <- expect_error(
    scale_specs$binary$fit(d),
    class = "propensity_ipw_precision_error"
  )
  expect_snapshot(scale_specs$binary$fit(d), error = TRUE)

  # Centering the outcome moves the mean rows, so the remedy claims nothing
  # about the effects, and it names the cause a single extreme outcome value
  # would be.
  message <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_no_match(message, "effects are unchanged", fixed = TRUE)
  expect_match(message, "extreme outcome values", fixed = TRUE)
})

# Fit `fit` to `d`, keeping the warnings it raises and the error it refuses
# with, if any.
scale_attempt <- function(fit, d) {
  seen <- new.env(parent = emptyenv())
  seen$warnings <- list()
  out <- tryCatch(
    withCallingHandlers(
      fit(d),
      warning = function(cnd) {
        seen$warnings <- c(seen$warnings, list(cnd))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(cnd) cnd
  )
  list(out = out, warnings = seen$warnings)
}

# The routes an outcome far from zero reaches, each with the column it shifts.
scale_shift_routes <- list(
  binary = list(outcome = "y", fit = scale_specs$binary$fit),
  continuous = list(outcome = "yc", fit = scale_specs$continuous$fit),
  aipw_ate = list(
    outcome = "y",
    fit = function(d) {
      aipw(
        glm(z ~ x + v, data = d, family = binomial()),
        lm(y ~ z * (x + v), data = d)
      )
    }
  ),
  aipw_att = list(
    outcome = "y",
    fit = function(d) {
      aipw(
        glm(z ~ x + v, data = d, family = binomial()),
        lm(y ~ z * (x + v), data = d),
        estimand = "att"
      )
    }
  )
)

test_that("M-estimation inference follows an outcome shifted far from zero, or says it cannot", {
  # Shifting the outcome moves the means and the outcome model's intercept and
  # leaves every standard error where it was. Each shifted fit either reports
  # the standard errors of the unshifted one, or says that they are not to be
  # read: by refusing the fit, by warning that no standard error in the table
  # is reliable, or by naming the row as one whose standard error carries no
  # information. Between 1e8 and 3e8 the steps deli takes in the parameters
  # near 1 move those near the outcome by less than their last place.
  for (seed in c(1, 3, 5)) {
    d <- scale_data(seed)
    for (route in names(scale_shift_routes)) {
      r <- scale_shift_routes[[route]]
      reference <- as.data.frame(r$fit(d)$estimates)
      for (shift in c(1e8, 1.5e8, 2e8, 3e8, 1e10, 1e12)) {
        label <- paste0(route, ", seed ", seed, ", outcome plus ", shift)
        dk <- d
        dk[[r$outcome]] <- dk[[r$outcome]] + shift
        attempt <- scale_attempt(r$fit, dk)
        for (cnd in attempt$warnings) {
          expect_s3_class(cnd, "propensity_warning")
        }

        if (inherits(attempt$out, "error")) {
          expect_s3_class(attempt$out, "propensity_ipw_precision_error")
          next
        }
        if (
          any(vapply(
            attempt$warnings,
            inherits,
            logical(1),
            "propensity_ipw_solver_warning"
          ))
        ) {
          next
        }
        got <- as.data.frame(attempt$out$estimates)
        named <- ipw_degenerate_se(got$estimate, got$std.err)
        expect_equal(
          any(named),
          any(vapply(
            attempt$warnings,
            inherits,
            logical(1),
            "propensity_ipw_degenerate_se_warning"
          )),
          label = label
        )
        off <- abs(got$std.err / reference$std.err - 1)
        expect_lt(max(c(0, off[!named])), 1e-4, label = label)
      }
    }
  }
})

test_that("M-estimation inference follows an outcome shifted by up to 2e8", {
  # The test above also passes for a fit that is refused at every shift. Up to
  # 2e8 the longer steps resolve the equations, so the binary and continuous
  # fits are reported, with no warning that the solve failed, and with the
  # standard errors of the unshifted fit to within the agreement the steps are
  # held to.
  for (seed in c(1, 3, 5)) {
    d <- scale_data(seed)
    for (route in c("binary", "continuous")) {
      r <- scale_shift_routes[[route]]
      reference <- as.data.frame(r$fit(d)$estimates)
      for (shift in c(1e8, 1.5e8, 2e8)) {
        label <- paste0(route, ", seed ", seed, ", outcome plus ", shift)
        dk <- d
        dk[[r$outcome]] <- dk[[r$outcome]] + shift
        attempt <- scale_attempt(r$fit, dk)
        expect_false(inherits(attempt$out, "error"), label = label)
        if (inherits(attempt$out, "error")) {
          next
        }
        solver <- vapply(
          attempt$warnings,
          inherits,
          logical(1),
          "propensity_ipw_solver_warning"
        )
        expect_false(any(solver), label = label)
        got <- as.data.frame(attempt$out$estimates)
        expect_lt(
          max(abs(got$std.err / reference$std.err - 1)),
          5e-3,
          label = label
        )
      }
    }
  }
})

test_that("a standard error too small for the steps to hold to the tolerance keeps its value where they agree on it", {
  # Beside estimates far from zero, an outcome reports standard errors that the
  # degenerate report reads as carrying no information and that fall below
  # what the steps hold to the tolerance. The steps still agree on them, so
  # they are reported as computed: an outcome shifted by 1e13 keeps the
  # standard errors of the unshifted fit, and one near 1000 that varies by
  # 1e-10 keeps them times 1e-10. Neither is reported as zero. Where the
  # solver warns that the equations are not solved, only the check that no
  # standard error is zero applies.
  d <- scale_data()
  cases <- list(
    shifted = list(move = function(y) y + 1e13, units = 1),
    level = list(move = function(y) 1000 + 1e-10 * y, units = 1e-10)
  )
  for (route in c("binary", "aipw_ate")) {
    r <- scale_shift_routes[[route]]
    reference <- as.data.frame(r$fit(d)$estimates)$std.err
    for (case in names(cases)) {
      label <- paste(route, case)
      moved <- d
      moved[[r$outcome]] <- cases[[case]]$move(d[[r$outcome]])
      attempt <- scale_attempt(r$fit, moved)
      expect_false(inherits(attempt$out, "error"), label = label)
      for (cnd in attempt$warnings) {
        expect_s3_class(cnd, "propensity_warning")
      }
      std.err <- as.data.frame(attempt$out$estimates)$std.err
      expect_true(all(std.err > 0), label = label)
      unsolved <- any(vapply(
        attempt$warnings,
        inherits,
        logical(1),
        "propensity_ipw_solver_warning"
      ))
      if (!unsolved) {
        expect_lt(
          max(abs(std.err / (cases[[case]]$units * reference) - 1)),
          1e-3,
          label = label
        )
      }
    }
  }
})

test_that("an error the equations raise at a longer step is not the fit's error", {
  # A continuous exposure with a covariate near 3e4 that varies by 1. The
  # conditional density is positive at the fit, but at the longest steps the
  # ladder takes it is zero, and the equations stop there. Such a step does
  # not resolve the equations, so at these shifts the fit is reported or
  # refused for want of precision, not for a density the fit does not have.
  check <- function(seed, shift) {
    d <- scale_data(seed)
    d$x <- d$x + shift
    label <- paste0("seed ", seed, ", covariate plus ", shift)
    attempt <- scale_attempt(scale_specs$continuous$fit, d)
    for (cnd in attempt$warnings) {
      expect_s3_class(cnd, "propensity_warning")
    }
    if (inherits(attempt$out, "error")) {
      expect_s3_class(attempt$out, "propensity_ipw_precision_error")
      expect_false(
        inherits(attempt$out, "propensity_density_error"),
        label = label
      )
    }
  }
  check(1, 3e4)
  for (seed in 1:5) {
    check(seed, 1e5)
  }
})

test_that("a fit refused for want of precision reports nothing its steps raised", {
  # A quasibinomial outcome with a covariate near 1e4. The steps the ladder
  # takes move the marginal means outside (0, 1), where the ratio contrasts
  # are undefined. Where no pair of steps agrees, the fit is refused, and the
  # contrast reports about points the steps visited go with it. Whether the
  # steps resolve this fit depends on the platform's rounding, so the fit may
  # instead be reported, with no warning and with the standard errors of the
  # unshifted fit.
  d <- scale_data(5)
  fit <- function(d) {
    ps <- glm(z ~ x + v, data = d, family = binomial())
    d$w <- scale_weights(ps)
    ipw(ps, glm(yb ~ z, data = d, weights = w, family = quasibinomial()))
  }
  reference <- as.data.frame(fit(d)$estimates)
  d$x <- d$x + 1e4
  attempt <- scale_attempt(fit, d)
  expect_length(attempt$warnings, 0)
  if (inherits(attempt$out, "error")) {
    expect_s3_class(attempt$out, "propensity_ipw_precision_error")
  } else {
    got <- as.data.frame(attempt$out$estimates)
    expect_equal(got$estimate, reference$estimate, tolerance = 1e-8)
    expect_lt(max(abs(got$std.err / reference$std.err - 1)), 1e-4)
  }
})

test_that("the unsolved-equations warning names data far from zero as a cause", {
  d <- scale_data()
  d$y <- d$y + 1e14
  w <- expect_warning(
    scale_specs$binary$fit(d),
    class = "propensity_ipw_solver_warning",
    regexp = "far from zero beside its spread"
  )

  # Only the contrast's standard error collapses here, but the means' are read
  # from the same variance and are as wrong, so the warning says that of every
  # row rather than of the one it names.
  message <- gsub("[[:space:]]+", " ", conditionMessage(w))
  expect_match(
    message,
    "No standard error in the table is reliable",
    fixed = TRUE
  )
  expect_no_match(message, "effects are unchanged", fixed = TRUE)
})
