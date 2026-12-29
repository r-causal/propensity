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

scale_data <- function() {
  withr::local_seed(5)
  n <- 600
  d <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
  d$z <- rbinom(n, 1, plogis(0.4 * d$x - 0.5 * d$v))
  d$y <- rnorm(n, 0.8 * d$z + 0.6 * d$x + 0.4 * d$v)
  d$a <- 0.5 * d$x + rnorm(n)
  d$yc <- rnorm(n, 0.5 * d$a + d$x)
  d$g <- factor(sample(c("a", "b", "c"), n, TRUE))
  d$yg <- rnorm(n, as.integer(d$g) + d$x)
  d$z2 <- rbinom(n, 1, plogis(0.3 * d$z - 0.3 * d$x))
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
      expect_equal(
        got$std.err / 10^k,
        reference$std.err,
        tolerance = 1e-3,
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
    # `nnet::multinom()` stops well short of the root of its own score with a
    # covariate this far from zero, and `ipw()` says so, once. The rows it
    # reports are the stacked system's root, which is where they are compared.
    if (identical(spec, "categorical")) {
      caught <- expect_no_warning(muffle_convergence_warning(s$fit(shifted)))
      expect_length(caught$warnings, 1L)
      out <- caught$value
    } else {
      out <- expect_no_warning(s$fit(shifted))
    }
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

test_that("the unsolved-equations warning names data far from zero as a cause", {
  d <- scale_data()
  d$y <- d$y + 1e8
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

test_that("M-estimation for a continuous exposure is unchanged by a dose or covariate far from zero", {
  # When the system was solved in the coordinates the models were fit in, the
  # fit on each of these data sets returned standard errors wrong by orders of
  # magnitude, and the last a wrong estimate, with only a warning that the
  # equations were left unsolved.
  d <- scale_data()
  s <- scale_specs$continuous
  reference <- as.data.frame(s$fit(d)$estimates)
  moves <- list(
    "dose plus 1e6" = function(d) {
      d$a <- d$a + 1e6
      d
    },
    "covariate plus 1e6" = function(d) {
      d$x <- d$x + 1e6
      d
    },
    "covariate times 25000 plus 1e9" = function(d) {
      d$x <- d$x * 25000 + 1e9
      d
    }
  )
  for (move in names(moves)) {
    out <- expect_no_warning(s$fit(moves[[move]](d)))
    got <- as.data.frame(out$estimates)
    expect_equal(
      got$estimate,
      reference$estimate,
      tolerance = 1e-6,
      label = move
    )
    expect_equal(got$std.err, reference$std.err, tolerance = 1e-6, label = move)
  }
})
