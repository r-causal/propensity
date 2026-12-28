# Weights from a binomial `lme4::glmer()` propensity score model.
#
# A mixed-effects fit of a binary exposure reports, through `fitted()`, the
# probability of the exposure given the covariates and the predicted random
# effects of each unit's cluster. The weight functions read those cluster-
# specific probabilities exactly as they read a binomial `glm`'s, so every
# expectation here is the same function applied to the fitted vector and the
# exposure. Anything other than a binomial `glmerMod` is refused, and `ipw()`
# refuses every random-effects propensity score model, since the predicted
# random effects are not the root of an estimating equation the stacked system
# can write.

sim_glmer <- function(seed = 5202, n_clusters = 30, size = 10) {
  withr::local_seed(seed)
  n <- n_clusters * size
  cl <- rep(seq_len(n_clusters), each = size)
  u <- rnorm(n_clusters)[cl]
  x <- rnorm(n) + 0.5 * u
  z <- rbinom(n, 1, plogis(-0.2 + 0.5 * x + 0.8 * u))
  y <- rbinom(n, 1, plogis(-0.3 + 0.6 * z + 0.4 * x + u))
  count <- rpois(n, exp(0.2 + 0.3 * x + 0.5 * u))
  dose <- 0.5 + 0.6 * x + 0.8 * u + rnorm(n)
  data.frame(cl = cl, x = x, z = z, y = y, count = count, dose = dose)
}

fit_glmer <- function(dat, ...) {
  lme4::glmer(z ~ x + (1 | cl), data = dat, family = stats::binomial(), ...)
}

glmer_weight_fns <- list(
  wt_ate = wt_ate,
  wt_att = wt_att,
  wt_atu = wt_atu,
  wt_atm = wt_atm,
  wt_ato = wt_ato,
  wt_entropy = wt_entropy,
  wt_cens = wt_cens
)

test_that("every weight function reads a binomial glmer like its fitted values", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- fit_glmer(dat)

  for (fn_name in names(glmer_weight_fns)) {
    fn <- glmer_weight_fns[[fn_name]]
    expect_identical(
      fn(ps_mod),
      fn(stats::fitted(ps_mod), dat$z, exposure_type = "binary"),
      label = fn_name
    )
  }
})

test_that("the glmer fitted values include the predicted random effects", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- fit_glmer(dat)

  population <- stats::predict(ps_mod, re.form = NA, type = "response")
  expect_false(isTRUE(all.equal(
    as.numeric(wt_ate(ps_mod)),
    as.numeric(wt_ate(population, dat$z, exposure_type = "binary"))
  )))
})

test_that("a glmer reads a supplied exposure and a named focal level", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- fit_glmer(dat)
  ps <- stats::fitted(ps_mod)

  expect_identical(
    wt_att(ps_mod, dat$z),
    wt_att(ps, dat$z, exposure_type = "binary")
  )

  # The fitted values are the probability of 1, so naming 0 as the focal level
  # owes the numeric method one minus them.
  for (fn_name in names(glmer_weight_fns)) {
    fn <- glmer_weight_fns[[fn_name]]
    expect_identical(
      fn(ps_mod, .focal_level = 0),
      fn(1 - ps, dat$z, exposure_type = "binary", .focal_level = 0),
      label = fn_name
    )
  }
})

test_that("a glmer is stabilized as any other propensity score model", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- fit_glmer(dat)
  ps <- stats::fitted(ps_mod)

  stabilized <- wt_ate(ps_mod, stabilize = TRUE)
  expect_identical(
    stabilized,
    wt_ate(ps, dat$z, exposure_type = "binary", stabilize = TRUE)
  )
  expect_true(is_stabilized(stabilized))

  expect_identical(
    wt_cens(ps_mod, stabilize = TRUE),
    wt_cens(ps, dat$z, exposure_type = "binary", stabilize = TRUE)
  )

  numerator <- stats::glm(z ~ 1, data = dat, family = stats::binomial())
  expect_identical(
    wt_ate(ps_mod, stabilize = numerator),
    wt_ate(ps, dat$z, exposure_type = "binary", stabilize = numerator)
  )
})

test_that("a glmer fit with na.exclude gives weights missing where it dropped rows", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  dropped <- c(4L, 57L, 230L)
  dat$x[dropped] <- NA
  ps_mod <- fit_glmer(dat, na.action = stats::na.exclude)

  weights <- wt_ate(ps_mod)

  expect_length(weights, nrow(dat))
  expect_identical(which(is.na(weights)), dropped)
  expect_identical(
    weights,
    wt_ate(stats::fitted(ps_mod), dat$z, exposure_type = "binary")
  )
})

test_that("a glmer of another family is refused before its exposure is read", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- lme4::glmer(
    count ~ x + (1 | cl),
    data = dat,
    family = stats::poisson()
  )

  for (fn_name in names(glmer_weight_fns)) {
    expect_error(
      glmer_weight_fns[[fn_name]](ps_mod),
      class = "propensity_model_family_error"
    )
  }

  withr::local_options(propensity.quiet = FALSE)
  expect_propensity_error(wt_ate(ps_mod))
  expect_propensity_error(wt_ate(ps_mod, dat$z))
})

test_that("a glmer has no categorical or continuous route", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- fit_glmer(dat)

  expect_error(
    wt_ate(ps_mod, exposure_type = "continuous"),
    class = "causalgenerics_unsupported_exposure_type"
  )
  expect_error(
    wt_ate(ps_mod, exposure_type = "categorical"),
    class = "causalgenerics_unsupported_exposure_type"
  )
})

test_that("a linear mixed model is not a propensity score model the weights read", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  dose_mod <- lme4::lmer(dose ~ x + (1 | cl), data = dat)

  expect_error(wt_ate(dose_mod), class = "propensity_method_error")
  expect_error(wt_cens(dose_mod), class = "propensity_method_error")
})

test_that("ipw() refuses a random-effects propensity score model", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- fit_glmer(dat)
  dat$w <- wt_ate(stats::fitted(ps_mod), dat$z, exposure_type = "binary")
  outcome_mod <- stats::glm(
    y ~ z,
    data = dat,
    family = stats::quasibinomial(),
    weights = w
  )

  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_error(
    ipw(ps_mod, outcome_mod, .cluster = cl, .data = dat),
    class = "propensity_method_error"
  )
  expect_error(
    ipw(ps_mod, outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_propensity_error(ipw(ps_mod, outcome_mod))

  dose_mod <- lme4::lmer(dose ~ x + (1 | cl), data = dat)
  expect_error(
    ipw(dose_mod, outcome_mod),
    class = "propensity_ipw_se_method_unavailable_error"
  )
})

test_that("a glmer route refuses a stray argument as the glm route does", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- fit_glmer(dat)
  glm_mod <- stats::glm(z ~ x, data = dat, family = stats::binomial())

  for (fn_name in names(glmer_weight_fns)) {
    for (arg in c("model", "w", "fn_name", "weight_fn_numeric")) {
      stray <- rlang::set_names(list(1), arg)
      expect_error(
        rlang::exec(glmer_weight_fns[[fn_name]], glm_mod, !!!stray),
        class = "rlib_error_dots_nonempty"
      )
      expect_error(
        rlang::exec(glmer_weight_fns[[fn_name]], ps_mod, !!!stray),
        class = "rlib_error_dots_nonempty",
        label = paste(fn_name, arg)
      )
    }
  }
})

test_that("stabilized glmer weights under na.exclude match the padded numeric route", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  dropped <- c(4L, 57L, 230L)
  dat$x[dropped] <- NA
  ps_mod <- fit_glmer(dat, na.action = stats::na.exclude)
  exposure <- dat$z
  exposure[dropped] <- NA

  for (fn in list(wt_ate, wt_cens)) {
    weights <- fn(ps_mod, stabilize = TRUE)
    expect_identical(which(is.na(weights)), dropped)
    expect_identical(
      weights,
      fn(
        stats::fitted(ps_mod),
        exposure,
        exposure_type = "binary",
        stabilize = TRUE
      )
    )
  }
})

test_that("a glmer of a factor or logical exposure reads its levels", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  dat$zf <- factor(
    ifelse(dat$z == 1, "treated", "control"),
    levels = c("control", "treated")
  )
  dat$zl <- dat$z == 1

  for (response in c("zf", "zl")) {
    ps_mod <- lme4::glmer(
      stats::reformulate(c("x", "(1 | cl)"), response = response),
      data = dat,
      family = stats::binomial()
    )
    ps <- stats::fitted(ps_mod)

    for (fn_name in names(glmer_weight_fns)) {
      fn <- glmer_weight_fns[[fn_name]]
      expect_identical(
        fn(ps_mod),
        fn(ps, dat[[response]], exposure_type = "binary"),
        label = paste(fn_name, response)
      )
    }
  }

  ps_mod <- lme4::glmer(
    zf ~ x + (1 | cl),
    data = dat,
    family = stats::binomial()
  )
  expect_identical(
    wt_att(ps_mod, .focal_level = "control"),
    wt_att(
      1 - stats::fitted(ps_mod),
      dat$zf,
      exposure_type = "binary",
      .focal_level = "control"
    )
  )
})

test_that("a glmer reads a named reference level", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- fit_glmer(dat)
  ps <- stats::fitted(ps_mod)

  # Naming 1 as the reference level makes 0 the focal level, so the numeric
  # method is owed the probability of 0.
  for (fn_name in names(glmer_weight_fns)) {
    fn <- glmer_weight_fns[[fn_name]]
    expect_identical(
      fn(ps_mod, .reference_level = 1),
      fn(1 - ps, dat$z, exposure_type = "binary", .reference_level = 1),
      label = fn_name
    )
  }
  expect_identical(
    wt_ate(ps_mod, .reference_level = 0),
    wt_ate(ps, dat$z, exposure_type = "binary", .reference_level = 0)
  )
})

test_that("ps_refit() refuses a random-effects model", {
  skip_if_not_installed("lme4")
  dat <- sim_glmer()
  ps_mod <- fit_glmer(dat)
  glm_mod <- stats::glm(z ~ x, data = dat, family = stats::binomial())
  trimmed <- ps_trim(stats::fitted(glm_mod), lower = 0.1, upper = 0.9)

  expect_error(
    ps_refit(trimmed, ps_mod),
    class = "propensity_method_error"
  )
  expect_propensity_error(ps_refit(trimmed, ps_mod))

  trimmed_glmer <- ps_trim(stats::fitted(ps_mod), lower = 0.1, upper = 0.9)
  expect_error(
    ps_refit(trimmed_glmer, ps_mod, .data = dat),
    class = "propensity_method_error"
  )

  # A linear mixed model of a dose is refused by the same check, before the
  # shape of the trim or the model's family is read.
  dose_mod <- lme4::lmer(dose ~ x + (1 | cl), data = dat)
  trimmed_dose <- ps_trim(
    stats::lm(dose ~ x, data = dat),
    method = "density",
    lower = 0.01
  )
  expect_error(
    ps_refit(trimmed_dose, dose_mod),
    class = "propensity_method_error",
    regexp = "random-effects"
  )
  expect_error(
    ps_refit(trimmed, dose_mod),
    class = "propensity_method_error",
    regexp = "random-effects"
  )
})
