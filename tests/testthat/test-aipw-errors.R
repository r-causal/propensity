# What `aipw()` refuses, and in whose name. Each refusal carries a class of its
# own and is attributed to the call the user wrote.

aipw_error_fixture <- function() {
  dat <- aipw_sim_data(n = 200)
  list(
    dat = dat,
    ps_mod = glm(z ~ x1 + x2, family = binomial(), data = dat),
    out_mod = lm(y ~ z + x1 + x2, data = dat)
  )
}

test_that("aipw() refuses an outcome model fit with weights", {
  fx <- aipw_error_fixture()
  wts <- wt_ate(fx$ps_mod)
  weighted <- lm(y ~ z + x1 + x2, data = fx$dat, weights = wts)
  weighted_glm <- glm(
    yb ~ z + x1 + x2,
    family = quasibinomial(),
    data = fx$dat,
    weights = wts
  )

  expect_error(
    aipw(fx$ps_mod, weighted),
    class = "propensity_aipw_weighted_outcome_error"
  )
  expect_error(
    aipw(fx$ps_mod, weighted_glm),
    class = "propensity_aipw_weighted_outcome_error"
  )
  expect_identical(
    condition_call_name(aipw(fx$ps_mod, weighted)),
    "aipw"
  )
  expect_propensity_error(aipw(fx$ps_mod, weighted))
})

test_that("an outcome model fit with unit weights is an unweighted one", {
  fx <- aipw_error_fixture()
  unit <- lm(y ~ z + x1 + x2, data = fx$dat, weights = rep(1, nrow(fx$dat)))

  expect_equal(
    aipw(fx$ps_mod, unit)$estimates,
    aipw(fx$ps_mod, fx$out_mod)$estimates
  )
})

test_that("aipw() refuses models fit to different rows", {
  fx <- aipw_error_fixture()
  dat_na <- fx$dat
  dat_na$y[c(3, 7)] <- NA
  out_na <- lm(y ~ z + x1 + x2, data = dat_na)

  expect_error(
    aipw(fx$ps_mod, out_na),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_error(
    aipw(fx$ps_mod, out_na, .data = dat_na),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_identical(condition_call_name(aipw(fx$ps_mod, out_na)), "aipw")
  expect_propensity_error(aipw(fx$ps_mod, out_na))
})

test_that("aipw() refuses models fit to as many but different rows", {
  fx <- aipw_error_fixture()
  ps_sub <- glm(z ~ x1 + x2, family = binomial(), data = fx$dat[-1, ])
  out_sub <- lm(y ~ z + x1 + x2, data = fx$dat[-2, ])

  expect_error(
    aipw(ps_sub, out_sub),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_propensity_error(aipw(ps_sub, out_sub))
})

test_that("aipw() refuses a gaussian propensity score model", {
  fx <- aipw_error_fixture()
  ps_gauss <- glm(z ~ x1 + x2, family = gaussian(), data = fx$dat)

  expect_error(
    aipw(ps_gauss, fx$out_mod),
    class = "propensity_model_family_error"
  )
  expect_identical(condition_call_name(aipw(ps_gauss, fx$out_mod)), "aipw")
  expect_propensity_error(aipw(ps_gauss, fx$out_mod))
})

test_that("aipw() refuses an outcome model that omits the exposure", {
  fx <- aipw_error_fixture()
  out_no_z <- lm(y ~ x1 + x2, data = fx$dat)

  expect_error(
    aipw(fx$ps_mod, out_no_z),
    class = "propensity_ipw_exposure_error"
  )
  expect_identical(condition_call_name(aipw(fx$ps_mod, out_no_z)), "aipw")
  expect_propensity_error(aipw(fx$ps_mod, out_no_z))
})

test_that("aipw() refuses an outcome family it cannot stack", {
  fx <- aipw_error_fixture()
  dat <- fx$dat
  dat$count <- rpois(nrow(dat), 2)
  out_pois <- glm(count ~ z + x1 + x2, family = poisson(), data = dat)
  out_cauchit <- glm(
    yb ~ z + x1 + x2,
    family = binomial(link = "cauchit"),
    data = dat
  )

  expect_error(
    aipw(fx$ps_mod, out_pois),
    class = "propensity_ipw_family_error"
  )
  expect_error(
    aipw(fx$ps_mod, out_cauchit),
    class = "propensity_ipw_family_error"
  )
  expect_identical(condition_call_name(aipw(fx$ps_mod, out_pois)), "aipw")
  expect_propensity_error(aipw(fx$ps_mod, out_pois))
})

test_that("aipw() refuses a propensity score link it is not written for", {
  fx <- aipw_error_fixture()
  ps_cauchit <- glm(
    z ~ x1 + x2,
    family = binomial(link = "cauchit"),
    data = fx$dat
  )

  expect_error(
    aipw(ps_cauchit, fx$out_mod),
    class = "propensity_ipw_link_error"
  )
  expect_propensity_error(aipw(ps_cauchit, fx$out_mod))
})

test_that("aipw() refuses arguments left in the dots", {
  fx <- aipw_error_fixture()

  expect_error(
    aipw(fx$ps_mod, fx$out_mod, fx$dat),
    class = "rlib_error_dots_nonempty"
  )
  expect_error(
    aipw(fx$ps_mod, fx$out_mod, se_method = "mestimation"),
    class = "rlib_error_dots_nonempty"
  )
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, fx$dat))
})

test_that("aipw() refuses the estimands it does not yet estimate", {
  fx <- aipw_error_fixture()

  for (estimand in c("att", "atu", "ato", "atm", "entropy")) {
    expect_error(
      aipw(fx$ps_mod, fx$out_mod, estimand = estimand),
      class = "propensity_aipw_estimand_error"
    )
  }
  expect_identical(
    condition_call_name(aipw(fx$ps_mod, fx$out_mod, estimand = "att")),
    "aipw"
  )
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, estimand = "att"))
})

test_that("aipw() refuses an estimand that names none", {
  fx <- aipw_error_fixture()

  expect_error(
    aipw(fx$ps_mod, fx$out_mod, estimand = "ace"),
    class = "propensity_aipw_estimand_error"
  )
  expect_error(
    aipw(fx$ps_mod, fx$out_mod, estimand = c("ate", "att")),
    class = "propensity_aipw_estimand_error"
  )
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, estimand = "ace"))
})

test_that("aipw() refuses a weighting object that is not a model", {
  withr::local_options(propensity.quiet = TRUE)
  fx <- aipw_error_fixture()
  trimmed <- ps_trim(fitted(fx$ps_mod), method = "ps", lower = 0.1, upper = 0.9)
  refit <- ps_refit(trimmed, model = fx$ps_mod)

  expect_error(aipw(refit, fx$out_mod), class = "propensity_method_error")
  expect_error(
    aipw(fitted(fx$ps_mod), fx$out_mod),
    class = "propensity_method_error"
  )
  expect_propensity_error(aipw(refit, fx$out_mod))
})

test_that("aipw() refuses a propensity score model fit with case weights", {
  fx <- aipw_error_fixture()
  ps_wt <- glm(
    z ~ x1 + x2,
    family = binomial(),
    data = fx$dat,
    weights = rep(c(1, 2), length.out = nrow(fx$dat))
  )

  expect_error(
    aipw(ps_wt, fx$out_mod),
    class = "propensity_ipw_ps_weights_error"
  )
  expect_propensity_error(aipw(ps_wt, fx$out_mod))
})

test_that("aipw() refuses a matrix outcome response in its own terms", {
  fx <- aipw_error_fixture()
  dat <- fx$dat
  dat$fail <- 1 - dat$yb
  out_cbind <- glm(
    cbind(yb, fail) ~ z + x1 + x2,
    family = binomial(),
    data = dat
  )

  expect_error(
    aipw(fx$ps_mod, out_cbind),
    class = "propensity_ipw_response_error"
  )
  expect_propensity_error(aipw(fx$ps_mod, out_cbind))
})
