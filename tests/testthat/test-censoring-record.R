# The censoring record a set of weights carries.
#
# `wt_cens()` gives a censored unit weight 0 and every other unit the reciprocal
# of its probability of remaining uncensored. For a binary indicator it also
# records which units were censored and the censoring factor itself, so that
# anything reading the weights later, a product with treatment weights
# included, can tell a censored unit's zero from a weight and separate the
# censoring factor from the rest of the product. The record names units by
# position, so it follows the rules the other positional records follow.

# ---- data -------------------------------------------------------------------

# A binary treatment and two censoring indicators, each with its own
# probabilities. The second interval's indicator is complete here; the case in
# which it is missing for units censored in the first is built in its own test.
censoring_record_data <- local({
  withr::local_seed(20261228)
  n <- 40
  x <- stats::rnorm(n)
  ps <- stats::plogis(0.1 + 0.6 * x)
  a <- stats::rbinom(n, 1, ps)
  pc1 <- stats::plogis(-1 + 0.5 * x)
  c1 <- stats::rbinom(n, 1, pc1)
  pc2 <- stats::plogis(-1.1 + 0.4 * a)
  c2 <- stats::rbinom(n, 1, pc2)
  s <- stats::runif(n, 0.5, 2)
  data.frame(x, ps, a, pc1, c1, pc2, c2, s)
})

cr_ate <- function(...) {
  d <- censoring_record_data
  wt_ate(d$ps, d$a, exposure_type = "binary", ...)
}

cr_att <- function(...) {
  d <- censoring_record_data
  wt_att(d$ps, d$a, exposure_type = "binary", ...)
}

cr_cens1 <- function(...) {
  d <- censoring_record_data
  wt_cens(d$pc1, d$c1, exposure_type = "binary", ...)
}

cr_cens2 <- function(...) {
  d <- censoring_record_data
  wt_cens(d$pc2, d$c2, exposure_type = "binary", ...)
}

test_that("the fixture censors units in both intervals, some in both", {
  d <- censoring_record_data
  expect_gt(sum(d$c1), 0)
  expect_gt(sum(d$c2), 0)
  expect_gt(sum(d$c1 == 1 & d$c2 == 1), 0)
  expect_gt(sum(d$c1 == 0 & d$c2 == 0), 0)
})

# ---- what wt_cens() records -------------------------------------------------

test_that("wt_cens() records the censoring factor for a binary indicator", {
  d <- censoring_record_data
  w <- cr_cens1()
  meta <- censoring_meta(w)

  expect_named(
    meta,
    c("censored", "factor", "stabilized", "intervals", "modified")
  )
  expect_identical(meta$censored, d$c1 == 1)
  expect_equal(meta$factor, ifelse(d$c1 == 1, 0, 1 / (1 - d$pc1)))
  expect_identical(meta$factor, vec_data(w))
  expect_false(meta$stabilized)
  expect_identical(meta$intervals, 1L)

  stabilized <- cr_cens1(stabilize = TRUE)
  stab_meta <- censoring_meta(stabilized)
  expect_true(stab_meta$stabilized)
  expect_identical(stab_meta$censored, d$c1 == 1)
  expect_identical(stab_meta$factor, vec_data(stabilized))
})

test_that("the censoring factor is 0 where censored and missing where unknown", {
  ps <- c(0.2, NA, 0.3, 0.4, NA)
  status <- c(0, 0, 1, NA, 1)
  w <- wt_cens(ps, status, exposure_type = "binary")
  meta <- censoring_meta(w)

  expect_identical(meta$censored, c(FALSE, FALSE, TRUE, NA, TRUE))
  expect_identical(meta$factor, c(1 / 0.8, NA, 0, NA, 0))
})

test_that("a continuous wt_cens() and the other weight functions record no censoring", {
  withr::local_seed(20261229)
  n <- 30
  x <- stats::rnorm(n)
  exposure <- 1 + x + stats::rnorm(n)
  mu <- stats::fitted(stats::lm(exposure ~ x))
  continuous <- muffle_variance_warning(
    wt_cens(mu, exposure, exposure_type = "continuous", stabilize = TRUE)
  )
  expect_identical(estimand(continuous), "uncensored")
  expect_null(censoring_meta(continuous))

  expect_null(censoring_meta(cr_ate()))
  expect_null(censoring_meta(psw(c(1, 2), estimand = "uncensored")))
  expect_null(censoring_meta(c(1, 2)))
})

test_that("the censoring factor times the sampling weights is the weights", {
  d <- censoring_record_data
  s <- d$s
  # Two units of sampling weight zero, one censored and one not.
  s[which(d$c1 == 1)[[1]]] <- 0
  s[which(d$c1 == 0)[[1]]] <- 0
  d$s_fit <- s
  numerator <- stats::glm(
    c1 ~ a,
    data = d,
    weights = s_fit,
    family = stats::quasibinomial()
  )

  kinds <- list(
    unstabilized = list(stabilize = FALSE),
    marginal = list(stabilize = TRUE),
    score = list(stabilize = TRUE, stabilization_score = 0.7),
    model = list(stabilize = numerator)
  )

  for (kind in names(kinds)) {
    sampled <- do.call(cr_cens1, c(kinds[[kind]], list(.sampling_weights = s)))
    meta <- censoring_meta(sampled)
    expect_true(is_sampling_weighted(sampled), info = kind)
    expect_identical(meta$censored, d$c1 == 1, info = kind)
    expect_equal(s * meta$factor, vec_data(sampled), info = kind)
    expect_true(all(is.finite(meta$factor)), info = kind)
    expect_true(all(meta$factor[d$c1 == 1] == 0), info = kind)
    expect_true(all(meta$factor[d$c1 == 0] > 0), info = kind)
  }

  # The factor itself carries no sampling weights: unstabilized, it is the
  # factor built without them.
  expect_equal(
    censoring_meta(cr_cens1(.sampling_weights = s))$factor,
    vec_data(cr_cens1())
  )

  # A default stabilizer is the share of uncensored units in the population
  # the sampling weights describe.
  share <- sum(s[d$c1 == 0]) / sum(s)
  expect_equal(
    censoring_meta(cr_cens1(stabilize = TRUE, .sampling_weights = s))$factor,
    ifelse(d$c1 == 1, 0, share / (1 - d$pc1))
  )
  expect_true(
    censoring_meta(cr_cens1(stabilize = TRUE, .sampling_weights = s))$stabilized
  )
})

test_that("the censored units are recorded without names", {
  status <- c(a = 0, b = 1, c = 0)
  w <- wt_cens(c(0.2, 0.3, 0.4), status, exposure_type = "binary")
  expect_null(names(censoring_meta(w)$censored))
  expect_null(names(censoring_meta(w)$factor))
})

# ---- a product with one censoring record ------------------------------------

test_that("a product with treatment weights carries the censoring record", {
  meta <- censoring_meta(cr_cens1())

  out <- expect_silent(cr_ate() * cr_cens1())
  expect_identical(censoring_meta(out), meta)
  expect_identical(estimand(out), "ate, uncensored")

  reversed <- expect_silent(cr_cens1() * cr_ate())
  expect_identical(censoring_meta(reversed), meta)
  expect_identical(estimand(reversed), "ate, uncensored")
})

test_that("a censoring product's label names the treatment part first", {
  expect_identical(estimand(cr_cens1() * cr_att()), "att, uncensored")
  expect_identical(estimand(cr_att() * cr_cens1()), "att, uncensored")
})

test_that("a label names uncensored once, keeping each modifier", {
  d <- censoring_record_data
  trimmed <- ps_trim(d$pc1, method = "ps", lower = 0.1, upper = 0.9)
  # The trimmed score is not refit here; the label is the point.
  cens_trimmed <- suppressWarnings(
    wt_cens(trimmed, d$c1, exposure_type = "binary")
  )
  expect_identical(estimand(cens_trimmed), "uncensored; trimmed")

  expect_identical(estimand(cens_trimmed * cr_cens2()), "uncensored; trimmed")
  expect_identical(estimand(cr_cens2() * cens_trimmed), "uncensored; trimmed")
  expect_identical(
    estimand(cr_ate() * cr_cens2() * cens_trimmed),
    "ate, uncensored; trimmed"
  )

  truncated <- ps_trunc(d$pc2, method = "ps", lower = 0.1, upper = 0.9)
  cens_truncated <- wt_cens(truncated, d$c2, exposure_type = "binary")
  expect_identical(
    estimand(cens_trimmed * cens_truncated),
    "uncensored; trimmed; truncated"
  )
})

test_that("a modified censoring score is named in the record, not in the marks", {
  d <- censoring_record_data
  expect_identical(censoring_meta(cr_cens1())$modified, character(0))

  truncated <- ps_trunc(d$pc2, method = "ps", lower = 0.1, upper = 0.9)
  cens_truncated <- wt_cens(truncated, d$c2, exposure_type = "binary")
  expect_true(is_ps_truncated(cens_truncated))
  expect_identical(censoring_meta(cens_truncated)$modified, "truncated")

  # The product is the unmodified treatment weights times a censoring factor
  # from a truncated score, so the marks describe the treatment weights.
  for (out in list(cr_ate() * cens_truncated, cens_truncated * cr_ate())) {
    expect_false(is_ps_truncated(out))
    expect_false(is_ps_trimmed(out))
    expect_false(is_ps_calibrated(out))
    expect_null(attr(out, "ps_trunc_meta"))
    expect_identical(censoring_meta(out)$modified, "truncated")
    expect_identical(estimand(out), "ate, uncensored; truncated")
  }

  # A truncated treatment score marks the product, and the record names no
  # modification of the censoring score.
  treat_truncated <- ps_trunc(d$ps, method = "ps", lower = 0.1, upper = 0.9)
  ate_truncated <- wt_ate(treat_truncated, d$a, exposure_type = "binary")
  out <- ate_truncated * cr_cens1()
  expect_true(is_ps_truncated(out))
  expect_identical(attr(out, "ps_trunc_meta"), ps_trunc_meta(treat_truncated))
  expect_identical(censoring_meta(out)$modified, character(0))

  calibrated <- ps_calibrate(d$pc1, d$c1, smooth = FALSE)
  cens_calibrated <- wt_cens(calibrated, d$c1, exposure_type = "binary")
  expect_identical(censoring_meta(cens_calibrated)$modified, "calibrated")
  expect_false(is_ps_calibrated(cr_ate() * cens_calibrated))

  # Two censoring factors name every modification either names, and with no
  # treatment operand the marks are set when either operand's are.
  both <- cens_truncated * cens_calibrated
  expect_setequal(censoring_meta(both)$modified, c("truncated", "calibrated"))
  expect_true(is_ps_truncated(both))
  expect_true(is_ps_calibrated(both))
  out <- cr_ate() * both
  expect_false(is_ps_truncated(out))
  expect_setequal(censoring_meta(out)$modified, c("truncated", "calibrated"))

  trimmed <- ps_trim(d$pc1, method = "ps", lower = 0.1, upper = 0.9)
  cens_trimmed <- suppressWarnings(
    wt_cens(trimmed, d$c1, exposure_type = "binary")
  )
  expect_identical(censoring_meta(cens_trimmed)$modified, "trimmed")
  expect_false(is_ps_trimmed(cr_ate() * cens_trimmed))
})

test_that("a censoring product takes its stabilization from the treatment weights", {
  stab_ate <- cr_ate(stabilize = TRUE)
  stab_cens <- cr_cens1(stabilize = TRUE)

  # Stabilized treatment weights times a censoring factor are stabilized
  # treatment weights, in either order.
  expect_true(is_stabilized(stab_ate * cr_cens1()))
  expect_true(is_stabilized(cr_cens1() * stab_ate))

  expect_false(is_stabilized(cr_ate() * cr_cens1()))
  expect_false(is_stabilized(cr_cens1() * cr_ate()))

  # A stabilized censoring factor does not stabilize the treatment weights.
  plain_by_stab <- cr_ate() * stab_cens
  expect_false(is_stabilized(plain_by_stab))
  expect_false(is_stabilized(stab_cens * cr_ate()))
  expect_true(censoring_meta(plain_by_stab)$stabilized)

  both <- stab_ate * stab_cens
  expect_true(is_stabilized(both))
  expect_true(is_stabilized(stab_cens * stab_ate))
  expect_true(censoring_meta(both)$stabilized)

  # The censoring record keeps the censoring factor's own status.
  expect_false(censoring_meta(stab_ate * cr_cens1())$stabilized)
})

test_that("a censoring product takes the treatment weights' score and numerator model", {
  d <- censoring_record_data
  scored_ate <- cr_ate(stabilize = TRUE, stabilization_score = 0.5)
  scored_cens <- cr_cens1(stabilize = TRUE, stabilization_score = 0.8)

  out <- expect_silent(scored_ate * scored_cens)
  expect_identical(stabilization_score(out), 0.5)
  reversed <- expect_silent(scored_cens * scored_ate)
  expect_identical(stabilization_score(reversed), 0.5)

  unscored <- expect_silent(cr_ate() * scored_cens)
  expect_null(stabilization_score(unscored))

  numerator <- stats::glm(a ~ x, data = d, family = stats::binomial())
  modeled <- cr_ate(stabilize = numerator)
  product <- expect_silent(modeled * cr_cens1())
  expect_true(is_stabilized(product))
  expect_identical(numerator_model(product), numerator_model(modeled))
  expect_identical(
    numerator_model(cr_cens1() * modeled),
    numerator_model(modeled)
  )
})

# ---- products with two or more censoring records ----------------------------

expected_two_interval_record <- function(stabilized = FALSE) {
  d <- censoring_record_data
  f1 <- censoring_meta(cr_cens1())$factor
  f2 <- censoring_meta(cr_cens2())$factor
  censored <- d$c1 == 1 | d$c2 == 1
  factor <- f1 * f2
  factor[censored] <- 0
  list(
    censored = censored,
    factor = factor,
    stabilized = stabilized,
    intervals = 2L,
    modified = character(0)
  )
}

test_that("two censoring records multiply into one", {
  out <- expect_silent(cr_cens1() * cr_cens2())
  expect_equal(censoring_meta(out), expected_two_interval_record())
  expect_identical(estimand(out), "uncensored")
  expect_equal(vec_data(out), vec_data(cr_cens1()) * vec_data(cr_cens2()))
})

test_that("three factors in any order record both intervals and the treatment", {
  stab_ate <- cr_ate(stabilize = TRUE)

  first <- expect_silent(stab_ate * cr_cens1() * cr_cens2())
  last <- expect_silent(cr_cens1() * cr_cens2() * stab_ate)
  middle <- expect_silent(cr_cens1() * stab_ate * cr_cens2())

  for (out in list(first, last, middle)) {
    expect_identical(estimand(out), "ate, uncensored")
    expect_true(is_stabilized(out))
    expect_equal(censoring_meta(out), expected_two_interval_record())
    expect_equal(
      vec_data(out),
      vec_data(stab_ate) * vec_data(cr_cens1()) * vec_data(cr_cens2())
    )
  }
})

test_that("stabilization of a product of censoring factors is the AND of them", {
  stab1 <- cr_cens1(stabilize = TRUE)
  stab2 <- cr_cens2(stabilize = TRUE)

  both <- stab1 * stab2
  expect_true(is_stabilized(both))
  expect_true(censoring_meta(both)$stabilized)

  one <- stab1 * cr_cens2()
  expect_false(is_stabilized(one))
  expect_false(censoring_meta(one)$stabilized)
  expect_false(is_stabilized(cr_cens2() * stab1))
})

test_that("two products that both name a treatment take the AND of their stabilization", {
  stab_first <- cr_ate(stabilize = TRUE) * cr_cens1()
  plain_second <- cr_att() * cr_cens2()
  expect_false(is_stabilized(stab_first * plain_second))

  stab_second <- cr_ate(stabilize = TRUE) * cr_cens2()
  out <- stab_first * stab_second
  expect_true(is_stabilized(out))
  expect_identical(estimand(out), "ate, uncensored")
  expect_equal(censoring_meta(out)$intervals, 2L)
})

test_that("a factor missing for a unit censored earlier leaves the record's factor 0", {
  d <- censoring_record_data
  # A unit censored in the first interval has no second interval, so its
  # second indicator and probability are missing.
  c2 <- ifelse(d$c1 == 1, NA, d$c2)
  pc2 <- ifelse(d$c1 == 1, NA, d$pc2)
  second <- wt_cens(pc2, c2, exposure_type = "binary")
  expect_true(all(is.na(censoring_meta(second)$factor[d$c1 == 1])))

  out <- cr_cens1() * second
  meta <- censoring_meta(out)
  expect_identical(meta$censored, d$c1 == 1 | c2 %in% 1)
  expect_identical(meta$factor[d$c1 == 1], rep(0, sum(d$c1 == 1)))
  expect_false(anyNA(meta$factor))
  expect_identical(meta$intervals, 2L)

  # The weights themselves are ordinary arithmetic and are missing there.
  expect_true(all(is.na(vec_data(out)[d$c1 == 1])))
})

test_that("a recorded factor times a factor whose record is gone has no record", {
  d <- censoring_record_data
  n <- nrow(d)
  # The second factor names censoring in its label but no longer records it,
  # as after `vctrs::vec_slice()`, `dplyr::arrange()`, or `dplyr::filter()`,
  # or as for a factor built by hand.
  sliced <- vec_slice(cr_cens2(), seq_len(n))
  expect_null(censoring_meta(sliced))
  hand <- psw(
    ifelse(d$c2 == 1, 0, 1 / (1 - d$pc2)),
    estimand = "uncensored"
  )

  for (other in list(sliced, hand)) {
    for (out in list(cr_cens1() * other, other * cr_cens1())) {
      expect_null(censoring_meta(out))
      expect_identical(estimand(out), "uncensored")
    }

    # With treatment weights in the product, in either place.
    expect_null(censoring_meta(cr_ate() * cr_cens1() * other))
    expect_null(censoring_meta(other * (cr_cens1() * cr_ate())))
  }

  # Without a record, truncation reads every zero as a censored unit, the
  # rule for weights that record no censoring.
  out <- cr_cens1() * sliced
  zero_rule <- vec_slice(out, seq_len(n))
  for (method in c("adaptive", "pctl", "count", "wt")) {
    args <- switch(
      method,
      adaptive = list(),
      pctl = list(lower = 0.1, upper = 0.9),
      count = list(lower = 2, upper = 2),
      wt = list(lower = 1.1, upper = 3)
    )
    expect_identical(
      vec_data(do.call(wt_trunc, c(list(out, method = method), args))),
      vec_data(do.call(wt_trunc, c(list(zero_rule, method = method), args))),
      info = method
    )
  }
  floored <- wt_trunc(out, method = "wt", lower = 1.1, upper = 3)
  censored <- d$c1 == 1 | d$c2 == 1
  expect_true(all(vec_data(floored)[censored] == 0))
})

test_that("a recorded factor times a continuous censoring weight has no record", {
  withr::local_seed(20261231)
  d <- censoring_record_data
  dose <- 1 + d$x + stats::rnorm(nrow(d))
  mu <- stats::fitted(stats::lm(dose ~ d$x))
  continuous <- muffle_variance_warning(
    wt_cens(mu, dose, exposure_type = "continuous", stabilize = TRUE)
  )

  # The two record different exposure types, which the product drops.
  expect_warning(
    out <- cr_cens1() * continuous,
    class = "propensity_metadata_conflict_warning"
  )
  expect_null(censoring_meta(out))
  expect_identical(estimand(out), "uncensored")
})

# ---- the treatment's exposure records in a censoring product -----------------

# A continuous and a three-level treatment for the units of the fixture, so
# that both can be multiplied by the fixture's censoring weights.
cr_continuous_treatment <- function(...) {
  d <- censoring_record_data
  withr::with_seed(20270101, {
    dose <- 1 + 0.5 * d$x + stats::rnorm(nrow(d))
  })
  mu <- stats::fitted(stats::lm(dose ~ d$x))
  muffle_variance_warning(
    wt_ate(mu, dose, exposure_type = "continuous", ...)
  )
}

cr_categorical_data <- local({
  d <- censoring_record_data
  withr::with_seed(20270102, {
    eta_b <- -0.2 + 0.6 * d$x
    eta_c <- 0.1 - 0.5 * d$x
    denominator <- 1 + exp(eta_b) + exp(eta_c)
    probs <- cbind(a = 1, b = exp(eta_b), c = exp(eta_c)) / denominator
    level <- apply(probs, 1, function(p) sample(c("a", "b", "c"), 1, prob = p))
  })
  list(
    probs = probs,
    z = factor(level, levels = c("a", "b", "c")),
    x = d$x
  )
})

cr_categorical_treatment <- function(...) {
  wt_ate(
    cr_categorical_data$probs,
    cr_categorical_data$z,
    exposure_type = "categorical",
    ...
  )
}

expect_exposure_records <- function(out, treatment) {
  expect_identical(exposure_type(out), exposure_type(treatment))
  expect_identical(density_meta(out), density_meta(treatment))
  expect_identical(numerator_model(out), numerator_model(treatment))
  for (attribute in c("n_categories", "category_names", "focal_category")) {
    expect_identical(
      attr(out, attribute),
      attr(treatment, attribute),
      label = attribute
    )
  }
  expect_identical(joint_wt_meta(out), joint_wt_meta(treatment))
  expect_identical(stabilization_score(out), stabilization_score(treatment))
  expect_identical(is_stabilized(out), is_stabilized(treatment))
}

test_that("a continuous treatment keeps its exposure records in a censoring product", {
  for (stabilize in c(TRUE, FALSE)) {
    treatment <- cr_continuous_treatment(stabilize = stabilize)
    expect_identical(exposure_type(treatment), "continuous")
    expect_false(is.null(density_meta(treatment)))

    for (out in list(
      expect_silent(treatment * cr_cens1()),
      expect_silent(cr_cens1() * treatment)
    )) {
      expect_exposure_records(out, treatment)
      expect_identical(censoring_meta(out), censoring_meta(cr_cens1()))
      expect_identical(estimand(out), "ate, uncensored")
    }

    three <- expect_silent(cr_cens1() * treatment * cr_cens2())
    expect_exposure_records(three, treatment)
    expect_identical(censoring_meta(three)$intervals, 2L)
  }
})

test_that("a continuous treatment stabilized on a model keeps it in a censoring product", {
  d <- censoring_record_data
  withr::with_seed(20270101, {
    dose <- 1 + 0.5 * d$x + stats::rnorm(nrow(d))
  })
  mu <- stats::fitted(stats::lm(dose ~ d$x))
  numerator <- stats::lm(dose ~ 1)
  treatment <- muffle_variance_warning(
    wt_ate(mu, dose, exposure_type = "continuous", stabilize = numerator)
  )
  expect_false(is.null(numerator_model(treatment)))

  out <- expect_silent(cr_cens1(stabilize = TRUE) * treatment)
  expect_exposure_records(out, treatment)
})

test_that("a categorical treatment keeps its exposure records in a censoring product", {
  for (stabilize in c(TRUE, FALSE)) {
    treatment <- cr_categorical_treatment(stabilize = stabilize)
    expect_identical(exposure_type(treatment), "categorical")
    expect_identical(attr(treatment, "n_categories"), 3L)

    for (out in list(
      expect_silent(treatment * cr_cens1()),
      expect_silent(cr_cens1() * treatment)
    )) {
      expect_exposure_records(out, treatment)
      expect_identical(censoring_meta(out), censoring_meta(cr_cens1()))
    }

    three <- expect_silent(treatment * cr_cens1() * cr_cens2())
    expect_exposure_records(three, treatment)
  }

  att <- wt_att(
    cr_categorical_data$probs,
    cr_categorical_data$z,
    exposure_type = "categorical",
    .focal_level = "b"
  )
  out <- expect_silent(cr_cens1() * att)
  expect_exposure_records(out, att)
  expect_identical(estimand(out), "att, uncensored")
})

test_that("a categorical treatment stabilized on a model keeps it in a censoring product", {
  skip_if_not_installed("nnet")
  frame <- data.frame(z = cr_categorical_data$z, x = cr_categorical_data$x)
  numerator <- nnet::multinom(z ~ 1, data = frame, trace = FALSE)
  treatment <- cr_categorical_treatment(stabilize = numerator)
  expect_false(is.null(numerator_model(treatment)))

  out <- expect_silent(treatment * cr_cens1())
  expect_exposure_records(out, treatment)
})

test_that("a joint treatment keeps its joint record in a censoring product", {
  d <- censoring_record_data
  withr::with_seed(20270103, {
    p_e <- stats::plogis(-0.2 + 0.5 * d$a)
    e <- stats::rbinom(nrow(d), 1, p_e)
  })
  first <- cr_ate(stabilize = TRUE)
  second <- wt_ate(p_e, e, exposure_type = "binary", stabilize = TRUE)
  treatment <- wt_joint(first, second)
  expect_false(is.null(joint_wt_meta(treatment)))

  for (out in list(
    expect_silent(treatment * cr_cens1()),
    expect_silent(cr_cens1() * treatment),
    expect_silent(cr_cens1() * treatment * cr_cens2())
  )) {
    expect_exposure_records(out, treatment)
    expect_identical(estimand(out), "ate, uncensored")
    expect_false(is.null(censoring_meta(out)))
  }
})

test_that("weights with no estimand multiply censoring weights alike in every order", {
  d <- censoring_record_data
  plain <- psw(1 + d$x^2)
  expect_null(estimand(plain))
  stab <- cr_cens1(stabilize = TRUE)

  # With no estimand the weights name no treatment, so no operand stands for
  # the treatment and the general rules settle what the product records.
  for (pair in list(
    list(plain * cr_cens1(), cr_cens1() * plain),
    list(plain * stab, stab * plain)
  )) {
    expect_identical(attributes(pair[[1]]), attributes(pair[[2]]))
    expect_identical(exposure_type(pair[[1]]), "binary")
    expect_false(is_stabilized(pair[[1]]))
  }

  orders <- list(
    plain * cr_cens1() * cr_cens2(),
    cr_cens1() * plain * cr_cens2(),
    cr_cens1() * cr_cens2() * plain
  )
  for (out in orders[-1]) {
    expect_identical(attributes(out), attributes(orders[[1]]))
    expect_equal(vec_data(out), vec_data(orders[[1]]))
  }
  expect_identical(exposure_type(orders[[1]]), "binary")
  expect_identical(estimand(orders[[1]]), "uncensored")
  expect_identical(censoring_meta(orders[[1]])$intervals, 2L)
})

test_that("a binary treatment keeps its exposure type in a censoring product", {
  out <- expect_silent(cr_ate() * cr_cens1())
  expect_identical(exposure_type(out), "binary")
})

test_that("a factor missing for a unit neither interval censored stays missing", {
  d <- censoring_record_data
  pc2 <- d$pc2
  unknown <- which(d$c1 == 0 & d$c2 == 0)[[1]]
  pc2[unknown] <- NA
  out <- cr_cens1() * wt_cens(pc2, d$c2, exposure_type = "binary")
  expect_true(is.na(censoring_meta(out)$factor[[unknown]]))
})

# ---- the sampling-weight flag in censoring products ---------------------------

test_that("a censoring product is sampling-weighted when exactly one operand is", {
  d <- censoring_record_data
  sampled_ate <- cr_ate(.sampling_weights = d$s)
  sampled_cens <- cr_cens1(.sampling_weights = d$s)

  expect_true(is_sampling_weighted(sampled_ate * cr_cens1()))
  expect_true(is_sampling_weighted(cr_cens1() * sampled_ate))
  expect_true(is_sampling_weighted(cr_ate() * sampled_cens))

  expect_false(is_sampling_weighted(cr_ate() * cr_cens1()))
  expect_false(is_sampling_weighted(sampled_ate * sampled_cens))

  expect_true(is_sampling_weighted(sampled_ate * cr_cens1() * cr_cens2()))
  expect_true(is_sampling_weighted(cr_cens1() * cr_cens2() * sampled_ate))

  # Outside a censoring product the merged rule stands: one flagged operand
  # leaves the product unflagged.
  expect_false(is_sampling_weighted(sampled_ate * cr_ate()))

  # A flagged censoring product is refused by `wt_trunc()`, as other
  # sampling-weighted weights are.
  expect_error(
    wt_trunc(sampled_ate * cr_cens1()),
    class = "propensity_sampling_weights_unsupported_error"
  )
})

# ---- operations that keep or drop the record ---------------------------------

test_that("a constant multiple keeps the censoring record", {
  w <- cr_ate() * cr_cens1()
  meta <- censoring_meta(w)
  n <- length(w)

  expect_identical(censoring_meta(w * 2), meta)
  expect_identical(censoring_meta(2 * w), meta)
  expect_identical(censoring_meta(w / 2), meta)
  expect_identical(censoring_meta(w * rep(2, n)), meta)
  expect_identical(censoring_meta(w * 2L), meta)

  # A negation is a multiple by -1.
  expect_identical(censoring_meta(-w), meta)
})

test_that("every other operation drops the censoring record", {
  w <- cr_ate() * cr_cens1()
  other <- cr_ate(stabilize = TRUE)
  n <- length(w)

  expect_null(censoring_meta(w + 1))
  expect_null(censoring_meta(w - 1))
  expect_null(censoring_meta(w^2))
  expect_null(censoring_meta(2 / w))
  expect_null(censoring_meta(w * seq_len(n)))
  expect_null(censoring_meta(w + other))
  expect_null(censoring_meta(w - other))
  expect_null(censoring_meta(w / other))
  expect_null(censoring_meta(other / w))
  expect_null(censoring_meta(sqrt(w)))
})

test_that("[ re-indexes the censoring record", {
  d <- censoring_record_data
  w <- cr_ate() * cr_cens1()
  meta <- censoring_meta(w)

  for (i in list(c(5, 2, 9, 2), -1, d$x > 0, rev(seq_along(w)))) {
    loc <- seq_along(w)[i]
    sub <- w[i]
    sub_meta <- censoring_meta(sub)
    expect_identical(sub_meta$censored, meta$censored[loc])
    expect_identical(sub_meta$factor, meta$factor[loc])
    expect_identical(sub_meta$stabilized, meta$stabilized)
    expect_identical(sub_meta$intervals, meta$intervals)
  }

  expect_identical(censoring_meta(w[]), meta)
})

test_that("[ drops a censoring record that does not cover the weights", {
  w <- cr_ate() * cr_cens1()
  attr(w, "psw_censoring_meta")$censored <- c(TRUE, FALSE)
  attr(w, "psw_censoring_meta")$factor <- c(0, 1)
  expect_null(censoring_meta(w[1:3]))
})

test_that("an empty subset reports no censored units", {
  w <- cr_ate() * cr_cens1()
  empty <- w[0]
  expect_length(empty, 0)
  expect_false(any(grepl("^censoring:", capture.output(print(empty)))))
  expect_null(censoring_meta(c(empty, w)))
})

test_that("vec_slice() and c() drop the censoring record", {
  w <- cr_ate() * cr_cens1()

  expect_null(censoring_meta(vec_slice(w, 1:5)))
  expect_null(censoring_meta(vec_slice(w, seq_along(w))))
  expect_null(censoring_meta(c(w, w)))
  expect_null(censoring_meta(c(w[1:3], w[4:6])))

  # A single set of weights combined with nothing is handed back as it is.
  expect_identical(censoring_meta(c(w)), censoring_meta(w))
})

# ---- printing ---------------------------------------------------------------

test_that("printed weights report how many units were censored", {
  d <- censoring_record_data
  w <- cr_ate() * cr_cens1()
  line <- paste0(
    "censoring: ",
    sum(d$c1),
    " of ",
    nrow(d),
    " units censored (weight 0)"
  )

  expect_true(line %in% capture.output(print(w)))
  expect_false(
    any(grepl("^censoring:", capture.output(print(vec_slice(w, 1:5)))))
  )
  expect_false(any(grepl("^censoring:", capture.output(print(cr_ate())))))

  sub_line <- paste0(
    "censoring: ",
    sum(d$c1[1:10]),
    " of 10 units censored (weight 0)"
  )
  expect_true(sub_line %in% capture.output(print(w[1:10])))

  # A censored unit whose weight is missing is not reported as weighted 0.
  na_line <- "censoring: 3 of 5 units censored (2 with weight 0, 1 missing)"
  missing <- wt_cens(
    c(0.2, 0.3, NA, 0.4, 0.5),
    c(0, 1, 1, 1, 0),
    exposure_type = "binary"
  )
  expect_true(na_line %in% capture.output(print(missing)))

  # The truncation line is printed beside it.
  truncated <- wt_trunc(w, method = "wt", upper = 3)
  printed <- capture.output(print(truncated))
  expect_true(line %in% printed)
  expect_true(any(grepl("^truncation:", printed)))
})

# ---- truncation reads the record --------------------------------------------

test_that("record-based censored positions match the zero-based rule on unmodified weights", {
  w <- cr_ate() * cr_cens1()
  values <- vec_data(w)
  expect_identical(
    censoring_meta(w)$censored,
    !is.na(values) & values == 0
  )

  # The same weights without the record fall back to the zeros, and every
  # method bounds them the same way.
  bare <- vec_slice(w, seq_along(w))
  expect_null(censoring_meta(bare))
  for (method in c("adaptive", "pctl", "count", "wt")) {
    args <- switch(
      method,
      adaptive = list(),
      pctl = list(lower = 0.1, upper = 0.9),
      count = list(lower = 2, upper = 2),
      wt = list(lower = 1.2, upper = 3)
    )
    expect_identical(
      vec_data(do.call(wt_trunc, c(list(w, method = method), args))),
      vec_data(do.call(wt_trunc, c(list(bare, method = method), args))),
      info = method
    )
  }
})

test_that("wt_trunc() reads censored positions from the record", {
  d <- censoring_record_data
  w <- cr_cens1()
  # A label that names no censoring leaves the zeros unread, so only the record
  # says which units were censored.
  estimand(w) <- "custom"
  censored <- d$c1 == 1

  floored <- wt_trunc(w, method = "wt", lower = 1.2, upper = 3)
  expect_true(all(vec_data(floored)[censored] == 0))
  expect_false(
    any(which(censored) %in% attr(floored, "psw_trunc_meta")$truncated_idx)
  )

  kept <- vec_data(w)[!censored]
  pctl <- wt_trunc(w, method = "pctl", upper = 0.9)
  expect_equal(
    attr(pctl, "psw_trunc_meta")$upper_value,
    unname(stats::quantile(kept, 0.9))
  )
})

test_that("a record that does not cover the weights is not read", {
  w <- cr_cens1()
  values <- vec_data(w)
  attr(w, "psw_censoring_meta")$censored <- c(TRUE, FALSE)
  # The record no longer describes these weights, so the zeros decide, as they
  # do for weights with no record.
  floored <- wt_trunc(w, method = "wt", lower = 1.2, upper = 3)
  expect_true(all(vec_data(floored)[values == 0] == 0))
  expect_false(any(grepl("^censoring:", capture.output(print(w)))))
})

# ---- the adaptive bound over uncensored units --------------------------------

test_that("the adaptive bound counts the uncensored units only", {
  withr::local_seed(20261230)
  status <- c(rep(0, 1000), rep(1, 200))
  p <- stats::runif(length(status), 0.05, 0.5)
  w <- wt_cens(p, status, exposure_type = "binary")
  bound <- sqrt(1000) * log(1000) / 5
  expect_identical(round(bound, 1), 43.7)

  out <- wt_trunc(w)
  expect_equal(attr(out, "psw_trunc_meta")$upper_value, bound)

  # Treatment weights times the censoring weights count the same units.
  a <- stats::rbinom(length(status), 1, 0.5)
  product <- wt_ate(rep(0.5, length(status)), a, exposure_type = "binary") * w
  expect_equal(
    attr(wt_trunc(product), "psw_trunc_meta")$upper_value,
    bound
  )

  # Without the record, the zeros of weights labeled as censoring weights are
  # read as the censored units.
  bare <- vec_slice(w, seq_along(w))
  expect_null(censoring_meta(bare))
  expect_equal(attr(wt_trunc(bare), "psw_trunc_meta")$upper_value, bound)

  # A plain vector records no censoring, so every weight present counts.
  plain <- wt_trunc(vec_data(w))
  expect_equal(
    attr(plain, "psw_trunc_meta")$upper_value,
    sqrt(1200) * log(1200) / 5
  )

  # The percentile bound reads the uncensored units, as before.
  pctl <- wt_trunc(w, method = "pctl", upper = 0.9)
  expect_equal(
    attr(pctl, "psw_trunc_meta")$upper_value,
    unname(stats::quantile(vec_data(w)[status == 0], 0.9))
  )
})

test_that("the adaptive refusal counts uncensored weights when units are censored", {
  w <- wt_cens(c(0.2, 0.3, 0.4, 0.5), c(0, 1, 1, 1), exposure_type = "binary")
  expect_snapshot(error = TRUE, wt_trunc(w))
  expect_error(wt_trunc(w), class = "propensity_range_error")
  expect_snapshot(error = TRUE, wt_trunc(w, method = "pctl", upper = 0.9))
})

test_that("the count refusals count uncensored weights when units are censored", {
  w <- wt_cens(
    c(0.2, 0.3, 0.4, 0.5, 0.25),
    c(0, 0, 1, 1, 1),
    exposure_type = "binary"
  )
  expect_snapshot(error = TRUE, wt_trunc(w, method = "count", upper = 2))
  expect_snapshot(
    error = TRUE,
    wt_trunc(w, method = "count", lower = 1, upper = 1)
  )
})

test_that("the adaptive bound leaves out missing weights as well as censored ones", {
  status <- c(0, 0, 0, 0, 0, 0, 0, 0, 1, 1, NA)
  p <- c(0.2, 0.3, 0.1, 0.4, 0.25, 0.35, NA, 0.15, 0.3, 0.2, 0.1)
  w <- wt_cens(p, status, exposure_type = "binary")
  # Seven uncensored units have a weight; one has none and one has no
  # indicator.
  expect_equal(
    attr(wt_trunc(w), "psw_trunc_meta")$upper_value,
    sqrt(7) * log(7) / 5
  )
})
