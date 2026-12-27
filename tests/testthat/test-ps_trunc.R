test_that("ps_trunc() - PS method uses fixed bounds", {
  set.seed(123)
  ps <- c(0.01, 0.1, 0.3, 0.8, 0.95)
  out <- ps_trunc(ps, method = "ps", lower = 0.2, upper = 0.8)

  expect_s3_class(out, "ps_trunc")
  out_data <- as.numeric(out)

  # Values <0.2 => 0.2, >0.8 => 0.8
  expect_equal(out_data[1], 0.2) # was 0.01
  expect_equal(out_data[2], 0.2) # was 0.1
  expect_equal(out_data[3], 0.3) # stays 0.3
  expect_equal(out_data[4], 0.8) # stays 0.8
  expect_equal(out_data[5], 0.8) # was 0.95 => truncated
})

test_that("ps_trunc() - pctl method uses quantiles", {
  set.seed(1)
  n <- 50
  ps <- plogis(rnorm(n, 0, 1.2))

  # default [0.05, 0.95]
  out1 <- ps_trunc(ps, method = "pctl")
  meta1 <- ps_trunc_meta(out1)
  expect_equal(meta1$lower_pctl, 0.05)
  expect_equal(meta1$upper_pctl, 0.95)
  out1_data <- as.numeric(out1)

  # Check boundary
  q_l <- quantile(ps, probs = 0.05)
  q_u <- quantile(ps, probs = 0.95)
  expect_true(all(out1_data >= q_l - 1e-8))
  expect_true(all(out1_data <= q_u + 1e-8))

  # custom [0.2, 0.8]
  out2 <- ps_trunc(ps, method = "pctl", lower = 0.2, upper = 0.8)
  meta2 <- ps_trunc_meta(out2)
  expect_equal(meta2$lower_pctl, 0.2)
  expect_equal(meta2$upper_pctl, 0.8)
  out2_data <- as.numeric(out2)
  q_l2 <- quantile(ps, probs = 0.2)
  q_u2 <- quantile(ps, probs = 0.8)

  # Everything below q_l2 => replaced with q_l2
  expect_true(all(out2_data >= q_l2 - 1e-8))
  expect_true(all(out2_data <= q_u2 + 1e-8))
})

test_that("ps_trunc() - cr method uses min(ps_treat)/max(ps_untrt)", {
  set.seed(2)
  n <- 30
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.4 * x))
  fit <- glm(z ~ x, family = binomial)
  ps <- predict(fit, type = "response")

  out_cr <- ps_trunc(ps, .exposure = z, method = "cr", .focal_level = 1)
  expect_s3_class(out_cr, "ps_trunc")

  meta_cr <- ps_trunc_meta(out_cr)
  ps_treat <- ps[z == 1]
  ps_untrt <- ps[z == 0]
  cr_lower <- min(ps_treat)
  cr_upper <- max(ps_untrt)
  expect_equal(meta_cr$lower_bound, cr_lower)
  expect_equal(meta_cr$upper_bound, cr_upper)

  # check bounding
  out_data <- as.numeric(out_cr)
  expect_true(all(out_data >= cr_lower - 1e-8))
  expect_true(all(out_data <= cr_upper + 1e-8))
})

test_that("ps_trunc() errors on invalid usage or .exposure", {
  skip_on_cran()
  # if method="cr" but no .exposure => error
  expect_propensity_error(
    ps_trunc(runif(10), method = "cr")
  )

  # if .exposure not 0/1 => error
  expect_propensity_error(
    ps_trunc(runif(5), .exposure = 1:5, method = "cr")
  )

  # if lower >= upper => error for method="ps"
  expect_propensity_error(
    ps_trunc(runif(5), method = "ps", lower = 0.8, upper = 0.3)
  )
})

test_that("Truncation workflow yields truncated psw with no refit logic", {
  set.seed(888)
  n <- 10
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.4 * x))

  # 1) Fit logistic model
  fit <- glm(z ~ x, family = binomial)
  ps <- predict(fit, type = "response")

  # 2) Truncate (winsorize) the PS
  truncated_ps <- ps_trunc(ps, method = "ps", lower = 0.2, upper = 0.8)
  expect_s3_class(truncated_ps, "ps_trunc")

  # 3) Compute ATE weights
  w_ate <- wt_ate(
    truncated_ps,
    .exposure = z,
    exposure_type = "binary",
    .focal_level = 1
  )
  expect_s3_class(w_ate, "psw")

  # 4) Verify truncated, not trimmed, not refit, estimand
  expect_true(is_ps_truncated(w_ate))
  expect_false(is_ps_trimmed(w_ate))
  expect_false(is_refit(w_ate))
  expect_match(estimand(w_ate), "; truncated$")
})

test_that("is_ps_truncated.default() -> FALSE, is_ps_truncated.ps_trunc() -> TRUE", {
  # 1) A plain numeric => default => FALSE
  expect_false(is_ps_truncated(runif(5)))

  # 2) A simple ps_trunc object => is_ps_truncated(...) => TRUE
  # Create via new_ps_trunc()
  my_trunc <- new_ps_trunc(
    x = c(0.2, 0.6, 0.8),
    meta = list(method = "ps", lower_bound = 0.2, upper_bound = 0.8)
  )
  expect_true(is_ps_truncated(my_trunc))
})

test_that("Arithmetic on ps_trunc returns numeric", {
  obj <- new_ps_trunc(
    x = c(0.2, 0.7, 0.9),
    meta = list(method = "ps", lower_bound = 0.2, upper_bound = 0.8)
  )

  # Arithmetic operations should return numeric
  expect_type(obj + 1, "double")
  expect_type(1 + obj, "double")
  expect_type(obj * 2, "double")
  expect_type(1 / obj, "double")

  # Verify values are correct
  expect_equal(obj + 1, c(1.2, 1.7, 1.9))
  expect_equal(1 / obj, c(5, 10 / 7, 10 / 9))

  # Combining two ps_trunc also returns numeric
  obj2 <- new_ps_trunc(
    x = c(0.1, 0.1, 0.3),
    meta = list(method = "ps", lower_bound = 0.1, upper_bound = 0.5)
  )
  expect_type(obj * obj2, "double")
  expect_equal(obj * obj2, c(0.02, 0.07, 0.27))
})

test_that("Combining & casting ps_trunc => correct ptype2, cast behavior", {
  obj <- new_ps_trunc(
    x = c(0.2, 0.6, 0.8),
    meta = list(method = "ps", lower_bound = 0.2, upper_bound = 0.8)
  )
  # 1) Combining two ps_trunc => error
  obj2 <- new_ps_trunc(
    x = c(0.4, 0.5, 0.7),
    meta = list(method = "ps", lower_bound = 0.3, upper_bound = 0.8)
  )

  # 3) Casting ps_trunc -> double => numeric data
  out_cast <- vctrs::vec_cast(obj, double())
  expect_type(out_cast, "double")
  expect_identical(out_cast, c(0.2, 0.6, 0.8))

  # 4) Casting double -> ps_trunc => the truncation of the target
  new_vals <- runif(3)
  out_ps_trunc <- vctrs::vec_cast(new_vals, to = obj)
  expect_s3_class(out_ps_trunc, "ps_trunc")
  meta_new <- ps_trunc_meta(out_ps_trunc)
  expect_equal(meta_new$method, "ps")
  expect_equal(meta_new$lower_bound, 0.2)
  expect_equal(meta_new$upper_bound, 0.8)
})

test_that("wt_atm.numeric calls atm_binary() for binary .exposure, returns psw", {
  set.seed(101)
  n <- 8
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.3 * x))

  # A numeric PS
  ps <- plogis(0.4 * x)

  # 1) Binary .exposure => calls atm_binary() => returns psw
  out_atm <- wt_atm.numeric(
    .propensity = ps,
    .exposure = z,
    exposure_type = "binary",
    .focal_level = 1
  )
  # Check it's a psw object with estimand "atm"
  expect_s3_class(out_atm, "psw")
  expect_equal(estimand(out_atm), "atm")
})

test_that("atm_binary() logic with transform_.exposure_binary() is triggered", {
  # atm_binary => pmin(ps, 1-ps) / (.exposure*ps + (1-.exposure)*(1-ps))
  ps_vec <- c(0.2, 0.8, 0.5)
  z_vec <- c(0, 1, 1)

  w <- atm_binary(
    .propensity = ps_vec,
    .exposure = z_vec,
    .focal_level = 1
  )
  # Just check dimension, no error
  expect_length(w, 3)

  # If .exposure isn't 0/1 or has different factor levels, transform_.exposure_binary
  # is tested. We'll do a quick check with factor( c("C","T","T") )
  w2 <- atm_binary(
    .propensity = ps_vec,
    .exposure = factor(c("C", "T", "T")),
    .focal_level = "T",
    .reference_level = "C"
  )
  expect_length(w2, 3)
})

test_that("wt_ato.numeric calls ato_binary() for binary .exposure, returns psw", {
  set.seed(202)
  n <- 6
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.6 * x))
  ps <- plogis(0.3 * x)

  # 1) Binary => calls ato_binary => returns psw
  out_ato <- wt_ato.numeric(
    .propensity = ps,
    .exposure = z,
    exposure_type = "binary",
    .focal_level = 1
  )
  expect_s3_class(out_ato, "psw")
  expect_equal(estimand(out_ato), "ato")
})

test_that("ato_binary() logic is triggered for p=0.3", {
  # (1 - p)*.exposure + p*(1-.exposure)
  ps_vec <- c(0.1, 0.9, 0.5)
  z_vec <- c(0, 1, 1)

  w <- ato_binary(
    .propensity = ps_vec,
    .exposure = z_vec,
    .focal_level = 1
  )
  expect_length(w, 3)
  # Just check no error, correct length
})

test_that("wt_atm.ps_trunc synergy with truncated object yields truncated psw", {
  set.seed(303)
  n <- 6
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.2 * x))

  ps <- plogis(0.7 * x)
  # Make a truncated object (like bounding ps in [0.2,0.8])
  trunc_obj <- ps_trunc(ps, method = "ps", lower = 0.2, upper = 0.8)

  # Now call wt_atm() on ps_trunc => dispatches wt_atm.ps_trunc()
  w_atm <- wt_atm(
    trunc_obj,
    .exposure = z,
    exposure_type = "binary",
    .focal_level = 1
  )
  expect_s3_class(w_atm, "psw")
  # Estimand => "atm; truncated"
  expect_match(estimand(w_atm), "atm; truncated")
  # truncated=TRUE
  expect_true(is_ps_truncated(w_atm))
})

test_that("wt_ato.ps_trunc synergy with truncated object yields truncated psw", {
  set.seed(404)
  n <- 7
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.1 * x))
  ps <- plogis(0.5 * x)

  # bounding p in [0.1, 0.9], e.g.
  trunc_obj <- ps_trunc(ps, method = "ps", lower = 0.1, upper = 0.9)
  w_ato <- wt_ato(
    trunc_obj,
    .exposure = z,
    exposure_type = "binary",
    .focal_level = 1
  )

  expect_s3_class(w_ato, "psw")
  expect_match(estimand(w_ato), "ato; truncated")
  expect_true(is_ps_truncated(w_ato))
})

test_that("is_unit_truncated.ps_trunc returns expected row-level booleans", {
  set.seed(101)
  ps_vec <- c(0.1, 0.2, 0.5, 0.85, 0.95)

  # Truncate outside [0.2, 0.8]
  truncated_obj <- ps_trunc(
    ps_vec,
    method = "ps",
    lower = 0.2,
    upper = 0.8
  )

  expect_s3_class(truncated_obj, "ps_trunc")

  row_trunc <- is_unit_truncated(truncated_obj)
  expect_type(row_trunc, "logical")
  expect_length(row_trunc, length(ps_vec))

  truncated_data <- as.numeric(truncated_obj)
  expect_equal(which(row_trunc), c(1, 4, 5))
  expect_equal(truncated_data, c(0.2, 0.2, 0.5, 0.8, 0.8))
})

test_that("ps_trunc objects can convert to character", {
  ps <- c(0.01, 0.1, 0.3, 0.8, 0.95)
  out <- as.character(ps_trunc(ps, method = "ps", lower = 0.2, upper = 0.8))
  expect_type(out, "character")
})

test_that("ps_trunc works with summarize(mean = mean(ps))", {
  skip_if_not_installed("dplyr")
  library(dplyr, warn.conflicts = FALSE)

  set.seed(200)
  n <- 600
  x <- rnorm(n)
  z <- rbinom(n, size = 1, prob = plogis(x + rnorm(n)))
  fit <- glm(z ~ x, family = binomial)

  ps <- predict(fit, type = "response") |>
    ps_trunc(method = "ps", lower = 0.3, upper = 0.7)

  # A grouped summary slices the column once per group, and each slice holds
  # scores the truncation record was not written for, so the record is dropped
  # from the slices without comment. The summary itself reads values rather
  # than positions.
  out <- expect_silent(
    tibble(x, z, ps) |>
      group_by(truncated = is_unit_truncated(ps)) |>
      summarize(mean = mean(ps), .groups = "drop")
  )

  expect_s3_class(out, "tbl_df")
  expect_named(out, c("truncated", "mean"))
  expect_type(out$mean, "double")
})

test_that("ps_trunc vec_ptype_full output matches expected format", {
  set.seed(123)
  ps <- runif(20, 0.05, 0.95)

  # Create ps_trunc with some values truncated
  ps_trunc_obj <- ps_trunc(ps, method = "ps", lower = 0.2, upper = 0.8)

  # Test the vec_ptype_full output - should show bounds and method
  expect_equal(
    vctrs::vec_ptype_full(ps_trunc_obj),
    "ps_trunc{[0.2,0.8], method=ps}"
  )

  # Test with different bounds
  ps_trunc_narrow <- ps_trunc(ps, method = "ps", lower = 0.4, upper = 0.6)
  expect_equal(
    vctrs::vec_ptype_full(ps_trunc_narrow),
    "ps_trunc{[0.4,0.6], method=ps}"
  )

  # Test with very wide bounds (no actual truncation)
  ps_trunc_wide <- ps_trunc(ps, method = "ps", lower = 0.01, upper = 0.99)
  expect_equal(
    vctrs::vec_ptype_full(ps_trunc_wide),
    "ps_trunc{[0.01,0.99], method=ps}"
  )
})

# A bound the method reads off the scores is a score, and carries every digit
# the score it came from was worked out to. The line a truncated vector is
# printed under reports the bound to a few significant digits instead.

test_that("vec_ptype_full() rounds a bound read off the scores", {
  set.seed(123)
  ps <- runif(20, 0.05, 0.95)

  truncated <- ps_trunc(ps, method = "pctl", lower = 0.05, upper = 0.95)
  meta <- ps_trunc_meta(truncated)

  # The quantiles the bounds came from, to the digits they were worked out to.
  expect_equal(unname(meta$lower_bound), 0.09084348598727956)
  expect_equal(unname(meta$upper_bound), 0.9091581205616238)

  expect_identical(
    vctrs::vec_ptype_full(truncated),
    "ps_trunc{[0.0908,0.909], method=pctl}"
  )
})

test_that("ps_trunc index tracking works when combining objects", {
  set.seed(456)
  ps1 <- runif(10, 0.05, 0.95)
  ps2 <- runif(10, 0.05, 0.95)

  # Create ps_trunc objects with same parameters
  ps_trunc1 <- ps_trunc(ps1, method = "ps", lower = 0.2, upper = 0.8)
  ps_trunc2 <- ps_trunc(ps2, method = "ps", lower = 0.2, upper = 0.8)

  # Combine the objects
  combined <- c(ps_trunc1, ps_trunc2)

  # Should be a ps_trunc object holding every value in order
  expect_s3_class(combined, "ps_trunc")
  expect_equal(length(combined), 20)
  expect_equal(
    vec_data(combined),
    c(vec_data(ps_trunc1), vec_data(ps_trunc2))
  )

  # Concatenation appends one set of observations to another, so the positions
  # either record names would describe units from the other input.
  combined_meta <- ps_trunc_meta(combined)
  expect_null(combined_meta$truncated_idx)
  expect_equal(combined_meta$method, "ps")
  expect_error(
    is_unit_truncated(combined),
    class = "propensity_missing_meta_error"
  )
})

test_that("ps_trunc warns when combining objects with different parameters", {
  skip_on_cran()
  ps1 <- runif(10, 0.05, 0.95)
  ps2 <- runif(10, 0.05, 0.95)

  # Create ps_trunc objects with different parameters
  ps_trunc1 <- ps_trunc(ps1, method = "ps", lower = 0.2, upper = 0.8)
  ps_trunc2 <- ps_trunc(ps2, method = "ps", lower = 0.3, upper = 0.7)

  # Should warn and return numeric
  combined <- expect_propensity_warning(c(ps_trunc1, ps_trunc2))

  expect_type(combined, "double")
  expect_false(inherits(combined, "ps_trunc"))
})

test_that("ps_trunc index tracking works with subsetting and combining", {
  set.seed(789)
  ps <- runif(20, 0.05, 0.95)

  # Create ps_trunc object
  ps_trunc_obj <- ps_trunc(ps, method = "ps", lower = 0.3, upper = 0.7)
  meta <- ps_trunc_meta(ps_trunc_obj)

  # Subset the object
  subset1 <- ps_trunc_obj[1:10]
  subset2 <- ps_trunc_obj[11:20]

  # Recombine
  recombined <- c(subset1, subset2)

  # Should maintain ps_trunc class
  expect_s3_class(recombined, "ps_trunc")

  # Each half kept a record written for itself, and the recombination has none:
  # the halves were subset with a subscript in hand and appended without one.
  expect_equal(
    length(ps_trunc_meta(subset1)$truncated_idx) +
      length(ps_trunc_meta(subset2)$truncated_idx),
    length(meta$truncated_idx)
  )
  expect_null(ps_trunc_meta(recombined)$truncated_idx)

  # Check that truncated values are preserved at correct positions
  recombined_data <- vec_data(recombined)
  original_data <- vec_data(ps_trunc_obj)

  # Find which values were at the bounds
  lower_bound <- meta$lower_bound
  upper_bound <- meta$upper_bound
  original_at_bounds <- which(
    original_data == lower_bound | original_data == upper_bound
  )
  recombined_at_bounds <- which(
    recombined_data == lower_bound | recombined_data == upper_bound
  )

  expect_equal(recombined_at_bounds, original_at_bounds)
})

test_that("ps_trunc handles multiple combines correctly", {
  skip_on_cran()
  set.seed(321)

  # Create three ps_trunc objects
  ps1 <- runif(5, 0.05, 0.95)
  ps2 <- runif(5, 0.05, 0.95)
  ps3 <- runif(5, 0.05, 0.95)

  ps_trunc1 <- ps_trunc(ps1, method = "ps", lower = 0.25, upper = 0.75)
  ps_trunc2 <- ps_trunc(ps2, method = "ps", lower = 0.25, upper = 0.75)
  ps_trunc3 <- ps_trunc(ps3, method = "ps", lower = 0.25, upper = 0.75)

  # Combine all three
  combined <- c(ps_trunc1, ps_trunc2, ps_trunc3)

  # Should maintain ps_trunc class and every value
  expect_s3_class(combined, "ps_trunc")
  expect_equal(length(combined), 15)
  expect_equal(
    vec_data(combined),
    c(vec_data(ps_trunc1), vec_data(ps_trunc2), vec_data(ps_trunc3))
  )

  # Folding three inputs together drops the record just as folding two does.
  expect_null(ps_trunc_meta(combined)$truncated_idx)
  expect_error(
    is_unit_truncated(combined),
    class = "propensity_missing_meta_error"
  )
})

# Truncation record integrity ----------------------------------------------

# The record a `ps_trunc` carries names positions among the observations it was
# written for. An operation that changes how many observations there are is not
# handed the subscript, so it cannot re-index the record onto the result and
# drops it rather than leave positions describing units they were never about.

trunc_record_fixture <- function() {
  # Position 1 is pinned up to the lower bound. Position 4 already sits on the
  # upper bound and was left alone, so bound equality does not mark a unit.
  ps_trunc(
    c(0.05, 0.3, 0.5, 0.9, 0.6),
    method = "ps",
    lower = 0.1,
    upper = 0.9
  )
}

test_that("ps_trunc() records how many observations its positions describe", {
  meta <- ps_trunc_meta(trunc_record_fixture())

  expect_equal(meta$truncated_idx, 1L)
  expect_equal(meta$n_obs, 5L)
})

test_that("slicing a ps_trunc shorter drops the truncation record silently", {
  skip_on_cran()
  x <- trunc_record_fixture()

  sliced <- expect_silent(vec_slice(x, 2:3))

  expect_s3_class(sliced, "ps_trunc")
  expect_equal(as.numeric(sliced), c(0.3, 0.5))

  meta <- ps_trunc_meta(sliced)
  expect_null(meta$truncated_idx)
  expect_null(meta$n_obs)

  # Nothing that is not indexed by observation is touched by the drop.
  expect_equal(meta$method, "ps")
  expect_equal(meta$lower_bound, 0.1)
  expect_equal(meta$upper_bound, 0.9)
  expect_true(is_ps_truncated(sliced))

  expect_error(
    is_unit_truncated(sliced),
    class = "propensity_missing_meta_error"
  )
})

test_that("filtering a ps_trunc column drops the truncation record silently", {
  skip_on_cran()
  skip_if_not_installed("dplyr")

  df <- data.frame(id = 1:5)
  df$ps <- trunc_record_fixture()

  filtered <- expect_silent(dplyr::filter(df, id %in% 2:3))

  expect_s3_class(filtered$ps, "ps_trunc")
  expect_equal(as.numeric(filtered$ps), c(0.3, 0.5))
  expect_null(ps_trunc_meta(filtered$ps)$truncated_idx)
  expect_error(
    is_unit_truncated(filtered$ps),
    class = "propensity_missing_meta_error"
  )
})

test_that("a whole ps_trunc keeps its truncation record through `[` and `[<-`", {
  x <- trunc_record_fixture()
  meta <- ps_trunc_meta(x)
  truncated_units <- c(TRUE, FALSE, FALSE, FALSE, FALSE)

  # A slice is handed no subscript, so even one that leaves every unit in place
  # cannot vouch for the positions.
  whole <- expect_silent(vec_slice(x, seq_along(x)))
  expect_positions_dropped(ps_trunc_meta(whole), meta)
  expect_error(
    is_unit_truncated(whole),
    class = "propensity_missing_meta_error"
  )

  empty_subscript <- expect_silent(x[])
  expect_identical(ps_trunc_meta(empty_subscript), meta)

  expect_silent({
    x[2] <- 0.4
  })
  expect_identical(ps_trunc_meta(x), meta)
  expect_identical(is_unit_truncated(x), truncated_units)
})

test_that("a zero-length ps_trunc slice keeps the record and answers nothing", {
  x <- trunc_record_fixture()

  proto <- expect_silent(vec_ptype(x))
  expect_length(proto, 0)
  expect_identical(ps_trunc_meta(proto), ps_trunc_meta(x))

  expect_identical(is_unit_truncated(proto), logical(0))
  expect_identical(is_unit_truncated(x[integer(0)]), logical(0))
})

test_that("a truncation record that no longer covers the scores refuses to answer", {
  x <- trunc_record_fixture()
  expect_silent({
    x[7] <- 0.5
  })

  expect_length(x, 7)
  expect_identical(ps_trunc_meta(x), ps_trunc_meta(trunc_record_fixture()))
  expect_true(is_ps_truncated(x))
  expect_error(
    is_unit_truncated(x),
    class = "propensity_missing_meta_error"
  )
})

test_that("combining ps_trunc objects drops the truncation record", {
  skip_on_cran()
  x <- trunc_record_fixture()

  combined <- expect_silent(c(x, x))
  expect_s3_class(combined, "ps_trunc")
  expect_length(combined, 10)
  expect_equal(as.numeric(combined), rep(as.numeric(x), 2))

  meta <- ps_trunc_meta(combined)
  expect_null(meta$truncated_idx)
  expect_null(meta$n_obs)
  expect_equal(meta$method, "ps")

  expect_true(is_ps_truncated(combined))
  expect_error(
    is_unit_truncated(combined),
    class = "propensity_missing_meta_error"
  )
})

test_that("combining ps_trunc objects does not read truncated units off the bounds", {
  skip_on_cran()
  # Position 4 holds a score that arrived equal to the upper bound and was left
  # alone. Reading membership back from bound equality would report it, and the
  # copy of it in the second half, as units this package winsorized.
  x <- trunc_record_fixture()
  expect_identical(
    is_unit_truncated(x),
    c(TRUE, FALSE, FALSE, FALSE, FALSE)
  )

  combined <- expect_silent(c(x, x))
  expect_null(ps_trunc_meta(combined)$truncated_idx)
  expect_error(
    is_unit_truncated(combined),
    class = "propensity_missing_meta_error"
  )
})

test_that("casting to ps_trunc records positions and a length", {
  x <- trunc_record_fixture()

  empty <- vec_cast(double(), to = x)
  expect_s3_class(empty, "ps_trunc")
  expect_true("truncated_idx" %in% names(ps_trunc_meta(empty)))
  expect_equal(ps_trunc_meta(empty)$truncated_idx, integer(0))
  expect_equal(ps_trunc_meta(empty)$n_obs, 0L)

  values <- vec_cast(c(0.3, 0.4), to = x)
  expect_s3_class(values, "ps_trunc")
  expect_equal(ps_trunc_meta(values)$truncated_idx, integer(0))
  expect_equal(ps_trunc_meta(values)$n_obs, 2L)
  expect_identical(is_unit_truncated(values), c(FALSE, FALSE))

  from_integer <- vec_cast(c(0L, 1L), to = x)
  expect_equal(ps_trunc_meta(from_integer)$truncated_idx, integer(0))
  expect_equal(ps_trunc_meta(from_integer)$n_obs, 2L)
})

test_that("a ps_trunc reordered through vctrs drops the record's positions", {
  skip_on_cran()
  # The coverage check counts observations and so sees nothing in a
  # reordering. No subscript reaches the restore, so the positions are dropped
  # rather than left naming where the observations used to be.
  x <- trunc_record_fixture()

  reordered <- expect_silent(vec_slice(x, 5:1))
  expect_equal(as.numeric(reordered), c(0.6, 0.9, 0.5, 0.3, 0.1))
  expect_positions_dropped(ps_trunc_meta(reordered), ps_trunc_meta(x))
  expect_error(
    is_unit_truncated(reordered),
    class = "propensity_missing_meta_error"
  )

  # `[` is handed the subscript and re-indexes, so the same reordering through
  # `[` reports the unit that holds that position.
  expect_identical(
    is_unit_truncated(x[5:1]),
    c(FALSE, FALSE, FALSE, FALSE, TRUE)
  )
})

# An exposure with dimensions reaches the same coding the weight functions use,
# where its cells were read in storage order rather than one value per
# observation.

test_that("ps_trunc refuses an exposure with dimensions", {
  ps <- c(0.2, 0.4, 0.6, 0.8)
  dimensioned <- matrix(c(1, 0, 1, 0), nrow = 2, ncol = 2)

  expect_error(
    ps_trunc(ps, method = "cr", .exposure = dimensioned),
    class = "propensity_binary_transform_error"
  )
})

test_that("ps_trunc refuses a focal level the exposure never takes", {
  skip_on_cran()
  ps <- c(0.2, 0.4, 0.6, 0.8)
  exposure <- c("a", "b", "a", "b")

  # A focal level nobody holds leaves every unit in the reference group, so the
  # bounds are computed over a split the caller did not ask for.
  expect_error(
    ps_trunc(
      ps,
      method = "cr",
      .exposure = exposure,
      .focal_level = "absent"
    ),
    class = "propensity_focal_level_error"
  )
})

test_that("ps_trunc names `.exposure` when the common range method requires one", {
  skip_on_cran()
  ps <- c(0.2, 0.4, 0.6, 0.8)

  # Without an exposure the common range method reaches the binary transform
  # with nothing to transform, and the caller is told that the exposure could
  # not be converted rather than that it was never supplied.
  cnd <- rlang::catch_cnd(ps_trunc(ps, method = "cr"), classes = "error")
  expect_s3_class(cnd, "propensity_missing_arg_error")
  expect_match(conditionMessage(cnd), "`.exposure`", fixed = TRUE)

  expect_propensity_error(ps_trunc(ps, method = "cr"))
})

# Missing values ------------------------------------------------------------

# Truncation keeps every unit, so a propensity score that arrives missing stays
# missing and is not one this package pinned to a bound. The methods that read
# their bounds off the scores read them off the scores they have.

test_that("ps_trunc() passes a score that arrived missing through unmarked", {
  # Regression guard: this is what the fixed-bound method already does, and the
  # policy the other methods are being brought to.
  truncated <- ps_trunc(
    c(0.2, 0.5, NA, 0.7),
    method = "ps",
    lower = 0.3,
    upper = 0.6
  )
  meta <- ps_trunc_meta(truncated)

  expect_equal(as.numeric(truncated), c(0.3, 0.5, NA, 0.6))
  expect_equal(meta$truncated_idx, c(1, 4))
  expect_equal(meta$n_obs, 4)
  expect_equal(is_unit_truncated(truncated), c(TRUE, FALSE, FALSE, TRUE))
})

test_that("ps_trunc() takes its percentile bounds from the complete scores", {
  ps <- c(0.05, 0.2, 0.5, NA, 0.7, 0.95)

  # `quantile()` refuses a missing value unless it is told to drop it, so the
  # percentile method is an error on any sample with one.
  with_na <- ps_trunc(ps, method = "pctl", lower = 0.2, upper = 0.8)
  without_na <- ps_trunc(ps[-4], method = "pctl", lower = 0.2, upper = 0.8)
  meta <- ps_trunc_meta(with_na)

  expect_equal(meta$lower_bound, ps_trunc_meta(without_na)$lower_bound)
  expect_equal(meta$upper_bound, ps_trunc_meta(without_na)$upper_bound)
  expect_equal(as.numeric(with_na)[-4], as.numeric(without_na))
  expect_true(is.na(as.numeric(with_na)[4]))
  expect_equal(meta$truncated_idx, c(1, 6))
  expect_false(is_unit_truncated(with_na)[4])
})

test_that("ps_trunc() takes its common range from the complete scores", {
  skip_on_cran()
  ps <- c(0.05, 0.2, 0.5, NA, 0.7, 0.95)
  z <- c(0, 0, 1, 1, 1, 0)

  # One missing score in the focal group makes the lower bound missing, and no
  # score compares below a missing bound, so nothing is pinned there.
  with_na <- ps_trunc(ps, method = "cr", .exposure = z, .focal_level = 1)
  without_na <- ps_trunc(
    ps[-4],
    method = "cr",
    .exposure = z[-4],
    .focal_level = 1
  )
  meta <- ps_trunc_meta(with_na)

  expect_equal(meta$lower_bound, ps_trunc_meta(without_na)$lower_bound)
  expect_equal(meta$upper_bound, ps_trunc_meta(without_na)$upper_bound)
  expect_equal(as.numeric(with_na)[-4], as.numeric(without_na))
  expect_true(is.na(as.numeric(with_na)[4]))
  expect_equal(meta$truncated_idx, c(1, 2))
  expect_false(is_unit_truncated(with_na)[4])
})

test_that("ps_trunc() refuses an exposure with missing values", {
  skip_on_cran()
  ps <- c(0.1, 0.2, 0.6, 0.7, 0.8, 0.9)
  z <- c(0, 0, 0, 1, 1, NA)
  z_factor <- factor(c("a", "a", "a", "b", "b", NA))

  # The common range is bounded by the extremes of each group, both of which
  # are missing once a unit belongs to neither. Nothing compares as outside a
  # missing bound, so every score is returned untouched and the object reports
  # bounds it never applied.
  cr_numeric <- rlang::catch_cnd(
    ps_trunc(ps, method = "cr", .exposure = z, .focal_level = 1),
    classes = "condition"
  )
  expect_s3_class(cr_numeric, "error")
  expect_s3_class(cr_numeric, "propensity_error")

  cr_factor <- rlang::catch_cnd(
    ps_trunc(ps, method = "cr", .exposure = z_factor, .focal_level = "b"),
    classes = "condition"
  )
  expect_s3_class(cr_factor, "error")
  expect_s3_class(cr_factor, "propensity_error")

  expect_propensity_error(
    ps_trunc(ps, method = "cr", .exposure = z, .focal_level = 1)
  )
})

# Bounds validation ---------------------------------------------------------

test_that("ps_trunc() requires lower below upper for the pctl method", {
  skip_on_cran()
  ps <- c(0.2, 0.4, 0.6, 0.8)

  # Bounds the wrong way around cross, and every score is then pinned to the
  # bound on the far side of the other one. Method "ps" already refuses this
  # and the percentile method owes the same refusal.
  cnd <- rlang::catch_cnd(
    ps_trunc(ps, method = "pctl", lower = 0.95, upper = 0.05),
    classes = "condition"
  )
  expect_s3_class(cnd, "error")
  expect_s3_class(cnd, "propensity_range_error")

  expect_propensity_error(
    ps_trunc(ps, method = "pctl", lower = 0.95, upper = 0.05)
  )
})

test_that("ps_trunc() refuses percentile bounds outside the unit interval", {
  skip_on_cran()
  ps <- c(0.2, 0.4, 0.6, 0.8)

  # For the percentile method the bounds are probabilities. `quantile()`
  # refuses one outside [0, 1] in a bare error naming `probs`, an argument
  # `ps_trunc()` does not have.
  low <- rlang::catch_cnd(
    ps_trunc(ps, method = "pctl", lower = -0.1),
    classes = "condition"
  )
  expect_s3_class(low, "error")
  expect_s3_class(low, "propensity_error")

  high <- rlang::catch_cnd(
    ps_trunc(ps, method = "pctl", upper = 1.5),
    classes = "condition"
  )
  expect_s3_class(high, "error")
  expect_s3_class(high, "propensity_error")

  expect_propensity_error(ps_trunc(ps, method = "pctl", lower = -0.1))
})

test_that("ps_trunc() refuses a bound that is missing", {
  skip_on_cran()
  ps <- c(0.2, 0.4, 0.6, 0.8)

  # A missing bound answers neither `TRUE` nor `FALSE` in the comparison that
  # decides which scores to pin, so the rule comes out as a bare base error
  # about a missing value rather than as an answer.
  fixed <- rlang::catch_cnd(
    ps_trunc(ps, method = "ps", lower = NA),
    classes = "condition"
  )
  expect_s3_class(fixed, "error")
  expect_s3_class(fixed, "propensity_error")

  pctl <- rlang::catch_cnd(
    ps_trunc(ps, method = "pctl", upper = NA),
    classes = "condition"
  )
  expect_s3_class(pctl, "error")
  expect_s3_class(pctl, "propensity_error")

  expect_propensity_error(ps_trunc(ps, method = "ps", lower = NA))
})

test_that("ps_trunc() refuses a common range the exposure groups do not share", {
  skip_on_cran()
  ps <- c(0.1, 0.2, 0.6, 0.7, 0.8, 0.9)
  z <- c(0, 0, 0, 1, 1, 1)

  # The lowest score among the exposed, 0.7, is above the highest among the
  # unexposed, 0.6, so the common range is empty. Every score is pinned to a
  # bound on the far side of the other one, which reports a common range where
  # the groups have none.
  cnd <- rlang::catch_cnd(
    ps_trunc(ps, method = "cr", .exposure = z, .focal_level = 1),
    classes = "condition"
  )
  expect_s3_class(cnd, "error")
  expect_s3_class(cnd, "propensity_error")
  expect_match(conditionMessage(cnd), "overlap")

  expect_propensity_error(
    ps_trunc(ps, method = "cr", .exposure = z, .focal_level = 1)
  )
})

test_that("ps_trunc() reports the crossed bounds at a readable precision", {
  skip_on_cran()
  ps <- c(0.1234567891, 0.2, 0.6, 0.7654321987, 0.8, 0.9)
  z <- c(0, 0, 0, 1, 1, 1)

  # The bounds are propensity scores read off the data, so they arrive at full
  # double precision and a message that interpolates them raw reads as noise.
  cnd <- rlang::catch_cnd(
    ps_trunc(ps, method = "cr", .exposure = z, .focal_level = 1),
    classes = "error"
  )
  msg <- conditionMessage(cnd)

  expect_match(msg, "0.765", fixed = TRUE)
  expect_no_match(msg, "0.7654321987", fixed = TRUE)
})

test_that("ps_trunc() keeps every score within the common range it records", {
  # Regression guard: where the groups do overlap, the bounds are a range and
  # every returned score lies inside it.
  truncated <- ps_trunc(
    c(0.1, 0.3, 0.6, 0.2, 0.5, 0.9),
    method = "cr",
    .exposure = c(0, 0, 0, 1, 1, 1),
    .focal_level = 1
  )
  meta <- ps_trunc_meta(truncated)

  expect_lt(meta$lower_bound, meta$upper_bound)
  expect_true(all(as.numeric(truncated) >= meta$lower_bound))
  expect_true(all(as.numeric(truncated) <= meta$upper_bound))
})

# Combining truncated propensity scores --------------------------------------

# Two `ps_trunc` objects are combined through the prototype they share. The
# prototype stands for the truncation that produced them, so it carries the
# method and the bounds that method settled on. A bound read off the scores
# cannot be worked out again from a prototype that holds none, so it is carried
# across rather than recomputed. The prototype describes no observations, so it
# names no positions and the combined result has no record.

trunc_combine_fixture <- function() {
  set.seed(4)
  n <- 40
  x <- rnorm(n, sd = 2)

  list(
    ps = plogis(x),
    exposure = rbinom(n, 1, plogis(x))
  )
}

test_that("combining ps_trunc objects keeps the bounds given to the truncation", {
  fixture <- trunc_combine_fixture()
  truncated <- ps_trunc(fixture$ps, method = "ps", lower = 0.1, upper = 0.9)

  combined <- expect_silent(c(truncated[1:20], truncated[21:40]))
  meta <- ps_trunc_meta(combined)

  expect_s3_class(combined, "ps_trunc")
  expect_length(combined, 40)
  expect_equal(as.numeric(combined), as.numeric(truncated))
  expect_equal(meta$method, "ps")
  expect_equal(meta$lower_bound, 0.1)
  expect_equal(meta$upper_bound, 0.9)
  expect_null(meta$truncated_idx)
  expect_null(meta$n_obs)
})

test_that("combining pctl ps_trunc objects keeps the bounds the truncation found", {
  skip_on_cran()
  fixture <- trunc_combine_fixture()
  truncated <- ps_trunc(fixture$ps, method = "pctl")
  original <- ps_trunc_meta(truncated)

  # The bounds come from the scores, and a prototype holds none, so a prototype
  # that works them out again reports missing bounds. Read back as the bounds
  # the truncation used, they no longer describe the scores being combined.
  combined <- expect_silent(c(truncated[1:20], truncated[21:40]))
  meta <- ps_trunc_meta(combined)

  expect_s3_class(combined, "ps_trunc")
  expect_length(combined, 40)
  expect_equal(as.numeric(combined), as.numeric(truncated))
  expect_equal(meta$method, "pctl")
  expect_equal(meta$lower_pctl, 0.05)
  expect_equal(meta$upper_pctl, 0.95)
  expect_false(is.na(meta$lower_bound))
  expect_false(is.na(meta$upper_bound))
  expect_equal(meta$lower_bound, original$lower_bound)
  expect_equal(meta$upper_bound, original$upper_bound)
  expect_null(meta$truncated_idx)
  expect_null(meta$n_obs)
})

test_that("combining cr ps_trunc objects keeps the common range", {
  fixture <- trunc_combine_fixture()
  truncated <- ps_trunc(
    fixture$ps,
    method = "cr",
    .exposure = fixture$exposure
  )
  original <- ps_trunc_meta(truncated)

  # The common range is defined against the exposure, which a prototype built by
  # truncating again would have to be handed and is not.
  combined <- expect_silent(c(truncated[1:20], truncated[21:40]))
  meta <- ps_trunc_meta(combined)

  expect_s3_class(combined, "ps_trunc")
  expect_length(combined, 40)
  expect_equal(as.numeric(combined), as.numeric(truncated))
  expect_equal(meta$method, "cr")
  expect_equal(meta$lower_bound, original$lower_bound)
  expect_equal(meta$upper_bound, original$upper_bound)
  expect_null(meta$truncated_idx)
  expect_null(meta$n_obs)
})

test_that("casting a double to a ps_trunc keeps the truncation of the target", {
  to <- ps_trunc(
    c(0.05, 0.3, 0.5, 0.95),
    method = "ps",
    lower = 0.1,
    upper = 0.9
  )

  # A cast returns the values it was given in the type it was given, and the
  # bounds are part of that type.
  out <- vec_cast(c(0.3, 0.4), to = to)
  meta <- ps_trunc_meta(out)

  expect_s3_class(out, "ps_trunc")
  expect_equal(as.numeric(out), c(0.3, 0.4))
  expect_equal(meta$method, "ps")
  expect_equal(meta$lower_bound, 0.1)
  expect_equal(meta$upper_bound, 0.9)
  expect_equal(meta$truncated_idx, integer(0))
  expect_equal(meta$n_obs, 2L)
})

# A score from a class that records no truncation is cast to a `ps_trunc`
# unbounded: the record names the whole unit interval and no pinned unit.
expect_unbounded_trunc_record <- function(x, n) {
  expect_identical(
    ps_trunc_meta(x),
    list(
      method = "ps",
      lower_bound = 0,
      upper_bound = 1,
      truncated_idx = integer(0),
      n_obs = n
    )
  )
}

cast_fixture_ps <- c(0.05, 0.15, 0.3, 0.45, 0.6, 0.72, 0.85, 0.95, 0.4, 0.55)

test_that("assigning a trimmed score into a ps_trunc keeps its record", {
  trimmed <- ps_trim(cast_fixture_ps, lower = 0.1, upper = 0.9)
  truncated <- ps_trunc(cast_fixture_ps, lower = 0.1, upper = 0.9)

  x <- truncated
  x[2] <- trimmed[2]
  expect_s3_class(x, "ps_trunc")
  expect_equal(vctrs::vec_data(x), vctrs::vec_data(truncated))
  expect_identical(ps_trunc_meta(x), ps_trunc_meta(truncated))

  # vctrs' assignment reaches the same restore a slice does, so it keeps the
  # values and drops the positions.
  assigned <- vctrs::vec_assign(truncated, 2, trimmed[2])
  expect_equal(vctrs::vec_data(assigned), vctrs::vec_data(x))
  expect_positions_dropped(ps_trunc_meta(assigned), ps_trunc_meta(truncated))
})

test_that("casting a ps_trim to a ps_trunc records no bound", {
  trimmed <- ps_trim(cast_fixture_ps, lower = 0.1, upper = 0.9)
  truncated <- ps_trunc(cast_fixture_ps, lower = 0.1, upper = 0.9)

  out <- vctrs::vec_cast(trimmed, truncated)
  expect_s3_class(out, "ps_trunc")
  expect_identical(vctrs::vec_data(out), vctrs::vec_data(trimmed))
  expect_unbounded_trunc_record(out, 10L)

  # A score that arrived missing passes through as well.
  with_missing <- ps_trim(c(cast_fixture_ps, NA), lower = 0.1, upper = 0.9)
  out <- vctrs::vec_cast(with_missing, truncated)
  expect_identical(vctrs::vec_data(out), vctrs::vec_data(with_missing))
  expect_unbounded_trunc_record(out, 11L)
})

test_that("casting a psw to a ps_trunc records no bound", {
  skip_on_cran()
  truncated <- ps_trunc(cast_fixture_ps, lower = 0.1, upper = 0.9)
  w <- psw(c(0.2, 0.5, 0.7), estimand = "ate")

  out <- vctrs::vec_cast(w, truncated)
  expect_s3_class(out, "ps_trunc")
  expect_identical(vctrs::vec_data(out), c(0.2, 0.5, 0.7))
  expect_unbounded_trunc_record(out, 3L)

  # Weights outside the unit interval are not propensity scores.
  expect_error(
    vctrs::vec_cast(psw(c(2, 3), estimand = "ate"), truncated),
    class = "propensity_range_error"
  )
})

test_that("combining a ps_trunc with an integer keeps the propensity scores", {
  skip_on_cran()
  x <- ps_trunc(c(0.2, 0.5, 0.85), method = "ps", lower = 0.1, upper = 0.9)

  # Propensity scores lie strictly between 0 and 1, so a combination that meets
  # an integer in the integers is every score rounded away.
  combined <- expect_propensity_warning(vec_c(x, 1L))

  expect_type(combined, "double")
  expect_equal(combined, c(0.2, 0.5, 0.85, 1))
})

test_that("casting a ps_trunc to integer refuses rather than rounds", {
  skip_on_cran()
  x <- ps_trunc(c(0.2, 0.5, 0.85), method = "ps", lower = 0.1, upper = 0.9)

  expect_error(
    vec_cast(x, integer()),
    class = "vctrs_error_cast_lossy"
  )
})

# Choosing a column from a data frame of propensity scores -------------------

# Predictions from a binary model arrive as a column per level, and truncation
# works on one column. The convention is the second column of a pair, which is
# the probability of the second level in the layout these predictions come in,
# and the only column otherwise. The caller did not make that choice, so it is
# announced rather than left to be inferred from the result.

trunc_frame_fixture <- function() {
  set.seed(2)
  n <- 40
  x <- rnorm(n)
  p <- plogis(x)

  list(
    ps = data.frame(.pred_0 = 1 - p, .pred_1 = p),
    exposure = rbinom(n, 1, p)
  )
}

test_that("ps_trunc() names the column it took from a data frame of two", {
  skip_on_cran()
  withr::local_options(propensity.quiet = FALSE)
  fixture <- trunc_frame_fixture()

  messages <- testthat::capture_messages(
    ps_trunc(
      fixture$ps,
      .exposure = fixture$exposure,
      method = "ps",
      lower = 0.3,
      upper = 0.7
    )
  )

  naming <- messages[grepl(".pred_1", messages, fixed = TRUE)]
  expect_length(naming, 1)
  expect_false(any(grepl(".pred_0", messages, fixed = TRUE)))
})

test_that("ps_trunc() names the only column of a one column data frame", {
  skip_on_cran()
  withr::local_options(propensity.quiet = FALSE)
  fixture <- trunc_frame_fixture()
  one_column <- fixture$ps[, ".pred_1", drop = FALSE]

  messages <- testthat::capture_messages(
    ps_trunc(one_column, method = "ps", lower = 0.3, upper = 0.7)
  )

  expect_length(messages, 1)
  expect_true(grepl(".pred_1", messages, fixed = TRUE))
})

test_that("ps_trunc() announces no column when the messages are quieted", {
  withr::local_options(propensity.quiet = TRUE)
  fixture <- trunc_frame_fixture()

  expect_silent(
    ps_trunc(
      fixture$ps,
      .exposure = fixture$exposure,
      method = "ps",
      lower = 0.3,
      upper = 0.7
    )
  )
})

test_that("the column ps_trunc() announces is named in a full sentence", {
  skip_on_cran()
  withr::local_options(propensity.quiet = FALSE)
  fixture <- trunc_frame_fixture()

  expect_snapshot(
    truncated <- ps_trunc(fixture$ps, method = "ps", lower = 0.3, upper = 0.7)
  )
})

test_that("ps_trunc() takes the second column of a data frame of two", {
  fixture <- trunc_frame_fixture()

  from_frame <- ps_trunc(fixture$ps, method = "ps", lower = 0.3, upper = 0.7)
  from_second <- ps_trunc(
    fixture$ps[[2]],
    method = "ps",
    lower = 0.3,
    upper = 0.7
  )
  from_first <- ps_trunc(
    fixture$ps[[1]],
    method = "ps",
    lower = 0.3,
    upper = 0.7
  )

  expect_gt(length(ps_trunc_meta(from_second)$truncated_idx), 0)
  expect_equal(as.numeric(from_frame), as.numeric(from_second))
  expect_equal(
    ps_trunc_meta(from_frame)$truncated_idx,
    ps_trunc_meta(from_second)$truncated_idx
  )
  expect_false(identical(as.numeric(from_frame), as.numeric(from_first)))
})

# What a cast between truncated vectors owes its target ----------------------

# A cast returns the values it was handed in the type it was handed, and a
# `ps_trunc`'s type is the whole description of the truncation: the method, the
# bounds it pinned scores to, and the percentiles those bounds were read off
# at. Two objects that disagree on any of that are not each other's type, so
# the cast has no result to give and refuses, which is the comparison
# `vec_ptype2()` already makes when it refuses to find a common type. A cast
# that compares less than the combine does hands `x` back describing itself
# under the target's name.

test_that("casting between ps_trunc objects bounded at different percentiles refuses", {
  skip_on_cran()
  # The bounds are half of what the record says; the other half is the
  # percentile they were read off at, which is what tells a reader where they
  # came from. Two truncations that reached the same bounds from different
  # percentiles are described differently, and the combine says so.
  x <- ps_trunc(
    c(0.1, 0.2, 0.5, 0.8, 0.9),
    method = "pctl",
    lower = 0.2,
    upper = 0.8
  )

  to_meta <- ps_trunc_meta(x)
  to_meta$lower_pctl <- 0.25
  to <- new_ps_trunc(vec_data(x), meta = to_meta)

  expect_identical(
    ps_trunc_meta(x)$lower_bound,
    ps_trunc_meta(to)$lower_bound
  )
  expect_warning(
    vec_ptype2(x, to),
    class = "propensity_coercion_warning"
  )
  expect_identical(suppressWarnings(vec_ptype2(x, to)), double())

  # A `ps_trunc` is printed with its bounds but not the percentiles they came
  # from, so the two types render identically and the refusal names what
  # disagrees, as the combine does.
  expect_identical(vec_ptype_full(x), vec_ptype_full(to))
  expect_error(
    vec_cast(x, to = to),
    regexp = "different truncation parameters",
    class = "vctrs_error_incompatible_type"
  )
})

test_that("casting between ps_trunc objects describing the same truncation succeeds", {
  # The positional half of the record describes the values arriving rather than
  # the type they arrive in, so two objects truncated the same way are each
  # other's type however many units either one pinned.
  x <- ps_trunc(
    c(0.05, 0.2, 0.5, 0.8, 0.95),
    method = "ps",
    lower = 0.1,
    upper = 0.9
  )
  to <- ps_trunc(
    c(0.15, 0.25, 0.55, 0.85),
    method = "ps",
    lower = 0.1,
    upper = 0.9
  )

  out <- expect_silent(vec_cast(x, to = to))

  expect_s3_class(out, "ps_trunc")
  expect_equal(as.numeric(out), as.numeric(x))
  expect_equal(ps_trunc_meta(out)$lower_bound, 0.1)
  expect_equal(ps_trunc_meta(out)$upper_bound, 0.9)
})

# Naming the propensity scores `.propensity` ----------------------------------

# The weight functions read the propensity scores from `.propensity` and these
# read them from `ps`, so a call written against one is refused by the other in
# both directions. The tests below pin the scores under the new name, the
# deprecated shim that keeps the old name working for a release, and the
# refusal to read both names at once. The positional pin comes first: whatever
# else the rename moves, it must not move what a call that names nothing
# returns.

trunc_rename_scores <- function() {
  c(0.05, 0.15, 0.35, 0.5, 0.65, 0.85, 0.95)
}

trunc_rename_positional <- function() {
  ps_trunc(trunc_rename_scores(), method = "ps", lower = 0.2, upper = 0.8)
}

# A categorical propensity score matrix whose rows sum to 1, small enough that
# the bounded cells can be read off it.
trunc_rename_matrix <- function() {
  m <- rbind(
    c(0.70, 0.20, 0.10),
    c(0.20, 0.60, 0.20),
    c(0.10, 0.30, 0.60),
    c(0.50, 0.30, 0.20),
    c(0.30, 0.40, 0.30),
    c(0.25, 0.35, 0.40)
  )
  colnames(m) <- c("a", "b", "c")
  m
}

trunc_rename_exposure <- function() {
  factor(c("a", "b", "c", "a", "b", "c"), levels = c("a", "b", "c"))
}

test_that("ps_trunc() bounds a positional vector of scores at the cutoffs", {
  out <- trunc_rename_positional()

  expect_s3_class(out, "ps_trunc")
  expect_equal(as.numeric(out), c(0.2, 0.2, 0.35, 0.5, 0.65, 0.8, 0.8))

  meta <- ps_trunc_meta(out)
  expect_equal(meta$method, "ps")
  expect_equal(meta$lower_bound, 0.2)
  expect_equal(meta$upper_bound, 0.8)
  expect_equal(meta$truncated_idx, c(1L, 2L, 6L, 7L))
  expect_equal(meta$n_obs, 7L)
})

test_that("ps_trunc() reads the propensity scores from .propensity", {
  expect_equal(
    ps_trunc(
      .propensity = trunc_rename_scores(),
      method = "ps",
      lower = 0.2,
      upper = 0.8
    ),
    trunc_rename_positional()
  )
})

test_that("ps_trunc() deprecates the propensity scores under ps", {
  with_always_deprecated({
    expect_warning(
      ps_trunc(
        ps = trunc_rename_scores(),
        method = "ps",
        lower = 0.2,
        upper = 0.8
      ),
      class = "lifecycle_warning_deprecated"
    )
  })

  # The old name still has to reach the same bounding, not merely warn. The
  # deprecation is pinned above, so it is silenced here rather than repeated.
  withr::local_options(lifecycle_verbosity = "quiet")
  expect_equal(
    ps_trunc(
      ps = trunc_rename_scores(),
      method = "ps",
      lower = 0.2,
      upper = 0.8
    ),
    trunc_rename_positional()
  )
})

test_that("ps_trunc() refuses the propensity scores under both names", {
  skip_on_cran()
  withr::local_options(lifecycle_verbosity = "quiet")

  # The condition subclass is the shim's to choose; what this pins is that the
  # refusal is one of the package's own errors and that it names both spellings,
  # so the caller can see which one to drop.
  err <- expect_error(
    ps_trunc(
      .propensity = trunc_rename_scores(),
      ps = trunc_rename_scores(),
      method = "ps",
      lower = 0.2,
      upper = 0.8
    ),
    class = "propensity_error"
  )

  msg <- conditionMessage(err)
  expect_match(msg, "`.propensity`", fixed = TRUE)
  expect_match(msg, "`ps`", fixed = TRUE)
})

test_that("ps_trunc() dispatches on a matrix supplied as .propensity", {
  out <- ps_trunc(
    .propensity = trunc_rename_matrix(),
    .exposure = trunc_rename_exposure(),
    method = "ps",
    lower = 0.15
  )

  expect_s3_class(out, c("ps_trunc_matrix", "ps_trunc", "matrix"))
  expect_equal(
    out,
    ps_trunc(
      trunc_rename_matrix(),
      .exposure = trunc_rename_exposure(),
      method = "ps",
      lower = 0.15
    )
  )
})

test_that("ps_trunc() dispatches on a data frame supplied as .propensity", {
  out <- ps_trunc(
    .propensity = as.data.frame(trunc_rename_matrix()),
    .exposure = trunc_rename_exposure(),
    method = "ps",
    lower = 0.15
  )

  expect_s3_class(out, c("ps_trunc_matrix", "ps_trunc", "matrix"))
  expect_equal(
    out,
    ps_trunc(
      as.data.frame(trunc_rename_matrix()),
      .exposure = trunc_rename_exposure(),
      method = "ps",
      lower = 0.15
    )
  )
})

test_that("ps_trunc() names .propensity in the out-of-range error", {
  skip_on_cran()
  err <- expect_error(
    ps_trunc(.propensity = c(-1, 0.5), method = "ps", lower = 0.2, upper = 0.8),
    class = "propensity_range_error"
  )

  msg <- conditionMessage(err)
  expect_match(msg, "`.propensity`", fixed = TRUE)
  expect_false(grepl("`ps`", msg, fixed = TRUE))
})

# Bounds, groups, and the record they leave -----------------------------------

test_that("ps_trunc() names the propensity scores it was not given", {
  skip_on_cran()
  err <- expect_error(ps_trunc(), class = "propensity_missing_arg_error")
  expect_match(conditionMessage(err), "`.propensity`", fixed = TRUE)
})

test_that("ps_trunc() refuses a common range read off no scores", {
  skip_on_cran()
  scores <- c(NA, NA, 0.4, 0.55, 0.7)

  # The lower bound is the lowest score among the focal units. Over no scores
  # `min()` returns `Inf` under a base R warning, and the bounds then cross,
  # which is reported as distributions that do not overlap rather than as a
  # group with no scores to read a bound off.
  expect_no_warning(
    expect_error(
      ps_trunc(scores, method = "cr", .exposure = c(1, 1, 0, 0, 0)),
      class = "propensity_no_data_error"
    )
  )

  # The upper bound is the highest score among the reference units, and
  # `max()` returns `-Inf` over none of them.
  expect_no_warning(
    expect_error(
      ps_trunc(scores, method = "cr", .exposure = c(0, 0, 1, 1, 1)),
      class = "propensity_no_data_error"
    )
  )
})

test_that("ps_trunc() records the percentile bounds without their quantile names", {
  set.seed(12)
  truncated <- ps_trunc(runif(40, 0.02, 0.98), method = "pctl")
  meta <- ps_trunc_meta(truncated)

  # `quantile()` names its result for the probability it was asked for, which
  # says nothing about the bound and reappears wherever the bound is printed or
  # compared.
  expect_null(names(meta$lower_bound))
  expect_null(names(meta$upper_bound))
})

test_that("the truncation record names each unit once", {
  # The record is built from the units pinned to the lower bound and those
  # pinned to the upper one, so it holds each position once and in order
  # whatever the method read its bounds off.
  set.seed(13)
  scores <- runif(40, 0.02, 0.98)
  exposure <- rbinom(40, 1, scores)

  truncations <- list(
    ps_trunc(scores, method = "ps", lower = 0.2, upper = 0.8),
    ps_trunc(scores, method = "pctl", lower = 0.1, upper = 0.9),
    ps_trunc(scores, method = "cr", .exposure = exposure)
  )

  for (truncated in truncations) {
    idx <- ps_trunc_meta(truncated)$truncated_idx
    expect_equal(anyDuplicated(idx), 0L)
    expect_equal(idx, sort(idx))
  }
})

# The binary route names ps_trunc, whichever method answered -----------------

# `ps_trunc.data.frame` reaches the vector method by a plain call rather than by
# dispatch, so a condition the vector method raises reports the frame it was
# raised from, which is a method no caller wrote. The same condition on a bare
# vector names `ps_trunc()`, because dispatch reports the generic. The scores a
# caller holds in one column of a data frame are the scores they would have
# passed as a vector, so the two routes owe the same report.

trunc_binary_frame_fixture <- function() {
  list(
    scores = data.frame(.pred_1 = c(0.15, 0.4, 0.6, 0.85)),
    out_of_range = data.frame(.pred_1 = c(0, 0.5, 1)),
    exposure = c(0, 1, 0, 1)
  )
}

test_that("a refusal on the binary data frame route names ps_trunc", {
  skip_on_cran()
  fixture <- trunc_binary_frame_fixture()

  # The scores themselves.
  expect_identical(
    condition_call_name(ps_trunc(fixture$out_of_range, method = "ps")),
    "ps_trunc"
  )

  # The method asked for.
  expect_identical(
    condition_call_name(ps_trunc(fixture$scores, method = "bogus")),
    "ps_trunc"
  )

  # The bounds the method was handed.
  expect_identical(
    condition_call_name(
      ps_trunc(fixture$scores, method = "ps", lower = 0.9, upper = 0.1)
    ),
    "ps_trunc"
  )

  # The percentiles the bounds are read off at.
  expect_identical(
    condition_call_name(
      ps_trunc(fixture$scores, method = "pctl", lower = 1.5, upper = 0.95)
    ),
    "ps_trunc"
  )

  # The level the binary coding is read against.
  expect_identical(
    condition_call_name(
      ps_trunc(fixture$scores, method = "ps", .focal_level = c(0, 1))
    ),
    "ps_trunc"
  )

  # The exposure a common range cannot be worked out without.
  expect_identical(
    condition_call_name(ps_trunc(fixture$scores, method = "cr")),
    "ps_trunc"
  )
})

test_that("a refusal on the numeric route still names ps_trunc", {
  skip_on_cran()
  fixture <- trunc_binary_frame_fixture()
  scores <- fixture$scores[[1]]

  # Dispatch reports the generic without being handed a frame, so the vector
  # route already names `ps_trunc()`. Threading a frame through the data frame
  # route has no business moving that.
  expect_identical(
    condition_call_name(ps_trunc(fixture$out_of_range[[1]], method = "ps")),
    "ps_trunc"
  )
  expect_identical(
    condition_call_name(ps_trunc(scores, method = "bogus")),
    "ps_trunc"
  )
  expect_identical(
    condition_call_name(
      ps_trunc(scores, method = "ps", lower = 0.9, upper = 0.1)
    ),
    "ps_trunc"
  )
  expect_identical(
    condition_call_name(
      ps_trunc(scores, method = "pctl", lower = 1.5, upper = 0.95)
    ),
    "ps_trunc"
  )
  expect_identical(
    condition_call_name(
      ps_trunc(scores, method = "ps", .focal_level = c(0, 1))
    ),
    "ps_trunc"
  )
  expect_identical(
    condition_call_name(ps_trunc(scores, method = "cr")),
    "ps_trunc"
  )
})

test_that("ps_trunc refuses a call argument on the binary route", {
  skip_on_cran()
  fixture <- trunc_binary_frame_fixture()

  # The generic passes its dots to its methods, so the frame the binary path
  # reports against is reachable from user code, and a value the condition
  # system cannot read as one is refused where it arrives rather than left to
  # turn the next guard that fires into a report of rlang's internals.
  expect_error(
    ps_trunc(fixture$scores[[1]], method = "ps", call = "bogus"),
    class = "propensity_call_arg_error"
  )
  expect_identical(
    condition_call_name(
      ps_trunc(fixture$scores[[1]], method = "ps", call = "bogus")
    ),
    "ps_trunc"
  )

  # The data frame method reads the value before it hands the frame on, so it
  # is the one the refusal names.
  expect_error(
    ps_trunc(fixture$scores, method = "ps", call = "bogus"),
    class = "propensity_call_arg_error"
  )
  expect_identical(
    condition_call_name(
      ps_trunc(fixture$scores, method = "ps", call = "bogus")
    ),
    "ps_trunc"
  )
})

# ---- fitted-model methods ---------------------------------------------------

# `ps_trunc()` reads a fitted propensity score model the way the weight
# functions read one: the scores come off the fit, and the exposure comes off it
# too for the methods that need one, unless the caller names an exposure of
# their own. Each test below holds the model route to the route the same scores
# take when they are extracted by hand.

trunc_model_data <- local({
  set.seed(20250930)

  n <- 300
  x1 <- rnorm(n)
  x2 <- rnorm(n)

  odds_b <- exp(0.9 * x1 - 0.5 * x2)
  odds_c <- exp(-0.7 * x1 + 0.8 * x2)
  total <- 1 + odds_b + odds_c
  p_b <- odds_b / total
  p_c <- odds_c / total
  u <- runif(n)

  data.frame(
    x1 = x1,
    x2 = x2,
    trt = factor(ifelse(u < p_b, "b", ifelse(u < p_b + p_c, "c", "a"))),
    z = rbinom(n, 1, plogis(1.6 * x1 - 0.9 * x2)),
    a2 = factor(ifelse(
      runif(n) < plogis(1.2 * x1 - 0.6 * x2),
      "control",
      "treated"
    ))
  )
})

trunc_binary_fit <- function() {
  glm(z ~ x1 + x2, data = trunc_model_data, family = binomial())
}

trunc_categorical_fit <- function() {
  nnet::multinom(trt ~ x1 + x2, data = trunc_model_data, trace = FALSE)
}

trunc_two_level_fit <- function() {
  nnet::multinom(a2 ~ x1 + x2, data = trunc_model_data, trace = FALSE)
}

# Values, shape, class, and record together: a model route that agreed on the
# bounded scores but described the truncation differently would still be a
# different truncation.
expect_same_trunc <- function(from_model, oracle) {
  testthat::expect_equal(
    as.numeric(from_model),
    as.numeric(oracle),
    tolerance = 1e-12
  )
  testthat::expect_identical(dim(from_model), dim(oracle))
  testthat::expect_identical(dimnames(from_model), dimnames(oracle))
  testthat::expect_identical(class(from_model), class(oracle))
  testthat::expect_identical(ps_trunc_meta(from_model), ps_trunc_meta(oracle))
}

test_that("ps_trunc() bounds the scores a binomial fit reports", {
  fit <- trunc_binary_fit()
  scores <- predict(fit, type = "response")

  expect_same_trunc(
    ps_trunc(fit, method = "ps"),
    ps_trunc(scores, method = "ps")
  )
  expect_same_trunc(
    ps_trunc(fit, method = "pctl"),
    ps_trunc(scores, method = "pctl")
  )
})

test_that("ps_trunc() reads the exposure off a fit for the method that needs one", {
  skip_on_cran()
  fit <- trunc_binary_fit()
  scores <- predict(fit, type = "response")

  expect_same_trunc(
    ps_trunc(fit, method = "cr"),
    ps_trunc(scores, method = "cr", .exposure = trunc_model_data$z)
  )
})

test_that("an explicit .exposure wins over the one a fit carries in ps_trunc()", {
  fit <- trunc_binary_fit()
  scores <- predict(fit, type = "response")
  reordered <- rev(trunc_model_data$z)

  expect_same_trunc(
    ps_trunc(fit, method = "cr", .exposure = reordered),
    ps_trunc(scores, method = "cr", .exposure = reordered)
  )
  expect_false(isTRUE(all.equal(
    as.numeric(ps_trunc(fit, method = "cr", .exposure = reordered)),
    as.numeric(ps_trunc(fit, method = "cr"))
  )))
})

test_that("ps_trunc() bounds the probabilities a multinomial fit reports", {
  skip_if_not_installed("nnet")

  fit <- trunc_categorical_fit()
  probs <- fitted(fit)
  trt <- trunc_model_data$trt

  expect_same_trunc(
    ps_trunc(fit, method = "ps"),
    ps_trunc(probs, method = "ps", .exposure = trt)
  )
  expect_same_trunc(
    ps_trunc(fit, method = "pctl"),
    ps_trunc(probs, method = "pctl", .exposure = trt)
  )
})

test_that("ps_trunc() matches a multinomial fit's columns to the exposure given", {
  skip_on_cran()
  skip_if_not_installed("nnet")

  fit <- trunc_categorical_fit()
  reordered <- relevel(trunc_model_data$trt, "c")
  expect_false(identical(levels(reordered), fit$lev))

  expect_same_trunc(
    ps_trunc(fit, method = "ps", .exposure = reordered),
    ps_trunc(fitted(fit), method = "ps", .exposure = reordered)
  )
  expect_identical(
    colnames(ps_trunc(fit, method = "ps", .exposure = reordered)),
    levels(reordered)
  )
})

test_that("ps_trunc() reads a two-level multinomial fit on the binary path", {
  skip_on_cran()
  skip_if_not_installed("nnet")

  fit <- trunc_two_level_fit()
  scores <- as.numeric(fitted(fit))

  expect_same_trunc(
    ps_trunc(fit, method = "ps"),
    ps_trunc(scores, method = "ps")
  )
  expect_same_trunc(
    ps_trunc(fit, method = "cr"),
    ps_trunc(scores, method = "cr", .exposure = trunc_model_data$a2)
  )
})

test_that("ps_trunc() refuses a fit it cannot read propensity scores from", {
  skip_on_cran()
  expect_error(
    ps_trunc(structure(list(), class = "not_a_model"), method = "ps"),
    class = "propensity_method_error"
  )
})

test_that("ps_trunc() names the class of a fit it has no reading for", {
  skip_on_cran()
  expect_propensity_error(
    ps_trunc(structure(list(), class = "not_a_model"), method = "ps")
  )
})

test_that("ps_trunc() refuses a model of a dose and names the routes that work", {
  skip_on_cran()
  set.seed(31)
  n <- 60
  x <- rnorm(n)
  dose <- 0.5 * x + rnorm(n)
  dose_data <- data.frame(dose = dose, x = x)

  # A linear model and a gaussian glm both fit conditional means rather than
  # probabilities, so there is no propensity score to bound. The refusal is the
  # same for both, and it points at trimming the dose model on the density
  # scale or bounding the weights built from it.
  fits <- list(
    lm = lm(dose ~ x, data = dose_data),
    gaussian = glm(dose ~ x, data = dose_data, family = gaussian())
  )

  for (kind in names(fits)) {
    cnd <- expect_error(
      ps_trunc(fits[[kind]], method = "ps"),
      class = "propensity_model_family_error",
      info = kind
    )
    message <- gsub("[[:space:]]+", " ", conditionMessage(cnd))
    expect_match(message, "ps_trim(method = \"density\")", fixed = TRUE)
    expect_match(message, "wt_trunc()", fixed = TRUE)
  }

  expect_propensity_error(ps_trunc(fits$lm, method = "ps"))
  expect_propensity_error(ps_trunc(fits$gaussian, method = "ps"))
})

test_that("ps_trunc() refuses a robust linear model of a dose", {
  skip_on_cran()
  skip_if_not_installed("MASS")

  set.seed(33)
  n <- 60
  x <- rnorm(n)
  dose <- 0.5 * x + rnorm(n)
  dose_data <- data.frame(dose = dose, x = x)
  fit <- MASS::rlm(dose ~ x, data = dose_data)

  # A robust fit is still a fit of the conditional mean, and it inherits from
  # `lm`, so it is refused with the same remedy as a least squares fit.
  cnd <- expect_error(
    ps_trunc(fit, method = "ps"),
    class = "propensity_model_family_error"
  )
  message <- gsub("[[:space:]]+", " ", conditionMessage(cnd))
  expect_match(message, "ps_trim(method = \"density\")", fixed = TRUE)
  expect_match(message, "wt_trunc()", fixed = TRUE)

  expect_propensity_error(ps_trunc(fit, method = "ps"))
})

# The exposure is announced when it is read and not otherwise, so the message
# reports a reading that happened. Bounding at a fixed threshold or a quantile
# reads no exposure; the common range does, and so does every truncation of a
# matrix of scores, which holds its columns against the levels.
test_that("ps_trunc() announces the exposure it reads off a fit", {
  withr::local_options(propensity.quiet = FALSE)
  fit <- trunc_binary_fit()

  expect_no_message(ps_trunc(fit, method = "ps"))
  expect_no_message(ps_trunc(fit, method = "pctl"))
  expect_message(ps_trunc(fit, method = "cr"), "\"z\"")
})

test_that("ps_trunc() announces the exposure it reads off a multinomial fit", {
  skip_on_cran()
  skip_if_not_installed("nnet")

  withr::local_options(propensity.quiet = FALSE)
  fit <- trunc_categorical_fit()

  expect_message(ps_trunc(fit, method = "ps"), "\"trt\"")
  expect_message(ps_trunc(fit, method = "pctl"), "\"trt\"")
})

# A fit reports the probability of the level the response's default coding
# treats as focal, so naming the other level means bounding the complement of
# what the fit reports.
test_that("ps_trunc() inverts a fit's scores for a named focal level", {
  skip_on_cran()
  fit <- trunc_binary_fit()
  inverted <- 1 - predict(fit, type = "response")

  expect_same_trunc(
    ps_trunc(fit, method = "cr", .focal_level = 0),
    ps_trunc(
      inverted,
      method = "cr",
      .exposure = trunc_model_data$z,
      .focal_level = 0
    )
  )
  expect_false(isTRUE(all.equal(
    as.numeric(ps_trunc(fit, method = "cr", .focal_level = 0)),
    as.numeric(ps_trunc(fit, method = "cr"))
  )))
})

test_that("ps_trunc() inverts a two-level multinomial fit for a named level", {
  skip_on_cran()
  skip_if_not_installed("nnet")

  fit <- trunc_two_level_fit()
  inverted <- 1 - as.numeric(fitted(fit))

  expect_same_trunc(
    ps_trunc(fit, method = "cr", .focal_level = "control"),
    ps_trunc(
      inverted,
      method = "cr",
      .exposure = trunc_model_data$a2,
      .focal_level = "control"
    )
  )
  expect_false(isTRUE(all.equal(
    as.numeric(ps_trunc(fit, method = "cr", .focal_level = "control")),
    as.numeric(ps_trunc(fit, method = "cr"))
  )))
})

# The model route maps the deprecated spelling itself, before the scores reach
# the method that would map it again, so the reader is told about it once and
# under the name of the function they called.
test_that("the deprecated .treated on a fit is attributed to ps_trunc()", {
  skip_on_cran()
  messages <- deprecation_warnings_from_user(
    quote(ps_trunc(fit, method = "cr", .treated = 0)),
    list(fit = trunc_binary_fit())
  )

  expect_length(messages, 1)
  expect_match(messages[[1]], "ps_trunc()", fixed = TRUE)
  expect_false(deprecation_misattributed(messages))
})

# ---- arguments the truncation never reads -----------------------------------

test_that("ps_trunc() refuses an argument it does not read", {
  skip_on_cran()
  ps <- c(0.05, 0.2, 0.4, 0.6, 0.8, 0.95)

  # A misspelled bound is an argument the truncation has no use for, and
  # accepting it silently bounds the scores at the default the caller believed
  # they had replaced.
  expect_error(ps_trunc(ps, lowr = 0.2), class = "rlib_error_dots_nonempty")

  # The model route forwards its dots to the route that reads them, so the
  # refusal reaches a fit as well as a vector.
  expect_error(
    ps_trunc(trunc_binary_fit(), lowr = 0.2),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("ps_trunc() truncates a calibrated propensity score", {
  set.seed(2026)
  n <- 200
  x <- rnorm(n)
  exposure <- rbinom(n, 1, plogis(0.8 * x))
  ps <- plogis(0.5 * x)
  calibrated <- ps_calibrate(ps, exposure, smooth = FALSE)

  # A calibrated score is a propensity score, and the weight functions take one
  # by reading the scores it holds and recording that they were calibrated.
  # Bounding them reads them the same way rather than refusing a vector of
  # numbers for the class attached to it.
  truncated <- ps_trunc(calibrated, method = "ps", lower = 0.1, upper = 0.9)

  expect_s3_class(truncated, "ps_trunc")
  expect_false(inherits(truncated, "ps_calib"))
  expect_equal(
    as.numeric(truncated),
    as.numeric(ps_trunc(
      as.numeric(calibrated),
      method = "ps",
      lower = 0.1,
      upper = 0.9
    ))
  )

  # What the class recorded is kept as metadata, so a score that was calibrated
  # before it was bounded still says so.
  meta <- ps_trunc_meta(truncated)
  expect_true(isTRUE(meta$calibrated))

  # A score that was never calibrated records nothing that says it was.
  expect_false(isTRUE(
    ps_trunc_meta(ps_trunc(
      ps,
      method = "ps",
      lower = 0.1,
      upper = 0.9
    ))$calibrated
  ))
})

test_that("ps_trunc() refuses scores that are not numbers", {
  skip_on_cran()
  # A character vector is coerced on its way to the range check, which reports
  # values it read as missing rather than an argument of the wrong type, and
  # what the caller passed is never named.
  expect_error(ps_trunc(c(0.2, "a")), class = "propensity_type_error")

  # The refusal names the type that arrived and what a score is, which is the
  # half of it the class does not carry.
  expect_propensity_error(ps_trunc(c(0.2, "a")))
})

# The methods take a `call` so that a condition names the function the caller
# wrote rather than the method that answered it. Exposure-type detection raises
# none of its own for an ordinary exposure, so the frame it would report against
# is only visible from inside detection, which is what the mock is here to read.
test_that("ps_trunc() hands its own call to exposure-type detection", {
  seen <- new.env(parent = emptyenv())
  seen$detection_call <- NULL
  local_mocked_bindings(
    detect_exposure_type = function(
      .exposure,
      arg = ".exposure",
      announce = TRUE,
      call = rlang::caller_env()
    ) {
      seen$detection_call <- call
      "binary"
    },
    .package = "causalgenerics"
  )

  # The data frame method is where the detection call is made, and the routes
  # that reach a method by a call rather than by dispatch hand it a frame of
  # their own, so the test hands it one too.
  ps_trunc.data.frame(
    data.frame(ps = c(0.2, 0.4, 0.6, 0.8)),
    .exposure = c(0, 1, 0, 1),
    call = quote(outer_caller())
  )

  expect_identical(seen$detection_call, quote(outer_caller()))
})

# A binomial additive fit reports its scores as a one-dimensional array. With
# only parametric terms it fits the same model as the binomial `glm`, so the two
# bound the same units.
test_that("ps_trunc() bounds a binomial additive fit like the equivalent glm", {
  skip_on_cran()
  skip_if_not_installed("mgcv")

  set.seed(1187)
  n <- 250
  gam_data <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  gam_data$z <- rbinom(n, 1, plogis(2 * gam_data$x1 - 1.2 * gam_data$x2))

  gam_fit <- mgcv::gam(z ~ x1 + x2, data = gam_data, family = binomial())
  glm_fit <- glm(z ~ x1 + x2, data = gam_data, family = binomial())
  gam_scores <- predict(gam_fit, type = "response")
  gam_scores <- setNames(as.vector(gam_scores), names(gam_scores))

  truncs <- list(
    ps = list(method = "ps"),
    pctl = list(method = "pctl"),
    cr = list(method = "cr", .exposure = gam_data$z),
    adaptive = list(method = "adaptive")
  )

  for (kind in names(truncs)) {
    args <- truncs[[kind]]
    from_gam <- rlang::exec(ps_trunc, gam_fit, !!!args)
    from_glm <- rlang::exec(ps_trunc, glm_fit, !!!args)
    from_scores <- rlang::exec(ps_trunc, gam_scores, !!!args)

    expect_s3_class(from_gam, "ps_trunc")
    expect_null(dim(vctrs::vec_data(from_gam)))
    expect_equal(
      as.numeric(from_gam),
      as.numeric(from_scores),
      tolerance = 1e-12,
      info = kind
    )
    expect_identical(
      ps_trunc_meta(from_gam),
      ps_trunc_meta(from_scores),
      info = kind
    )
    expect_identical(
      ps_trunc_meta(from_gam)$truncated_idx,
      ps_trunc_meta(from_glm)$truncated_idx,
      info = kind
    )
    expect_equal(
      as.numeric(from_gam),
      as.numeric(from_glm),
      tolerance = 1e-6,
      info = kind
    )
  }

  expect_gt(
    length(ps_trunc_meta(ps_trunc(gam_fit, method = "adaptive"))$truncated_idx),
    0
  )
})

# Truncating scores that were already trimmed --------------------------------

# Trimmed scores are truncated as the values they hold. The result is a
# truncation and nothing else: the trim record is replaced rather than carried
# alongside, and no calibration is recorded for scores that were never
# calibrated.
test_that("ps_trunc() truncates trimmed scores as the values they hold", {
  withr::local_seed(41)
  ps <- runif(50, 0.05, 0.95)
  trimmed <- ps_trim(ps, lower = 0.1)

  truncated <- ps_trunc(trimmed)

  expect_s3_class(truncated, "ps_trunc")
  expect_false(is_ps_trimmed(truncated))
  expect_null(ps_trunc_meta(truncated)$calibrated)
  expect_identical(truncated, ps_trunc(as.numeric(trimmed)))
})

test_that("ps_trunc() truncates a trimmed score matrix without its trim record", {
  withr::local_seed(42)
  exposure <- factor(sample(c("a", "b", "c"), 60, replace = TRUE))
  scores <- matrix(runif(180, 0.05, 1), ncol = 3)
  scores <- scores / rowSums(scores)
  colnames(scores) <- levels(exposure)
  trimmed <- ps_trim(scores, lower = 0.1, .exposure = exposure)

  truncated <- ps_trunc(trimmed, lower = 0.15, .exposure = exposure)

  expect_s3_class(
    truncated,
    c("ps_trunc_matrix", "ps_trunc", "matrix"),
    exact = TRUE
  )
  expect_null(attr(truncated, "ps_trim_meta"))
  expect_false(is_ps_trimmed(truncated))
  expect_null(ps_trunc_meta(truncated)$calibrated)
  plain <- unclass(trimmed)
  attr(plain, "ps_trim_meta") <- NULL
  expect_identical(
    truncated,
    ps_trunc(plain, lower = 0.15, .exposure = exposure)
  )
})

# A score modified twice is still a modified score, and the weights built from
# it are refused by `ipw()` under the record the second modification left.
test_that("ipw() refuses weights from scores trimmed and truncated in turn", {
  withr::local_seed(45)
  n <- 300
  dat <- data.frame(x = rnorm(n))
  dat$z <- rbinom(n, 1, plogis(0.8 * dat$x))
  dat$y <- dat$z + dat$x + rnorm(n)
  ps_mod <- glm(z ~ x, family = binomial(), data = dat)
  ps <- fitted(ps_mod)

  # Trimmed scores that were never refit are reported as such.
  expect_warning(
    dat$w_trimmed <- wt_ate(
      ps_trim(ps_trunc(ps), lower = 0.15),
      .exposure = dat$z
    ),
    class = "propensity_no_refit_warning"
  )
  dat$w_truncated <- wt_ate(
    ps_trunc(ps_trim(ps, lower = 0.1)),
    .exposure = dat$z
  )

  expect_error(
    ipw(ps_mod, lm(y ~ z, data = dat, weights = w_trimmed)),
    class = "propensity_ipw_trimmed_error"
  )
  expect_error(
    ipw(ps_mod, lm(y ~ z, data = dat, weights = w_truncated)),
    class = "propensity_ipw_truncated_error"
  )
})
