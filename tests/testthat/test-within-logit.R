# Tests for `within_logit()`, the within-cluster (conditional) logistic model
# of a binary exposure, and its methods.

# ---- the fit ------------------------------------------------------------------

test_that("fitted() of a within_logit fit is the enumerated conditional probability", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)

  eta <- as.vector(cbind(dat$x, dat$x2) %*% stats::coef(fit))
  hand <- within_hand_pi(eta, dat$z, dat$g)
  expect_equal(unname(stats::fitted(fit)), hand, tolerance = 1e-12)

  # The units of a cluster with one exposure level have no probability.
  informative <- within_informative(dat)
  expect_true(!all(informative))
  expect_true(all(is.na(stats::fitted(fit)[!informative])))
  expect_true(!anyNA(stats::fitted(fit)[informative]))

  # The probabilities of a cluster sum to its number of treated units.
  sums <- tapply(stats::fitted(fit)[informative], dat$g[informative], sum)
  treated <- tapply(dat$z[informative], dat$g[informative], sum)
  expect_equal(as.vector(sums), as.vector(treated), tolerance = 1e-12)
})

test_that("within_logit() solves the conditional likelihood score", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)

  X <- cbind(x = dat$x, x2 = dat$x2)
  pi <- within_hand_pi(as.vector(X %*% stats::coef(fit)), dat$z, dat$g)
  informative <- within_informative(dat)
  score <- colSums(X[informative, ] * (dat$z - pi)[informative])
  expect_lt(max(abs(score)), 1e-8)
  expect_named(stats::coef(fit), c("x", "x2"))
})

test_that("within_logit() reproduces the exact conditional logistic fit of survival", {
  skip_if_not_installed("survival")
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)

  # `survival::clogit(method = "exact")` is this call to `coxph()`.
  reference <- survival::coxph(
    survival::Surv(rep(1, nrow(dat)), z) ~ x + x2 + survival::strata(g),
    data = dat,
    method = "exact"
  )
  expect_equal(
    stats::coef(fit),
    stats::coef(reference),
    tolerance = 1e-8
  )

  # Larger clusters.
  big <- sim_within_clusters(4102, n_clusters = 12, sizes = 20:60)
  fit_big <- within_logit(z ~ x + x2, cluster = g, data = big)
  reference_big <- survival::coxph(
    survival::Surv(rep(1, nrow(big)), z) ~ x + x2 + survival::strata(g),
    data = big,
    method = "exact"
  )
  expect_equal(
    stats::coef(fit_big),
    stats::coef(reference_big),
    tolerance = 1e-8
  )
})

test_that("vcov() of a within_logit fit is the cluster-robust sandwich over clusters with both exposures", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)

  informative <- within_informative(dat)
  used <- dat[informative, ]
  X <- cbind(x = used$x, x2 = used$x2)
  scores <- function(b) {
    pi <- within_hand_pi(as.vector(X %*% b), used$z, used$g)
    rowsum(X * (used$z - pi), as.character(used$g))
  }
  b <- unname(stats::coef(fit))
  bread <- re_hand_jacobian(function(b) colSums(scores(b)), b)
  bread_inv <- solve(bread)
  meat <- crossprod(scores(b))
  n_clusters <- length(unique(used$g))
  n <- nrow(used)
  hand <- bread_inv %*%
    meat %*%
    t(bread_inv) *
    n_clusters /
    (n_clusters - 1) *
    (n - 1) /
    (n - 2)
  expect_equal(unname(stats::vcov(fit)), hand, tolerance = 1e-6)
  expect_identical(dimnames(stats::vcov(fit)), list(c("x", "x2"), c("x", "x2")))
})

test_that("a model with no covariate gives each cluster's share of treated units", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ 1, cluster = g, data = dat)

  expect_length(stats::coef(fit), 0)
  expect_identical(dim(stats::vcov(fit)), c(0L, 0L))
  informative <- within_informative(dat)
  share <- stats::ave(dat$z, dat$g)
  expect_equal(
    unname(stats::fitted(fit))[informative],
    share[informative],
    tolerance = 1e-12
  )
})

# ---- methods ------------------------------------------------------------------

test_that("within_logit fits print, tidy, and glance", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)

  expect_snapshot(print(fit))

  tidied <- tidy(fit)
  expect_named(
    tidied,
    c("term", "estimate", "std.error", "statistic", "p.value")
  )
  expect_identical(tidied$term, c("x", "x2"))
  expect_equal(tidied$estimate, unname(stats::coef(fit)))
  expect_equal(tidied$std.error, unname(sqrt(diag(stats::vcov(fit)))))

  glanced <- glance(fit)
  n_used <- length(unique(dat$g[within_informative(dat)]))
  expect_identical(glanced$nobs, nrow(dat))
  expect_identical(glanced$n_clusters, nlevels(dat$g))
  expect_identical(glanced$n_clusters_used, n_used)
  expect_snapshot(glanced)
})

test_that("within_logit fits answer the accessors a glm answers", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)

  expect_s3_class(fit, "within_logit")
  expect_identical(stats::nobs(fit), nrow(dat))
  expect_identical(
    deparse1(stats::formula(fit)),
    "z ~ x + x2"
  )
  frame <- stats::model.frame(fit)
  expect_identical(nrow(frame), nrow(dat))
  expect_identical(names(frame)[[1]], "z")
  expect_identical(colnames(stats::model.matrix(fit)), c("x", "x2"))
})

# ---- inputs -------------------------------------------------------------------

test_that("within_logit() reads a logical or two-level factor exposure as glm() does", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)

  dat$z_lgl <- dat$z == 1
  dat$z_fct <- factor(dat$z, levels = 0:1, labels = c("no", "yes"))
  fit_lgl <- within_logit(z_lgl ~ x + x2, cluster = g, data = dat)
  fit_fct <- within_logit(z_fct ~ x + x2, cluster = g, data = dat)
  expect_equal(stats::coef(fit_lgl), stats::coef(fit), tolerance = 1e-12)
  expect_equal(stats::coef(fit_fct), stats::coef(fit), tolerance = 1e-12)

  # An intercept removed in the formula changes nothing.
  fit_no_int <- within_logit(z ~ x + x2 - 1, cluster = g, data = dat)
  expect_equal(stats::coef(fit_no_int), stats::coef(fit), tolerance = 1e-12)

  dat$z_bad <- dat$z * 2
  expect_error(
    within_logit(z_bad ~ x, cluster = g, data = dat),
    class = "propensity_within_logit_response_error"
  )
})

test_that("within_logit() fits the rows a subset keeps", {
  dat <- sim_within_clusters()
  keep <- dat$x > -1.5
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat, subset = x > -1.5)
  fit_kept <- within_logit(z ~ x + x2, cluster = g, data = dat[keep, ])

  expect_equal(stats::coef(fit), stats::coef(fit_kept), tolerance = 1e-12)
  expect_equal(
    unname(stats::fitted(fit)),
    unname(stats::fitted(fit_kept)),
    tolerance = 1e-12
  )
  expect_identical(stats::nobs(fit), sum(keep))
})

test_that("a cluster that loses an exposure level to subset counts as a one-level cluster", {
  dat <- sim_within_clusters()
  informative <- within_informative(dat)
  target <- as.character(dat$g[informative][[1]])
  # Drop the treated units of one cluster that has both exposure levels.
  dat$keep <- !(dat$g == target & dat$z == 1)

  fit_all <- within_logit(z ~ x + x2, cluster = g, data = dat)
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat, subset = keep)

  expect_identical(
    glance(fit)$n_clusters_used,
    glance(fit_all)$n_clusters_used - 1L
  )
  expect_identical(glance(fit)$n_clusters, glance(fit_all)$n_clusters)
  expect_true(all(is.na(stats::fitted(fit)[dat$g[dat$keep] == target])))
  printed <- utils::capture.output(print(fit))
  expect_match(
    printed,
    paste0(glance(fit)$n_clusters_used, " with treated and untreated units"),
    all = FALSE
  )
})

test_that("within_logit() follows na.action for missing values", {
  dat <- sim_within_clusters()
  dat$x[c(3, 40)] <- NA

  fit_omit <- within_logit(z ~ x + x2, cluster = g, data = dat)
  fit_exclude <- within_logit(
    z ~ x + x2,
    cluster = g,
    data = dat,
    na.action = stats::na.exclude
  )
  fit_complete <- within_logit(
    z ~ x + x2,
    cluster = g,
    data = dat[-c(3, 40), ]
  )

  expect_equal(stats::coef(fit_omit), stats::coef(fit_complete))
  expect_equal(stats::coef(fit_exclude), stats::coef(fit_complete))
  expect_length(stats::fitted(fit_omit), nrow(dat) - 2L)

  # Under na.exclude the probabilities are padded to the rows of the data.
  padded <- stats::fitted(fit_exclude)
  expect_length(padded, nrow(dat))
  expect_true(all(is.na(padded[c(3, 40)])))
  expect_equal(
    unname(padded[-c(3, 40)]),
    unname(stats::fitted(fit_complete)),
    tolerance = 1e-12
  )

  # A missing cluster is a missing value like any other.
  dat2 <- sim_within_clusters()
  dat2$g[5] <- NA
  fit_cluster <- within_logit(z ~ x + x2, cluster = g, data = dat2)
  expect_identical(stats::nobs(fit_cluster), nrow(dat2) - 1L)
})

test_that("within_logit() adds an offset term to the linear predictor", {
  dat <- sim_within_clusters()
  dat$off <- 0.3 * dat$x^2
  fit <- within_logit(z ~ x + x2 + offset(off), cluster = g, data = dat)

  X <- cbind(dat$x, dat$x2)
  pi <- within_hand_pi(
    as.vector(X %*% stats::coef(fit)) + dat$off,
    dat$z,
    dat$g
  )
  informative <- within_informative(dat)
  score <- colSums(X[informative, ] * (dat$z - pi)[informative])
  expect_lt(max(abs(score)), 1e-8)
  expect_equal(unname(stats::fitted(fit)), pi, tolerance = 1e-12)

  # An offset that is constant within each cluster changes nothing.
  dat$off_cluster <- as.numeric(dat$g) / 10
  fit_plain <- within_logit(z ~ x + x2, cluster = g, data = dat)
  fit_cluster <- within_logit(
    z ~ x + x2 + offset(off_cluster),
    cluster = g,
    data = dat
  )
  expect_equal(
    stats::coef(fit_cluster),
    stats::coef(fit_plain),
    tolerance = 1e-10
  )
  expect_equal(
    stats::fitted(fit_cluster),
    stats::fitted(fit_plain),
    tolerance = 1e-10
  )
})

test_that("within_logit() gives the same fit in any row order", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)

  order <- withr::with_seed(7, sample(nrow(dat)))
  shuffled <- dat[order, ]
  fit_shuffled <- within_logit(z ~ x + x2, cluster = g, data = shuffled)

  expect_equal(stats::coef(fit_shuffled), stats::coef(fit), tolerance = 1e-10)
  expect_equal(
    unname(stats::fitted(fit_shuffled)),
    unname(stats::fitted(fit))[order],
    tolerance = 1e-10
  )
  expect_identical(
    names(stats::fitted(fit_shuffled)),
    rownames(shuffled)
  )
})

# ---- refusals -----------------------------------------------------------------

test_that("within_logit() refuses a covariate constant within every cluster", {
  dat <- sim_within_clusters()

  err <- expect_error(
    within_logit(z ~ x + size, cluster = g, data = dat),
    class = "propensity_within_logit_constant_error"
  )
  expect_match(conditionMessage(err), "size", fixed = TRUE)
  expect_propensity_error(within_logit(z ~ x + size, cluster = g, data = dat))

  # A pair of covariates that are collinear within every cluster.
  dat$x3 <- 2 * dat$x + dat$size
  err <- expect_error(
    within_logit(z ~ x + x3, cluster = g, data = dat),
    class = "propensity_within_logit_constant_error"
  )
  expect_match(conditionMessage(err), "x3", fixed = TRUE)
  expect_propensity_error(within_logit(z ~ x + x3, cluster = g, data = dat))

  # A covariate constant in some clusters but not in others is kept.
  dat$x_part <- ifelse(as.integer(dat$g) %% 2 == 0, 1, dat$x)
  expect_no_error(within_logit(z ~ x_part, cluster = g, data = dat))
})

test_that("within_logit() refuses data with no cluster holding both exposures", {
  dat <- sim_within_clusters()
  dat$z <- as.numeric(as.integer(dat$g) %% 2 == 0)

  expect_error(
    within_logit(z ~ x, cluster = g, data = dat),
    class = "propensity_within_logit_no_variation_error"
  )
  expect_propensity_error(within_logit(z ~ x, cluster = g, data = dat))
})

test_that("within_logit() refuses smooth terms", {
  skip_if_not_installed("mgcv")
  dat <- sim_within_clusters()

  expect_error(
    within_logit(z ~ x + s(x2), cluster = g, data = dat),
    class = "propensity_within_logit_smooth_error"
  )
  expect_error(
    within_logit(z ~ x + mgcv::te(x, x2), cluster = g, data = dat),
    class = "propensity_within_logit_smooth_error"
  )
  expect_propensity_error(
    within_logit(z ~ x + s(x2), cluster = g, data = dat)
  )
})

test_that("within_logit() needs a cluster", {
  dat <- sim_within_clusters()

  expect_error(
    within_logit(z ~ x, data = dat),
    class = "propensity_within_logit_cluster_error"
  )
})

test_that("within_logit() says when the recursion is large", {
  dat <- sim_within_clusters()
  withr::local_options(propensity.quiet = FALSE)
  local_mocked_bindings(within_logit_large_operations = function() 10)

  expect_message(
    within_logit(z ~ x + x2, cluster = g, data = dat),
    class = "propensity_within_logit_large_cluster_message"
  )
})

# ---- units of the covariates --------------------------------------------------

test_that("within_logit() gives the same fit whatever the units of a covariate", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)
  fit_one <- within_logit(z ~ x, cluster = g, data = dat)
  weights <- as.numeric(wt_ate(fit))
  weights_one <- as.numeric(wt_ate(fit_one))

  for (s in c(1e-4, 1e-2, 1e2, 1e6, 1e8)) {
    scaled <- dat
    scaled$x <- dat$x * s

    fit_s <- within_logit(z ~ x + x2, cluster = g, data = scaled)
    expect_equal(
      stats::coef(fit_s) * c(s, 1),
      stats::coef(fit),
      tolerance = 1e-8
    )
    expect_equal(
      stats::vcov(fit_s) * outer(c(s, 1), c(s, 1)),
      stats::vcov(fit),
      tolerance = 1e-6
    )
    expect_equal(as.numeric(wt_ate(fit_s)), weights, tolerance = 1e-8)

    # A single covariate in small units once stopped with a convergence error.
    fit_one_s <- within_logit(z ~ x, cluster = g, data = scaled)
    expect_equal(
      stats::coef(fit_one_s) * s,
      stats::coef(fit_one),
      tolerance = 1e-8
    )
    expect_equal(as.numeric(wt_ate(fit_one_s)), weights_one, tolerance = 1e-8)
  }
})

test_that("the Newton polish keeps the coefficients when a step reaches a score that is not finite", {
  score <- function(th) if (th > 0.5) NaN else th - 1
  expect_identical(within_logit_polish(0, score), 0)
})

# ---- tidy() -------------------------------------------------------------------

test_that("tidy() of a within_logit fit refers the coefficients to t with clusters used less one degrees of freedom", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)
  df <- length(unique(dat$g[within_informative(dat)])) - 1

  tidied <- tidy(fit)
  expect_equal(
    tidied$statistic,
    tidied$estimate / tidied$std.error
  )
  expect_equal(
    tidied$p.value,
    2 * stats::pt(abs(tidied$statistic), df, lower.tail = FALSE)
  )

  with_ci <- tidy(fit, conf.int = TRUE, conf.level = 0.9)
  expect_named(
    with_ci,
    c(
      "term",
      "estimate",
      "std.error",
      "statistic",
      "p.value",
      "conf.low",
      "conf.high"
    )
  )
  critical <- stats::qt(0.95, df)
  expect_equal(with_ci$conf.low, tidied$estimate - critical * tidied$std.error)
  expect_equal(with_ci$conf.high, tidied$estimate + critical * tidied$std.error)
  expect_identical(tidy(fit, conf.level = 0.9), tidied)

  expect_error(
    tidy(fit, conf.int = TRUE, conf.level = 1.5),
    class = "propensity_range_error"
  )
  expect_error(tidy(fit, conf.int = NA), class = "propensity_type_error")
})

# ---- the cluster argument -----------------------------------------------------

test_that("within_logit() reads a cluster given as a column name", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)

  fit_string <- within_logit(z ~ x + x2, cluster = "g", data = dat)
  expect_equal(stats::coef(fit_string), stats::coef(fit))
  expect_equal(stats::fitted(fit_string), stats::fitted(fit))
  expect_identical(glance(fit_string), glance(fit))

  column <- "g"
  fit_variable <- within_logit(z ~ x + x2, cluster = column, data = dat)
  expect_equal(stats::coef(fit_variable), stats::coef(fit))

  # ipw() rebuilds the cluster from `.data` by the same name.
  outcome <- within_outcome_model(fit, dat)
  expect_equal(
    ipw(fit_string, outcome, .data = dat)$estimates,
    ipw(fit, outcome, .data = dat)$estimates
  )

  expect_error(
    within_logit(z ~ x, cluster = "nope", data = dat),
    class = "propensity_within_logit_cluster_error"
  )
})

test_that("within_logit() refuses a cluster vector of the wrong length", {
  dat <- sim_within_clusters()

  expect_error(
    within_logit(z ~ x, cluster = dat$g[-1], data = dat),
    class = "propensity_within_logit_cluster_length_error"
  )
  expect_propensity_error(
    within_logit(z ~ x, cluster = dat$g[-1], data = dat)
  )
})

# ---- refusals that need clusters ----------------------------------------------

test_that("within_logit() refuses data with one cluster holding both exposures", {
  dat <- sim_within_clusters()
  dat$z <- as.numeric(as.integer(dat$g) %% 2 == 0)
  target <- dat$g == "h07"
  dat$z[target] <- rep_len(c(1, 0), sum(target))

  expect_error(
    within_logit(z ~ x, cluster = g, data = dat),
    class = "propensity_within_logit_too_few_clusters_error"
  )
  expect_propensity_error(within_logit(z ~ x, cluster = g, data = dat))
})

test_that("within_logit() refuses a fit whose covariance cannot be computed", {
  dat <- sim_within_clusters()
  solve <- ipw_solve
  local_mocked_bindings(
    ipw_solve = function(m, ...) {
      solved <- solve(m, ...)
      solved$no_variance <- TRUE
      solved
    }
  )

  expect_error(
    within_logit(z ~ x + x2, cluster = g, data = dat),
    class = "propensity_within_logit_variance_error"
  )
})

test_that("ps_refit() refuses a within_logit fit", {
  dat <- sim_within_clusters()
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat)
  trimmed <- ps_trim(stats::fitted(fit), lower = 0.05, upper = 0.95)

  expect_error(ps_refit(trimmed, fit), class = "propensity_method_error")
  expect_propensity_error(ps_refit(trimmed, fit))
})
