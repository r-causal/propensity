# Cluster-robust standard errors through `ipw(.cluster = )`
#
# Units nested in clusters (patients in hospitals, students in schools) are
# correlated within a cluster, so a sandwich that treats every unit as
# independent understates the variance. `.cluster` sums each unit's
# contribution within its cluster before the meat is formed, which is the
# cluster-robust sandwich with an independence working correlation. The point
# estimates are the ones the unclustered fit reports; only the meat moves.
#
# The anchors here are three identities and two oracles. Giving every unit its
# own cluster reproduces the unclustered fit exactly on every standard error
# method, since summing a contribution over a cluster of one is the
# contribution itself. A stack written out by hand with deli and aggregated
# with `deli::aggregate_efuncs()` reproduces the M-estimation route, and
# `sandwich::vcovCL()` read through the delta method reproduces the robust
# diagnostic.

# ---- data simulators --------------------------------------------------------

# Clusters of equal size with a shared random effect entering the confounder,
# the exposure, and the outcome, so the within-cluster correlation is large
# enough that clustering visibly moves the standard errors. A categorical
# exposure, a dose, and a second binary treatment are drawn last from the same
# confounders so every route has something to fit on one frame.
sim_cluster <- function(seed = 4101, n_clusters = 40, size = 8) {
  withr::local_seed(seed)
  n <- n_clusters * size
  cl <- rep(seq_len(n_clusters), each = size)
  u <- rnorm(n_clusters)[cl]
  x1 <- rnorm(n) + 0.5 * u
  z <- rbinom(n, 1, plogis(0.4 * x1 + 0.5 * u))
  y <- rbinom(n, 1, plogis(-0.3 + 0.7 * z + 0.4 * x1 + u))
  yc <- 1 + 0.6 * z + 0.5 * x1 + u + rnorm(n)

  eta_b <- -0.2 + 0.5 * x1
  eta_c <- 0.1 - 0.4 * x1 + 0.3 * u
  denom <- 1 + exp(eta_b) + exp(eta_c)
  draw <- runif(n)
  a_cat <- factor(
    ifelse(
      draw < 1 / denom,
      "a",
      ifelse(draw < (1 + exp(eta_b)) / denom, "b", "c")
    ),
    levels = c("a", "b", "c")
  )
  y_cat <- rbinom(
    n,
    1,
    plogis(-0.4 + 0.5 * (a_cat == "b") + 0.8 * (a_cat == "c") + 0.4 * x1 + u)
  )

  dose <- 0.5 + 0.6 * x1 + 0.4 * u + rnorm(n)
  y_dose <- 1 + 0.5 * dose + 0.4 * x1 + u + rnorm(n)

  e <- rbinom(n, 1, plogis(-0.2 + 0.4 * x1 - 0.5 * z + 0.3 * u))
  y_joint <- 1 + 0.5 * z + 0.4 * e + 0.3 * z * e + 0.4 * x1 + u + rnorm(n)

  data.frame(
    cl = cl,
    site = paste0("site_", cl),
    id = seq_len(n),
    x1 = x1,
    z = z,
    y = y,
    yc = yc,
    a_cat = a_cat,
    y_cat = y_cat,
    dose = dose,
    y_dose = y_dose,
    e = e,
    y_joint = y_joint
  )
}

fit_cluster_binary <- function(dat, outcome = c("binomial", "gaussian")) {
  outcome <- rlang::arg_match(outcome)
  ps_mod <- glm(z ~ x1, data = dat, family = binomial())
  wts <- wt_ate(ps_mod)
  outcome_mod <- if (identical(outcome, "binomial")) {
    glm(y ~ z, data = dat, family = quasibinomial(), weights = wts)
  } else {
    lm(yc ~ z, data = dat, weights = wts)
  }

  list(ps_mod = ps_mod, outcome_mod = outcome_mod, wts = wts)
}

cluster_vcov <- function(result) {
  attr(result$estimates, "ipw_vcov")
}

# ---- the identity: one unit per cluster -------------------------------------

test_that("one cluster per unit reproduces the unclustered fit on every method", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    plain <- ipw(fits$ps_mod, fits$outcome_mod, se_method = method)
    by_unit <- ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .data = dat,
      .cluster = id,
      se_method = method
    )

    expect_equal(by_unit$estimates, plain$estimates, tolerance = 1e-10)
    expect_equal(cluster_vcov(by_unit), cluster_vcov(plain), tolerance = 1e-10)
  }
})

test_that("one cluster per unit reproduces the unclustered fit for a gaussian outcome", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat, "gaussian")

  for (method in c("mestimation", "linearization", "robust")) {
    plain <- ipw(fits$ps_mod, fits$outcome_mod, se_method = method)
    by_unit <- ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .cluster = dat$id,
      se_method = method
    )

    expect_equal(by_unit$estimates, plain$estimates, tolerance = 1e-10)
  }
})

# ---- point estimates are untouched ------------------------------------------

test_that("clustering moves the standard errors and leaves the estimates", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    plain <- ipw(fits$ps_mod, fits$outcome_mod, se_method = method)
    clustered <- ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .data = dat,
      .cluster = cl,
      se_method = method
    )

    # The M-estimation route solves in balanced coordinates whose derivatives
    # are sums over the columns it is handed, and summing within clusters first
    # rounds those sums differently. The root then moves by a unit in the last
    # place, which no statistical change could be mistaken for.
    expect_equal(
      clustered$estimates$estimate,
      plain$estimates$estimate,
      tolerance = 1e-12
    )
    expect_true(all(is.finite(clustered$estimates$std.err)))
    expect_false(isTRUE(all.equal(
      clustered$estimates$std.err,
      plain$estimates$std.err
    )))
  }
})

test_that("the solved system is the unclustered one apart from its meat", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  plain <- ipw(fits$ps_mod, fits$outcome_mod)
  clustered <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  expect_equal(clustered$fit@theta, plain$fit@theta, tolerance = 1e-10)
  # deli divides the summed derivatives by the number of columns it is handed,
  # which is the number of clusters once the contributions are aggregated, so
  # the summed bread is what the two fits share. The derivatives are central
  # differences of sums taken in a different order, which agree to the
  # precision a finite difference carries rather than to the last bit.
  expect_equal(
    clustered$fit@bread * clustered$fit@n_obs,
    plain$fit@bread * plain$fit@n_obs,
    tolerance = 1e-6
  )
})

# ---- the M-estimation oracle: a stack written by hand ------------------------

test_that("a hand-built aggregated deli stack reproduces the clustered vcov", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat, "gaussian")

  X_ps <- stats::model.matrix(fits$ps_mod)
  X_out <- stats::model.matrix(fits$outcome_mod)
  z <- dat$z
  yc <- dat$yc
  n <- nrow(dat)

  psi_unit <- function(theta) {
    alpha <- theta[1:2]
    beta <- theta[3:4]
    p <- plogis(drop(X_ps %*% alpha))
    w <- z / p + (1 - z) / (1 - p)
    rbind(
      deli::ee_regression(alpha, X = X_ps, y = z, model = "logistic"),
      deli::ee_regression(
        beta,
        X = X_out,
        y = yc,
        model = "linear",
        weights = w
      ),
      rep(beta[[1]] - theta[[5]], n),
      rep(beta[[1]] + beta[[2]] - theta[[6]], n),
      rep(theta[[6]] - theta[[5]] - theta[[7]], n)
    )
  }
  psi <- function(theta) deli::aggregate_efuncs(psi_unit(theta), dat$cl)

  beta_hat <- unname(stats::coef(fits$outcome_mod))
  init <- c(
    unname(stats::coef(fits$ps_mod)),
    beta_hat,
    beta_hat[[1]],
    sum(beta_hat),
    beta_hat[[2]]
  )
  hand <- deli::estimate(deli::MEstimator(stacked_equations = psi, init = init))

  result <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  expect_equal(
    result$estimates$estimate,
    unname(hand@theta[5:7]),
    tolerance = 1e-8
  )
  expect_equal(
    unname(cluster_vcov(result)),
    unname(hand@variance[5:7, 5:7]),
    tolerance = 1e-6
  )
})

# ---- the robust oracle: sandwich::vcovCL() -----------------------------------

test_that("the clustered robust diagnostic is vcovCL read through the delta method", {
  skip_if_not_installed("sandwich")
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  result <- ipw(
    fits$ps_mod,
    fits$outcome_mod,
    .data = dat,
    .cluster = cl,
    se_method = "robust"
  )

  b <- unname(stats::coef(fits$outcome_mod))
  vc <- unname(sandwich::vcovCL(
    fits$outcome_mod,
    cluster = dat$cl,
    type = "HC0",
    cadjust = FALSE
  ))
  mu0 <- plogis(b[[1]])
  mu1 <- plogis(b[[1]] + b[[2]])

  # Rows in the order the table reports them: the two means, then the risk
  # difference, the log risk ratio, and the log odds ratio.
  jacobian <- rbind(
    c(mu0 * (1 - mu0), 0),
    mu1 * (1 - mu1) * c(1, 1),
    mu1 * (1 - mu1) * c(1, 1) - c(mu0 * (1 - mu0), 0),
    (1 - mu1) * c(1, 1) - c(1 - mu0, 0),
    c(0, 1)
  )
  oracle <- jacobian %*% vc %*% t(jacobian)

  expect_equal(unname(cluster_vcov(result)), oracle, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, sqrt(diag(oracle)), tolerance = 1e-8)
})

test_that("the clustered robust diagnostic matches vcovCL for a gaussian outcome", {
  skip_if_not_installed("sandwich")
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat, "gaussian")

  result <- ipw(
    fits$ps_mod,
    fits$outcome_mod,
    .cluster = dat$cl,
    se_method = "robust"
  )

  vc <- unname(sandwich::vcovCL(
    fits$outcome_mod,
    cluster = dat$cl,
    type = "HC0",
    cadjust = FALSE
  ))
  jacobian <- rbind(c(1, 0), c(1, 1), c(0, 1))

  expect_equal(
    unname(cluster_vcov(result)),
    jacobian %*% vc %*% t(jacobian),
    tolerance = 1e-8
  )
})

# ---- more parameters than clusters -----------------------------------------

test_that("a fixed-effect propensity model with more parameters than clusters runs", {
  dat <- sim_cluster(seed = 4102, n_clusters = 15, size = 24)
  ps_mod <- glm(z ~ x1 + factor(cl), data = dat, family = binomial())
  wts <- wt_ate(ps_mod)
  outcome_mod <- glm(y ~ z, data = dat, family = quasibinomial(), weights = wts)

  # Sixteen propensity coefficients alone outnumber the fifteen clusters.
  expect_gt(length(stats::coef(ps_mod)), 15L)

  for (method in c("mestimation", "linearization", "robust")) {
    result <- ipw(
      ps_mod,
      outcome_mod,
      .data = dat,
      .cluster = cl,
      se_method = method
    )

    expect_true(all(is.finite(result$estimates$std.err)))
    expect_true(all(result$estimates$std.err > 0))
    expect_identical(result$n_clusters, 15L)
  }
})

# ---- the three ways to name a cluster ---------------------------------------

test_that("a bare column, a string, and a vector name the same clusters", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  bare <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  string <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = "cl")
  vector <- ipw(fits$ps_mod, fits$outcome_mod, .cluster = dat$cl)
  labels <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = site)

  expect_equal(string$estimates, bare$estimates)
  expect_equal(vector$estimates, bare$estimates)
  expect_equal(labels$estimates, bare$estimates)
})

test_that("a vector held in a variable is read as the clusters", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  hospital <- dat$cl

  from_variable <- ipw(fits$ps_mod, fits$outcome_mod, .cluster = hospital)
  from_column <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  expect_equal(from_variable$estimates, from_column$estimates)
})

test_that("the number of clusters is recorded and reported by glance()", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  clustered <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  plain <- ipw(fits$ps_mod, fits$outcome_mod)

  expect_identical(clustered$n_clusters, 40L)
  expect_null(plain$n_clusters)
  expect_identical(generics::glance(clustered)$n_clusters, 40L)
  expect_false("n_clusters" %in% names(generics::glance(plain)))
})

# ---- refusals ---------------------------------------------------------------

test_that("a cluster vector of the wrong length errors", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  short <- dat$cl[-1]

  expect_error(
    ipw(fits$ps_mod, fits$outcome_mod, .cluster = short),
    class = "propensity_ipw_cluster_length_error"
  )
  expect_propensity_error(
    ipw(fits$ps_mod, fits$outcome_mod, .cluster = short)
  )
})

test_that("a cluster with missing values errors", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  dat$cl[c(5, 9)] <- NA

  expect_error(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl),
    class = "propensity_ipw_cluster_missing_error"
  )
  expect_propensity_error(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  )
  expect_error(
    ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .cluster = dat$cl,
      se_method = "linearization"
    ),
    class = "propensity_ipw_cluster_missing_error"
  )
})

test_that("a cluster column that is not there errors", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  expect_error(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = hospital_id),
    class = "propensity_ipw_cluster_arg_error"
  )
  expect_propensity_error(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = hospital_id)
  )
  expect_error(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = "hospital_id"),
    class = "propensity_ipw_cluster_arg_error"
  )
  # Without `.data` the column is looked for in the outcome model's frame, which
  # holds only the columns its formula reads.
  expect_propensity_error(
    ipw(fits$ps_mod, fits$outcome_mod, .cluster = "cl")
  )
})

test_that("a single cluster errors", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  expect_error(
    ipw(fits$ps_mod, fits$outcome_mod, .cluster = rep(1, nrow(dat))),
    class = "propensity_ipw_cluster_arg_error"
  )
  expect_propensity_error(
    ipw(fits$ps_mod, fits$outcome_mod, .cluster = rep(1, nrow(dat)))
  )
})

test_that("a cluster that is not a vector errors", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  expect_error(
    ipw(fits$ps_mod, fits$outcome_mod, .cluster = dat[c("cl", "id")]),
    class = "propensity_ipw_cluster_arg_error"
  )
})

# ---- the other routes --------------------------------------------------------

test_that(".cluster works with .by", {
  dat <- sim_cluster()
  dat$v <- factor(dat$x1 > 0, labels = c("low", "high"))
  ps_mod <- glm(z ~ x1 + v, data = dat, family = binomial())
  wts <- wt_ate(ps_mod)
  outcome_mod <- lm(yc ~ z * v, data = dat, weights = wts)

  plain <- ipw(ps_mod, outcome_mod, .by = v)
  clustered <- ipw(ps_mod, outcome_mod, .data = dat, .by = v, .cluster = cl)
  by_unit <- ipw(ps_mod, outcome_mod, .data = dat, .by = v, .cluster = id)

  expect_identical(clustered$estimates$estimate, plain$estimates$estimate)
  expect_true(all(is.finite(clustered$estimates$std.err)))
  expect_false(isTRUE(all.equal(
    clustered$estimates$std.err,
    plain$estimates$std.err
  )))
  expect_equal(by_unit$estimates, plain$estimates, tolerance = 1e-10)
})

test_that(".cluster works with a categorical exposure", {
  skip_if_not_installed("nnet")
  dat <- sim_cluster()
  ps_mod <- nnet::multinom(a_cat ~ x1, data = dat, trace = FALSE)
  wts <- wt_ate(
    predict(ps_mod, type = "probs"),
    dat$a_cat,
    exposure_type = "categorical"
  )
  outcome_mod <- glm(
    y_cat ~ a_cat,
    data = dat,
    family = quasibinomial(),
    weights = wts
  )

  plain <- ipw(ps_mod, outcome_mod)
  clustered <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
  by_unit <- ipw(ps_mod, outcome_mod, .cluster = dat$id)

  expect_equal(clustered$estimates$estimate, plain$estimates$estimate)
  expect_true(all(is.finite(clustered$estimates$std.err)))
  expect_false(isTRUE(all.equal(
    clustered$estimates$std.err,
    plain$estimates$std.err
  )))
  expect_equal(by_unit$estimates, plain$estimates, tolerance = 1e-8)
  expect_identical(clustered$n_clusters, 40L)
})

test_that(".cluster works with a continuous exposure", {
  dat <- sim_cluster()
  ps_mod <- lm(dose ~ x1, data = dat)
  wts <- wt_ate(ps_mod)
  outcome_mod <- lm(y_dose ~ dose, data = dat, weights = wts)

  plain <- ipw(ps_mod, outcome_mod)
  clustered <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
  by_unit <- ipw(ps_mod, outcome_mod, .cluster = dat$id)

  expect_identical(clustered$estimates$estimate, plain$estimates$estimate)
  expect_true(all(is.finite(clustered$estimates$std.err)))
  expect_false(isTRUE(all.equal(
    clustered$estimates$std.err,
    plain$estimates$std.err
  )))
  expect_equal(by_unit$estimates, plain$estimates, tolerance = 1e-10)

  # A gaussian glm propensity model reaches the same route through ipw.glm().
  ps_glm <- glm(dose ~ x1, data = dat, family = gaussian())
  from_glm <- ipw(ps_glm, outcome_mod, .data = dat, .cluster = cl)
  expect_equal(from_glm$estimates, clustered$estimates, tolerance = 1e-6)
})

test_that(".cluster works with joint_wt_models", {
  dat <- sim_cluster()
  ps_a <- glm(z ~ x1, data = dat, family = binomial())
  ps_e <- glm(e ~ x1 * z, data = dat, family = binomial())
  wts <- wt_joint(
    wt_ate(ps_a),
    wt_ate(ps_e),
    exposure_type = c("binary", "binary")
  )
  outcome_mod <- lm(y_joint ~ z * e, data = dat, weights = wts)
  models <- joint_wt_models(z = ps_a, e = ps_e)

  plain <- ipw(models, outcome_mod)
  clustered <- ipw(models, outcome_mod, .data = dat, .cluster = cl)
  by_unit <- ipw(models, outcome_mod, .cluster = dat$id)

  expect_equal(clustered$estimates$estimate, plain$estimates$estimate)
  expect_true(all(is.finite(clustered$estimates$std.err)))
  expect_false(isTRUE(all.equal(
    clustered$estimates$std.err,
    plain$estimates$std.err
  )))
  expect_equal(by_unit$estimates, plain$estimates, tolerance = 1e-8)
  expect_identical(clustered$n_clusters, 40L)
})

# ---- rows the models dropped ------------------------------------------------

test_that("the clusters are aligned to the rows the models kept", {
  dat <- sim_cluster()
  dropped <- c(3L, 17L, 40L, 88L, 150L)
  dat$x1[dropped] <- NA
  complete <- dat[-dropped, ]

  for (action in list(stats::na.omit, stats::na.exclude)) {
    # The propensity model pads its weights back to the frame it was given, so
    # they can be supplied to an outcome model fit to that same frame.
    ps_mod <- glm(
      z ~ x1,
      data = dat,
      family = binomial(),
      na.action = stats::na.exclude
    )
    wts <- wt_ate(ps_mod)
    outcome_mod <- glm(
      y ~ z + x1,
      data = dat,
      family = quasibinomial(),
      weights = wts,
      na.action = action
    )

    ps_complete <- glm(z ~ x1, data = complete, family = binomial())
    outcome_complete <- glm(
      y ~ z + x1,
      data = complete,
      family = quasibinomial(),
      weights = wt_ate(ps_complete)
    )
    oracle <- ipw(
      ps_complete,
      outcome_complete,
      .data = complete,
      .cluster = cl
    )

    # The full-length vector, the column of the full frame, and a vector
    # already restricted to the kept rows all name the same clusters.
    full_vector <- ipw(ps_mod, outcome_mod, .cluster = dat$cl)
    full_column <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
    kept_vector <- ipw(ps_mod, outcome_mod, .cluster = complete$cl)

    expect_equal(full_vector$estimates, oracle$estimates, tolerance = 1e-8)
    expect_equal(full_column$estimates, oracle$estimates, tolerance = 1e-8)
    expect_equal(kept_vector$estimates, oracle$estimates, tolerance = 1e-8)
  }
})

test_that("a missing cluster on a row the models dropped is not an error", {
  dat <- sim_cluster()
  dropped <- c(3L, 17L, 40L)
  dat$x1[dropped] <- NA
  dat$cl[dropped] <- NA
  ps_mod <- glm(
    z ~ x1,
    data = dat,
    family = binomial(),
    na.action = stats::na.exclude
  )
  wts <- wt_ate(ps_mod)
  outcome_mod <- glm(
    y ~ z + x1,
    data = dat,
    family = quasibinomial(),
    weights = wts
  )

  result <- ipw(ps_mod, outcome_mod, .cluster = dat$cl)

  expect_true(all(is.finite(result$estimates$std.err)))
  expect_identical(result$n_clusters, 40L)
})

test_that("the clustered linearization route aligns to the rows the models kept", {
  dat <- sim_cluster()
  dropped <- c(3L, 17L, 40L, 88L, 150L)
  dat$z[dropped] <- NA
  complete <- dat[-dropped, ]

  ps_mod <- glm(
    z ~ x1,
    data = dat,
    family = binomial(),
    na.action = stats::na.exclude
  )
  outcome_mod <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wt_ate(ps_mod)
  )
  ps_complete <- glm(z ~ x1, data = complete, family = binomial())
  outcome_complete <- glm(
    y ~ z,
    data = complete,
    family = quasibinomial(),
    weights = wt_ate(ps_complete)
  )

  for (method in c("linearization", "robust")) {
    expect_equal(
      ipw(ps_mod, outcome_mod, .cluster = dat$cl, se_method = method)$estimates,
      ipw(
        ps_complete,
        outcome_complete,
        .cluster = complete$cl,
        se_method = method
      )$estimates,
      tolerance = 1e-8
    )
  }
})

test_that("the clustered linearization covers the rows only the propensity model read", {
  dat <- sim_cluster()
  missing <- c(5L, 21L, 60L, 61L, 133L, 200L, 245L, 310L)
  dat$yc[missing] <- NA
  ps_mod <- glm(
    z ~ x1,
    data = dat,
    family = binomial(),
    control = glm.control(epsilon = 1e-12, maxit = 100)
  )
  dat$w <- wt_ate(ps_mod)
  outcome_mod <- lm(yc ~ z, data = dat, weights = w)

  linearization <- function(...) {
    ipw(
      ps_mod,
      outcome_mod,
      .data = dat,
      se_method = "linearization",
      ...
    )
  }
  plain <- linearization()

  # The propensity score equations are read over every row that model was fit
  # to, the rows with no outcome among them, so the clusters are read over
  # those rows too, and a cluster of one row each reproduces the unclustered
  # fit.
  expect_equal(
    linearization(.cluster = id)$estimates,
    plain$estimates,
    tolerance = 1e-10
  )

  # The stacked system over the same rows, written by hand and summed within
  # clusters. A unit with no outcome enters the propensity score equations and
  # nothing else. The linearization divides its meat by n - 1 rather than n.
  observed <- !is.na(dat$yc)
  y <- ifelse(observed, dat$yc, 0)
  X <- cbind(1, dat$x1)
  psi_unit <- function(theta) {
    e <- plogis(drop(X %*% theta[1:2]))
    rbind(
      t((dat$z - e) * X),
      observed * (1 - dat$z) / (1 - e) * (y - theta[[3]]),
      observed * dat$z / e * (y - theta[[4]])
    )
  }
  psi <- function(theta) deli::aggregate_efuncs(psi_unit(theta), dat$cl)
  hand <- deli::estimate(deli::MEstimator(
    stacked_equations = psi,
    init = c(unname(stats::coef(ps_mod)), 1, 1)
  ))
  n <- nrow(dat)
  V <- hand@variance
  reference <- sqrt(n / (n - 1)) *
    sqrt(c(V[3, 3], V[4, 4], V[3, 3] + V[4, 4] - 2 * V[3, 4]))

  clustered <- linearization(.cluster = cl)
  expect_equal(clustered$estimates$estimate, plain$estimates$estimate)
  expect_equal(clustered$estimates$std.err, reference, tolerance = 1e-6)
  expect_identical(clustered$n_clusters, 40L)

  # A vector as long as `.data` names the same clusters as the column.
  expect_equal(
    linearization(.cluster = dat$cl)$estimates,
    clustered$estimates,
    tolerance = 1e-12
  )
})
