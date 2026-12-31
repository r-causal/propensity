# Cluster-robust standard errors through `ipw(.cluster = )`
#
# Units nested in clusters (patients in hospitals, students in schools) are
# correlated within a cluster, so a sandwich that treats every unit as
# independent understates the variance. `.cluster` sums each unit's
# contribution within its cluster before the meat is formed, which is the
# cluster-robust sandwich with an independence working correlation. The point
# estimates are the ones the unclustered fit reports; only the meat moves.
#
# Every clustered variance takes the CR1 small-sample correction,
# G / (G - 1) * (n - 1) / (n - p) over G clusters, n units, and p parameters,
# and its intervals and p-values are referred to t on G - 1 degrees of freedom.
#
# The anchors here are identities and oracles. Giving every unit its own
# cluster makes the correction n / (n - p), the HC1 rescaling of the
# unclustered variance, on every standard error method, and with the
# correction switched off internally it reproduces the unclustered fit exactly,
# since summing a contribution over a cluster of one is the contribution
# itself. A stack written out by hand with deli and aggregated with
# `deli::aggregate_efuncs()`, which deli corrects by CR1 by default, reproduces
# the M-estimation route on both of its solve paths, and `sandwich::vcovCL()`
# with `type = "HC1"` read through the delta method reproduces the robust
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

# The result the same call gives with the small-sample correction switched off,
# which is the uncorrected cluster sandwich referred to the standard normal.
# There is no argument for this; the hook the correction is read from is
# replaced for the duration of the call.
uncorrected <- function(code) {
  with_mocked_bindings(code, ipw_cluster_correction = function() "none")
}

# The CR1 multiplier over G clusters formed from n units with p parameters.
cr1_factor <- function(n_clusters, n, p) {
  n_clusters / (n_clusters - 1) * (n - 1) / (n - p)
}

# The parameters each standard error method's correction counts: the whole
# stacked system under M-estimation, the outcome model's coefficients under the
# robust diagnostic, and those together with the propensity score model's
# under linearization.
cluster_n_params <- function(method, ps_mod, outcome_mod, plain) {
  switch(
    method,
    mestimation = length(plain$fit@theta),
    robust = length(stats::coef(outcome_mod)),
    linearization = length(stats::coef(outcome_mod)) +
      length(stats::coef(ps_mod))
  )
}

# The stacked system of a binary exposure, ATE weights, and a weighted linear
# outcome model on the exposure alone, written out by hand and summed within
# clusters, in the parameter order `ipw()` stacks it: the propensity score
# coefficients, the outcome coefficients, the two counterfactual means, and
# their difference. deli applies CR1 to it by default.
hand_cluster_fit <- function(dat, ps_mod, outcome_mod, cluster, ...) {
  X_ps <- stats::model.matrix(ps_mod)
  X_out <- stats::model.matrix(outcome_mod)
  k <- ncol(X_ps)
  z <- dat$z
  yc <- dat$yc
  n <- nrow(dat)

  psi_unit <- function(theta) {
    alpha <- theta[seq_len(k)]
    beta <- theta[k + 1:2]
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
      rep(beta[[1]] - theta[[k + 3]], n),
      rep(beta[[1]] + beta[[2]] - theta[[k + 4]], n),
      rep(theta[[k + 4]] - theta[[k + 3]] - theta[[k + 5]], n)
    )
  }
  psi <- function(theta) deli::aggregate_efuncs(psi_unit(theta), cluster)

  beta_hat <- unname(stats::coef(outcome_mod))
  init <- c(
    unname(stats::coef(ps_mod)),
    beta_hat,
    beta_hat[[1]],
    sum(beta_hat),
    beta_hat[[2]]
  )
  deli::estimate(deli::MEstimator(stacked_equations = psi, init = init, ...))
}

# Run `code` with the solve in balanced coordinates either kept, as it is for a
# well-conditioned system, or refused so that the system is solved directly,
# and say which path the fit took.
on_solve_path <- function(code, path = c("balanced", "direct")) {
  path <- rlang::arg_match(path)
  balanced <- ipw_solve_balanced
  seen <- new.env(parent = emptyenv())
  seen$kept <- FALSE
  result <- with_mocked_bindings(
    code,
    ipw_solve_balanced = function(psi, init, ...) {
      if (identical(path, "direct")) {
        return(NULL)
      }
      out <- balanced(psi, init, ...)
      seen$kept <- !is.null(out)
      out
    }
  )
  list(result = result, balanced = seen$kept)
}

# ---- the identity: one unit per cluster -------------------------------------

test_that("one cluster per unit is the HC1 rescaling of the unclustered fit", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  n <- nrow(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    plain <- ipw(fits$ps_mod, fits$outcome_mod, se_method = method)
    by_unit <- ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .data = dat,
      .cluster = id,
      se_method = method
    )
    p <- cluster_n_params(method, fits$ps_mod, fits$outcome_mod, plain)

    # With every unit its own cluster, G = n and CR1 is n / (n - p).
    expect_equal(
      by_unit$estimates$estimate,
      plain$estimates$estimate,
      tolerance = 1e-10
    )
    expect_equal(
      cluster_vcov(by_unit),
      cluster_vcov(plain) * n / (n - p),
      tolerance = 1e-10
    )
    expect_equal(
      by_unit$estimates$std.err,
      plain$estimates$std.err * sqrt(n / (n - p)),
      tolerance = 1e-10
    )
  }
})

test_that("one cluster per unit reproduces the unclustered fit with no correction", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    plain <- ipw(fits$ps_mod, fits$outcome_mod, se_method = method)
    by_unit <- uncorrected(ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .data = dat,
      .cluster = id,
      se_method = method
    ))

    expect_equal(by_unit$estimates, plain$estimates, tolerance = 1e-10)
    expect_equal(cluster_vcov(by_unit), cluster_vcov(plain), tolerance = 1e-10)
  }
})

test_that("one cluster per unit reproduces the unclustered fit for a gaussian outcome", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat, "gaussian")
  n <- nrow(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    plain <- ipw(fits$ps_mod, fits$outcome_mod, se_method = method)
    by_unit <- uncorrected(ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .cluster = dat$id,
      se_method = method
    ))
    corrected <- ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .cluster = dat$id,
      se_method = method
    )
    p <- cluster_n_params(method, fits$ps_mod, fits$outcome_mod, plain)

    expect_equal(by_unit$estimates, plain$estimates, tolerance = 1e-10)
    expect_equal(
      corrected$estimates$std.err,
      plain$estimates$std.err * sqrt(n / (n - p)),
      tolerance = 1e-10
    )
  }
})

test_that("an unclustered fit takes no correction and keeps the normal reference", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    plain <- ipw(fits$ps_mod, fits$outcome_mod, se_method = method)
    est <- plain$estimates
    z_val <- stats::qnorm(0.975)

    expect_false(inherits(plain, "ipw_clustered"))
    expect_identical(
      est$p.value,
      2 * stats::pnorm(abs(est$z), lower.tail = FALSE)
    )
    expect_identical(est$ci.lower, est$estimate - z_val * est$std.err)
    if (identical(method, "mestimation")) {
      expect_null(plain$fit@applied_correction)
    }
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

test_that("a hand-built aggregated deli stack reproduces the clustered vcov on both solve paths", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat, "gaussian")
  hand <- hand_cluster_fit(dat, fits$ps_mod, fits$outcome_mod, dat$cl)
  hand_none <- hand_cluster_fit(
    dat,
    fits$ps_mod,
    fits$outcome_mod,
    dat$cl,
    finite_correction = "none"
  )

  # The oracle is deli's own default for an aggregated stack: CR1 over the
  # seven parameters of the system.
  expect_identical(hand@applied_correction, "CR1")
  expect_equal(
    hand@variance,
    hand_none@variance * cr1_factor(40, nrow(dat), 7),
    tolerance = 1e-10
  )

  for (path in c("balanced", "direct")) {
    run <- on_solve_path(
      ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl),
      path
    )
    result <- run$result

    # The balanced solve is the one a well-conditioned system keeps, and the
    # direct one is reached here only by refusing it.
    expect_identical(run$balanced, identical(path, "balanced"))
    expect_identical(result$fit@applied_correction, "CR1")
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
    # The propensity score and outcome blocks are stacked in the same order in
    # both systems, while `ipw()` stacks the means in its own order and reports
    # them in the order above.
    expect_equal(
      unname(result$fit@variance[1:4, 1:4]),
      unname(hand@variance[1:4, 1:4]),
      tolerance = 1e-6
    )
  }
})

test_that("a fixed-effect propensity model with more parameters than clusters matches the deli oracle", {
  dat <- sim_cluster(seed = 4102, n_clusters = 15, size = 24)
  ps_mod <- glm(z ~ x1 + factor(cl), data = dat, family = binomial())
  wts <- wt_ate(ps_mod)
  outcome_mod <- lm(yc ~ z, data = dat, weights = wts)
  hand <- hand_cluster_fit(dat, ps_mod, outcome_mod, dat$cl)

  # Twenty-one parameters over fifteen clusters, which CR1 is defined for.
  expect_length(hand@theta, 21L)
  expect_identical(hand@applied_correction, "CR1")

  for (path in c("balanced", "direct")) {
    result <- on_solve_path(
      ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl),
      path
    )$result

    expect_identical(result$fit@applied_correction, "CR1")
    expect_equal(
      result$estimates$estimate,
      unname(hand@theta[19:21]),
      tolerance = 1e-8
    )
    expect_equal(
      unname(cluster_vcov(result)),
      unname(hand@variance[19:21, 19:21]),
      tolerance = 1e-6
    )
  }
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
    type = "HC1"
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
    type = "HC1"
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

test_that("a column name held in a variable names the column", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  from_column <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  column_name <- "cl"
  from_variable <- ipw(
    fits$ps_mod,
    fits$outcome_mod,
    .data = dat,
    .cluster = column_name
  )
  expect_equal(from_variable$estimates, from_column$estimates)

  # A wrapper that forwards the name it was given reaches the same column.
  wrapper <- function(d, g) {
    ipw(fits$ps_mod, fits$outcome_mod, .data = d, .cluster = g)
  }
  expect_equal(wrapper(dat, "cl")$estimates, from_column$estimates)

  # A name held in a variable that is not a column is reported as the missing
  # column it names.
  absent <- "hospital_id"
  expect_error(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = absent),
    class = "propensity_ipw_cluster_arg_error"
  )
  expect_error(
    wrapper(dat, "hospital_id"),
    class = "propensity_ipw_cluster_arg_error"
  )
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
  by_unit <- uncorrected(
    ipw(ps_mod, outcome_mod, .data = dat, .by = v, .cluster = id)
  )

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
  by_unit <- uncorrected(ipw(ps_mod, outcome_mod, .cluster = dat$id))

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
  by_unit <- uncorrected(ipw(ps_mod, outcome_mod, .cluster = dat$id))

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
  by_unit <- uncorrected(ipw(models, outcome_mod, .cluster = dat$id))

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

test_that("a vector as long as .data is aligned by the rows .data is restricted to", {
  dat <- sim_cluster()
  dropped <- c(3L, 17L, 40L, 88L, 150L)
  dat$x1[dropped] <- NA
  complete <- dat[-dropped, ]

  # The models are fit to the complete rows, so neither records the rows
  # `.data` holds beyond them, and `.data` is restricted to the rows complete
  # over the columns the models read. The outcome model reads the exposure
  # alone, which is what the linearization takes.
  ps_mod <- glm(z ~ x1, data = complete, family = binomial())
  outcome_mod <- glm(
    y ~ z,
    data = complete,
    family = quasibinomial(),
    weights = wt_ate(ps_mod)
  )

  for (method in c("mestimation", "linearization", "robust")) {
    oracle <- ipw(
      ps_mod,
      outcome_mod,
      .data = complete,
      .cluster = cl,
      se_method = method
    )
    full_vector <- ipw(
      ps_mod,
      outcome_mod,
      .data = dat,
      .cluster = dat$cl,
      se_method = method
    )
    full_column <- ipw(
      ps_mod,
      outcome_mod,
      .data = dat,
      .cluster = cl,
      se_method = method
    )

    expect_equal(full_vector$estimates, oracle$estimates, tolerance = 1e-8)
    expect_equal(full_column$estimates, oracle$estimates, tolerance = 1e-8)
  }

  # Without `.data` there is no restriction to align by, and the longer
  # vector is refused.
  expect_error(
    ipw(ps_mod, outcome_mod, .cluster = dat$cl),
    class = "propensity_ipw_cluster_length_error"
  )
})

test_that("a vector as long as .data is aligned to the propensity model's rows", {
  dat <- sim_cluster()
  missing_outcome <- c(5L, 21L, 60L, 61L, 133L, 200L, 245L, 310L)
  missing_x <- c(9L, 77L, 140L)
  dat$yc[missing_outcome] <- NA
  dat$x1[missing_x] <- NA
  ps_data <- dat[-missing_x, ]

  # The propensity score model is fit to the rows with a covariate, which
  # include rows with no outcome, and `.data` holds the rows with no covariate
  # as well.
  ps_mod <- glm(
    z ~ x1,
    data = ps_data,
    family = binomial(),
    control = glm.control(epsilon = 1e-12, maxit = 100)
  )
  ps_data$w <- wt_ate(ps_mod)
  outcome_mod <- lm(yc ~ z, data = ps_data, weights = w)
  dat$w <- NA_real_
  dat$w[-missing_x] <- ps_data$w

  oracle <- ipw(
    ps_mod,
    outcome_mod,
    .data = ps_data,
    .cluster = cl,
    se_method = "linearization"
  )
  full_vector <- ipw(
    ps_mod,
    outcome_mod,
    .data = dat,
    .cluster = dat$cl,
    se_method = "linearization"
  )

  expect_equal(full_vector$estimates, oracle$estimates, tolerance = 1e-10)
})

# The rows the routes below are fit to: the complete cases of the simulated
# frame, which keeps the incomplete rows as `.data` would.
cluster_complete_cases <- function() {
  dat <- sim_cluster()
  dat$x1[c(3L, 17L, 40L, 88L, 150L)] <- NA
  list(dat = dat, complete = dat[stats::complete.cases(dat), ])
}

test_that("a vector as long as .data is aligned on the categorical route", {
  skip_if_not_installed("nnet")
  frames <- cluster_complete_cases()
  dat <- frames$dat
  complete <- frames$complete

  ps_mod <- nnet::multinom(a_cat ~ x1, data = complete, trace = FALSE)
  outcome_mod <- glm(
    y_cat ~ a_cat,
    data = complete,
    family = quasibinomial(),
    weights = wt_ate(
      predict(ps_mod, type = "probs"),
      complete$a_cat,
      exposure_type = "categorical"
    )
  )

  from_column <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
  from_vector <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = dat$cl)

  expect_equal(from_vector$estimates, from_column$estimates, tolerance = 1e-12)
})

test_that("a vector as long as .data is aligned on the continuous route", {
  frames <- cluster_complete_cases()
  dat <- frames$dat
  complete <- frames$complete

  ps_mod <- lm(dose ~ x1, data = complete)
  outcome_mod <- lm(y_dose ~ dose, data = complete, weights = wt_ate(ps_mod))

  from_column <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
  from_vector <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = dat$cl)

  expect_equal(from_vector$estimates, from_column$estimates, tolerance = 1e-12)
})

test_that("a vector as long as .data is aligned on the joint route", {
  frames <- cluster_complete_cases()
  dat <- frames$dat
  complete <- frames$complete

  ps_a <- glm(z ~ x1, data = complete, family = binomial())
  ps_e <- glm(e ~ x1 * z, data = complete, family = binomial())
  outcome_mod <- lm(
    y_joint ~ z * e,
    data = complete,
    weights = wt_joint(
      wt_ate(ps_a),
      wt_ate(ps_e),
      exposure_type = c("binary", "binary")
    )
  )
  models <- joint_wt_models(z = ps_a, e = ps_e)

  from_column <- ipw(models, outcome_mod, .data = dat, .cluster = cl)
  from_vector <- ipw(models, outcome_mod, .data = dat, .cluster = dat$cl)

  expect_equal(from_vector$estimates, from_column$estimates, tolerance = 1e-12)
})

test_that("a wrong-length vector is told a vector as long as .data is accepted", {
  dat <- sim_cluster()
  dropped <- c(3L, 17L, 40L, 88L, 150L)
  dat$x1[dropped] <- NA
  complete <- dat[-dropped, ]
  ps_mod <- glm(z ~ x1, data = complete, family = binomial())
  outcome_mod <- glm(
    y ~ z,
    data = complete,
    family = quasibinomial(),
    weights = wt_ate(ps_mod)
  )
  short <- dat$cl[-1]

  expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = short),
    class = "propensity_ipw_cluster_length_error"
  )
  expect_propensity_error(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = short)
  )
})

test_that("a vector both readings take but align differently is refused", {
  dat <- sim_cluster()
  given <- dat[1:318, ]
  incomplete <- c(3L, 17L)
  given$x1[incomplete] <- NA

  # The models are given 318 rows and drop two of them. `.data` holds the same
  # 318 rows with the two incomplete ones moved to the end, so it is restricted
  # to the same units in the same order and `ipw()` takes it with a column. A
  # vector as long as either frame, though, keeps different positions under
  # the two readings, and there is no saying which order its values are in.
  ps_mod <- glm(
    z ~ x1,
    data = given,
    family = binomial(),
    na.action = stats::na.exclude
  )
  given$w <- wt_ate(ps_mod)
  outcome_mod <- glm(y ~ z, data = given, family = quasibinomial(), weights = w)
  moved <- given[c(setdiff(seq_len(nrow(given)), incomplete), incomplete), ]

  from_column <- ipw(ps_mod, outcome_mod, .data = moved, .cluster = cl)
  expect_identical(from_column$n_clusters, 40L)

  ambiguous <- given$cl
  expect_error(
    ipw(ps_mod, outcome_mod, .data = moved, .cluster = ambiguous),
    class = "propensity_ipw_cluster_length_error"
  )
  expect_propensity_error(
    ipw(ps_mod, outcome_mod, .data = moved, .cluster = ambiguous)
  )

  # A vector of another length is not told that the ambiguous length is
  # accepted.
  short <- given$cl[-1]
  err <- expect_error(
    ipw(ps_mod, outcome_mod, .data = moved, .cluster = short),
    class = "propensity_ipw_cluster_length_error"
  )
  expect_no_match(conditionMessage(err), "also accepted")
  expect_propensity_error(
    ipw(ps_mod, outcome_mod, .data = moved, .cluster = short)
  )
})

test_that("a vector as long as .data and the frame the na.exclude models were given matches the column", {
  dat <- sim_cluster()
  dropped <- c(3L, 17L, 40L, 88L, 150L)
  dat$x1[dropped] <- NA

  # Both models are given the whole frame and drop the same rows, and `.data`
  # is that frame, so a vector as long as it is read at a length both longer
  # readings share and keeps the same rows under either.
  ps_mod <- glm(
    z ~ x1,
    data = dat,
    family = binomial(),
    na.action = stats::na.exclude
  )
  dat$w <- wt_ate(ps_mod)
  outcome_mod <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = w,
    na.action = stats::na.exclude
  )

  for (method in c("mestimation", "linearization", "robust")) {
    from_column <- ipw(
      ps_mod,
      outcome_mod,
      .data = dat,
      .cluster = cl,
      se_method = method
    )
    from_vector <- ipw(
      ps_mod,
      outcome_mod,
      .data = dat,
      .cluster = dat$cl,
      se_method = method
    )

    expect_identical(from_vector$n_clusters, 40L)
    expect_equal(
      from_vector$estimates,
      from_column$estimates,
      tolerance = 1e-12
    )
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
  # fit without the correction and its HC1 rescaling with it, n being every
  # row the propensity score model read.
  n <- nrow(dat)
  expect_equal(
    uncorrected(linearization(.cluster = id))$estimates,
    plain$estimates,
    tolerance = 1e-10
  )
  expect_equal(
    linearization(.cluster = id)$estimates$std.err,
    plain$estimates$std.err * sqrt(n / (n - 4)),
    tolerance = 1e-10
  )

  # The stacked system over the same rows, written by hand and summed within
  # clusters. A unit with no outcome enters the propensity score equations and
  # nothing else. The linearization divides its meat by n - 1 rather than n,
  # and its CR1 counts the outcome model's two coefficients and the propensity
  # score model's two, which here are as many as the hand-built system's four
  # parameters, so deli's default CR1 is the same correction.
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
  expect_identical(hand@applied_correction, "CR1")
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

# ---- the CR1 correction on every route --------------------------------------

test_that("every route but a continuous exposure scales the uncorrected cluster sandwich by CR1", {
  skip_if_not_installed("nnet")
  dat <- sim_cluster()
  n <- nrow(dat)
  dat$v <- factor(dat$x1 > 0, labels = c("low", "high"))

  ps_bin <- glm(z ~ x1 + v, data = dat, family = binomial())
  out_by <- lm(yc ~ z * v, data = dat, weights = wt_ate(ps_bin))
  ps_cat <- nnet::multinom(a_cat ~ x1, data = dat, trace = FALSE)
  out_cat <- glm(
    y_cat ~ a_cat,
    data = dat,
    family = quasibinomial(),
    weights = wt_ate(
      predict(ps_cat, type = "probs"),
      dat$a_cat,
      exposure_type = "categorical"
    )
  )
  ps_dose <- lm(dose ~ x1, data = dat)
  out_dose <- lm(y_dose ~ dose, data = dat, weights = wt_ate(ps_dose))
  ps_a <- glm(z ~ x1, data = dat, family = binomial())
  ps_e <- glm(e ~ x1 * z, data = dat, family = binomial())
  out_joint <- lm(
    y_joint ~ z * e,
    data = dat,
    weights = wt_joint(
      wt_ate(ps_a),
      wt_ate(ps_e),
      exposure_type = c("binary", "binary")
    )
  )
  models <- joint_wt_models(z = ps_a, e = ps_e)

  calls <- list(
    by = function() ipw(ps_bin, out_by, .data = dat, .by = v, .cluster = cl),
    categorical = function() ipw(ps_cat, out_cat, .data = dat, .cluster = cl),
    joint = function() ipw(models, out_joint, .data = dat, .cluster = cl)
  )

  for (route in names(calls)) {
    corrected <- calls[[route]]()
    plain <- uncorrected(calls[[route]]())
    p <- length(corrected$fit@theta)

    expect_identical(corrected$fit@applied_correction, "CR1")
    expect_equal(
      cluster_vcov(corrected),
      cluster_vcov(plain) * cr1_factor(40, n, p),
      tolerance = 1e-6
    )
  }

  # A continuous exposure carries the delete-one-cluster variance instead,
  # which `test-ipw-jackknife.R` checks against its own computation.
  continuous <- ipw(ps_dose, out_dose, .data = dat, .cluster = cl)
  expect_identical(continuous$fit@applied_correction, "CR3")
})

test_that("the clustered linearization is its sample-covariance reading scaled by CR1", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  n <- nrow(dat)

  clustered <- ipw(
    fits$ps_mod,
    fits$outcome_mod,
    .data = dat,
    .cluster = cl,
    se_method = "linearization"
  )
  plain <- uncorrected(ipw(
    fits$ps_mod,
    fits$outcome_mod,
    .data = dat,
    .cluster = cl,
    se_method = "linearization"
  ))

  # The correction counts the outcome model's coefficients and the propensity
  # score model's, whose estimation this route accounts for.
  p <- length(stats::coef(fits$outcome_mod)) + length(stats::coef(fits$ps_mod))
  expect_equal(
    cluster_vcov(clustered),
    cluster_vcov(plain) * cr1_factor(40, n, p),
    tolerance = 1e-12
  )
})

test_that("the clustered linearization matches a hand-computed influence-function variance", {
  dat <- sim_cluster()
  ps_mod <- glm(
    z ~ x1,
    data = dat,
    family = binomial(),
    control = glm.control(epsilon = 1e-12, maxit = 100)
  )
  outcome_mod <- lm(yc ~ z, data = dat, weights = wt_ate(ps_mod))
  n <- nrow(dat)

  # The estimating functions of the propensity score model and the weighted
  # outcome model, one column per unit, written out by hand.
  X_ps <- cbind(1, dat$x1)
  X_out <- cbind(1, dat$z)
  psi_unit <- function(theta) {
    e <- plogis(drop(X_ps %*% theta[1:2]))
    w <- dat$z / e + (1 - dat$z) / (1 - e)
    resid <- dat$yc - drop(X_out %*% theta[3:4])
    rbind(t((dat$z - e) * X_ps), t(w * resid * X_out))
  }
  theta <- c(unname(stats::coef(ps_mod)), unname(stats::coef(outcome_mod)))

  # The derivative of the mean estimating function, by central differences,
  # and the influence function of each parameter, one row per unit.
  step <- 1e-6
  jacobian <- vapply(
    seq_along(theta),
    function(j) {
      h <- replace(numeric(length(theta)), j, step)
      (rowMeans(psi_unit(theta + h)) - rowMeans(psi_unit(theta - h))) /
        (2 * step)
    },
    numeric(length(theta))
  )
  influence <- -t(solve(jacobian, psi_unit(theta)))

  # The two means and their difference are the intercept, the intercept plus
  # the slope, and the slope of the saturated outcome model.
  contrasts <- cbind(c(0, 0, 1, 0), c(0, 0, 1, 1), c(0, 0, 0, 1))
  effect_influence <- influence %*% contrasts

  # The sample-covariance reading of the influence values, summed within each
  # cluster before they are squared and scaled by CR1 over the two outcome and
  # two propensity score coefficients.
  centered <- sweep(effect_influence, 2L, colMeans(effect_influence))
  meat <- matrix(0, 3, 3)
  for (g in unique(dat$cl)) {
    total <- colSums(centered[dat$cl == g, , drop = FALSE])
    meat <- meat + tcrossprod(total)
  }
  V <- meat / (n * (n - 1)) * cr1_factor(40, n, 4)

  clustered <- ipw(
    ps_mod,
    outcome_mod,
    .data = dat,
    .cluster = cl,
    se_method = "linearization"
  )

  expect_equal(clustered$estimates$std.err, sqrt(diag(V)), tolerance = 1e-6)
})

test_that("a cluster vector of the wrong length over the propensity model's rows errors", {
  dat <- sim_cluster()
  dat$yc[c(5L, 21L, 60L)] <- NA
  dat$x1[c(9L, 77L)] <- NA
  ps_mod <- glm(
    z ~ x1,
    data = dat,
    family = binomial(),
    na.action = stats::na.exclude
  )
  dat$w <- wt_ate(ps_mod)
  outcome_mod <- lm(yc ~ z, data = dat, weights = w)
  short <- dat$cl[-1]

  expect_error(
    ipw(
      ps_mod,
      outcome_mod,
      .data = dat,
      .cluster = short,
      se_method = "linearization"
    ),
    class = "propensity_ipw_cluster_length_error"
  )
  expect_propensity_error(
    ipw(
      ps_mod,
      outcome_mod,
      .data = dat,
      .cluster = short,
      se_method = "linearization"
    )
  )
})

# ---- inference on t(G - 1) --------------------------------------------------

test_that("clustered intervals and p-values are referred to t on G - 1 degrees of freedom", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    for (level in c(0.95, 0.9)) {
      result <- ipw(
        fits$ps_mod,
        fits$outcome_mod,
        .data = dat,
        .cluster = cl,
        conf_level = level,
        se_method = method
      )
      est <- result$estimates
      t_val <- stats::qt(1 - (1 - level) / 2, df = 39)

      expect_equal(est$ci.lower, est$estimate - t_val * est$std.err)
      expect_equal(est$ci.upper, est$estimate + t_val * est$std.err)
      expect_equal(est$p.value, 2 * stats::pt(-abs(est$z), df = 39))
      expect_equal(est$conf.level, rep(level, nrow(est)))
    }
  }
})

test_that("the M-estimation reference matches the one deli reports for the stack", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat, "gaussian")
  hand <- hand_cluster_fit(dat, fits$ps_mod, fits$outcome_mod, dat$cl)
  result <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  expect_equal(
    unname(as.matrix(result$estimates[c("ci.lower", "ci.upper")])),
    unname(stats::confint(hand)[5:7, ]),
    tolerance = 1e-6
  )
})

test_that("t(G - 1) holds for .by, categorical, continuous, and joint results", {
  skip_if_not_installed("nnet")
  dat <- sim_cluster()
  dat$v <- factor(dat$x1 > 0, labels = c("low", "high"))
  ps_bin <- glm(z ~ x1 + v, data = dat, family = binomial())
  out_by <- lm(yc ~ z * v, data = dat, weights = wt_ate(ps_bin))
  ps_cat <- nnet::multinom(a_cat ~ x1, data = dat, trace = FALSE)
  out_cat <- glm(
    y_cat ~ a_cat,
    data = dat,
    family = quasibinomial(),
    weights = wt_ate(
      predict(ps_cat, type = "probs"),
      dat$a_cat,
      exposure_type = "categorical"
    )
  )
  ps_dose <- lm(dose ~ x1, data = dat)
  out_dose <- lm(y_dose ~ dose, data = dat, weights = wt_ate(ps_dose))
  ps_a <- glm(z ~ x1, data = dat, family = binomial())
  ps_e <- glm(e ~ x1 * z, data = dat, family = binomial())
  out_joint <- lm(
    y_joint ~ z * e,
    data = dat,
    weights = wt_joint(
      wt_ate(ps_a),
      wt_ate(ps_e),
      exposure_type = c("binary", "binary")
    )
  )

  results <- list(
    ipw(ps_bin, out_by, .data = dat, .by = v, .cluster = cl),
    ipw(ps_cat, out_cat, .data = dat, .cluster = cl),
    ipw(ps_dose, out_dose, .data = dat, .cluster = cl),
    ipw(
      joint_wt_models(z = ps_a, e = ps_e),
      out_joint,
      .data = dat,
      .cluster = cl
    )
  )

  t_val <- stats::qt(0.975, df = 39)
  for (result in results) {
    est <- result$estimates
    expect_equal(est$ci.lower, est$estimate - t_val * est$std.err)
    expect_equal(est$p.value, 2 * stats::pt(-abs(est$z), df = 39))
  }
})

test_that("tidy() and confint() rebuild clustered intervals on t(G - 1) at any level", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    result <- ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .data = dat,
      .cluster = cl,
      se_method = method
    )
    est <- result$estimates

    for (level in c(0.95, 0.8)) {
      t_val <- stats::qt(1 - (1 - level) / 2, df = 39)
      lower <- est$estimate - t_val * est$std.err
      upper <- est$estimate + t_val * est$std.err

      tidied <- generics::tidy(result, conf.int = TRUE, conf.level = level)
      expect_equal(tidied$conf.low, lower)
      expect_equal(tidied$conf.high, upper)
      expect_equal(tidied$p.value, est$p.value)

      limits <- stats::confint(result, level = level)
      expect_equal(unname(limits[, 1]), lower)
      expect_equal(unname(limits[, 2]), upper)
    }

    # The ratios move to their natural scale after the interval is built.
    tidied <- generics::tidy(
      result,
      conf.int = TRUE,
      conf.level = 0.8,
      exponentiate = TRUE
    )
    ratio <- est$effect == "log(rr)"
    t_val <- stats::qt(0.9, df = 39)
    expect_equal(
      tidied$conf.low[ratio],
      exp(est$estimate[ratio] - t_val * est$std.err[ratio])
    )
  }
})

test_that("as.data.frame() rebuilds at the default level a result stored at another", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  result <- ipw(
    fits$ps_mod,
    fits$outcome_mod,
    .data = dat,
    .cluster = cl,
    conf_level = 0.9
  )
  est <- result$estimates
  t_val <- stats::qt(0.975, df = 39)

  # No level is named, so the interval is built at the default 0.95 rather
  # than at the 0.9 the result was fit at, on the same t(G - 1).
  frame <- as.data.frame(result, conf.int = TRUE)
  expect_equal(frame$conf.low, est$estimate - t_val * est$std.err)
  expect_equal(frame$conf.high, est$estimate + t_val * est$std.err)
  expect_equal(frame$p.value, est$p.value)
})

test_that("a clustered dose-basis result is referred to t(G - 1)", {
  dat <- sim_cluster()
  ps_dose <- lm(dose ~ x1, data = dat)
  outcome_mods <- list(
    lm(y_dose ~ poly(dose, 2), data = dat, weights = wt_ate(ps_dose)),
    lm(y_dose ~ dose + I(dose^2), data = dat, weights = wt_ate(ps_dose))
  )

  for (outcome_mod in outcome_mods) {
    result <- ipw(ps_dose, outcome_mod, .data = dat, .cluster = cl)
    est <- result$estimates

    # A basis has only the conditional reading, which is referred to the same
    # t(G - 1) as the marginal one, so what the result stores is what it
    # reports.
    t_val <- stats::qt(0.975, df = 39)
    expect_equal(
      est$ci.lower,
      est$estimate - t_val * est$std.err,
      tolerance = 1e-12
    )
    expect_equal(
      est$ci.upper,
      est$estimate + t_val * est$std.err,
      tolerance = 1e-12
    )
    expect_equal(
      est$p.value,
      2 * stats::pt(-abs(est$z), df = 39),
      tolerance = 1e-12
    )

    tidied <- generics::tidy(result, conf.int = TRUE)
    rows <- match(est$contrast, tidied$term)
    expect_equal(tidied$estimate[rows], est$estimate, tolerance = 1e-12)
    expect_equal(tidied$std.error[rows], est$std.err, tolerance = 1e-12)
    expect_equal(tidied$conf.low[rows], est$ci.lower, tolerance = 1e-12)
    expect_equal(tidied$conf.high[rows], est$ci.upper, tolerance = 1e-12)
    expect_equal(tidied$p.value[rows], est$p.value, tolerance = 1e-12)

    limits <- stats::confint(result)
    expect_equal(
      unname(limits[est$contrast, 1]),
      est$ci.lower,
      tolerance = 1e-12
    )
    expect_equal(
      unname(limits[est$contrast, 2]),
      est$ci.upper,
      tolerance = 1e-12
    )

    # At another level, both surfaces rebuild on the same reference.
    t_80 <- stats::qt(0.9, df = 39)
    tidied <- generics::tidy(result, conf.int = TRUE, conf.level = 0.8)
    rows <- match(est$contrast, tidied$term)
    expect_equal(
      tidied$conf.low[rows],
      est$estimate - t_80 * est$std.err,
      tolerance = 1e-12
    )
    expect_equal(
      tidied$conf.high[rows],
      est$estimate + t_80 * est$std.err,
      tolerance = 1e-12
    )
    limits <- stats::confint(result, level = 0.8)
    expect_equal(
      unname(limits[est$contrast, 1]),
      est$estimate - t_80 * est$std.err,
      tolerance = 1e-12
    )
    expect_equal(
      unname(limits[est$contrast, 2]),
      est$estimate + t_80 * est$std.err,
      tolerance = 1e-12
    )

    expect_identical(stats::df.residual(result), 39L)
  }
})

# ---- the conditional reading ------------------------------------------------

# The conditional reading of `result`, checked against t on `df` degrees of
# freedom on the three surfaces that report it: `tidy()`, `as.data.frame()`,
# and `confint()`. `effects` is passed to each of them, and `NULL` reads the
# reading the result records. The estimates are the outcome model's
# coefficients and the standard errors come from the covariance the result
# carries for them.
expect_conditional_on_t <- function(
  result,
  effects = NULL,
  df = 39,
  levels = c(0.95, 0.8)
) {
  co <- stats::coef(result, effects = "conditional")
  se <- sqrt(diag(stats::vcov(result, effects = "conditional")))[names(co)]
  statistic <- unname(co / se)
  p_value <- 2 * stats::pt(-abs(statistic), df = df)

  for (level in levels) {
    t_val <- stats::qt(1 - (1 - level) / 2, df = df)
    lower <- unname(co - t_val * se)
    upper <- unname(co + t_val * se)

    tidied <- generics::tidy(
      result,
      conf.int = TRUE,
      conf.level = level,
      effects = effects
    )
    frame <- as.data.frame(
      result,
      conf.int = TRUE,
      conf.level = level,
      effects = effects
    )
    for (table in list(tidied, frame)) {
      expect_identical(table$term, names(co))
      expect_equal(table$estimate, unname(co), tolerance = 1e-12)
      expect_equal(table$std.error, unname(se), tolerance = 1e-12)
      expect_equal(table$statistic, statistic, tolerance = 1e-12)
      expect_equal(table$p.value, p_value, tolerance = 1e-12)
      expect_equal(table$conf.low, lower, tolerance = 1e-12)
      expect_equal(table$conf.high, upper, tolerance = 1e-12)
    }

    limits <- stats::confint(result, level = level, effects = effects)
    expect_identical(rownames(limits), names(co))
    expect_equal(unname(limits[, 1]), lower, tolerance = 1e-12)
    expect_equal(unname(limits[, 2]), upper, tolerance = 1e-12)
  }
}

# A clustered result on each route that has a conditional reading: a binary
# exposure, one estimated within subgroups, a categorical exposure, a
# continuous exposure's slope, and a joint exposure.
cluster_route_results <- function(dat) {
  dat$v <- factor(dat$x1 > 0, labels = c("low", "high"))
  fits <- fit_cluster_binary(dat)
  ps_bin <- glm(z ~ x1 + v, data = dat, family = binomial())
  out_by <- lm(yc ~ z * v, data = dat, weights = wt_ate(ps_bin))
  ps_cat <- nnet::multinom(a_cat ~ x1, data = dat, trace = FALSE)
  out_cat <- glm(
    y_cat ~ a_cat,
    data = dat,
    family = quasibinomial(),
    weights = wt_ate(
      predict(ps_cat, type = "probs"),
      dat$a_cat,
      exposure_type = "categorical"
    )
  )
  ps_dose <- lm(dose ~ x1, data = dat)
  out_dose <- lm(y_dose ~ dose, data = dat, weights = wt_ate(ps_dose))
  ps_a <- glm(z ~ x1, data = dat, family = binomial())
  ps_e <- glm(e ~ x1 * z, data = dat, family = binomial())
  out_joint <- lm(
    y_joint ~ z * e,
    data = dat,
    weights = wt_joint(
      wt_ate(ps_a),
      wt_ate(ps_e),
      exposure_type = c("binary", "binary")
    )
  )

  list(
    binary = ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl),
    by = ipw(ps_bin, out_by, .data = dat, .by = v, .cluster = cl),
    categorical = ipw(ps_cat, out_cat, .data = dat, .cluster = cl),
    continuous = ipw(ps_dose, out_dose, .data = dat, .cluster = cl),
    joint = ipw(
      joint_wt_models(z = ps_a, e = ps_e),
      out_joint,
      .data = dat,
      .cluster = cl
    )
  )
}

test_that("conditional intervals and p-values are on t(G - 1) on the binary route", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  result <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  expect_conditional_on_t(as_conditional(result))
  expect_conditional_on_t(result, effects = "conditional")
})

test_that("conditional intervals and p-values are on t(G - 1) on every route", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_cluster()

  for (result in cluster_route_results(dat)) {
    expect_conditional_on_t(as_conditional(result))
    expect_conditional_on_t(result, effects = "conditional")
  }
})

test_that("a result built in the conditional reading is on t(G - 1)", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  marginal <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  conditional <- ipw(
    fits$ps_mod,
    fits$outcome_mod,
    .data = dat,
    .cluster = cl,
    effects = "conditional"
  )

  expect_conditional_on_t(conditional)
  expect_identical(
    generics::tidy(as_marginal(conditional), conf.int = TRUE),
    generics::tidy(marginal, conf.int = TRUE)
  )
})

test_that("exponentiated conditional intervals are built on t(G - 1)", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  result <- as_conditional(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  )
  co <- stats::coef(result)
  se <- sqrt(diag(stats::vcov(result)))[names(co)]
  t_val <- stats::qt(0.95, df = 39)

  tidied <- generics::tidy(
    result,
    conf.int = TRUE,
    conf.level = 0.9,
    exponentiate = TRUE
  )
  expect_equal(tidied$estimate, unname(exp(co)), tolerance = 1e-12)
  expect_equal(tidied$std.error, unname(se), tolerance = 1e-12)
  expect_equal(
    tidied$conf.low,
    unname(exp(co - t_val * se)),
    tolerance = 1e-12
  )
  expect_equal(
    tidied$conf.high,
    unname(exp(co + t_val * se)),
    tolerance = 1e-12
  )
  expect_equal(
    tidied$p.value,
    2 * stats::pt(-abs(unname(co / se)), df = 39),
    tolerance = 1e-12
  )
})

test_that("the conditional surfaces keep their rows, columns, and covariance", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  clustered <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  result <- as_conditional(clustered)
  co <- stats::coef(result)
  se <- sqrt(diag(stats::vcov(result)))[names(co)]
  t_val <- stats::qt(0.975, df = 39)

  limits <- stats::confint(result, parm = "z")
  expect_identical(rownames(limits), "z")
  expect_equal(
    unname(limits[1, ]),
    unname(co[["z"]] + c(-1, 1) * t_val * se[["z"]]),
    tolerance = 1e-12
  )

  plain <- as_conditional(ipw(fits$ps_mod, fits$outcome_mod))
  expect_identical(
    names(as.data.frame(result, conf.int = TRUE)),
    names(as.data.frame(plain, conf.int = TRUE))
  )

  frame <- as.data.frame(result)
  expect_false("conf.low" %in% names(frame))
  expect_identical(
    attr(frame, "ipw_vcov"),
    stats::vcov(clustered, effects = "conditional")
  )
})

test_that("a fixed-effect propensity model is referred to t(G - 1) in both readings", {
  dat <- sim_cluster(seed = 4102, n_clusters = 15, size = 24)
  ps_mod <- glm(z ~ x1 + factor(cl), data = dat, family = binomial())
  outcome_mod <- lm(yc ~ z, data = dat, weights = wt_ate(ps_mod))
  result <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)

  # The clusters less the parameters of the stack would be negative.
  expect_gt(length(stats::coef(result$fit)), result$n_clusters)

  for (reading in list(result, as_conditional(result))) {
    expect_identical(stats::df.residual(reading), 14L)
    expect_identical(generics::glance(reading)$df.residual, 14L)
  }

  est <- result$estimates
  expect_equal(
    est$ci.lower,
    est$estimate - stats::qt(0.975, df = 14) * est$std.err,
    tolerance = 1e-12
  )
  expect_conditional_on_t(as_conditional(result), df = 14, levels = 0.95)
})

test_that("the two readings agree where they report one number", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat, "gaussian")
  result <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  # With a linear outcome model on the exposure alone, the coefficient on the
  # exposure is the difference in the counterfactual means, so the two
  # readings report one estimate and one interval for it.
  diff <- grep("^diff", names(stats::coef(result)), value = TRUE)
  expect_equal(
    unname(stats::confint(result, effects = "conditional")["z", ]),
    unname(stats::confint(result)[diff, ]),
    tolerance = 1e-6
  )
})

test_that("unclustered and uncorrected results keep the normal conditional reference", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  expect_conditional_on_normal <- function(result) {
    co <- stats::coef(result)
    se <- sqrt(diag(stats::vcov(result)))[names(co)]
    z_val <- stats::qnorm(0.975)
    tidied <- generics::tidy(result, conf.int = TRUE)
    expect_equal(tidied$conf.low, unname(co - z_val * se), tolerance = 1e-12)
    expect_equal(tidied$conf.high, unname(co + z_val * se), tolerance = 1e-12)
    expect_equal(
      tidied$p.value,
      2 * stats::pnorm(-abs(unname(co / se))),
      tolerance = 1e-12
    )
  }

  expect_conditional_on_normal(
    as_conditional(ipw(fits$ps_mod, fits$outcome_mod))
  )

  raw <- uncorrected(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  )
  expect_false(inherits(raw, "ipw_clustered"))
  expect_conditional_on_normal(as_conditional(raw))
})

test_that("the conditional surfaces refuse what an unclustered result refuses", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  result <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  expect_error(
    as.data.frame(as_conditional(result), conf.level = 2),
    class = "causalgenerics_invalid_argument_conf.level"
  )

  for (method in c("linearization", "robust")) {
    diagnostic <- ipw(
      fits$ps_mod,
      fits$outcome_mod,
      .data = dat,
      .cluster = cl,
      se_method = method
    )
    expect_error(
      generics::tidy(diagnostic, effects = "conditional"),
      class = "propensity_no_conditional_vcov_error"
    )
  }
})

test_that("the reference helpers read G - 1 from the record and the result", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  plain <- ipw(fits$ps_mod, fits$outcome_mod)
  clustered <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  expect_null(ipw_reference_df(plain))
  expect_null(ipw_reference_df(as_conditional(plain)))
  expect_identical(ipw_reference_df(clustered), 39L)
  expect_identical(ipw_reference_df(as_conditional(clustered)), 39L)

  expect_null(ipw_cluster_reference_df(NULL))
  expect_null(
    ipw_cluster_reference_df(list(n_clusters = 12L, correction = "none"))
  )
  expect_identical(
    ipw_cluster_reference_df(list(n_clusters = 12L, correction = "CR1")),
    11L
  )
  expect_identical(
    ipw_cluster_reference_df(list(n_clusters = 12L, correction = "CR3")),
    11L
  )

  table <- ipw_conditional_table(as_conditional(clustered))
  expect_identical(table$estimate, stats::coef(fits$outcome_mod))
  expect_identical(table$df, 39L)
  expect_equal(
    table$p.value,
    2 * stats::pt(-abs(table$statistic), df = 39),
    tolerance = 1e-12
  )

  table <- ipw_conditional_table(as_conditional(plain))
  expect_null(table$df)
  expect_equal(
    table$p.value,
    2 * stats::pnorm(-abs(table$statistic)),
    tolerance = 1e-12
  )
})

# ---- printing ---------------------------------------------------------------

test_that("printing a clustered result names the clusters and the reference", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  last_line <- function(x) {
    out <- utils::capture.output(print(x))
    out[[length(out)]]
  }

  marginal <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  expect_snapshot(print(marginal))
  expect_identical(
    last_line(marginal),
    paste0(
      "Clustered standard errors: 40 clusters, CR1 correction; ",
      "intervals and p-values use t(39)"
    )
  )

  # The conditional reading is referred to the same t(G - 1), and its table
  # says so in its column names.
  conditional <- as_conditional(marginal)
  expect_snapshot(print(conditional))
  expect_identical(
    last_line(conditional),
    paste0(
      "Clustered standard errors: 40 clusters, CR1 correction; ",
      "intervals and p-values use t(39)"
    )
  )
  out <- utils::capture.output(print(conditional))
  expect_true(any(grepl("t value", out, fixed = TRUE)))
  expect_true(any(grepl("Pr(>|t|)", out, fixed = TRUE)))
  expect_false(any(grepl("z value", out, fixed = TRUE)))

  # Everything above the table is what an unclustered result prints.
  heading <- "Conditional estimates (outcome model):"
  plain_out <- utils::capture.output(
    print(as_conditional(ipw(fits$ps_mod, fits$outcome_mod)))
  )
  expect_identical(
    out[seq_len(match(heading, out))],
    plain_out[seq_len(match(heading, plain_out))]
  )

  # A dose basis reports only the conditional reading, on the same reference,
  # with the delete-one-cluster variance of a continuous exposure.
  ps_dose <- lm(dose ~ x1, data = dat)
  dose_basis <- ipw(
    ps_dose,
    lm(y_dose ~ poly(dose, 2), data = dat, weights = wt_ate(ps_dose)),
    .data = dat,
    .cluster = cl
  )
  expect_identical(
    last_line(dose_basis),
    paste0(
      "Clustered standard errors: 40 clusters, delete-one-cluster (CR3) ",
      "variance; intervals and p-values use t(39)"
    )
  )

  # A conditional reading that reports no standard errors says nothing of
  # them.
  linearization <- ipw(
    fits$ps_mod,
    fits$outcome_mod,
    .data = dat,
    .cluster = cl,
    se_method = "linearization"
  )
  conditional <- utils::capture.output(print(as_conditional(linearization)))
  expect_false(any(grepl("Clustered", conditional)))

  # The robust diagnostic names itself after the clusters.
  robust <- ipw(
    fits$ps_mod,
    fits$outcome_mod,
    .data = dat,
    .cluster = cl,
    se_method = "robust"
  )
  out <- utils::capture.output(print(robust))
  expect_true(any(grepl("^Clustered standard errors: 40 clusters", out)))
  expect_match(
    out[[length(out)]],
    "a diagnostic that treats the weights as known"
  )

  # An unclustered result prints no such line.
  plain <- utils::capture.output(print(ipw(fits$ps_mod, fits$outcome_mod)))
  expect_false(any(grepl("Clustered", plain)))
})

# The conditional print of a clustered result reports t statistics and their
# p-values, and above its table prints what the same result without `.cluster`
# prints.
expect_conditional_print_on_t <- function(clustered, plain) {
  out <- utils::capture.output(print(as_conditional(clustered)))
  expect_true(any(grepl("t value", out, fixed = TRUE)))
  expect_true(any(grepl("Pr(>|t|)", out, fixed = TRUE)))
  expect_false(any(grepl("z value", out, fixed = TRUE)))

  heading <- "Conditional estimates (outcome model):"
  plain_out <- utils::capture.output(print(as_conditional(plain)))
  expect_true(heading %in% out)
  expect_identical(
    out[seq_len(match(heading, out))],
    plain_out[seq_len(match(heading, plain_out))]
  )
}

test_that("the conditional print of a clustered categorical result uses t", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_cluster()
  ps_cat <- nnet::multinom(a_cat ~ x1, data = dat, trace = FALSE)
  outcome_mod <- glm(
    y_cat ~ a_cat,
    data = dat,
    family = quasibinomial(),
    weights = wt_ate(ps_cat)
  )

  expect_conditional_print_on_t(
    ipw(ps_cat, outcome_mod, .data = dat, .cluster = cl),
    ipw(ps_cat, outcome_mod, .data = dat)
  )
})

test_that("the conditional print of a clustered joint result uses t", {
  skip_on_cran()
  dat <- sim_cluster()
  ps_a <- glm(z ~ x1, data = dat, family = binomial())
  ps_e <- glm(e ~ x1 * z, data = dat, family = binomial())
  outcome_mod <- lm(
    y_joint ~ z * e,
    data = dat,
    weights = wt_joint(
      wt_ate(ps_a),
      wt_ate(ps_e),
      exposure_type = c("binary", "binary")
    )
  )
  models <- joint_wt_models(z = ps_a, e = ps_e)

  expect_conditional_print_on_t(
    ipw(models, outcome_mod, .data = dat, .cluster = cl),
    ipw(models, outcome_mod, .data = dat)
  )
})

test_that("printing the conditional table of a marginal reading is an internal error", {
  dat <- sim_cluster()
  fits <- fit_cluster_binary(dat)
  marginal <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)

  expect_error(
    utils::capture.output(print_ipw_clustered_conditional(marginal)),
    class = "propensity_internal_error"
  )
})

# ---- the residual degrees of freedom ----------------------------------------

test_that("a clustered result reports G - 1 residual degrees of freedom", {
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

    expect_s3_class(clustered, "ipw_clustered")
    expect_s3_class(clustered, "ipw")
    expect_identical(stats::df.residual(clustered), 39L)
    expect_identical(generics::glance(clustered)$df.residual, 39L)

    # The unclustered result reports what it always did.
    expected <- if (identical(method, "mestimation")) {
      as.integer(plain$fit@n_obs - length(plain$fit@theta))
    } else {
      NA_integer_
    }
    expect_identical(stats::df.residual(plain), expected)
  }
})

test_that("a fixed-effect fit reports G - 1 rather than a negative count", {
  dat <- sim_cluster(seed = 4102, n_clusters = 15, size = 24)
  ps_mod <- glm(z ~ x1 + factor(cl), data = dat, family = binomial())
  outcome_mod <- lm(yc ~ z, data = dat, weights = wt_ate(ps_mod))

  result <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)

  # The stacked fit has more parameters than there are clusters, so the
  # clusters less the parameters would be negative.
  expect_gt(length(stats::coef(result$fit)), result$n_clusters)
  expect_identical(stats::df.residual(result), 14L)
})

test_that("pool_ipw() reads G - 1 as the complete-data degrees of freedom", {
  skip_if_not_installed("mice")
  skip_on_cran()
  dat <- sim_cluster(seed = 4103, n_clusters = 15, size = 20)
  withr::local_seed(4104)
  dat$x1[sample(nrow(dat), 40)] <- NA
  imp <- mice::mice(
    dat[c("cl", "x1", "z", "yc", "dose", "y_dose")],
    m = 3,
    print = FALSE,
    seed = 4105
  )

  # The pooled degrees of freedom are below the complete-data ones, and the
  # pooled intervals are built on them.
  expect_pooled_on_t <- function(pooled) {
    est <- pooled$estimates
    expect_identical(as.numeric(pooled$dfcom), 14)
    expect_true(all(is.finite(est$df)))
    expect_true(all(est$df > 0))
    expect_true(all(est$df <= 14))
    expect_equal(
      est$ci.lower,
      est$estimate - stats::qt(0.975, df = est$df) * est$std.err,
      tolerance = 1e-12
    )
  }

  for (fixed_effect in c(FALSE, TRUE)) {
    fits <- lapply(seq_len(3), function(i) {
      completed <- mice::complete(imp, i)
      ps_formula <- if (fixed_effect) z ~ x1 + factor(cl) else z ~ x1
      ps_mod <- glm(ps_formula, data = completed, family = binomial())
      outcome_mod <- lm(yc ~ z, data = completed, weights = wt_ate(ps_mod))
      ipw(ps_mod, outcome_mod, .data = completed, .cluster = cl)
    })

    expect_pooled_on_t(pool_ipw(fits))
    expect_pooled_on_t(pool_ipw(fits, effects = "conditional"))
    expect_pooled_on_t(pool_ipw(lapply(fits, as_conditional)))
    expect_identical(as.numeric(generics::glance(pool_ipw(fits))$dfcom), 14)

    analyses <- mice::as.mira(lapply(fits, as_conditional))
    expect_true(all(mice::pool(analyses)$pooled$dfcom == 14))
  }

  dose_fits <- lapply(seq_len(3), function(i) {
    completed <- mice::complete(imp, i)
    ps_dose <- lm(dose ~ x1, data = completed)
    outcome_mod <- lm(
      y_dose ~ poly(dose, 2),
      data = completed,
      weights = wt_ate(ps_dose)
    )
    ipw(ps_dose, outcome_mod, .data = completed, .cluster = cl)
  })
  expect_identical(as.numeric(pool_ipw(dose_fits)$dfcom), 14)
})

# ---- parameters with no clustered variance --------------------------------

# Some parameters of a clustered stack have a clustered variance of zero: their
# influence sums to zero within every cluster. The coefficients of a fixed
# effect per cluster come close to that, and the coefficient on a unit covariate
# beside its cluster mean under a treatment the whole cluster shares is exactly
# there. Their standard errors are rounding at any step, so the check that the
# variance is resolved reads only the parameters a clustered result reports.

# Small clusters with a binary covariate, a cluster effect in the treatment and
# the outcome, and the clusters with a single arm dropped, so that every fixed
# effect has a finite estimate.
sim_cluster_fe <- function(seed, n_clusters = 60, size = 5) {
  withr::local_seed(seed)
  cl <- rep(seq_len(n_clusters), each = size)
  u <- rnorm(n_clusters)[cl]
  b <- rbinom(length(cl), 1, 0.5)
  z <- rbinom(length(cl), 1, plogis(-0.2 + 0.4 * b + 0.6 * u))
  y <- 1 + 0.5 * z + 0.3 * b + u + rnorm(length(cl))
  dat <- data.frame(cl, b, z, y)
  share <- stats::ave(dat$z, dat$cl)
  dat[share > 0 & share < 1, ]
}

fit_cluster_fe <- function(dat, wt_fn = wt_ate) {
  ps_mod <- glm(z ~ b + factor(cl), data = dat, family = binomial())
  dat$w <- wt_fn(ps_mod)
  outcome_mod <- lm(y ~ z, data = dat, weights = w)
  ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
}

expect_finite_effect_se <- function(result, label = NULL) {
  se <- result$estimates$std.err
  expect_true(all(is.finite(se)), label = label)
  expect_true(all(se > 0), label = label)
}

test_that("a fixed-effect propensity model of small clusters has clustered standard errors", {
  for (seed in c(1, 2, 4, 5)) {
    result <- fit_cluster_fe(sim_cluster_fe(seed))
    expect_s3_class(result, "ipw_clustered")
    expect_finite_effect_se(result, label = paste("seed", seed))
  }
})

test_that("ATT and ATO weights from a fixed-effect model have clustered standard errors", {
  for (seed in c(1, 2)) {
    dat <- sim_cluster_fe(seed)
    for (wt_fn in list(att = wt_att, ato = wt_ato)) {
      result <- fit_cluster_fe(dat, wt_fn)
      expect_s3_class(result, "ipw_clustered")
      expect_finite_effect_se(result, label = paste("seed", seed))
    }
  }
})

# A treatment assigned to whole clusters, drawn from the cluster means of a
# covariate on the scale of an age, with the covariate and its cluster mean
# both at hand. `center` moves the covariate away from zero.
sim_cluster_treatment <- function(
  seed = 4111,
  n_clusters = 30,
  size = 20,
  center = 50
) {
  withr::local_seed(seed)
  cl <- rep(seq_len(n_clusters), each = size)
  u <- rnorm(n_clusters)[cl]
  age <- center + 10 * (0.5 * u + rnorm(length(cl)))
  age_bar <- stats::ave(age, cl)
  first <- !duplicated(cl)
  z <- rbinom(n_clusters, 1, plogis((age_bar[first] - center) / 5))[cl]
  y <- 1 + 0.6 * z + 0.05 * (age - center) + u + rnorm(length(cl))
  data.frame(cl, age, age_bar, z, y)
}

test_that("a unit covariate beside its cluster mean under a cluster-level treatment is redundant", {
  dat <- sim_cluster_treatment()
  ps_mod <- glm(z ~ age + age_bar, data = dat, family = binomial())
  outcome_mod <- lm(y ~ z, data = dat, weights = wt_ate(ps_mod))

  # Every unit in a cluster shares the treatment, so the coefficient on the
  # unit covariate beside its cluster mean is 0, and its score sums to 0 within
  # every cluster.
  expect_lt(abs(stats::coef(ps_mod)[["age"]]), 1e-10)

  result <- ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
  expect_s3_class(result, "ipw_clustered")
  expect_finite_effect_se(result)

  # The weights are those of the cluster mean alone, and so is every effect's
  # clustered influence. The standard errors differ only by the parameter the
  # CR1 correction counts, n - p in its denominator, which moves the variance
  # by about 0.17% here. The standard errors themselves are read off finite
  # differences, which leave the ratio about one part in a hundred thousand
  # from its analytic value, so the tolerance sits between the two.
  ps_bar <- glm(z ~ age_bar, data = dat, family = binomial())
  outcome_bar <- lm(y ~ z, data = dat, weights = wt_ate(ps_bar))
  result_bar <- ipw(ps_bar, outcome_bar, .data = dat, .cluster = cl)

  n <- nrow(dat)
  p_big <- length(stats::coef(result$fit))
  p_small <- length(stats::coef(result_bar$fit))
  expect_identical(p_big, p_small + 1L)
  expect_equal(
    (result$estimates$std.err / result_bar$estimates$std.err)^2,
    rep((n - p_small) / (n - p_big), nrow(result$estimates)),
    tolerance = 1e-4
  )
})

test_that("a clustered fit double precision cannot resolve keeps the precision error", {
  dat <- sim_cluster(seed = 4112)
  dat$x1 <- dat$x1 + 1e6
  ps_mod <- glm(z ~ x1, data = dat, family = binomial())
  outcome_mod <- lm(yc ~ z, data = dat, weights = wt_ate(ps_mod))

  expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl),
    class = "propensity_ipw_precision_error"
  )
})

# The variance of the coefficient on a unit covariate beside its cluster mean,
# under a cluster-level treatment, is zero, and the solve leaves it as rounding
# of either sign. It is stored as zero, so that the propensity score model's
# covariance reads as a covariance and nothing takes the square root of a
# negative number.
expect_settled_ps_vcov <- function(result, label = NULL) {
  v <- diag(stats::vcov(result$wt_mod))
  expect_false(anyNA(v), label = label)
  expect_true(all(v >= 0), label = label)
}

test_that("a zero clustered variance is stored as zero on the binary route", {
  for (seed in c(3, 26)) {
    dat <- sim_cluster_treatment(seed)
    ps_mod <- glm(z ~ age + age_bar, data = dat, family = binomial())
    outcome_mod <- lm(y ~ z, data = dat, weights = wt_ate(ps_mod))

    result <- expect_no_warning(
      ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
    )
    expect_settled_ps_vcov(result, label = paste("seed", seed))
  }
})

test_that("a zero clustered variance is stored as zero on the categorical route", {
  skip_if_not_installed("nnet")
  for (seed in c(3, 6)) {
    dat <- sim_cluster_treatment(seed, center = 1000)
    withr::with_seed(seed + 100, {
      m <- dat$age_bar[!duplicated(dat$cl)] - 1000
      p <- cbind(1, exp(m / 8), exp(-m / 8))
      arm <- apply(p, 1, function(pr) sample(c("a", "b", "c"), 1, prob = pr))
    })
    dat$arm <- factor(arm[dat$cl], levels = c("a", "b", "c"))
    ps_mod <- nnet::multinom(arm ~ age + age_bar, data = dat, trace = FALSE)
    outcome_mod <- lm(y ~ arm, data = dat, weights = wt_ate(ps_mod))

    result <- expect_no_warning(
      ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
    )
    expect_settled_ps_vcov(result, label = paste("seed", seed))
  }
})

test_that("a zero clustered variance is stored as zero on the continuous route", {
  dat <- sim_cluster_treatment(12, center = 1000)
  withr::with_seed(112, {
    m <- dat$age_bar[!duplicated(dat$cl)] - 1000
    dat$dose <- (0.02 * m + rnorm(length(m)))[dat$cl]
  })
  dat$y_dose <- 1 + 0.3 * dat$dose + 0.05 * (dat$age - 1000) + rnorm(nrow(dat))
  dose_mod <- lm(dose ~ age + age_bar, data = dat)
  wts <- wt_ate(dose_mod, exposure_type = "continuous")
  outcome_mod <- lm(y_dose ~ dose, data = dat, weights = wts)

  result <- expect_no_warning(
    ipw(dose_mod, outcome_mod, .data = dat, .cluster = cl)
  )
  expect_settled_ps_vcov(result)
})

# A covariate with a small spread far from zero, beside its cluster mean, under
# a cluster-level treatment. The rounding left in the zero variance of its
# coefficient is then large beside the other variances of the stack, though not
# beside the terms that variance is read from.
sim_cluster_narrow <- function(seed, center, spread) {
  withr::local_seed(seed)
  cl <- rep(1:30, each = 20)
  u <- rnorm(30)[cl]
  age <- center + spread * (0.5 * u + rnorm(600))
  age_bar <- stats::ave(age, cl)
  first <- !duplicated(cl)
  z <- rbinom(30, 1, plogis((age_bar[first] - center) / (spread / 2)))[cl]
  y <- 1 + 0.6 * z + 0.5 * (age - center) / spread + u + rnorm(600)
  data.frame(cl, age, age_bar, z, y)
}

test_that("a zero clustered variance is settled whatever the covariate's units", {
  designs <- list(
    list(center = 1.02, spread = 0.005, seeds = c(4, 7)),
    list(center = 0.97, spread = 0.01, seeds = c(1, 2))
  )
  for (design in designs) {
    for (seed in design$seeds) {
      dat <- sim_cluster_narrow(seed, design$center, design$spread)
      ps_mod <- glm(
        z ~ age + age_bar,
        data = dat,
        family = binomial(),
        control = glm.control(epsilon = 1e-13, maxit = 200)
      )
      outcome_mod <- lm(y ~ z, data = dat, weights = wt_ate(ps_mod))

      result <- expect_no_warning(
        ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
      )
      expect_settled_ps_vcov(
        result,
        label = paste("center", design$center, "seed", seed)
      )
    }
  }
})

test_that("settling reads rounding against each coordinate's own scale", {
  v <- matrix(
    c(
      4,
      0.5,
      1e-9,
      0.5,
      2,
      2e-9,
      1e-9,
      2e-9,
      -2e-14
    ),
    nrow = 3
  )
  scale <- c(4, 2, 1)

  settled <- ipw_settle_unresolved(v, others = c(1L, 3L), scale = scale)
  expect_identical(settled$unsettled, integer())
  expect_identical(settled$variance[3, ], c(0, 0, 0))
  expect_identical(settled$variance[, 3], c(0, 0, 0))
  expect_identical(settled$variance[1:2, 1:2], v[1:2, 1:2])

  # The same covariance in other units: the third parameter measured in units
  # a thousand times smaller, and the first a thousand times larger. Its
  # rounding moves with its scale, and so the classification is the same.
  d <- c(1e-3, 1, 1e3)
  v_units <- v * outer(d, d)
  settled_units <- ipw_settle_unresolved(
    v_units,
    others = c(1L, 3L),
    scale = scale * d^2
  )
  expect_identical(settled_units$unsettled, integer())
  expect_identical(settled_units$variance[3, ], c(0, 0, 0))
  expect_equal(settled_units$variance[1:2, 1:2], v_units[1:2, 1:2])
})

test_that("a variance negative beyond rounding is stored as missing", {
  v <- diag(c(4, 2, -1e-3))
  v[1, 3] <- v[3, 1] <- 1e-4

  settled <- ipw_settle_unresolved(v, others = 3L, scale = c(4, 2, 1))
  expect_identical(settled$unsettled, 3L)
  expect_true(all(is.na(settled$variance[3, ])))
  expect_true(all(is.na(settled$variance[, 3])))
  expect_identical(settled$variance[1:2, 1:2], v[1:2, 1:2])

  # A coordinate that is not finite is not settled either, and a compared one
  # is left as it is.
  v[2, 2] <- NaN
  settled <- ipw_settle_unresolved(v, others = 2:3, scale = c(4, 2, 1))
  expect_identical(settled$unsettled, 2:3)
  untouched <- ipw_settle_unresolved(v, others = integer(), scale = c(4, 2, 1))
  expect_identical(untouched$variance, v)
})

test_that("a refusal that points to a bootstrap says to resample whole clusters", {
  skip_if_not_installed("mgcv")
  dat <- sim_cluster()
  # A smoothing floor from `min.sp` is added to the penalty and left out of
  # the smoothing parameters the fit reports, so `ipw()` cannot rebuild the
  # score the fit solves and refuses it.
  ps_mod <- mgcv::gam(z ~ s(x1), data = dat, family = binomial(), min.sp = 5)
  outcome_mod <- lm(yc ~ z, data = dat, weights = wt_ate(ps_mod))

  err <- expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_match(
    gsub("[[:space:]]+", " ", conditionMessage(err)),
    "whole clusters",
    fixed = TRUE
  )
  expect_propensity_error(ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl))
})

test_that("the joint refusal that points to a bootstrap says to resample whole clusters", {
  dat <- sim_cluster()
  ps_z <- glm(z ~ x1, data = dat, family = binomial())
  dose_mod <- lm(dose ~ z + x1, data = dat)
  wts <- wt_joint(
    wt_ate(ps_z),
    wt_ate(
      as.double(fitted(dose_mod)),
      dat$dose,
      exposure_type = "continuous",
      .density = "kernel"
    ),
    exposure_type = c("binary", "continuous")
  )
  outcome_mod <- lm(yc ~ z * dose, data = dat, weights = wts)
  models <- joint_wt_models(z = ps_z, dose = dose_mod)

  err <- expect_error(
    ipw(models, outcome_mod, .data = dat, .cluster = cl),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_match(
    gsub("[[:space:]]+", " ", conditionMessage(err)),
    "whole clusters",
    fixed = TRUE
  )
  expect_propensity_error(ipw(models, outcome_mod, .data = dat, .cluster = cl))
})
