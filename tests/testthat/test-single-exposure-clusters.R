# Propensity score models with a level of a factor at which an exposure never
# occurs
#
# A fixed effect for a cluster in which every unit is treated, or none is, has
# no finite maximum likelihood estimate. `glm()` converges without a warning all
# the same, and the fitted probabilities of the cluster's units are within
# rounding of the exposure they all had, so their weights are near 1 and they
# carry bias into the estimate. `ipw()` refuses such a model and the weight
# functions warn about it, both through one detection.

# ---- data simulators --------------------------------------------------------

# Twelve clusters of ten units with a binary exposure, a second binary treatment
# drawn after it, and a three-level exposure that takes every level in every
# cluster. The clusters named in `treated` have every unit treated, those in
# `untreated` none, and every other cluster has both; the seed is one at which
# no other cluster is pure by chance.
sim_pure_clusters <- function(
  seed = 5101,
  treated = 3L,
  untreated = 8L,
  n_clusters = 12L,
  size = 10L
) {
  withr::local_seed(seed)
  cl <- rep(seq_len(n_clusters), each = size)
  u <- rnorm(n_clusters)[cl]
  x <- rnorm(length(cl)) + 0.5 * u
  z <- rbinom(length(cl), 1, plogis(0.4 * x + 0.3 * u))
  z[cl %in% treated] <- 1
  z[cl %in% untreated] <- 0
  e <- rbinom(length(cl), 1, plogis(-0.2 + 0.4 * x - 0.3 * z))
  arm <- factor(
    unlist(lapply(seq_len(n_clusters), function(i) {
      sample(rep_len(c("a", "b", "c"), size))
    })),
    levels = c("a", "b", "c")
  )
  y <- 1 + 0.5 * z + 0.3 * e + 0.4 * x + u + rnorm(length(cl))
  data.frame(cl, site = paste0("site_", cl), x, z, e, arm, y)
}

# The weights of a model the weight functions warn about, with that warning
# muffled. Each test that needs only the weights reads them through this; the
# warning itself is tested on its own below.
fe_weights <- function(ps_mod, wt_fn = wt_ate, ...) {
  withCallingHandlers(
    wt_fn(ps_mod, ...),
    propensity_wt_single_exposure_cluster_warning = function(w) {
      invokeRestart("muffleWarning")
    }
  )
}

fit_pure_clusters <- function(dat, ps_formula = z ~ x + factor(cl)) {
  ps_mod <- glm(ps_formula, data = dat, family = binomial())
  outcome_mod <- lm(y ~ z, data = dat, weights = fe_weights(ps_mod))
  list(ps_mod = ps_mod, outcome_mod = outcome_mod)
}

# ---- ipw() refuses the model -------------------------------------------------

test_that("the fixture has the pure clusters it names and no others", {
  dat <- sim_pure_clusters()
  pure <- tapply(dat$z, dat$cl, function(z) length(unique(z)) == 1L)
  expect_identical(unname(which(pure)), c(3L, 8L))

  # The fit converges with no warning, which is why the refusal is needed.
  ps_mod <- expect_no_warning(
    glm(z ~ x + factor(cl), data = dat, family = binomial())
  )
  expect_true(ps_mod$converged)
  in_pure <- dat$cl %in% c(3, 8)
  expect_lt(max(abs(fitted(ps_mod)[in_pure] - dat$z[in_pure])), 1e-6)
})

test_that("ipw() refuses a fixed effect for a cluster with one exposure", {
  dat <- sim_pure_clusters()
  fits <- fit_pure_clusters(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    expect_error(
      ipw(
        fits$ps_mod,
        fits$outcome_mod,
        .data = dat,
        .cluster = cl,
        se_method = method
      ),
      class = "propensity_ipw_single_exposure_cluster_error"
    )
  }
  expect_propensity_error(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  )
})

test_that("the refusal does not depend on `.cluster`", {
  skip_on_cran()
  dat <- sim_pure_clusters()
  fits <- fit_pure_clusters(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    expect_error(
      ipw(fits$ps_mod, fits$outcome_mod, se_method = method),
      class = "propensity_ipw_single_exposure_cluster_error"
    )
  }

  # Without `.cluster`, or with clusters that group the units differently
  # from the term, the refusal speaks of levels of the term.
  expect_propensity_error(ipw(fits$ps_mod, fits$outcome_mod))
  dat$region <- (dat$cl - 1L) %/% 3L
  err <- expect_error(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = region),
    class = "propensity_ipw_single_exposure_cluster_error"
  )
  expect_match(conditionMessage(err), "2 levels of", fixed = TRUE)
})

test_that("the clusters are recognized however `.cluster` names them", {
  skip_on_cran()
  dat <- sim_pure_clusters()
  fits <- fit_pure_clusters(dat)

  # A vector, and a column holding other labels for the same clusters, group
  # the units as the term does.
  errors <- list(
    expect_error(
      ipw(fits$ps_mod, fits$outcome_mod, .cluster = dat$cl),
      class = "propensity_ipw_single_exposure_cluster_error"
    ),
    expect_error(
      ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = site),
      class = "propensity_ipw_single_exposure_cluster_error"
    )
  )
  for (err in errors) {
    expect_match(conditionMessage(err), "2 clusters of", fixed = TRUE)
  }
})

test_that("the refusal names the first five clusters and counts the rest", {
  skip_on_cran()
  dat <- sim_pure_clusters(treated = 1:4, untreated = 5:7)
  fits <- fit_pure_clusters(dat)

  expect_propensity_error(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
  )
})

test_that("a character or logical term is read as a factor", {
  skip_on_cran()
  dat <- sim_pure_clusters()
  dat$pure <- dat$cl == 3

  for (ps_formula in list(z ~ x + site, z ~ x + pure)) {
    fits <- fit_pure_clusters(dat, ps_formula)
    expect_error(
      ipw(fits$ps_mod, fits$outcome_mod),
      class = "propensity_ipw_single_exposure_cluster_error"
    )
  }
})

test_that("only the rows the models were fit to are counted", {
  skip_on_cran()
  dat <- sim_pure_clusters()

  # Cluster 2 is given a single untreated unit. With its covariate missing,
  # every unit the models read in that cluster is treated.
  dat$z[dat$cl == 2] <- c(0, rep(1, 9))
  lone <- which(dat$cl == 2 & dat$z == 0)
  dat$x[lone] <- NA
  ps_mod <- glm(
    z ~ x + factor(cl),
    data = dat,
    family = binomial(),
    na.action = na.exclude
  )
  outcome_mod <- lm(y ~ z + x, data = dat, weights = fe_weights(ps_mod))

  err <- expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl),
    class = "propensity_ipw_single_exposure_cluster_error"
  )
  expect_match(conditionMessage(err), "3 clusters of", fixed = TRUE)

  # A model fit to the other clusters is not refused.
  kept <- sim_pure_clusters()
  kept <- kept[!kept$cl %in% c(3, 8), ]
  ps_kept <- glm(z ~ x + factor(cl), data = kept, family = binomial())
  outcome_kept <- lm(y ~ z, data = kept, weights = wt_ate(ps_kept))
  result <- expect_no_warning(
    ipw(ps_kept, outcome_kept, .data = kept, .cluster = cl)
  )
  expect_s3_class(result, "ipw_clustered")
})

test_that("`.by` refuses the model too", {
  skip_on_cran()
  dat <- sim_pure_clusters()
  dat$v <- factor(dat$x > 0, labels = c("low", "high"))
  ps_mod <- glm(z ~ x + v + factor(cl), data = dat, family = binomial())
  outcome_mod <- lm(y ~ z * v, data = dat, weights = fe_weights(ps_mod))

  expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .by = v, .cluster = cl),
    class = "propensity_ipw_single_exposure_cluster_error"
  )
})

test_that("a binary component of a joint model is refused by name", {
  skip_on_cran()
  dat <- sim_pure_clusters()
  ps_z <- glm(z ~ x + factor(cl), data = dat, family = binomial())
  ps_e <- glm(e ~ x + z, data = dat, family = binomial())
  outcome_mod <- lm(
    y ~ z * e,
    data = dat,
    weights = wt_joint(
      fe_weights(ps_z),
      wt_ate(ps_e),
      exposure_type = c("binary", "binary")
    )
  )

  expect_propensity_error(
    ipw(
      joint_wt_models(z = ps_z, e = ps_e),
      outcome_mod,
      .data = dat,
      .cluster = cl
    )
  )
})

test_that("a categorical model with an exposure level absent from a cluster is refused", {
  skip_if_not_installed("nnet")
  dat <- sim_pure_clusters()
  dat$arm[dat$cl == 5 & dat$arm == "c"] <- "a"
  present <- tapply(dat$arm, dat$cl, function(a) length(unique(a)))
  expect_identical(unname(which(present < 3L)), 5L)

  ps_mod <- nnet::multinom(arm ~ x + factor(cl), data = dat, trace = FALSE)
  outcome_mod <- lm(y ~ arm, data = dat, weights = fe_weights(ps_mod))

  expect_propensity_error(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
  )
})

test_that("a model whose clusters all have both exposures is accepted", {
  skip_on_cran()
  dat <- sim_pure_clusters(treated = integer(), untreated = integer())
  ps_mod <- glm(z ~ x + factor(cl), data = dat, family = binomial())
  outcome_mod <- lm(y ~ z, data = dat, weights = wt_ate(ps_mod))

  result <- expect_no_warning(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl)
  )
  expect_s3_class(result, "ipw_clustered")
})

# ---- the weight functions warn ----------------------------------------------

test_that("every weight function warns about a fitted model with a pure cluster", {
  dat <- sim_pure_clusters()
  ps_mod <- glm(z ~ x + factor(cl), data = dat, family = binomial())
  ps <- fitted(ps_mod)

  weight_fns <- list(
    wt_ate = wt_ate,
    wt_att = wt_att,
    wt_atu = wt_atu,
    wt_atm = wt_atm,
    wt_ato = wt_ato,
    wt_entropy = wt_entropy
  )
  for (name in names(weight_fns)) {
    wt_fn <- weight_fns[[name]]
    expect_warning(
      wts <- wt_fn(ps_mod),
      class = "propensity_wt_single_exposure_cluster_warning"
    )

    # The weights are returned as they would be without the warning, and the
    # scores alone, with nothing to check them against, give no warning.
    expect_equal(
      as.double(wts),
      as.double(expect_no_warning(wt_fn(ps, dat$z))),
      label = name
    )
  }

  expect_propensity_warning(wt_ate(ps_mod))
})

test_that("the weight functions warn about a categorical model too", {
  skip_if_not_installed("nnet")
  dat <- sim_pure_clusters()
  dat$arm[dat$cl == 5 & dat$arm == "c"] <- "a"
  ps_mod <- nnet::multinom(arm ~ x + factor(cl), data = dat, trace = FALSE)

  expect_propensity_warning(wt_ate(ps_mod))
})

test_that("the weight functions read only the rows the model was fit to", {
  dat <- sim_pure_clusters()

  ps_mod <- glm(
    z ~ x + factor(cl),
    data = dat,
    family = binomial(),
    subset = !cl %in% c(3, 8)
  )
  expect_no_warning(wt_ate(ps_mod))

  dat$z[dat$cl == 2] <- c(0, rep(1, 9))
  dat$x[dat$cl == 2 & dat$z == 0] <- NA
  ps_mod <- glm(
    z ~ x + factor(cl),
    data = dat,
    family = binomial(),
    na.action = na.exclude
  )
  warning <- expect_warning(
    wt_ate(ps_mod),
    class = "propensity_wt_single_exposure_cluster_warning"
  )
  expect_match(conditionMessage(warning), "3 levels of", fixed = TRUE)
})

test_that("a random-effect smooth is not read as a fixed effect", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  dat <- sim_pure_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(cl, bs = "re"),
    data = transform(dat, cl = factor(cl)),
    family = binomial()
  )

  expect_no_warning(wt_ate(ps_mod))
})

test_that("a binomial gam with a fixed effect for a pure cluster is refused", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  dat <- sim_pure_clusters()

  # The parametric terms of an additive fit are read as a glm's are. The fit
  # carries the cluster's probabilities to 0, and the refusal of the cluster
  # comes before the refusal of the saturated probabilities that follows from
  # it, and names the cluster as one.
  ps_mod <- mgcv::gam(
    z ~ s(x) + factor(cl),
    data = dat,
    family = binomial(),
    method = "REML"
  )
  expect_warning(
    wts <- wt_ate(ps_mod),
    class = "propensity_wt_single_exposure_cluster_warning"
  )
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  for (method in c("mestimation", "linearization", "robust")) {
    err <- expect_error(
      ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl, se_method = method),
      class = "propensity_ipw_single_exposure_cluster_error"
    )
    expect_match(
      conditionMessage(err),
      "must not have a cluster",
      fixed = TRUE,
      label = method
    )
  }
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_single_exposure_cluster_error"
  )
})

test_that("a unit with a prior weight of zero is not counted", {
  dat <- sim_pure_clusters()

  # Cluster 2 is given a single untreated unit, and that unit a prior weight of
  # zero, so every unit the likelihood reads in that cluster is treated.
  dat$z[dat$cl == 2] <- c(0, rep(1, 9))
  dat$w <- as.double(!(dat$cl == 2 & dat$z == 0))
  ps_mod <- glm(
    z ~ x + factor(cl),
    data = dat,
    family = binomial(),
    weights = w
  )

  warning <- expect_warning(
    wt_ate(ps_mod),
    class = "propensity_wt_single_exposure_cluster_warning"
  )
  expect_match(conditionMessage(warning), "3 levels of", fixed = TRUE)
})

test_that("a random intercept for a cluster with one exposure is not read as a fixed effect", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  dat <- sim_pure_clusters()
  ps_mod <- lme4::glmer(z ~ x + (1 | cl), data = dat, family = binomial())

  wts <- expect_no_warning(wt_ate(ps_mod))
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  # `ipw()` refuses a random-effects model for its own reason, which is the
  # only one it gives.
  expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = cl),
    class = "propensity_ipw_se_method_unavailable_error"
  )
})

test_that("a covariate factor whose levels all have both exposures is accepted", {
  dat <- sim_pure_clusters(treated = integer(), untreated = integer())
  withr::with_seed(5102, {
    dat$grp <- factor(sample(c("p", "q", "r"), nrow(dat), replace = TRUE))
  })
  expect_true(all(table(dat$grp, dat$z) > 0))

  ps_mod <- glm(z ~ x + grp, data = dat, family = binomial())
  wts <- expect_no_warning(wt_ate(ps_mod))
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  expect_s3_class(
    expect_no_warning(ipw(ps_mod, outcome_mod)),
    "ipw"
  )
})

test_that("the warning and the refusal describe what the estimand does to those units", {
  dat <- sim_pure_clusters()
  ps_mod <- glm(z ~ x + factor(cl), data = dat, family = binomial())

  # Under the ATE family the units keep weights that can bias the estimate;
  # under the tilting estimands their weights are near 0.
  for (wt_fn in list(wt_ate, wt_att, wt_atu)) {
    warning <- expect_warning(
      wt_fn(ps_mod),
      class = "propensity_wt_single_exposure_cluster_warning"
    )
    expect_match(conditionMessage(warning), "can bias", fixed = TRUE)
  }
  for (wt_fn in list(wt_atm, wt_ato, wt_entropy)) {
    warning <- expect_warning(
      wt_fn(ps_mod),
      class = "propensity_wt_single_exposure_cluster_warning"
    )
    expect_match(conditionMessage(warning), "weights near 0", fixed = TRUE)
    expect_no_match(conditionMessage(warning), "bias", fixed = TRUE)
  }
  expect_propensity_warning(wt_ato(ps_mod))

  # The refusal gives a reason that holds under every estimand, and names the
  # bias only where the estimand keeps those units' weights.
  outcome_ato <- lm(y ~ z, data = dat, weights = fe_weights(ps_mod, wt_ato))
  err <- expect_error(
    ipw(ps_mod, outcome_ato, .data = dat, .cluster = cl),
    class = "propensity_ipw_single_exposure_cluster_error"
  )
  expect_match(
    conditionMessage(err),
    "no finite maximum likelihood estimate",
    fixed = TRUE
  )
  expect_no_match(conditionMessage(err), "stacked", fixed = TRUE)
  expect_no_match(conditionMessage(err), "bias", fixed = TRUE)
  expect_propensity_error(ipw(ps_mod, outcome_ato, .data = dat, .cluster = cl))

  outcome_ate <- lm(y ~ z, data = dat, weights = fe_weights(ps_mod))
  for (method in c("mestimation", "linearization")) {
    err <- expect_error(
      ipw(ps_mod, outcome_ate, .data = dat, .cluster = cl, se_method = method),
      class = "propensity_ipw_single_exposure_cluster_error"
    )
    expect_match(conditionMessage(err), "can bias", fixed = TRUE)
  }
})
