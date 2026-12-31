# Clustered data for the within-cluster propensity score model.
#
# `g` is the cluster. Cluster sizes run over `sizes`, recycled across the
# clusters, so that small clusters in which every unit, or no unit, is
# treated occur. The exposure `z` and the outcome share a cluster effect `u`,
# which confounds the effect of `z` on `y` across clusters. `x` varies within
# clusters, `x2` is a binary covariate, and `size` is a cluster-level value
# that is constant within every cluster.
sim_within_clusters <- function(seed = 4101, n_clusters = 30, sizes = 2:8) {
  withr::with_seed(seed, {
    n_j <- rep_len(sizes, n_clusters)
    g <- factor(
      rep(sprintf("h%02d", seq_len(n_clusters)), times = n_j)
    )
    n <- length(g)
    u <- stats::rnorm(n_clusters, sd = 0.8)
    size <- stats::rnorm(n_clusters)[g]
    x <- stats::rnorm(n)
    x2 <- stats::rbinom(n, 1, 0.4)
    z <- stats::rbinom(
      n,
      1,
      stats::plogis(-0.2 + 0.6 * x - 0.4 * x2 + u[g])
    )
    y <- 1 + 0.5 * z + 0.3 * x + u[g] + stats::rnorm(n)
    data.frame(g, x, x2, size, z, y)
  })
}

# The probability that each unit is treated given the linear predictors `eta`
# of its cluster and the cluster's number of treated units, by listing every
# subset of the cluster with that many units. `NA` for the units of a cluster
# in which every unit, or no unit, is treated. This shares no code with the
# recursion the package uses, and costs the number of such subsets, so it is
# for clusters of a few units.
within_hand_pi <- function(eta, z, group) {
  group <- as.character(group)
  out <- rep(NA_real_, length(z))
  for (j in unique(group)) {
    rows <- which(group == j)
    n_j <- length(rows)
    t_j <- sum(z[rows])
    if (t_j == 0 || t_j == n_j) {
      next
    }
    subsets <- utils::combn(n_j, t_j, simplify = FALSE)
    odds <- vapply(
      subsets,
      function(s) exp(sum(eta[rows][s])),
      numeric(1)
    )
    holds <- vapply(
      seq_len(n_j),
      function(i) sum(odds[vapply(subsets, function(s) i %in% s, logical(1))]),
      numeric(1)
    )
    out[rows] <- holds / sum(odds)
  }
  out
}

# The units of the clusters that have treated and untreated units.
within_informative <- function(dat, exposure = "z", cluster = "g") {
  treated <- stats::ave(as.numeric(dat[[exposure]]), dat[[cluster]])
  treated > 0 & treated < 1
}

# An outcome model weighted by the weights `weight_fn` builds from the
# within-cluster fit `fit`. The weights are missing for the units of a cluster
# with one exposure level, so the outcome model leaves those units out.
within_outcome_model <- function(fit, dat, weight_fn = wt_ate) {
  dat$w <- weight_fn(fit)
  stats::lm(y ~ z, data = dat, weights = w)
}

# The stacked system for a within-cluster propensity score model and a
# weighted linear outcome model `y ~ z`, written out with no code of the
# package's, over the units `dat` holds, which are those of clusters with
# treated and untreated units. Each cluster contributes its score of the
# conditional likelihood, `sum_i x_ij (z_ij - pi_ij)`, with `pi_ij` from
# `within_hand_pi()`, and its units' outcome rows; the counterfactual means and
# their difference follow. The root is found by Newton's method from the
# within-cluster fit's coefficients `beta` and the outcome model's
# coefficients `gamma`, and the variance is the sandwich summed over the
# clusters of `cluster` with the CR1 factor, counting every parameter.
within_hand_stack <- function(
  dat,
  beta,
  gamma,
  covariates = ~ x + x2,
  estimand = c("ate", "att"),
  cluster = dat$g
) {
  estimand <- match.arg(estimand)
  X <- stats::model.matrix(covariates, dat)[, -1, drop = FALSE]
  z <- dat$z
  y <- dat$y
  group <- as.integer(factor(dat$g))
  cluster <- as.integer(factor(cluster))
  cluster_of_group <- vapply(
    seq_len(max(group)),
    function(j) unique(cluster[group == j]),
    integer(1)
  )
  p <- ncol(X)
  n <- length(z)
  X_out <- cbind(1, z)

  contributions <- function(theta) {
    b <- theta[seq_len(p)]
    g_out <- theta[p + 1:2]
    mu <- theta[p + 3:4]
    d <- theta[[p + 5L]]
    e <- within_hand_pi(as.vector(X %*% b), z, group)
    h <- switch(estimand, ate = rep(1, n), att = e)
    w <- h / (z * e + (1 - z) * (1 - e))
    unit_rows <- cbind(
      w * X_out * as.vector(y - X_out %*% g_out),
      h * (g_out[[1]] + g_out[[2]] - mu[[1]]),
      h * (g_out[[1]] - mu[[2]]),
      (mu[[1]] - mu[[2]] - d) / n
    )
    cbind(
      rowsum(rowsum(X * (z - e), group, reorder = TRUE), cluster_of_group),
      rowsum(unit_rows, cluster, reorder = TRUE)
    )
  }
  sums <- function(theta) colSums(contributions(theta))

  theta <- c(
    beta,
    gamma,
    gamma[[1]] + gamma[[2]],
    gamma[[1]],
    gamma[[2]]
  )
  for (iteration in 1:50) {
    step <- solve(re_hand_jacobian(sums, theta), sums(theta))
    theta <- theta - step
    if (max(abs(step) / (abs(theta) + 1e-8)) < 1e-12) {
      break
    }
  }

  psi <- contributions(theta)
  bread_inv <- solve(re_hand_jacobian(sums, theta))
  n_clusters <- nrow(psi)
  q <- length(theta)
  vcov <- bread_inv %*%
    crossprod(psi) %*%
    t(bread_inv) *
    n_clusters /
    (n_clusters - 1) *
    (n - 1) /
    (n - q)
  last <- length(theta)
  list(
    theta = theta,
    vcov = vcov,
    n_clusters = n_clusters,
    effect = theta[[last]],
    effect_se = sqrt(vcov[last, last])
  )
}

# The `within_logit()` call a shrinkage warning's message suggests, run on
# `dat`. The call names no data, which is added here.
re_run_suggested_within <- function(message, dat) {
  suggested <- regmatches(
    message,
    regexpr("within_logit\\([^\n]*cluster = [^)]*\\)", message)
  )
  call <- rlang::call_modify(rlang::parse_expr(suggested), data = dat)
  eval(call)
}

# Clustered data for the within-cluster dose model. `g` is the cluster, with
# sizes over `sizes` recycled across `n_clusters` clusters and then `singles`
# clusters of one unit. `ward` splits each cluster of four units or more in
# two, so that every ward lies inside one cluster. The dose `a` and the
# outcome `y` share a cluster effect `u`, which confounds the effect of `a`
# across clusters, and `x` varies within clusters. The dose's marginal
# variance is 1.13 times the variance of its noise. `sx` and `sa` multiply `x`
# and `a`.
sim_within_dose <- function(
  seed = 5101,
  n_clusters = 30,
  sizes = 3:7,
  singles = 0,
  sx = 1,
  sa = 1
) {
  withr::with_seed(seed, {
    n_j <- c(rep_len(sizes, n_clusters), rep(1L, singles))
    n_groups <- length(n_j)
    g <- factor(rep(sprintf("h%02d", seq_len(n_groups)), times = n_j))
    n <- length(g)
    u <- stats::rnorm(n_groups)
    v <- stats::rnorm(n_groups)
    x <- stats::rnorm(n)
    a <- 0.2 * x + 0.3 * u[g] + stats::rnorm(n)
    y <- a + 0.5 * x + 0.5 * v[g] + 0.5 * u[g] + stats::rnorm(n)
    position <- stats::ave(seq_len(n), g, FUN = seq_along)
    size <- n_j[g]
    second <- size >= 4 & position > size %/% 2
    ward <- factor(paste0(g, ifelse(second, "b", "a")))
    data.frame(g, ward, x = x * sx, a = a * sa, y)
  })
}

# The stacked system of the within-cluster dose model with the cluster
# dummies profiled out, and a weighted outcome model `out_formula`, written
# out unit by unit with no code of the package's, over the units `dat` holds:
# those of groups of two units or more. The dose model's equations are its
# within-group least-squares score, `sum_i xc_ij (ac_ij - xc_ij' beta)` with
# `xc` and `ac` the covariates `X` and the dose less their means in the group
# of `group`, less the penalty `penalty %*% beta` spread evenly over the units
# where there is one; then the residual variance (the mean of the squared
# residuals), the mean and variance of the dose for stabilized weights, and
# the outcome model's weighted score. A unit's weight is the normal density of
# its dose at the marginal moments, or 1 unstabilized, over the normal density
# of its within-group residual at the residual variance. The root is found by
# Newton's method from the dose model's coefficients `beta` and the outcome
# model's `gamma`.
#
# Returns the root, `contributions(theta)`, the sums of the equations within
# each cluster of `cluster` (one row per cluster), and the names of the
# parameters.
within_dose_hand_stack <- function(
  dat,
  X,
  beta,
  gamma,
  out_formula = y ~ a,
  group = dat$g,
  cluster = group,
  stabilize = TRUE,
  penalty = NULL
) {
  a <- dat$a
  y <- dat$y
  n <- length(a)
  group <- as.character(group)
  cluster <- match(as.character(cluster), unique(as.character(cluster)))
  Xc <- X - apply(X, 2, function(column) stats::ave(column, group))
  ac <- a - stats::ave(a, group)
  X_out <- stats::model.matrix(out_formula, dat)
  p <- ncol(X)
  k <- ncol(X_out)
  n_stab <- if (stabilize) 2L else 0L
  if (is.null(penalty)) {
    penalty <- matrix(0, p, p)
  }

  unit_rows <- function(theta) {
    b <- theta[seq_len(p)]
    sigma2_d <- theta[[p + 1]]
    gamma <- theta[p + 1 + n_stab + seq_len(k)]
    r <- as.vector(ac - Xc %*% b)
    numerator <- if (stabilize) {
      stats::dnorm(a, theta[[p + 2]], sqrt(theta[[p + 3]]))
    } else {
      1
    }
    w <- numerator / stats::dnorm(r, 0, sqrt(sigma2_d))
    stab <- if (stabilize) {
      cbind(a - theta[[p + 2]], (a - theta[[p + 2]])^2 - theta[[p + 3]])
    }
    shrink <- matrix(as.vector(penalty %*% b) / n, n, p, byrow = TRUE)
    cbind(
      Xc * r - shrink,
      r^2 - sigma2_d,
      stab,
      X_out * (w * as.vector(y - X_out %*% gamma))
    )
  }
  contributions <- function(theta) {
    rowsum(unit_rows(theta), cluster, reorder = TRUE)
  }
  sums <- function(theta) colSums(unit_rows(theta))

  r <- as.vector(ac - Xc %*% beta)
  theta <- c(
    beta,
    mean(r^2),
    if (stabilize) c(mean(a), mean((a - mean(a))^2)),
    gamma
  )
  for (iteration in 1:50) {
    step <- solve(re_hand_jacobian(sums, theta), sums(theta))
    theta <- theta - step
    if (max(abs(step) / (abs(theta) + 1e-8)) < 1e-13) {
      break
    }
  }

  list(
    theta = unname(theta),
    contributions = contributions,
    names = c(
      colnames(X),
      "sigma2_d",
      if (stabilize) c("mu_a", "sigma2_a"),
      colnames(X_out)
    )
  )
}

# Data for a dose model with factors that are not clusters. Unit 7 alone holds
# the level "other" of `race`, and unit 11 alone holds the level "swing" of
# `shift`. `site` holds clusters of ten units, which split the levels of both.
# With `lead`, `race` is a factor whose first level is "other", so that the
# level held by one unit is the reference level of the model.
sim_dose_lone_level <- function(seed = 5201, n = 200, lead = FALSE) {
  dat <- withr::with_seed(seed, {
    x <- stats::rnorm(n)
    race <- sample(c("a", "b", "c"), n, replace = TRUE)
    race[[7]] <- "other"
    shift <- sample(c("day", "night"), n, replace = TRUE)
    shift[[11]] <- "swing"
    a <- 0.3 *
      x +
      0.5 * (race == "b") -
      0.4 * (shift == "night") +
      stats::rnorm(n)
    y <- a + 0.5 * x + 0.3 * (race == "c") + stats::rnorm(n)
    data.frame(x, race, shift, site = rep(seq_len(n / 10), each = 10), a, y)
  })
  if (lead) {
    dat$race <- factor(dat$race, levels = c("other", "a", "b", "c"))
  }
  dat
}

# The levels but the first of the factor `var` of `dat` as numeric indicator
# columns named `<var>_<level>`. A dose model fit to them is the same fit as
# one fit to the factor, while none of its terms is a factor, so it leaves no
# unit alone in a level of one. Returns the data with the columns and the
# labels of the columns.
within_dose_indicators <- function(dat, var) {
  values <- factor(dat[[var]])
  labels <- character()
  for (level in levels(values)[-1]) {
    label <- make.names(paste0(var, "_", level))
    dat[[label]] <- as.numeric(values == level)
    labels <- c(labels, label)
  }
  list(dat = dat, labels = labels)
}

# The models of a dose fit whose weights are built from the fitted values of
# the dose model `ps_formula`, as the numeric method of `wt_ate()` builds
# them. Such weights give a unit alone in its level of a factor a weight, so
# the outcome model keeps it. The data are returned with the weights as `w`.
within_dose_fitted_fits <- function(dat, ps_formula, out_formula = y ~ a) {
  ps <- stats::lm(ps_formula, data = dat)
  dat$w <- wt_ate(
    stats::fitted(ps),
    .exposure = dat$a,
    exposure_type = "continuous"
  )
  out <- stats::lm(out_formula, data = dat, weights = w)
  list(ps = ps, out = out, dat = dat)
}

# Checks that each coefficient of the dose model `ps` that the covariance of
# `result$wt_mod` names has the fit's value in the stack, or a missing
# variance. Returns the names whose variance is missing.
expect_dose_coefficients <- function(result, ps, label = NULL) {
  V <- stats::vcov(result$wt_mod)
  theta <- stats::setNames(
    unname(result$fit@theta[seq_len(nrow(V))]),
    rownames(V)
  )
  coefs <- stats::coef(ps)
  shared <- intersect(rownames(V), names(coefs))
  missing <- shared[is.na(diag(V)[shared])]
  for (name in setdiff(shared, missing)) {
    expect_equal(
      theta[[name]],
      coefs[[name]],
      tolerance = 1e-6,
      label = paste(label, name)
    )
  }
  missing
}
