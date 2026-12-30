# Clustered data for the propensity score models with a random effect.
#
# `g` is the grouping factor of the random effects. `ward` splits every group
# in two, so it is nested in `g`, and `h` runs across every group, so it is
# crossed with `g`. The exposure `z` and the dose share a cluster effect `u`,
# and the outcome carries it as well. The dose model explains little enough of
# the dose that stabilized normal weights have a finite variance. `dpos` is a
# positive dose for a log-link model.
sim_re_clusters <- function(seed = 3301, n_clusters = 20, size = 12) {
  withr::with_seed(seed, {
    n <- n_clusters * size
    g <- factor(rep(seq_len(n_clusters), each = size))
    ward <- interaction(g, rep(1:2, length.out = n), drop = TRUE, sep = "_")
    h <- factor(rep(c("a", "b", "c"), length.out = n))
    u <- stats::rnorm(n_clusters, sd = 0.8)
    x <- stats::rnorm(n)
    z <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.6 * x + u[g]))
    dose <- 1 + 0.3 * x + 0.4 * u[g] + stats::rnorm(n)
    dpos <- exp(0.1 * x + 0.1 * u[g] + stats::rnorm(n, sd = 0.3))
    y <- 1 + 0.5 * z + 0.3 * dose + 0.3 * x + u[g] + stats::rnorm(n)
    data.frame(g, ward, h, x, z, dose, dpos, y)
  })
}

# The neighbors of a ring of the groups of `g`, for a Markov random field
# smooth whose penalty links each group to the two beside it.
re_ring_neighbors <- function(dat) {
  lev <- levels(dat$g)
  n_lev <- length(lev)
  nb <- lapply(seq_len(n_lev), function(j) {
    c(if (j == 1L) n_lev else j - 1L, if (j == n_lev) 1L else j + 1L)
  })
  names(nb) <- lev
  nb
}

# An outcome model weighted by the ATE weights of `weights_from`. That is the
# propensity score model passed to `ipw()` unless the test needs weights from
# another fit: a refused model may have no weights of its own, and `ipw()`
# refuses it before it reads the weights. A binomial fit weights a binary
# exposure, and any other fit a dose. `exposure` names the column the outcome
# model reads.
re_outcome_model <- function(weights_from, dat, exposure = NULL) {
  binary <- isTRUE(
    weights_from$family$family %in% c("binomial", "quasibinomial")
  )
  if (is.null(exposure)) {
    exposure <- if (binary) "z" else "dose"
  }

  dat$w <- if (binary) {
    wt_ate(weights_from)
  } else {
    wt_ate(weights_from, stabilize = TRUE)
  }

  stats::lm(
    stats::reformulate(exposure, response = "y"),
    data = dat,
    weights = w
  )
}

# ---- an independent stack for a gaussian random-intercept dose model --------

# A dose with a random intercept of standard deviation `tau` on `n_clusters`
# groups of `sizes` units each, and an outcome that depends on the dose, a
# covariate, and the group. `sizes` is recycled to one size per group. The
# covariate is independent of the groups and the dose model explains little
# of the dose, so stabilized normal weights have a finite variance.
sim_re_dose <- function(seed, n_clusters = 20, sizes = 8, tau = 0) {
  withr::with_seed(seed, {
    sizes <- rep_len(sizes, n_clusters)
    g <- factor(rep(seq_len(n_clusters), times = sizes))
    n <- length(g)
    u <- stats::rnorm(n_clusters)
    x <- stats::rnorm(n)
    dose <- 1 + 0.3 * x + tau * u[g] + stats::rnorm(n)
    y <- 1 + 0.3 * dose + 0.3 * x + u[g] + stats::rnorm(n)
    data.frame(g, x, dose, y)
  })
}

# Derivatives of `f` at `theta` by central differences with one Richardson
# step, column by column.
re_hand_jacobian <- function(f, theta) {
  f0 <- f(theta)
  out <- matrix(0, length(f0), length(theta))
  for (k in seq_along(theta)) {
    h <- 1e-4 * max(abs(theta[[k]]), 0.1)
    diff_at <- function(step) {
      up <- theta
      down <- theta
      up[[k]] <- up[[k]] + step
      down[[k]] <- down[[k]] - step
      (f(up) - f(down)) / (2 * step)
    }
    out[, k] <- (4 * diff_at(h / 2) - diff_at(h)) / 3
  }
  out
}

# The per-group pieces of the gaussian random-intercept model in their general
# form, with each group's marginal covariance `V = sigma2 I + tau2 1 1'`
# written out and inverted: the group's score of the marginal log-likelihood
# in `(beta, tau2, sigma2)`, its share of the derivative of the REML term
# `-0.5 log |sum_j X_j' V_j^-1 X_j|`, and its predicted intercept. `r` is the
# group's residual from the fixed part, and `Hinv` the inverse of the summed
# information of `beta`.
re_hand_group_score <- function(r, X, tau2, sigma2) {
  m <- length(r)
  one <- rep(1, m)
  Vinv <- solve(sigma2 * diag(m) + tau2 * tcrossprod(one))
  Vr <- as.vector(Vinv %*% r)
  c(
    as.vector(crossprod(X, Vr)),
    0.5 * (sum(one * Vr)^2 - sum(Vinv)),
    0.5 * (sum(Vr^2) - sum(diag(Vinv)))
  )
}

re_hand_group_reml <- function(X, tau2, sigma2, Hinv) {
  m <- nrow(X)
  one <- rep(1, m)
  Vinv <- solve(sigma2 * diag(m) + tau2 * tcrossprod(one))
  VX <- Vinv %*% X
  d_tau2 <- -crossprod(crossprod(one, VX))
  d_sigma2 <- -crossprod(VX)
  -0.5 * c(sum(Hinv * d_tau2), sum(Hinv * d_sigma2))
}

re_hand_group_info <- function(X, tau2, sigma2) {
  m <- nrow(X)
  crossprod(X, solve(sigma2 * diag(m) + tau2 * matrix(1, m, m), X))
}

re_hand_blup <- function(r, tau2, sigma2) {
  m <- length(r)
  Vinv <- solve(sigma2 * diag(m) + tau2 * matrix(1, m, m))
  tau2 * sum(Vinv %*% r)
}

# The stacked system of `ipw()` for a gaussian random-intercept dose model
# and a weighted linear outcome model, built from the general forms above and
# solved by Newton's method from `init`, with a CR1 sandwich over `cluster`.
#
# `criterion` is `"REML"`, `"ML"`, or `"held"`, which holds the variances at
# `tau2` and `sigma2` and stacks the rows of `beta` alone. `scale` holds the
# residual variance of the model at a known value. `sigma` is a fixed spread
# of the dose density, as `.sigma` gives one. `stabilize` divides a marginal
# normal density of the dose by the conditional one; otherwise the weight is
# one over the conditional density. `offset` is subtracted from the dose
# before the model's residuals are read. `aliased` is the number of aliased
# columns a REML criterion counts among the coefficients it integrates out:
# each adds `0.5 log(sigma2)` to the criterion, and so `0.5 / sigma2` to the
# residual variance's score, which is spread evenly over the units.
#
# `init` holds the seeds: `beta`, `tau2`, `sigma2`, and `gamma`, the outcome
# model's coefficients. The spread of the dose density and the marginal
# moments are seeded at their own roots.
re_hand_dose_stack <- function(
  dose,
  X,
  group,
  y,
  X_out,
  init,
  criterion = c("REML", "ML", "held"),
  scale = NULL,
  sigma = NULL,
  stabilize = TRUE,
  offset = 0,
  cluster = group,
  aliased = 0
) {
  criterion <- match.arg(criterion)
  group <- as.integer(factor(group))
  cluster <- as.integer(factor(cluster))
  groups <- sort(unique(group))
  cluster_of_group <- vapply(
    groups,
    function(j) unique(cluster[group == j]),
    integer(1)
  )
  a <- dose - offset
  p <- ncol(X)
  n <- length(dose)
  estimate_tau2 <- !identical(criterion, "held")
  estimate_sigma2 <- estimate_tau2 && is.null(scale)

  unpack <- function(theta) {
    pos <- p
    beta <- theta[seq_len(p)]
    tau2 <- init$tau2
    sigma2 <- if (is.null(scale)) init$sigma2 else scale
    if (estimate_tau2) {
      pos <- pos + 1L
      tau2 <- theta[[pos]]
    }
    if (estimate_sigma2) {
      pos <- pos + 1L
      sigma2 <- theta[[pos]]
    }
    sigma2_d <- if (is.null(sigma)) {
      pos <- pos + 1L
      theta[[pos]]
    } else {
      sigma^2
    }
    stab <- NULL
    if (stabilize) {
      stab <- theta[pos + 1:2]
      pos <- pos + 2L
    }
    gamma <- theta[pos + seq_len(ncol(X_out))]
    list(
      beta = beta,
      tau2 = tau2,
      sigma2 = sigma2,
      sigma2_d = sigma2_d,
      stab = stab,
      gamma = gamma
    )
  }

  contributions <- function(theta) {
    th <- unpack(theta)
    r <- as.vector(a - X %*% th$beta)

    group_rows <- matrix(0, length(groups), p + 2L)
    blup <- numeric(n)
    info <- matrix(0, p, p)
    for (k in seq_along(groups)) {
      rows <- group == groups[[k]]
      Xj <- X[rows, , drop = FALSE]
      group_rows[k, ] <- re_hand_group_score(r[rows], Xj, th$tau2, th$sigma2)
      blup[rows] <- re_hand_blup(r[rows], th$tau2, th$sigma2)
      if (p > 0) {
        info <- info + re_hand_group_info(Xj, th$tau2, th$sigma2)
      }
    }
    # A model with no shared column has no coefficients to integrate out, so
    # its REML criterion is the marginal likelihood.
    if (identical(criterion, "REML") && p > 0) {
      Hinv <- solve(info)
      for (k in seq_along(groups)) {
        Xj <- X[group == groups[[k]], , drop = FALSE]
        group_rows[k, p + 1:2] <- group_rows[k, p + 1:2] +
          re_hand_group_reml(Xj, th$tau2, th$sigma2, Hinv)
      }
    }
    if (identical(criterion, "REML") && aliased > 0) {
      n_j <- tabulate(group)[groups]
      group_rows[, p + 2L] <- group_rows[, p + 2L] +
        0.5 * aliased / th$sigma2 * n_j / n
    }
    keep <- c(
      seq_len(p),
      if (estimate_tau2) p + 1L,
      if (estimate_sigma2) p + 2L
    )
    model_rows <- rowsum(
      group_rows[, keep, drop = FALSE],
      cluster_of_group,
      reorder = TRUE
    )

    mu <- offset + as.vector(X %*% th$beta) + blup
    sd_d <- sqrt(th$sigma2_d)
    w <- if (stabilize) {
      stats::dnorm(dose, th$stab[[1]], sqrt(th$stab[[2]])) /
        stats::dnorm(dose, mu, sd_d)
    } else {
      1 / stats::dnorm(dose, mu, sd_d)
    }
    unit_rows <- cbind(
      if (is.null(sigma)) (dose - mu)^2 - th$sigma2_d,
      if (stabilize) {
        cbind(dose - th$stab[[1]], (dose - th$stab[[1]])^2 - th$stab[[2]])
      },
      w * X_out * as.vector(y - X_out %*% th$gamma)
    )

    cbind(model_rows, rowsum(unit_rows, cluster, reorder = TRUE))
  }

  sums <- function(theta) colSums(contributions(theta))

  # The seeds of the spread and the marginal moments are their own roots at
  # the model's seed, which is where `ipw()` seeds them.
  seed_mu <- {
    r0 <- as.vector(a - X %*% init$beta)
    b0 <- numeric(n)
    for (j in groups) {
      rows <- group == j
      b0[rows] <- re_hand_blup(r0[rows], init$tau2, init$sigma2)
    }
    offset + as.vector(X %*% init$beta) + b0
  }
  theta <- c(
    init$beta,
    if (estimate_tau2) init$tau2,
    if (estimate_sigma2) init$sigma2,
    if (is.null(sigma)) mean((dose - seed_mu)^2),
    if (stabilize) c(mean(dose), mean((dose - mean(dose))^2)),
    init$gamma
  )

  for (iteration in 1:50) {
    step <- solve(re_hand_jacobian(sums, theta), sums(theta))
    theta <- theta - step
    if (max(abs(step) / (abs(theta) + 1e-8)) < 1e-12) {
      break
    }
  }

  psi <- contributions(theta)
  bread <- re_hand_jacobian(sums, theta)
  bread_inv <- solve(bread)
  n_clusters <- nrow(psi)
  q <- length(theta)
  vcov <- bread_inv %*%
    crossprod(psi) %*%
    t(bread_inv) *
    n_clusters /
    (n_clusters - 1) *
    (n - 1) /
    (n - q)

  list(
    theta = theta,
    vcov = vcov,
    se = sqrt(diag(vcov)),
    slope = theta[[q]],
    slope_se = sqrt(vcov[q, q])
  )
}

# The seeds of `re_hand_dose_stack()` read from a gaussian `mgcv::gam()` with
# one random intercept: the shared coefficients, the variances in the form the
# criterion's root is read in, and the outcome model's coefficients. `denom`
# is `n - p - aliased` under REML and `n` under ML, with `p` the number of
# shared coefficients and `aliased` the number of aliased columns the REML
# criterion counts. `shared` names the shared coefficients, and defaults to
# every coefficient of the fit outside the random intercept.
re_hand_gam_init <- function(
  ps_mod,
  outcome_mod,
  criterion = "REML",
  shared = NULL,
  aliased = 0
) {
  re <- ps_mod$smooth[[1]]
  cols <- re$first.para:re$last.para
  if (is.null(shared)) {
    shared <- names(stats::coef(ps_mod))[-cols]
  }
  lambda <- ps_mod$full.sp[[1]] * re$S[[1]][1, 1]
  if (length(ps_mod$full.sp) == 0) {
    lambda <- ps_mod$sp[[1]] * re$S[[1]][1, 1]
  }
  b <- stats::coef(ps_mod)[cols]
  n <- length(ps_mod$y)
  p <- length(shared)
  denom <- if (identical(criterion, "ML")) n else n - p - aliased
  sigma2 <- (sum(stats::residuals(ps_mod)^2) + lambda * sum(b^2)) / denom
  list(
    beta = unname(stats::coef(ps_mod)[shared]),
    tau2 = sigma2 / lambda,
    sigma2 = sigma2,
    lambda = lambda,
    gamma = unname(stats::coef(outcome_mod))
  )
}

# The stack of `re_hand_dose_stack()` for the data `dat` with the dose model
# `ps_mod`, the outcome `y ~ dose`, and the model's covariates `~ x`.
re_hand_dose_fit <- function(
  ps_mod,
  outcome_mod,
  dat,
  criterion = "REML",
  group = dat$g,
  ...
) {
  init <- re_hand_gam_init(ps_mod, outcome_mod, criterion)
  re_hand_dose_stack(
    dose = dat$dose,
    X = stats::model.matrix(~x, dat),
    group = group,
    y = dat$y,
    X_out = stats::model.matrix(~dose, dat),
    init = init,
    criterion = criterion,
    ...
  )
}
