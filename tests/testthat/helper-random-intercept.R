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

# `ipw()` with the warning about shrunk predicted intercepts silenced by its
# class. The groups in most of these tests are small, so their intercepts are
# shrunk enough that `ipw()` warns about the confounding by cluster they
# leave. A test that is not about that warning calls this instead, and every
# other condition still reaches it.
re_ipw <- function(...) {
  suppressWarnings(ipw(...), classes = "propensity_ipw_re_shrinkage_warning")
}

# The value of `expr` and the classes of every warning it raises, in order,
# with each muffled.
re_caught_warnings <- function(expr) {
  seen <- new.env(parent = emptyenv())
  seen$classes <- character(0)
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      seen$classes <- c(seen$classes, class(w)[[1]])
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, classes = seen$classes)
}

# The classes of every warning `expr` raises, in order, with each muffled.
re_warning_classes <- function(expr) {
  re_caught_warnings(expr)$classes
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
# solved by Newton's method from `init`, with the delete-one-cluster variance
# over `cluster`.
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
# `penalty` is the penalty `S` of the smooths beside the random intercept, on
# the columns of `X` and at their fitted smoothing parameters. The criterion
# loses `beta' S beta / (2 sigma2)` and gains `0.5 log |S / sigma2|_+`, and
# its log-determinant is taken over `H + S / sigma2`, where `H` is the summed
# information of `beta`: over every coefficient under REML, and over the
# range of `S` under ML. The terms of the penalty belong to no group and are
# spread evenly over the units, each group taking `n_j / n` of them.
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
  aliased = 0,
  penalty = init$penalty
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
  S <- if (is.null(penalty)) matrix(0, p, p) else penalty
  rank_S <- re_hand_penalty_rank(S)
  share <- tabulate(group)[groups] / n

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
    # its REML criterion is the marginal likelihood, and ML integrates out
    # only the coefficients a penalty reaches.
    integrates <- p > 0 &&
      (identical(criterion, "REML") ||
        (identical(criterion, "ML") && rank_S > 0))
    P <- matrix(0, p, p)
    if (integrates) {
      P <- re_hand_remainder(info + S / th$sigma2, S, criterion)
      for (k in seq_along(groups)) {
        Xj <- X[group == groups[[k]], , drop = FALSE]
        group_rows[k, p + 1:2] <- group_rows[k, p + 1:2] +
          re_hand_group_reml(Xj, th$tau2, th$sigma2, P)
      }
    }
    if (rank_S > 0) {
      S_beta <- as.vector(S %*% th$beta)
      group_rows[, seq_len(p)] <- group_rows[, seq_len(p), drop = FALSE] -
        outer(share, S_beta) / th$sigma2
      group_rows[, p + 2L] <- group_rows[, p + 2L] +
        share *
          (sum(th$beta * S_beta) /
            (2 * th$sigma2^2) -
            rank_S / (2 * th$sigma2) +
            0.5 * sum(P * S) / th$sigma2^2)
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

  # A continuous exposure reports the delete-one-cluster variance.
  q <- length(theta)
  vcov <- hand_jackknife(contributions, theta)$V

  list(
    theta = theta,
    vcov = vcov,
    se = sqrt(diag(vcov)),
    slope = theta[[q]],
    slope_se = sqrt(vcov[q, q]),
    contributions = contributions
  )
}

# The seeds of `re_hand_dose_stack()` read from a gaussian `mgcv::gam()` with
# one random intercept: the shared coefficients, the variances in the form the
# criterion's root is read in, the penalty of the shared coefficients from any
# other smooth, and the outcome model's coefficients. The residual variance is
# the penalized residual sum of squares over `n - p - aliased + r` under REML
# and over `n` under ML, with `p` the number of shared coefficients,
# `aliased` the number of aliased columns the REML criterion counts, and `r`
# the rank of the penalty. `shared` names the shared coefficients, and
# defaults to every coefficient of the fit outside the random intercept.
re_hand_gam_init <- function(
  ps_mod,
  outcome_mod,
  criterion = "REML",
  shared = NULL,
  aliased = 0
) {
  pieces <- re_hand_gam_pieces(ps_mod)
  cols <- pieces$cols
  coefs <- stats::coef(ps_mod)
  if (is.null(shared)) {
    shared <- names(coefs)[-cols]
  }
  S <- pieces$S[shared, shared, drop = FALSE]
  alpha <- coefs[shared]
  lambda <- pieces$lambda
  b <- coefs[cols]
  n <- length(ps_mod$y)
  p <- length(shared)
  denom <- if (identical(criterion, "ML")) {
    n
  } else {
    n - p - aliased + re_hand_penalty_rank(S)
  }
  penalized_rss <- sum(stats::residuals(ps_mod)^2) +
    sum(alpha * (S %*% alpha)) +
    lambda * sum(b^2)
  sigma2 <- penalized_rss / denom
  list(
    beta = unname(alpha),
    tau2 = sigma2 / lambda,
    sigma2 = sigma2,
    lambda = lambda,
    penalty = unname(S),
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

# ---- an independent stack for a binomial random-intercept propensity model --

# A binary exposure with a random intercept of standard deviation `tau` on
# `n_clusters` groups of `sizes` units each, and an outcome that depends on the
# exposure, a covariate, and the group. `sizes` is recycled to one size per
# group, and `intercept` and `slope` are the intercept and the coefficient of
# the covariate in the exposure's linear predictor.
sim_re_binary <- function(
  seed,
  n_clusters = 20,
  sizes = 12,
  tau = 0.8,
  intercept = -0.2,
  slope = 0.6
) {
  withr::with_seed(seed, {
    sizes <- rep_len(sizes, n_clusters)
    g <- factor(rep(seq_len(n_clusters), times = sizes))
    n <- length(g)
    u <- stats::rnorm(n_clusters)
    x <- stats::rnorm(n)
    z <- stats::rbinom(n, 1, stats::plogis(intercept + slope * x + tau * u[g]))
    y <- 1 + 0.5 * z + 0.3 * x + u[g] + stats::rnorm(n)
    data.frame(g, x, z, y)
  })
}

# The predicted intercept of each group of a logistic model with a random
# intercept of variance `tau2`, given the fixed part of the linear predictor
# `eta0`: the root of the derivative of the group's log posterior,
# `g(b) = sum(z - expit(eta0 + b)) - b / tau2`, found one group at a time.
# `g` decreases in `b` and changes sign between `-tau2 n` and `tau2 n`, so a
# Newton step is taken where it stays inside the bracket of the root and the
# bracket is halved where it does not. The search stops when a step is within
# rounding of `b`, or after 200 steps, when it has reached the rounding of `g`.
re_hand_binary_modes <- function(eta0, z, group, tau2, start = NULL) {
  n_groups <- max(group)
  b <- if (is.null(start)) numeric(n_groups) else as.double(start)
  for (j in seq_len(n_groups)) {
    rows <- group == j
    e0 <- eta0[rows]
    zj <- z[rows]
    lo <- -tau2 * sum(rows) - 1
    hi <- tau2 * sum(rows) + 1
    bj <- min(max(b[[j]], lo), hi)
    for (iteration in 1:200) {
      p <- stats::plogis(e0 + bj)
      g <- sum(zj - p) - bj / tau2
      if (g > 0) {
        lo <- bj
      } else {
        hi <- bj
      }
      next_b <- bj + g / (sum(p * (1 - p)) + 1 / tau2)
      if (next_b <= lo || next_b >= hi) {
        next_b <- (lo + hi) / 2
      }
      done <- abs(next_b - bj) <= 4 * .Machine$double.eps * (1 + abs(bj))
      bj <- next_b
      if (done) {
        break
      }
    }
    b[[j]] <- bj
  }
  b
}

# The rows of each group for a logistic model with a random intercept, fit at
# the joint mode of its penalized likelihood and with its variance chosen by
# the Laplace approximation to the marginal (ML) or restricted (REML)
# likelihood along that mode. One row per group, in the columns
# `(beta, tau2, delta)`, where `delta` is the derivative of the joint-mode
# coefficients in `tau2`, carried as parameters with rows of their own. With
# `reml = NA` the variance is held, and the rows are those of `beta` alone.
# Each group's pieces are written out one group at a time, with
# `D = W + 1 / tau2`.
#
# `penalty` is the penalty `S` of the smooths beside the random intercept, on
# the columns of `X` and at their fitted smoothing parameters. The joint mode
# is that of the likelihood less `beta' S beta / 2`, and the log-determinant
# of the criterion is taken over `M + S`: over every coefficient under REML,
# and over the range of `S` under ML. The terms of the penalty belong to no
# group and are spread evenly over the units.
re_hand_binary_rows <- function(
  beta,
  tau2,
  delta,
  X,
  z,
  group,
  offset = 0,
  reml = FALSE,
  start = NULL,
  penalty = NULL
) {
  p <- ncol(X)
  eta0 <- offset + as.vector(X %*% beta)
  b <- re_hand_binary_modes(eta0, z, group, tau2, start)
  n_groups <- max(group)
  held <- is.na(reml)
  S <- if (is.null(penalty)) matrix(0, p, p) else penalty
  rank_S <- re_hand_penalty_rank(S)
  share <- tabulate(group, n_groups) / length(z)
  S_beta <- as.vector(S %*% beta)

  pieces <- lapply(seq_len(n_groups), function(j) {
    rows <- group == j
    Xj <- X[rows, , drop = FALSE]
    e <- stats::plogis(eta0[rows] + b[[j]])
    w <- e * (1 - e)
    w1 <- w * (1 - 2 * e)
    D <- sum(w) + 1 / tau2
    q <- colSums(w * Xj)
    list(
      Xj = Xj,
      w = w,
      w1 = w1,
      b = b[[j]],
      W = sum(w),
      T = sum(w1),
      D = D,
      q = q,
      q1 = colSums(w1 * Xj),
      u = colSums((z[rows] - e) * Xj),
      A = -(crossprod(Xj, w * Xj) - tcrossprod(q) / D)
    )
  })

  if (held) {
    out <- do.call(rbind, lapply(pieces, function(pc) pc$u))
    out <- matrix(out, n_groups, p) - outer(share, S_beta)
    return(list(rows = out, modes = b))
  }

  M <- -Reduce(`+`, lapply(pieces, function(pc) pc$A), matrix(0, p, p))
  integrates <- p > 0 && (isTRUE(reml) || rank_S > 0)
  P <- if (integrates) {
    re_hand_remainder(M + S, S, if (isTRUE(reml)) "REML" else "ML")
  }
  rows <- lapply(pieces, function(pc) {
    db_beta <- -pc$q / pc$D
    db_tau2 <- pc$b / (tau2^2 * pc$D)
    c_j <- -pc$q * db_tau2
    kappa <- -0.5 * (pc$q1 + pc$T * db_beta) / pc$D
    l_tau2 <- pc$b^2 /
      (2 * tau2^2) -
      0.5 * (pc$W + pc$T * pc$b / (tau2 * pc$D)) / (tau2 * pc$D)
    tau_row <- l_tau2 + sum((pc$u + kappa) * delta)
    if (integrates) {
      deta <- as.vector(pc$Xj %*% delta) + sum(db_beta * delta) + db_tau2
      dw <- pc$w1 * deta
      dD <- sum(dw) - 1 / tau2^2
      dq <- colSums(dw * pc$Xj)
      dM <- crossprod(pc$Xj, dw * pc$Xj) -
        (tcrossprod(dq, pc$q) + tcrossprod(pc$q, dq)) / pc$D +
        tcrossprod(pc$q) * dD / pc$D^2
      tau_row <- tau_row - 0.5 * sum(diag(P %*% dM))
    }
    c(pc$u, tau_row, as.vector(pc$A %*% delta) + c_j)
  })
  rows <- do.call(rbind, rows)
  if (rank_S > 0) {
    rows[, seq_len(p)] <- rows[, seq_len(p), drop = FALSE] -
      outer(share, S_beta)
    rows[, p + 1L] <- rows[, p + 1L] - share * sum(S_beta * delta)
    rows[, p + 1L + seq_len(p)] <- rows[, p + 1L + seq_len(p), drop = FALSE] -
      outer(share, as.vector(S %*% delta))
  }
  list(rows = rows, modes = b)
}

# The stacked system of `ipw()` for a logistic random-intercept propensity
# score model and a weighted linear outcome model, built from the per-group
# forms above and solved by Newton's method from `init`, with a CR1 sandwich
# over `cluster`. The outcome model's design is `X_out`, and `X1` and `X0` are
# that design with every unit's exposure set to 1 and to 0. They default to
# those of `y ~ z`.
#
# `criterion` is `"REML"`, `"ML"`, or `"held"`, which holds the variance at
# `init$tau2`. `estimand` is `"ate"`, `"att"`, or `"ato"`: the weights are the
# estimand's tilt over the probability of the exposure each unit had, and the
# counterfactual means are standardized to the same tilt. The parameters are
# the model's, the outcome model's coefficients, the two counterfactual means,
# and their difference. `extra` adds that many parameters to the count of the
# CR1 factor, for a result with parameters this stack leaves out, such as the
# means and contrasts within the strata of `.by`. Their rows depend on the
# parameters here but enter none of the rows of these, so they change the
# standard errors here only through that count.
#
# `init` holds the seeds: `beta`, `tau2`, `b` (the predicted intercepts to
# start the modes from), and `gamma`. The derivative `delta` is seeded at the
# root of its rows. `penalty` is the penalty of any other smooth, as
# `re_hand_binary_rows()` reads it.
re_hand_binary_stack <- function(
  z,
  X,
  group,
  y,
  init,
  criterion = c("REML", "ML", "held"),
  estimand = c("ate", "att", "ato"),
  offset = 0,
  cluster = group,
  extra = 0,
  X_out = cbind(1, z),
  X1 = cbind(1, rep(1, length(z))),
  X0 = cbind(1, rep(0, length(z))),
  penalty = init$penalty
) {
  criterion <- match.arg(criterion)
  estimand <- match.arg(estimand)
  group <- as.integer(factor(group))
  cluster <- as.integer(factor(cluster))
  groups <- seq_len(max(group))
  cluster_of_group <- vapply(
    groups,
    function(j) unique(cluster[group == j]),
    integer(1)
  )
  reml <- switch(criterion, REML = TRUE, ML = FALSE, held = NA)
  estimated <- !is.na(reml)
  p <- ncol(X)
  n <- length(z)
  k <- ncol(X_out)
  # The modes of the last evaluation, which the next one starts from.
  last <- new.env(parent = emptyenv())
  last$modes <- init$b

  unpack <- function(theta) {
    pos <- p
    tau2 <- init$tau2
    delta <- numeric(p)
    if (estimated) {
      tau2 <- theta[[p + 1L]]
      delta <- theta[p + 1L + seq_len(p)]
      pos <- 2L * p + 1L
    }
    list(
      beta = theta[seq_len(p)],
      tau2 = tau2,
      delta = delta,
      gamma = theta[pos + seq_len(k)],
      mu = theta[pos + k + 1:2],
      d = theta[[pos + k + 3L]]
    )
  }

  contributions <- function(theta) {
    th <- unpack(theta)
    model <- re_hand_binary_rows(
      th$beta,
      th$tau2,
      th$delta,
      X,
      z,
      group,
      offset = offset,
      reml = reml,
      start = last$modes,
      penalty = penalty
    )
    last$modes <- model$modes
    e <- stats::plogis(
      offset + as.vector(X %*% th$beta) + model$modes[group]
    )
    h <- switch(estimand, ate = rep(1, n), att = e, ato = e * (1 - e))
    w <- h / (z * e + (1 - z) * (1 - e))
    unit_rows <- cbind(
      w * X_out * as.vector(y - X_out %*% th$gamma),
      h * (as.vector(X1 %*% th$gamma) - th$mu[[1]]),
      h * (as.vector(X0 %*% th$gamma) - th$mu[[2]]),
      (th$mu[[1]] - th$mu[[2]] - th$d) / n
    )
    cbind(
      rowsum(model$rows, cluster_of_group, reorder = TRUE),
      rowsum(unit_rows, cluster, reorder = TRUE)
    )
  }

  sums <- function(theta) colSums(contributions(theta))

  theta <- c(init$beta, if (estimated) c(init$tau2, numeric(p)), init$gamma)
  if (estimated && p > 0) {
    delta_rows <- function(delta) {
      re_hand_binary_rows(
        init$beta,
        init$tau2,
        delta,
        X,
        z,
        group,
        offset = offset,
        reml = FALSE,
        start = init$b,
        penalty = penalty
      )$rows[, p + 1L + seq_len(p), drop = FALSE]
    }
    c0 <- colSums(delta_rows(numeric(p)))
    A <- vapply(
      seq_len(p),
      function(k) colSums(delta_rows(replace(numeric(p), k, 1))) - c0,
      numeric(p)
    )
    theta[p + 1L + seq_len(p)] <- -solve(matrix(A, p, p), c0)
  }
  pred1 <- mean(X1 %*% init$gamma)
  pred0 <- mean(X0 %*% init$gamma)
  theta <- c(theta, pred1, pred0, pred1 - pred0)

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
  q <- length(theta) + extra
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
    effect = theta[[last]],
    effect_se = sqrt(vcov[last, last]),
    tau2 = if (estimated) theta[[p + 1L]] else init$tau2,
    tau2_se = if (estimated) sqrt(vcov[p + 1L, p + 1L]) else NA_real_
  )
}

# The seeds of `re_hand_binary_stack()` read from a binomial `mgcv::gam()`
# with one random intercept: the shared coefficients, the variance
# `1 / lambda`, the predicted intercepts, the penalty of the shared
# coefficients from any other smooth, and the outcome model's coefficients.
# `shared` names the shared coefficients, and defaults to every coefficient
# of the fit outside the random intercept.
re_hand_binary_gam_init <- function(ps_mod, outcome_mod, shared = NULL) {
  pieces <- re_hand_gam_pieces(ps_mod)
  cols <- pieces$cols
  if (is.null(shared)) {
    shared <- names(stats::coef(ps_mod))[-cols]
  }
  list(
    beta = unname(stats::coef(ps_mod)[shared]),
    tau2 = 1 / pieces$lambda,
    b = unname(stats::coef(ps_mod)[cols]),
    penalty = unname(pieces$S[shared, shared, drop = FALSE]),
    gamma = unname(stats::coef(outcome_mod))
  )
}

# The stack of `re_hand_binary_stack()` for the data `dat` with the
# propensity score model `ps_mod`, the outcome model `outcome_mod`, and the
# propensity score model's covariates `covariates`.
re_hand_binary_fit <- function(
  ps_mod,
  outcome_mod,
  dat,
  criterion = "REML",
  covariates = ~x,
  group = dat$g,
  ...
) {
  outcome <- stats::delete.response(stats::terms(outcome_mod))
  design_at <- function(value) {
    dat$z <- value
    stats::model.matrix(outcome, dat)
  }
  re_hand_binary_stack(
    z = dat$z,
    X = stats::model.matrix(covariates, dat),
    group = group,
    y = dat$y,
    init = re_hand_binary_gam_init(ps_mod, outcome_mod),
    criterion = criterion,
    X_out = design_at(dat$z),
    X1 = design_at(1),
    X0 = design_at(0),
    ...
  )
}

# The difference of the counterfactual means `ipw()` reports.
re_effect_row <- function(result) {
  est <- result$estimates
  est[est$effect == "diff", , drop = FALSE][1, ]
}

# ---- other smooths beside the random intercept -----------------------------

# Clustered data with a second covariate `x2` whose effect on both exposures
# and on the outcome is not linear, for propensity score models with a smooth
# of it beside the random intercept.
sim_re_smooth <- function(seed = 3311, n_clusters = 20, size = 12) {
  withr::with_seed(seed, {
    n <- n_clusters * size
    g <- factor(rep(seq_len(n_clusters), each = size))
    u <- stats::rnorm(n_clusters, sd = 0.8)
    x <- stats::rnorm(n)
    x2 <- stats::runif(n, -2, 2)
    z <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.6 * x + sin(2 * x2) + u[g]))
    dose <- 1 + 0.3 * x + 0.8 * sin(2 * x2) + 0.4 * u[g] + stats::rnorm(n)
    y <- 1 +
      0.5 * z +
      0.3 * dose +
      0.3 * x +
      0.3 * sin(2 * x2) +
      u[g] +
      stats::rnorm(n)
    data.frame(g, x, x2, z, dose, y)
  })
}

# The pieces of a fitted `mgcv::gam()` with one random intercept, read from
# the fit: the columns of the random intercept, its smoothing parameter on the
# scale of its penalty, the design of every other column, and the penalty of
# those columns, with each smooth's penalty matrices scaled by their
# smoothing parameters. The penalty and the design are named by coefficient.
re_hand_gam_pieces <- function(ps_mod) {
  is_re <- vapply(ps_mod$smooth, inherits, logical(1), "random.effect")
  re <- ps_mod$smooth[[which(is_re)]]
  cols <- re$first.para:re$last.para
  sp <- if (length(ps_mod$full.sp) > 0) ps_mod$full.sp else ps_mod$sp
  coef_names <- names(stats::coef(ps_mod))
  full <- matrix(0, length(coef_names), length(coef_names))
  dimnames(full) <- list(coef_names, coef_names)
  k <- 0
  for (smooth in ps_mod$smooth) {
    idx <- smooth$first.para:smooth$last.para
    for (S in smooth$S) {
      k <- k + 1
      full[idx, idx] <- full[idx, idx] + sp[[k]] * S
    }
  }
  X <- stats::model.matrix(ps_mod)
  colnames(X) <- coef_names
  list(
    cols = cols,
    lambda = full[cols[[1]], cols[[1]]],
    X = X[, -cols, drop = FALSE],
    S = full[-cols, -cols, drop = FALSE]
  )
}

# The rank of a penalty, from its eigenvalues.
re_hand_penalty_rank <- function(S) {
  if (!any(S != 0)) {
    return(0L)
  }
  values <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  sum(values > 1e-10 * max(values))
}

# The matrix the derivative of a criterion's log-determinant is traced
# against, for the information `Hs` with the penalty `S` added: its inverse
# under REML, which integrates every coefficient out, and under ML, which
# integrates out the range of `S` alone, `Q (Q' Hs Q)^-1 Q'` with `Q` a basis
# of that range.
re_hand_remainder <- function(Hs, S, criterion) {
  if (identical(criterion, "REML")) {
    return(solve(Hs))
  }
  if (!any(S != 0)) {
    return(matrix(0, nrow(S), ncol(S)))
  }
  decomposition <- eigen(S, symmetric = TRUE)
  values <- decomposition$values
  Q <- decomposition$vectors[, values > 1e-10 * max(values), drop = FALSE]
  Q %*% solve(crossprod(Q, Hs %*% Q), t(Q))
}

# The stack of `re_hand_dose_stack()` for a dose model with other smooths
# beside its random intercept, read on the model's own design, with the
# outcome `y ~ dose`.
re_hand_smooth_dose_fit <- function(
  ps_mod,
  outcome_mod,
  dat,
  criterion = "REML",
  shared = NULL,
  aliased = 0,
  ...
) {
  pieces <- re_hand_gam_pieces(ps_mod)
  init <- re_hand_gam_init(
    ps_mod,
    outcome_mod,
    if (identical(criterion, "held")) "REML" else criterion,
    shared = shared,
    aliased = aliased
  )
  if (is.null(shared)) {
    shared <- colnames(pieces$X)
  }
  re_hand_dose_stack(
    dose = dat$dose,
    X = pieces$X[, shared, drop = FALSE],
    group = dat$g,
    y = dat$y,
    X_out = stats::model.matrix(~dose, dat),
    init = init,
    criterion = criterion,
    aliased = aliased,
    ...
  )
}

# The stack of `re_hand_binary_stack()` for a binomial model with other
# smooths beside its random intercept, read on the model's own design.
re_hand_smooth_binary_fit <- function(
  ps_mod,
  outcome_mod,
  dat,
  criterion = "REML",
  ...
) {
  pieces <- re_hand_gam_pieces(ps_mod)
  outcome <- stats::delete.response(stats::terms(outcome_mod))
  design_at <- function(value) {
    dat$z <- value
    stats::model.matrix(outcome, dat)
  }
  re_hand_binary_stack(
    z = dat$z,
    X = unname(pieces$X),
    group = dat$g,
    y = dat$y,
    init = re_hand_binary_gam_init(ps_mod, outcome_mod),
    criterion = criterion,
    X_out = design_at(dat$z),
    X1 = design_at(1),
    X0 = design_at(0),
    ...
  )
}

# The stack of a fit with every smoothing parameter supplied, built with every
# coefficient as a parameter, the predicted intercepts included, rather than
# with the intercepts profiled out: the penalized score of each coefficient,
# with the penalty of the random intercept in the rows of its own group and
# the penalty of the other smooths spread evenly over the units. The outcome is
# `y ~ dose` with stabilized normal weights for a gaussian fit and `y ~ z`
# with ATE weights for a binomial one, for which the counterfactual means and
# their difference are stacked too. The result is the last parameter, the
# outcome model's slope or the difference of the means, and its standard
# error: the delete-one-cluster one for a gaussian fit, with each group's
# predicted intercept held when the group is left out, and the CR1 sandwich
# for a binomial one, with the predicted intercepts left out of the count of
# its factor.
re_hand_unprofiled_stack <- function(ps_mod, dat) {
  binary <- identical(ps_mod$family$family, "binomial")
  pieces <- re_hand_gam_pieces(ps_mod)
  X <- unname(pieces$X)
  S <- unname(pieces$S)
  lambda <- pieces$lambda
  Z <- unname(stats::model.matrix(ps_mod)[, pieces$cols])
  p <- ncol(X)
  n <- nrow(X)
  group <- as.integer(dat$g)
  n_groups <- max(group)
  n_j <- tabulate(group, n_groups)
  a <- if (binary) dat$z else dat$dose
  X_out <- cbind(1, a)

  contributions <- function(theta) {
    alpha <- theta[seq_len(p)]
    b <- theta[p + seq_len(n_groups)]
    pos <- p + n_groups
    eta <- as.vector(X %*% alpha) + b[group]
    mu <- if (binary) stats::plogis(eta) else eta
    resid <- a - mu
    alpha_rows <- X *
      resid -
      matrix(as.vector(S %*% alpha) / n, n, p, byrow = TRUE)
    b_rows <- Z * resid - Z * (lambda * b[group] / n_j[group])
    if (binary) {
      gamma <- theta[pos + 1:2]
      means <- theta[pos + 3:4]
      difference <- theta[[pos + 5]]
      w <- 1 / (a * mu + (1 - a) * (1 - mu))
      unit <- cbind(
        w * X_out * as.vector(dat$y - X_out %*% gamma),
        gamma[[1]] + gamma[[2]] - means[[1]],
        gamma[[1]] - means[[2]],
        (means[[1]] - means[[2]] - difference) / n
      )
    } else {
      sigma2_d <- theta[[pos + 1]]
      marginal <- theta[pos + 2:3]
      gamma <- theta[pos + 4:5]
      w <- stats::dnorm(a, marginal[[1]], sqrt(marginal[[2]])) /
        stats::dnorm(a, eta, sqrt(sigma2_d))
      unit <- cbind(
        (a - eta)^2 - sigma2_d,
        a - marginal[[1]],
        (a - marginal[[1]])^2 - marginal[[2]],
        w * X_out * as.vector(dat$y - X_out %*% gamma)
      )
    }
    rowsum(cbind(alpha_rows, b_rows, unit), group, reorder = TRUE)
  }
  sums <- function(theta) colSums(contributions(theta))

  coefs <- stats::coef(ps_mod)
  dat$w <- if (binary) wt_ate(ps_mod) else wt_ate(ps_mod, stabilize = TRUE)
  outcome_mod <- stats::lm(
    if (binary) y ~ z else y ~ dose,
    data = dat,
    weights = w
  )
  gamma <- unname(stats::coef(outcome_mod))
  theta <- c(unname(coefs[-pieces$cols]), unname(coefs[pieces$cols]))
  theta <- if (binary) {
    c(theta, gamma, sum(gamma), gamma[[1]], gamma[[2]])
  } else {
    c(
      theta,
      mean((a - stats::fitted(ps_mod))^2),
      mean(a),
      mean((a - mean(a))^2),
      gamma
    )
  }
  for (iteration in 1:50) {
    step <- solve(re_hand_jacobian(sums, theta), sums(theta))
    theta <- theta - step
    if (max(abs(step) / (abs(theta) + 1e-8)) < 1e-11) {
      break
    }
  }

  last <- length(theta)
  if (!binary) {
    # A continuous exposure reports the delete-one-cluster variance. Without
    # group j its predicted intercept has no equation, and it is held.
    vcov <- hand_jackknife(
      contributions,
      theta,
      function(j) hand_basis(last, p + j)
    )$V
    return(list(estimate = theta[[last]], std.err = sqrt(vcov[last, last])))
  }
  psi <- contributions(theta)
  bread_inv <- solve(re_hand_jacobian(sums, theta))
  q <- length(theta) - n_groups
  vcov <- bread_inv %*%
    crossprod(psi) %*%
    t(bread_inv) *
    n_groups /
    (n_groups - 1) *
    (n - 1) /
    (n - q)
  list(estimate = theta[[last]], std.err = sqrt(vcov[last, last]))
}
