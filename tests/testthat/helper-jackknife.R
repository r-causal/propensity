# Helpers for the delete-one-cluster variance of a continuous exposure. Every
# reference here is computed from the models and the data alone, with no code in
# common with the package: the stacked system is written out by hand, its
# per-cluster derivatives are taken by central differences with one Richardson
# step, and the brute-force references refit the models without each cluster.

# Twenty clusters of ten units, a dose with a cluster effect, and an outcome
# with a cluster effect, simulated at a fixed seed. `case`
# says what holds the level `lev` and the third level of the factor `f3`:
# cluster 7 for "nuisance", "sumzero", and "both"; cluster 7 and the first unit
# of cluster 8 for "near"; unit 65 for "unit" and "unitsum"; units 65 and 66
# for "unitnear". `sy`, `sx`, and `sa` multiply the outcome, the covariate, and
# the dose, and `shx` shifts the covariate. A binary outcome is drawn on the
# same linear predictor.
sim_jk_dose <- function(
  case = "nuisance",
  outcome = c("linear", "logistic"),
  sy = 1,
  sx = 1,
  sa = 1,
  shx = 0,
  seed = 11,
  n_clusters = 20,
  size = 10
) {
  outcome <- rlang::arg_match(outcome)
  withr::with_seed(seed, {
    g <- rep(seq_len(n_clusters), each = size)
    n <- length(g)
    u <- stats::rnorm(n_clusters)
    v <- stats::rnorm(n_clusters)
    x <- stats::rnorm(n)
    lev <- as.numeric(g == 7)
    if (case == "near") {
      lev[which(g == 8)[1]] <- 1
    }
    if (case == "unit") {
      lev <- as.numeric(seq_len(n) == 65)
    }
    if (case == "unitnear") {
      lev <- as.numeric(seq_len(n) %in% c(65, 66))
    }
    f3 <- factor(ifelse(g == 7, 3, 1 + (seq_len(n) %% 2)))
    if (case == "unitsum") {
      f3 <- factor(ifelse(seq_len(n) == 65, 3, 1 + (seq_len(n) %% 2)))
    }
    a <- 0.3 * x + 0.2 * u[g] + stats::rnorm(n)
    eta <- a + 0.5 * x + lev + 0.5 * v[g]
    y <- if (outcome == "linear") {
      (eta + stats::rnorm(n)) * sy
    } else {
      stats::rbinom(n, 1, stats::plogis(0.6 * eta - 0.3))
    }
    data.frame(g = g, x = x * sx + shx, a = a * sa, lev = lev, f3 = f3, y = y)
  })
}

# The two models of a fit to `sim_jk_dose()` data: the dose model `ps_formula`
# by least squares, stabilized normal weights from it, and the weighted outcome
# model `out_formula`, gaussian or quasibinomial. `contrasts` is passed to the
# outcome model. The data are returned with the weights as the column `w`.
fit_jk_models <- function(
  dat,
  ps_formula = a ~ x,
  out_formula = y ~ a + x + lev,
  outcome = c("linear", "logistic"),
  contrasts = NULL
) {
  outcome <- rlang::arg_match(outcome)
  ps <- stats::lm(ps_formula, data = dat)
  dat$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps, .exposure = dat$a, stabilize = TRUE)
  )
  out <- if (outcome == "linear") {
    stats::glm(out_formula, data = dat, weights = w, contrasts = contrasts)
  } else {
    stats::glm(
      out_formula,
      data = dat,
      weights = w,
      family = stats::quasibinomial(),
      contrasts = contrasts,
      control = stats::glm.control(epsilon = 1e-14, maxit = 200)
    )
  }
  list(ps = ps, out = out, dat = dat)
}

# The stacked system of a continuous exposure with a least-squares dose model
# and stabilized normal weights, written out unit by unit in the order `ipw()`
# stacks it: the dose model's coefficients, its residual variance (the mean of
# the squared residuals), the mean and variance of the dose, and the weighted
# outcome model's coefficients. The weight of a unit is the normal density of
# its dose at the marginal moments over the normal density at its fitted mean
# and the residual variance. `cluster` holds the cluster of each unit, and each
# unit is its own cluster without it. The root is found by Newton's method from
# the fitted models.
#
# Returns the root, `contributions(theta)`, the sums of the equations within
# each cluster (one row per cluster), and the names of the parameters.
jk_hand_stack <- function(fits, cluster = NULL, outcome = "linear") {
  dat <- fits$dat
  X <- stats::model.matrix(fits$ps)
  X_out <- stats::model.matrix(fits$out)
  a <- dat$a
  y <- dat$y
  n <- length(a)
  if (is.null(cluster)) {
    cluster <- seq_len(n)
  }
  cluster <- match(cluster, unique(cluster))
  p <- ncol(X)
  k <- ncol(X_out)
  inverse_link <- if (outcome == "linear") identity else stats::plogis

  unit_rows <- function(theta) {
    beta <- theta[seq_len(p)]
    sigma2_d <- theta[[p + 1]]
    mu_a <- theta[[p + 2]]
    sigma2_a <- theta[[p + 3]]
    gamma <- theta[p + 3 + seq_len(k)]
    r <- as.vector(a - X %*% beta)
    w <- stats::dnorm(a, mu_a, sqrt(sigma2_a)) /
      stats::dnorm(r, 0, sqrt(sigma2_d))
    residual <- as.vector(y - inverse_link(X_out %*% gamma))
    cbind(
      X * r,
      r^2 - sigma2_d,
      a - mu_a,
      (a - mu_a)^2 - sigma2_a,
      X_out * (w * residual)
    )
  }
  contributions <- function(theta) {
    rowsum(unit_rows(theta), cluster, reorder = TRUE)
  }
  sums <- function(theta) colSums(unit_rows(theta))

  beta <- unname(stats::coef(fits$ps))
  r <- as.vector(a - X %*% beta)
  theta <- c(
    beta,
    mean(r^2),
    mean(a),
    mean((a - mean(a))^2),
    unname(stats::coef(fits$out))
  )
  for (iteration in 1:50) {
    step <- solve(re_hand_jacobian(sums, theta), sums(theta))
    theta <- theta - step
    if (max(abs(step) / (abs(theta) + 1e-8)) < 1e-13) {
      break
    }
  }

  list(
    theta = theta,
    contributions = contributions,
    names = c(colnames(X), "sigma2_d", "mu_a", "sigma2_a", colnames(X_out))
  )
}

# The delete-one-cluster variance of a stack whose cluster sums are
# `contributions(theta)` (one row per cluster), at its root `theta`. Each
# cluster's derivative is taken by central differences with one Richardson
# step, `d_j` solves `(A - A_j) d_j = psi_j`, and the variance is
# `(G - 1) / G` times the sum of `d_j d_j'`.
#
# `null(j)` gives, for a cluster whose deletion leaves directions of the
# parameters undetermined, a basis of those directions as the columns of a
# matrix, and `NULL` for every other cluster. Such a cluster's equations are
# solved with the steps along those directions held at zero, as a least-squares
# problem with that constraint appended. Any other choice of the undetermined
# part gives the same `d_j` for a parameter those directions do not move.
hand_jackknife <- function(contributions, theta, null = function(j) NULL) {
  psi <- contributions(theta)
  G <- nrow(psi)
  q <- length(theta)
  Aj <- array(0, c(G, q, q))
  for (k in seq_len(q)) {
    h <- 1e-4 * max(abs(theta[[k]]), 0.1)
    diff_at <- function(step) {
      up <- theta
      down <- theta
      up[[k]] <- up[[k]] + step
      down[[k]] <- down[[k]] - step
      (contributions(up) - contributions(down)) / (2 * step)
    }
    Aj[,, k] <- (4 * diff_at(h / 2) - diff_at(h)) / 3
  }
  A <- apply(Aj, c(2, 3), sum)
  d <- matrix(0, G, q)
  for (j in seq_len(G)) {
    lhs <- A - Aj[j, , ]
    basis <- null(j)
    d[j, ] <- if (is.null(basis)) {
      solve(lhs, psi[j, ])
    } else {
      qr.solve(
        rbind(lhs, t(basis)),
        c(psi[j, ], numeric(ncol(basis)))
      )
    }
  }
  V <- crossprod(d) * (G - 1) / G
  list(V = V, se = sqrt(diag(V)), d = d, A = A, Aj = Aj, psi = psi)
}

# The unit basis vectors of `q` parameters at `positions`, as the columns of a
# matrix.
hand_basis <- function(q, positions) {
  out <- matrix(0, q, length(positions))
  out[cbind(positions, seq_along(positions))] <- 1
  out
}

# The brute-force delete-one-cluster variance of the estimates `estimate(d)`
# returns: the models are refit without each cluster in turn, and the variance
# is `(G - 1) / G` times the sum of the squared changes from the estimates on
# all the data. `estimate(d, j)` is called with the data left after deleting
# cluster `j` (and `j = 0` for all the data).
brute_jackknife <- function(dat, cluster, estimate) {
  full <- estimate(dat, 0L)
  clusters <- unique(cluster)
  G <- length(clusters)
  changes <- do.call(
    rbind,
    lapply(
      seq_along(clusters),
      function(j) estimate(dat[cluster != clusters[[j]], ], j) - full
    )
  )
  V <- crossprod(changes) * (G - 1) / G
  list(V = V, se = sqrt(diag(V)))
}

# The closed-form delete-one variance of a weighted regression with the
# weights read as known: with `A = X' W X` and each cluster's part
# `A_j = X_j' W_j X_j` in the working weights, and `psi_j = X_j' W_j r_j` in
# the working residuals, `d_j = (A - A_j)^-1 psi_j` and the variance is
# `(G - 1) / G` times the sum of `d_j d_j'`. Each unit is a cluster without
# `cluster`.
hand_robust_jackknife <- function(model, cluster = NULL) {
  X <- stats::model.matrix(model)
  W <- stats::weights(model, type = "working")
  r <- stats::residuals(model, type = "working")
  n <- nrow(X)
  if (is.null(cluster)) {
    cluster <- seq_len(n)
  }
  A <- crossprod(X, W * X)
  clusters <- unique(cluster)
  G <- length(clusters)
  d <- t(vapply(
    clusters,
    function(j) {
      rows <- cluster == j
      Xj <- X[rows, , drop = FALSE]
      Wj <- W[rows]
      solve(
        A - crossprod(Xj, Wj * Xj),
        crossprod(Xj, Wj * r[rows])
      )
    },
    numeric(ncol(X))
  ))
  V <- crossprod(d) * (G - 1) / G
  dimnames(V) <- list(colnames(X), colnames(X))
  V
}

# The flagged rows of a variance matrix, by name: those whose diagonal entry
# is missing.
jk_missing <- function(V) {
  rownames(V)[is.na(diag(V))]
}

# The classes of the conditions `expr` raises, with its value. Messages are
# let through the quiet option, so that a message the package would print is
# seen here, and every condition is muffled after it is recorded.
jk_conditions <- function(expr) {
  seen <- new.env(parent = emptyenv())
  seen$classes <- character()
  value <- withr::with_options(
    list(propensity.quiet = FALSE),
    withCallingHandlers(
      expr,
      message = function(cnd) {
        seen$classes <- c(seen$classes, class(cnd)[[1]])
        invokeRestart("muffleMessage")
      },
      warning = function(cnd) {
        seen$classes <- c(seen$classes, class(cnd)[[1]])
        invokeRestart("muffleWarning")
      }
    )
  )
  list(value = value, classes = seen$classes)
}

# Runs `code` and records the arguments of every call to
# `ipw_jackknife_variance()` it makes, in order, beside the value of the call.
# A fit whose ladder finds no agreeing pair of steps stops with an error, and
# the values of the steps it tried are the evidence of why. With `catch`, a
# condition of that class ends `code` and is returned as `result`, and the
# values recorded before it are kept.
jk_capture <- function(code, catch = NULL) {
  real <- ipw_jackknife_variance
  seen <- new.env(parent = emptyenv())
  seen$calls <- list()
  seen$values <- list()
  run <- function() {
    with_mocked_bindings(
      code,
      ipw_jackknife_variance = function(...) {
        value <- real(...)
        seen$calls[[length(seen$calls) + 1L]] <- list(...)
        seen$values[[length(seen$values) + 1L]] <- value
        value
      }
    )
  }
  result <- if (is.null(catch)) {
    run()
  } else {
    handlers <- stats::setNames(list(function(cnd) cnd), catch)
    do.call(tryCatch, c(list(quote(run())), handlers), envir = environment())
  }
  list(result = result, calls = seen$calls, values = seen$values)
}
