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
