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
