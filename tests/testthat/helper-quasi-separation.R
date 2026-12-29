# A binary exposure with a covariate cell that holds units of one exposure
# level only: `xs` is 1 for every exposed unit and for about a third of the
# unexposed ones, so the units with `xs == 0` are all unexposed. With
# `side = "upper"` the roles are mirrored and the cell is all exposed.
#
# A fit of this is quasi-separated. Its maximum likelihood estimate is not
# finite, the iterations push the coefficient of `xs` out until they stop, and
# the fitted probabilities in the cell come close to 0 or 1 without reaching
# either in double precision, so a count of saturated scores finds none.
quasi_separation_data <- function(side = c("lower", "upper"), n = 700) {
  side <- match.arg(side)
  withr::local_seed(7)
  dat <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rbinom(n, 1, 0.5))
  dat$z <- rbinom(
    n,
    1,
    plogis(sin(2 * dat$x1) + 0.5 * dat$x2 - 0.3 * dat$x3)
  )
  dat$y <- 1 + dat$z + dat$x1 + rnorm(n)
  u <- withr::with_seed(3, runif(n))
  focal <- if (side == "lower") 1 else 0
  dat$xs <- as.numeric(dat$z == focal | u < 0.3)
  dat
}

# The weights a user builds from such a fit, and the marginal outcome model they
# fit. The fit warns that fitted probabilities near 0 or 1 occurred, which is
# the fixture working as intended.
quasi_separation_models <- function(dat, ps_mod) {
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    suppressWarnings(wt_ate(as.double(fitted(ps_mod)), dat$z))
  )
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)
  list(ps_mod = ps_mod, outcome_mod = outcome_mod, wts = wts)
}

# The design columns of a site factor with levels "a" and "rare", or "a", "b",
# and "rare" when `b = TRUE`, where `rare` picks out the units of the last
# level and the others alternate between "a" and "b". They are the columns
# `model.matrix()` gives the factor, under the same names, so a fit on them is
# the fit on the factor. They are entered as numbers because `ipw()` refuses a
# factor level at which every unit has one exposure before it reads the fit,
# and the weight functions warn about one; as numbers, the cell reaches the
# separation and precision readings these fixtures test.
rare_site_columns <- function(dat, rare, b = TRUE) {
  if (b) {
    alternate <- rep(c(FALSE, TRUE), length.out = nrow(dat))
    dat$siteb <- as.numeric(!rare & alternate)
  }
  dat$siterare <- as.numeric(rare)
  dat
}
