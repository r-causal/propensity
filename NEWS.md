# propensity 0.2.0

## Breaking changes

* **`wt_cens()` codes its indicator as 1 for a censored unit and gives
  censored units weight 0.** A numeric `.propensity` is each unit's
  probability of being censored, as `glm(censored ~ x, family = binomial())`
  fits, and an uncensored unit's weight is `1 / (1 - p)`. 0.1.0 used the
  `wt_ate()` formula, which gives an uncensored unit the same weight,
  `1 / P(uncensored)`, under either coding, and gave censored units a nonzero
  weight. Code that coded 1 as uncensored, as the 0.1.0 vignette did, must
  recode, or it silently gets inverted weights. Code that already passed 1 for
  censored with the probability of being censored keeps its uncensored units'
  weights, and its censored units now get 0. `wt_trunc()` reads these zeros as
  censored units: no lower bound raises them, and `method = "pctl"` and
  `"count"` read their bounds from the other units.

* `ipw()` is now an S3 generic owned by causalgenerics and re-exported here,
  with methods for `glm`, `lm`, `multinom`, `joint_wt_models`, and a default;
  register methods against `causalgenerics::ipw()`. `estimand()`,
  `estimand<-`, and `is_causal_wt()` also come from causalgenerics, as do the
  `causal_wts` methods, such as `summary()`, that `psw` objects inherit, and
  the first argument of `estimand()` and `estimand<-` is now `x` rather than
  `wt`. causalgenerics, deli, and generics are new hard dependencies, and
  tibble moves from Suggests to Imports.

* The first argument of `ipw()` is now `wt_mod` rather than `ps_mod`, and the
  result stores the model as `wt_mod`. `.data`, `estimand`, `ps_link`, and
  `conf_level` follow `...` and must be named, so `ipw(ps_mod = fit, ...)`, the
  positional form `ipw(fit, out, dat)`, and any other argument left in `...`
  error.

* `ipw()` now defaults to M-estimation sandwich standard errors
  (`se_method = "mestimation"`), computed with deli. The influence-function
  method of 0.1.0 is `se_method = "linearization"`, which supports binary
  exposures only and now requires an outcome model of the exposure alone, with
  an intercept and no offset. Its standard errors are corrected for `log(rr)`
  and `log(or)`, which were scaled by the reciprocal of the ratio, for probit
  and cloglog propensity score models, and for stabilized ATE weights.

* With a covariate-adjusted outcome model, `ipw()` now standardizes the
  counterfactual means for `"att"`, `"atm"`, and `"ato"` to the estimand's
  target population, where 0.1.0 averaged over the full sample. Estimates for
  `"ate"` and for outcome models of the exposure alone are unchanged.

* The `estimates` table of an `ipw()` result gains a `contrast` column and one
  counterfactual `mean` row per exposure level, and the row labels in `print()`
  and `names(coef())` name the contrast, as in `"rd 1 vs 0"`.
  `as.data.frame()` now returns the columns `term`, `contrast`, `estimate`,
  `std.error`, `statistic`, and `p.value`, with `conf.low` and `conf.high` when
  `conf.int = TRUE`, in place of `effect`, `std.err`, `z`, `ci.lower`,
  `ci.upper`, and `conf.level`.

* `ipw()` refuses inputs that 0.1.0 accepted and estimated incorrectly: an
  outcome model with an offset, an outcome family or link it cannot stack (such
  as `poisson()`), an outcome model that omits the exposure or has no baseline
  at some level (such as `y ~ z - 1`), a propensity score model that separates
  the exposure or, under `se_method = "mestimation"`, one fit with case
  weights, and a `.data` whose row count disagrees with the models. A
  propensity score model with a factor level at which an exposure level does
  not occur, such as a fixed effect for a cluster in which every unit is treated
  or none is, separates the exposure even when `glm()` converges without a
  warning, and is refused with `propensity_ipw_single_exposure_cluster_error`,
  which names the first five such levels and counts the rest.

* `ipw()` now rebuilds the weights from `wt_mod` and refuses outcome weights
  that differ from them, such as `w * 2`, `w / mean(w)`, or numeric weights
  edited by hand and passed with `estimand`
  (`propensity_ipw_weights_mismatch_error`), which 0.1.0 accepted. It also
  refuses an unweighted outcome model (`propensity_ipw_weights_missing_error`),
  which 0.1.0 accepted when `estimand` was supplied.

* `wt_ate()` and `wt_cens()` now default `stabilize` to `NULL`, which
  stabilizes a continuous exposure and leaves a binary or categorical one
  unstabilized. Use `stabilize = FALSE` for unstabilized continuous weights.

* Continuous exposure weights are now the ratio of two normalized densities,
  and `.sigma`, which 0.1.0 accepted but never read, sets the spread of the
  conditional density. Weight values change, and stabilized weights sit closer
  to a mean of one.

* Weights for a continuous exposure can no longer be built from a score
  trimmed, truncated, or calibrated on the probability scale
  (`propensity_modified_continuous_error`); trim the dose model with
  `ps_trim(method = "density")` or bound the weights with `wt_trunc()`.
  `ps_trunc()` and `ps_refit()` likewise refuse a model of a conditional mean.

* `wt_cens()` refuses a categorical exposure, and the weight functions refuse
  a model of a binary exposure that is not a `binomial()` or `quasibinomial()`
  fit, such as a gaussian `glm()`, rather than read its fitted values as
  propensity scores.

* A data frame passed to `.propensity` is read by column name: for a binary
  exposure, columns named for its levels, or tidymodels `.pred_<level>`
  columns, are matched to the focal level wherever they sit, and a
  `.pred_class` column is refused. A data frame of several columns is refused
  for a continuous exposure unless `.propensity_col` names one.

* Several corrections change the weights some calls return. The `glm` methods
  inverted the weights when the focal level was the model's reference level;
  `.focal_level` and `.reference_level` were ignored for 0/1 exposures stored
  as double and for logical exposures; and a binary exposure with missing
  values was counted as having a third level.

* `ps_trunc(method = "ps")` now mirrors a bound supplied alone, so
  `lower = 0.05` bounds a binary score at `[0.05, 0.95]` rather than
  `[0.05, 0.9]`. The default threshold for a categorical score matrix rises
  from 0.01 to 0.1, so a matrix of ten or more columns needs an explicit
  `lower`.

* `ps_trim()`, `ps_trunc()`, and `ps_calibrate()` take the scores in
  `.propensity`; `ps` is deprecated, and a call such as
  `ps_trim(ps = x, "adaptive")` now errors. `ps_trim()` and `ps_trunc()` refuse
  arguments they do not read, such as a misspelled `lowr`, and
  `ps_trim(method = "optimal")` refuses a vector of scores.

* `is_unit_truncated()` on a `psw` vector now returns one value per unit
  rather than a single flag.

* Casting or assigning into a `psw`, `ps_trim`, or `ps_trunc` compares the full
  description of the values, so `w[1] <- value` errors when `value` records a
  different estimand, stabilization, or modification.

* Several smaller refusals apply to input 0.1.0 accepted: a non-gaussian
  `glm()` of a continuous exposure, such as `Gamma("log")`
  (`propensity_model_family_error`); `.sigma` with a binary exposure
  (`propensity_sigma_error`); a `ps_link` that disagrees with the model's link;
  a `ps_trim()` threshold at or above `1/k` for a matrix of `k` columns, which
  0.1.0 only warned about; and a `stabilize` in `wt_ate()` or `wt_cens()`
  other than `TRUE`, `FALSE`, `NULL`, or a fitted `lm()`, `glm()`, or
  `nnet::multinom()` model of the exposure, such as `"yes"`, `1`, `NA`, or
  `c(TRUE, TRUE)`, which 0.1.0 read as `FALSE`
  (`propensity_stabilize_error`).

* propensity now requires R 4.3 or later.

## New features

### Weights

* `wt_ate()`, `wt_att()`, `wt_atu()`, `wt_atm()`, `wt_ato()`, and
  `wt_entropy()` accept a fitted `nnet::multinom()` model, `wt_ate()` and
  `wt_cens()` gain `lm` methods, and the model routes honor
  `na.action = na.exclude`. `wt_ate()` and `wt_cens()` accept a fitted model in
  `stabilize`, which stabilizes on the numerator it estimates for any exposure
  type.

* Weights record what they were built from. New `exposure_type()`,
  `density_meta()`, `numerator_model()`, and `stabilization_score()` read the
  records, and `psw()` and `new_psw()` gain `stabilization_score` and
  `wt_truncated`.

* `wt_ate()`, `wt_att()`, `wt_atu()`, `wt_atm()`, `wt_ato()`, and
  `wt_entropy()` warn, with `propensity_wt_single_exposure_cluster_warning`,
  when a fitted propensity score model has a factor level at which an exposure
  level does not occur, such as a fixed effect for a cluster in which every
  unit is treated or none is. For a binary exposure, the fitted propensity
  scores in those clusters are nearly 0 or 1. Their ATE, ATT, and ATU weights
  can be near 1, so the units can bias an estimate, while their ATM, ATO, and
  binary entropy weights are near 0, so the weights describe only the clusters
  in which every exposure level occurs. The weights are still returned.

* `wt_ate()`, `wt_att()`, `wt_atu()`, `wt_atm()`, `wt_ato()`, `wt_entropy()`,
  and `wt_cens()` accept a binomial `lme4::glmer()` propensity score model of a
  binary exposure and build the weights from its cluster-specific fitted
  probabilities, which include the predicted random effects.

### Continuous exposures

* `wt_ate()` and `wt_cens()` gain `.density`, which chooses the conditional
  density family: `"normal"` (the default), `"laplace"`, `"kernel"`, a
  specification from the new `dens_normal()`, `dens_laplace()`, `dens_t()`,
  `dens_kernel()`, or `dens_fn()`, or a function. `dens_t()` and
  `dens_laplace()` estimate their scale by maximum likelihood unless
  `sigma_method = "rms"`. `ps_trim()` takes the same `.density` when it trims
  a dose model.

* `wt_ate()` and `wt_cens()` gain `numerator`: `"marginal"` (the default) or
  `"integrated"`, which marginalizes the conditional density numerically as
  WeightIt does.

* Continuous weights accept an `lm()`, a gaussian `glm()` under any link, a
  `MASS::rlm()`, or an `mgcv::gam()`, print their density record, report when
  stabilized normal weights have no finite variance, and refuse a zero
  conditional density or an infinite value.

* `wt_ato()` supports a continuous exposure, with overlap weights for a dose:
  each unit's tilt is one over the integral of the squared marginal density
  divided by its conditional density, over the dose range from the `alpha` to
  the `1 - alpha` quantile of the exposure, and units outside that range get
  weight 0. `wt_ato()` gains `.sigma`, `.density`, `numerator`, and `alpha`
  (default 0.01) after `...` and a method for `lm()`, and its `glm()` method
  gains a gaussian branch. Each call reports the dose range and the effective
  sample size of the units inside it. The weights record `alpha`, the dose
  range, and the number of units outside it in `density_meta()`, and their
  printed type shows `alpha`. The help page and `vignette("propensity")`
  describe the weights and what simulations show about their intervals from
  `ipw()`.

* New `wt_dose_overlap()` gives a continuous exposure bounded overlap weights,
  with the estimand `"dose_overlap"`: each unit's weight is the marginal
  density at its dose over the sum of the conditional and marginal densities
  there, so it lies between 0 and 1 and needs no dose range. Every density
  family works, a kernel included, and so do both numerators. The population
  these weights describe differs at every dose, so a difference between doses
  mixes the effect with the change in population. They adjust for the covariates
  only in part, so a balance table will report imbalance that is not a fault,
  and the fitted curve is usually between the curve under `wt_ato()` weights and
  the unweighted one. It takes fitted means, a data frame, an `lm()` or gaussian
  `glm()` dose model, and refuses trimmed, truncated, and calibrated scores.

* `ps_tilt()` gives the tilts of a continuous exposure: `"ate"`, the constant
  1; `"ato"`, the tilt of `wt_ato()` weights, relative to its largest value in
  the sample; and `"dose_overlap"`, the tilt of `wt_dose_overlap()` weights, at
  each unit's own dose or, with `.at`, at one dose for every unit, which
  standardizes a g-computation estimate at that dose. It takes an `lm()`,
  gaussian `glm()`, `MASS::rlm()`, or gaussian `mgcv::gam()` dose model, or
  fitted means with the exposure as `.exposure`, and gains `.exposure`,
  `.sigma`, `.density`, `exposure_type`, `numerator`, `alpha`, and `.at` after
  `.focal_level`. The `"ate"` and `"dose_overlap"` tilts divided by the
  conditional density of the received dose are the weights of their estimands,
  and the `"ato"` weight also reads the marginal density and the dose range. A
  binary or categorical exposure passed as `.exposure` is refused, since those
  tilts read none.

* `ipw()` accepts `wt_ato()` weights for a continuous exposure, under
  `se_method = "mestimation"` and `"robust"`. The standard errors account for
  the two limits of the dose range, which are estimated quantiles, and hold the
  set of units in the range fixed. A limit is held at its value, with a message,
  when the doses around it in the sample are all the same, as can happen with
  rounded doses. The fit is reported as an `"ate"` fit is; `print()` adds the
  dose range and the effective sample size of the units inside it, and
  `glance()` gains `alpha`, `dose_lower`, `dose_upper`, and `ess`. Overlap
  weights with no record of their range are refused, and so is an `alpha` too
  small for the density at the limits to be computed in double precision. In
  simulations, 95% intervals covered about 95% of the time when the dose model
  explained between about a fifth and about a third of the dose's variance and
  92% to 94% when it explained half or more, and the standard error tended to be
  too small when few units carried the weight; see `?ipw`.

* `ipw()` accepts `wt_dose_overlap()` weights for a continuous exposure under
  `se_method = "mestimation"`, rebuilding them from their density record with
  no parameter added. The population these weights target changes with the
  dose, so no coefficient of the fitted curve is the effect of a unit of dose:
  every exposure coefficient is reported under `coef`, at every link, and the
  fit has the conditional reading only, which is announced when `effects` is
  not named. `effects = "marginal"` and `se_method = "robust"` are refused.
  `print()` says that the target population changes with the dose and gives
  the effective sample size, and `glance()` gains `ess`. Weights for the
  `"dose_overlap"` estimand with no density record are refused.

* `ipw()` accepts `.cluster` with either type of overlap weight for a dose.
  As for any continuous exposure, it computes delete-one-cluster standard
  errors and t intervals with G - 1 degrees of freedom. With `"ato"` weights,
  the G clusters include any whose doses all lie outside the dose range, and
  the units of such a cluster enter the estimates of the propensity score
  model and of the limits of the range.

* `wt_ato()` for a continuous exposure, the `"ato"` tilt of `ps_tilt()`, and
  `ipw()` with either type of overlap weight for a dose support
  `numerator = "integrated"`. The marginal density is the average of the
  conditional densities: the tilt integral reads that average exactly at each
  of its points, exactly for the Laplace family, and the weight reads it at
  each unit's own dose from the grid and cubic spline `wt_ate()` uses. It is
  refused with `alpha = 0`, since the sample cannot show whether the integral
  over every dose is finite in the population: for the normal, t, and Laplace
  families, the average makes that integral finite in every sample. It is also
  refused with any `.sigma`, as in `wt_ate()`.

* The check that the coefficients of an `mgcv::gam()` dose model solve its
  penalized score reads each element against the root mean squares of its
  design column and of the residuals, so a covariate or a dose in large units,
  such as dollars, does not decide it.

### Categorical exposures

* `ps_trim()`, `ps_trunc()`, and `ps_tilt()` accept a fitted propensity score
  model, including a `nnet::multinom()` fit. `ps_calibrate()` accepts a fitted
  model of a binary exposure.

* `ps_trunc()` accepts a categorical score matrix with cells of exactly 0 or 1,
  as a separated `nnet::multinom()` fit produces.

### Joint treatments

* New `wt_joint()` and `joint_wt_models()` build the weight for a joint
  intervention on two treatments, one of which may be a dose, from one model
  per treatment. `is_joint_wt()`, `is_joint_wt_models()`, and `joint_wt_meta()`
  read the result.

* `ipw()` reports a joint intervention on two treatments crossed with
  `causalgenerics::joint_exposure()` or modeled with `joint_wt_models()`: the
  cell means, each treatment's simple effects, and their additive and
  multiplicative interaction.

### Trimming, truncation, and calibration

* New `wt_trunc()` bounds extreme weights directly, for any exposure type, with
  methods `"adaptive"` (the default), `"wt"`, `"pctl"`, and `"count"`.
  `wt_trunc_sensitivity()` tabulates it over a grid of bounds, and
  `is_wt_truncated()` and `is_unit_wt_truncated()` read the record. `ipw()`
  refuses truncated weights and names the alternatives.

* `ps_trim()` trims a model of a continuous exposure on its conditional
  density with `method = "density"` or `method = "resid"`, under any `.density`
  family and an optional single `.sigma`, and `ps_refit()` refits such a trim.
  Weights built from the trim are read under its density and scale.

* `ps_trunc()` gains `method = "adaptive"` for binary scores.

* New `ps_tilt()` returns the tilting function that defines an estimand's
  target population.

* `ps_trim()` and `ps_trunc()` accept calibrated scores, and `ps_calibrate()`
  gains a data frame method.

### `ipw()` and inference

* `ipw()` supports categorical exposures through `nnet::multinom()` and
  continuous exposures through an `lm()`, a gaussian `glm()` with an identity
  or log link, a `MASS::rlm()`, or an `mgcv::gam()` or `mgcv::bam()`, and adds
  the `"atu"` and `"entropy"` estimands. A numerator model passed to
  `stabilize` is estimated in the stacked system.

* For a single continuous exposure with `"ate"` or `"ato"` weights, `ipw()`
  labels an exposure coefficient `slope` at an identity link only when the
  outcome model has one exposure column and that column is a straight line in
  the dose, as in `y ~ a`, `y ~ I(a / 10)`, `y ~ I(a - 5)`, or `y ~ scale(a)`.
  The slope is per unit of that column, so for `scale(a)` it is per standard
  deviation. Any other exposure coefficient is labeled `coef`, including the
  only one in `y ~ I(a^2)` or `y ~ log(a)`, which is named in the `contrast`
  column at every link.

* `ipw()` supports a binomial `mgcv::gam()` propensity score model of a
  binary exposure for every estimand and standard error method the binary route
  supports, and stacks it at its penalized binomial score.

  `ipw()` holds the smoothing parameters fixed at their fitted values, so the
  standard errors exclude the uncertainty of selecting them. In the one
  simulation that isolated this contribution (800 units, two smooth terms, the
  ATE), it was about one percent of the standard error. The other simulations
  did not separate it from other sources of variation in refitting, and it may
  be larger with smaller samples or more smooth terms.

  As for a gaussian `mgcv::gam()`, `se_method = "mestimation"` and
  `"linearization"` reject a fit with a `paraPen` penalty and a fit whose
  coefficients do not solve the penalized score rebuilt from its record
  (`propensity_ipw_se_method_unavailable_error`). Possible causes of the second
  include a `min.sp` floor, a fixed `H` penalty, an offset, or a `t2()` smooth
  in a `gam()` fit.

  The separation checks are those for a `glm()`. Every method rejects a
  separated fit whose fitted probabilities reach 0 or 1
  (`propensity_ipw_separation_error`), and linearization also rejects a
  quasi-separated fit (see below). A parametric factor term with a level at
  which an exposure level does not occur is refused as it is in a `glm()`
  (`propensity_ipw_single_exposure_cluster_error`). Every method rejects the
  additive part of an `mgcv::gamm()` fit (`propensity_method_error`).

  M-estimation rejects a fit made with case weights
  (`propensity_ipw_ps_weights_error`). Linearization uses its weighted
  penalized score and keeps the scale of the case weights, because the penalty
  does not scale with them.

  To check that the fitted coefficients solve the penalized score, `ipw()`
  divides each element of the score by the total case weight and by the root
  mean squares of its design column and of the residuals, so neither the scale
  of the weights nor the scale of a covariate decides it. Linearization allows
  a probit or cloglog `mgcv::bam()` the wider tolerance its convergence
  criterion requires.

  `se_method = "robust"` supports the fits the other methods reject for a
  `paraPen` penalty, a `min.sp` floor, an `H` penalty, a `t2()` smooth, an
  offset, or an unsupported link, and fits made with case weights. It also
  supports weights stabilized with a binomial `mgcv::gam()` numerator model,
  which M-estimation rejects (`propensity_ipw_se_method_unavailable_error`), as
  linearization rejects weights stabilized on any fitted numerator model. Like
  the other methods, it rejects a separated fit and the additive part of an
  `mgcv::gamm()` fit.

* `ipw()` gains `effects`, which presents either the marginal causal contrasts
  (the default) or the outcome model's coefficients; `as_marginal()` and
  `as_conditional()` are re-exported to switch between them.

* `ipw()` gains `.by`, which reports the effect within each level of a
  modifier and the differences between strata.

* `ipw()` gains `.cluster`, which names the cluster each observation belongs
  to and gives cluster-robust standard errors under every `se_method`, with an
  independence working correlation and the CR1 small-sample correction,
  `G / (G - 1) * (n - 1) / (n - p)` for `G` clusters, `n` observations, and
  `p` parameters. A continuous exposure is the exception: its clustered
  standard errors are delete-one-cluster standard errors, described below.
  Confidence intervals and p-values use the t distribution with `G - 1`
  degrees of freedom. That applies to marginal and conditional
  estimates alike, including when the propensity score model has a fixed effect
  per cluster. A clustered result reports `G - 1` from `df.residual()`, which
  `pool_ipw()` and `mice::pool()` use as the complete-data degrees of freedom,
  and `glance()` reports `n_clusters`.
  The correction under M-estimation requires deli 0.2.0 or later. In a
  small simulation with a fixed-effect propensity score model, 95% intervals
  from the uncorrected clustered standard errors covered the true effect about
  93% of the time with 15 or 30 clusters, and CR1 intervals on the t
  distribution covered it about 95% to 96% of the time; see
  `vignette("propensity")`.

* `ipw()` is much faster under M-estimation when the propensity score model has
  exactly one factor coded as indicator columns, such as a fixed effect per
  cluster. With 200 clusters of 10 units, a fit that took about a minute with
  `.cluster` and about three minutes without it now takes under a second.
  Except for matching weights, `ipw()` uses the indicator columns to compute the
  derivatives of the estimating equations, in closed form for a logit
  propensity score model and by extrapolated differences otherwise. The
  estimates agree with earlier versions to about ten significant
  digits. The standard errors agree to about six significant digits and are more
  accurate. Fits with matching weights, or with more than one such factor, are
  faster only when R is linked to a BLAS that computes the linear predictor as
  R's reference BLAS does. Their results are unchanged.

* `ipw()` refuses a random-effects propensity score model from
  `lme4::glmer()` or `lme4::lmer()` with an error of class
  `propensity_ipw_se_method_unavailable_error`, because its stacked estimating
  equations have no equation for the predicted random effects, and
  `ps_refit()` refuses to refit one. The `ipw()` error suggests a fixed-effect
  model, a cluster-mean model, or a cluster bootstrap instead.

* New `within_logit()` fits a within-cluster propensity score model of a binary
  exposure by conditional logistic regression, which compares each unit only
  with the other units of its cluster, so confounding by anything constant
  within a cluster is removed however many clusters there are and however
  small they are. Its fitted values are each unit's probability of exposure
  given its covariates and its cluster's count of exposed units. A cluster in
  which every unit has the same exposure has no such probability, so its units
  get missing weights, with a message saying how many there are.

  `wt_ate()`, `wt_att()`, `wt_atu()`, `wt_atm()`, `wt_ato()`, and
  `wt_entropy()` accept a `within_logit()` fit, and `ipw()` estimates on one
  under `se_method = "mestimation"` and `"robust"`, with cluster-robust standard
  errors on the cluster of the model unless `.cluster` names a coarser one. The
  estimate is for the clusters that have both exposure levels. Stabilized
  `wt_ate()` weights use the share exposed among the units that have a
  propensity score, as `ipw()` does. The model takes parametric terms only and
  refuses a term that is constant within every cluster, and its fit does not
  depend on the units the covariates are recorded in. `ps_refit()` refuses a
  `within_logit()` fit.

* `ipw()` gains `se_method = "robust"`, a diagnostic that treats the weights
  as known.

* For a continuous exposure, `ipw()` reports delete-one standard errors: each
  cluster named in `.cluster`, or each unit without clusters, is left out in
  turn, and the variance is `(G - 1) / G` times the sum of the squared changes
  in the estimates over the `G` clusters or units (the CR3, or jackknife,
  variance).
  A reported estimate that rests on one cluster or unit alone has a missing
  standard error, with a warning; any other such coefficient is held fixed in
  the standard errors of the others, with a message. `se_method = "robust"` supports a
  continuous exposure, with the delete-one form of the weighted outcome
  model's sandwich, except when the outcome model has more than one exposure
  coefficient.

* An `ipw()` result answers `coef()`, `confint()`, `vcov()`, `nobs()`,
  `df.residual()`, and `weights()`. Under M-estimation, the stored `wt_mod` and
  `outcome_mod` carry their block of the joint sandwich.

* `pool_ipw()` is re-exported for multiple imputation and pools both readings of
  its results. `mice::pool()` also pools `ipw()` results, in the reading they
  record, through `tidy()`; for a `.by` or joint result, `tidy()` repeats the
  `group` column as `component`, which `mice::pool()` keys rows on, so each
  subgroup pools on its own rather than being averaged with the others.
  `summary()` of the pooled object shows `term` alone, so the contrast and
  subgroup labels are read from its `pooled` table.

* `ipw()` warns when standard errors collapse to zero, when the estimating
  equations have no unique root, and when a contrast is undefined along the
  solver's path, and reports a variance that cannot be built. M-estimation
  solves data far from zero beside its spread, such as an outcome in large
  units, on a balanced scale, and refuses standard errors that double precision
  cannot resolve with `propensity_ipw_precision_error`.

* With `se_method = "linearization"`, `ipw()` rejects a quasi-separated
  binary propensity score model whose fitted probabilities come close enough
  to 0 or 1 that its information matrix is singular in double precision
  (`propensity_ipw_separation_error`). A covariate pattern holding units of
  one exposure level only can produce such a fit; a penalty may keep a
  penalized fit's coefficients finite while its fitted probabilities still
  reach the boundary in double precision. If the information matrix is
  singular for another reason, as can happen when a model includes a covariate
  in large units, such as an income in dollars, or one far from zero beside
  its spread, such as a calendar year or a date counted in days, `ipw()`
  raises `propensity_ipw_precision_error`, the class M-estimation raises for a
  fit it cannot resolve, and suggests centering or rescaling the covariate.
  The two are told apart in two steps. If the information of the same fit
  with every varying column scaled to unit size, and first centered when the
  model has an intercept, has a reciprocal condition number of at least 1000
  times the machine epsilon, rescaling resolves the singularity, and the fit
  is refused for its columns. Otherwise the fit is separated if that
  standardized information's reciprocal condition number rises by a factor of
  at least 1000, to at least the machine epsilon, when the units with fitted
  probabilities near 0 or 1 carry as much information as any other unit, and
  it is refused for its precision if not.

### Tidiers

* New `tidy()`, `glance()`, and `augment()` methods for `ipw()` results, and
  `tidy()` and `glance()` methods for pooled results, with the generics
  re-exported. `tidy()` takes `conf.int`, `conf.level`, `exponentiate`, and
  `effects`, and accepts the arguments `mice::pool()` passes. `augment()`
  attaches the propensity score, weights, fitted values, and residuals to the
  data.

## Minor improvements and fixes

* `wt_ate()` and `wt_cens()` refuse a continuous exposure that takes one value
  over the units with a fitted mean under `numerator = "marginal"`, with an
  error of class `propensity_density_error`. The marginal density has a scale
  of zero there, and every weight used to be returned missing.

* For an `mgcv::gam()` propensity score model fit with
  `na.action = na.exclude`, `ipw()` uses only the rows retained in the fit.

* With `se_method = "linearization"`, `ipw()` raises
  `propensity_ipw_link_error` for a binary propensity score model with a link
  other than logit, probit, or cloglog, the same error M-estimation raises.

* `ps_trim()` of scores `ps_trunc()` truncated, and `ps_trunc()` of scores
  `ps_trim()` trimmed, modify the values the scores hold, and the second
  record replaces the first. 0.1.0 failed with an internal vctrs error.

* Trimming, truncation, calibration, and stabilization records follow the
  values through `[`, `rev()`, `sort()`, `unique()`, `rep()`, `c()`,
  arithmetic, and assignment. Operations that cannot re-index a record, such
  as `dplyr::arrange()`, drop its positions, and `is_unit_trimmed()`,
  `is_unit_truncated()`, and `ps_refit()` then refuse rather than name the
  wrong units.

* Combining `psw`, `ps_trim`, `ps_trunc`, and `ps_calib` objects keeps the
  records the inputs agree on and warns when it drops one. Combining with an
  integer vector gives a numeric result rather than failing or truncating the
  values.

* Arithmetic between a `psw`, `ps_trim`, `ps_trunc`, or `ps_calib` and a
  numeric or logical matrix or array, in either order, returns exactly what
  base R gives for `as.numeric()` of the vector, rather than failing or
  recycling the matrix's rows. A `psw` can then be passed as weights to
  functions such as `cobalt::bal.tab()` that weight a covariate matrix.

* Comparisons on `psw` and `ps_calib` objects are silent, and
  `broom::tidy(glm_fit, conf.int = TRUE)` works on a model weighted by a `psw`.

* `ps_refit()` refits models with transformed terms, data columns in
  `weights` or `offset`, a `subset`, or a two-level `nnet::multinom()` fit;
  evaluates `...` against the retained rows; and keeps an inverted focal level.

* `ps_trim()` and `ps_trunc()` validate scores, bounds, exposures, and
  categorical thresholds more thoroughly, treat a missing score as neither
  retained nor modified, accept a matrix with `method` at its default, and read
  a binomial `mgcv::gam()` fit.

* `ps_calibrate()` calibrates units with a missing exposure under
  `smooth = FALSE`, announces when `smooth = TRUE` falls back to a straight
  line, and refuses a score matrix. The unused `ps_calib_matrix` class is
  removed.

* The weight functions validate `.sigma`, `stabilization_score`, `stabilize`,
  `.focal_level`, `.reference_level`, and `.exposure` more thoroughly, resolve
  the default focal level among the values the exposure takes, and accept a
  matrix `.propensity` for a binary exposure.

* `ipw()` checks `.data` against the fitted models, including column types,
  factor levels, and missing values, and rebuilds designs under the contrasts
  and levels the models were fit with.

* `ipw()` accepts a transformed outcome response such as `log(y)` with
  `.data`, and refuses matrix responses, rank-deficient designs, and
  unsupported families or links with classed errors. `ps_link` is deprecated,
  since the link is always read from `wt_mod`.

* `ipw(se_method = "linearization")` now carries the case weights a
  propensity score model was fit with into its correction for estimating the
  scores. For a logit model its standard errors then match the stacked
  sandwich of the weighted fit, up to a factor of `sqrt(n / (n - 1))`; other
  links use the expected information. 0.1.0 applied the correction for an
  unweighted fit, which can make the standard errors far too small. With
  `.data`, the weights are read from its rows and checked against the fit's,
  so a sorted or shuffled frame is handled, and weights it lacks the columns
  for, or holds other values or other placements of, are refused with
  `propensity_ipw_ps_weights_error`.

* When the outcome model drops rows the propensity score model kept, as a
  missing outcome does, `ipw(se_method = "linearization")` now reads the
  propensity score equations over every row that model was fit to, so its
  standard errors are those of the stacked sandwich rather than ones that fall
  further below it the more outcomes are missing. `.data` must then hold every
  row the propensity score model was fit to.

* `ipw(se_method = "mestimation")`, the default, refuses an outcome model fit
  to fewer rows than the propensity score model, or to more, with
  `propensity_ipw_rows_mismatch_error`, with or without `.data`, since solving
  the propensity score equations over the outcome model's rows would estimate
  another model than the one the weights came from. For a missing outcome, use
  `se_method = "linearization"` with `.data`, which reads the propensity score
  model over its own rows, or refit the propensity score model on the rows the
  outcome model uses.

* `ipw()` refuses a propensity score model and an outcome model fit to the
  same units in different orders, and a `.data` whose rows are not the outcome
  model's in its order, with `propensity_ipw_rows_mismatch_error` and
  `propensity_ipw_data_mismatch_error`. 0.1.0 paired the rows by position and
  returned an estimate of no analysis without a condition.

* `ipw()` refuses an outcome model whose exposure is coded differently from
  the propensity score model's with `propensity_ipw_rows_mismatch_error`.
  M-estimation reads the same levels under other labels in the same order,
  and a factor, character, or logical exposure against the 0 and 1 that
  indicate its second level, as the same exposure, with or without `.data`; a
  factor whose levels are in another order is refused unless `.data` supplies
  the propensity score model's coding, and labels given to other arms in each
  fit are refused on every route. For each level, its counterfactual designs
  write the value the outcome model holds on that level's rows, so an ordered
  factor against its 0 and 1, or a `contrasts` option other than the one the
  outcome model was fit under, no longer scales or reverses the effect. The
  joint route, which reads the treatments only through these designs, accepts
  any coding in which each level of a treatment holds one value of its own,
  such as 1 - z or -1/1 against 0/1, and refuses any other, as well as labels
  the two fits give to different arms. The linearization and the robust
  diagnostic require the same exposure type and levels in both fits, and
  refuse any other coding with `propensity_ipw_exposure_error`.
  0.1.0 predicted at the propensity model's exposure values and so reported
  wrong contrasts.

* Categorical weights are faster to compute.

* `print()` of an `ipw` result formats its columns correctly, and p-values
  below 1e-16 keep their magnitude.

* Conditions from the weight functions, `ps_trim()`, and `ps_trunc()` name the
  function the caller wrote rather than an internal helper.

## Documentation

* New `vignette("effect-modification")` separates effect modification from
  interaction.

* `vignette("propensity")` gains a Clustered data section on `.cluster` and on
  propensity score models with a fixed effect for each cluster or with the
  cluster means of the covariates (a Mundlak model), the two approaches to
  multilevel data that `ipw()` gives standard errors for.

* `wt_entropy()` is documented as computing entropy weights, not entropy
  balancing weights.

* `ipw()` gains a Multiple imputation section, and `wt_trunc()` and
  `ps_trim()` compare bounding a dose's weights with trimming its dose model.

# propensity 0.1.0

* Initial CRAN submission.
