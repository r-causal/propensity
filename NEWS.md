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
  weights, and a `.data` whose row count disagrees with the models.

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

* For a continuous exposure, the weight functions accept an `lm()`, a
  gaussian `glm()` under any link, a `MASS::rlm()`, or a gaussian
  `mgcv::gam()`, report when stabilized normal weights have no finite variance,
  and refuse a zero conditional density or an infinite value. Printed weights
  show their density record.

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
  or log link, a `MASS::rlm()`, or a gaussian `mgcv::gam()` or `mgcv::bam()`
  at an identity or log link, and adds
  the `"atu"` and `"entropy"` estimands. A numerator model passed to
  `stabilize` is estimated in the stacked system.

* For a single continuous exposure, `ipw()` labels an exposure coefficient
  `slope` at an identity link only when the outcome model has one exposure
  column and that column is a straight line in the dose, as in `y ~ a`,
  `y ~ I(a / 10)`, `y ~ I(a - 5)`, or `y ~ scale(a)`. The slope is per unit of
  that column, so for `scale(a)` it is per standard deviation. Any other
  exposure coefficient is labeled `coef` at that link, including the only one in
  `y ~ I(a^2)` or `y ~ log(a)`. The `contrast` column names these coefficients
  at every link.

* `ipw()` gains `effects`, which presents either the marginal causal contrasts
  (the default) or the outcome model's coefficients; `as_marginal()` and
  `as_conditional()` are re-exported to switch between them.

* `ipw()` gains `.by`, which reports the effect within each level of a
  modifier and the differences between strata.

* `ipw()` gains `se_method = "robust"`, a diagnostic that treats the weights
  as known.

* An `ipw()` result answers `coef()`, `confint()`, `vcov()`, `nobs()`,
  `df.residual()`, and `weights()`. Under M-estimation, the stored `wt_mod` and
  `outcome_mod` carry their block of the joint sandwich.

* `pool_ipw()` is re-exported for multiple imputation and pools the marginal
  and conditional effects of M-estimation results, and only the marginal
  effects of linearization and robust fits. `mice::pool()` also
  pools `ipw()` results through `tidy()`, using the effects each result was
  computed with; for a `.by` or joint result, `tidy()` repeats the
  `group` column as `component`, which `mice::pool()` keys rows on, so each
  subgroup pools on its own rather than being averaged with the others.
  `summary()` of the pooled object shows `term` alone, so the contrast and
  subgroup labels are read from its `pooled` table.

* `ipw()` warns when standard errors collapse to zero, when the estimating
  equations have no unique root, and when a contrast is undefined along the
  solver's path, and reports a variance that cannot be built. M-estimation
  solves the estimating equations in rescaled coordinates, so the standard
  errors do not collapse toward zero for an outcome in large units or a
  covariate or outcome far from zero relative to its spread. It refuses
  standard errors that double precision cannot resolve, with
  `propensity_ipw_precision_error`.

### Tidiers

* New `tidy()`, `glance()`, and `augment()` methods for `ipw()` results, and
  `tidy()` and `glance()` methods for pooled results, with the generics
  re-exported. `tidy()` takes `conf.int`, `conf.level`, `exponentiate`, and
  `effects`, and accepts the arguments `mice::pool()` passes. `augment()`
  attaches the propensity score, weights, fitted values, and residuals to the
  data.

## Minor improvements and fixes

* `ps_trim()` now accepts scores that `ps_trunc()` truncated, and `ps_trunc()`
  accepts scores that `ps_trim()` trimmed. Each works on the current values,
  and its record replaces the earlier one. 0.1.0 failed with an internal vctrs
  error.

* Trimming, truncation, and calibration records follow propensity scores
  through `[`, `rev()`, `sort()`, `unique()`, `rep()`, and assignment, and
  follow weights through `[`, `rev()`, `sort()`, arithmetic, and assignment;
  arithmetic on the scores themselves returns a plain numeric vector. A
  per-observation stabilization score follows the weights through `[`,
  `rev()`, `sort()`, assignment, and arithmetic with numbers, and `unique()`,
  `rep()`, and `c()` drop it with a warning. Arithmetic between two sets of
  weights drops the score when the result is unstabilized or the scores
  conflict. `c()`, operations that cannot re-index a
  record, such as `dplyr::arrange()`, and `unique()` and `rep()` on weights drop
  the trimming and truncation positions, and `is_unit_trimmed()`,
  `is_unit_truncated()`, and `ps_refit()` then refuse rather than name the
  wrong units.

* Combining `psw`, `ps_trim`, `ps_trunc`, and `ps_calib` objects keeps the
  class and parameters the inputs agree on, and warns when they disagree. A
  disagreement about the estimand, stabilization, or modification gives a plain
  numeric vector; any other drops only the attribute in question. The trimming
  and truncation positions are dropped without a warning; see the previous
  item. Combining
  with an integer vector gives a numeric result rather than failing or
  truncating the values.

* Arithmetic between a `psw`, `ps_trim`, `ps_trunc`, or `ps_calib` and a
  numeric or logical matrix or array, in either order, returns exactly what
  base R gives for `as.numeric()` of the vector, rather than failing or
  recycling the matrix's rows. A `psw` can then be passed as weights to
  functions such as `cobalt::bal.tab()` that weight a covariate matrix.

* Comparisons on `psw` and `ps_calib` objects no longer warn, and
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
  so a sorted or shuffled frame works. If `.data` lacks the weight columns, or
  any unit's weight in it differs from the one the fit used,
  `ipw()` refuses it with `propensity_ipw_ps_weights_error`.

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
  a different model from the one the weights came from. For a missing outcome, use
  `se_method = "linearization"` with `.data`, which reads the propensity score
  model over its own rows, or refit the propensity score model on the rows the
  outcome model uses.

* `ipw()` refuses a propensity score model and an outcome model fit to the
  same units in different orders, and a `.data` whose rows are not the outcome
  model's in its order, with `propensity_ipw_rows_mismatch_error` and
  `propensity_ipw_data_mismatch_error`. 0.1.0 paired the rows by position and
  returned a meaningless estimate without an error or a warning.

* `ipw()` checks that the outcome model codes the exposure the way the
  propensity score model does. M-estimation refuses a mismatch with
  `propensity_ipw_rows_mismatch_error`. With or without `.data`, it
  accepts the same levels under other labels in the same order, and a factor,
  character, or logical exposure in one fit against a 0/1 indicator of its
  second level in the other. It refuses a factor whose levels are in a
  different order unless `.data` supplies the propensity score model's coding.
  Labels that name different arms in the two fits are refused on every route.
  Each level's counterfactual design uses the value the outcome model holds on
  that level's rows, so an ordered factor in one fit and its 0/1 indicator in
  the other, or a `contrasts` option other than the one the outcome model was
  fit under, no longer scales or reverses the effect. The joint route accepts
  any coding in which each
  level of a treatment has a value of its own, such as `1 - z` or -1/1 against
  0/1, and refuses any other. The linearization and the robust diagnostic
  require the same exposure type and levels in both fits, and refuse any other
  coding with `propensity_ipw_exposure_error`. 0.1.0 predicted at the
  propensity score model's exposure values and so reported wrong contrasts.

* Categorical weights are faster to compute.

* `print()` of an `ipw` result formats its columns correctly, and the stored
  p-values below about 1e-16 keep their magnitude rather than becoming 0.

* Conditions from the weight functions, `ps_trim()`, and `ps_trunc()` name the
  function the caller wrote rather than an internal helper.

## Documentation

* New `vignette("effect-modification")` separates effect modification from
  interaction.

* `wt_entropy()` is documented as computing entropy weights, not entropy
  balancing weights.

* `ipw()` gains a Multiple imputation section, and `wt_trunc()` and
  `ps_trim()` compare bounding a dose's weights with trimming its dose model.

# propensity 0.1.0

* Initial CRAN submission.
