# propensity (development version)

## New features

* New `aipw()` method for a fitted binary propensity score model: an augmented
  inverse probability weighted estimator that takes an outcome model fit
  without weights and builds the weights from the propensity score model
  itself. It is doubly robust for the `"ate"`, `"att"`, and `"atu"`. For the
  `"ato"`, `"atm"`, and `"entropy"`, it is consistent for the estimand when
  the propensity score model is correctly specified and, when only the outcome
  model is, for the effect in the population the fitted propensity score model
  defines.
  * It estimates the `"ate"`, `"att"`, `"atu"`, `"ato"`, `"atm"`, and
    `"entropy"`, the last three as the augmented balancing-weight estimators of
    Mao, Li, and Greene (2019), and the `"att"` and `"atu"` in their sample
    form. Both terms of each mean are normalized (the Hajek form).
  * It accepts logit, probit, and cloglog propensity score models, and the
    outcome models `ipw()` accepts for a binary exposure.
  * Its standard errors come from the stacked estimating equations of both
    models, solved by M-estimation with deli.
  * It refuses models fit to different rows, or to the same rows in another
    order, on the same terms as `ipw()`. It accepts a model fit to a data frame
    read back from a text file, including `poly()`, `splines::ns()`, and
    `log()` terms.
  * When the variance of a coefficient of either model cannot be computed
    reliably, as with a covariate far from zero compared with its spread, that
    coefficient's row and column of `vcov()` and its standard error in the
    conditional reading are reported as missing. A coefficient whose standard
    error collapses to zero, as the outcome model's exposure coefficient can
    when the outcome never varies within an exposure group, is reported as
    computed. A warning of class `propensity_aipw_component_se_warning`
    names both kinds.
  * A log risk ratio or log odds ratio that an augmented risk outside (0, 1)
    leaves undefined is reported as missing, with a warning of class
    `propensity_aipw_contrast_warning`, and the other effects are reported as
    usual.

* `aipw()` returns an object of class `c("aipw", "ipw")`, built by
  `causalgenerics::new_aipw()`, so the accessors and the `tidy()`, `glance()`,
  `print()`, `as_marginal()`, and `as_conditional()` methods that work on an
  `ipw()` result work on it too. `pool_ipw()` pools a list of `aipw()` results
  by Rubin's rules into an `aipw_pooled` result.

* New `augment()` method for `aipw()` results, which reports each unit's
  propensity score, tilt, arm weight, and predictions under each exposure
  level, from which the augmented means can be rebuilt.

## Minor improvements and fixes

* `ipw()` with `se_method = "mestimation"` now resolves the standard errors for
  an outcome that is far from zero compared with how much it varies, or says
  that it cannot. An outcome shifted by 2e8 previously gave standard errors
  that were wrong in their leading digits, usually with a warning of class
  `propensity_ipw_solver_warning` and sometimes with no warning. The standard
  errors are built from numerical derivatives, and `ipw()` now computes those
  derivatives at several step sizes, starting from the first one at which
  rounding in the parameters changes no standard error by more than a
  percent. It reports the standard errors when two neighboring step sizes
  agree on each of them to within about half a percent, which is a check that
  the steps agree rather than a bound on the error. When no two step sizes
  agree, `ipw()` stops with an error of class `propensity_ipw_precision_error`.
  A standard error too small next to the largest parameter of the fit to be
  compared this way is reported only when the warning of class
  `propensity_ipw_degenerate_se_warning` names it, and `ipw()` stops with the
  same error otherwise. Such a standard error is reported as exactly zero when
  two neighboring step sizes also fail to agree on it to within about half a
  percent, and as computed when they do agree. Standard errors for an outcome
  in large units, such as 1e9, already matched those of the outcome in its
  original units to about 3e-5 in relative terms, and now match them to better
  than 1e-6.

* `augment()` on an `ipw()` or `aipw()` result now refuses a `data` frame
  whose outcome column differs from the outcome the model was fit to. Such a
  frame, most often the model's rows in another order, previously gave
  residuals that paired one observation's outcome with another observation's
  fitted value. The error has class `propensity_augment_data_error`.

## Documentation

* `?ipw` has a new "Double robustness" section. It explains when a
  covariate-adjusted outcome model makes `ipw()` doubly robust for the `"ate"`
  (an intercept, the exposure, and a canonical link), why the `"att"` is not
  doubly robust in general, and the weaker property the `"ato"`, `"atm"`, and
  `"entropy"` have. It points to `aipw()`, which is doubly robust for the
  `"ate"`, `"att"`, and `"atu"`.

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

* Continuous weights accept an `lm()`, a gaussian `glm()` under any link, a
  `MASS::rlm()`, or an `mgcv::gam()`, print their density record, report when
  stabilized normal weights have no finite variance, and refuse a zero
  conditional density or an infinite value.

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

### Tidiers

* New `tidy()`, `glance()`, and `augment()` methods for `ipw()` results, and
  `tidy()` and `glance()` methods for pooled results, with the generics
  re-exported. `tidy()` takes `conf.int`, `conf.level`, `exponentiate`, and
  `effects`, and accepts the arguments `mice::pool()` passes. `augment()`
  attaches the propensity score, weights, fitted values, and residuals to the
  data.

## Minor improvements and fixes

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

* `wt_entropy()` is documented as computing entropy weights, not entropy
  balancing weights.

* `ipw()` gains a Multiple imputation section, and `wt_trunc()` and
  `ps_trim()` compare bounding a dose's weights with trimming its dose model.

# propensity 0.1.0

* Initial CRAN submission.
