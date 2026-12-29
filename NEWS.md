# propensity (development version)

## New features

### Sampling weights

* `wt_ate()`, `wt_att()`, `wt_atu()`, `wt_atc()`, `wt_atm()`, `wt_ato()`,
  `wt_entropy()`, and `wt_cens()` gain `.sampling_weights`, for survey and
  other sampling weights. Fit the propensity score model with the sampling
  weights as case weights and pass the same vector here.

* The weights returned are the balancing weights times the sampling weights.
  The `$weights` of a WeightIt fit exclude its `s.weights`, so the comparable
  quantity there is `W$weights * W$s.weights`.

* The default stabilizer of an ATE weight is the sampling-weighted share of
  each exposure level.

* For a continuous exposure, the sampling weights enter every population
  quantity the weights estimate: the spread of the conditional density (the
  sampling-weighted root mean square of the residuals, or the weighted maximum
  likelihood scale of `dens_t()` and `dens_laplace()`), the mean and spread of
  the marginal numerator, the spread of a numerator model's residuals, and the
  average over units that `numerator = "integrated"` takes, so integrated
  weights agree with those of WeightIt. A `.sigma` you supply and the spread a
  density trim records are used as given.

* `ps_trim()` and `ps_refit()` gain `.sampling_weights`. Every cutoff a
  trimming rule estimates is then estimated in the population the sampling
  weights describe: the means in the adaptive (Crump) and categorical optimal
  (Yang) rules, the quantiles of `"pctl"` (a sampling-weighted form of the
  type 7 quantile), the proportion exposed of `"pref"`, the common range of
  `"cr"` over the units with a positive sampling weight, and the residual
  scale and density quantile of a dose trim. `ps_refit()` re-estimates a dose
  trim's scale with the sampling weights. Without `.sampling_weights`, every
  trim is unchanged.

* The trim records that it used sampling weights, and the weight functions
  and `ps_refit()` refuse scores trimmed with sampling weights and given none,
  scores trimmed without them and given some, and sampling weights that are
  not a constant multiple of the ones the trim used
  (`propensity_sampling_weights_trim_error`). A `"ps"` trim, and a `"resid"`
  trim at a supplied `.sigma`, estimate nothing, accept either, and record
  nothing about sampling weights, so either is the trim made without them and
  combines with it. After
  `vctrs::vec_slice()`, a dplyr verb, or `c()`, the trim keeps only the flag
  that it used sampling weights, so they are checked for presence but not
  compared. `ps_trunc()` and `ps_calibrate()` still take no sampling weights,
  but either one applied to scores trimmed with sampling weights keeps the
  trim's record, and the weight functions check it the same way;
  `ps_calibrate()` keeps only the flag. `ps_trim()` refuses scores trimmed
  with sampling weights and then truncated or calibrated, since a second trim
  would replace that record (`propensity_sampling_weights_trim_error`).

* A unit of sampling weight zero gets a weight of exactly zero, unless its
  exposure, fitted mean, or per-observation `.sigma` is missing, which gives a
  missing weight whatever the sampling weight. For a continuous exposure no
  density is evaluated at such a unit, so a unit far out in a tail does not
  cause an error.

* Invalid sampling weights are refused (`propensity_sampling_weights_error`).
  So are, for a continuous exposure, a spread that is zero among the units
  with a positive sampling weight while a unit of sampling weight zero would
  have widened it, and a numerator model with no residual at any of them.

* A propensity score model or numerator model fit with case weights that are
  not proportional to the sampling weights is refused, and so is a
  `MASS::rlm()` propensity score or numerator model fit with case weights
  under its default `wt.method = "inv.var"`, which reads them as inverse
  variances (`propensity_sampling_weights_model_error`). A model fit without
  case weights is accepted.

* `wt_trunc()`, `wt_trunc_sensitivity()`, and `wt_joint()` refuse
  sampling-weighted weights for now
  (`propensity_sampling_weights_unsupported_error`), and a kernel density
  refuses sampling weights (`propensity_sampling_weights_density_error`).

* `ps_calibrate()` refuses `.sampling_weights`, since the calibration is fit
  in the sample (`propensity_sampling_weights_unsupported_error`), and
  refuses any other argument it does not take. 0.2.0 ignored both.
  `ps_trunc()`, whose bounds are fixed or read in the sample, refuses
  `.sampling_weights` with the same class, and on scores it already
  truncated now refuses an argument it does not take instead of ignoring it.
  Both accept `.sampling_weights = NULL`, which a wrapper forwarding an
  optional argument passes.

* The classes `propensity_sampling_weights_model_error`,
  `propensity_sampling_weights_density_error`,
  `propensity_sampling_weights_trim_error`, and
  `propensity_sampling_weights_unsupported_error` each also have class
  `propensity_sampling_weights_error`.

* `psw()` and `new_psw()` gain a `sampling_weighted` argument. Use the new
  `is_sampling_weighted()` to check whether a `psw` vector includes sampling
  weights. The printed type includes `sampling-weighted`. Combining vectors
  with different `sampling_weighted` values returns a numeric vector with a
  warning (`propensity_coercion_warning`). A sum or difference of two
  sampling-weighted vectors is sampling-weighted, while a product, which
  carries the sampling weights twice, and a ratio, which carries none, are
  not. Arithmetic with a number keeps the flag only for a constant multiple
  (`w * k`, `k * w`, `w / k`, with `k` one value or a vector of one repeated
  value), and drops it for a vector of differing values, a power such as
  `w^2`, a number divided by the weights, a shift such as `w + 1`, and a
  remainder.

* `ipw()` accepts sampling weights with `se_method = "mestimation"` for a
  binary exposure fit with `glm()`, a categorical exposure fit with
  `nnet::multinom()`, and a continuous exposure fit with `lm()`, a gaussian
  `glm()`, `MASS::rlm(wt.method = "case")`, or `mgcv::gam()`. The outcome
  weights say what the case weights of the propensity score model mean: when
  they are the balancing weights times those case weights, `ipw()` reads the
  case weights as sampling weights and multiplies every estimating function
  by them. 0.2.0 refused a propensity score model fit with case weights on
  this route. Outcome weights equal to the balancing weights alone describe
  the unweighted sample, which `se_method = "linearization"` reads as in
  0.2.0.

* The `ipw()` sandwich treats the sampling weights as fixed and known, and
  does not account for strata, clusters, or finite-population corrections.

* For a binary or categorical exposure, `ipw()` estimates and standard errors
  agree with `lm_weightit()` and `glm_weightit()` from WeightIt with
  `vcov = "asympt"`. For a continuous exposure with
  `numerator = "integrated"` and the normal density, the weights and estimates
  agree and the standard errors differ slightly, because the equation of the
  conditional variance is multiplied by the sampling weight whole,
  `s (r^2 - sigma^2)`, where WeightIt multiplies the squared residual alone by
  sampling weights it has divided by their mean. The two equations have the
  same root because of that normalization.
  The default marginal numerator gives other weights and adds rows to the
  stack that WeightIt does not have.

* `ipw(se_method = "mestimation")` refuses outcome weights that leave the
  case weights of the propensity score model out, or that carry sampling
  weights while the propensity score model has no case weights, with a hint
  saying so (`propensity_ipw_weights_mismatch_error`). For a binary exposure,
  the hint for outcome weights that leave the case weights out also names
  `se_method = "linearization"`, which describes the unweighted sample, when
  the linearization accepts the same call: among other conditions, the ATE,
  ATT, ATO, or ATM, an outcome model of the exposure alone with an intercept,
  no `.by`, and weights not stabilized on a numerator model.

* `ipw()` with `se_method = "linearization"` or `se_method = "robust"`
  refuses outcome weights equal to the balancing weights times the case
  weights of the propensity score model, and any weights built with
  `.sampling_weights`, and points to `se_method = "mestimation"`, or, when
  the propensity score model has no case weights, to refitting it with the
  sampling weights as case weights first
  (`propensity_ipw_ps_weights_error`,
  `propensity_ipw_se_method_unavailable_error`). Neither route has
  sampling-weighted influence functions.

* `ipw()` requires a numerator model fit with the same case weights as the
  propensity score model, and refuses a `MASS::rlm()` propensity score or
  numerator model fit with case weights under `wt.method = "inv.var"`
  (`propensity_ipw_ps_weights_error`).

### Censoring

* `wt_cens()` records, for a binary censoring indicator, which units were
  censored and the censoring factor itself, read by the new
  `censoring_meta()`. The factor carries no sampling weights itself: weights
  built with `.sampling_weights` are the sampling weights times the factor,
  and a default stabilizer is the share of uncensored units in the
  sampling-weighted population. A product such as `wt_ate() * wt_cens()`
  keeps the record, `[` re-indexes it, a constant multiple keeps it, and
  other operations drop it. Printed weights report how many units were
  censored.

* A product of treatment weights and censoring weights takes its
  stabilization, stabilization score, and numerator model from the treatment
  weights, so `wt_ate(ps, stabilize = TRUE) * wt_cens(cm)` is stabilized. It
  is sampling-weighted when exactly one of the two is. Its label names the
  treatment part first and `"uncensored"` once, whatever the order of the
  operands: `wt_cens(cm) * wt_ate(ps)` is labeled `"ate, uncensored"`, which
  0.2.0 labeled `"uncensored, ate"`, and a product of two censoring weights
  and treatment weights is labeled `"ate, uncensored"`. A modifier stays with
  the single `"uncensored"`: censoring weights from a trimmed score times
  other censoring weights are labeled `"uncensored; trimmed"`. A product of two
  censoring weights records a unit as censored when either does. A product of
  recorded censoring weights with weights labeled `"uncensored"` that carry no
  record, such as censoring weights after `dplyr::arrange()`, has no record.

* A product of continuous or categorical treatment weights and censoring
  weights for a binary indicator keeps what the treatment weights record about
  their exposure: its type, the density record of a continuous exposure, and
  the attributes of a categorical exposure. 0.2.0 dropped them with a warning
  (`propensity_metadata_conflict_warning`), since the censoring weights record
  a binary exposure of their own.

* Because a product of sampling-weighted treatment weights and censoring
  weights built without `.sampling_weights` is now marked sampling-weighted,
  `wt_trunc()` refuses `wt_ate(ps, .sampling_weights = s) * wt_cens(cm)`
  (`propensity_sampling_weights_unsupported_error`), as it refuses other
  sampling-weighted weights.

* `ipw()` accepts weights labeled `"<estimand>, uncensored"`, such as
  `wt_ate(ps) * wt_cens(cm)`, for a binary, a categorical, or a continuous
  exposure, with `se_method = "mestimation"`, and for a binary exposure with
  `"robust"` as well. It stacks the treatment model as before and reads the
  censoring factor from the censoring record, treating it as known, and says
  so once per call with a warning (`propensity_ipw_censoring_known_warning`).
  Passing a `wt_models()` record to `ipw()` instead gives standard errors that
  account for the censoring models as well (see below). `estimand` may name
  the treatment estimand alone, such as `"ate"`, or the whole label, and the
  result is labeled with the whole label. For a binary exposure,
  `se_method = "linearization"` is refused
  (`propensity_ipw_se_method_unavailable_error`). For a categorical or a
  continuous exposure, `"linearization"` and `"robust"` are refused
  (`propensity_method_error`), as they are without censoring weights. Such
  weights for the joint treatment of a `joint_wt_models()` container are also
  refused (`propensity_ipw_censoring_exposure_error`).

* On this route, the outcome model may be fit to every unit, with censored
  units at weight 0, or to the uncensored units alone, in which case `.data`
  must be supplied so that `ipw()` can rebuild the treatment model's rows
  (`propensity_ipw_data_error`). The rows of `.data` are compared with the
  treatment model for every unit, censored units included
  (`propensity_ipw_data_mismatch_error`). Weights with no censoring record, or
  whose record does not describe the rows of the outcome model, such as
  weights subset with `[` or an outcome model fit with `subset`, are refused
  (`propensity_ipw_censoring_record_error`), as is an uncensored unit whose
  outcome is missing, or any unit, censored or not, missing a covariate of the
  outcome model (`propensity_ipw_censoring_rows_error`). Censoring weights
  from a trimmed censoring score are accepted when the trim set aside only
  censored units. `glance()` gains `n_units` and `n_censored`, and
  `augment()` returns the rows of the outcome model.

* The censoring record gains a `modified` field naming whether the censoring
  score was trimmed, truncated, or calibrated. A product of treatment weights
  and censoring weights is marked trimmed, truncated, or calibrated only when
  the treatment weights are, so `wt_ate(ps) * wt_cens(ps_trunc(cs))` is not
  marked truncated, and its record names the truncation.

* The new `wt_models()` records the fitted models behind weights for a
  censored outcome: a model of a binary, a categorical, or a continuous
  treatment, one censoring model for each follow-up interval, the data they
  were fit to, and, optionally, sampling weights. `is_wt_models()` tests for
  such a record. `wt_ate()`, `wt_att()`, `wt_atu()`, `wt_atc()`, `wt_atm()`,
  `wt_ato()`, and `wt_entropy()` gain methods for a record. Each returns the
  treatment weights times the censoring factor of every interval, one value
  per row of the data. When the record holds a censoring model, the weights
  are labeled `"<estimand>, uncensored"` and carry a censoring record.
  `wt_ate()` accepts every treatment type, and the others a binary or a
  categorical one (`propensity_wt_models_estimand_error`). The treatment and
  the sampling weights are read from the record, so `.exposure` and
  `.sampling_weights` are refused (`propensity_wt_models_args_error`). A
  binomial `lme4::glmer()` is accepted as the model of a binary treatment or
  as a censoring model.

* `wt_models()` checks every model against the data. It refuses a model of a
  class it does not support; a treatment model not fit to the rows of the
  data that are complete over the columns it reads, in their order; a
  censoring indicator missing for a unit at risk, or 0 for a unit censored in
  an earlier interval; a censoring model not fit to exactly the units at risk
  in its interval, which are the units the treatment model was fit to that
  were not censored earlier; and, with `.sampling_weights`, a model fit with
  case weights that are not proportional to them. Each refusal has class
  `propensity_wt_models_error`.

* `ipw()` gains a method for a `wt_models()` record. It estimates the
  treatment model, every censoring model, the outcome model, and the effects
  in one stacked system, so the standard errors account for having estimated
  the censoring models as well. The data and the sampling weights are read
  from the record. Fit the outcome model to the uncensored units with weights
  such as `wt_ate(mods)`: leave the outcome missing for the censored units,
  keep them at weight 0, or leave them out with `subset =`. The result is
  labeled `"<estimand>, uncensored"` and holds each censoring model, with its
  block of the covariance, in `censoring_mods`, and `glance()` reports
  `n_units` and `n_censored`. A record with no censoring models gives the
  result of `ipw()` on its treatment model. A categorical treatment's focal
  level may be given as `.focal_level`, and a continuous treatment's
  numerator, whether its marginal density, a numerator model, or
  `numerator = "integrated"`, is stacked as `ipw()` stacks it for an `lm()`
  treatment model.

* On a `wt_models()` record, `ipw()` refuses `se_method = "linearization"` and
  `"robust"`, and a record holding an `lme4::glmer()` model
  (`propensity_ipw_se_method_unavailable_error`); a `.data` other than the
  record's (`propensity_ipw_data_error`); `.focal_level` on a record of a
  binary or a continuous treatment (`propensity_focal_level_error`); outcome
  weights other than the ones built from the record
  (`propensity_ipw_weights_mismatch_error`); an outcome model reading a column
  the record's data lacks (`propensity_columns_exist_error`); a censoring
  model fit with an offset (`propensity_ipw_offset_error`); a model fit with
  case weights that vary, on a record built without `.sampling_weights`
  (`propensity_sampling_weights_model_error`); and a censoring probability of
  exactly 1 for a unit that remained uncensored
  (`propensity_ipw_censoring_separation_error`). Plain numeric outcome weights
  are read with the treatment estimand named in `estimand`.

## Minor improvements and fixes

* `wt_trunc(method = "adaptive")` counts only uncensored units in the `n`
  of its bound, reading them from the censoring record, or from the zeros of
  weights whose estimand names `"uncensored"` when there is no record. 0.2.0
  counted censored units as well, so the bound on censoring weights is now
  lower: 43.7 for 1,000 uncensored units among 1,200, where 0.2.0 gave 49.1.

* Selecting columns of a trimmed or truncated categorical score matrix keeps
  the `ps_trim` or `ps_trunc` class and its record only when every column is
  kept exactly once, with or without a row subscript. 0.2.0 returned a plain
  matrix for `x[, 1:3]`, from which weights were built as from untrimmed
  scores, and kept the class for `x[1:5, 1:2]`, which is no score matrix for
  the exposure.

* `ps_trim()` of a data frame of trimmed score columns, or of a data frame
  whose score column is trimmed, returns it unchanged with a warning
  (`propensity_already_modified_warning`), as `ps_trim()` of the trimmed
  scores themselves does. 0.2.0 trimmed the values again and dropped the first
  trim's record.

* `ipw()` refuses a binary propensity score model whose iterations diverged,
  one whose deviance exceeds its null deviance, whether or not it reports
  `converged = TRUE` (`propensity_ipw_convergence_error`). 0.2.0 reported
  such a fit as separation when its rebuilt scores saturated, and analyzed it
  otherwise. Survey weights with a large mean are the usual cause under
  `glm(family = quasibinomial())`, and the message then suggests dividing the
  sampling weights by their mean before fitting, which changes no estimate or
  standard error. A separated fit is still reported as separation. A
  `glm()` outcome model whose iterations diverged, such as a binomial
  outcome model fit with weights built from survey weights of a large mean,
  is refused the same way, with the same remedy when its weights carry
  sampling weights.

* `augment()` now works with an outcome model fit under
  `na.action = na.exclude`. In 0.2.0, such a fit was refused with an error of
  class `propensity_augment_alignment_error`. `augment()` returns the same rows
  as for the model fit under `na.omit`.

## Documentation

* The getting started vignette gains a section on sampling weights and one on
  censoring over several follow-up intervals with `wt_models()`.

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
