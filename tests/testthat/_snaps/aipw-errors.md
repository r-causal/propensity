# aipw() refuses an outcome model fit with weights

    Code
      expr
    Condition <propensity_aipw_weighted_outcome_error>
      Error in `aipw()`:
      ! `aipw()` takes an outcome model fit without weights.
      x `outcome_mod` was fit with `weights` other than 1.
      i `aipw()` builds the weights from `wt_mod` and averages the outcome model's residuals with them. Refit `outcome_mod` without `weights`.
      i To estimate the effect from an outcome model weighted with the propensity score weights, use `ipw()`.

# aipw() refuses models fit to different rows

    Code
      expr
    Condition <propensity_aipw_rows_mismatch_error>
      Error in `aipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x `wt_mod` was fit to 200 observations.
      x `outcome_mod` was fit to 198 observations.
      i A missing outcome is the usual cause: the outcome model drops that row, and the propensity score model, which does not read the outcome, keeps it.
      i Remove the rows with a missing value in any variable either model reads, and fit both models to what remains.

# aipw() refuses models fit to as many but different rows

    Code
      expr
    Condition <propensity_aipw_rows_mismatch_error>
      Error in `aipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 199 observations, but "x1" differs between them in 1 of those rows.
      i The two fits must hold the same units in the same order. The usual causes are rows sorted differently or a different sample of the same size. Another is a variable recoded in one fit in a way that is not one to one.
      i Fit both models to the same data frame.

# aipw() refuses a gaussian propensity score model

    Code
      expr
    Condition <propensity_model_family_error>
      Error in `aipw()`:
      ! `aipw()` supports a binary exposure, modeled by a propensity score model with a binomial family.
      x `wt_mod` was fit with `gaussian()`.
      i Refit `wt_mod` with `stats::binomial()`. For a continuous exposure, use `ipw()` with a weighted outcome model.

# aipw() refuses an outcome model that omits the exposure

    Code
      expr
    Condition <propensity_ipw_exposure_error>
      Error in `aipw()`:
      ! `outcome_mod` must contain the exposure "z".
      x "z" does not appear in the formula of `outcome_mod`.
      i Refit `outcome_mod` with "z" on the right-hand side of the formula.

# aipw() refuses an outcome family it cannot stack

    Code
      expr
    Condition <propensity_ipw_family_error>
      Error in `aipw()`:
      ! `aipw()` does not support "poisson" outcome models.
      x `outcome_mod` was fit with the "poisson" family.
      i Fit `outcome_mod` with a binomial or quasibinomial family for a binary outcome, or a gaussian identity link (or an `lm()`) for a continuous outcome.

# aipw() refuses a propensity score link it is not written for

    Code
      expr
    Condition <propensity_ipw_link_error>
      Error in `aipw()`:
      ! `aipw()` does not support the "cauchit" link for a binary propensity score model.
      i Supported links: "logit", "probit", and "cloglog".
      i Refit `wt_mod` with a supported link.

# aipw() refuses arguments left in the dots

    Code
      expr
    Condition <rlib_error_dots_nonempty>
      Error in `aipw()`:
      ! `...` must be empty.
      x Problematic argument:
      * ..1 = fx$dat
      i Did you forget to name an argument?

# aipw() refuses an estimand that names none

    Code
      expr
    Condition <propensity_aipw_estimand_error>
      Error in `aipw()`:
      ! `estimand` must name an estimand `aipw()` supports.
      x "ace" is not one of them.
      i Supported estimands: "ate", "att", "atu", "atm", "ato", and "entropy".

# aipw() refuses a weighting object that is not a model

    Code
      expr
    Condition <propensity_method_error>
      Error in `aipw()`:
      ! `aipw()` does not know how to handle `wt_mod` of class <ps_trim/vctrs_vctr/double>.
      i `wt_mod` must be a fitted propensity score model: a binomial <glm> of a binary exposure.
      i Propensity scores, including those from `ps_trim()`, `ps_refit()`, and `ps_trunc()`, are not a model. To estimate on a trimmed sample, fit both models to the rows the trimming keeps.

# aipw() refuses a propensity score model fit with case weights

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `aipw()`:
      ! `aipw()` does not support a propensity score model fit with case weights.
      x The propensity score model was fit with non-unit `weights`.
      i Refit the propensity score model without `weights`.

# aipw() refuses a propensity score model fit with an offset

    Code
      expr
    Condition <propensity_ipw_offset_error>
      Error in `aipw()`:
      ! `wt_mod` was fit with an offset term.
      x `aipw()` does not support offset terms in the propensity score model, because the stacked estimating equations do not include an offset.
      i Refit `wt_mod` without the offset.

# aipw() refuses a matrix outcome response in its own terms

    Code
      expr
    Condition <propensity_ipw_response_error>
      Error in `aipw()`:
      ! `aipw()` does not support a matrix response in the outcome model.
      x `outcome_mod` has a matrix response, such as `cbind(successes, failures)`; the marginal means are estimated from a single-column response.
      i Refit `outcome_mod` on one row per observation, expanding aggregated counts first, since the augmentation weights each unit's residual on its own.

# aipw() refuses an outcome model fit to the rows in another order

    Code
      expr
    Condition <propensity_aipw_rows_mismatch_error>
      Error in `aipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 200 observations, but "z" differs between them in 102 of those rows.
      x "z" takes more than one value in `outcome_mod` on rows where it takes one value in `wt_mod`.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame.

# aipw() refuses a .data whose rows are not the fitted ones

    Code
      expr
    Condition <propensity_aipw_data_mismatch_error>
      Error in `aipw()`:
      ! `.data` must hold the rows `wt_mod` was fit to, in the order it was fit to them.
      x In 200 of its 200 rows, the propensity scores rebuilt from it differ from the fitted values of `wt_mod`.
      i `.data` rebuilds the designs, the exposure, and the outcome, so rows sorted differently, a different sample of the same size, or a variable recoded since the fit are estimated as though the fits had been made to them.
      i Supply the data frame the propensity score model was fit to, or omit `.data`.

# aipw() refuses models that read a shared variable as two types

    Code
      expr
    Condition <propensity_aipw_rows_mismatch_error>
      Error in `aipw()`:
      ! `wt_mod` and `outcome_mod` must read the variables they share as the same type.
      x "x2" is numeric in the model frame of `wt_mod` and a factor in the model frame of `outcome_mod`.
      i A variable recoded between the two fits, such as a number turned into a factor, is the usual cause.
      i Fit both models to the same data frame.

# aipw() refuses an outcome model whose data is gone

    Code
      expr
    Condition <propensity_ipw_data_error>
      Error in `aipw()`:
      ! Can't reconstruct the data behind `outcome_mod`.
      x object 'd_out' not found
      i Refit `outcome_mod` where its data is available, or fit it with `model = TRUE` so the model frame is kept.
      i `.data` cannot stand in here: `aipw()` reads the offset and the response `outcome_mod` was fit to from its own model frame.

# aipw() refuses a .data whose outcome is not the fitted one

    Code
      expr
    Condition <propensity_aipw_data_mismatch_error>
      Error in `aipw()`:
      ! `.data` must hold the rows `outcome_mod` was fit to, in the order it was fit to them.
      x In 200 of its 200 rows, its outcome values differ from the ones `outcome_mod` was fit to.
      i `.data` rebuilds the designs, the exposure, and the outcome, so rows sorted differently, a different sample of the same size, or a variable recoded since the fit are estimated as though the fits had been made to them.
      i Supply the data frame the outcome model was fit to, or omit `.data`.

# aipw() refuses a .data whose outcome design is not the fitted one

    Code
      expr
    Condition <propensity_aipw_data_mismatch_error>
      Error in `aipw()`:
      ! `.data` must hold the rows `outcome_mod` was fit to, in the order it was fit to them.
      x In 200 of its 200 rows, the predictions of `outcome_mod` rebuilt from it differ from the fitted values.
      i `.data` rebuilds the designs, the exposure, and the outcome, so rows sorted differently, a different sample of the same size, or a variable recoded since the fit are estimated as though the fits had been made to them.
      i Supply the data frame the outcome model was fit to, or omit `.data`.

# aipw() refuses a conf_level that is not a probability

    Code
      expr
    Condition <propensity_aipw_conf_level_error>
      Error in `aipw()`:
      ! `conf_level` must be a single number strictly between 0 and 1.
      x `conf_level` is 95.

---

    Code
      expr
    Condition <propensity_aipw_conf_level_error>
      Error in `aipw()`:
      ! `conf_level` must be a single number strictly between 0 and 1.
      x `conf_level` has class <character> and length 1.

# the shared data refusals name aipw() when it is the caller

    Code
      expr
    Condition <propensity_ipw_data_error>
      Error in `aipw()`:
      ! `.data` must have no missing values in the columns the models read.
      x "x2" has missing values in `.data`.
      x 1 row of `.data` is incomplete, and the rebuilds drop it.
      i Each design `aipw()` rebuilds from `.data` drops a row that is missing a value, while the exposure and the outcome values keep every row, so the rebuilt inputs no longer pair the same observations.
      i Supply the data the models were fit to, or drop the incomplete rows and refit both models on what is left.

---

    Code
      expr
    Condition <propensity_ipw_data_error>
      Error in `aipw()`:
      ! `.data` must supply "zf" on the levels `wt_mod` was fit with, in that order.
      x `.data` declares "1" and "0"; `wt_mod` was fit on "0" and "1".
      x `aipw()` treats the second level of a binary exposure as the exposed group, so a different order contrasts the levels the other way round.
      i Re-level "zf" to the order `wt_mod` was fit with, or supply the data the models were fit to.

# the outcome rank refusal names aipw() when it is the caller

    Code
      expr
    Condition <propensity_ipw_rank_error>
      Error in `aipw()`:
      ! `outcome_mod` must have a coefficient for every column of its design.
      x `outcome_mod` has no fitted coefficient for "x1_twice".
      i A model reports that for a column its design cannot separate from the others: the column is a linear combination of them, exactly or to within the tolerance the fit pivots at, so the fit has no unique solution for it and drops it.
      i `aipw()` estimates the marginal means by multiplying the fitted coefficients against that design, so a column with no coefficient leaves every predicted outcome undefined.
      i Refit `outcome_mod` without the redundant column, or combine it with the column it duplicates.

