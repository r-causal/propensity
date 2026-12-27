# aipw() refuses an outcome model fit with weights

    Code
      expr
    Condition <propensity_aipw_weighted_outcome_error>
      Error in `aipw()`:
      ! `aipw()` takes an outcome model fit without weights.
      x `outcome_mod` was fit with `weights` other than 1.
      i `aipw()` builds the weights the outcome model's residuals are averaged with from `wt_mod`, so the outcome model carries none. Refit `outcome_mod` without `weights`.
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
      i Fit both models to the same data frame, with the rows missing a value either model reads removed.

# aipw() refuses models fit to as many but different rows

    Code
      expr
    Condition <propensity_aipw_rows_mismatch_error>
      Error in `aipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 199 observations, but `wt_mod` keeps row "2", which `outcome_mod` does not.
      i A missing outcome is the usual cause: the outcome model drops that row, and the propensity score model, which does not read the outcome, keeps it.
      i Fit both models to the same data frame, with the rows missing a value either model reads removed.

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

# aipw() refuses the estimands it does not yet estimate

    Code
      expr
    Condition <propensity_aipw_estimand_error>
      Error in `aipw()`:
      ! `aipw()` does not yet support the "att" estimand.
      i Supported estimands: "ate".
      i `ipw()` estimates the "att" from an outcome model weighted with `wt_att()`.

# aipw() refuses an estimand that names none

    Code
      expr
    Condition <propensity_aipw_estimand_error>
      Error in `aipw()`:
      ! `estimand` must name an estimand `aipw()` supports.
      x "ace" is not one of them.
      i Supported estimands: "ate".

# aipw() refuses a weighting object that is not a model

    Code
      expr
    Condition <propensity_method_error>
      Error in `aipw()`:
      ! `aipw()` does not know how to handle `wt_mod` of class <ps_trim/vctrs_vctr/double>.
      i `wt_mod` must be a fitted propensity score model: a binomial <glm> of a binary exposure.
      i Propensity scores, including those from `ps_trim()` and `ps_refit()`, are not a model. To estimate on a trimmed sample, fit both models to the rows the trimming keeps.

# aipw() refuses a propensity score model fit with case weights

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `aipw()`:
      ! `aipw()` does not support a propensity score model fit with case weights.
      x The propensity score model was fit with non-unit `weights`.
      i Refit the propensity score model without `weights`.

# aipw() refuses a matrix outcome response in its own terms

    Code
      expr
    Condition <propensity_ipw_response_error>
      Error in `aipw()`:
      ! `aipw()` does not support a matrix response in the outcome model.
      x `outcome_mod` has a matrix response, such as `cbind(successes, failures)`; the marginal means are estimated from a single-column response.
      i Refit `outcome_mod` on one row per observation, expanding aggregated counts first, since the augmentation weights each unit's residual on its own.

