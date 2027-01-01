# ipw() fits overlap weights at a very small alpha

    Code
      tilt_ipw(fits, clustered = FALSE)
    Condition <propensity_tilt_alpha_error>
      Error in `ipw()`:
      ! `ipw()` can't estimate the density of the exposure at the limits of the dose range for `alpha = 1e-25`.
      x The density is read over an interval of probabilities around each limit, and at this `alpha` and 1001 units the interval is too narrow to be represented in double precision.
      i Use `alpha = 0` to keep every dose, or a larger `alpha`.

# a limit that many units share is held fixed in the standard errors

    Code
      result <- tilt_ipw(fits)
    Message <propensity_ipw_dose_range_held_message>
      The lower limit of the dose range is a value many units share, so it is held fixed in the standard errors.

# robust standard errors are refused for overlap weights and a dose basis

    Code
      expr
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors when the exposure enters `outcome_mod` through more than one term.
      x Such a fit has only the conditional reading, and `se_method = "robust"` reports only the marginal one.
      i Use `se_method = "mestimation"`.

# ipw() names the estimands a continuous exposure supports

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` supports the "ate" and "ato" estimands for a continuous exposure.
      x The "atm" estimand is not available for a continuous exposure.
      i Use `estimand = "ate"` or `estimand = "ato"`, or omit `estimand`.

# overlap weights for a dose with no record of their range are refused

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` can't rebuild overlap weights for a continuous exposure that record no dose range.
      x The weights supplied to `outcome_mod` have the "ato" estimand and no record of the dose range or the scale they were built with.
      i The trimming level is part of the estimand and can't be recovered from the weights themselves.
      i Build the weights with `wt_ato()`.

---

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` can't rebuild overlap weights for a continuous exposure that record no dose range.
      x The weights supplied to `outcome_mod` have the "ato" estimand and no record of the dose range or the scale they were built with.
      i The trimming level is part of the estimand and can't be recovered from the weights themselves.
      i Build the weights with `wt_ato()`.

# overlap weights with a numerator other than the marginal one are refused

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` supports overlap weights for a continuous exposure with the "marginal" numerator only.
      x The weights supplied to `outcome_mod` record the "integrated" numerator.
      i Build the weights with `wt_ato()` and its default `numerator`.

# overlap weights ipw() cannot rebuild are refused as other weights are

    Code
      expr
    Condition <propensity_ipw_sigma_error>
      Error in `ipw()`:
      ! `ipw()` does not support weights built with an observation-level `.sigma`.
      x The weights supplied to `outcome_mod` record a spread for each observation, which has no counterpart in the stacked system: it estimates one conditional spread, or holds one fixed.
      i Rebuild the weights with the pooled default, by leaving `.sigma` unset, or with a single `.sigma`, which `ipw()` takes as a known constant.

---

    Code
      expr
    Condition <propensity_ipw_wt_truncated_error>
      Error in `ipw()`:
      ! `outcome_mod` was fit with weights truncated on the weight scale with `wt_trunc()`.
      x `ipw()` cannot yet account for truncated propensity score weights: a hard bound is not a smooth function of the propensity score model's parameters, so the stacked sandwich would report an interval for the truncated estimand without saying so.
      i Rebuild the weights without `wt_trunc()` and report the M-estimation interval, or bootstrap the whole analysis with the truncation repeated in each resample.
      i A fixed-weight sandwich of `outcome_mod` fit with the truncated weights conditions on the bound and ignores the estimation of the propensity score model, so state both if you report one.

---

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! The weights supplied to `outcome_mod` record an estimand `ipw()` does not know.
      x Their estimand is "ato, uncensored".
      i Valid estimands: "ate", "att", "atu", "atm", "ato", and "entropy".
      i Rebuild the weights with a weight function such as `wt_ate()`, or record one of those estimands in `psw()`.

