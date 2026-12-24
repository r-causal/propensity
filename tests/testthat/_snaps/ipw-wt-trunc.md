# the weight-truncation refusal names the rebuild and bootstrap routes and the fixed-weight caveat

    Code
      expr
    Condition <propensity_ipw_wt_truncated_error>
      Error in `ipw()`:
      ! `outcome_mod` was fit with weights truncated on the weight scale with `wt_trunc()`.
      x `ipw()` cannot yet account for truncated propensity score weights: a hard bound is not a smooth function of the propensity score model's parameters, so the stacked sandwich would report an interval for the truncated estimand without saying so.
      i Rebuild the weights without `wt_trunc()` and report the M-estimation interval, or bootstrap the whole analysis with the truncation repeated in each resample.
      i A fixed-weight sandwich of `outcome_mod` fit with the truncated weights conditions on the bound and ignores the estimation of the propensity score model, so state both if you report one.

# the weight-truncation refusal reads the same on every route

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
    Condition <propensity_ipw_wt_truncated_error>
      Error in `ipw()`:
      ! `outcome_mod` was fit with weights truncated on the weight scale with `wt_trunc()`.
      x `ipw()` cannot yet account for truncated propensity score weights: a hard bound is not a smooth function of the propensity score model's parameters, so the stacked sandwich would report an interval for the truncated estimand without saying so.
      i Rebuild the weights without `wt_trunc()` and report the M-estimation interval, or bootstrap the whole analysis with the truncation repeated in each resample.
      i A fixed-weight sandwich of `outcome_mod` fit with the truncated weights conditions on the bound and ignores the estimation of the propensity score model, so state both if you report one.

---

    Code
      expr
    Condition <propensity_ipw_wt_truncated_error>
      Error in `ipw()`:
      ! `outcome_mod` was fit with weights truncated on the weight scale with `wt_trunc()`.
      x `ipw()` cannot yet account for truncated propensity score weights: a hard bound is not a smooth function of the propensity score model's parameters, so the stacked sandwich would report an interval for the truncated estimand without saying so.
      i Rebuild the weights without `wt_trunc()` and report the M-estimation interval, or bootstrap the whole analysis with the truncation repeated in each resample.
      i A fixed-weight sandwich of `outcome_mod` fit with the truncated weights conditions on the bound and ignores the estimation of the propensity score model, so state both if you report one.

