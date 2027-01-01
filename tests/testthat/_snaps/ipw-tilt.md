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
      ! `ipw()` does not support "robust" standard errors when `outcome_mod` has more than one exposure coefficient.
      x Such a fit has only the conditional reading, and `se_method = "robust"` reports only the marginal one.
      i Use `se_method = "mestimation"`.

# ipw() names the estimands a continuous exposure supports

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` supports the "ate", "ato", and "dose_overlap" estimands for a continuous exposure.
      x The "atm" estimand is not available for a continuous exposure.
      i Use `estimand = "ate"`, `estimand = "ato"`, or `estimand = "dose_overlap"`, or omit `estimand`.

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

# overlap weights with a numerator other than the marginal or integrated one are refused

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` supports overlap weights for a continuous exposure with the "marginal" or "integrated" numerator only.
      x The weights supplied to `outcome_mod` record the "none" numerator.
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
      i Valid estimands: "ate", "att", "atu", "atm", "ato", "entropy", and "dose_overlap".
      i Rebuild the weights with a weight function such as `wt_ate()`, or record one of those estimands in `psw()`.

# a dose-overlap fit announces the reading it reports

    Code
      result <- tilt_ipw(fits)
    Message
      i `ipw()` reports a fit with "dose_overlap" weights in the conditional reading only.
      i The population they target changes with the dose, so no coefficient of the fitted curve is the effect of a unit of dose in one population.
      i Set `effects = "conditional"` to silence this message.

# a dose-overlap fit refuses the marginal reading

    Code
      expr
    Condition <propensity_ipw_effects_error>
      Error in `ipw()`:
      ! `ipw()` reports a fit with "dose_overlap" weights in the conditional reading only.
      x `effects = "marginal"` is not available for these weights.
      i The population they target changes with the dose, so no coefficient of the fitted curve is the effect of a unit of dose in one population.
      i Use `effects = "conditional"` or omit `effects`.

---

    Code
      expr
    Condition <propensity_ipw_effects_error>
      Error in `ipw()`:
      ! `ipw()` reports a fit with "dose_overlap" weights in the conditional reading only.
      x `effects = "marginal"` is not available for these weights.
      i The population they target changes with the dose, so no coefficient of the fitted curve is the effect of a unit of dose in one population.
      i Use `effects = "conditional"` or omit `effects`.

# robust standard errors are refused for dose-overlap weights

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors for "dose_overlap" weights.
      x A fit with these weights has only the conditional reading, and `se_method = "robust"` reports only the marginal one.
      i Use `se_method = "mestimation"`.

---

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors for "dose_overlap" weights.
      x A fit with these weights has only the conditional reading, and `se_method = "robust"` reports only the marginal one.
      i Use `se_method = "mestimation"`.

# dose-overlap weights ipw() cannot rebuild are refused

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` can't rebuild dose-overlap weights for a continuous exposure without a record of their density.
      x The weights supplied to `outcome_mod` have the "dose_overlap" estimand and no record of the density they were built with.
      i Build the weights with `wt_dose_overlap()`.

# a binary exposure does not take the dose_overlap estimand

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw_weights_at_init()`:
      ! `ipw()` does not support the "dose_overlap" estimand for "binary" exposures.
      i Supported estimands for "binary" exposures: "ate", "att", "atu", "atm", "ato", and "entropy".

# a binary exposure refuses dose_overlap for every standard error method

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` does not support the "dose_overlap" estimand for "binary" exposures.
      i Supported estimands for "binary" exposures: "ate", "att", "atu", "atm", "ato", and "entropy".

---

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` does not support the "dose_overlap" estimand for "binary" exposures.
      i Supported estimands for "binary" exposures: "ate", "att", "atu", "atm", "ato", and "entropy".

# a level of the outcome model held by one cluster in the range has a missing standard error

    Code
      invisible(fit(effects = "conditional"))
    Condition
      Warning in `ipw()`:
      `ipw()` cannot compute a standard error for lev.
      x It is estimated from cluster "7" of `g` alone, and a cluster-robust standard error cannot be estimated from one cluster.
      i The estimate is reported with a missing standard error and interval. The other estimates are not affected.

# robust standard errors are refused for both overlap weights of a random-intercept dose model

    Code
      robust()
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors for a continuous exposure modeled with a random intercept.
      i Use `se_method = "mestimation"`.

---

    Code
      robust()
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors for "dose_overlap" weights.
      x A fit with these weights has only the conditional reading, and `se_method = "robust"` reports only the marginal one.
      i Use `se_method = "mestimation"`.

# print() names the levels used and the dose range of a within-cluster overlap fit

    Code
      print(result)
    Output
      Inverse Probability Weight Estimator
      Estimand: ATO 
      Overlap population, doses from -2.37 to 2.28 (alpha = 0.01); effective sample size 88 of 146 units in the range
      Effects: conditional (outcome model) 
      
      Weight Estimator:
        Call: stats::lm(formula = a ~ x + factor(g), data = dat) 
      
      Outcome Model:
        Call: stats::lm(formula = y ~ a, data = dat, weights = w) 
      
      Conditional estimates (outcome model):
                   Estimate Std. Error t value  Pr(>|t|)    
      (Intercept) -0.040116   0.199461 -0.2011 0.8420088    
      a            0.728492   0.179593  4.0564 0.0003432 ***
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Clustered standard errors: 30 clusters, delete-one-cluster (CR3) variance; intervals and p-values use t(29)
      Within-cluster dose model: 30 of 33 levels of factor(g) have two units or more

