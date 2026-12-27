# an augmented risk outside (0, 1) reports the ratios as missing

    Code
      out <- aipw(ps_mod, out_mod)
    Condition <propensity_aipw_contrast_warning>
      Warning in `aipw()`:
      The "log(rr)" and "log(or)" effects are undefined for this fit and are reported as missing.
      x The augmented risk at exposure level "0" is -0.00117, outside (0, 1).
      i An augmented risk is the outcome model's mean prediction plus a weighted mean of its residuals, and that sum is not bounded to (0, 1), so a ratio of risks taken from it can be undefined. An exposure level with few events, or extreme propensity scores, is the usual cause.
      i The counterfactual means and the risk difference are reported with their standard errors.

