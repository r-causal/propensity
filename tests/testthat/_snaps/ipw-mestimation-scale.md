# M-estimation refuses standard errors double precision cannot resolve

    Code
      scale_specs$binary$fit(d)
    Condition
      Error in `ipw()`:
      ! Can't compute standard errors for this fit in double precision.
      x The derivatives of the estimating equations change in their leading digits with the step they are taken over, so the variance built from them is not determined.
      i A covariate or outcome whose values sit far from zero beside their spread is the usual cause, such as a year recorded as 2024 or an outcome near a million that varies by a few units.
      i Center or rescale such variables before fitting both models. The weights and the effects are unchanged, and the equations become ones double precision can resolve.

