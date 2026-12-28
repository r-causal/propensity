# M-estimation refuses standard errors double precision cannot resolve

    Code
      scale_specs$binary$fit(d)
    Condition
      Error in `ipw()`:
      ! Can't compute standard errors for this fit in double precision.
      x The derivatives of the estimating equations change in their leading digits with the step they are taken over, so the variance built from them is not determined.
      i A variable whose values sit far from zero beside their spread is the usual cause, such as a covariate near a million that varies by a few units, or an outcome or an offset shifted far from zero. An outcome measured in very large units can do the same.
      i Center or rescale such a covariate or outcome, and center such an offset, before fitting both models, or check for extreme outcome values. The weights are unchanged, and the equations become ones double precision can resolve.

