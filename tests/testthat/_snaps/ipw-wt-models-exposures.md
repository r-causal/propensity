# .focal_level is refused for a record of a binary or continuous treatment

    Code
      expr
    Condition <propensity_focal_level_error>
      Error in `ipw()`:
      ! `.focal_level` applies only to a <wt_models> record of a categorical treatment.
      x The record holds a model of a continuous treatment.
      i A continuous treatment has no focal level. Leave `.focal_level` out.

# weights with a censoring factor are refused for a joint treatment

    Code
      expr
    Condition <propensity_ipw_censoring_exposure_error>
      Error in `ipw()`:
      ! `ipw()` does not yet support weights labeled "ate, uncensored" for a joint exposure.
      i Weights with a censoring factor are read for a binary, a categorical, or a continuous exposure.

