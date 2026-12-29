# the registry refuses an additive fit whose penalty it cannot place

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` reconstructs the penalty for a <gam/glm/lm> propensity score model from its smooth terms.
      x `wt_mod` has more smoothing parameters than its smooth terms account for. A penalty on a parametric term, such as one specified with `paraPen`, adds smoothing parameters.
      i Refit `wt_mod` with penalties only on smooth terms.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample the rows, or whole clusters when the units are clustered, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# the registry refuses a gam holding a smoothing floor

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` stacks a <gam/glm/lm> propensity score model at the penalized score it reconstructs from the penalty the fit records.
      x The reconstructed penalized score is not zero at the fitted coefficients of `wt_mod`. Solving the stacked equations would change those coefficients.
      i Possible causes include a smoothing floor from `min.sp`, a fixed penalty from `H`, a `t2()` smooth, or an offset. The floor is added to the penalty but omitted from the smoothing parameters the fit reports. Refit `wt_mod` without the argument or term responsible.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample the rows, or whole clusters when the units are clustered, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a binomial gam holding a parametric penalty is refused

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` reconstructs the penalty for a <gam/glm/lm> binary propensity score model from its smooth terms.
      x `wt_mod` has more smoothing parameters than its smooth terms account for. A penalty on a parametric term, such as one specified with `paraPen`, adds smoothing parameters.
      i Refit `wt_mod` with penalties only on smooth terms.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample the rows, or whole clusters when the units are clustered, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a binomial gam holding a smoothing floor is refused

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` stacks a <gam/glm/lm> binary propensity score model at the penalized score it reconstructs from the penalty the fit records.
      x The reconstructed penalized score is not zero at the fitted coefficients of `wt_mod`. Solving the stacked equations would change those coefficients.
      i Possible causes include a smoothing floor from `min.sp`, a fixed penalty from `H`, a `t2()` smooth, or an offset. The floor is added to the penalty but omitted from the smoothing parameters the fit reports. Refit `wt_mod` without the argument or term responsible.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample the rows, or whole clusters when the units are clustered, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

