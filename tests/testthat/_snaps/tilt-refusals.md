# alpha must be a single number in [0, 0.5)

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error in `wt_ato()`:
      ! `alpha` must be a single number at least 0 and less than 0.5.
      x It is 0.5.
      i The dose range runs from the `alpha` to the `1 - alpha` quantile of the exposure, so `alpha` is a proportion below one half. Use 0 for no trimming.

# alpha other than the default is refused for a binary exposure

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error in `wt_ato()`:
      ! `alpha` applies only to a continuous exposure.
      x It is 0.05, and the exposure is binary.
      i Overlap weights for a binary or categorical exposure use no dose range. Leave `alpha` at its default.

# alpha = 0 is refused for the normal family when the model explains over half

    Code
      expr
    Condition <propensity_tilt_divergent_error>
      Error in `wt_ato()`:
      ! The overlap tilt does not exist without trimming for this exposure.
      x The marginal variance of the exposure is 4.2, which is at least twice the conditional variance 0.997.
      i With `alpha = 0` the tilt integrates over every dose, and that integral is finite only while the marginal variance stays below twice the conditional one. The dose model explains 76% of the exposure's variance; the limit is 50%.
      i Use `alpha` greater than 0, such as the default 0.01. The trimming level is part of the estimand.

# a constant exposure and one with three distinct values are refused

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error in `wt_ato()`:
      ! The dose range for the overlap tilt has no width.
      x The 0.01 and 0.99 quantiles of the exposure are both 1.
      i The exposure has too few distinct values between its `alpha` and `1 - alpha` quantiles. Use a smaller `alpha`, or check that the exposure is continuous.

---

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error in `wt_ato()`:
      ! The dose range for the overlap tilt has no width.
      x The 0.01 and 0.99 quantiles of the exposure are both 1.
      i The exposure has too few distinct values between its `alpha` and `1 - alpha` quantiles. Use a smaller `alpha`, or check that the exposure is continuous.

# a density-trimmed dose model is refused, refit or not

    Code
      expr
    Condition <propensity_tilt_modified_error>
      Error in `wt_ato()`:
      ! Overlap weights for a continuous exposure cannot be built from a trimmed dose model.
      x The trim kept each unit by how plausible its own dose was, so among the units it kept the conditional density is cut off on part of the dose range.
      i The overlap tilt integrates the conditional density over the whole dose range, and has no population to describe once that density is cut off. Build overlap weights from the untrimmed dose model: the tilt already gives units with little overlap little weight.

# a kernel density is refused for overlap weights of a dose

    Code
      expr
    Condition <propensity_tilt_kernel_error>
      Error in `wt_ato()`:
      ! Overlap weights for a continuous exposure do not support a kernel density.
      x The tilt integrates the conditional density over the whole dose range, far beyond the residuals a kernel estimate is fit on.
      i Use a parametric family such as `dens_normal()` or `dens_t()`, or `wt_dose_overlap()`, which reads the density at observed doses only.

# the integrated numerator is refused for overlap weights of a dose

    Code
      expr
    Condition <propensity_numerator_error>
      Error in `wt_ato()`:
      ! Overlap weights for a continuous exposure do not yet support `numerator` = "integrated".
      x The tilt integral reads the marginal density in the family of the conditional one, at the mean and scale of the exposure.
      i Use `numerator` = "marginal", the default.

