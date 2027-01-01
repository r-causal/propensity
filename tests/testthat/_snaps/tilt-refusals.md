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

# fitted means missing for every unit are not reported as a missing exposure

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `wt_ato()`:
      ! The overlap tilt needs at least one unit with an exposure and a fitted mean.
      x The fitted means are missing for all 300 units.
      i Check the dose model, or the fitted means passed as `.propensity`.

---

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `wt_ato()`:
      ! The overlap tilt needs at least one unit with an exposure.
      x The exposure is missing for all 300 units.
      i The dose range is read from the observed doses. Check that the exposure was supplied and that its values are not all missing.

# an exposure and fitted means that no unit has together are refused

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `wt_ato()`:
      ! The overlap tilt needs at least one unit with an exposure and a fitted mean.
      x No unit has both: the fitted means are missing for every unit with an exposure.
      i Check the dose model, or the fitted means passed as `.propensity`.

# one unit with an exposure and a fitted mean is reported as missing fitted means

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `wt_ato()`:
      ! The overlap tilt needs more than one unit with an exposure and a fitted mean.
      x Only unit 3 has both: the fitted means are missing for the other 299 units with an exposure.
      i Check the dose model, or the fitted means passed as `.propensity`.

# one unit with an exposure, the rest with none, is reported by the exposure

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error in `wt_ato()`:
      ! The dose range for the overlap tilt has no width.
      x The 0.01 and 0.99 quantiles of the exposure are both -2.57975159023194.
      i The exposure has too few distinct values between its `alpha` and `1 - alpha` quantiles. Use a smaller `alpha`, or check that the exposure is continuous.

---

    Code
      expr
    Condition <propensity_density_error>
      Error in `wt_dose_overlap()`:
      ! `numerator` = "marginal" cannot be used with an exposure that does not vary.
      x Every exposure with a fitted conditional mean is -2.57975159023194, so the marginal density has a scale of zero.
      i The marginal density is read at the mean and scale of `.exposure`. Check that it is the continuous exposure you meant to weight.

# a dose range that no unit's dose lies inside is refused

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error in `wt_ato()`:
      ! The dose range for the overlap tilt holds no unit.
      x No unit's dose lies inside the range from 2.35 to 2.65, the 0.45 and 0.55 quantiles of the exposure.
      i Use a smaller `alpha`.

---

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error in `wt_ato()`:
      ! The dose range for the overlap tilt holds no unit.
      x No unit's dose lies inside the range from 100.4801 to 100.5199, the 0.4999 and 0.5001 quantiles of the exposure.
      i Use a smaller `alpha`.

# a density-trimmed dose model is refused, refit or not

    Code
      expr
    Condition <propensity_tilt_modified_error>
      Error in `wt_ato()`:
      ! Overlap weights for a continuous exposure cannot be built from a trimmed dose model.
      x The trim kept each unit by how plausible its own dose was, so among the units it kept the conditional density is cut off on part of the dose range.
      i The overlap tilt integrates the conditional density over the whole dose range, and has no population to describe once that density is cut off. Build overlap weights from the untrimmed dose model: the tilt already gives units with little overlap little weight.

# wt_ato() points modified scores back to the untrimmed dose model

    Code
      expr
    Condition <propensity_modified_continuous_error>
      Error in `wt_ato()`:
      ! Weights for a continuous exposure cannot be built from truncated propensity scores.
      x A continuous exposure has no propensity score, so the values `ps_trunc()` truncated were conditional means rather than probabilities.
      i Pass `wt_ato()` the untrimmed dose model: the model itself, or its fitted means with `.sigma`.

---

    Code
      expr
    Condition <propensity_modified_continuous_error>
      Error in `wt_ato()`:
      ! Weights for a continuous exposure cannot be built from trimmed propensity scores.
      x A continuous exposure has no propensity score, so the values `ps_trim()` trimmed were conditional means rather than probabilities.
      i Pass `wt_ato()` the untrimmed dose model: the model itself, or its fitted means with `.sigma`.

---

    Code
      expr
    Condition <propensity_modified_continuous_error>
      Error in `wt_ato()`:
      ! Weights for a continuous exposure cannot be built from calibrated propensity scores.
      x A continuous exposure has no propensity score, so the values `ps_calibrate()` calibrated were conditional means rather than probabilities.
      i Pass `wt_ato()` the untrimmed dose model: the model itself, or its fitted means with `.sigma`.

# a kernel density is refused for overlap weights of a dose

    Code
      expr
    Condition <propensity_tilt_kernel_error>
      Error in `wt_ato()`:
      ! Overlap weights for a continuous exposure do not support a kernel density.
      x The tilt integrates the conditional density over the whole dose range, far beyond the residuals a kernel estimate is fit on.
      i Use a parametric family such as `dens_normal()` or `dens_t()`, or `wt_dose_overlap()`, which reads the density at observed doses only.

# the integrated numerator is refused with alpha = 0 and with .sigma as elsewhere

    Code
      expr
    Condition <propensity_tilt_divergent_error>
      Error in `wt_ato()`:
      ! The overlap tilt does not exist without trimming for this exposure.
      x With `numerator` = "integrated" the package cannot tell whether the integral over every dose is finite.
      i The integrated marginal density is an average of the conditional densities. For the normal, t, and Laplace families that makes the integral finite in every sample, whether or not it is finite in the population. A density that is zero on part of the line can make it infinite.
      i Use `alpha` greater than 0, such as the default 0.01. The trimming level is part of the estimand.

---

    Code
      expr
    Condition <propensity_numerator_error>
      Error in `wt_ato()`:
      ! `numerator` = "integrated" cannot be used with `.sigma`.
      x The marginalization reads the conditional density the propensity model estimated at every unit's fitted mean, and `.sigma` replaces the spread of that density with one of your own.
      i Leave `.sigma` unset to spread the conditional density by the estimator its family asks for, or use `numerator` = "marginal", which takes a spread you supply.

# a .sigma that is not numeric is reported without a position

    Code
      expr
    Condition <propensity_sigma_error>
      Error in `wt_ato()`:
      ! `.sigma` must be numeric or `NULL`.
      x It has class <character>.
      i `.sigma` is the residual scale of the conditional density: a single number, or one for each observation. Check that the value it received was meant for it.

---

    Code
      expr
    Condition <propensity_sigma_error>
      Error in `wt_dose_overlap()`:
      ! `.sigma` must be numeric or `NULL`.
      x It has class <character>.
      i `.sigma` is the residual scale of the conditional density: a single number, or one for each observation. Check that the value it received was meant for it.

