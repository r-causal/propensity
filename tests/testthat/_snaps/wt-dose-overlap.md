# bounded overlap weights record their estimand and densities

    Code
      print(meta)
    Output
      density:   normal
      numerator: marginal
      sigma:     pooled

# a binary or categorical exposure is refused, named or detected

    Code
      expr
    Condition <causalgenerics_unsupported_exposure_type>
      Error in `wt_dose_overlap()`:
      ! Exposure type "binary" is not supported.
      i Supported exposure types: "continuous".

# a model of a binary exposure is refused before its exposure is read

    Code
      expr
    Condition <propensity_method_error>
      Error in `wt_dose_overlap()`:
      ! `wt_dose_overlap()` needs a model of the conditional mean of a continuous exposure.
      x `.propensity` was fit with `binomial()`, a model of the probability of a binary exposure.
      i Use `wt_ato()` for overlap weights of a binary exposure.

# a density-trimmed dose model is refused, refit or not

    Code
      expr
    Condition <propensity_tilt_modified_error>
      Error in `wt_dose_overlap()`:
      ! Overlap weights for a continuous exposure cannot be built from a trimmed dose model.
      x The trim kept each unit by how plausible its own dose was, so among the units it kept the conditional density is cut off on part of the dose range.
      i The weight would need the cut-off densities, which the trim does not estimate. Build overlap weights from the untrimmed dose model: they already give units with little overlap little weight.

# truncated, calibrated, and score-trimmed inputs are refused for a dose

    Code
      expr
    Condition <propensity_modified_continuous_error>
      Error in `wt_dose_overlap()`:
      ! Weights for a continuous exposure cannot be built from truncated propensity scores.
      x A continuous exposure has no propensity score, so the values `ps_trunc()` truncated were conditional means rather than probabilities.
      i Pass `wt_dose_overlap()` the untrimmed dose model: the model itself, or its fitted means with `.sigma`.

---

    Code
      expr
    Condition <propensity_modified_continuous_error>
      Error in `wt_dose_overlap()`:
      ! Weights for a continuous exposure cannot be built from trimmed propensity scores.
      x A continuous exposure has no propensity score, so the values `ps_trim()` trimmed were conditional means rather than probabilities.
      i Pass `wt_dose_overlap()` the untrimmed dose model: the model itself, or its fitted means with `.sigma`.

---

    Code
      expr
    Condition <propensity_modified_continuous_error>
      Error in `wt_dose_overlap()`:
      ! Weights for a continuous exposure cannot be built from calibrated propensity scores.
      x A continuous exposure has no propensity score, so the values `ps_calibrate()` calibrated were conditional means rather than probabilities.
      i Pass `wt_dose_overlap()` the untrimmed dose model: the model itself, or its fitted means with `.sigma`.

# an exposure and fitted means that no unit has together are refused

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `wt_dose_overlap()`:
      ! Overlap weights for a continuous exposure need at least one unit with an exposure and a fitted mean.
      x The fitted means are missing for all 500 units.
      i Check the exposure and the dose model, or the fitted means passed as `.propensity`.

---

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `wt_dose_overlap()`:
      ! Overlap weights for a continuous exposure need at least one unit with an exposure and a fitted mean.
      x The exposure is missing for all 500 units.
      i Check the exposure and the dose model, or the fitted means passed as `.propensity`.

# an exposure that does not vary is refused under the marginal numerator

    Code
      expr
    Condition <propensity_density_error>
      Error in `wt_dose_overlap()`:
      ! `numerator` = "marginal" cannot be used with an exposure that does not vary.
      x Every exposure with a fitted conditional mean is 2, so the marginal density has a scale of zero.
      i The marginal density is read at the mean and scale of `.exposure`. Check that it is the continuous exposure you meant to weight.

---

    Code
      expr
    Condition <propensity_density_error>
      Error in `wt_dose_overlap()`:
      ! `numerator` = "marginal" cannot be used with an exposure that does not vary.
      x Every exposure with a fitted conditional mean is 2, so the marginal density has a scale of zero.
      i The marginal density is read at the mean and scale of `.exposure`. Check that it is the continuous exposure you meant to weight.

---

    Code
      expr
    Condition <propensity_density_error>
      Error in `wt_dose_overlap()`:
      ! `numerator` = "marginal" cannot be used with an exposure that does not vary.
      x Every exposure with a fitted conditional mean is 2, so the marginal density has a scale of zero.
      i The marginal density is read at the mean and scale of `.exposure`. Check that it is the continuous exposure you meant to weight.

---

    Code
      expr
    Condition <propensity_density_error>
      Error in `wt_dose_overlap()`:
      ! `numerator` = "marginal" cannot be used with an exposure that does not vary.
      x Every exposure with a fitted conditional mean is 2, so the marginal density has a scale of zero.
      i The marginal density is read at the mean and scale of `.exposure`. Check that it is the continuous exposure you meant to weight.

# one unit with an exposure and a fitted mean is refused for its missing fitted means

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `wt_dose_overlap()`:
      ! The overlap tilt needs more than one unit with an exposure and a fitted mean.
      x Only unit 3 has both: the fitted means are missing for the other 499 units with an exposure.
      i Check the dose model, or the fitted means passed as `.propensity`.

# the existing refusals of a continuous exposure reach wt_dose_overlap()

    Code
      expr
    Condition <propensity_density_error>
      Error in `wt_dose_overlap()`:
      ! The conditional density is zero where the weight would divide by it.
      x It is zero at 40 observations: 15, 22, 25, 37, 57, 76, 93, 100, 102, 115, 145, 155, 161, 183, 206, 211, 215, 232, ..., 456, and 458.
      i It failed at standardized residuals from -2.65 to 3.13.
      i A weight built from a conditional density of zero is infinite. Use a family with heavier tails, such as `dens_t()` or `dens_kernel()`.

