# the integral refuses a kernel density

    Code
      expr
    Condition <propensity_tilt_kernel_error>
      Error:
      ! Overlap weights for a continuous exposure do not support a kernel density.
      x The tilt integrates the conditional density over the whole dose range, far beyond the residuals a kernel estimate is fit on.
      i Use a parametric family such as `dens_normal()` or `dens_t()`, or `wt_dose_overlap()`, which reads the density at observed doses only.

# a marginal density of zero over the whole range is refused

    Code
      expr
    Condition <propensity_tilt_support_error>
      Error:
      ! The overlap tilt is infinite.
      x The marginal density of the exposure is zero over the whole dose range, from -2 to 2.
      i The tilt divides by an integral of the squared marginal density over the range, which is zero. The marginal density is read in the same family as the conditional one, at the mean and standard deviation of the exposure. Use a family whose support covers the observed doses.

# a conditional density that covers the range for no unit is refused

    Code
      expr
    Condition <propensity_tilt_support_error>
      Error:
      ! The overlap tilt is zero for every unit.
      x No unit has a positive conditional density over the whole dose range, from -1 to 1.
      i A unit whose conditional density is zero at some dose in the range has no chance of that dose, and its tilt is zero. Use a family with heavier tails, or a larger `alpha` to narrow the range.

# a density function with a mild kink converges with a warning

    Code
      out <- tilt_log_integral(mu, 1, spec, 0, 1.3, c(-3, 3))
    Condition <propensity_tilt_accuracy_warning>
      Warning:
      The overlap tilt integral is accurate only to about 9.5e-07 in the log for 5 units.
      i The integral is refined until the log of each unit's integral changes by at most 1e-9. For a density written as a function, a remaining change of up to 1e-4 is accepted.
      i A density with a kink converges slowly. A smooth density gives the tilt to full precision.

# a density function that does not converge to 1e-4 is refused

    Code
      expr
    Condition <propensity_tilt_quadrature_error>
      Error:
      ! The overlap tilt integral did not converge.
      x The log of the integral changed by up to 0.0013 for 5 units between the last two levels of the quadrature.
      i The integral is refined to 410 nodes, until the log of every unit's integral changes by at most 1e-9.
      i A density with a kink or a jump converges slowly. Use a smooth density, or a built-in family such as `dens_laplace()`, whose integral is computed exactly.

# the remedy for a t family that has not converged is not another t family

    Code
      expr
    Condition <propensity_tilt_quadrature_error>
      Error:
      ! The overlap tilt integral did not converge.
      x The log of the integral changed by up to 0.001 for 1 unit between the last two levels of the quadrature.
      i The integral is refined to 410 nodes, until the log of every unit's integral changes by at most 1e-9.
      i The conditional density is so much narrower than the dose range that the integral lies in a layer too thin for the quadrature. A t density with fewer degrees of freedom has heavier tails, which widen it.

# a built-in family that has not converged at the last level is refused

    Code
      expr
    Condition <propensity_tilt_quadrature_error>
      Error in `normal_log_i()`:
      ! The overlap tilt integral did not converge.
      x The log of the integral changed by up to 3e-08 for 7 units between the last two levels of the quadrature.
      i The integral is refined to 410 nodes, until the log of every unit's integral changes by at most 1e-9.
      i The conditional density is so much narrower than the dose range that the integral lies in a layer too thin for the quadrature. A family with heavier tails, such as `dens_t()`, widens it.

# alpha = 0 is refused for the normal family past the 50% limit

    Code
      expr
    Condition <propensity_tilt_divergent_error>
      Error:
      ! The overlap tilt does not exist without trimming for this exposure.
      x The marginal variance of the exposure is 4.24, which is at least twice the conditional variance 1.
      i With `alpha = 0` the tilt integrates over every dose, and that integral is finite only while the marginal variance stays below twice the conditional one. The dose model explains 76% of the exposure's variance; the limit is 50%.
      i Use `alpha` greater than 0, such as the default 0.01. The trimming level is part of the estimand.

# alpha = 0 is refused for the normal family when any unit's scale is past the limit

    Code
      expr
    Condition <propensity_tilt_divergent_error>
      Error:
      ! The overlap tilt does not exist without trimming for this exposure.
      x The marginal variance of the exposure is 2.76, which is at least twice the smallest conditional variance 0.81.
      i With `alpha = 0` the tilt integrates over every dose, and that integral is finite only while the marginal variance stays below twice every unit's conditional variance.
      i Use `alpha` greater than 0, such as the default 0.01. The trimming level is part of the estimand.

---

    Code
      expr
    Condition <propensity_tilt_divergent_error>
      Error:
      ! The overlap tilt does not exist without trimming for this exposure.
      x The marginal scale of the exposure is 2, which is at least twice the smallest conditional scale 0.9.
      i With `alpha = 0` the tilt integrates over every dose, and under the Laplace family that integral is finite only while the marginal scale stays below twice every unit's conditional scale.
      i Use `alpha` greater than 0, such as the default 0.01. The trimming level is part of the estimand.

# alpha = 0 is refused for Laplace when the marginal scale is twice the conditional one

    Code
      expr
    Condition <propensity_tilt_divergent_error>
      Error:
      ! The overlap tilt does not exist without trimming for this exposure.
      x The marginal scale of the exposure is 2.5, which is at least twice the conditional scale 1.
      i With `alpha = 0` the tilt integrates over every dose, and under the Laplace family that integral is finite only while the marginal scale stays below twice the conditional one.
      i Use `alpha` greater than 0, such as the default 0.01. The trimming level is part of the estimand.

# alpha = 0 is refused for a density function and for the integrated numerator

    Code
      expr
    Condition <propensity_tilt_divergent_error>
      Error:
      ! The overlap tilt does not exist without trimming for this exposure.
      x The package cannot tell whether the integral over every dose is finite for a density written as a function.
      i With `alpha = 0` the tilt integrates over every dose. Whether that integral is finite depends on the tails of the density, which the package can read only for the normal, t, and Laplace families.
      i Use `alpha` greater than 0, such as the default 0.01. The trimming level is part of the estimand.

---

    Code
      expr
    Condition <propensity_tilt_divergent_error>
      Error:
      ! The overlap tilt does not exist without trimming for this exposure.
      x With `numerator` = "integrated" the package cannot tell whether the integral over every dose is finite.
      i The integrated marginal density is an average of the conditional densities. For the normal, t, and Laplace families that makes the integral finite in every sample, whether or not it is finite in the population. A density that is zero on part of the line can make it infinite.
      i Use `alpha` greater than 0, such as the default 0.01. The trimming level is part of the estimand.

# tilt_dose_range() refuses a range of zero width

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error:
      ! The dose range for the overlap tilt has no width.
      x The 0.01 and 0.99 quantiles of the exposure are both 1.
      i The exposure has too few distinct values between its `alpha` and `1 - alpha` quantiles. Use a smaller `alpha`, or check that the exposure is continuous.

# alpha must be a single number in [0, 0.5)

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error:
      ! `alpha` must be a single number at least 0 and less than 0.5.
      x It is 0.5.
      i The dose range runs from the `alpha` to the `1 - alpha` quantile of the exposure, so `alpha` is a proportion below one half. Use 0 for no trimming.

---

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error:
      ! `alpha` must be a single number at least 0 and less than 0.5.
      x It has class <character>.
      i The dose range runs from the `alpha` to the `1 - alpha` quantile of the exposure, so `alpha` is a proportion below one half. Use 0 for no trimming.

---

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error:
      ! `alpha` must be a single number at least 0 and less than 0.5.
      x It has length 2.
      i The dose range runs from the `alpha` to the `1 - alpha` quantile of the exposure, so `alpha` is a proportion below one half. Use 0 for no trimming.

# alpha other than the default is refused for an exposure that is not continuous

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error:
      ! `alpha` applies only to a continuous exposure.
      x It is 0.05, and the exposure is categorical.
      i Overlap weights for a binary or categorical exposure use no dose range. Leave `alpha` at its default.

# tilt_dose_range() refuses an exposure missing for every unit

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error:
      ! The overlap tilt needs at least one unit with an exposure.
      x The exposure is missing for all 5 units.
      i The dose range is read from the observed doses. Check that the exposure was supplied and that its values are not all missing.

