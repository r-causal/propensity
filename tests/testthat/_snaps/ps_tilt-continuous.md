# ps_tilt() reports the dose range of the ato tilt

    Code
      tilt <- ps_tilt(dat$mu, "ato", .exposure = dat$a)
    Message
      i Treating `.exposure` as continuous
      Overlap tilt for doses from -3.45 to 3.47, the 0.01 and 0.99 quantiles of `.exposure`.
      i `alpha` was not supplied and defaulted to 0.01. It is part of the estimand, so report it.

---

    Code
      tilt <- ps_tilt(dat$mu, "ato", .exposure = dat$a, alpha = 0)
    Message
      i Treating `.exposure` as continuous
      Overlap tilt for every dose of `.exposure`, with no trimming.

# an exposure that is binary or categorical is refused with a numeric score

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `ps_tilt()`:
      ! `.exposure` applies only to the tilts of a continuous exposure.
      x `.exposure` is binary, and the binary and categorical tilts read no exposure.
      i Leave `.exposure` unset to tilt propensity scores. For a dose with few distinct values, set `exposure_type = "continuous"`.

# exposure_type = 'continuous' needs an exposure

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `ps_tilt()`:
      ! `exposure_type` = "continuous" needs `.exposure`.
      x No exposure was supplied.
      i The tilts of a continuous exposure read the exposure for the marginal density and the dose range. Pass it as `.exposure`, or pass the model of its conditional mean as `.propensity`.

# a dose with few distinct values is refused under auto and accepted when named

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `ps_tilt()`:
      ! `.exposure` applies only to the tilts of a continuous exposure.
      x `.exposure` is categorical, and the binary and categorical tilts read no exposure.
      i Leave `.exposure` unset to tilt propensity scores. For a dose with few distinct values, set `exposure_type = "continuous"`.

# .at is refused for every tilt but dose_overlap, and must be one finite number

    Code
      expr
    Condition <propensity_tilt_at_error>
      Error in `ps_tilt()`:
      ! `.at` applies only to the "dose_overlap" tilt.
      x The "ato" tilt is a function of the covariates alone, the same at every dose.
      i Leave `.at` unset.

---

    Code
      expr
    Condition <propensity_tilt_at_error>
      Error in `ps_tilt()`:
      ! `.at` must be a single finite number.
      x It has length 2.
      i `.at` is the dose at which the tilt is read for every unit. For several doses, call `ps_tilt()` once for each.

# the tilts that need levels are refused for a dose, and dose_overlap for levels

    Code
      expr
    Condition <propensity_unknown_estimand_error>
      Error in `ps_tilt()`:
      ! For a continuous exposure, `estimand` must be one of "ate", "ato", and "dose_overlap".
      x The "att" tilt is defined for a binary or categorical exposure, and `.exposure` is continuous.

---

    Code
      expr
    Condition <propensity_unknown_estimand_error>
      Error in `ps_tilt()`:
      ! The "dose_overlap" tilt is defined for a continuous exposure.
      x `.propensity` holds propensity scores of a binary or categorical exposure.
      i For a continuous exposure, pass a model of its conditional mean, or the fitted means with the exposure as `.exposure`.

# alpha is refused for the tilts that read no dose range

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error in `ps_tilt()`:
      ! `alpha` applies only to the "ato" tilt.
      x The "dose_overlap" tilt reads no dose range.
      i Leave `alpha` at its default.

# the ato tilt refuses what wt_ato() refuses

    Code
      expr
    Condition <propensity_tilt_kernel_error>
      Error in `ps_tilt()`:
      ! Overlap weights for a continuous exposure do not support a kernel density.
      x The tilt integrates the conditional density over the whole dose range, far beyond the residuals a kernel estimate is fit on.
      i Use a parametric family such as `dens_normal()` or `dens_t()`, or `wt_dose_overlap()`, which reads the density at observed doses only.

---

    Code
      expr
    Condition <propensity_numerator_error>
      Error in `ps_tilt()`:
      ! Overlap weights for a continuous exposure do not yet support `numerator` = "integrated".
      x The tilt integral reads the marginal density in the family of the conditional one, at the mean and scale of the exposure.
      i Use `numerator` = "marginal", the default.

---

    Code
      expr
    Condition <propensity_tilt_divergent_error>
      Error in `ps_tilt()`:
      ! The overlap tilt does not exist without trimming for this exposure.
      x The marginal variance of the exposure is 8.97, which is at least twice the conditional variance 0.163.
      i With `alpha = 0` the tilt integrates over every dose, and that integral is finite only while the marginal variance stays below twice the conditional one. The dose model explains 98% of the exposure's variance; the limit is 50%.
      i Use `alpha` greater than 0, such as the default 0.01. The trimming level is part of the estimand.

# an exposure that does not vary is refused by every continuous tilt

    Code
      expr
    Condition <propensity_density_error>
      Error in `ps_tilt()`:
      ! `numerator` = "marginal" cannot be used with an exposure that does not vary.
      x Every exposure with a fitted conditional mean is 1, so the marginal density has a scale of zero.
      i The marginal density is read at the mean and scale of `.exposure`. Check that it is the continuous exposure you meant to weight.

---

    Code
      expr
    Condition <propensity_density_error>
      Error in `ps_tilt()`:
      ! `numerator` = "marginal" cannot be used with an exposure that does not vary.
      x Every exposure with a fitted conditional mean is 1, so the marginal density has a scale of zero.
      i The marginal density is read at the mean and scale of `.exposure`. Check that it is the continuous exposure you meant to weight.

# wt_ato() names an exposure that does not vary when alpha = 0

    Code
      expr
    Condition <propensity_density_error>
      Error in `wt_ato()`:
      ! `numerator` = "marginal" cannot be used with an exposure that does not vary.
      x Every exposure with a fitted conditional mean is 1, so the marginal density has a scale of zero.
      i The marginal density is read at the mean and scale of `.exposure`. Check that it is the continuous exposure you meant to weight.

# a focal level is refused for a continuous tilt

    Code
      expr
    Condition <propensity_tilt_focal_error>
      Error in `ps_tilt()`:
      ! `.focal_level` applies to the "att" and "atu" tilts of a categorical propensity score matrix.
      x A continuous exposure has no levels, so no continuous tilt takes one.

# the continuous arguments are refused for a binary or categorical tilt

    Code
      expr
    Condition <propensity_sigma_error>
      Error in `ps_tilt()`:
      ! `.sigma` applies only to the tilts of a continuous exposure.
      x `.propensity` holds the propensity scores of a binary exposure.
      i `.sigma` spreads the conditional density of a dose. Leave it unset for a binary exposure.

---

    Code
      expr
    Condition <propensity_density_error>
      Error in `ps_tilt()`:
      ! `.density` applies only to the tilts of a continuous exposure.
      x `.propensity` holds the propensity scores of a binary exposure.
      i `.density` chooses the family of the conditional density of a dose. Leave it unset for a binary exposure.

---

    Code
      expr
    Condition <propensity_numerator_error>
      Error in `ps_tilt()`:
      ! `numerator` = "integrated" applies only to the tilts of a continuous exposure.
      x `.propensity` holds the propensity scores of a binary exposure.
      i An integrated numerator averages the conditional density of a dose. Leave `numerator` unset for a binary exposure.

---

    Code
      expr
    Condition <propensity_tilt_alpha_error>
      Error in `ps_tilt()`:
      ! `alpha` applies only to the "ato" tilt of a continuous exposure.
      x `.propensity` holds the propensity scores of a binary exposure.
      i The tilts of a binary exposure use no dose range. Leave `alpha` at its default.

---

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `ps_tilt()`:
      ! `.exposure` applies only to the tilts of a continuous exposure.
      x `.propensity` holds the propensity scores of a categorical exposure, and the binary and categorical tilts read no exposure.
      i For a continuous exposure, pass a model of its conditional mean, or the fitted means with the exposure as `.exposure`.

# a binomial fit reads no exposure and takes no continuous route

    Code
      expr
    Condition <propensity_tilt_exposure_error>
      Error in `ps_tilt()`:
      ! `exposure_type` = "continuous" applies only to the tilts of a continuous exposure.
      x `.propensity` holds the propensity scores of a binary exposure, and the binary and categorical tilts read no exposure.
      i For a continuous exposure, pass a model of its conditional mean, or the fitted means with the exposure as `.exposure`.

