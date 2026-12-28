# a common range trim refuses a group whose units all have sampling weight zero

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `ps_trim()`:
      ! For `method = 'cr'`, every exposure group must hold a unit with a positive sampling weight.
      x Every focal unit with an observed score has a sampling weight of zero.
      i A unit of sampling weight zero stands for no one, so the focal group holds no unit to read its bound off. Check the sampling weights, or bound the scores with `method = 'ps'`.

# a preference score trim refuses a group whose units all have sampling weight zero

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `ps_trim()`:
      ! For `method = 'pref'`, every exposure group must hold a unit with a positive sampling weight.
      x Every focal unit has a sampling weight of zero.
      i A unit of sampling weight zero stands for no one, so the proportion exposed in the population is 0, and every preference score is 1 whatever the propensity score, so the bounds cannot tell the units apart. Check the sampling weights, or bound the scores with `method = 'ps'`.

# a dose trim refuses a kernel density with sampling weights

    Code
      expr
    Condition <propensity_sampling_weights_density_error>
      Error in `ps_trim()`:
      ! `.sampling_weights` cannot be used with a kernel density.
      x A kernel density is fit to the residuals of the sample, and is not yet estimated in the population the sampling weights describe.
      i Use a parametric family such as `dens_normal()`, `dens_t()`, or `dens_laplace()`, or leave `.sampling_weights` unset.

# a trimmed model may be fit without case weights or with proportional ones

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `ps_trim()`:
      ! The propensity score model must be fit with `.sampling_weights` as its case weights, or without case weights.
      x It was fit with `weights` that are not proportional to `.sampling_weights`, so its scores describe another population.
      i Refit the model with `weights` set to the sampling weights.

# invalid sampling weights are refused by the trim

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `ps_trim()`:
      ! `.sampling_weights` must hold one value per unit.
      x It has 399 values, and the propensity scores have 400 units.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `ps_trim()`:
      ! `.sampling_weights` must not all be zero.
      x Every unit with an observed propensity score has a sampling weight of zero, so the trim would describe no population.

# weights from a trim read with sampling weights must be built with them

    Code
      expr
    Condition <propensity_sampling_weights_trim_error>
      Error in `wt_ate()`:
      ! These propensity scores were trimmed with sampling weights, so `.sampling_weights` must be supplied.
      x The trim with method "adaptive" set its cutoffs with `.sampling_weights`, and none are supplied here.
      i The trim describes the population the sampling weights stand for, and weights built without them would describe the sample. Pass the same sampling weights to `.sampling_weights`.

---

    Code
      expr
    Condition <propensity_sampling_weights_trim_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must be the sampling weights these propensity scores were trimmed with.
      x They are not a constant multiple of the sampling weights the trim with method "adaptive" used, so they describe another population.
      i Pass the same sampling weights to `ps_trim()`, `ps_refit()`, and the weight function.

# weights with sampling weights need a trim read with them

    Code
      expr
    Condition <propensity_sampling_weights_trim_error>
      Error in `wt_ate()`:
      ! These propensity scores were trimmed without sampling weights, so `.sampling_weights` cannot be used with them.
      x The trim with method "pctl" set its cutoffs in the unweighted sample, and weights built with `.sampling_weights` would describe the population the sampling weights stand for.
      i Trim with the sampling weights as well, passing them to `ps_trim()` and `ps_refit()`, or leave `.sampling_weights` unset to describe the sample.

# a dose trim holds the weights to the sampling weights it was read with

    Code
      expr
    Condition <propensity_sampling_weights_trim_error>
      Error in `wt_ate()`:
      ! These propensity scores were trimmed without sampling weights, so `.sampling_weights` cannot be used with them.
      x The trim with method "density" set its cutoffs in the unweighted sample, and weights built with `.sampling_weights` would describe the population the sampling weights stand for.
      i Trim with the sampling weights as well, passing them to `ps_trim()` and `ps_refit()`, or leave `.sampling_weights` unset to describe the sample.

# a refit holds its sampling weights to the trim's

    Code
      expr
    Condition <propensity_sampling_weights_trim_error>
      Error in `ps_refit()`:
      ! These propensity scores were trimmed with sampling weights, so `.sampling_weights` must be supplied.
      x The trim with method "adaptive" set its cutoffs with `.sampling_weights`, and none are supplied here.
      i The trim describes the population the sampling weights stand for, and a refit made without them would describe the sample. Pass the same sampling weights to `.sampling_weights`.

---

    Code
      expr
    Condition <propensity_sampling_weights_trim_error>
      Error in `ps_refit()`:
      ! These propensity scores were trimmed with sampling weights, so `.sampling_weights` must be supplied.
      x The trim with method "density" set its cutoffs with `.sampling_weights`, and none are supplied here.
      i The trim describes the population the sampling weights stand for, and a refit made without them would describe the sample. Pass the same sampling weights to `.sampling_weights`.

# ps_trunc() refuses sampling weights on every route

    Code
      expr
    Condition <propensity_sampling_weights_unsupported_error>
      Error in `ps_trunc()`:
      ! `ps_trunc()` does not take `.sampling_weights`.
      x Truncation reads its bounds from the sample or takes them as given, so sampling weights would not change them.
      i Truncate without them, and pass the sampling weights to the weight function the truncated scores are given to.

# truncating a trim read with sampling weights keeps their record

    Code
      expr
    Condition <propensity_sampling_weights_trim_error>
      Error in `wt_ate()`:
      ! These propensity scores were trimmed with sampling weights, so `.sampling_weights` must be supplied.
      x The trim with method "adaptive" set its cutoffs with `.sampling_weights`, and none are supplied here.
      i The trim describes the population the sampling weights stand for, and weights built without them would describe the sample. Pass the same sampling weights to `.sampling_weights`.

# scores trimmed with sampling weights and then modified are not trimmed again

    Code
      expr
    Condition <propensity_sampling_weights_trim_error>
      Error in `ps_trim()`:
      ! `.propensity` was already trimmed with sampling weights, so it cannot be trimmed again.
      x The trim with method "adaptive" set its cutoffs with `.sampling_weights`, and a second trim would replace its record.
      i Trim the original propensity scores once, with the rule and the sampling weights you want, and truncate or calibrate the trimmed scores afterwards.

