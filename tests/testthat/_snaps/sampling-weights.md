# sampling weights are validated

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must not be missing.
      x 1 value is missing, at position 2.
      i Give a unit that should carry no weight a sampling weight of 0.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must not be negative.
      x 1 value is negative, at position 2.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must be finite.
      x 1 value is infinite, at position 2.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must be a numeric vector.
      x It is <character>.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must hold one value per unit.
      x It has 3 values, and the exposure has 4 units.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must not all be zero.
      x Every unit with an observed exposure has a sampling weight of zero, so the weights would describe no population.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must hold one value per unit.
      x It is an array of dimensions 4 x 2, which holds more than one column.

# sampling weights held only by units with no exposure are refused

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must not all be zero.
      x Every unit with an observed exposure has a sampling weight of zero, so the weights would describe no population.

# a model fit with prior weights not proportional to s is refused

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `wt_ate()`:
      ! The propensity score model must be fit with `.sampling_weights` as its case weights, or without case weights.
      x It was fit with `weights` that are not proportional to `.sampling_weights`, so its scores describe another population.
      i Refit the model with `weights` set to the sampling weights.

# a numerator model may be unweighted or weighted by s

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `wt_ate()`:
      ! A model supplied to `stabilize` must be fit with `.sampling_weights` as its case weights, or without case weights.
      x It was fit with `weights` that are not proportional to `.sampling_weights`, so what it estimates is the numerator in another population.
      i Refit the model with `weights` set to the sampling weights, and stabilize on that fit.

# the t scale reads its degenerate case in the sampling weights

    Code
      t_sigma_mle(r, df = 4, weights = c(5, 5, 5, 1, 1))
    Condition
      Error:
      ! The scale of a "t" density cannot be estimated by maximum likelihood from these residuals.
      x 3 of the 5 residuals of the model of the exposure are exactly zero and hold 88% of the sampling weight, and with 4 degrees of freedom that leaves the likelihood no maximum at a positive scale.
      i Use `sigma_method = "rms"`, or supply a spread with `.sigma`.

---

    Code
      t_sigma_mle(c(r, 50), df = 4, weights = c(5, 5, 5, 1, 1, 0))
    Condition
      Error:
      ! The scale of a "t" density cannot be estimated by maximum likelihood from these residuals.
      x 3 of the 5 residuals of the model of the exposure are exactly zero and hold 88% of the sampling weight, and with 4 degrees of freedom that leaves the likelihood no maximum at a positive scale.
      i Use `sigma_method = "rms"`, or supply a spread with `.sigma`.

# a kernel density refuses sampling weights

    Code
      expr
    Condition <propensity_sampling_weights_density_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` cannot be used with a kernel density.
      x A kernel density is fit to the residuals of the sample, and is not yet estimated in the population the sampling weights describe.
      i Use a parametric family such as `dens_normal()`, `dens_t()`, or `dens_laplace()`, or leave `.sampling_weights` unset.

# sampling weights held only by units with no fitted mean are refused

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must not all be zero.
      x Every unit with an observed exposure and a fitted conditional mean has a sampling weight of zero, so the weights would describe no population.

# a spread of zero among the units with positive sampling weight is refused

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! The spread of the conditional density must not be zero among the units with a positive sampling weight.
      x Every unit with a positive sampling weight has a residual of exactly zero, and only 1 unit of sampling weight zero has one.
      i A unit of sampling weight zero takes no part in the spread, and a density of no width leaves every weight undefined. Check the sampling weights, or supply a spread with `.sigma`.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! The spread of the marginal density must not be zero among the units with a positive sampling weight.
      x Every unit with a positive sampling weight has the same exposure, and only 1 unit of sampling weight zero differs from it.
      i A unit of sampling weight zero takes no part in the spread, and a density of no width leaves every weight undefined. Check the sampling weights, or use `stabilize = FALSE`.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! The spread of the numerator model's residuals must not be zero among the units with a positive sampling weight.
      x Every unit with a positive sampling weight has a residual of exactly zero from the model supplied to `stabilize`, and only 1 unit of sampling weight zero has one.
      i A unit of sampling weight zero takes no part in the spread, and a density of no width leaves every weight undefined. Check the sampling weights, or stabilize on a model that does not reproduce the exposure.

# a numerator model with no residual at a positive sampling weight is refused

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` must not all be zero.
      x Every unit with a residual from the model supplied to `stabilize` has a sampling weight of zero, so the spread of its residuals would describe no population.
      i A model fit under `na.action = na.exclude` has no residual at the rows it dropped. Fit the numerator model on rows that hold sampling weight.

# a robust dose model reading its weights as inverse variances is refused

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `wt_ate()`:
      ! A <rlm> propensity score model fit with `.sampling_weights` must read them as case weights.
      x It was fit with `weights` under `wt.method = "inv.var"`, which reads them as inverse variances rather than as case weights.
      i Refit the model with `wt.method = "case"`.

# a robust numerator model reading its weights as inverse variances is refused

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `wt_ate()`:
      ! A <rlm> model supplied to `stabilize` and fit with `.sampling_weights` must read them as case weights.
      x It was fit with `weights` under `wt.method = "inv.var"`, which reads them as inverse variances rather than as case weights.
      i Refit the model with `wt.method = "case"`.

# a robust fit whose weight reading cannot be read off its call is refused

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `wt_ate()`:
      ! A <rlm> propensity score model fit with `.sampling_weights` must read them as case weights.
      x It was fit with `weights` under a `wt.method` that cannot be read off its call.
      i Refit the model with `wt.method = "case"`.

# weight truncation refuses sampling-weighted weights

    Code
      expr
    Condition <propensity_sampling_weights_unsupported_error>
      Error in `wt_trunc()`:
      ! `.weights` must not carry sampling weights.
      x The weights are the balancing weights times the sampling weights, and bounding that product differs from bounding the balancing weights alone.
      i Truncate weights built without `.sampling_weights`, and multiply the result by the sampling weights yourself if that is the truncation you want.

---

    Code
      expr
    Condition <propensity_sampling_weights_unsupported_error>
      Error in `wt_trunc_sensitivity()`:
      ! `.weights` must not carry sampling weights.
      x The weights are the balancing weights times the sampling weights, and bounding that product differs from bounding the balancing weights alone.
      i Truncate weights built without `.sampling_weights`, and multiply the result by the sampling weights yourself if that is the truncation you want.

# joint weights refuse sampling-weighted components

    Code
      expr
    Condition <propensity_sampling_weights_unsupported_error>
      Error in `wt_joint()`:
      ! `wt_joint()` does not support components built with sampling weights.
      x `w_a` carries sampling weights.
      i Each component would be the balancing weights times the sampling weights, so the product would carry the sampling weights once for each component that did.
      i Build both components without `.sampling_weights`.

# the printed type says the weights are sampling-weighted

    Code
      print(w_stab)
    Output
      <psw{estimand = ate; stabilized; sampling-weighted}[2]>
      [1] 1 2

# combining needs every input to agree on the flag

    Code
      out <- c(plain, w)
    Condition <propensity_coercion_warning>
      Warning in `vec_ptype2.psw.psw()`:
      Converting psw to numeric: different sampling weight status
      i Metadata cannot be preserved when combining incompatible objects
      i Use identical objects or explicitly cast to numeric to avoid this warning

