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

# a continuous exposure refuses sampling weights for now

    Code
      expr
    Condition <propensity_sampling_weights_unsupported_error>
      Error in `wt_ate()`:
      ! `.sampling_weights` cannot be used with a continuous exposure.
      x The conditional and marginal densities a continuous exposure's weights are a ratio of are not yet estimated in the sampling-weighted population.
      i Supply sampling weights for a binary or categorical exposure, or leave `.sampling_weights` unset.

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

