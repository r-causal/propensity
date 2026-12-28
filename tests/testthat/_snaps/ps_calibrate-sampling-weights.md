# ps_calibrate() refuses sampling weights on every route

    Code
      expr
    Condition <propensity_sampling_weights_unsupported_error>
      Error in `ps_calibrate()`:
      ! `ps_calibrate()` does not take `.sampling_weights`.
      x The calibration is fit in the sample, so sampling weights would not change it.
      i Calibrate without them, and pass the sampling weights to the weight function the calibrated scores are given to.

---

    Code
      expr
    Condition <rlib_error_dots_nonempty>
      Error in `ps_calibrate()`:
      ! `...` must be empty.
      x Problematic argument:
      * foo = 1

