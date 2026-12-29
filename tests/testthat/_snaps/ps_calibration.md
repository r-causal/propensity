# errors for non-numeric ps

    Code
      expr
    Condition <propensity_type_error>
      Error in `ps_calibrate()`:
      ! `.propensity` must be a numeric vector.
      x It is <character>, which holds no score to read.
      i Pass the propensity scores as numbers between 0 and 1.

# errors for out-of-range ps

    Code
      expr
    Condition <propensity_range_error>
      Error in `ps_calibrate()`:
      ! `.propensity` values must be between 0 and 1.

---

    Code
      expr
    Condition <propensity_range_error>
      Error in `ps_calibrate()`:
      ! `.propensity` values must be between 0 and 1.

# errors when ps and .exposure have different lengths

    Code
      expr
    Condition <propensity_length_error>
      Error in `ps_calibrate()`:
      ! Propensity score vector `.propensity` must be the same length as `.exposure`.

# error handling for ambiguous treatment coding

    Code
      expr
    Condition <propensity_binary_transform_error>
      Error in `ps_calibrate()`:
      ! Can't recode `.exposure` as a 0/1 binary variable.
      x It does not have exactly two levels.
      i Name the focal level with `.focal_level`, or the reference level with `.reference_level`.

# errors when trying to calibrate already calibrated ps

    Code
      expr
    Condition <propensity_already_calibrated_error>
      Error in `ps_calibrate()`:
      ! `.propensity` is already calibrated.
      i Calibrate the original propensity scores instead.

# method parameter validation works

    Code
      expr
    Condition <rlang_error>
      Error in `ps_calibrate()`:
      ! `method` must be one of "logistic" or "isoreg", not "invalid".

# combining a ps_calib with an integer keeps the calibrated scores

    Code
      out <- vec_c(cal, 1L)
    Condition <propensity_class_downgrade_warning>
      Warning in `vec_ptype2.ps_calib.integer()`:
      Converting ps_calib to numeric.
      i Class-specific attributes and metadata have been dropped.
      i Use explicit casting to numeric to avoid this warning.

# combining an integer with a ps_calib keeps the calibrated scores

    Code
      out <- vec_c(1L, cal)
    Condition <propensity_class_downgrade_warning>
      Warning in `vec_ptype2.integer.ps_calib()`:
      Converting ps_calib to numeric.
      i Class-specific attributes and metadata have been dropped.
      i Use explicit casting to numeric to avoid this warning.

# the fallback message is recorded

    Code
      calibrated <- ps_calibrate(fixture$ps, fixture$exposure, smooth = TRUE)
    Message
      i 4 distinct propensity scores are too few to place the knots of a spline, so calibration falls back to logistic regression without one.

# ps_calibrate reports a matrix of propensity scores informatively

    Code
      expr
    Condition <propensity_type_error>
      Error in `ps_calibrate()`:
      ! `.propensity` must be a numeric vector.
      x It is <matrix> with 2 dimensions.
      i Calibration reads one propensity score per observation. Calibrating a categorical exposure's matrix of scores is not supported yet.

# ps_calibrate() names the class of a fit it has no reading for

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_calibrate()`:
      ! No method for objects of class lm.

# ps_calibrate() reports a multinomial fit of too many levels

    Code
      expr
    Condition <propensity_model_family_error>
      Error in `ps_calibrate()`:
      ! Calibration reads one propensity score for each unit.
      x `.propensity` was fit to 3 levels ("a", "b", and "c"), so it fits one probability for each level rather than one for each unit.
      i Calibrating a categorical exposure is not supported yet.

# ps_calibrate() names the exposure it was not given

    Code
      expr
    Condition <propensity_missing_arg_error>
      Error in `ps_calibrate()`:
      ! `.exposure` must be supplied.
      i Calibration reads the propensity scores against the exposure they are the probability of.

