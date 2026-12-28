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
      ! Don't know how to transform `.exposure` to 0/1 binary variable.
      i Specify `.focal_level` and `.reference_level`.

# errors when trying to calibrate already calibrated ps

    Code
      expr
    Condition <propensity_already_calibrated_error>
      Error in `ps_calibrate()`:
      ! `.propensity` is already calibrated. Cannot calibrate already calibrated propensity scores.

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
      Converting ps_calib to numeric
      i Class-specific attributes and metadata have been dropped
      i Use explicit casting to numeric to avoid this warning

# combining an integer with a ps_calib keeps the calibrated scores

    Code
      out <- vec_c(1L, cal)
    Condition <propensity_class_downgrade_warning>
      Warning in `vec_ptype2.integer.ps_calib()`:
      Converting ps_calib to numeric
      i Class-specific attributes and metadata have been dropped
      i Use explicit casting to numeric to avoid this warning

# the fallback message is recorded

    Code
      calibrated <- ps_calibrate(fixture$ps, fixture$exposure, smooth = TRUE)
    Message
      i 4 distinct propensity scores are too few to place the knots of a spline, so calibration falls back to logistic regression without one.

# ps_calibrate reports an array of propensity scores informatively

    Code
      expr
    Condition <propensity_type_error>
      Error in `ps_calibrate()`:
      ! `.propensity` must be a numeric vector or a matrix.
      x It is <array> with 3 dimensions.
      i Calibration reads one propensity score per observation, or a matrix with one column of scores per exposure level.

# ps_calibrate() names the class of a fit it has no reading for

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_calibrate()`:
      ! No method for objects of class lm

# ps_calibrate() refuses a binomial fit made with case weights

    Code
      expr
    Condition <propensity_model_weights_error>
      Error in `ps_calibrate()`:
      ! `ps_calibrate()` does not use the case weights of a fitted model.
      x `.propensity` was fit with `weights` other than 1, and calibration counts every unit once.
      i To calibrate without the weights, pass the fitted values and the exposure instead, as in `ps_calibrate(fitted(fit), .exposure = exposure)`.

# ps_calibrate() refuses a survey-weighted fit and names the design

    Code
      expr
    Condition <propensity_model_weights_error>
      Error in `ps_calibrate()`:
      ! `ps_calibrate()` does not use the case weights of a fitted model.
      x `.propensity` is a `survey::svyglm()` fit, whose survey design weights act as case weights, and calibration counts every unit once.
      i To calibrate without the weights, pass the fitted values and the exposure instead, as in `ps_calibrate(fitted(fit), .exposure = exposure)`.

# ps_calibrate() names the exposure it was not given

    Code
      expr
    Condition <propensity_missing_arg_error>
      Error in `ps_calibrate()`:
      ! `.exposure` must be supplied.
      i Calibration reads the propensity scores against the exposure they are the probability of.

