# assigning weights truncated at another bound is refused

    Code
      target[1:3] <- value[1:3]
    Condition
      Error in `vec_cast.psw.psw()`:
      ! Can't convert <psw{estimand = unknown}> to <psw{estimand = unknown}>.
      different weight truncation bounds
      Assign `vec_data()` of the value to keep the target's record, or rebuild the weights from one modification.

# assigning weights from another calibration is refused

    Code
      target[1:3] <- value[1:3]
    Condition
      Error in `vec_cast.psw.psw()`:
      ! Can't convert <psw{estimand = ate; calibrated}> to <psw{estimand = ate; calibrated}>.
      different calibration parameters
      Assign `vec_data()` of the value to keep the target's record, or rebuild the weights from one modification.

