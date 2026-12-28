# the adaptive refusal counts uncensored weights when units are censored

    Code
      wt_trunc(w)
    Condition
      Error in `wt_trunc()`:
      ! For `method = 'adaptive'`, at least two uncensored weights must be present.
      x 1 uncensored weight is present.

---

    Code
      wt_trunc(w, method = "pctl", upper = 0.9)
    Condition
      Error in `wt_trunc()`:
      ! For `method = 'pctl'`, at least two uncensored weights must be present.
      x 1 uncensored weight is present.

