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

# the count refusals count uncensored weights when units are censored

    Code
      wt_trunc(w, method = "count", upper = 2)
    Condition
      Error in `wt_trunc()`:
      ! For `method = 'count'`, `upper` must leave an uncensored weight below the ones it bounds.
      x `upper` is 2 and 2 uncensored weights are present.

---

    Code
      wt_trunc(w, method = "count", lower = 1, upper = 1)
    Condition
      Error in `wt_trunc()`:
      ! For `method = 'count'`, `lower` and `upper` must leave at least two uncensored weights between them.
      x `lower` is 1, `upper` is 1, and 2 uncensored weights are present.

