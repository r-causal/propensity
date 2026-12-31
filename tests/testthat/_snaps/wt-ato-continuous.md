# overlap weights for a dose record the dose range they were built on

    Code
      print(meta)
    Output
      density:    normal
      numerator:  marginal
      sigma:      pooled
      dose range: -3.65 to 3.91 (alpha = 0.01), 10 units outside

# a dose range of every dose is recorded and printed as such

    Code
      print(meta)
    Output
      density:    normal
      numerator:  marginal
      sigma:      pooled
      dose range: every dose (alpha = 0)

# wt_ato() reports the dose range and the effective sample size

    Code
      w <- wt_ato(dat$mu, dat$a, exposure_type = "continuous")
    Message
      Overlap weights for doses from -3.65 to 3.91, the 0.01 and 0.99 quantiles of `.exposure`.
      i 10 units outside that range have a weight of 0.
      i The 490 units inside it have an effective sample size of 384.
      i `alpha` was not supplied and defaulted to 0.01. It is part of the estimand, so report it.

---

    Code
      w <- wt_ato(dat$mu, dat$a, exposure_type = "continuous", alpha = 0.05)
    Message
      Overlap weights for doses from -2.41 to 3, the 0.05 and 0.95 quantiles of `.exposure`.
      i 50 units outside that range have a weight of 0.
      i The 450 units inside it have an effective sample size of 386.

---

    Code
      w <- wt_ato(dat$mu, dat$a, exposure_type = "continuous", alpha = 0)
    Message
      Overlap weights for every dose of `.exposure`, with no trimming.
      i The 500 units have an effective sample size of 370.

