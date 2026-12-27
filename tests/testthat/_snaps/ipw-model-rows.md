# the row refusals read as they are written

    Code
      ipw(ps_mod, lm(y ~ z, data = shuffled, weights = w))
    Condition
      Error in `ipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 400 observations, but "z" differs between them in 198 of those rows.
      x "z" takes more than one value in `outcome_mod` on rows where it takes one value in `wt_mod`.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      ipw(ps_mod, lm(y ~ z, data = transform(dat, z = z + 1), weights = w))
    Condition
      Error in `ipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 400 observations, but "z" differs between them in 400 of those rows.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      ipw(ps_mod, lm(y ~ z + x1, data = covariate_shuffled, weights = w))
    Condition
      Error in `ipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 400 observations, but "x1" differs between them in 400 of those rows.
      i The two fits must hold the same units in the same order. The usual causes are rows sorted differently or a different sample of the same size. Another is a variable recoded in one fit in a way that is not one to one.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      ipw(ps_mod, outcome_mod, .data = shuffled_data)
    Condition
      Error in `ipw()`:
      ! `.data` must hold the rows `outcome_mod` was fit to, in the order it was fit to them.
      x In 400 of its 400 rows, the predictions of `outcome_mod` rebuilt from it differ from the fitted values.
      i `.data` rebuilds the designs, the exposure, and the outcome, so rows sorted differently, a different sample of the same size, or a variable recoded since the fit are estimated as though the fits had been made to them.
      i Supply the data frame the outcome model was fit to, or omit `.data`.

---

    Code
      ipw(ps_mod, lm(y ~ z, data = gapped, weights = w), .data = gapped)
    Condition
      Error in `ipw()`:
      ! `outcome_mod` must be fit to every row `wt_mod` was fit to for "mestimation" standard errors.
      x `wt_mod` was fit to 400 observations and `outcome_mod` to 360.
      i A missing outcome is the usual cause: the outcome model drops the row, and the propensity score model, which does not read the outcome, keeps it. Solving the propensity score equations again over the rows with an outcome would estimate another model than the one the weights came from.
      i `se_method = "linearization"`, with `.data` holding every row `wt_mod` was fit to, reads the propensity score model over its own rows.
      i Refit `wt_mod` on the rows `outcome_mod` uses.

---

    Code
      ipw(ps_part, lm(y ~ z, data = more, weights = w), .data = more)
    Condition
      Error in `ipw()`:
      ! `wt_mod` must be fit to every row `outcome_mod` was fit to for "mestimation" standard errors.
      x `wt_mod` was fit to 400 observations and `outcome_mod` to 600.
      i Weights predicted from `wt_mod` for rows it was not fit to are the usual cause. Solving the propensity score equations over every row the outcome model was fit to would estimate another model than the one the weights came from.
      i Refit `wt_mod` on the rows `outcome_mod` uses.

