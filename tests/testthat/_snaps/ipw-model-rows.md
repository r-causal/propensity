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

# the exposure refusals read as they are written on each route

    Code
      ipw(ps_mod, lm(y ~ a, data = transform(d, a = a - 1), weights = w))
    Condition
      Error in `ipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 200 observations, but "a" differs between them in 200 of those rows.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is a dose transformed in one fit, such as one centered or rescaled.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      ipw(ps_mod, lm(y ~ a, data = d, weights = w), .data = matrix_data)
    Condition
      Error in `ipw()`:
      ! `.data` must supply "a" as the numeric column the models were fit with.
      x `.data` has "a" as a one-column matrix.
      x `wt_mod` and `outcome_mod` recorded "a" as a numeric vector, and the designs rebuilt from `.data` use that coding.
      i Supply "a" as that numeric column, or refit the models on the one-column matrix.

---

    Code
      abort_model_rows_differ("z", 4, pairing$n_differ, is_exposure = TRUE,
      error_class = "propensity_ipw_rows_mismatch_error", problem = pairing$problem)
    Condition
      Error:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x "z" is a list column in `wt_mod`, so its rows hold no values to pair.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      abort_model_rows_differ("z", 4, pairing$n_differ, is_exposure = TRUE,
      error_class = "propensity_ipw_rows_mismatch_error", problem = pairing$problem)
    Condition
      Error:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x "z" is a matrix with 2 columns in `outcome_mod`, so its rows hold no single value to pair.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      abort_model_rows_differ("z", 4, pairing$n_differ, is_exposure = TRUE,
      error_class = "propensity_ipw_rows_mismatch_error", problem = pairing$problem)
    Condition
      Error:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x "z" holds 4 rows in `wt_mod` and 5 in `outcome_mod`.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      abort_model_rows_differ("z", 4, pairing$n_differ, is_exposure = TRUE,
      error_class = "propensity_ipw_rows_mismatch_error", problem = pairing$problem)
    Condition
      Error:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 4 observations, but "z" differs between them in 1 of those rows.
      x "z" is missing in `outcome_mod` on rows where `wt_mod` holds a value.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      abort_model_rows_differ("z", 4, pairing$n_differ, is_exposure = TRUE,
      error_class = "propensity_ipw_rows_mismatch_error", problem = pairing$problem)
    Condition
      Error:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 4 observations, but "z" differs between them in 1 of those rows.
      x "z" is missing in `wt_mod` on rows where `outcome_mod` holds a value.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      abort_model_rows_differ("z", 4, pairing$n_differ, is_exposure = TRUE,
      error_class = "propensity_ipw_rows_mismatch_error", problem = pairing$problem)
    Condition
      Error:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 4 observations, but "z" differs between them in 4 of those rows.
      x "z" is missing in each fit on rows where the other holds a value.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      abort_model_rows_differ("z", 4, pairing$n_differ, is_exposure = TRUE,
      error_class = "propensity_ipw_rows_mismatch_error", problem = pairing$problem)
    Condition
      Error:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 4 observations, but "z" differs between them in 2 of those rows.
      x "z" takes more than one value in `outcome_mod` on rows where it takes one value in `wt_mod`.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      abort_model_rows_differ("z", 4, pairing$n_differ, is_exposure = TRUE,
      error_class = "propensity_ipw_rows_mismatch_error", problem = pairing$problem)
    Condition
      Error:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x Both were fit to 4 observations, but "z" differs between them in 4 of those rows.
      x "z" takes one value in `outcome_mod` on rows where it takes different values in `wt_mod`.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is an exposure recoded in one fit, such as 1 and 2 against 0 and 1, a factor whose levels are in another order, or labels that stand for other arms in each fit.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

