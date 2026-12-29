# adaptive method: ignores lower/upper, warns appropriately

    Code
      out <- ps_trim(ps, method = "adaptive", lower = 0.2, upper = 0.8)
    Condition <propensity_warning>
      Warning in `ps_trim()`:
      For `method = 'adaptive'`, `lower` and `upper` are ignored.

# pref method: requires exposure, fails with all 0 or all 1

    Code
      expr
    Condition <propensity_missing_arg_error>
      Error in `ps_trim()`:
      ! For `method = 'pref'`, `.exposure` must be supplied.

---

    Code
      expr
    Condition <propensity_binary_transform_error>
      Error in `ps_trim()`:
      ! Can't recode `.exposure` as a 0/1 binary variable.
      x It does not have exactly two levels.
      i Name the focal level with `.focal_level`, or the reference level with `.reference_level`.

---

    Code
      expr
    Condition <propensity_binary_transform_error>
      Error in `ps_trim()`:
      ! Can't recode `.exposure` as a 0/1 binary variable.
      x It does not have exactly two levels.
      i Name the focal level with `.focal_level`, or the reference level with `.reference_level`.

# cr method: uses min(ps_treat) / max(ps_untrt), warns if cutoffs given

    Code
      expr
    Condition <propensity_missing_arg_error>
      Error in `ps_trim()`:
      ! For `method = 'cr'`, `.exposure` must be supplied.

---

    Code
      expr
    Condition <propensity_binary_transform_error>
      Error in `ps_trim()`:
      ! Can't recode `.exposure` as a 0/1 binary variable.
      x It does not have exactly two levels.
      i Name the focal level with `.focal_level`, or the reference level with `.reference_level`.

---

    Code
      ps_trim(ps, .exposure = z, method = "cr", lower = 0.2, upper = 0.8,
        .focal_level = 1)
    Condition <propensity_warning>
      Warning in `ps_trim()`:
      For `method = 'cr'`, `lower` and `upper` are ignored.
    Output
      <ps_trim; trimmed 4 of 50[50]>
              1         2         3         4         5         6         7         8 
      0.2854244 0.4690101 0.2562434 0.3559890 0.4981327 0.3030427 0.3129802 0.3006030 
              9        10        11        12        13        14        15        16 
      0.3274483 0.3615652 0.4551177 0.2882753 0.2683247 0.3375986 0.2689295 0.3390795 
             17        18        19        20        21        22        23        24 
      0.3034643        NA 0.3700628 0.3295265 0.4263702 0.4299815 0.4764418 0.4095624 
             25        26        27        28        29        30        31        32 
      0.4192767 0.3268432 0.4720514 0.4791835 0.2989776 0.2845567 0.3763277 0.4447085 
             33        34        35        36        37        38        39        40 
             NA 0.4541869 0.4774435 0.4308300 0.2733151        NA        NA 0.3387900 
             41        42        43        44        45        46        47        48 
      0.4837499 0.2882282 0.3442460 0.5145541 0.3141775 0.3971577 0.2820792 0.3138951 
             49        50 
      0.2939755 0.3446783 

# ps_refit() refits on keep_idx, warns if everything trimmed, etc.

    Code
      expr
    Condition <propensity_length_error>
      Error in `ps_refit()`:
      ! `.data` must have the same number of rows as observations in `trimmed_ps`.
      x `.data` has 10 rows.
      x `trimmed_ps` has 20 observations.

---

    Code
      expr
    Condition <propensity_no_data_error>
      Error in `ps_refit()`:
      ! No retained rows to refit on (all were trimmed).

# Combining two ps_trim with different parameters triggers warning

    Code
      out <- vec_c(x, y)
    Condition <propensity_coercion_warning>
      Warning in `vec_ptype2.ps_trim.ps_trim()`:
      Converting ps_trim to numeric: different trimming parameters.
      i Metadata cannot be preserved when combining incompatible objects.
      i Use identical objects or explicitly cast to numeric to avoid this warning.

# Combining ps_trim with double => double

    Code
      out <- vec_c(x, 0.7)
    Condition <propensity_class_downgrade_warning>
      Warning in `vec_ptype2.ps_trim.double()`:
      Converting ps_trim to numeric.
      i Class-specific attributes and metadata have been dropped.
      i Use explicit casting to numeric to avoid this warning.

# ps_trim errors when exposure is missing for methods that require it

    Code
      expr
    Condition <propensity_missing_arg_error>
      Error in `ps_trim()`:
      ! For `method = 'pref'`, `.exposure` must be supplied.

---

    Code
      expr
    Condition <propensity_missing_arg_error>
      Error in `ps_trim()`:
      ! For `method = 'cr'`, `.exposure` must be supplied.

# ps_trim warns when combining objects with different parameters

    Code
      out <- c(ps_trim1, ps_trim2)
    Condition <propensity_coercion_warning>
      Warning in `vec_ptype2.ps_trim.ps_trim()`:
      Converting ps_trim to numeric: different trimming parameters.
      i Metadata cannot be preserved when combining incompatible objects.
      i Use identical objects or explicitly cast to numeric to avoid this warning.

# ps_refit() refuses a model of a dose for a trimmed score

    Code
      expr
    Condition <propensity_model_family_error>
      Error in `ps_refit()`:
      ! Trimmed propensity scores can only be refit with a model of the probability of the exposure.
      x `model` is <lm>, whose fitted values are conditional means rather than probabilities.
      i `trimmed_ps` holds propensity scores this model never produced. To set aside the units whose dose is implausible under a model of a continuous exposure, trim that model itself with `ps_trim(method = "density")`.

---

    Code
      expr
    Condition <propensity_model_family_error>
      Error in `ps_refit()`:
      ! Trimmed propensity scores can only be refit with a model of the probability of the exposure.
      x `model` was fit with `gaussian()`, whose fitted values are conditional means rather than probabilities.
      i `trimmed_ps` holds propensity scores this model never produced. To set aside the units whose dose is implausible under a model of a continuous exposure, trim that model itself with `ps_trim(method = "density")`.

# ps_trim rejects the categorical-only optimal method on a vector

    Code
      expr
    Condition <propensity_wt_not_supported_error>
      Error in `ps_trim()`:
      ! Method "optimal" is only supported for categorical exposures.
      i Supply the propensity scores as a matrix or data frame with one column per exposure level.

# ps_trim() refuses the density methods on a vector of fitted means

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_trim()`:
      ! Method "density" cannot trim a vector of values.
      x It reads the conditional density of a continuous exposure, which needs the residuals and the family of the model that fit its conditional mean, and `.propensity` carries neither.
      i Supply the model of the exposure's conditional mean, such as an `lm()` fit, as `.propensity`.

---

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_trim()`:
      ! Method "resid" cannot trim a vector of values.
      x It reads the conditional density of a continuous exposure, which needs the residuals and the family of the model that fit its conditional mean, and `.propensity` carries neither.
      i Supply the model of the exposure's conditional mean, such as an `lm()` fit, as `.propensity`.

# ps_trim names `.exposure` when the method requires one

    Code
      expr
    Condition <propensity_missing_arg_error>
      Error in `ps_trim()`:
      ! For `method = 'cr'`, `.exposure` must be supplied.

# ps_trim() refuses an exposure with missing values

    Code
      expr
    Condition <propensity_missing_value_error>
      Error in `ps_trim()`:
      ! `.exposure` must not have missing values for method "pref".
      x 1 exposure value is missing.
      i The cutoffs are read off the exposure groups, and a unit that belongs to neither leaves them undefined.
      i Remove or impute the missing exposure values.

# ps_trim() requires lower below upper for the pctl and pref methods

    Code
      expr
    Condition <propensity_range_error>
      Error in `ps_trim()`:
      ! `lower` must be smaller than `upper`.
      x `lower` is 0.9 and `upper` is 0.1.

# ps_trim() refuses percentile bounds outside the unit interval

    Code
      expr
    Condition <propensity_range_error>
      Error in `ps_trim()`:
      ! For `method = 'pctl'`, `lower` and `upper` must be between 0 and 1.
      x `lower` is -0.1 and `upper` is 0.95.
      i The bounds are quantile probabilities rather than propensity scores, so each must lie in [0, 1].

# ps_trim() refuses a bound that is missing

    Code
      expr
    Condition <propensity_missing_value_error>
      Error in `ps_trim()`:
      ! `lower` must not be missing.
      i A missing bound can't be compared with the propensity scores.
      i Supply a value, or leave the argument unset to take the default for this method.

# combining pctl ps_trim objects trimmed at different quantiles warns

    Code
      out <- vec_c(x, y)
    Condition <propensity_coercion_warning>
      Warning in `vec_ptype2.ps_trim.ps_trim()`:
      Converting ps_trim to numeric: different trimming parameters.
      i Metadata cannot be preserved when combining incompatible objects.
      i Use identical objects or explicitly cast to numeric to avoid this warning.

# combining a ps_trim with an integer keeps the propensity scores

    Code
      out <- vec_c(x, 1L)
    Condition <propensity_class_downgrade_warning>
      Warning in `vec_ptype2.ps_trim.integer()`:
      Converting ps_trim to numeric.
      i Class-specific attributes and metadata have been dropped.
      i Use explicit casting to numeric to avoid this warning.

# the column ps_trim() announces is named in a full sentence

    Code
      trimmed <- ps_trim(fixture$ps, method = "ps", lower = 0.3, upper = 0.7)
    Message
      i Using the ".pred_1" column as the propensity score for `ps_trim()`.

# ps_refit() names padded predictions when the row counts disagree

    Code
      expr
    Condition <propensity_length_error>
      Error in `ps_refit()`:
      ! `.data` must have the same number of rows as observations in `trimmed_ps`.
      x `.data` has 118 rows.
      x `trimmed_ps` has 120 observations.
      i Scores predicted from a fit with `na.action = na.exclude` are padded back to the full length of the data, so they outnumber the rows the model analyzed.
      i Trim scores from a fit whose `na.action` drops those rows, such as `stats::na.omit()`.

# ps_refit() says how to reach a column the model does not read

    Code
      expr
    Condition <propensity_no_data_error>
      Error in `ps_refit()`:
      ! Can't evaluate `subset` against the retained rows.
      i Without `.data`, only the variables `model` reads are available as columns. Pass the data frame to `.data` to use any other column.
      Caused by error:
      ! object 'x2' not found

# ps_refit() refuses a model of every level for a vector of scores

    Code
      expr
    Condition <propensity_model_family_error>
      Error in `ps_refit()`:
      ! A binary propensity score needs the probability of one of the exposure's two levels.
      x `model` was fit to 3 levels ("a", "b", and "c"), so it fits no single probability to read against a binary exposure.
      i Fit the propensity score model to the exposure being weighted, or weight the exposure the model was fit to with `exposure_type = "categorical"`.

# ps_refit() refuses a model of one probability for a matrix of scores

    Code
      expr
    Condition <propensity_model_family_error>
      Error in `ps_refit()`:
      ! A matrix of trimmed propensity scores can only be refit with a model of the probability of every exposure level.
      x `trimmed_ps` holds one column per level, and `model` is <multinom>, which fits a single probability.
      i Refit with the model the scores were read from, such as a `nnet::multinom()` fit to all of the exposure's levels.

# the record of an inverted trim follows the scores

    Code
      out <- vctrs::vec_c(inverted, as_given)
    Condition <propensity_coercion_warning>
      Warning in `vec_ptype2.ps_trim.ps_trim()`:
      Converting ps_trim to numeric: different trimming parameters.
      i Metadata cannot be preserved when combining incompatible objects.
      i Use identical objects or explicitly cast to numeric to avoid this warning.

# ps_trim() names the class of a fit it has no reading for

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_trim()`:
      ! No method for objects of class not_a_model.

# ps_trim() refuses scores that are not numbers

    Code
      expr
    Condition <propensity_type_error>
      Error in `ps_trim()`:
      ! `.propensity` must be a numeric vector.
      x It is <character>, which holds no score to read.
      i Pass the propensity scores as numbers between 0 and 1.

