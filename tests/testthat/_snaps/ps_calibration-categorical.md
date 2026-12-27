# the matrix path reports its refusals informatively

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_calibrate()`:
      ! Method "logistic" calibrates one propensity score per observation.
      x `.propensity` holds one column of scores for each level of a categorical exposure.
      i Use "temperature", "multinomial", or "isoreg" for a matrix of scores.

---

    Code
      expr
    Condition <propensity_unsupported_arg_error>
      Error in `ps_calibrate()`:
      ! `smooth` does not apply to a matrix of propensity scores.
      x It shapes the logistic calibration curve for one score per observation, and a matrix of scores for a categorical exposure is calibrated with method "temperature".
      i Drop `smooth`.

# a ps_calib_matrix prints its method and temperature

    Code
      print(calibrated)
    Output
      <ps_calib_matrix[8 x 3]; method=temperature; T=0.252>
                      a          b           c
      [1,] 0.9661667166 0.02989842 0.003934858
      [2,] 0.0227266220 0.86361511 0.113658270
      [3,] 0.0007649121 0.05994309 0.939291996
      [4,] 0.1948082810 0.61038344 0.194808281
      [5,] 0.7098690166 0.26174879 0.028382191
      [6,] 0.0565939646 0.05659396 0.886812071
      [7,] 0.8636151084 0.11365827 0.022726622
      [8,] 0.0124430744 0.01244307 0.975113851

---

    Code
      print(calibrated, n = 3)
    Output
      <ps_calib_matrix[8 x 3]; method=temperature; T=0.252>
                      a          b           c
      [1,] 0.9661667166 0.02989842 0.003934858
      [2,] 0.0227266220 0.86361511 0.113658270
      [3,] 0.0007649121 0.05994309 0.939291996
      # ... with 5 more rows

# three or more columns of scores for a binary exposure are refused

    Code
      expr
    Condition <propensity_matrix_dims_error>
      Error in `ps_calibrate()`:
      ! The number of columns of `.propensity` must match the number of levels `.exposure` takes.
      x `.propensity` has 3 columns, and `.exposure` takes 2 distinct values.
      i Supply one or two columns of scores for a binary exposure, or one column per level for a categorical exposure. A factor is read by the levels it takes, not the levels it declares.

# a temperature at the edge of its search interval is reported

    Code
      out <- ps_calibrate(misranked, fx$exposure)
    Condition <propensity_convergence_warning>
      Warning in `ps_calibrate()`:
      The fitted temperature reached the edge of the interval it is searched over.
      x It is 50, and the search runs from 0.02 to 50.
      i A temperature this extreme means the scores carry almost no information about the exposure, or separate its levels almost perfectly. Check the scores before calibrating them.

# a calibration that rounds scores to 0 or 1 is refused

    Code
      expr
    Condition <propensity_range_error>
      Error in `ps_calibrate()`:
      ! Calibration left 60 rows of propensity scores at 0 or 1.
      x The calibration fit with method "temperature" moved scores that were close to certain until they rounded to the ends of the interval, where no weight can be built from them.
      i Check the scores for exposure levels the model separates, and calibrate out-of-fold predictions.

# a matrix with no complete row to fit is refused

    Code
      expr
    Condition <propensity_no_data_error>
      Error in `ps_calibrate()`:
      ! Calibration needs a unit with a complete row of scores and an observed exposure.
      x Every row of `.propensity` has a missing score or a missing exposure.

# a matrix or data frame with no columns of scores is refused

    Code
      expr
    Condition <propensity_matrix_dims_error>
      Error in `ps_calibrate()`:
      ! `.propensity` must hold at least one column of scores.
      x It has no columns.

# a ps_calib_matrix prints its multinomial coefficients

    Code
      print(calibrated, n = 2)
    Output
      <ps_calib_matrix[300 x 3]; method=multinomial; coef b=(-0.114, 0.61, -0.162), c=(-0.0196, 0.0902, 0.702)>
                   a         b          c
      [1,] 0.3516581 0.1853669 0.46297499
      [2,] 0.3050398 0.6048184 0.09014181
      # ... with 298 more rows

# a multinomial calibration that does not converge is reported

    Code
      out <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
    Condition <propensity_convergence_warning>
      Warning in `ps_calibrate()`:
      The multinomial calibration model did not converge.
      x `nnet::multinom()` stopped after 1 iteration, before its tolerance was met.
      i The calibrated scores come from the last iteration and may be far from the maximum likelihood fit.

# multinomial calibration refuses an exposure level no fitted unit takes

    Code
      expr
    Condition <propensity_categorical_levels_error>
      Error in `ps_calibrate()`:
      ! Method "multinomial" needs a unit in every exposure level.
      x No unit with a complete row of scores takes levels "c" and "d".
      i Drop levels the exposure never takes, or use "temperature", which fits one parameter for every level.

# a ps_calib_matrix prints its isotonic floors

    Code
      print(calibrated, n = 2)
    Output
      <ps_calib_matrix[300 x 3]; method=isoreg; floors a=0.0769, b=0.025, c=0.0822>
                   a         b          c
      [1,] 0.3298429 0.1465969 0.52356021
      [2,] 0.3405770 0.5774445 0.08197843
      # ... with 298 more rows

# isotonic calibration refuses an exposure level no fitted unit takes

    Code
      expr
    Condition <propensity_categorical_levels_error>
      Error in `ps_calibrate()`:
      ! Method "isoreg" needs a unit in every exposure level.
      x No unit with a complete row of scores takes level "d".
      i Drop levels the exposure never takes, or use "temperature", which fits one parameter for every level.

# a ps_calib_matrix of four levels prints the size of its coefficients

    Code
      print(calibrated, n = 2)
    Output
      <ps_calib_matrix[400 x 4]; method=multinomial; coef[3 x 4]>
                   a         b         c         d
      [1,] 0.1484503 0.3980169 0.3220661 0.1314668
      [2,] 0.2001275 0.2936252 0.3581410 0.1481063
      # ... with 398 more rows

# the categorical methods are refused for scores of a binary exposure

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_calibrate()`:
      ! Method "temperature" calibrates a matrix of scores for a categorical exposure.
      x `.propensity` is read as one propensity score per observation.
      i Use "logistic" or "isoreg" for a binary exposure.

# a multinomial calibration of nearly separated scores is reported

    Code
      out <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
    Condition <propensity_convergence_warning>
      Warning in `ps_calibrate()`:
      The scores nearly separate the exposure levels.
      x The multinomial calibration model's negative log-likelihood fell below nnet's absolute tolerance, 1e-4, which only a fit that classifies every unit to its own level reaches, so its coefficients are not identified.
      i Calibrated scores from such a fit carry no usable information about how the levels overlap. Check the scores for levels the model separates, and calibrate out-of-fold predictions.

# a multinomial calibration that rounds separated scores to 0 or 1 is refused

    Code
      expr
    Condition <propensity_range_error>
      Error in `ps_calibrate()`:
      ! Calibration left 100 rows of propensity scores at 0 or 1.
      x The calibration fit with method "multinomial" moved scores that were close to certain until they rounded to the ends of the interval, where no weight can be built from them.
      i Check the scores for exposure levels the model separates, and calibrate out-of-fold predictions.

# a multinomial fit stopped by separation is reported as separation

    Code
      out <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
    Condition <propensity_convergence_warning>
      Warning in `ps_calibrate()`:
      The scores nearly separate the exposure levels.
      x The multinomial calibration model's negative log-likelihood fell below nnet's absolute tolerance, 1e-4, which only a fit that classifies every unit to its own level reaches, so its coefficients are not identified.
      i Calibrated scores from such a fit carry no usable information about how the levels overlap. Check the scores for levels the model separates, and calibrate out-of-fold predictions.

# a calibrated score near 0 or 1 without separation is reported as such

    Code
      out <- ps_calibrate(scores, exposure, method = "multinomial")
    Condition <propensity_convergence_warning>
      Warning in `ps_calibrate()`:
      A calibrated score lies within 1e-8 of 0 or 1.
      x 10 calibrated rows hold a score this close to an end of the interval, and weights that divide by such a score are extreme.
      i Check the scores for levels some units are nearly certain not to receive, and check covariate balance on the weighted sample.

# a ps_calib_matrix of six levels prints the range of its isotonic floors

    Code
      print(calibrated, n = 2)
    Output
      <ps_calib_matrix[600 x 6]; method=isoreg; floors in [0.0154, 0.0533]>
                   a         b          c         d         e         f
      [1,] 0.1034619 0.1938605 0.03692581 0.1138833 0.4738812 0.0779873
      [2,] 0.1538194 0.1511461 0.18447785 0.1943306 0.1064723 0.2097537
      # ... with 598 more rows

# a multinomial fit stopped at the iteration limit says so in the warning it raises

    Code
      out <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
    Condition <propensity_convergence_warning>
      Warning in `ps_calibrate()`:
      A calibrated score lies within 1e-8 of 0 or 1.
      x 10 calibrated rows hold a score this close to an end of the interval, and weights that divide by such a score are extreme.
      x `nnet::multinom()` stopped after 10 iterations, before its tolerance was met.
      i Check the scores for levels some units are nearly certain not to receive, and check covariate balance on the weighted sample.

# recalibrating a multinomial fit's own probabilities is announced

    Code
      out <- ps_calibrate(fit, .exposure = dat$trt)
    Message
      i Treating `.exposure` as categorical
      i A model's own in-sample predictions are already calibrated for method "temperature" when the model is an unweighted, unpenalized maximum likelihood fit with an intercept, so recalibrating them changes little. Calibrate out-of-fold predicted probabilities instead.

---

    Code
      out <- ps_calibrate(fit, .exposure = dat$trt, method = "multinomial")
    Message
      i Treating `.exposure` as categorical
      i A model's own in-sample predictions are already calibrated for method "multinomial" when the model is an unweighted, unpenalized maximum likelihood fit with an intercept, so recalibrating them changes little. Calibrate out-of-fold predicted probabilities instead.

# a multinomial fit of three or more levels refuses what the matrix path refuses

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_calibrate()`:
      ! Method "logistic" calibrates one propensity score per observation.
      x `.propensity` holds one column of scores for each level of a categorical exposure.
      i Use "temperature", "multinomial", or "isoreg" for a matrix of scores.

# the warning for differently fitted calibrations names the disagreement

    Code
      out <- vctrs::vec_c(as.data.frame(fits$first)$a, as.data.frame(fits$second)$a)
    Condition <propensity_coercion_warning>
      Warning in `vec_ptype2.ps_calib.ps_calib()`:
      Converting ps_calib to numeric: different calibration parameters
      i Metadata cannot be preserved when combining incompatible objects
      i Use identical objects or explicitly cast to numeric to avoid this warning

# base rbind() of frames of differently fitted calibrations is refused

    Code
      expr
    Condition <vctrs_error_cast>
      Error in `vec_cast.ps_calib.ps_calib()`:
      ! Can't convert <ps_calib temperature> to <ps_calib temperature>.
      different calibration parameters

# assigning scores of another fit into a ps_calib_matrix is refused

    Code
      expr
    Condition <vctrs_error_cast>
      Error in `[<-`:
      ! Can't convert <ps_calib_matrix> to <ps_calib_matrix>.
      different calibration parameters

