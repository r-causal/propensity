#' Weighted pool-adjacent-violators algorithm (PAVA)
#'
#' Implements isotonic regression with optional observation weights. Unlike
#' [stats::isoreg()], this does not group tied x-values before fitting: tied
#' inputs keep the order they are given in and can receive different fitted
#' values.
#'
#' The fit makes one pass over the data sorted by `x`, keeping a stack of
#' blocks, each holding its weighted mean, its total weight, and the number of
#' units it pools. Each unit is pushed as a block of its own, and while the
#' block below the top has a larger mean the two are merged. Every unit is
#' pushed once and merged away at most once, so after the sort the fit takes
#' time linear in the number of units.
#'
#' @param x Numeric vector of predictor values.
#' @param y Numeric vector of response values.
#' @param w Numeric vector of weights (default: equal weights).
#' @return Numeric vector of fitted values in the original order of `x`.
#' @noRd
pava_weighted <- function(x, y, w = rep(1, length(x))) {
  n <- length(x)
  if (n <= 1L) {
    return(y)
  }

  ord <- order(x)
  y_ord <- y[ord]
  w_ord <- w[ord]

  block_mean <- numeric(n)
  block_wt <- numeric(n)
  block_size <- integer(n)
  top <- 0L

  for (k in seq_len(n)) {
    top <- top + 1L
    block_mean[top] <- y_ord[k]
    block_wt[top] <- w_ord[k]
    block_size[top] <- 1L

    while (top > 1L && block_mean[top - 1L] > block_mean[top]) {
      below <- top - 1L
      merged_wt <- block_wt[below] + block_wt[top]
      block_mean[below] <- (block_mean[below] *
        block_wt[below] +
        block_mean[top] * block_wt[top]) /
        merged_wt
      block_wt[below] <- merged_wt
      block_size[below] <- block_size[below] + block_size[top]
      top <- below
    }
  }

  blocks <- seq_len(top)
  fitted <- numeric(n)
  fitted[ord] <- rep(block_mean[blocks], block_size[blocks])
  fitted
}

#' Calibrate propensity scores
#'
#' @description
#' `ps_calibrate()` adjusts estimated propensity scores to improve agreement
#' between predicted probabilities and observed exposure frequencies.
#' Calibration can improve inverse probability weights when the propensity
#' score model produces systematically miscalibrated predictions.
#'
#' For a binary exposure, `ps_calibrate()` calibrates one score per
#' observation. For a categorical exposure, it calibrates a score matrix with
#' one column per exposure level. Each complete row of the calibrated score
#' matrix sums to 1.
#'
#' @param .propensity A numeric vector of uncalibrated propensity scores in
#'   `[0, 1]`. Scores of exactly 0 or 1 are allowed. Logistic calibration
#'   generally produces scores strictly between 0 and 1. Isotonic calibration
#'   can return 0 or 1 when all observations in a pooled block have the same
#'   exposure. The weight functions reject these endpoint scores.
#'
#'   For a binary exposure, `ps_calibrate()` uses the second column of a
#'   two-column data frame of predicted probabilities or the sole column of a
#'   one-column data frame. A message identifies the selected column. A frame
#'   holding a `.pred_class` column, which
#'   a fitted tidymodels classification model returns when no prediction type is
#'   named, carries predicted levels rather than probabilities and is refused
#'   with an error of class `propensity_df_class_column_error`.
#'
#'   For a categorical exposure, supply a score matrix or data frame with one
#'   column per exposure level. Scores must lie in `[0, 1]`, and each complete
#'   row must sum to 1. Column names must match the exposure levels, optionally
#'   with a `.pred_` prefix. The calibrated score matrix follows the order of
#'   the exposure levels. For a binary exposure, one- and two-column matrices
#'   follow the same rules as data frames.
#' @param .exposure A vector of observed treatment assignments, the same length
#'   as `.propensity` (or its number of rows): binary for a vector of scores,
#'   and binary or categorical for a matrix or data frame of them.
#' @param method Calibration method. For a binary exposure, use `"logistic"`
#'   (the default) or `"isoreg"`. For a categorical exposure, use
#'   `"temperature"` (the default), `"multinomial"`, or `"isoreg"`. A method
#'   incompatible with the exposure type raises an error of class
#'   `propensity_method_error`.
#'   The binary methods:
#'   \describe{
#'     \item{`"logistic"`}{(Default) Logistic calibration. Fits a binomial
#'       model of `.exposure` on `.propensity`. With the default
#'       `smooth = TRUE` the model is a binomial GAM with a spline in
#'       `.propensity`, a flexible smooth correction; with `smooth = FALSE` it
#'       is a logistic regression linear in `.propensity`, a form of Platt
#'       scaling, which works well with small samples and when the bias in
#'       `.propensity` is approximately monotone.}
#'     \item{`"isoreg"`}{Isotonic regression. Fits a non-parametric,
#'       monotone step function. More flexible than logistic calibration
#'       because it makes no distributional assumption, but needs larger
#'       samples for stable estimates.}
#'   }
#'   The categorical methods:
#'   \describe{
#'     \item{`"temperature"`}{(Default for a categorical exposure)
#'       Temperature scaling. Estimates a single temperature `T` for all
#'       observations and exposure levels. For each row `p` of the score
#'       matrix, the calibrated probabilities are `softmax(log(p) / T)`, after
#'       flooring scores at `1e-12`. See **Categorical exposures** below.}
#'     \item{`"multinomial"`}{Multinomial logistic calibration of the log
#'       score ratios (Van Hoorde et al. 2014). Uses `nnet::multinom()` to
#'       regress `.exposure` on the log score ratios `log(p_k / p_1)` for each
#'       exposure level after the first. The fitted probabilities are the
#'       calibrated scores. Requires the `nnet` package. See **Categorical
#'       exposures** below.}
#'     \item{`"isoreg"`}{Isotonic regression. Fits an isotonic regression of
#'       each exposure level's indicator on its predicted probability. Applies
#'       a positive lower bound to each column and renormalizes each row to sum
#'       to 1. See **Categorical exposures** below.}
#'   }
#' @param smooth Logical. When `method = "logistic"`, controls the form of the
#'   calibration model. If `TRUE` (default), fits a GAM with a spline on
#'   `.propensity` via [mgcv::gam()]; if `FALSE`, fits a simple logistic
#'   regression via [stats::glm()]. Ignored when `method = "isoreg"`. A spline
#'   needs enough distinct scores to place its knots, so with fewer than 10
#'   distinct values of `.propensity` among the observations the fit reads,
#'   those with both a score and an exposure recorded, the fit falls back to
#'   logistic regression without a spline. The fallback is announced and
#'   recorded in the returned metadata. Applies to the binary path only;
#'   supplying it with a matrix of scores for a categorical exposure is an
#'   error of class `propensity_unsupported_arg_error`.
#' @param .focal_level The value of `.exposure` representing the focal group
#'   (typically the treated group). Every binary coding honors it: 0/1 numeric,
#'   logical, two-level factor, and two-level character exposures are all coded
#'   with the named level as focal, and a level the exposure never takes is an
#'   error. With no level named, the exposure defaults to its higher level,
#'   which is `1` for a 0/1 exposure, `TRUE` for a logical one, and the second
#'   of the two levels a factor or character exposure takes. Levels a factor
#'   declares but never takes are not candidates. Naming any other level
#'   reverses the coding, so `.propensity` must then hold the probability of
#'   the named level. Not supported for a categorical exposure, which has no
#'   focal level.
#' @param .reference_level The value of `.exposure` representing the reference
#'   group (typically the control group). Naming it makes the exposure's other
#'   level focal, with the same consequence for `.propensity`, and a level the
#'   exposure never takes is an error. Automatically detected if not supplied.
#' @param .treated `r lifecycle::badge("deprecated")` Use `.focal_level` instead.
#' @param .untreated `r lifecycle::badge("deprecated")` Use `.reference_level` instead.
#' @param ... Additional arguments passed to methods.
#' @param ps `r lifecycle::badge("deprecated")` Use `.propensity` instead. A
#'   call that names `ps` must name the arguments after it as well, since a
#'   positional argument binds to `.propensity`.
#'
#' @details
#' Calibration can be useful when the propensity score model includes the
#' relevant covariates but systematically overestimates or underestimates
#' exposure probabilities. [ps_trim()] excludes observations with extreme
#' scores, and [ps_trunc()] bounds extreme scores. Calibration can change
#' scores throughout the distribution.
#'
#' **Choosing a method:**
#' For a binary exposure:
#' - Use `"logistic"` (the default) as a first choice. It is stable and
#'   fast, and the `smooth = TRUE` option adds flexibility via a spline.
#' - Use `"isoreg"` when you suspect a non-smooth or irregular relationship
#'   between estimated and true probabilities and have a sufficiently large
#'   sample.
#'
#' The following recommendations for categorical exposures draw on a
#' simulation study with three or five exposure levels. The study compared
#' propensity scores estimated by gradient boosting, random forests, and
#' multinomial logistic regression. It evaluated weighted estimates of the ATE
#' and ATO.
#' - Start with `"temperature"` (the default). Across the settings with
#'   out-of-fold scores, its root mean squared error (RMSE) for the ATE was
#'   among the lowest of the methods compared.
#' - Consider `"isoreg"` when only in-sample predictions from a multinomial
#'   logistic model are available. In that setting, isotonic calibration
#'   reduced the RMSE of the ATE by about a quarter relative to the
#'   uncalibrated scores, which `"temperature"` and `"multinomial"` left
#'   unchanged. It may also be useful in larger samples.
#' - Consider `"multinomial"` when diagnostics indicate miscalibration for
#'   particular exposure levels, such as systematic overprediction of one
#'   level. In the simulations, its calibrated scores had the lowest held-out
#'   miscalibration, measured by the miscalibration component of the CORP
#'   Brier score decomposition, in 11 of the 12 combinations of out-of-fold
#'   score source, sample size, and number of exposure levels. However, on
#'   average for every out-of-fold score source, its weighted estimates of
#'   both the ATE and the ATO had the largest bias and the lowest confidence
#'   interval coverage among the three calibration methods. Average coverage of
#'   nominal 95% intervals for the ATE ranged from 0.73 to 0.82 across the
#'   out-of-fold score sources.
#' - For [wt_ato()] and [wt_atm()], start with uncalibrated scores. Both
#'   produce weights no larger than 1. In the simulations, estimates based on
#'   overlap weights were often most accurate without calibration. The study
#'   did not evaluate matching weights; the advice for [wt_atm()] follows
#'   because its weights are bounded in the same way. The study did not
#'   evaluate [wt_entropy()] either. Entropy weights are not bounded: they grow
#'   without limit as the score of the observed exposure level approaches 0,
#'   so this advice does not extend to them.
#'
#' Whenever possible, calibrate out-of-fold predictions. Check covariate
#' balance after weighting.
#'
#' **Fitted models:**
#' You can supply a fitted propensity score model as `.propensity`. Unless you
#' supply `.exposure`, `ps_calibrate()` extracts the exposure from the model
#' and displays a message identifying the variable. Set
#' `options(propensity.quiet = TRUE)` to suppress this message.
#'
#' A binomial [stats::glm()] or a two-level `nnet::multinom()` fit uses the
#' binary calibration methods and defaults. For a `nnet::multinom()` fit with
#' three or more exposure levels, `ps_calibrate()` uses the fitted
#' probabilities as a score matrix and applies the categorical calibration
#' methods and defaults. In this case, `method = "logistic"`, `smooth`,
#' `.focal_level`, and `.reference_level` raise an error.
#'
#' Calibration counts every unit once, so a fitted model with case weights
#' other than 1 raises an error of class `propensity_model_weights_error`. To
#' calibrate its scores without the weights, pass them directly, as in
#' `ps_calibrate(fitted(fit), .exposure = exposure)`. This includes a
#' `survey::svyglm()` fit, whose survey design weights act as case weights; pass
#' its fitted values and the exposure in the same way. A `nnet::multinom()` fit
#' made with a nonzero `summ` raises an error of class
#' `propensity_multinom_summ_error`, because its fitted values describe sorted,
#' merged rows rather than one row per unit. Refit it with the default
#' `summ = 0`.
#'
#' Temperature scaling and multinomial calibration generally leave in-sample
#' predictions nearly unchanged when the original multinomial logistic model
#' includes an intercept and has converged to an unweighted, unpenalized
#' maximum likelihood fit. This result assumes that calibration uses the same
#' observations and exposure values as the original fit.
#'
#' Under these conditions, the score equations of the original fit imply that
#' `T = 1` maximizes the temperature likelihood. The original fitted log odds
#' also maximize the likelihood of the multinomial calibration model, up to
#' numerical tolerance. Recalibration can change the predictions when the
#' original model uses a penalty such as `decay`, omits the intercept, or stops
#' before convergence.
#'
#' When you supply a fitted categorical model, `"temperature"` and
#' `"multinomial"` display a message recommending out-of-fold predictions. To
#' suppress this message, use `options(propensity.quiet = TRUE)` or
#' [suppressMessages()]. The `"isoreg"` method does not display this message.
#'
#' **Missing values for binary exposures:**
#' Observations with missing exposure values are excluded from the calibration
#' fit. Logistic calibration, with or without smoothing, returns a calibrated
#' score for every observation with an observed score. Binary isotonic
#' calibration fits a separate function for each exposure group, so it returns
#' `NA` when the exposure is missing. Both methods return `NA` for a missing
#' score.
#'
#' The resulting `ps_calib` vector can be passed directly to weight functions
#' such as [wt_ate()].
#'
#' **Categorical exposures:**
#' For an exposure with three or more levels, supply a score matrix or data
#' frame with one column per exposure level.
#'
#' With `method = "temperature"`, [stats::optimize()] estimates a single
#' temperature `T` by maximizing the multinomial likelihood of the observed
#' exposures over the interval `[0.02, 50]`. An estimate near either boundary
#' triggers a warning of class `propensity_convergence_warning`. Input
#' probabilities of 0 and 1 are allowed. Scores are floored at `1e-12` before
#' taking logarithms.
#'
#' A temperature above 1 moves probabilities toward a uniform distribution. A
#' temperature below 1 concentrates probability on the most likely exposure
#' levels.
#'
#' Each complete row of the calibrated score matrix sums to 1, and each
#' calibrated score must lie strictly between 0 and 1. At low temperatures,
#' numerical rounding can produce a score of exactly 0 or 1, especially when
#' the input contains endpoint probabilities. In that case, `ps_calibrate()`
#' raises an error of class `propensity_range_error`.
#'
#' Temperature scaling multiplies every log score ratio by the same factor,
#' `1 / T`. It can address overall overconfidence or underconfidence but
#' cannot adjust individual exposure levels independently.
#'
#' With `method = "multinomial"`, every level after the first has an intercept
#' and a coefficient on each log ratio, so the calibration can shift and
#' rescale the scores of each level separately. It is a constrained form of
#' the Dirichlet calibration of Kull et al. (2019), which gives every level an
#' unconstrained coefficient on every level's log score; here each level's
#' coefficients on the log scores sum to zero, which leaves `K - 1` fewer
#' parameters for an exposure of `K` levels. The model is fit by
#' `nnet::multinom()` with at most 1000 iterations and a relative tolerance of
#' `1e-10`. Scores are floored at `1e-12` before their logarithm is taken, as
#' for temperature scaling.
#'
#' Under complete separation, the multinomial calibration model has no finite
#' maximum likelihood estimate. A negative log-likelihood below `1e-4`, the
#' absolute convergence tolerance, indicates that the model assigns nearly all
#' probability to the observed exposure level for every observation in the
#' fit.
#'
#' `ps_calibrate()` issues a `propensity_convergence_warning` when it detects
#' separation, when a calibrated score is within `1e-8` of 0 or 1, or when the
#' fit reaches the iteration limit. If the fit reaches the iteration limit and
#' either of the other conditions holds, a single warning reports both
#' conditions.
#'
#' If a calibrated score from the multinomial fit rounds to exactly 0 or 1,
#' `ps_calibrate()` raises a `propensity_range_error` without first issuing a
#' convergence warning.
#'
#' Changing the reference exposure level leaves the fitted probabilities
#' unchanged up to numerical tolerance because the corresponding log score
#' ratios span the same model. Each exposure level must occur at least once
#' among the observations used to fit the calibration model. Otherwise,
#' `ps_calibrate()` raises a `propensity_categorical_levels_error`.
#'
#' With `method = "isoreg"`, `ps_calibrate()` fits a separate isotonic
#' regression for each exposure level. The response is an indicator for that
#' level, and the predictor is its score. Tied scores receive the same fitted
#' value.
#'
#' Isotonic regression can produce fitted probabilities of 0. To ensure
#' positive scores, each column has a lower bound equal to the smallest fitted
#' probability among the observations in the fit that received that exposure
#' level, which is always positive. This bound can be relatively high for rare
#' exposure levels. Each row is then rescaled to sum to 1.
#'
#' Because the rescaling factor depends on all columns in a row, the final
#' calibrated scores need not be monotone in the corresponding input scores.
#'
#' Categorical isotonic calibration returns a complete row of calibrated
#' scores whenever the input row is complete, even if the exposure is missing.
#' As with `"multinomial"`, each exposure level must occur at least once in the
#' calibration sample.
#'
#' Calibration estimates exposure probabilities conditional on the estimated
#' propensity scores. It cannot recover information about the covariates that
#' the propensity score model omitted. Calibration can affect both the bias and
#' variance of weighted estimates and does not guarantee better covariate
#' balance.
#'
#' Whenever possible, supply out-of-fold predictions: each observation's
#' predicted probabilities come from a propensity score model fit to folds
#' that exclude it, for example by cross-fitting. See **Fitted models** above
#' for the limitations of recalibrating in-sample predictions.
#'
#' Check covariate balance after weighting, for example with
#' `halfmoon::check_balance()`.
#'
#' If any score in a row is missing, the entire row is excluded from the
#' calibration fit and returned as `NA`. An observation with a complete score
#' row and a missing exposure is excluded from the fit but receives calibrated
#' scores under all three methods.
#'
#' Categorical calibration does not support `smooth`, `.focal_level`, or
#' `.reference_level`.
#'
#' **Arithmetic behavior:**
#' Arithmetic operations on `ps_calib` objects return plain numeric vectors,
#' since transformed propensity scores (e.g., `1/ps`) are no longer propensity
#' scores. The exception is arithmetic with a matrix or array, including one of
#' type logical, in either order: the result is exactly what base R gives for
#' the same operation on `as.numeric()` of the scores, a plain matrix or array
#' that keeps the matrix's dimensions and attributes and recycles and warns as
#' base R does. Arithmetic, comparisons, and math on a `ps_calib_matrix`
#' likewise return base R's result for the plain values, a plain matrix.
#'
#' @return For a binary exposure, a `ps_calib` vector with one calibrated score
#'   per observation. Its `ps_calib_meta` attribute records the calibration
#'   method and whether smoothing was applied.
#'
#'   For a categorical exposure, a `ps_calib_matrix` with one row per
#'   observation and one column per exposure level, in exposure level order.
#'   Its `ps_calib_meta` attribute records the calibration method,
#'   `is_matrix = TRUE`, the number of rows (`n_obs`), and the fitted
#'   parameters for the selected method. `n_obs` is updated when rows are
#'   subset or combined, so it is always the current number of rows:
#'   - `temperature` is the fitted temperature.
#'   - `coefficients` is the multinomial coefficient matrix. It has one row
#'     per exposure level after the first and one column for the intercept
#'     plus one for each log score ratio relative to the first level.
#'   - `floors` is a named vector of lower bounds for isotonic calibration,
#'     one per exposure level.
#'
#'   Row subsets retain the `ps_calib_matrix` class when the result remains a
#'   matrix with all columns in their original order. [as.data.frame()] and
#'   `tibble::as_tibble()` return one `ps_calib` column per exposure level,
#'   each with the same calibration metadata. The weight functions accept
#'   either representation. [ps_trunc()] and [ps_trim()] accept the calibrated
#'   score matrix and record that the scores were calibrated.
#'
#'   **Combining calibrated scores:**
#'   `ps_calib` vectors, including columns of a data frame, retain their
#'   calibration metadata when the method, smoothing setting, and recorded
#'   fitted parameters agree. Numeric parameters are compared within numerical
#'   tolerance.
#'
#'   If the metadata are incompatible, [c()], `vctrs::vec_rbind()`, and
#'   `dplyr::bind_rows()` issue a warning and return ordinary numeric values.
#'   Casting, assignment, and [base::rbind()] of data frames containing
#'   incompatible columns raise an error.
#'
#'   Binary calibration records only the method and smoothing setting. Two
#'   binary calibrations with the same settings therefore have compatible
#'   metadata.
#'
#'   Assigning a `ps_calib` or `ps_calib_matrix` value to a `ps_calib_matrix`
#'   with `[<-` or `[[<-` raises an error if the calibration metadata are
#'   incompatible.
#'
#'   Applying [c()], [base::rbind()], or [base::cbind()] directly to
#'   calibrated score matrices always drops the calibration metadata, even
#'   when the fitted parameters agree.
#'
#'   Use [is_ps_calibrated()] to test whether an object has been calibrated.
#'
#' @references
#' Guo, C., Pleiss, G., Sun, Y., & Weinberger, K. Q. (2017). On calibration of
#' modern neural networks. *Proceedings of Machine Learning Research*, 70,
#' 1321--1330.
#'
#' Kull, M., Perello-Nieto, M., Kängsepp, M., Silva Filho, T., Song, H., &
#' Flach, P. (2019). Beyond temperature scaling: Obtaining well-calibrated
#' multi-class probabilities with Dirichlet calibration. *Advances in Neural
#' Information Processing Systems*, 32.
#'
#' Platt, J. (1999). Probabilistic outputs for support vector machines and
#' comparisons to regularized likelihood methods. *Advances in Large Margin
#' Classifiers*, 61--74.
#'
#' Van Hoorde, K., Vergouwe, Y., Timmerman, D., Van Huffel, S., Steyerberg,
#' E. W., & Van Calster, B. (2014). Assessing calibration of multinomial risk
#' prediction models. *Statistics in Medicine*, 33(15), 2585--2596.
#' \doi{10.1002/sim.6114}
#'
#' Zadrozny, B., & Elkan, C. (2002). Transforming classifier scores into
#' accurate multiclass probability estimates. *Proceedings of the Eighth ACM
#' SIGKDD International Conference on Knowledge Discovery and Data Mining*,
#' 694--699. \doi{10.1145/775047.775151}
#'
#' @seealso [is_ps_calibrated()] to test for calibrated scores;
#'   [ps_trim()] and [ps_trunc()] for alternative approaches to extreme
#'   propensity scores; [wt_ate()] and other weight functions that accept
#'   `ps_calib` objects.
#'
#' @examples
#' # Simulate data
#' set.seed(42)
#' ps <- runif(200)
#' exposure <- rbinom(200, 1, ps)
#'
#' # Logistic calibration without smoothing (simple Platt scaling)
#' cal <- ps_calibrate(ps, exposure, smooth = FALSE)
#' cal
#'
#' # Use calibrated scores to calculate weights
#' wt_ate(cal, exposure)
#'
#' # Isotonic regression calibration
#' cal_iso <- ps_calibrate(ps, exposure, method = "isoreg")
#'
#' if (rlang::is_installed("mgcv")) {
#'   # Logistic calibration with spline smoothing (default)
#'   cal_smooth <- ps_calibrate(ps, exposure)
#' }
#'
#' # Calibrate the scores a fitted model reports, reading the exposure off it
#' x <- rnorm(200)
#' fit <- glm(exposure ~ x, family = binomial())
#' ps_calibrate(fit, smooth = FALSE)
#'
#' if (rlang::is_installed("nnet")) {
#'   exposure_factor <- factor(exposure)
#'   multinomial_fit <- nnet::multinom(exposure_factor ~ x, trace = FALSE)
#'   ps_calibrate(multinomial_fit, smooth = FALSE)
#' }
#'
#' # Temperature scaling of a matrix of scores for a three-level exposure
#' scores <- matrix(runif(600), ncol = 3)
#' scores <- scores / rowSums(scores)
#' colnames(scores) <- c("a", "b", "c")
#' arm <- factor(apply(scores, 1, function(p) {
#'   sample(colnames(scores), 1, prob = p)
#' }))
#' cal_matrix <- ps_calibrate(scores, arm)
#' cal_matrix
#' wt_ate(cal_matrix, arm)
#'
#' # Multinomial calibration of the same scores
#' if (rlang::is_installed("nnet")) {
#'   ps_calibrate(scores, arm, method = "multinomial")
#' }
#'
#' # Isotonic calibration of each column, floored and renormalized
#' ps_calibrate(scores, arm, method = "isoreg")
#'
#' # A multinomial fit of three or more levels is calibrated as the matrix of
#' # probabilities it fits. Temperature scaling and the multinomial method
#' # barely change its own unweighted in-sample fit, so calibrate out-of-fold
#' # predictions in practice.
#' if (rlang::is_installed("nnet")) {
#'   z <- rnorm(200)
#'   arm_fit <- nnet::multinom(arm ~ z, trace = FALSE)
#'   ps_calibrate(arm_fit, method = "isoreg")
#' }
#'
#' @importFrom stats glm binomial predict
#' @export
ps_calibrate <- function(
  .propensity,
  .exposure,
  method = c("logistic", "isoreg", "temperature", "multinomial"),
  smooth = TRUE,
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  ps = lifecycle::deprecated()
) {
  .propensity <- handle_propensity_deprecation(
    rlang::maybe_missing(.propensity),
    ps,
    "ps_calibrate"
  )

  UseMethod("ps_calibrate", .propensity)
}

#' @export
ps_calibrate.default <- function(
  .propensity,
  .exposure,
  method = c("logistic", "isoreg"),
  smooth = TRUE,
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  ps = lifecycle::deprecated(),
  # Two frames arrive here because two condition systems read them.
  # `user_env` is the frame lifecycle reports a deprecation from, which decides
  # whether the reader is told to change their own call or to report an issue.
  # `call` is the frame every other condition is attributed to, which rlang
  # reads to name the function in the report. A route that reaches this method
  # by a call rather than by dispatch has to supply both.
  user_env = rlang::caller_env(),
  call = rlang::current_env()
) {
  check_call_arg(call)
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  check_ps_method(.propensity, call = call)
  check_binary_calibration_method(method, call = call)
  method <- rlang::arg_match(method, error_call = call)

  if (rlang::is_missing(.exposure)) {
    abort(
      c(
        "{.arg .exposure} must be supplied.",
        i = "Calibration reads the propensity scores against the exposure
             they are the probability of."
      ),
      error_class = "propensity_missing_arg_error",
      call = call
    )
  }

  # Handle deprecation
  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    "ps_calibrate",
    user_env = user_env
  )
  .focal_level <- focal_params$.focal_level
  .reference_level <- focal_params$.reference_level
  check_focal_levels(.focal_level, .reference_level, call = call)
  # Check that the propensity scores are numeric and in valid range
  # A one-dimensional array holds one score per observation, which is the shape
  # calibration reads, so its dimension is dropped the way the weight functions
  # already drop it. Two or more dimensions hold something else.
  if (length(dim(.propensity)) == 1L) {
    dim(.propensity) <- NULL
  }

  # A matrix has a method of its own, so what reaches this point with a `dim`
  # is an array of three or more dimensions, which is neither one score per
  # observation nor one column of scores per exposure level.
  if (!is.null(dim(.propensity))) {
    abort(
      c(
        "{.arg .propensity} must be a numeric vector or a matrix.",
        x = "It is {.cls {class(.propensity)[[1]]}} with \\
        {length(dim(.propensity))} dimension{?s}.",
        i = "Calibration reads one propensity score per observation, or a
             matrix with one column of scores per exposure level."
      ),
      error_class = "propensity_type_error",
      call = call
    )
  }

  if (!is.numeric(.propensity)) {
    abort(
      "{.arg .propensity} must be a numeric vector.",
      error_class = "propensity_type_error",
      call = call
    )
  }

  if (is_ps_calibrated(.propensity)) {
    abort(
      "{.arg .propensity} is already calibrated. Cannot calibrate already calibrated propensity scores.",
      error_class = "propensity_already_calibrated_error",
      call = call
    )
  }

  # Calibration reads the values the scores hold, not the class holding them,
  # and trimmed or truncated scores reach the numeric routes through their
  # common type with a number, which announces a conversion the caller never
  # asked for. Reading them once here keeps the rest of the function numeric.
  ps_numeric <- as.numeric(.propensity)

  # The range accepted here is the closed interval, not the open one
  # `check_ps_range()` enforces everywhere else. Trimming and weighting divide
  # by a score, so a 0 or a 1 has no weight to give and is refused; calibration
  # repairs scores a model pushed to the ends of the interval, so refusing them
  # would turn away the very scores calibration exists to fix. What comes back
  # is inside the interval under logistic calibration, whose curve never
  # reaches either end. Isotonic calibration can return a score at an endpoint
  # when its pooled block is pure, and such scores are rejected by the weight
  # functions in turn.
  if (any(ps_numeric < 0 | ps_numeric > 1, na.rm = TRUE)) {
    abort(
      "{.arg .propensity} values must be between 0 and 1.",
      error_class = "propensity_range_error",
      call = call
    )
  }

  # Transform treatment to binary if needed
  .exposure <- transform_exposure_binary(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    call = call
  )

  if (length(.propensity) != length(.exposure)) {
    abort(
      "Propensity score vector {.arg .propensity} must be the same length as \\
      {.arg .exposure}.",
      error_class = "propensity_length_error",
      call = call
    )
  }

  # ps_calib objects should not have weight-specific attributes like estimand
  # Only store calibration-specific metadata

  # Handle NA values
  na_idx <- is.na(ps_numeric) | is.na(.exposure)

  # Perform calibration based on method
  if (method == "logistic") {
    # The units the fit reads: those with both a score and an exposure.
    calib_data <- data.frame(
      treat = .exposure[!na_idx],
      ps = ps_numeric[!na_idx]
    )

    if (smooth) {
      # Whether a spline can be placed is settled before mgcv is asked for.
      # Deciding the other way round refuses the call over a package the
      # calibration it goes on to perform takes no part in.
      n_unique <- length(unique(calib_data$ps))
      if (n_unique < 10) {
        # Fall back to simple logistic regression if too few unique values.
        # The caller asked for a spline and is getting a straight line, so the
        # substitution is announced rather than left to the metadata.
        smooth <- FALSE
        alert_info(
          "{n_unique} distinct propensity score{?s} {?is/are} too few to place the knots of a spline, so calibration falls back to logistic regression without one."
        )
      }
    }

    if (smooth) {
      rlang::check_installed(
        "mgcv",
        reason = "for smooth calibration using GAM (Generalized Additive Model)."
      )

      # Fit GAM with smooth spline: treat ~ s(ps)
      calib_model <- mgcv::gam(
        treat ~ s(ps),
        data = calib_data,
        family = "binomial"
      )
    } else {
      calib_model <- stats::glm(
        treat ~ ps,
        data = calib_data,
        family = stats::binomial()
      )
    }

    if (isFALSE(calib_model$converged)) {
      warn(
        "Calibration model did not converge",
        warning_class = "propensity_convergence_warning",
        call = call
      )
    }

    # Both logistic fits read the units with an observed exposure, and both
    # produce a curve from propensity score to calibrated score, so both are
    # read over every unit. A unit dropped from the fit for want of an exposure
    # still has a score the curve maps; only a missing score has no answer.
    calib_ps <- as.numeric(predict(
      calib_model,
      newdata = data.frame(ps = ps_numeric),
      type = "response"
    ))
  } else if (method == "isoreg") {
    # Smoothing is not applicable to isotonic regression
    smooth <- FALSE

    # Two-step isotonic regression calibration following van der Laan et al.
    # (2024, arXiv:2411.06342): fit separately for treated and control groups,
    # then combine. This matches WeightIt::calibrate(method = "isoreg").
    ps_valid <- ps_numeric[!na_idx]
    treat_valid <- .exposure[!na_idx]

    # Calibrate for controls: P(treat=0|ps) via isotonic regression on 1-ps
    p0 <- 1 - pava_weighted(1 - ps_valid, 1 - treat_valid)
    # Calibrate for treated: P(treat=1|ps) via isotonic regression on ps
    p1 <- pava_weighted(ps_valid, treat_valid)

    is_trt <- treat_valid == 1

    # Combine: controls use p0, treated use p1
    calib_ps_valid <- p0
    calib_ps_valid[is_trt] <- p1[is_trt]

    # Map back to full vector with NAs
    calib_ps <- numeric(length(.propensity))
    calib_ps[!na_idx] <- calib_ps_valid
    if (any(na_idx)) {
      calib_ps[na_idx] <- NA
    }

    # Ensure calibrated values are in [0, 1]
    calib_ps[!na_idx] <- pmax(0, pmin(1, calib_ps[!na_idx]))
  }

  # Return calibrated scores as a ps_calib object
  new_ps_calib(
    x = calib_ps,
    ps_calib_meta = list(
      method = method,
      smooth = smooth
    )
  )
}

# A frame of predicted probabilities holds one column per exposure level. For a
# categorical exposure it is read as the matrix it holds. For a binary exposure
# calibration reads one score per unit, from a frame of one or two columns, and
# the column is chosen the way trimming and truncation choose it, so such a
# frame reaches the same score whichever of the three it is handed to. A frame
# of three or more columns is refused for a binary exposure here, where
# trimming and truncation read its first column.
#' @export
ps_calibrate.data.frame <- function(
  .propensity,
  .exposure,
  method = c("logistic", "isoreg"),
  smooth = TRUE,
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  ps = lifecycle::deprecated(),
  call = rlang::current_env()
) {
  check_call_arg(call)
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  check_predicted_class_column(.propensity, call = call)

  # A frame of scores for a categorical exposure is the matrix it holds, and is
  # read on the matrix path. The type is detected quietly here because the
  # matrix method detects it again and announces it there, and a frame of
  # scores for a binary exposure has never had its type announced.
  exposure_type <- if (!rlang::is_missing(.exposure)) {
    causalgenerics::detect_exposure_type(
      .exposure,
      announce = FALSE,
      call = call
    )
  }
  if (identical(exposure_type, "categorical")) {
    # Which method the caller asked for, and whether they asked for smoothing,
    # decide what the matrix method does with its defaults, so the arguments
    # travel on only when they were supplied. The focal arguments travel on so
    # that the matrix method refuses them.
    #
    # The matrix method is reached here by a call rather than by dispatch, so it
    # is handed a frame to report against. Left to its own, a refusal on this
    # route would name the method the caller never wrote.
    supplied <- list()
    if (!missing(method)) {
      supplied$method <- method
    }
    if (!missing(smooth)) {
      supplied$smooth <- smooth
    }

    return(rlang::exec(
      ps_calibrate.matrix,
      .propensity = frame_as_score_matrix(.propensity, call = call),
      .exposure = .exposure,
      !!!supplied,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      ...,
      .treated = .treated,
      .untreated = .untreated,
      user_env = rlang::caller_env(),
      call = call
    ))
  }

  check_binary_score_columns(
    .propensity,
    rlang::maybe_missing(.exposure, NULL),
    exposure_type = exposure_type,
    call = call
  )
  # The method is checked after the columns, which are the first thing wrong
  # with three of them, and before the column read is announced, so that a
  # refused call announces nothing.
  check_binary_calibration_method(method, call = call)
  ps_vec <- binary_ps_column(.propensity, "ps_calibrate")

  # The default method is reached here by a call rather than by dispatch, so it
  # is handed a frame to report against. Left to its own, a refusal on this
  # route would name the method the caller never wrote.
  ps_calibrate.default(
    .propensity = ps_vec,
    .exposure = rlang::maybe_missing(.exposure),
    method = method,
    smooth = smooth,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    ...,
    .treated = .treated,
    .untreated = .untreated,
    user_env = rlang::caller_env(),
    call = call
  )
}

# A matrix of scores holds one column per exposure level. For a categorical
# exposure it is calibrated as a whole, so that every row is still a probability
# vector afterwards. For a binary exposure it holds the scores a data frame of
# the same columns holds, and it is read the way the data frame method reads
# them: the second column of two, or the only column of one, on the binary path
# under the binary defaults.
#' @export
ps_calibrate.matrix <- function(
  .propensity,
  .exposure,
  method = c("temperature", "multinomial", "isoreg"),
  smooth = TRUE,
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  ps = lifecycle::deprecated(),
  user_env = rlang::caller_env(),
  call = rlang::current_env()
) {
  check_call_arg(call)
  # A misspelled argument, such as `mehtod`, would otherwise be swallowed by
  # the dots and the calibration run under the default it meant to replace.
  rlang::check_dots_empty(call = call)
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)

  if (is_ps_calibrated(.propensity)) {
    abort(
      "{.arg .propensity} is already calibrated. Cannot calibrate already calibrated propensity scores.",
      error_class = "propensity_already_calibrated_error",
      call = call
    )
  }

  if (rlang::is_missing(.exposure)) {
    abort(
      c(
        "{.arg .exposure} must be supplied.",
        i = "Calibration reads the propensity scores against the exposure
             they are the probability of."
      ),
      error_class = "propensity_missing_arg_error",
      call = call
    )
  }

  # Which method the caller asked for, and whether they asked for smoothing,
  # decide which defaults apply, and the binary and categorical paths have
  # different ones. The arguments therefore travel on only when they were
  # supplied, and a method left unnamed is the default of the path it reaches.
  method_supplied <- !missing(method)
  smooth_supplied <- !missing(smooth)

  # Calibration reads values, and a trimmed or truncated record describes a
  # modification that calibration replaces rather than keeps.
  values <- plain_score_matrix(.propensity)

  exposure_type <- causalgenerics::detect_exposure_type(
    .exposure,
    announce = FALSE,
    call = call
  )
  if (!identical(exposure_type, "categorical")) {
    supplied <- list()
    if (method_supplied) {
      supplied$method <- method
    }
    if (smooth_supplied) {
      supplied$smooth <- smooth
    }

    check_binary_score_columns(
      values,
      .exposure,
      exposure_type = exposure_type,
      call = call
    )
    # The method is checked after the columns, which are the first thing wrong
    # with three of them, and before the column read is announced, so that a
    # refused call announces nothing.
    if (method_supplied) {
      check_binary_calibration_method(method, call = call)
    }
    ps_vec <- binary_ps_column(as.data.frame(values), "ps_calibrate")

    # The default method is reached here by a call rather than by dispatch, so
    # it is handed a frame to report against. Left to its own, a refusal on
    # this route would name the method the caller never wrote.
    return(rlang::exec(
      ps_calibrate.default,
      .propensity = ps_vec,
      .exposure = .exposure,
      !!!supplied,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      ...,
      .treated = .treated,
      .untreated = .untreated,
      user_env = user_env,
      call = call
    ))
  }

  # Reading the exposure as categorical is a choice the package made for the
  # caller, so it is announced, as the other categorical routes announce it.
  causalgenerics::detect_exposure_type(
    .exposure,
    announce = !be_quiet(),
    call = call
  )

  method <- resolve_matrix_calibration_args(
    method,
    method_supplied = method_supplied,
    smooth_supplied = smooth_supplied,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    call = call
  )

  .exposure <- transform_exposure_categorical(.exposure, call = call)

  # Calibration reads the closed interval, as the binary path does, since
  # repairing scores a model pushed to 0 or 1 is part of what it is for. The
  # columns come back in the order of the exposure levels, matched by name.
  values <- check_ps_matrix(values, .exposure, closed = TRUE, call = call)

  # A row with a missing cell has no probability vector to calibrate, so it
  # comes back missing and takes no part in the fit. A complete row whose
  # exposure is missing tells the fit nothing about the exposure, so it is left
  # out of the fit, and is still mapped by the calibration the fit chose.
  complete <- rowSums(is.na(values)) == 0
  fit_rows <- complete & !is.na(.exposure)

  if (!any(fit_rows)) {
    abort(
      c(
        "Calibration needs a unit with a complete row of scores and an
         observed exposure.",
        x = "Every row of {.arg .propensity} has a missing score or a missing
             exposure."
      ),
      error_class = "propensity_no_data_error",
      call = call
    )
  }

  # Temperature scaling fits one parameter shared by every level, but the other
  # methods fit a part of the calibration to each level, and a level no fitted
  # unit takes leaves its part without data.
  if (!identical(method, "temperature")) {
    check_calibration_levels_observed(
      .exposure[fit_rows],
      method = method,
      call = call
    )
  }

  fitted <- switch(
    method,
    temperature = calibrate_matrix_temperature(
      values,
      .exposure,
      complete = complete,
      fit_rows = fit_rows,
      call = call
    ),
    multinomial = calibrate_matrix_multinomial(
      values,
      .exposure,
      complete = complete,
      fit_rows = fit_rows,
      call = call
    ),
    isoreg = calibrate_matrix_isoreg(
      values,
      .exposure,
      complete = complete,
      fit_rows = fit_rows
    )
  )

  check_calibrated_matrix(fitted$scores, method = method, call = call)

  new_ps_calib(
    fitted$scores,
    ps_calib_meta = c(
      list(method = method),
      fitted$parameters,
      list(is_matrix = TRUE, n_obs = nrow(values))
    )
  )
}

# The matrix methods calibrate a row of scores across the levels of a
# categorical exposure. Every route that reads one score per observation ends
# in the default method, a vector, a matrix or data frame of one or two columns
# for a binary exposure, or a fitted binary model, so the refusal names the
# binary methods rather than leaving `arg_match()` to list them without saying
# why. The routes that announce a column or an exposure check it first.
check_binary_calibration_method <- function(
  method,
  call = rlang::caller_env()
) {
  if (!is_categorical_calibration_method(method)) {
    return(invisible(method))
  }

  abort(
    c(
      "Method {.val {method}} calibrates a matrix of scores for a categorical
       exposure.",
      x = "{.arg .propensity} is read as one propensity score per
           observation.",
      i = "Use {.val logistic} or {.val isoreg} for a binary exposure."
    ),
    error_class = "propensity_method_error",
    call = call
  )
}

is_categorical_calibration_method <- function(method) {
  rlang::is_string(method) && method %in% c("temperature", "multinomial")
}

# The method a matrix of scores is calibrated with, and the arguments that do
# not apply to it. A method left unnamed is the matrix default; "logistic",
# `smooth`, and the arguments that name a focal level belong to the binary path
# and are refused. A fitted model of three or more levels is checked here before
# anything is read off it, so that a refused call announces nothing.
resolve_matrix_calibration_args <- function(
  method,
  method_supplied,
  smooth_supplied,
  .focal_level,
  .reference_level,
  .treated,
  .untreated,
  call = rlang::caller_env()
) {
  matrix_methods <- c("temperature", "multinomial", "isoreg")
  if (!method_supplied) {
    method <- "temperature"
  } else if (identical(method, "logistic")) {
    abort(
      c(
        "Method {.val logistic} calibrates one propensity score per
         observation.",
        x = "{.arg .propensity} holds one column of scores for each level of a
             categorical exposure.",
        i = "Use {.or {.val {matrix_methods}}} for a matrix of scores."
      ),
      error_class = "propensity_method_error",
      call = call
    )
  } else {
    method <- rlang::arg_match(
      method,
      values = matrix_methods,
      error_call = call
    )
  }

  if (smooth_supplied) {
    abort(
      c(
        "{.arg smooth} does not apply to a matrix of propensity scores.",
        x = "It shapes the logistic calibration curve for one score per
             observation, and a matrix of scores for a categorical exposure is
             calibrated with method {.val {method}}.",
        i = "Drop {.arg smooth}."
      ),
      error_class = "propensity_unsupported_arg_error",
      call = call
    )
  }

  check_no_focal_levels(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    call = call
  )

  method
}

# A binary exposure is read from one column of scores, or from the second of
# two. Three or more columns belong to an exposure of as many levels, and
# reading one of them against a binary exposure, which is what a factor with a
# level it never takes looks like, would calibrate a column that is not the
# probability of either level the exposure takes. An exposure of any other type
# is left to the binary path, which refuses it as it always has. No columns at
# all hold no score to read, whatever the exposure is.
check_binary_score_columns <- function(
  scores,
  .exposure,
  exposure_type,
  call = rlang::caller_env()
) {
  n_columns <- ncol(scores)
  if (n_columns == 0) {
    abort(
      c(
        "{.arg .propensity} must hold at least one column of scores.",
        x = "It has no columns."
      ),
      error_class = "propensity_matrix_dims_error",
      call = call
    )
  }

  if (n_columns <= 2 || !identical(exposure_type, "binary")) {
    return(invisible(scores))
  }

  n_levels <- length(unique(.exposure[!is.na(.exposure)]))
  abort(
    c(
      "The number of columns of {.arg .propensity} must match the number of
       levels {.arg .exposure} takes.",
      x = "{.arg .propensity} has {n_columns} columns, and {.arg .exposure}
           takes {n_levels} distinct value{?s}.",
      i = "Supply one or two columns of scores for a binary exposure, or one
           column per level for a categorical exposure. A factor is read by
           the levels it takes, not the levels it declares."
    ),
    error_class = "propensity_matrix_dims_error",
    call = call
  )
}

# Scores are floored here before their logarithm is taken. A score of exactly 0
# has no logarithm, and flooring reads it as a very small probability rather
# than an impossible one, which is what lets a unit whose observed level was
# scored 0 enter a likelihood at all.
calibration_score_floor <- 1e-12

# The interval the temperature is searched over. A fit at either end says the
# scores carry almost no information about the exposure, or that they separate
# its levels almost perfectly, rather than giving a temperature to report.
calibration_temperature_bounds <- c(0.02, 50)

# Temperature scaling (Guo et al. 2017) divides the log scores of every row by
# one parameter, the temperature T, and maps the row back onto the simplex with
# a softmax. A temperature above 1 softens overconfident scores and one below 1
# sharpens timid ones. T is the maximum likelihood fit of the multinomial model
# that reads each unit's observed level off its rescaled row. As a function of
# 1/T the negative log-likelihood is a sum of log-sum-exp terms, which are
# convex, less a linear term, so it has a single minimum and `optimize()` finds
# it on the log scale.
#
# Every method returns the calibrated matrix with the rows it could not
# calibrate missing, and the fitted parameters that go into the record.
calibrate_matrix_temperature <- function(
  scores,
  .exposure,
  complete,
  fit_rows,
  call = rlang::caller_env()
) {
  log_scores <- log(pmax(scores, calibration_score_floor))
  fit_logs <- log_scores[fit_rows, , drop = FALSE]
  observed <- fit_logs[cbind(
    seq_len(nrow(fit_logs)),
    as.integer(.exposure[fit_rows])
  )]

  negative_log_likelihood <- function(log_temperature) {
    temperature <- exp(log_temperature)
    sum(row_log_sum_exp(fit_logs / temperature)) - sum(observed) / temperature
  }

  bounds <- log(calibration_temperature_bounds)
  fit <- stats::optimize(
    negative_log_likelihood,
    interval = bounds,
    tol = 1e-8
  )
  temperature <- exp(fit$minimum)

  if (any(abs(fit$minimum - bounds) < 1e-4)) {
    warn(
      c(
        "The fitted temperature is near a boundary of the search interval.",
        x = "The estimated temperature is {format(temperature, digits = 3)}.
             The search interval is [{calibration_temperature_bounds[[1]]},
             {calibration_temperature_bounds[[2]]}].",
        i = "Check whether the scores distinguish the exposure levels poorly or
             predict them almost perfectly."
      ),
      warning_class = "propensity_convergence_warning",
      call = call
    )
  }

  calibrated <- scores
  calibrated[] <- NA_real_
  calibrated[complete, ] <- row_softmax(
    log_scores[complete, , drop = FALSE] / temperature
  )

  list(scores = calibrated, parameters = list(temperature = temperature))
}

# The iteration limit and relative tolerance of the multinomial calibration
# fit. `nnet::multinom()` stops by default after 100 iterations or once the
# deviance improves by less than a relative 1e-8, which on the log ratios of
# well-separated scores leaves fitted probabilities a few thousandths away from
# the maximum likelihood fit. The tighter tolerance brings them within about
# 1e-4 of it.
calibration_multinom_control <- function() {
  list(maxit = 1000L, reltol = 1e-10)
}

# `nnet::multinom()` also stops, reporting convergence, once its fitting
# criterion, the negative log-likelihood, falls below an absolute tolerance.
# That happens when the scores separate the exposure levels, whose fit has no
# finite coefficients and only approaches a criterion of 0, so a fit that stops
# there is reported. A calibrated score within `calibration_separation_margin`
# of 0 or 1 is reported on its own.
calibration_multinom_abstol <- 1e-4
calibration_separation_margin <- 1e-8

# Multinomial calibration (Van Hoorde et al. 2014) fits a multinomial logit of
# the exposure on the log ratios of every level's score to the first level's,
# z_k = log p_k - log p_1, and returns the model's fitted probabilities. Each
# level after the first has an intercept and a coefficient on every log ratio,
# so unlike temperature scaling it can correct one level's scores running high
# or low. It is the Dirichlet calibration of Kull et al. (2019), softmax(W log
# p + b), restricted to coefficients on the log scores that sum to zero for
# each level, which is what makes the model a function of the log ratios.
# The fitted probabilities do not depend on which level the ratios are taken
# to: the log ratios to any other level are an invertible linear map of these,
# with the intercept, and span the same model. Scores that are already the
# unweighted, unpenalized in-sample fit of a multinomial logit with an
# intercept, calibrated against that fit's own response, come back unchanged up
# to the tolerance of the fit, for the same reason: their log ratios lie in the
# span the calibration searches, and they are its maximum likelihood fit over a
# larger model.
calibrate_matrix_multinomial <- function(
  scores,
  .exposure,
  complete,
  fit_rows,
  call = rlang::caller_env()
) {
  rlang::check_installed(
    "nnet",
    reason = "to calibrate a matrix of scores with `method = \"multinomial\"`.",
    call = call
  )

  ratios <- calibration_log_ratios(scores)
  levels_after_first <- levels(.exposure)[-1]
  # The predictors are named by position, since level names need not be names
  # a formula can read, and renamed for the record below.
  predictors <- paste0("z_", seq_along(levels_after_first) + 1L)
  colnames(ratios) <- predictors

  fit_data <- as.data.frame(ratios[fit_rows, , drop = FALSE])
  fit_data$.exposure <- .exposure[fit_rows]
  control <- calibration_multinom_control()
  fit <- nnet::multinom(
    stats::reformulate(predictors, response = ".exposure"),
    data = fit_data,
    trace = FALSE,
    maxit = control$maxit,
    reltol = control$reltol,
    abstol = calibration_multinom_abstol,
    # `nnet::multinom()` refuses more than 1000 weights by default, and a model
    # of K levels on an intercept and K - 1 log ratios has K + 1 weights per
    # level, counting the bias nnet adds, which passes 1000 at 32 levels.
    MaxNWts = max(1000L, (nlevels(.exposure) + 1L) * nlevels(.exposure))
  )

  # The coefficients define the map from scores to calibrated scores, so the
  # calibrated rows are read off them directly, for every complete row
  # including those whose exposure is missing, as `predict(type = "probs")`
  # would read them.
  coefficients <- stats::coef(fit)
  dimnames(coefficients) <- list(
    levels_after_first,
    c("(Intercept)", levels_after_first)
  )
  linear <- cbind(1, ratios[complete, , drop = FALSE]) %*% t(coefficients)

  calibrated <- scores
  calibrated[] <- NA_real_
  calibrated[complete, ] <- row_softmax(cbind(0, linear))

  check_multinomial_calibration_fit(
    fit,
    calibrated[complete, , drop = FALSE],
    maxit = control$maxit,
    call = call
  )

  list(scores = calibrated, parameters = list(coefficients = coefficients))
}

# A fit that separates the exposure levels stops on nnet's absolute tolerance
# and reports convergence, so separation is read from the fitting criterion,
# the negative log-likelihood, rather than from the convergence code. A
# criterion below the tolerance, 1e-4, is below log 2, which a unit contributes
# whenever its own level has a fitted probability under 1/2, so every fitted
# unit is then classified to its own level. A fit that is not separated can
# still return a calibrated score within 1e-8 of 0 or 1, which is reported as
# that and nothing more. Scores that round all the way to 0 or 1 are left to the
# refusal that follows, which stops the call, so no warning comes ahead of it.
# A fit that reaches the iteration limit adds that to either warning, and is
# reported on its own when neither applies.
check_multinomial_calibration_fit <- function(
  fit,
  calibrated,
  maxit,
  call = rlang::caller_env()
) {
  at_endpoint <- calibrated <= 0 | calibrated >= 1
  if (any(at_endpoint)) {
    return(invisible(fit))
  }

  near_endpoint <- calibrated < calibration_separation_margin |
    calibrated > 1 - calibration_separation_margin
  # A fit that reached the iteration limit says so in whichever warning it
  # raises, so a call raises one warning that reports everything wrong with
  # the fit.
  stopped_early <- !identical(as.integer(fit$convergence), 0L)
  iteration_note <- if (stopped_early) {
    c(
      x = "{.fun nnet::multinom} reached the limit of {maxit} iteration{?s}
           without converging."
    )
  }

  if (fit$value < calibration_multinom_abstol) {
    warn(
      c(
        "The multinomial calibration fit indicates separation between
         exposure levels.",
        x = "The negative log-likelihood is below 1e-4. The model assigns
             nearly all probability to the observed exposure level for every
             observation in the fit.",
        iteration_note,
        i = "The coefficient estimates may be unstable. Check overlap between
             exposure levels and use out-of-fold predictions when possible."
      ),
      warning_class = "propensity_convergence_warning",
      call = call
    )
  } else if (any(near_endpoint)) {
    n_rows <- sum(rowSums(near_endpoint) > 0)
    warn(
      c(
        "The calibrated score matrix contains probabilities within 1e-8 of 0
         or 1.",
        x = "{n_rows} row{?s} contain{?s/} at least one such probability. A
             near-zero probability for the observed exposure level can produce
             an extreme inverse probability weight.",
        iteration_note,
        i = "Check overlap between exposure levels, inspect the weights, and
             assess covariate balance after weighting."
      ),
      warning_class = "propensity_convergence_warning",
      call = call
    )
  } else if (stopped_early) {
    warn(
      c(
        "The multinomial calibration model did not converge.",
        x = "{.fun nnet::multinom} reached the limit of {maxit} iteration{?s}
             without converging.",
        i = "The calibrated scores are based on the final iteration and may be
             unreliable. Check for separation between exposure levels."
      ),
      warning_class = "propensity_convergence_warning",
      call = call
    )
  }

  invisible(fit)
}

# Isotonic calibration of a score matrix fits each column on its own: the
# isotonic regression of the indicator of the column's level on the column's
# scores, by pool-adjacent-violators over the fitted units, read as a step
# function. Every complete row is read off the step functions, including
# rows whose exposure is missing, so unlike the binary isotonic method, which
# reads each unit from the fit for its own group, every unit gets a full row.
#
# A column's lowest block is 0 when the lowest scores in the column belong to
# units of other levels, and a score of 0 has no weight. Each column is
# therefore floored at the smallest value its step function takes among the
# fitted units of its level, which is positive because each such unit's block
# holds an indicator of 1, and the rows are then renormalized to sum to 1.
# Renormalizing divides each row by its own sum, so the calibrated scores of a
# level are no longer monotone in that level's input scores.
calibrate_matrix_isoreg <- function(scores, .exposure, complete, fit_rows) {
  arm <- as.integer(.exposure)
  n_levels <- ncol(scores)
  stepped <- matrix(NA_real_, nrow(scores), n_levels)
  floors <- numeric(n_levels)

  for (k in seq_len(n_levels)) {
    x <- scores[fit_rows, k]
    in_level <- as.numeric(arm[fit_rows] == k)
    # Within a run of tied scores the units of the level come first, so the run
    # reads as a violation and is pooled into one block, and tied scores get
    # one fitted value. This is the order `stats::isoreg()` sorts tied inputs
    # by. `pava_weighted()` keeps the order it is given when its `x` is the
    # positions.
    order_x <- order(x, -in_level)
    sorted_x <- x[order_x]
    sorted_fit <- pava_weighted(seq_along(order_x), in_level[order_x])

    stepped[complete, k] <- isotonic_step_value(
      sorted_x,
      sorted_fit,
      scores[complete, k]
    )
    floors[[k]] <- min(stepped[fit_rows & arm == k, k])
  }

  floored <- sweep(stepped, 2, floors, pmax)
  calibrated <- scores
  calibrated[] <- floored / rowSums(floored)
  names(floors) <- levels(.exposure)

  list(scores = calibrated, parameters = list(floors = floors))
}

# The value of an isotonic fit at new scores: the fitted value at the largest
# fitted score at or below each one, so that tied scores read the same value,
# the last of their block. A score below every fitted score reads the first
# value, and one above them all reads the last.
isotonic_step_value <- function(sorted_x, sorted_fit, new_x) {
  position <- findInterval(new_x, sorted_x, left.open = FALSE)
  position[position < 1] <- 1L
  sorted_fit[position]
}

# The log ratio of every level's score to the first level's, after the scores
# are floored so that a score of 0 has a logarithm.
calibration_log_ratios <- function(scores) {
  log_scores <- log(pmax(scores, calibration_score_floor))
  log_scores[, -1, drop = FALSE] - log_scores[, 1]
}

# A level that no unit in the fit takes leaves the part of the calibration fit
# to that level without data: a multinomial coefficient without bound, or an
# isotonic fit to an indicator that is never 1. It is refused before fitting.
check_calibration_levels_observed <- function(
  fit_exposure,
  method,
  call = rlang::caller_env()
) {
  missing_levels <- setdiff(levels(fit_exposure), unique(fit_exposure))
  if (length(missing_levels) == 0) {
    return(invisible(fit_exposure))
  }

  abort(
    c(
      "Method {.val {method}} needs a unit in every exposure level.",
      x = "No unit with a complete row of scores takes level{?s}
           {.val {missing_levels}}.",
      i = "Drop levels the exposure never takes, or use {.val temperature},
           which fits one parameter for every level."
    ),
    error_class = "propensity_categorical_levels_error",
    call = call
  )
}

row_max <- function(z) {
  z[cbind(seq_len(nrow(z)), max.col(z, ties.method = "first"))]
}

# Both subtract the largest value of each row before exponentiating, so that no
# row overflows. `z - m` recycles `m` down the columns, one value per row.
row_log_sum_exp <- function(z) {
  m <- row_max(z)
  m + log(rowSums(exp(z - m)))
}

row_softmax <- function(z) {
  e <- exp(z - row_max(z))
  e / rowSums(e)
}

# What calibration returns has to be a score matrix the weight functions read:
# rows that sum to one, and every cell inside the open interval. A softmax is
# strictly positive in exact arithmetic, but a small enough temperature sharpens
# a row until its largest cell rounds to 1 and the rest round to 0, and a row
# like that has no weight to give. It is refused here rather than returned.
check_calibrated_matrix <- function(
  scores,
  method,
  call = rlang::caller_env()
) {
  check_ps_matrix_rowsums(scores, call = call)

  at_endpoint <- !is.na(scores) & (scores <= 0 | scores >= 1)
  if (!any(at_endpoint)) {
    return(invisible(scores))
  }

  n_rows <- sum(rowSums(at_endpoint) > 0)
  abort(
    c(
      "Method {.val {method}} produced a calibrated score of 0 or 1 in
       {n_rows} row{?s}.",
      x = "The weight functions require calibrated scores strictly between 0
           and 1.",
      i = "Check for separation between exposure levels and use out-of-fold
           predictions when possible."
    ),
    error_class = "propensity_range_error",
    call = call
  )
}

# The fitted propensity score models calibration reads, registered for the same
# classes the weight functions read: a `glm`, whose binomial families fit the
# probability of a binary exposure, and a `multinom`. A `lm` is not among them,
# its fitted values being conditional means rather than probabilities, and it
# reaches the default method, which reports that it has no scores to calibrate.
#' @export
ps_calibrate.glm <- function(
  .propensity,
  .exposure,
  method = c("logistic", "isoreg"),
  smooth = TRUE,
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  ps = lifecycle::deprecated(),
  call = rlang::current_env()
) {
  check_call_arg(call)
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  check_calibrate_model_weights(.propensity, call = call)

  calibrate_from_model(
    .propensity,
    .exposure = rlang::maybe_missing(.exposure, NULL),
    method = method,
    smooth = smooth,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    call = call,
    user_env = rlang::caller_env()
  )
}

# A `multinom` is `c("multinom", "nnet")` and inherits from neither `glm` nor
# `lm`, so it reaches a method of its own. What it was fit to is checked before
# anything reads it, so that a fit the route cannot read is reported as such
# rather than as whatever its fitted values are made of. A fit of two levels
# reports one score per unit and is read on the binary path; a fit of three or
# more reports a column per level and is calibrated on the matrix path, under
# the matrix defaults, which is why the method and smoothing arguments travel
# on with whether they were supplied.
#' @export
ps_calibrate.multinom <- function(
  .propensity,
  .exposure,
  method = c("logistic", "isoreg"),
  smooth = TRUE,
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  ps = lifecycle::deprecated(),
  call = rlang::current_env()
) {
  check_call_arg(call)
  .propensity <- read_method_propensity(rlang::maybe_missing(.propensity), ps)
  check_multinom_response(.propensity, call = call)
  check_calibrate_model_weights(.propensity, call = call)

  if (model_fits_levels(.propensity)) {
    rlang::check_dots_empty(call = call)
    return(calibrate_from_categorical_model(
      .propensity,
      .exposure = rlang::maybe_missing(.exposure, NULL),
      method = method,
      method_supplied = !missing(method),
      smooth_supplied = !missing(smooth),
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      .treated = .treated,
      .untreated = .untreated,
      call = call,
      user_env = rlang::caller_env()
    ))
  }

  calibrate_from_model(
    .propensity,
    .exposure = rlang::maybe_missing(.exposure, NULL),
    method = method,
    smooth = smooth,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    call = call,
    user_env = rlang::caller_env()
  )
}

# Calibration fits its own model of the exposure on the scores, and every unit
# counts once in it. A fit made under case weights reports scores fitted to a
# reweighted sample, and calibrating them as though each unit counted once
# would quietly drop the weights the fit was made under. Weights of 1 are no
# weights at all. The weights are those of the rows the fit kept, so a row its
# `na.action` dropped, for a missing weight or anything else, has no weight to
# read. The refusal comes before anything is announced, and names the remedy
# for a caller who wants the unweighted calibration: the fitted values
# themselves, calibrated against the exposure.
#
# A `survey::svyglm()` fit is a `glm` whose prior weights are the weights of
# its survey design, which act as case weights in the fit. Its caller supplied
# a design rather than a `weights` argument, so the refusal names the design.
check_calibrate_model_weights <- function(model, call = rlang::caller_env()) {
  weights <- ipw_model_prior_weights(model)
  if (is.null(weights) || isTRUE(all(weights == 1))) {
    return(invisible(NULL))
  }

  problem <- if (inherits(model, "svyglm")) {
    "{.arg .propensity} is a {.fn survey::svyglm} fit, whose survey design
     weights act as case weights, and calibration counts every unit once."
  } else {
    "{.arg .propensity} was fit with {.arg weights} other than 1, and
     calibration counts every unit once."
  }

  abort(
    c(
      "{.fn ps_calibrate} does not use the case weights of a fitted model.",
      x = problem,
      i = "To calibrate without the weights, pass the fitted values and the
           exposure instead, as in
           {.code ps_calibrate(fitted(fit), .exposure = exposure)}."
    ),
    error_class = "propensity_model_weights_error",
    call = call
  )
}

# A fit read here reports one propensity score for each unit, the probability
# of a binary exposure, and the exposure those scores are calibrated against.
# A fit of three or more levels is calibrated by
# `calibrate_from_categorical_model()` instead.
#
# The default method is reached by a call rather than by dispatch, so it is
# handed the frame the route was entered on. Left to its own, a refusal here
# would name a method the caller never wrote.
calibrate_from_model <- function(
  model,
  .exposure,
  method,
  smooth,
  .focal_level,
  .reference_level,
  .treated,
  .untreated,
  call,
  user_env
) {
  # The method is checked before the exposure read off the model is
  # announced, so that a refused call announces nothing, and after the fit's
  # family, so that a fit the binary route cannot read at all is reported as
  # such first. The family is read here only when the method is refused.
  if (is_categorical_calibration_method(method)) {
    check_binary_model_family(model, call = call)
    check_binary_calibration_method(method, call = call)
  }

  args <- prepare_model_ps(
    model,
    .exposure,
    needs_exposure = TRUE,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "ps_calibrate",
    call = call,
    user_env = user_env
  )

  ps_calibrate.default(
    .propensity = args$propensity,
    .exposure = args$exposure,
    method = method,
    smooth = smooth,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    user_env = user_env,
    call = call
  )
}

# A fit of three or more levels reports a column of fitted probabilities for
# each level, which is calibrated as a matrix of scores against the exposure
# read off the fit. The method and the arguments that do not apply are checked
# before anything is read, so that a refused call announces nothing.
#
# Temperature scaling and multinomial calibration barely change a fit's own
# in-sample probabilities when the fit is an unweighted, unpenalized, converged
# multinomial logit with an intercept: its score equations put the fitted
# temperature at 1, and its log ratios lie inside the family the multinomial
# calibration searches, where they are already its maximum. A weighted or
# penalized fit need not satisfy those equations and can move. Which case a
# call is in is not checked, so the notice states the property in general
# rather than as a claim about the result, and points to out-of-fold
# predictions, which are what is worth calibrating. Isotonic calibration does
# not return the fit, so it is not announced.
calibrate_from_categorical_model <- function(
  model,
  .exposure,
  method,
  method_supplied,
  smooth_supplied,
  .focal_level,
  .reference_level,
  .treated,
  .untreated,
  call,
  user_env
) {
  method <- resolve_matrix_calibration_args(
    method,
    method_supplied = method_supplied,
    smooth_supplied = smooth_supplied,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    call = call
  )

  args <- prepare_model_ps(
    model,
    .exposure,
    needs_exposure = TRUE,
    fn_name = "ps_calibrate",
    call = call,
    user_env = user_env
  )

  calibrated <- ps_calibrate.matrix(
    args$propensity,
    args$exposure,
    method = method,
    user_env = user_env,
    call = call
  )

  if (method %in% c("temperature", "multinomial")) {
    alert_info(
      "Method {.val {method}} usually changes in-sample predictions very little for a converged, unweighted, unpenalized multinomial logistic model with an intercept. For calibration, supply out-of-fold predictions when possible."
    )
  }

  calibrated
}

#' Constructor for ps_calib objects
#' @noRd
new_ps_calib <- function(x, ps_calib_meta = list()) {
  if (is.matrix(x)) {
    # A matrix of calibrated scores is not a vctrs vector, as the trimmed and
    # truncated score matrices are not. It inherits the vector class so that
    # the weight functions and `is_ps_calibrated()` reach it by inheritance.
    return(structure(
      x,
      ps_calib_meta = ps_calib_meta,
      class = c("ps_calib_matrix", "ps_calib", "matrix")
    ))
  }

  vec_assert(x, ptype = double())
  new_vctr(
    x,
    ps_calib_meta = ps_calib_meta,
    class = "ps_calib",
    inherit_base_type = TRUE
  )
}

#' Extract metadata from ps_calib object
#' @noRd
ps_calib_meta <- function(x) {
  attr(x, "ps_calib_meta")
}

#' Check if propensity scores are calibrated
#'
#' `is_ps_calibrated()` tests whether `x` was calibrated, rather than whether it
#' is still a `ps_calib` object: it is `TRUE` for a calibrated propensity score,
#' for weights derived from one, and for scores that were calibrated before
#' [ps_trim()] or [ps_trunc()] bounded them, each of which records the
#' calibration in its own metadata.
#'
#' @param x An object to test.
#' @return A single `TRUE` or `FALSE`.
#'
#' @seealso [ps_calibrate()] to calibrate propensity scores.
#'
#' @examples
#' ps <- runif(100)
#' exposure <- rbinom(100, 1, ps)
#'
#' is_ps_calibrated(ps)
#'
#' calibrated <- ps_calibrate(ps, exposure, smooth = FALSE)
#' is_ps_calibrated(calibrated)
#'
#' @export
is_ps_calibrated <- function(x) {
  UseMethod("is_ps_calibrated")
}

#' @export
is_ps_calibrated.default <- function(x) {
  FALSE
}

#' @export
is_ps_calibrated.psw <- function(x) {
  isTRUE(attr(x, "calibrated"))
}

#' @export
is_ps_calibrated.ps_calib <- function(x) {
  TRUE
}

# Trimming and truncation read the scores a calibrated object holds and drop
# the class, because what comes back is a trimmed or bounded score rather than
# a calibrated one. The calibration is recorded in their own metadata, and this
# predicate has always answered from a record rather than from a class, as it
# does for the weights built from calibrated scores.
#' @export
is_ps_calibrated.ps_trim <- function(x) {
  isTRUE(ps_trim_meta(x)$calibrated)
}

#' @export
is_ps_calibrated.ps_trunc <- function(x) {
  isTRUE(ps_trunc_meta(x)$calibrated)
}

# vctrs machinery for ps_calib

#' @export
vec_ptype_abbr.ps_calib <- function(x, ...) "ps_calib"

#' @export
vec_ptype_full.ps_calib <- function(x, ...) {
  meta <- ps_calib_meta(x)
  paste("ps_calib", meta$method)
}

#' @export
#' @method vec_arith ps_calib
vec_arith.ps_calib <- function(op, x, y, ...) {
  UseMethod("vec_arith.ps_calib", y)
}

#' @export
#' @method vec_arith.ps_calib default
vec_arith.ps_calib.default <- function(op, x, y, ...) {
  vec_arith_values(op, x, y)
}

#' @export
#' @method vec_arith.ps_calib ps_calib
vec_arith.ps_calib.ps_calib <- function(op, x, y, ...) {
  vec_arith_values(op, x, y)
}

#' @export
#' @method vec_arith.ps_calib MISSING
vec_arith.ps_calib.MISSING <- function(op, x, y, ...) {
  switch(
    op,
    `-` = -1 * vec_data(x), # Returns numeric
    `+` = vec_data(x), # Returns numeric
    stop_incompatible_op(op, x, y)
  )
}

#' @export
#' @method vec_arith.ps_calib numeric
vec_arith.ps_calib.numeric <- function(op, x, y, ...) {
  vec_arith_values(op, x, y)
}

#' @export
#' @method vec_arith.numeric ps_calib
vec_arith.numeric.ps_calib <- function(op, x, y, ...) {
  vec_arith_values(op, x, y)
}

#' @export
#' @method vec_arith.logical ps_calib
vec_arith.logical.ps_calib <- function(op, x, y, ...) {
  if (is_logical_array(x)) {
    return(arith_with_array(op, x, y))
  }

  stop_incompatible_op(op, x, y)
}

# A comparison asks about the values a vector holds, not about the type holding
# them, so it reads them directly instead of routing through the common type of
# the two sides, which for a calibrated vector and a number is the numeric
# downgrade. Recycling still goes through vctrs, so sizes with no common size
# have no answer rather than the one base R recycling would invent. The refusal
# is reported against the comparison the user wrote rather than against this
# helper, which they have no way to reach.
ps_calib_compare <- function(e1, e2, call = rlang::caller_env()) {
  args <- vctrs::vec_recycle_common(e1, e2, .call = call)

  if (inherits(args[[1]], "ps_calib")) {
    args[[1]] <- vctrs::vec_data(args[[1]])
  }
  if (inherits(args[[2]], "ps_calib")) {
    args[[2]] <- vctrs::vec_data(args[[2]])
  }

  args
}

#' @export
`<.ps_calib` <- function(e1, e2) {
  args <- ps_calib_compare(e1, e2)
  args[[1]] < args[[2]]
}

#' @export
`<=.ps_calib` <- function(e1, e2) {
  args <- ps_calib_compare(e1, e2)
  args[[1]] <= args[[2]]
}

#' @export
`==.ps_calib` <- function(e1, e2) {
  args <- ps_calib_compare(e1, e2)
  args[[1]] == args[[2]]
}

#' @export
`>.ps_calib` <- function(e1, e2) {
  args <- ps_calib_compare(e1, e2)
  args[[1]] > args[[2]]
}

#' @export
`>=.ps_calib` <- function(e1, e2) {
  args <- ps_calib_compare(e1, e2)
  args[[1]] >= args[[2]]
}

#' @export
`!=.ps_calib` <- function(e1, e2) {
  args <- ps_calib_compare(e1, e2)
  args[[1]] != args[[2]]
}

# How a calibration is described: the curve it was fit with, whether that curve
# was smoothed, and, for a matrix of scores, what the fit found: the
# temperature, the coefficients of the multinomial model, or the floor of each
# column. Two calibrations that share a method can still have fitted different
# curves, and the scores of one are not described by the record of the other.
# The count of rows is left out, since row subsets of one fit hold different
# numbers of rows and are still calibrated by the same curve. A `ps_calib`
# carries no positional record, so these fields are the whole of what it
# describes, and they are read through one helper so that the combine, the
# cast, the assignment into a matrix, and the combine of weights compare the
# same thing.
calib_parameters <- function(meta) {
  fields <- c("method", "smooth", "temperature", "coefficients", "floors")

  rlang::set_names(lapply(fields, function(field) meta[[field]]), fields)
}

# The fitted parameters are numbers an optimizer returned, so two records of one
# fit can disagree in the last bits after a round trip through storage or
# arithmetic. Each field is compared up to the tolerance of `all.equal()`, which
# still tells a different method, smoothing, or fit apart. Records of one fit
# are usually identical, and a bind compares every piece of every column, so
# identity is checked first and the slower comparison is left for the rest.
calib_parameters_agree <- function(x, y) {
  x <- calib_parameters(x)
  y <- calib_parameters(y)

  if (identical(x, y)) {
    return(TRUE)
  }

  all(vapply(
    names(x),
    function(field) isTRUE(all.equal(x[[field]], y[[field]])),
    logical(1)
  ))
}

#' @export
vec_ptype2.ps_calib.ps_calib <- function(x, y, ...) {
  x_meta <- ps_calib_meta(x)
  y_meta <- ps_calib_meta(y)

  # Check if calibration parameters match
  if (!calib_parameters_agree(x_meta, y_meta)) {
    warn_incompatible_metadata(
      x,
      y,
      "different calibration parameters"
    )
    return(double())
  }

  # If parameters match, return ps_calib prototype
  new_ps_calib(double(), ps_calib_meta = x_meta)
}

#' @export
vec_ptype2.ps_calib.double <- function(x, y, ...) {
  warn_class_downgrade("ps_calib")
  double()
}

#' @export
vec_ptype2.double.ps_calib <- function(x, y, ...) {
  warn_class_downgrade("ps_calib")
  double()
}

# A cast returns the values it was handed in the type it was handed, and a
# `ps_calib`'s type is the whole description of the calibration. That is the
# comparison `vec_ptype2()` already makes when it refuses to find a common type,
# so the cast makes it too.
#
# `vec_ptype_full()` names the method but not whether the fit was smoothed, so
# two types that differ only in that render identically and the refusal would
# read as a type that cannot be converted to itself. What disagrees is named
# alongside them, the way the combine names it.
#' @export
vec_cast.ps_calib.ps_calib <- function(x, to, ...) {
  # Check if metadata matches
  x_meta <- ps_calib_meta(x)
  to_meta <- ps_calib_meta(to)

  if (!calib_parameters_agree(x_meta, to_meta)) {
    vctrs::stop_incompatible_cast(
      x,
      to,
      x_arg = "",
      to_arg = "",
      details = "different calibration parameters"
    )
  }

  # Return x as-is if metadata matches
  x
}

#' @export
vec_cast.double.ps_calib <- function(x, to, ...) {
  # degrade to numeric
  vec_data(x)
}

#' @export
as.double.ps_calib <- function(x, ...) {
  vec_data(x)
}

# A cast returns the values it was handed in the type it was handed, and how the
# calibration was performed is part of that type, so the description comes from
# the target rather than being invented here.
#' @export
vec_cast.ps_calib.double <- function(x, to, ...) {
  new_ps_calib(
    vec_cast(x, double()),
    ps_calib_meta = sized_calib_record(ps_calib_meta(to), length(x))
  )
}

# The record of a calibrated score matrix counts the rows its scores hold
# (`n_obs`), which is the one thing in it about the object that carries it
# rather than about the calibration, and a subset of the matrix sets it to the
# rows the subset holds. A column of the matrix, and the weights built from one,
# carry the same record, so the count is kept equal to the number of scores or
# weights whenever their number can change: a slice, a combine of pieces, or a
# cast. A row taken twice is held twice, so pieces that overlap count each copy,
# as a subset that repeats a row does. A record without a count, as a binary
# calibration's is, is left as it is.
sized_calib_record <- function(meta, n) {
  if (is.null(meta$n_obs)) {
    return(meta)
  }

  meta$n_obs <- as.integer(n)
  meta
}

# Every slice and combine of `ps_calib` vectors ends in a restore onto the
# prototype, which carries the record of the first piece, so the count is set
# here from the data the result holds.
#' @export
vec_restore.ps_calib <- function(x, to, ...) {
  out <- NextMethod()
  attr(out, "ps_calib_meta") <- sized_calib_record(
    ps_calib_meta(out),
    vec_size(out)
  )
  out
}

# Calibrated propensity scores lie strictly between 0 and 1, so meeting an
# integer in the integers would round every one of them away. The common type is
# the one that holds both sets of values.
#' @export
vec_ptype2.ps_calib.integer <- function(x, y, ...) {
  warn_class_downgrade("ps_calib")
  double()
}

#' @export
vec_ptype2.integer.ps_calib <- function(x, y, ...) {
  warn_class_downgrade("ps_calib")
  double()
}

#' @export
vec_cast.integer.ps_calib <- function(x, to, ...) {
  # A propensity score has no integer to be, so vctrs' own check reports the
  # loss rather than silently rounding it away.
  vec_cast(vec_data(x), integer(), x_arg = "ps_calib")
}

#' @export
vec_cast.ps_calib.integer <- function(x, to, ...) {
  new_ps_calib(as.double(x), ps_calib_meta = ps_calib_meta(to))
}

#' @export
vec_ptype2.psw.ps_calib <- function(x, y, ...) {
  warn_class_downgrade(c("psw", "ps_calib"))
  double()
}

#' @export
vec_ptype2.ps_calib.psw <- function(x, y, ...) {
  warn_class_downgrade(c("ps_calib", "psw"))
  double()
}

#' @export
vec_ptype2.ps_calib.ps_trim <- function(x, y, ...) {
  warn_class_downgrade(c("ps_calib", "ps_trim"))
  double()
}

#' @export
vec_ptype2.ps_trim.ps_calib <- function(x, y, ...) {
  warn_class_downgrade(c("ps_trim", "ps_calib"))
  double()
}

#' @export
vec_ptype2.ps_calib.ps_trunc <- function(x, y, ...) {
  warn_class_downgrade(c("ps_calib", "ps_trunc"))
  double()
}

#' @export
vec_ptype2.ps_trunc.ps_calib <- function(x, y, ...) {
  warn_class_downgrade(c("ps_trunc", "ps_calib"))
  double()
}

#' @export
vec_math.ps_calib <- function(.fn, .x, ...) {
  vec_math_base(.fn, vec_data(.x), ...)
}

#' @export
Summary.ps_calib <- function(..., na.rm = FALSE) {
  .fn <- .Generic
  args <- list(...)
  numeric_args <- lapply(args, vec_data)
  do.call(.fn, c(numeric_args, list(na.rm = na.rm)))
}

#' @export
min.ps_calib <- function(..., na.rm = FALSE) {
  args <- list(...)
  numeric_args <- lapply(args, vec_data)
  do.call("min", c(numeric_args, list(na.rm = na.rm)))
}

#' @export
max.ps_calib <- function(..., na.rm = FALSE) {
  args <- list(...)
  numeric_args <- lapply(args, vec_data)
  do.call("max", c(numeric_args, list(na.rm = na.rm)))
}

#' @export
range.ps_calib <- function(..., na.rm = FALSE) {
  args <- list(...)
  numeric_args <- lapply(args, vec_data)
  do.call("range", c(numeric_args, list(na.rm = na.rm)))
}

#' @export
median.ps_calib <- function(x, na.rm = FALSE, ...) {
  median(vec_data(x), na.rm = na.rm, ...)
}

#' @export
`[.ps_calib` <- function(x, i, ...) {
  # If i is missing, just call NextMethod
  if (missing(i)) {
    return(NextMethod())
  }

  # Get the subset of data using NextMethod to handle vctrs subsetting
  result <- NextMethod()

  # Preserve metadata, with the count of a score matrix's record set to the
  # scores the subset holds
  attr(result, "ps_calib_meta") <- sized_calib_record(
    ps_calib_meta(x),
    length(result)
  )

  result
}

# Base `rbind()` of data frames grows the first frame's columns by assigning the
# later frames' rows past their end, and base `[<-` keeps the target's
# attributes, so the count is set again from what the assignment leaves. A
# calibrated score matrix reaches this method too, by inheritance, and counts
# its rows rather than its cells.
#' @export
`[<-.ps_calib` <- function(x, i, ..., value) {
  out <- NextMethod()
  attr(out, "ps_calib_meta") <- sized_calib_record(
    ps_calib_meta(out),
    if (is.matrix(out)) nrow(out) else length(out)
  )
  out
}

#' @export
print.ps_calib <- function(x, ..., n = NULL) {
  meta <- ps_calib_meta(x)
  n_vals <- length(x)

  # Create header
  cat(sprintf(
    "<ps_calib[%d]; method=%s%s>\n",
    n_vals,
    meta$method,
    if (isTRUE(meta$smooth)) " (smooth)" else ""
  ))

  # Determine how many values to show
  if (is.null(n)) {
    n_print <- getOption("propensity.print_max", default = 10)
  } else {
    n_print <- n
  }

  # Show values
  if (is.infinite(n_print) || n_print >= n_vals) {
    print(vec_data(x))
  } else {
    n_show <- min(n_print, n_vals)
    print(vec_data(x)[seq_len(n_show)])

    if (n_vals > n_show) {
      cat("# ... with", n_vals - n_show, "more values\n")
    }
  }

  invisible(x)
}

# Methods for ps_calib_matrix

# Each column of the frame is a `ps_calib` vector carrying the matrix's record,
# so the weight functions read the frame as they read the matrix.
#' @export
as.data.frame.ps_calib_matrix <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...
) {
  modified_score_matrix_frame(
    x,
    row.names = row.names,
    optional = optional,
    record_attr = "ps_calib_meta",
    build_column = function(values, meta) new_ps_calib(values, meta),
    ...
  )
}

#' @exportS3Method tibble::as_tibble
as_tibble.ps_calib_matrix <- function(x, ...) {
  tibble::as_tibble(as.data.frame(x), ...)
}

# A subset of the rows that keeps every column in its place is still a
# calibrated score matrix, and keeps the class and the record, with the count of
# units it now holds. Anything else, a column dropped, repeated, or moved, a row
# taken as a vector, a single cell, or the matrix indexed as one long vector, is
# no longer the matrix calibration returned, whose columns are the exposure
# levels in order, and comes back as the plain values. A calibration record
# names no positions, so there is nothing to re-index.
#' @export
`[.ps_calib_matrix` <- function(x, i, j, ..., drop = TRUE) {
  values <- plain_score_matrix(x)

  if (nargs() == 2) {
    return(values[i])
  }

  result <- values[i, j, ..., drop = drop]
  if (!is.matrix(result)) {
    return(result)
  }

  if (!missing(j)) {
    columns <- seq_len(ncol(values))
    names(columns) <- colnames(values)
    if (!identical(unname(columns[j]), seq_len(ncol(values)))) {
      return(result)
    }
  }

  meta <- ps_calib_meta(x)
  meta$n_obs <- nrow(result)
  new_ps_calib(result, ps_calib_meta = meta)
}

# Assigning into a calibrated score matrix replaces some scores of one fit, so
# what is assigned must be scores of that fit or plain values. Scores carrying
# the record of another calibration would leave the matrix describing a fit some
# of its rows were never calibrated by, so they are refused as a vctrs cast
# between the two would refuse them, naming what disagrees. A single cell
# assigned with `[[<-` is checked the same way.
#' @export
`[<-.ps_calib_matrix` <- function(x, i, j, ..., value) {
  check_calib_matrix_assignment(x, value)
  NextMethod()
}

#' @export
`[[<-.ps_calib_matrix` <- function(x, i, j, ..., value) {
  check_calib_matrix_assignment(x, value)
  NextMethod()
}

check_calib_matrix_assignment <- function(
  x,
  value,
  call = rlang::caller_env()
) {
  if (
    inherits(value, "ps_calib") &&
      !calib_parameters_agree(ps_calib_meta(value), ps_calib_meta(x))
  ) {
    vctrs::stop_incompatible_cast(
      value,
      x,
      x_arg = "",
      to_arg = "",
      details = "different calibration parameters",
      call = call
    )
  }

  invisible(x)
}

# Transformed scores are no longer propensity scores, so arithmetic,
# comparisons, and math on a calibrated score matrix return what base R returns
# for the plain values, as they do on the vector class. A method of the matrix
# class is found before the comparison methods of `ps_calib`, which read
# vectors.
#' @export
Ops.ps_calib_matrix <- function(e1, e2) {
  if (inherits(e1, "ps_calib_matrix")) {
    e1 <- plain_score_matrix(e1)
  }
  if (nargs() == 1) {
    return(get(.Generic)(e1))
  }
  if (inherits(e2, "ps_calib_matrix")) {
    e2 <- plain_score_matrix(e2)
  }

  get(.Generic)(e1, e2)
}

#' @export
Math.ps_calib_matrix <- function(x, ...) {
  get(.Generic)(plain_score_matrix(x), ...)
}

#' @export
as.double.ps_calib_matrix <- function(x, ...) {
  as.double(plain_score_matrix(x))
}

# The coefficients of a three-level multinomial calibration fit on one line,
# six numbers in all. A fit of more levels has (K - 1) x K of them, too many to
# read in a header, so it reports their dimensions, and `ps_calib_meta()` holds
# the matrix.
calib_coefficient_text <- function(coefficients) {
  if (nrow(coefficients) > 2) {
    return(sprintf(
      "; coef[%d x %d]",
      nrow(coefficients),
      ncol(coefficients)
    ))
  }

  paste0(
    "; coef ",
    paste0(
      rownames(coefficients),
      "=(",
      apply(coefficients, 1, function(row) {
        paste(vapply(row, format, "", digits = 3), collapse = ", ")
      }),
      ")",
      collapse = ", "
    )
  )
}

# The floors of an isotonic calibration, one per level, named up to five
# levels and summarized by their range beyond that.
calib_floor_text <- function(floors) {
  if (length(floors) > 5) {
    return(paste0(
      "; floors in [",
      format(min(floors), digits = 3),
      ", ",
      format(max(floors), digits = 3),
      "]"
    ))
  }

  paste0(
    "; floors ",
    paste0(
      names(floors),
      "=",
      vapply(floors, format, "", digits = 3),
      collapse = ", "
    )
  )
}

# The fitted parameters a method reports in the header, after its name.
calib_matrix_parameter_text <- function(meta) {
  switch(
    meta$method,
    temperature = paste0("; T=", format(meta$temperature, digits = 3)),
    multinomial = calib_coefficient_text(meta$coefficients),
    isoreg = calib_floor_text(meta$floors),
    ""
  )
}

#' @export
print.ps_calib_matrix <- function(x, ..., n = NULL) {
  meta <- ps_calib_meta(x)
  n_rows <- nrow(x)

  cat(sprintf(
    "<ps_calib_matrix[%d x %d]; method=%s%s>\n",
    n_rows,
    ncol(x),
    meta$method,
    calib_matrix_parameter_text(meta)
  ))

  if (is.null(n)) {
    n_print <- getOption("propensity.print_max", default = 10)
  } else {
    n_print <- n
  }

  # The header summarizes the record, and the scores are what is left to show.
  x_print <- plain_score_matrix(x)

  if (is.infinite(n_print) || n_print >= n_rows) {
    print(x_print)
  } else {
    n_show <- min(n_print, n_rows)
    print(x_print[seq_len(n_show), , drop = FALSE])
    cat("# ... with", n_rows - n_show, "more rows\n")
  }

  invisible(x)
}
