#' Bounds on state-specific treatment effects
#'
#' Computes, for every unit in a panel, a unit-level difference-in-differences
#' working estimate of the state-specific treatment effect
#' \eqn{\psi_i = Y_i(1) - Y_i(0)} and bounds around it whose width is calibrated
#' by the working model's own prediction errors in the pre-treatment periods.
#'
#' @details
#' **Working estimate.** Let \eqn{T_0} be the final pre-treatment period and
#' \eqn{t} a post-treatment period. For a *treated* unit the counterfactual is
#' the untreated outcome, predicted as
#' \eqn{\hat Y_{it}(0) = Y_{iT_0} + \bar B_{0}}, where \eqn{\bar B_0} is the
#' average change \eqn{Y_{jt} - Y_{jT_0}} among comparison units \eqn{j} (those
#' with the counterfactual treatment history; for a simple design, the
#' untreated units). The working estimate is
#' \eqn{\hat\psi_{i} = Y_{it} - \hat Y_{it}(0)}. For an *untreated* unit the
#' counterfactual is the treated outcome, predicted from the treated units'
#' average change, and \eqn{\hat\psi_i = \hat Y_{it}(1) - Y_{it}}. Under
#' parallel trends \eqn{\hat\psi_i = \psi_i}; the bounds instead allow for
#' violations.
#'
#' **Calibration.** With `norm = "max"` (the default), `"mean_abs"`, `"rms"` or
#' `"l2"` (or a user-supplied `summary_fun`), the half-width of the bound is
#' \eqn{\tau_i = Z \, f(\tilde\epsilon_i)}, where \eqn{\tilde\epsilon_i} collects
#' the working model's prediction errors in the pre-treatment periods (for an
#' \eqn{k}-period-ahead post period, the errors of the \eqn{k}-period-change
#' version of the same model) and \eqn{f} is a *summary function* mapping the
#' errors to a nonnegative number. \eqn{f} should be positively homogeneous,
#' \eqn{f(c\,x) = |c|\,f(x)}, so that bounds rescale with the outcome; it need
#' not be a norm. Average- or maximum-type summaries (largest absolute error,
#' mean absolute error, root mean square error) have the same interpretation
#' for any number of pre-treatment periods, whereas `"l2"` (the Euclidean norm)
#' grows with the number of periods and is provided for completeness. Here
#' \eqn{Z} is a sensitivity parameter: `z_treated` for treated units and
#' `z_control` for untreated units. The bound is
#' \eqn{[\hat\psi_i - \tau_i, \hat\psi_i + \tau_i]}. It is valid whenever
#' \eqn{\tau_i} is at least the (unknown) absolute error of the counterfactual
#' prediction; the paper recommends `z_control > z_treated` because the
#' pre-treatment errors are informative about the error of predicting the
#' untreated outcome rather than the treated outcome.
#'
#' With `norm = "max_diff"` the error is instead bounded by a
#' relative-magnitudes restriction on consecutive errors (Rambachan and Roth
#' 2023): the post-treatment error equals the final pre-treatment error plus or
#' minus \eqn{Z} times the largest absolute change between consecutive
#' pre-treatment errors. For a post-treatment period \eqn{k} steps after
#' \eqn{T_0} the one-step errors are assumed to drift by at most that amount per
#' step, so the cumulative error is within
#' \eqn{k e_{T_0} \pm Z\, m\, k(k+1)/2}, where \eqn{e_{T_0}} is the final
#' pre-treatment one-step error and \eqn{m} the largest absolute consecutive
#' change. For \eqn{k = 1} this is the "final error plus or minus \eqn{Z} times
#' the maximum difference" rule of the paper.
#'
#' **Restrictions on how the errors evolve (Rambachan-Roth type).** Let \eqn{e}
#' denote the series of the working model's pre-treatment errors (the one-step
#' errors for the first-difference estimator; for the TWFE estimator the
#' long-difference errors relative to \eqn{T_0}, i.e., event-study coefficients,
#' with the reference period's error of zero appended). The `"max"`-type summaries
#' bound the *level* of the post-treatment error by (a multiple of) the size of
#' the pre-treatment errors. The following options instead restrict how the
#' error series *changes* after \eqn{T_0}, in the spirit of the relative
#' magnitudes and smoothness restrictions of Rambachan and Roth (2023), and
#' accumulate the restriction over the \eqn{k} periods between \eqn{T_0} and
#' the post-treatment period:
#' \describe{
#'   \item{`"max_diff"`}{First-order relative magnitudes: each post-treatment
#'     change in the error is at most `Z` times the largest pre-treatment change
#'     in the error. For TWFE this is exactly the relative-magnitudes
#'     restriction of Rambachan and Roth on the event-study biases (set
#'     `include_reference = TRUE` to include the change into the reference
#'     period, as they do): the post-treatment bias lies within \eqn{\pm Z m_1 k}.
#'     For first differences the paper's analogue applies: the bias lies within
#'     \eqn{k e_{T_0} \pm Z m_1 k(k+1)/2}.}
#'   \item{`"max_diff2"`}{Second-order relative magnitudes ("trends in the
#'     trends"): each post-treatment second difference of the error series is
#'     at most `Z` times the largest pre-treatment second difference \eqn{m_2},
#'     starting from the last pre-treatment change \eqn{a_0 = e_{T_0}-e_{T_0-1}}.
#'     TWFE: bias within \eqn{k a_0 \pm Z m_2 k(k+1)/2}. First differences:
#'     within \eqn{k e_{T_0} + a_0 k(k+1)/2 \pm Z m_2 k(k+1)(k+2)/6}.}
#'   \item{`"sd"`}{Smoothness with an absolute bound: as `"max_diff2"` but the
#'     second differences are bounded by `Z` itself (the smoothness parameter
#'     \eqn{M} of Rambachan and Roth) rather than by a multiple of the
#'     pre-treatment second differences, so only the last pre-treatment change
#'     is needed. `Z = 0` extrapolates the last pre-treatment trend in the error
#'     linearly. Unlike Rambachan and Roth's \eqn{\Delta^{SD}}, only the
#'     post-treatment second differences are restricted by default (see
#'     `sd_include_pre`), so the set is never empty.}
#'   \item{`"max_step"`}{(First differences only.) Each post-treatment one-step
#'     error is bounded in absolute value by `Z` times the largest pre-treatment
#'     one-step error, so the cumulative bias over \eqn{k} steps lies within
#'     \eqn{\pm Z \max|u|\,k}. This accumulates the level restriction step by
#'     step, unlike `"max"`, which uses \eqn{k}-step errors.}
#' }
#' In all of these, `z_treated` and `z_control` multiply the same quantities as
#' for the other summaries, the tipping point is the smallest `z` at which the
#' bounds contain zero, and the shift is the extrapolated bias.
#'
#' With `tau` supplied, no pre-treatment data are used: the bound is
#' \eqn{\hat\psi_i \pm \tau}. This is the appropriate fallback when only one
#' pre-treatment period is available.
#'
#' **Autoregressive calibration (experimental).** With `norm = "ar"` (first-difference
#' estimator only) the one-step pre-treatment errors \eqn{e_s} of each unit are
#' modelled as a stationary AR(`ar_order`) process with a mean, fitted by
#' conditional least squares. The cumulative error of the post-treatment
#' working estimate over the \eqn{k} steps after \eqn{T_0} is forecast by the
#' model; its forecast mean is the center shift and \eqn{Z} multiplies the
#' standard deviation of its forecast error,
#' \eqn{\hat\sigma \sqrt{\sum_{n=0}^{k-1} c_n^2}} with
#' \eqn{c_n=\sum_{l\le n}\psi_l} and \eqn{\psi_l} the MA(\eqn{\infty})
#' weights, so the bound is
#' \eqn{\hat\psi_i - \hat m_k \pm Z\,\hat\sigma_k}. Unlike the worst-case
#' summaries, this models the time-series evolution of the violations of parallel
#' trends (suggested in the paper's Discussion for long pre-treatment series);
#' it relies on the AR model being correctly specified for that series and on
#' there being enough pre-treatment periods (at least `ar_order + 3`).
#' This option is experimental: `Z` multiplies a forecast standard deviation
#' rather than an observed pre-treatment error summary, so it is not on the
#' same scale as for the other rules; the forecast ignores the uncertainty in
#' the estimated AR coefficients and mean, which can be large with few
#' pre-treatment periods; and it models the one-step errors, so the
#' cumulative error is treated as an integrated process.
#'
#' **Estimators.** `estimator = "fd"` (default) uses changes between adjacent
#' periods for the pre-treatment errors (the first-differences estimator of the
#' paper). `estimator = "twfe"` uses long differences relative to the final
#' pre-treatment period; for each unit this equals the event-study coefficients
#' of a two-way fixed effects regression of the unit and the comparison units on
#' unit and period effects, with the final pre-treatment period as reference
#' (balanced panels). `estimator = "cits"` replaces the parallel-trends working
#' model by a comparative interrupted time-series model: the gap between the
#' unit and the average of its comparison units is extrapolated from a linear
#' trend fitted to the most recent `cits_window` pre-treatment periods (all by
#' default), and the counterfactual is the comparison average plus the
#' extrapolated gap. The first-difference estimator is the special case of a
#' constant gap. The pre-treatment errors are out-of-sample: the error in
#' period \eqn{s} is the error of extrapolating from periods up to \eqn{s-k}
#' (at least three periods are needed to fit the trend), so `cits` needs
#' `3 + k` pre-treatment periods for a horizon of \eqn{k}; it supports the
#' summaries `"max"`, `"mean_abs"`, `"rms"` and `"l2"` and no covariates. With
#' `"twfe"` and `norm = "max_diff"` the radius is
#' \eqn{Z\,m\,k} with no center shift, because the long-difference error is zero
#' by construction at \eqn{T_0}.
#'
#' **Covariates.** If `covariates` are supplied, the comparison units' average
#' change is replaced by a covariate-specific one, and the same adjustment is
#' applied in every pre-treatment period. `covariate_method = "stratified"`
#' averages over comparison units with exactly the focal unit's covariate
#' values (suitable for a few discrete covariates); `"linear"` regresses the
#' comparison units' changes on the covariates (with an intercept) and predicts
#' at the focal unit's covariates (requires more comparison units than
#' covariates plus one). Covariates are taken at the final pre-treatment period.
#'
#' **Coarsened treatments.** The `treatment` column may take several positive
#' values (treatment versions; 0 means untreated). By default histories are
#' coarsened to treated/untreated (`versions = "pooled"`), so an untreated
#' unit's counterfactual is predicted from all treated units, which is a
#' mixture of versions. If the version a given untreated unit would adopt is
#' known, give it in `assumed_version` and use `versions = "assumed"` to
#' restrict the comparison to treated units with exactly that version. With
#' `versions = "union"` bounds are computed separately for every treatment
#' version present among the treated comparison units and the union of the
#' intervals is returned (`estimate` is then `NA`); this is valid under the
#' weaker assumption that the version is one of the observed ones, but more
#' conservative. For treated units the counterfactual is always the untreated
#' outcome and `versions` has no effect.
#'
#' **Multiple post-treatment periods and staggered adoption.** If `treatment`
#' varies over time, each unit's treatment history over the periods after
#' `pre_period_end` up to \eqn{t} determines the comparison group: a treated
#' unit is compared with units whose history is the counterfactual history
#' (never treated up to \eqn{t}, i.e., not-yet-treated units, when
#' `treated_target = "never"`; the same history except for the final period when
#' `"last_period_off"`), and an untreated unit with units whose history is
#' always treated since the first post-treatment period (`control_target =
#' "always"`) or switched on exactly at \eqn{t} (`"switch_on"`). If
#' `carryover = l`, only the last `l + 1` periods of each history are used,
#' which enlarges the comparison groups (`carryover = 0` is "no carryover
#' effects"). Units with no valid comparison units get `NA` and a warning.
#'
#' @param data A long panel data frame, one row per unit and period.
#' @param unit,time,outcome,treatment Names of the columns holding the unit
#'   identifier, a numeric period (e.g., year), a numeric outcome, and the
#'   treatment value (0 = untreated; positive integers = treated, optionally
#'   versions). Treatment may be constant within unit (a unit-level adopter
#'   indicator) or vary over time.
#' @param pre_period_end Final pre-treatment period (a value of `time`). The
#'   default is the period before the first period in which any unit has a
#'   positive treatment value.
#' @param post_periods Post-treatment periods to evaluate; the default is all
#'   periods after `pre_period_end`.
#' @param z_treated,z_control Numeric vectors of non-negative sensitivity
#'   parameters for treated and untreated units; they are paired element-wise
#'   (the same length is required), so the \eqn{j}th value of each is used in
#'   the \eqn{j}th set of bounds. `z_control` defaults to `z_treated`.
#' @param norm The summary function \eqn{f} of the pre-treatment errors (or the
#'   rule for how they are used): `"max"`
#'   (largest absolute error), `"mean_abs"`, `"rms"` (root mean square),
#'   `"l2"` (Euclidean norm), `"max_diff"` (first-order relative magnitudes),
#'   `"max_diff2"` (second-order relative magnitudes), `"sd"` (smoothness with
#'   absolute bound `z`), `"max_step"` (level bound accumulated per step) or
#'   `"ar"` (autoregressive forecast of the error); see Details. With
#'   `"max_diff"` and fewer than three pre-treatment periods the function warns
#'   and uses `"max"`; the other rules need `max_diff2`: 4 (first differences)
#'   or 3 (TWFE), `sd`: 3 or 2, and `max_step`: 2 pre-treatment periods.
#' @param estimator `"fd"` (first differences; default), `"twfe"` (long
#'   differences) or `"cits"` (comparative linear trend); see Details.
#' @param summary_fun Optional user-supplied summary function \eqn{f}: a
#'   function taking the numeric vector of pre-treatment errors and returning a
#'   single nonnegative number. It must be positively homogeneous
#'   (\eqn{f(c\,x) = |c| f(x)}); this is checked on a test vector. If supplied,
#'   `norm` is ignored and the half-width is `z * summary_fun(errors)`.
#' @param error_step Which pre-treatment errors the level summaries (`"max"`,
#'   `"mean_abs"`, `"rms"`, `"l2"` and `summary_fun`) are applied to, for a
#'   post-treatment period `k` steps after the final pre-treatment period.
#'   `"horizon"` (default) uses errors of the same step length `k`, i.e., the
#'   errors of the `k`-period-change version of the working model, so the
#'   calibration matches the post-treatment prediction task. `"one"` uses
#'   adjacent-period (one-step) errors at every horizon, so the half-width does
#'   not grow with `k` unless the one-step errors do; it uses more errors but
#'   ignores that the post-treatment estimate spans `k` steps. The two coincide
#'   for `k = 1`. In neither case is the summary multiplied by `k`. Ignored for
#'   `estimator = "twfe"` (long-difference errors) and for the rules that model
#'   how the errors evolve (`"max_diff"`, `"max_diff2"`, `"sd"`,
#'   `"max_step"`, `"ar"`), which use one-step errors by construction.
#' @param ar_order Order of the autoregressive model for `norm = "ar"`
#'   (default 1).
#' @param include_reference For `estimator = "twfe"` with `norm = "max_diff"`:
#'   whether the change into the reference period (from the last
#'   pre-treatment coefficient to zero) is included when computing the largest
#'   pre-treatment change, as in Rambachan and Roth. The default `FALSE`
#'   reproduces the event-study implementation of the paper's application.
#' @param sd_include_pre For `norm = "sd"`: if `TRUE`, the smoothness bound
#'   `M = z` must also hold for the pre-treatment second differences (including
#'   the change into the reference period), as in Rambachan and Roth's
#'   `Delta^SD`. Values of `z` below the largest pre-treatment second
#'   difference then give an empty identified set and `NA` bounds, and the
#'   tipping point is at least that largest second difference. The default
#'   `FALSE` restricts only the post-treatment second differences, so the set
#'   is never empty.
#' @param cits_window For `estimator = "cits"`, the number of most recent
#'   pre-treatment periods used to fit each linear trend (at least 3);
#'   `NULL` (default) uses all available. The error for period \eqn{s} is
#'   calibrated by fitting the trend to periods up to \eqn{s-k} only, so with
#'   `NULL` these fits use fewer periods (3, 4, ...) than the final fit, which
#'   uses all pre-treatment periods; this tends to make the calibration
#'   conservative. A window `w` caps the training size in both, so the
#'   pseudo-forecasts with \eqn{s \ge w + k} use exactly as many periods as
#'   the final fit. The number of calibration errors is
#'   \eqn{T_0 - k - 2} regardless of `w`; a smaller `w` makes the trend more
#'   local but noisier.
#' @param tau Optional fixed half-width (a single number, or a vector named by
#'   unit). If supplied, pre-treatment data are not used and `z_treated`,
#'   `z_control` and `norm` are ignored.
#' @param covariates Optional character vector of numeric unit-level covariate
#'   columns.
#' @param covariate_method `"linear"` (default) or `"stratified"`.
#' @param treated_target For treated units, the counterfactual history:
#'   `"never"` (default) or `"last_period_off"`.
#' @param control_target For untreated units, the counterfactual history:
#'   `"always"` (default) or `"switch_on"`.
#' @param versions How to treat multiple treatment versions for untreated
#'   units: `"pooled"` (default), `"assumed"` or `"union"`.
#' @param assumed_version For `versions = "assumed"`, a numeric vector, named
#'   by unit, giving the version each untreated unit is assumed to adopt.
#'   Untreated units without an entry use the pooled comparison.
#' @param carryover Optional non-negative integer: number of lagged treatment
#'   periods that can affect the current outcome. `NULL` (default) uses the
#'   full history since `pre_period_end`.
#'
#' @return An object of class `"itebounds"` (a data frame) with one row per
#'   unit, post-treatment period and pair of sensitivity parameters, with
#'   columns:
#'   \describe{
#'     \item{`unit`, `time`}{Unit identifier and post-treatment period.}
#'     \item{`group`}{`"treated"` if the unit is treated in the window,
#'       `"control"` otherwise.}
#'     \item{`history`, `counterfactual`}{Observed and counterfactual treatment
#'       histories (coarsened, `_`-separated) used to select comparison units.}
#'     \item{`version`}{Label of the comparison version (`"pooled"`, the
#'       assumed version, or `"union"`).}
#'     \item{`z_set`}{Index of the pair of sensitivity parameters
#'       (`z_treated[z_set]`, `z_control[z_set]`).}
#'     \item{`estimate`}{The working estimate \eqn{\hat\psi_i}.}
#'     \item{`z`}{Sensitivity parameter applied (`NA` if `tau` is fixed).}
#'     \item{`tau`}{Half-width of the bound.}
#'     \item{`shift`}{Center shift: bounds are \eqn{\hat\psi - \text{shift}
#'       \pm \tau}; zero except with `norm = "max_diff"`.}
#'     \item{`lower`, `upper`}{The bound.}
#'     \item{`sign`}{`"positive"` if `lower > 0`, `"negative"` if
#'       `upper < 0`, otherwise `"inconclusive"`.}
#'     \item{`tipping_point`}{Smallest `z` for which the bound contains zero
#'       (or, with fixed `tau`, the smallest `tau`).}
#'     \item{`error_scale`}{Half-width per unit of `z`.}
#'     \item{`n_comparison`, `n_errors`}{Number of comparison units and of
#'       pre-treatment errors used.}
#'   }
#'   The settings used are stored in the `"settings"` attribute.
#'
#' @references
#' Rambachan, A. and Roth, J. (2023). A more credible approach to parallel
#' trends. *Review of Economic Studies*.
#'
#' @seealso [pre_period_errors()], [tipping_point()], [simulate_did_panel()]
#'
#' @examples
#' set.seed(1)
#' panel <- simulate_did_panel(n_units = 30, n_pre = 6)
#' res <- did_bounds(panel, unit = "unit", time = "time", outcome = "y",
#'                   treatment = "treatment")
#' head(res)
#' summary(res)
#' tipping_point(res)
#'
#' # Larger sensitivity parameter for untreated units, as recommended
#' did_bounds(panel, "unit", "time", "y", "treatment",
#'            z_treated = c(1, 2), z_control = c(2, 4))
#'
#' # No pre-treatment data needed: fixed half-width
#' did_bounds(panel, "unit", "time", "y", "treatment", tau = 0.5)
#'
#' @export
did_bounds <- function(data, unit, time, outcome, treatment,
                       pre_period_end = NULL, post_periods = NULL,
                       z_treated = c(1, 1.5, 2), z_control = z_treated,
                       norm = c("max", "mean_abs", "rms", "l2", "max_diff", "max_diff2",
                                "max_step", "sd", "ar"),
                       summary_fun = NULL,
                       error_step = c("horizon", "one"),
                       estimator = c("fd", "twfe", "cits"),
                       ar_order = 1L, cits_window = NULL, include_reference = FALSE,
                       sd_include_pre = FALSE,
                       tau = NULL,
                       covariates = NULL,
                       covariate_method = c("linear", "stratified"),
                       treated_target = c("never", "last_period_off"),
                       control_target = c("always", "switch_on"),
                       versions = c("pooled", "assumed", "union"),
                       assumed_version = NULL,
                       carryover = NULL) {
  norm_given <- !missing(norm)
  norm <- match.arg(norm)
  estimator <- match.arg(estimator)
  error_step <- match.arg(error_step)
  if (!is.null(summary_fun)) {
    dd_check_summary(summary_fun)
    if (norm_given && is.null(tau)) {
      warning("`norm` is ignored because `summary_fun` was supplied.",
              call. = FALSE)
    }
    norm <- "custom"
  }
  covariate_method <- match.arg(covariate_method)
  treated_target <- match.arg(treated_target)
  control_target <- match.arg(control_target)
  versions <- match.arg(versions)

  z_treated <- dd_check_z(z_treated, "z_treated")
  z_control <- dd_check_z(z_control, "z_control")
  if (length(z_treated) != length(z_control)) {
    stop("`z_treated` and `z_control` must have the same length.",
         call. = FALSE)
  }
  if (any(z_control < z_treated)) {
    warning("`z_control` is smaller than `z_treated` for some pairs; the ",
            "paper recommends larger sensitivity parameters for untreated ",
            "units.", call. = FALSE)
  }
  if (!is.null(carryover) &&
      (length(carryover) != 1L || !is.numeric(carryover) ||
       carryover < 0 || carryover != round(carryover))) {
    stop("`carryover` must be a single non-negative integer or NULL.",
         call. = FALSE)
  }
  if (!is.null(tau) && (!is.numeric(tau) || anyNA(tau) || any(tau < 0))) {
    stop("`tau` must be non-negative numeric.", call. = FALSE)
  }
  if (versions == "assumed" && is.null(assumed_version)) {
    stop("`assumed_version` is required when `versions = \"assumed\"`.",
         call. = FALSE)
  }
  if (length(ar_order) != 1L || !is.numeric(ar_order) || ar_order < 1 ||
      ar_order != round(ar_order)) {
    stop("`ar_order` must be a positive integer.", call. = FALSE)
  }
  if (!is.null(cits_window) &&
      (length(cits_window) != 1L || !is.numeric(cits_window) ||
       cits_window < 3 || cits_window != round(cits_window))) {
    stop("`cits_window` must be NULL or an integer of at least 3.",
         call. = FALSE)
  }
  if (is.null(tau)) {
    if (norm == "ar" && !isTRUE(getOption("itebounds.ar_note_shown")) &&
        !identical(Sys.getenv("TESTTHAT"), "true")) {
      message("`norm = \"ar\"` is experimental; see ?did_bounds.")
      options(itebounds.ar_note_shown = TRUE)
    }
    if (norm == "ar" && estimator != "fd") {
      stop("`norm = \"ar\"` requires `estimator = \"fd\"`.", call. = FALSE)
    }
    if (estimator == "cits" &&
        !norm %in% c("max", "mean_abs", "rms", "l2", "custom")) {
      stop("`estimator = \"cits\"` supports the norms \"max\", \"mean_abs\", ",
           "\"rms\" and \"l2\".", call. = FALSE)
    }
    if (norm == "max_step" && estimator != "fd") {
      stop("`norm = \"max_step\"` requires `estimator = \"fd\"`.", call. = FALSE)
    }
  }
  if (estimator == "cits" && !is.null(covariates)) {
    stop("Covariate adjustment is not available with `estimator = \"cits\"`.",
         call. = FALSE)
  }

  prep <- dd_prepare(data, unit, time, outcome, treatment, covariates,
                     pre_period_end, post_periods)
  Y <- prep$Y
  T0 <- prep$T0
  units <- prep$units
  unit_lab <- as.character(units)

  if (!is.null(tau) && length(tau) > 1L) {
    if (is.null(names(tau)) || !all(unit_lab %in% names(tau))) {
      stop("A vector `tau` must be named by unit and cover every unit.",
           call. = FALSE)
    }
  }

  # Check that enough pre-treatment periods are available for the calibration
  if (is.null(tau)) {
    if (norm == "max_diff" && T0 < 3L) {
      warning("Fewer than three pre-treatment periods; \"max_diff\" needs at ",
              "least two pre-treatment errors. Using norm = \"max\".",
              call. = FALSE)
      norm <- "max"
    }
    kmax <- max(prep$post) - T0
    needed <- switch(
      norm,
      max_diff = 3L,
      max_diff2 = if (estimator == "fd") 4L else 3L,
      sd = if (estimator == "fd") 3L else 2L,
      max_step = 2L,
      ar = ar_order + 3L,
      if (estimator == "cits") 3L + kmax else
        if (estimator == "fd") kmax + 1L else 2L)
    if (T0 < needed) {
      stop("Not enough pre-treatment periods to calibrate the bounds for ",
           "the longest post-treatment horizon (have ", T0, ", need ", needed,
           "). Supply `tau`, evaluate shorter horizons, or use ",
           "norm = \"max_diff\".", call. = FALSE)
    }
  }

  rows <- list()
  n_no_comp <- 0L
  n_assumed_missing <- 0L

  for (t_idx in prep$post) {
    w <- dd_window(prep, t_idx, carryover)

    for (i in seq_along(units)) {
      if (anyNA(w$Dwin[i, ]) || is.na(Y[i, t_idx]) || is.na(Y[i, T0])) {
        next
      }
      g <- dd_groups(w, i, unit_lab, treated_target, control_target,
                     versions, assumed_version)
      if (g$assumed_missing) n_assumed_missing <- n_assumed_missing + 1L

      comps <- lapply(g$groups, function(cm) {
        dd_component(prep, i, t_idx, cm, g$side, estimator, norm,
                     covariate_method, ar_order, cits_window,
                     include_reference, summary_fun, error_step,
                     sd_include_pre)
      })
      if (all(vapply(comps, function(cc) is.na(cc$estimate), logical(1)))) {
        n_no_comp <- n_no_comp + 1L
      }

      treated_side <- g$side > 0
      rows[[length(rows) + 1L]] <- dd_rows(
        unit = units[i], time = prep$times[t_idx],
        group = if (treated_side) "treated" else "control",
        history = g$history, counterfactual = g$target_key,
        comps = comps, labels = names(g$groups),
        union = !treated_side && versions == "union" && length(g$groups) > 1L,
        z = if (treated_side) z_treated else z_control,
        tau = if (is.null(tau)) NULL else
          if (length(tau) == 1L) unname(tau) else unname(tau[unit_lab[i]]))
    }
  }

  if (n_no_comp > 0L) {
    warning(n_no_comp, " unit-period(s) had no valid comparison units or ",
            "missing data; their estimates and bounds are NA.",
            call. = FALSE)
  }
  if (n_assumed_missing > 0L) {
    warning(n_assumed_missing, " untreated unit-period(s) had no entry in ",
            "`assumed_version`; the pooled comparison was used.",
            call. = FALSE)
  }
  if (length(rows) == 0L) {
    stop("No unit-period could be evaluated.", call. = FALSE)
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "settings") <- list(
    unit = unit, time = time, outcome = outcome, treatment = treatment,
    pre_period_end = prep$times[T0], post_periods = prep$times[prep$post],
    z_treated = z_treated, z_control = z_control, norm = norm,
    estimator = estimator, ar_order = ar_order, cits_window = cits_window,
    include_reference = include_reference, error_step = error_step,
    sd_include_pre = sd_include_pre,
    tau = tau, covariates = covariates,
    covariate_method = covariate_method, treated_target = treated_target,
    control_target = control_target, versions = versions,
    carryover = carryover)
  class(out) <- c("itebounds", "data.frame")
  out
}

#' Assemble output rows for one unit and post-treatment period
#' @keywords internal
#' @noRd
dd_rows <- function(unit, time, group, history, counterfactual, comps, labels,
                    union, z, tau) {
  nz <- length(z)
  sign_of <- function(lo, up) {
    ifelse(is.na(lo) | is.na(up), NA_character_,
           ifelse(lo > 0, "positive", ifelse(up < 0, "negative",
                                             "inconclusive")))
  }
  bounds_one <- function(cc) {
    if (is.null(tau)) {
      tau_z <- z * cc$scale
      tip <- dd_tipping(cc$estimate, cc$shift, cc$scale)
      if (!is.null(cc$pre_curv) && !is.na(cc$pre_curv)) {
        # sd_include_pre: M = z must also bound the pre-period second
        # differences; otherwise the identified set is empty.
        tau_z[z < cc$pre_curv] <- NA_real_
        tip <- max(tip, cc$pre_curv)
      }
    } else {
      tau_z <- rep(tau, nz)
      tip <- abs(cc$estimate - cc$shift)
    }
    list(tau = tau_z, lower = cc$estimate - cc$shift - tau_z,
         upper = cc$estimate - cc$shift + tau_z, tip = tip)
  }
  if (union) {
    bs <- lapply(comps, bounds_one)
    lower <- do.call(pmin, lapply(bs, `[[`, "lower"))
    upper <- do.call(pmax, lapply(bs, `[[`, "upper"))
    tips <- vapply(bs, `[[`, numeric(1), "tip")
    tip <- if (all(is.na(tips))) NA_real_ else min(tips, na.rm = TRUE)
    data.frame(
      unit = unit, time = time, group = group, history = history,
      counterfactual = counterfactual, version = "union", z_set = seq_len(nz),
      estimate = NA_real_, z = if (is.null(tau)) z else rep(NA_real_, nz),
      tau = NA_real_, shift = NA_real_, lower = lower, upper = upper,
      sign = sign_of(lower, upper), tipping_point = tip,
      error_scale = NA_real_,
      n_comparison = sum(vapply(comps, function(cc) cc$n_comp, numeric(1))),
      n_errors = min(vapply(comps, function(cc) cc$n_errors, numeric(1))),
      stringsAsFactors = FALSE)
  } else {
    cc <- comps[[1L]]
    b <- bounds_one(cc)
    data.frame(
      unit = unit, time = time, group = group, history = history,
      counterfactual = counterfactual, version = labels[1L], z_set = seq_len(nz),
      estimate = cc$estimate, z = if (is.null(tau)) z else rep(NA_real_, nz),
      tau = b$tau, shift = cc$shift, lower = b$lower, upper = b$upper,
      sign = sign_of(b$lower, b$upper), tipping_point = b$tip,
      error_scale = cc$scale, n_comparison = cc$n_comp,
      n_errors = cc$n_errors, stringsAsFactors = FALSE)
  }
}
