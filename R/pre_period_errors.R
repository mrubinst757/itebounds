#' Pre-treatment prediction errors of the working model
#'
#' Returns the pre-treatment prediction errors that [did_bounds()] uses to
#' calibrate the bounds, so that they can be inspected or plotted. For each
#' unit and each pre-treatment period `s`, the error is the unit's observed
#' change over the window, minus the comparison units' average change over the
#' same window (using the same comparison units, covariate adjustment and
#' estimator as [did_bounds()]), oriented so that its sign convention matches
#' the error of the working estimate of the effect (positive when the working
#' model over-states the effect).
#'
#' @inheritParams did_bounds
#' @param horizon The post-treatment period (value of `time`) whose comparison
#'   group is used. Defaults to the first post-treatment period.
#' @param cits_window For `estimator = "cits"`, the number of most recent
#'   pre-treatment periods used for each linear trend (at least 3; `NULL` uses
#'   all). With `"cits"` the errors are out-of-sample extrapolation errors of
#'   the comparative linear-trend model for a step of the horizon's length.
#' @param error_step `"horizon"` (default) uses errors of the same step length
#'   as the post-treatment horizon (what the `"max"`, `"mean_abs"`, `"rms"` and
#'   `"l2"` summaries of [did_bounds()] use by default); `"one"` uses
#'   adjacent-period errors. The two coincide when `horizon` is the first
#'   post-treatment period. Ignored for `estimator = "twfe"`.
#' @param one_step Deprecated; `TRUE` is equivalent to `error_step = "one"` and
#'   `FALSE` to `"horizon"`. If supplied it overrides `error_step`.
#'
#' @return A data frame with columns `unit`, `group`, `period` (the
#'   pre-treatment period), `base_period` (the period the change is measured
#'   from) and `error`.
#'
#' @seealso [did_bounds()]
#'
#' @examples
#' set.seed(1)
#' panel <- simulate_did_panel(n_units = 20, n_pre = 6)
#' e <- pre_period_errors(panel, "unit", "time", "y", "treatment")
#' head(e)
#' # The "max" summary used by did_bounds() is the largest absolute error:
#' tapply(abs(e$error), e$unit, max)[1:3]
#'
#' @export
pre_period_errors <- function(data, unit, time, outcome, treatment,
                              pre_period_end = NULL, horizon = NULL,
                              estimator = c("fd", "twfe", "cits"),
                              cits_window = NULL,
                              covariates = NULL,
                              covariate_method = c("linear", "stratified"),
                              treated_target = c("never", "last_period_off"),
                              control_target = c("always", "switch_on"),
                              versions = c("pooled", "assumed"),
                              assumed_version = NULL,
                              carryover = NULL, error_step = c("horizon", "one"),
                              one_step = NULL) {
  estimator <- match.arg(estimator)
  error_step <- match.arg(error_step)
  covariate_method <- match.arg(covariate_method)
  treated_target <- match.arg(treated_target)
  control_target <- match.arg(control_target)
  versions <- match.arg(versions)
  if (versions == "assumed" && is.null(assumed_version)) {
    stop("`assumed_version` is required when `versions = \"assumed\"`.",
         call. = FALSE)
  }
  prep <- dd_prepare(data, unit, time, outcome, treatment, covariates,
                     pre_period_end, post_periods = horizon)
  t_idx <- prep$post[1L]
  if (!is.null(horizon) && length(horizon) != 1L) {
    stop("`horizon` must be a single post-treatment period.", call. = FALSE)
  }
  k <- t_idx - prep$T0
  if (is.null(one_step)) one_step <- (k == 1L || error_step == "one")
  w <- dd_window(prep, t_idx, carryover)
  unit_lab <- as.character(prep$units)
  T0 <- prep$T0

  out <- list()
  for (i in seq_along(prep$units)) {
    if (anyNA(w$Dwin[i, ]) || is.na(prep$Y[i, T0])) next
    g <- dd_groups(w, i, unit_lab, treated_target, control_target, versions,
                   assumed_version)
    comp <- g$groups[[1L]]
    if (length(comp) == 0L) next
    if (estimator == "cits") {
      mm <- colMeans(prep$Y[comp, , drop = FALSE], na.rm = TRUE)
      gap <- prep$Y[i, ] - mm
      kk <- if (one_step) 1L else k
      ce <- dd_cits_errors(gap, kk, T0,
                           if (is.null(cits_window)) Inf else cits_window,
                           g$side)
      s <- ce$s
      b <- s - kk
      err <- ce$u
    } else if (estimator == "fd") {
      step <- if (one_step) 1L else k
      s <- if (T0 >= step + 1L) seq.int(step + 1L, T0) else integer(0)
      b <- s - step
      err <- NULL
    } else {
      s <- seq_len(T0 - 1L)
      b <- rep(T0, length(s))
      err <- NULL
    }
    if (length(s) == 0L) next
    if (is.null(err)) {
      err <- dd_errors(prep, i, comp, g$side, k, estimator, covariate_method,
                       one_step = one_step)
    }
    out[[length(out) + 1L]] <- data.frame(
      unit = prep$units[i],
      group = if (g$side > 0) "treated" else "control",
      period = prep$times[s], base_period = prep$times[b], error = err,
      stringsAsFactors = FALSE)
  }
  if (length(out) == 0L) {
    stop("No pre-treatment errors could be computed.", call. = FALSE)
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

#' Tipping points for state-specific bounds
#'
#' For each unit and post-treatment period, the tipping point is the smallest
#' value of the sensitivity parameter \eqn{Z} at which the bounds from
#' [did_bounds()] contain zero, so that the sign of the effect can no longer be
#' determined. Larger values mean that the sign is more robust to violations of
#' the working model's assumptions. For summaries based on the size of the
#' pre-treatment errors it equals \eqn{|\hat\psi_i| / \text{scale}} where
#' `scale` is the summary \eqn{f} of the pre-treatment errors; it is `Inf` if the errors are exactly zero but the
#' estimate is not, and `0` if the estimate is zero.
#'
#' @param x A `"itebounds"` object returned by [did_bounds()].
#'
#' @return A data frame with one row per unit and post-treatment period and
#'   columns `unit`, `time`, `group`, `estimate` and `tipping_point` (the
#'   smallest `z`, or, if `did_bounds()` was called with a fixed `tau`, the
#'   smallest half-width `tau`).
#'
#' @seealso [did_bounds()]
#'
#' @examples
#' set.seed(1)
#' panel <- simulate_did_panel(n_units = 20, n_pre = 6)
#' res <- did_bounds(panel, "unit", "time", "y", "treatment")
#' head(tipping_point(res))
#'
#' @export
tipping_point <- function(x) {
  if (!inherits(x, "itebounds")) {
    stop("`x` must be an object returned by did_bounds().", call. = FALSE)
  }
  key <- paste(x$unit, x$time, sep = "\r")
  keep <- !duplicated(key)
  data.frame(unit = x$unit[keep], time = x$time[keep], group = x$group[keep],
             estimate = x$estimate[keep], tipping_point = x$tipping_point[keep],
             stringsAsFactors = FALSE, row.names = NULL)
}
