#' Key for a treatment history
#' @keywords internal
#' @noRd
dd_key <- function(v) paste(v, collapse = "_")

#' Average change among comparison units
#'
#' Returns the average change in the outcome between periods `b` and `s` among
#' the comparison units `comp`, optionally adjusted for covariates so that it
#' is specific to the focal unit `i`.
#'
#' @param Y Outcome matrix (units by periods).
#' @param X Covariate matrix (units by covariates) or `NULL`.
#' @param i Row index of the focal unit.
#' @param comp Row indices of the comparison units.
#' @param s,b Column indices of the later and earlier periods.
#' @param cov_method `"linear"` (regress the comparison units' changes on the
#'   covariates and predict at the focal unit's covariates; requires more
#'   comparison units than covariates plus one) or `"stratified"` (average over
#'   comparison units whose covariates equal the focal unit's).
#'
#' @return A single number, or `NA` if it cannot be computed.
#' @keywords internal
#' @noRd
dd_comp_change <- function(Y, X, i, comp, s, b, cov_method) {
  d <- Y[comp, s] - Y[comp, b]
  ok <- !is.na(d)
  if (is.null(X)) {
    return(if (any(ok)) mean(d[ok]) else NA_real_)
  }
  if (cov_method == "stratified") {
    same <- apply(X[comp, , drop = FALSE], 1L, function(r) all(r == X[i, ]))
    keep <- ok & same
    return(if (any(keep)) mean(d[keep]) else NA_real_)
  }
  Xc <- cbind(1, X[comp, , drop = FALSE])[ok, , drop = FALSE]
  if (nrow(Xc) <= ncol(Xc)) return(NA_real_)
  fit <- stats::lm.fit(Xc, d[ok])
  beta <- fit$coefficients
  beta[is.na(beta)] <- 0
  sum(c(1, X[i, ]) * beta)
}

#' Pre-treatment prediction errors of the working model
#'
#' The prediction error in a pre-treatment period `s` is the focal unit's
#' observed change minus the comparison units' average change over the same
#' window, oriented by `side` so that it has the same sign convention as the
#' error of the working estimate of the effect.
#'
#' @param prep Output of [dd_prepare()].
#' @param side `+1` if the unit's counterfactual is the untreated outcome (the
#'   unit is treated), `-1` if the counterfactual is the treated outcome.
#' @param k Number of periods between the final pre-treatment period and the
#'   post-treatment period of interest.
#' @param estimator `"fd"` (changes over windows of length `k`; one-step if
#'   `one_step`) or `"twfe"` (long differences relative to the final
#'   pre-treatment period).
#'
#' @return A numeric vector ordered by period, possibly empty.
#' @keywords internal
#' @noRd
dd_errors <- function(prep, i, comp, side, k, estimator, cov_method,
                      one_step = FALSE) {
  T0 <- prep$T0
  if (estimator == "fd") {
    step <- if (one_step) 1L else k
    s <- if (T0 >= step + 1L) seq.int(step + 1L, T0) else integer(0)
    b <- s - step
  } else {
    s <- seq_len(T0 - 1L)
    b <- rep(T0, length(s))
  }
  if (length(s) == 0L) return(numeric(0))
  unname(vapply(seq_along(s), function(q) {
    unname(side * ((prep$Y[i, s[q]] - prep$Y[i, b[q]]) -
                     dd_comp_change(prep$Y, prep$X, i, comp, s[q], b[q],
                                    cov_method)))
  }, numeric(1)))
}

#' Working estimate and error summary for one unit, horizon and comparison set
#'
#' @return A list with the working estimate `estimate`, the per-unit-Z radius
#'   `scale` (so that the radius is `z * scale`), the center shift `shift`, the
#'   number of pre-treatment errors `n_errors` and number of comparison units
#'   `n_comp`.
#' @keywords internal
#' @noRd
dd_component <- function(prep, i, t_idx, comp, side, estimator, norm,
                         cov_method, ar_order = 1L, cits_window = NULL,
                         include_reference = FALSE, summary_fun = NULL,
                         error_step = "horizon", sd_include_pre = FALSE) {
  Y <- prep$Y
  T0 <- prep$T0
  k <- t_idx - T0
  out <- list(estimate = NA_real_, scale = NA_real_, shift = 0,
              n_errors = 0L, n_comp = length(comp))
  if (length(comp) == 0L) return(out)
  if (estimator == "cits") {
    return(dd_cits_component(prep, i, t_idx, comp, side, norm, cits_window,
                             out, summary_fun, error_step))
  }

  delta <- dd_comp_change(Y, prep$X, i, comp, t_idx, T0, cov_method)
  out$estimate <- unname(side * ((Y[i, t_idx] - Y[i, T0]) - delta))
  if (is.na(out$estimate)) return(out)

  if (norm == "ar") {
    u1 <- dd_errors(prep, i, comp, side, k, "fd", cov_method, one_step = TRUE)
    out$n_errors <- length(u1)
    fc <- dd_ar_forecast(u1, k, ar_order)
    if (!is.null(fc)) {
      out$shift <- fc$shift
      out$scale <- fc$scale
    }
  } else if (norm %in% c("max_diff", "max_diff2", "max_step", "sd")) {
    tb <- dd_trend_bound(prep, i, comp, side, k, estimator, norm, cov_method,
                         include_reference)
    out$n_errors <- tb$n_errors
    out$scale <- tb$scale
    out$shift <- tb$shift
    if (norm == "sd" && isTRUE(sd_include_pre)) out$pre_curv <- tb$pre_curv
  } else {
    u <- dd_errors(prep, i, comp, side, k, estimator, cov_method,
                   one_step = identical(error_step, "one"))
    out$n_errors <- length(u)
    if (length(u) >= 1L && !anyNA(u)) {
      out$scale <- dd_summarize(u, norm, summary_fun)
    }
  }
  out
}

#' Summarize the pre-treatment errors with the chosen summary function
#' @keywords internal
#' @noRd
dd_summarize <- function(u, norm, summary_fun = NULL) {
  if (!is.null(summary_fun)) {
    val <- summary_fun(u)
    if (length(val) != 1L || !is.numeric(val) || is.na(val) || val < 0) {
      stop("`summary_fun` must return a single nonnegative number.",
           call. = FALSE)
    }
    return(unname(val))
  }
  switch(norm,
         max = max(abs(u)),
         mean_abs = mean(abs(u)),
         rms = sqrt(mean(u^2)),
         l2 = sqrt(sum(u^2)))
}

#' Check that a user-supplied summary function is a valid calibration summary
#'
#' Verifies on a test vector that the function returns a single finite
#' nonnegative number and is positively homogeneous in absolute value:
#' `f(c * x) == abs(c) * f(x)`.
#' @keywords internal
#' @noRd
dd_check_summary <- function(f) {
  if (!is.function(f)) {
    stop("`summary_fun` must be a function.", call. = FALSE)
  }
  x <- c(0.7, -1.3, 2.1, 0.4)
  val <- tryCatch(f(x), error = function(e) NULL)
  ok <- !is.null(val) && length(val) == 1L && is.numeric(val) &&
    is.finite(val) && val >= 0
  if (!ok) {
    stop("`summary_fun` must map a numeric vector to a single finite ",
         "nonnegative number.", call. = FALSE)
  }
  tol <- 1e-8 * max(1, val)
  if (abs(f(2.5 * x) - 2.5 * val) > tol || abs(f(-x) - val) > tol) {
    stop("`summary_fun` must be positively homogeneous: ",
         "f(c * x) = abs(c) * f(x).", call. = FALSE)
  }
  invisible(TRUE)
}

#' Smallest value of the sensitivity parameter at which the bounds contain 0
#' @keywords internal
#' @noRd
dd_tipping <- function(estimate, shift, scale) {
  gap <- abs(estimate - shift)
  if (is.na(gap) || is.na(scale)) return(NA_real_)
  if (scale > 0) gap / scale else if (gap == 0) 0 else Inf
}

#' Treatment-history keys for the window ending at a post-treatment period
#'
#' @param prep Output of [dd_prepare()].
#' @param t_idx Position of the post-treatment period.
#' @param carryover `NULL` or the number of lagged periods retained.
#' @return A list with the exact and coarsened history matrices (`Dwin`, `Dc`),
#'   their string keys (`keys_e`, `keys_c`) and the window length `L`.
#' @keywords internal
#' @noRd
dd_window <- function(prep, t_idx, carryover = NULL) {
  win <- seq.int(prep$T0 + 1L, t_idx)
  if (!is.null(carryover)) win <- utils::tail(win, carryover + 1L)
  Dwin <- prep$D[, win, drop = FALSE]
  Dc <- (Dwin > 0) * 1
  list(Dwin = Dwin, Dc = Dc,
       keys_c = apply(Dc, 1L, dd_key), keys_e = apply(Dwin, 1L, dd_key),
       L = length(win))
}

#' Side, counterfactual history and comparison groups for one unit
#'
#' @param w Output of [dd_window()].
#' @param i Row index of the unit.
#' @param unit_lab Character unit labels.
#' @return A list with `side` (+1 treated, -1 untreated), `history` and
#'   `target_key` (strings), `groups` (a named list of comparison-unit row
#'   indices; several only for `versions = "union"`) and `assumed_missing`.
#' @keywords internal
#' @noRd
dd_groups <- function(w, i, unit_lab, treated_target, control_target,
                      versions, assumed_version) {
  hc <- w$Dc[i, ]
  L <- w$L
  treated_side <- any(hc > 0)
  if (treated_side) {
    target <- if (treated_target == "never" || L == 1L) rep(0, L) else
      c(hc[-L], 0)
  } else {
    target <- if (control_target == "always" || L == 1L) rep(1, L) else
      c(rep(0, L - 1L), 1)
  }
  target_key <- dd_key(target)
  cand <- setdiff(which(w$keys_c == target_key), i)
  groups <- list(pooled = cand)
  assumed_missing <- FALSE
  if (!treated_side && versions != "pooled") {
    if (versions == "assumed") {
      v <- if (unit_lab[i] %in% names(assumed_version))
        unname(assumed_version[unit_lab[i]]) else NA_real_
      if (is.na(v)) {
        assumed_missing <- TRUE
      } else {
        groups <- stats::setNames(
          list(setdiff(which(w$keys_e == dd_key(target * v)), i)),
          as.character(v))
      }
    } else {
      groups <- split(cand, w$keys_e[cand])
      if (length(groups) == 0L) groups <- list(pooled = integer(0))
    }
  }
  list(side = if (treated_side) 1 else -1, history = dd_key(hc),
       target_key = target_key, groups = groups,
       assumed_missing = assumed_missing)
}

#' Forecast the cumulative post-treatment error with an autoregressive model
#'
#' Fits an AR(`p`) model with a mean to the one-step pre-treatment prediction
#' errors `u1` (conditional sum of squares) and forecasts the cumulative error
#' over the `k` post-treatment steps, \eqn{\sum_{j=1}^k e_{T_0+j}}. The
#' forecast error of the cumulative sum is
#' \eqn{\sum_{m=1}^k c_{k-m}\varepsilon_{T_0+m}} with
#' \eqn{c_n = \sum_{l=0}^n \psi_l} (the \eqn{\psi_l} are the MA(\eqn{\infty})
#' weights of the fitted AR), so its standard deviation is
#' \eqn{\hat\sigma\sqrt{\sum_{n=0}^{k-1} c_n^2}}.
#'
#' @param u1 One-step pre-treatment prediction errors, in time order.
#' @param k Post-treatment horizon (number of steps ahead).
#' @param p AR order.
#' @return A list with the forecast `shift` (mean of the cumulative error) and
#'   `scale` (its forecast standard deviation), or `NULL` if the model cannot
#'   be fitted (fewer than `p + 2` errors, missing values, or numerical
#'   failure).
#' @keywords internal
#' @noRd
dd_ar_forecast <- function(u1, k, p) {
  if (anyNA(u1) || length(u1) < p + 2L) return(NULL)
  fit <- tryCatch(
    suppressWarnings(stats::arima(u1, order = c(p, 0L, 0L), method = "CSS",
                                  include.mean = TRUE)),
    error = function(e) NULL)
  if (is.null(fit) || !is.finite(fit$sigma2)) return(NULL)
  pred <- stats::predict(fit, n.ahead = k)$pred
  phi <- unname(fit$coef[seq_len(p)])
  psi <- c(1, stats::ARMAtoMA(ar = phi, lag.max = max(k - 1L, 1L)))[seq_len(k)]
  cn <- cumsum(psi)
  list(shift = unname(sum(pred)), scale = unname(sqrt(fit$sigma2 * sum(cn^2))))
}

#' Out-of-sample prediction errors of the comparative linear-trend model
#'
#' The comparative interrupted time-series (CITS) working model predicts the
#' gap `g_s = Y_is - m_s` between the unit and the average of its comparison
#' units by a linear trend fitted to the most recent `cits_window` periods and
#' extrapolated forward. The error at period `s` uses only periods up to
#' `s - k`.
#'
#' @param g Gap series over all periods.
#' @param k Step length.
#' @param T0 Final pre-treatment period (position).
#' @param w Window length (`Inf` for all periods).
#' @param side Orientation (+1/-1).
#' @return A numeric vector of errors for periods `s = 3 + k, ..., T0` (empty if
#'   none).
#' @keywords internal
#' @noRd
dd_cits_predict <- function(g, end, target, w) {
  idx <- seq.int(max(1L, if (is.finite(w)) end - w + 1L else 1L), end)
  ok <- !is.na(g[idx])
  if (sum(ok) < 3L) return(NA_real_)
  fit <- stats::lm.fit(cbind(1, idx[ok]), g[idx][ok])
  beta <- fit$coefficients
  beta[is.na(beta)] <- 0
  sum(beta * c(1, target))
}

dd_cits_errors <- function(g, k, T0, w, side) {
  s <- if (T0 >= 3L + k) seq.int(3L + k, T0) else integer(0)
  if (length(s) == 0L) return(list(u = numeric(0), s = s))
  u <- vapply(s, function(ss) {
    unname(side * (g[ss] - dd_cits_predict(g, ss - k, ss, w)))
  }, numeric(1))
  list(u = u, s = s)
}

#' Working estimate and error summary for the CITS working model
#' @keywords internal
#' @noRd
dd_cits_component <- function(prep, i, t_idx, comp, side, norm, cits_window,
                              out, summary_fun = NULL, error_step = "horizon") {
  Y <- prep$Y
  T0 <- prep$T0
  k <- t_idx - T0
  w <- if (is.null(cits_window)) Inf else cits_window
  m <- colMeans(Y[comp, , drop = FALSE], na.rm = TRUE)
  m[is.nan(m)] <- NA_real_
  g <- Y[i, ] - m
  est <- unname(side * (g[t_idx] - dd_cits_predict(g, T0, t_idx, w)))
  out$estimate <- est
  if (is.na(est)) return(out)
  step <- if (identical(error_step, "one")) 1L else k
  e <- dd_cits_errors(g, step, T0, w, side)
  out$n_errors <- length(e$u)
  if (length(e$u) >= 1L && !anyNA(e$u)) {
    out$scale <- dd_summarize(e$u, norm, summary_fun)
  }
  out
}

#' Bounds from restrictions on how the errors evolve after the final
#' pre-treatment period (Rambachan-Roth type)
#'
#' Let `e` be the series of pre-treatment errors of the working model: the
#' one-step errors `u_s` for the first-difference estimator, or the long-difference
#' errors relative to the final pre-treatment period for the TWFE estimator (to
#' which the reference period, whose error is zero by construction, is
#' appended). The bias of the post-treatment working estimate \eqn{k} periods
#' after \eqn{T_0} is \eqn{\sum_{j=1}^k u_{T_0+j}} for the first-difference
#' estimator and \eqn{e_{T_0+k}} for the TWFE estimator. Each rule restricts
#' the post-treatment evolution of `e` and is accumulated to the horizon:
#'
#' * `"max_diff"` (first-order relative magnitudes): each post-treatment change
#'   \eqn{|\Delta e|} is at most `Z` times the largest pre-treatment change `m1`.
#'   TWFE: bias within \eqn{\pm Z m_1 k}. First differences: the errors drift
#'   from the final error \eqn{e_{T_0}} by at most \eqn{Z m_1 j} at step `j`,
#'   so the bias is within \eqn{k e_{T_0} \pm Z m_1 k(k+1)/2}.
#' * `"max_diff2"` (second-order relative magnitudes) and `"sd"` (smoothness):
#'   each post-treatment second difference \eqn{|\Delta^2 e|} is at most `Z m2`
#'   (`max_diff2`, `m2` the largest pre-treatment second difference) or at most
#'   `Z` (`sd`, `Z` is an absolute bound `M`). With
#'   \eqn{a_0 = e_{T_0}-e_{T_0-1}} the last pre-treatment change, TWFE: bias
#'   within \eqn{k a_0 \pm Z m_2 k(k+1)/2}; first differences: within
#'   \eqn{k e_{T_0} + a_0 k(k+1)/2 \pm Z m_2 k(k+1)(k+2)/6}.
#' * `"max_step"` (first-difference estimator): the level of every post-treatment
#'   one-step error is at most `Z` times the largest pre-treatment error in
#'   absolute value, so the bias is within \eqn{\pm Z \max|u| k}.
#'
#' @return A list with `scale` (radius per unit of `Z`; for `"sd"`, per unit of
#'   `M`), `shift` (center shift, so the bias lies in `shift +- Z * scale`) and
#'   `n_errors`.
#' @keywords internal
#' @noRd
dd_trend_bound <- function(prep, i, comp, side, k, estimator, norm, cov_method,
                           include_reference) {
  tw <- estimator == "twfe"
  if (norm == "max_step" && tw) {
    stop("`norm = \"max_step\"` requires `estimator = \"fd\"`.", call. = FALSE)
  }
  if (tw) {
    v <- dd_errors(prep, i, comp, side, k, "twfe", cov_method)
    e <- c(v, 0)
    n_err <- length(v)
  } else {
    e <- dd_errors(prep, i, comp, side, k, "fd", cov_method, one_step = TRUE)
    n_err <- length(e)
  }
  n <- length(e)
  res <- list(scale = NA_real_, shift = 0, n_errors = n_err)
  if (n == 0L || anyNA(e)) return(res)

  if (norm == "max_step") {
    res$scale <- max(abs(e)) * k
    return(res)
  }
  if (norm == "max_diff") {
    ee <- if (tw && !include_reference) e[-n] else e
    if (length(ee) < 2L) return(res)
    m1 <- max(abs(diff(ee)))
    if (tw) {
      res$scale <- m1 * k
    } else {
      res$scale <- m1 * k * (k + 1) / 2
      res$shift <- unname(k * e[n])
    }
    return(res)
  }
  # second-order rules
  if (n < 2L || (norm == "max_diff2" && n < 3L)) return(res)
  a0 <- e[n] - e[n - 1L]
  if (norm == "sd" && n >= 3L) {
    res$pre_curv <- max(abs(diff(e, differences = 2L)))
  }
  m2 <- if (norm == "max_diff2") max(abs(diff(e, differences = 2L))) else 1
  if (tw) {
    res$scale <- m2 * k * (k + 1) / 2
    res$shift <- unname(k * a0)
  } else {
    res$scale <- m2 * k * (k + 1) * (k + 2) / 6
    res$shift <- unname(k * e[n] + a0 * k * (k + 1) / 2)
  }
  res
}
