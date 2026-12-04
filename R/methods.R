#' Simulate a panel from the paper's data-generating process
#'
#' Simulates a balanced panel of units observed over `n_pre + n_post` periods
#' from the model used in the appendix of the paper. Untreated potential
#' outcomes follow a random walk with common period shocks,
#' \deqn{Y_{it}(0) - Y_{i,t-1}(0) = \delta_t + \epsilon_{it,0},}
#' and treatment adds a unit-specific effect
#' \deqn{Y_{it}(1) - Y_{it}(0) = \psi + \epsilon_{i,1} \quad (\text{when treated}),}
#' where `psi` is the average effect and \eqn{\epsilon_{i,1}} has standard
#' deviation `psi_sd`, so the effects are heterogeneous. Treatment adoption is
#' either simultaneous (at the first post-treatment period) or staggered. The
#' potential outcomes and the true effects are returned so that the validity of
#' the bounds can be checked.
#'
#' @param n_units Number of units.
#' @param n_pre Number of pre-treatment periods (at least 1).
#' @param n_post Number of post-treatment periods (at least 1).
#' @param p_treated Probability that a unit ever adopts.
#' @param psi,psi_sd Mean and standard deviation of the unit-specific effect.
#' @param delta_sd Standard deviation of the common period shocks
#'   \eqn{\delta_t}.
#' @param eps_sd Standard deviation of the idiosyncratic trend errors
#'   \eqn{\epsilon_{it,0}}. Larger values mean larger violations of parallel
#'   trends.
#' @param staggered If `TRUE`, adopters adopt at a uniformly random
#'   post-treatment period; otherwise all adopters adopt in the first
#'   post-treatment period.
#' @param n_versions Number of treatment versions (1 = binary treatment). With
#'   more versions, adopters are assigned a version uniformly at random and the
#'   effect of version `v` is `psi * v`.
#'
#' @return A data frame with columns `unit`, `time` (1, 2, ...), `y` (observed
#'   outcome), `treatment` (0 = untreated; otherwise the treatment version, from
#'   the adoption period onward), `ever_treated`, `adopt_time` (`Inf` for never
#'   adopters), `y0` (untreated potential outcome), `y1` (potential outcome
#'   under the unit's treatment from the first post-treatment period onward; for
#'   never adopters under version 1), and `psi_i` (the unit's true effect).
#'
#' @examples
#' set.seed(1)
#' d <- simulate_did_panel(n_units = 10, n_pre = 4, n_post = 2)
#' head(d)
#'
#' @export
simulate_did_panel <- function(n_units = 30, n_pre = 5, n_post = 1,
                               p_treated = 0.5, psi = 1, psi_sd = 0.5,
                               delta_sd = 1, eps_sd = 1, staggered = FALSE,
                               n_versions = 1L) {
  stopifnot(n_units >= 2, n_pre >= 1, n_post >= 1, p_treated > 0,
            p_treated < 1, n_versions >= 1)
  n_t <- n_pre + n_post
  delta <- stats::rnorm(n_t, 0, delta_sd)
  ever <- stats::rbinom(n_units, 1, p_treated)
  # make sure both groups are present
  if (sum(ever) == 0) ever[1] <- 1
  if (sum(ever) == n_units) ever[n_units] <- 0
  adopt <- ifelse(ever == 1,
                  if (staggered) n_pre + sample.int(n_post, n_units, TRUE)
                  else n_pre + 1L, Inf)
  version <- ifelse(ever == 1, sample.int(n_versions, n_units, TRUE), 0L)
  psi_i <- (psi + stats::rnorm(n_units, 0, psi_sd))

  out <- vector("list", n_units)
  for (i in seq_len(n_units)) {
    y0 <- numeric(n_t)
    y0[1] <- stats::rnorm(1)
    for (t in 2:n_t) {
      y0[t] <- y0[t - 1] + delta[t] + stats::rnorm(1, 0, eps_sd)
    }
    v <- if (version[i] == 0) 1L else version[i]
    eff <- psi_i[i] * v
    treated_now <- seq_len(n_t) >= adopt[i]
    y <- y0 + eff * treated_now
    out[[i]] <- data.frame(
      unit = i, time = seq_len(n_t), y = y,
      treatment = ifelse(treated_now, version[i], 0L),
      ever_treated = ever[i], adopt_time = adopt[i], y0 = y0,
      y1 = y0 + eff, psi_i = eff, stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

#' Subset a `itebounds` object
#'
#' Row subsetting keeps the class and the stored settings; subsetting that drops
#' essential columns returns a plain data frame.
#'
#' @param x A `"itebounds"` object.
#' @param ... Passed to the data frame method.
#'
#' @return A `"itebounds"` object or a data frame.
#'
#' @export
`[.itebounds` <- function(x, ...) {
  s <- attr(x, "settings")
  cls <- class(x)
  out <- NextMethod()
  if (is.data.frame(out)) {
    if (all(c("unit", "time", "group", "lower", "upper") %in% names(out))) {
      attr(out, "settings") <- s
      class(out) <- cls
    } else {
      class(out) <- "data.frame"
    }
  }
  out
}

#' Print a `itebounds` object
#'
#' @param x A `"itebounds"` object.
#' @param n Number of rows to print.
#' @param ... Passed to the data frame print method.
#'
#' @return `x`, invisibly.
#'
#' @export
print.itebounds <- function(x, n = 10L, ...) {
  s <- attr(x, "settings")
  cat("<itebounds> bounds on state-specific effects\n")
  cat("  units:", length(unique(x$unit)),
      "| post-treatment periods:", paste(s$post_periods, collapse = ", "),
      "| pre-treatment end:", s$pre_period_end, "\n")
  if (is.null(s$tau)) {
    es <- if (identical(s$error_step, "one")) " (one-step errors)" else ""
    cat("  calibration: norm =", s$norm, es, "| estimator =", s$estimator,
        "| z_treated =", paste(s$z_treated, collapse = ", "),
        "| z_control =", paste(s$z_control, collapse = ", "), "\n")
  } else {
    cat("  fixed half-width tau (no pre-treatment calibration)\n")
  }
  shown <- as.data.frame(x)[seq_len(min(n, nrow(x))), , drop = FALSE]
  print(shown, ...)
  if (nrow(x) > n) cat("  ... ", nrow(x) - n, " more rows\n", sep = "")
  invisible(x)
}

#' Summarize bounds across units
#'
#' Counts, for each pair of sensitivity parameters and each group (treated or
#' untreated units), the number of units whose bounds are strictly positive,
#' strictly negative or inconclusive (contain zero).
#'
#' @param object A `"itebounds"` object.
#' @param ... Not used.
#'
#' @return A data frame of class `"summary.itebounds"` with columns `time`,
#'   `z_set`, `group`, `n`, `positive`, `negative`, `inconclusive` and `missing`.
#'
#' @export
summary.itebounds <- function(object, ...) {
  d <- as.data.frame(object)
  key <- interaction(d$time, d$z_set, d$group, drop = TRUE, lex.order = TRUE)
  res <- do.call(rbind, lapply(split(d, key), function(g) {
    data.frame(time = g$time[1L], z_set = g$z_set[1L], group = g$group[1L],
               n = nrow(g), positive = sum(g$sign == "positive", na.rm = TRUE),
               negative = sum(g$sign == "negative", na.rm = TRUE),
               inconclusive = sum(g$sign == "inconclusive", na.rm = TRUE),
               missing = sum(is.na(g$sign)), stringsAsFactors = FALSE)
  }))
  rownames(res) <- NULL
  class(res) <- c("summary.itebounds", "data.frame")
  res
}

#' @export
print.summary.itebounds <- function(x, ...) {
  cat("Sign classification of state-specific bounds\n")
  print(as.data.frame(x), row.names = FALSE, ...)
  invisible(x)
}

#' Plot state-specific bounds
#'
#' Draws the bounds for each unit, coloured by whether they are strictly
#' positive, strictly negative, or inconclusive. Requires the \pkg{ggplot2}
#' package.
#'
#' @param x A `"itebounds"` object.
#' @param z_set Index of the pair of sensitivity parameters to plot (default:
#'   the last pair).
#' @param time Post-treatment period to plot (default: the first).
#' @param show_tipping If `TRUE`, print each unit's tipping point (the smallest
#'   value of the sensitivity parameter at which its bounds contain zero) as
#'   text to the right of its interval. Default `FALSE`.
#' @param ... Not used.
#'
#' @return A `ggplot` object.
#'
#' @export
plot.itebounds <- function(x, z_set = NULL, time = NULL,
                           show_tipping = FALSE, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }
  d <- as.data.frame(x)
  if (is.null(z_set)) z_set <- max(d$z_set)
  if (is.null(time)) time <- min(d$time)
  d <- d[d$z_set == z_set & d$time == time, , drop = FALSE]
  if (nrow(d) == 0L) stop("No rows for the requested `z_set` and `time`.",
                          call. = FALSE)
  d$mid <- (d$lower + d$upper) / 2
  d$unit <- factor(d$unit, levels = d$unit[order(d$mid)])
  d$group <- factor(d$group, levels = c("treated", "control"),
                    labels = c("Treated", "Control"))
  d$sign <- factor(d$sign, levels = c("negative", "positive", "inconclusive"),
                   labels = c("Negative", "Positive", "Inconclusive"))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$unit, ymin = .data$lower,
                                       ymax = .data$upper,
                                       colour = .data$sign)) +
    ggplot2::geom_linerange(linewidth = 1) +
    ggplot2::geom_hline(yintercept = 0) +
    ggplot2::scale_colour_manual(values = c(Negative = "firebrick",
                                            Positive = "forestgreen",
                                            Inconclusive = "grey50"),
                                 na.value = "black")
  if (isTRUE(show_tipping)) {
    d$tip_label <- ifelse(is.finite(d$tipping_point),
                          formatC(d$tipping_point, format = "f", digits = 2),
                          "Inf")
    p <- p +
      ggplot2::geom_text(data = d,
                         ggplot2::aes(x = .data$unit, y = .data$upper,
                                      label = .data$tip_label),
                         inherit.aes = FALSE, hjust = -0.2, size = 3,
                         colour = "grey20") +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15)))
  }
  p + ggplot2::coord_flip() + ggplot2::facet_wrap(~ group, scales = "free_y") +
    ggplot2::labs(x = NULL, y = "Bounds on the state-specific effect",
                  colour = "Sign",
                  caption = if (isTRUE(show_tipping)) {
                    "Numbers: tipping point of the sensitivity parameter"
                  }) + ggplot2::theme_minimal()
}

#' Count how often each unit's bounds are sign-conclusive across specifications
#'
#' The paper assesses robustness by repeating the analysis under several
#' specifications (e.g., different estimators, error summaries, or comparison
#' groups) and counting, for each state, in how many specifications the bounds
#' exclude zero. This function carries out that count for a list of results
#' returned by [did_bounds()].
#'
#' @param results A list of `"itebounds"` objects, one per specification
#'   (optionally named).
#' @param z_set Index of the pair of sensitivity parameters to use in every
#'   specification (default: the last).
#' @param time Post-treatment period to use (default: the first in each
#'   result).
#'
#' @return A data frame with one row per unit and columns `unit`, `positive`
#'   (number of specifications with strictly positive bounds), `negative`,
#'   `inconclusive` and `n` (the number of specifications in which the unit
#'   appears), sorted by decreasing number of conclusive specifications.
#'
#' @examples
#' set.seed(1)
#' panel <- simulate_did_panel(n_units = 20, n_pre = 6)
#' specs <- list(
#'   fd_max = did_bounds(panel, "unit", "time", "y", "treatment"),
#'   fd_maxdiff = did_bounds(panel, "unit", "time", "y", "treatment",
#'                           norm = "max_diff"),
#'   twfe_max = did_bounds(panel, "unit", "time", "y", "treatment",
#'                         estimator = "twfe"))
#' head(sign_counts(specs))
#'
#' @export
sign_counts <- function(results, z_set = NULL, time = NULL) {
  if (inherits(results, "itebounds")) results <- list(results)
  if (!is.list(results) || length(results) == 0L ||
      !all(vapply(results, inherits, logical(1), what = "itebounds"))) {
    stop("`results` must be a list of objects returned by did_bounds().",
         call. = FALSE)
  }
  pieces <- lapply(results, function(r) {
    d <- as.data.frame(r)
    zs <- if (is.null(z_set)) max(d$z_set) else z_set
    tt <- if (is.null(time)) min(d$time) else time
    d <- d[d$z_set == zs & d$time == tt, c("unit", "sign"), drop = FALSE]
    d
  })
  all_d <- do.call(rbind, pieces)
  if (nrow(all_d) == 0L) {
    stop("No rows for the requested `z_set` and `time`.", call. = FALSE)
  }
  res <- do.call(rbind, lapply(split(all_d, all_d$unit), function(g) {
    data.frame(unit = g$unit[1L], positive = sum(g$sign == "positive", na.rm = TRUE),
               negative = sum(g$sign == "negative", na.rm = TRUE),
               inconclusive = sum(g$sign == "inconclusive", na.rm = TRUE),
               n = nrow(g), stringsAsFactors = FALSE)
  }))
  res <- res[order(-(res$positive + res$negative), res$unit), ]
  rownames(res) <- NULL
  res
}
