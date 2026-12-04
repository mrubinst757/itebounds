library(testthat)

# General (history-based) brute-force oracle -----------------------------------

hist_matrix <- function(D, times, T0, t, carryover = NULL, exact = FALSE) {
  win <- times[(match(T0, times) + 1):match(t, times)]
  if (!is.null(carryover)) win <- tail(win, carryover + 1)
  H <- D[, as.character(win), drop = FALSE]
  if (!exact) H <- (H > 0) * 1
  H
}

row_key <- function(H) apply(H, 1, paste, collapse = "_")

oracle_hist <- function(d, i, t, T0, carryover = NULL, treated_target = "never",
                        control_target = "always", norm = "max", z = 1,
                        covariates = NULL, cov_method = "linear",
                        version = NULL) {
  Y <- wide_panel(d)
  D <- wide_panel(d, "treatment")
  times <- as.numeric(colnames(Y))
  Hc <- hist_matrix(D, times, T0, t, carryover)
  He <- hist_matrix(D, times, T0, t, carryover, exact = TRUE)
  L <- ncol(Hc)
  hi <- Hc[as.character(i), ]
  treated <- any(hi > 0)
  side <- if (treated) 1 else -1
  target <- if (treated) {
    if (treated_target == "never" || L == 1) rep(0, L) else c(hi[-L], 0)
  } else {
    if (control_target == "always" || L == 1) rep(1, L) else c(rep(0, L - 1), 1)
  }
  tkey <- paste(target, collapse = "_")
  comp <- setdiff(rownames(Hc)[row_key(Hc) == tkey], as.character(i))
  if (!is.null(version)) {
    ekey <- paste(target * version, collapse = "_")
    comp <- setdiff(rownames(He)[row_key(He) == ekey], as.character(i))
  }
  X <- NULL
  if (!is.null(covariates)) {
    X0 <- unique(d[d$time == T0, c("unit", covariates)])
    X <- as.matrix(X0[, covariates, drop = FALSE]); rownames(X) <- X0$unit
  }
  i <- as.character(i)
  if (length(comp) == 0) {
    return(list(estimate = NA_real_, scale = NA_real_, shift = NA_real_,
                lower = NA_real_, upper = NA_real_, n_comp = 0L, comp = comp,
                side = side))
  }
  chg <- function(s, b) {
    dd <- Y[comp, as.character(s)] - Y[comp, as.character(b)]
    if (is.null(X)) return(mean(dd))
    if (cov_method == "stratified") {
      same <- apply(X[comp, , drop = FALSE], 1, function(r) all(r == X[i, ]))
      return(mean(dd[same]))
    }
    fit <- lm(dd ~ X[comp, , drop = FALSE])
    b <- coef(fit); b[is.na(b)] <- 0
    sum(b * c(1, X[i, ]))
  }
  k <- match(t, times) - match(T0, times)
  t0i <- match(T0, times)
  psi <- side * ((Y[i, as.character(t)] - Y[i, as.character(T0)]) - chg(t, T0))
  err <- function(step) {
    s <- times[(step + 1):t0i]
    sapply(s, function(ss) side * ((Y[i, as.character(ss)] -
                                      Y[i, as.character(ss - step)]) -
                                     chg(ss, ss - step)))
  }
  if (norm == "max_diff") {
    u1 <- err(1)
    scale <- max(abs(diff(u1))) * k * (k + 1) / 2
    shift <- k * u1[length(u1)]
  } else {
    u <- err(k)
    scale <- switch(norm, max = max(abs(u)), mean_abs = mean(abs(u)),
                    rms = sqrt(mean(u^2)), l2 = sqrt(sum(u^2)))
    shift <- 0
  }
  list(estimate = psi, scale = scale, shift = shift,
       lower = psi - shift - z * scale, upper = psi - shift + z * scale,
       n_comp = length(comp), comp = comp, side = side)
}

# Tests -------------------------------------------------------------------------

test_that("staggered adoption and multiple horizons match the history oracle", {
  d <- make_panel(11, n_units = 24, n_pre = 6, n_post = 3, staggered = TRUE,
                  p_treated = 0.6)
  T0 <- 6
  for (nm in c("max", "mean_abs", "max_diff")) {
    res <- suppressWarnings(did_bounds(d, "unit", "time", "y", "treatment",
                                       norm = nm, z_treated = 1.7,
                                       z_control = 2.3))
    checked <- 0
    for (t in c(7, 8, 9)) {
      for (i in unique(d$unit)) {
        row <- res[res$unit == i & res$time == t, ]
        if (nrow(row) == 0) next
        zz <- if (row$group == "treated") 1.7 else 2.3
        o <- oracle_hist(d, i, t, T0, norm = nm, z = zz)
        if (o$n_comp == 0) { expect_true(is.na(row$estimate)); next }
        expect_equal(row$estimate, o$estimate, tolerance = 1e-10)
        expect_equal(row$lower, o$lower, tolerance = 1e-10, info = paste(nm, i, t))
        expect_equal(row$upper, o$upper, tolerance = 1e-10, info = paste(nm, i, t))
        expect_equal(row$n_comparison, o$n_comp)
        checked <- checked + 1
      }
    }
    expect_gt(checked, 30)
  }
})

test_that("alternative counterfactual targets and carryover match the oracle", {
  d <- make_panel(12, n_units = 30, n_pre = 6, n_post = 3, staggered = TRUE,
                  p_treated = 0.7)
  T0 <- 6
  res <- suppressWarnings(did_bounds(
    d, "unit", "time", "y", "treatment", post_periods = 8,
    treated_target = "last_period_off", control_target = "switch_on",
    carryover = NULL))
  n_ok <- 0
  for (i in unique(res$unit)) {
    row <- res[res$unit == i & res$z_set == 1, ]
    o <- oracle_hist(d, i, 8, T0, treated_target = "last_period_off",
                     control_target = "switch_on", z = row$z)
    if (o$n_comp == 0) { expect_true(is.na(row$estimate)); next }
    expect_equal(row$estimate, o$estimate, tolerance = 1e-10)
    expect_equal(row$lower, o$lower, tolerance = 1e-10)
    n_ok <- n_ok + 1
  }
  expect_gt(n_ok, 3)

  res0 <- suppressWarnings(did_bounds(d, "unit", "time", "y", "treatment",
                                      post_periods = 8, carryover = 0))
  for (i in unique(res0$unit)) {
    row <- res0[res0$unit == i & res0$z_set == 1, ]
    o <- oracle_hist(d, i, 8, T0, carryover = 0, z = row$z)
    if (o$n_comp == 0) { expect_true(is.na(row$estimate)); next }
    expect_equal(row$lower, o$lower, tolerance = 1e-10)
    expect_equal(row$n_comparison, o$n_comp)
  }
  # no carryover enlarges (weakly) the comparison groups
  full <- suppressWarnings(did_bounds(d, "unit", "time", "y", "treatment",
                                      post_periods = 8))
  both <- merge(full[full$z_set == 1, c("unit", "n_comparison")],
                res0[res0$z_set == 1, c("unit", "n_comparison")],
                by = "unit", suffixes = c("_full", "_co"))
  expect_true(all(both$n_comparison_co >= both$n_comparison_full))
})

test_that("a single treatment time with several post periods matches the oracle", {
  d <- make_panel(13, n_units = 20, n_pre = 6, n_post = 3)
  res <- did_bounds(d, "unit", "time", "y", "treatment", z_treated = 2,
                    z_control = 2)
  expect_equal(sort(unique(res$time)), 7:9)
  for (t in 7:9) {
    for (i in c(1, 2, 3, 4)) {
      row <- res[res$unit == i & res$time == t, ]
      o <- oracle_hist(d, i, t, 6, z = 2)
      expect_equal(row$lower, o$lower, tolerance = 1e-10)
      expect_equal(row$upper, o$upper, tolerance = 1e-10)
    }
  }
  # the error scale uses k-step errors: needs T0 >= k + 1
  expect_error(did_bounds(d[d$time >= 5, ], "unit", "time", "y", "treatment"),
               "Not enough pre-treatment periods")
})

test_that("linear and stratified covariate adjustment match the oracle", {
  d <- make_panel(14, n_units = 40, n_pre = 6)
  set.seed(99)
  xs <- data.frame(unit = unique(d$unit), x1 = rnorm(40), x2 = rbinom(40, 1, 0.5))
  d <- merge(d, xs, by = "unit")
  d <- d[order(d$unit, d$time), ]
  T0 <- max(d$time) - 1
  res <- did_bounds(d, "unit", "time", "y", "treatment",
                    covariates = c("x1", "x2"), covariate_method = "linear",
                    z_treated = 1, z_control = 1)
  for (i in c(1, 2, 3, 4, 5)) {
    row <- res[res$unit == i, ]
    o <- oracle_hist(d, i, max(d$time), T0, covariates = c("x1", "x2"),
                     cov_method = "linear", z = 1)
    expect_equal(row$estimate, o$estimate, tolerance = 1e-8)
    expect_equal(row$lower, o$lower, tolerance = 1e-8)
    expect_equal(row$upper, o$upper, tolerance = 1e-8)
  }
  res_s <- did_bounds(d, "unit", "time", "y", "treatment",
                      covariates = "x2", covariate_method = "stratified",
                      z_treated = 1, z_control = 1)
  for (i in c(1, 2, 3, 4, 5)) {
    row <- res_s[res_s$unit == i, ]
    o <- oracle_hist(d, i, max(d$time), T0, covariates = "x2",
                     cov_method = "stratified", z = 1)
    expect_equal(row$estimate, o$estimate, tolerance = 1e-8)
    expect_equal(row$lower, o$lower, tolerance = 1e-8)
  }
})

test_that("covariate adjustment can remove covariate-driven trend violations", {
  set.seed(5)
  n <- 60; n_t <- 6
  x <- rnorm(n); a <- rbinom(n, 1, plogis(x))
  d <- do.call(rbind, lapply(seq_len(n), function(i) {
    y <- cumsum(c(0, rep(0.8 * x[i], n_t - 1))) + rnorm(n_t, sd = 0.01)
    data.frame(unit = i, time = seq_len(n_t), y = y + 1 * a[i] * (seq_len(n_t) == n_t),
               treatment = a[i] * (seq_len(n_t) == n_t), x = x[i], ever_treated = a[i])
  }))
  unadj <- did_bounds(d, "unit", "time", "y", "treatment", z_treated = 1, z_control = 1)
  adj <- did_bounds(d, "unit", "time", "y", "treatment", covariates = "x",
                    z_treated = 1, z_control = 1)
  # the trend depends on x, so unadjusted errors are far larger than adjusted ones
  expect_lt(median(adj$error_scale, na.rm = TRUE),
            0.2 * median(unadj$error_scale, na.rm = TRUE))
  # adjusted estimates for treated units are close to the true effect of 1
  expect_equal(median(adj$estimate[adj$group == "treated"]), 1, tolerance = 0.1)
})

test_that("coarsened treatment: pooled, assumed and union comparisons", {
  d <- make_panel(15, n_units = 36, n_pre = 5, n_versions = 3, p_treated = 0.6)
  T0 <- max(d$time) - 1; t <- max(d$time)
  ctrl <- unique(d$unit[d$ever_treated == 0])
  ver <- stats::setNames(rep(c(1, 2, 3), length.out = length(ctrl)), ctrl)

  pooled <- did_bounds(d, "unit", "time", "y", "treatment", z_treated = 1,
                       z_control = 1)
  assumed <- did_bounds(d, "unit", "time", "y", "treatment", z_treated = 1,
                        z_control = 1, versions = "assumed",
                        assumed_version = ver)
  union <- did_bounds(d, "unit", "time", "y", "treatment", z_treated = 1,
                      z_control = 1, versions = "union")
  # treated units are unaffected by `versions`
  tr <- pooled$unit[pooled$group == "treated"]
  expect_equal(pooled[pooled$unit %in% tr, c("estimate", "lower", "upper")],
               assumed[assumed$unit %in% tr, c("estimate", "lower", "upper")])
  expect_equal(pooled[pooled$unit %in% tr, c("estimate", "lower", "upper")],
               union[union$unit %in% tr, c("estimate", "lower", "upper")])
  for (i in ctrl[1:6]) {
    o <- oracle_hist(d, i, t, T0, z = 1)
    expect_equal(pooled$lower[pooled$unit == i], o$lower, tolerance = 1e-10)
    oa <- oracle_hist(d, i, t, T0, z = 1, version = ver[[as.character(i)]])
    expect_equal(assumed$lower[assumed$unit == i], oa$lower, tolerance = 1e-10)
    expect_equal(assumed$upper[assumed$unit == i], oa$upper, tolerance = 1e-10)
    expect_equal(assumed$version[assumed$unit == i], as.character(ver[[as.character(i)]]))
    # union = envelope of the version-specific intervals
    lows <- sapply(1:3, function(v) oracle_hist(d, i, t, T0, z = 1, version = v)$lower)
    ups <- sapply(1:3, function(v) oracle_hist(d, i, t, T0, z = 1, version = v)$upper)
    ncomp <- sapply(1:3, function(v) oracle_hist(d, i, t, T0, z = 1, version = v)$n_comp)
    keep <- ncomp > 0
    expect_equal(union$lower[union$unit == i], min(lows[keep]), tolerance = 1e-10)
    expect_equal(union$upper[union$unit == i], max(ups[keep]), tolerance = 1e-10)
    expect_equal(union$version[union$unit == i], "union")
    # the union contains each version-specific interval; the pooled estimate is
    # a weighted mix, so it lies within the envelope of the version estimates
    ests <- sapply(1:3, function(v) oracle_hist(d, i, t, T0, z = 1, version = v)$estimate)
    expect_true(pooled$estimate[pooled$unit == i] >= min(ests[keep]) - 1e-10 &&
                  pooled$estimate[pooled$unit == i] <= max(ests[keep]) + 1e-10)
  }
  # missing assumed versions fall back to pooled with a warning
  expect_warning(
    did_bounds(d, "unit", "time", "y", "treatment", versions = "assumed",
               assumed_version = ver[1:2]), "pooled comparison")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          versions = "assumed"), "assumed_version")
})

test_that("max_diff radius widens with the horizon", {
  d <- make_panel(16, n_units = 20, n_pre = 8, n_post = 3)
  res <- did_bounds(d, "unit", "time", "y", "treatment", norm = "max_diff",
                    z_treated = 1, z_control = 1)
  r <- res[res$unit == 1, ]
  r <- r[order(r$time), ]
  ratio <- r$error_scale / r$error_scale[1]
  expect_equal(ratio, c(1, 3, 6), tolerance = 1e-10)   # k(k+1)/2
  expect_equal(r$shift / r$shift[1], c(1, 2, 3), tolerance = 1e-10)
})
