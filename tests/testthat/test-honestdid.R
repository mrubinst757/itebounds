# Cross-check against Rambachan-Roth's HonestDiD (identified sets, not CIs).
# For each treated unit, the TWFE long-difference event-study coefficients
# (pre-periods relative to the last pre-period, plus one post period) are fed to
# HonestDiD's internal identified-set routines with a tiny/zero sampling error.

hd_setup <- function() {
  d <- simulate_did_panel(n_units = 24, n_pre = 7, n_post = 1)
  Y <- wide_panel(d); T0 <- 7L; tp <- 8L
  trt <- tapply(d$treatment, d$unit, max)
  cm <- colMeans(Y[names(trt)[trt == 0], ])
  list(d = d, Y = Y, T0 = T0, tp = tp, treated = names(trt)[trt == 1], cm = cm)
}
hd_beta <- function(s, i) {
  b <- (s$Y[i, ] - s$Y[i, s$T0]) - (s$cm - s$cm[s$T0])
  b[c(1:(s$T0 - 1), s$tp)]
}

test_that("max_diff identified sets equal HonestDiD Delta^RM", {
  skip_if_not_installed("HonestDiD")
  set.seed(3); s <- hd_setup(); ns <- asNamespace("HonestDiD")
  zs <- c(0.5, 1, 2)
  res <- did_bounds(s$d, "unit", "time", "y", "treatment", estimator = "twfe",
                    norm = "max_diff", include_reference = TRUE,
                    z_treated = zs, z_control = zs)
  for (i in s$treated) for (z in zs) {
    h <- ns$.compute_IDset_DeltaRM(z, hd_beta(s, i), 1, s$T0 - 1, 1)
    r <- res[res$unit == i & res$z == z, ]
    expect_equal(r$lower, h$id.lb, tolerance = 1e-8)
    expect_equal(r$upper, h$id.ub, tolerance = 1e-8)
  }
})

test_that("max_diff2 identified sets equal HonestDiD Delta^SDRM (feasible pieces)", {
  skip_if_not_installed("HonestDiD")
  set.seed(3); s <- hd_setup(); ns <- asNamespace("HonestDiD")
  zs <- c(0.5, 1, 2); np <- s$T0 - 1L
  res <- did_bounds(s$d, "unit", "time", "y", "treatment", estimator = "twfe",
                    norm = "max_diff2", include_reference = TRUE,
                    z_treated = zs, z_control = zs)
  for (i in s$treated) for (z in zs) {
    b <- hd_beta(s, i)
    # HonestDiD returns the point estimate as a placeholder when a fixed-s LP is
    # infeasible and then unions it in; drop those placeholders.
    lo <- Inf; hi <- -Inf
    for (sg in -(np - 2):0) for (mp in c(TRUE, FALSE)) {
      h <- tryCatch(ns$.compute_IDset_DeltaSDRM_fixedS(sg, z, mp, b, 1, np, 1),
                    error = function(e) NULL)
      if (is.null(h)) next
      if (isTRUE(all.equal(h$id.lb, h$id.ub)) && isTRUE(all.equal(h$id.lb, b[np + 1]))) next
      lo <- min(lo, h$id.lb); hi <- max(hi, h$id.ub)
    }
    r <- res[res$unit == i & res$z == z, ]
    lo <- min(lo, r$estimate); hi <- max(hi, r$estimate)  # point est. when all infeasible
    if (is.finite(lo) && lo < r$estimate - 1e-8) expect_equal(r$lower, lo, tolerance = 1e-6)
    if (is.finite(hi) && hi > r$estimate + 1e-8) expect_equal(r$upper, hi, tolerance = 1e-6)
  }
})

test_that("sd_include_pre gives NA bounds when z is below the pre-period curvature", {
  set.seed(3); s <- hd_setup()
  zs <- c(0.05, 1, 5)
  r0 <- did_bounds(s$d, "unit", "time", "y", "treatment", estimator = "twfe",
                   norm = "sd", z_treated = zs, z_control = zs)
  r1 <- did_bounds(s$d, "unit", "time", "y", "treatment", estimator = "twfe",
                   norm = "sd", z_treated = zs, z_control = zs,
                   sd_include_pre = TRUE)
  expect_false(anyNA(r0$lower))
  expect_true(anyNA(r1$lower[r1$z == 0.05]))
  ok <- !is.na(r1$lower)
  expect_equal(r1$lower[ok], r0$lower[ok])
  expect_true(all(r1$tipping_point >= r0$tipping_point - 1e-12))
})
