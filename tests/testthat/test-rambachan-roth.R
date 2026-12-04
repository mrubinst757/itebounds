# Rambachan-Roth type restrictions: hand formulas and extremal-path tightness ---

# Panel with one treated unit whose deviation from the controls' path is
# delta (anchored so that delta[T0] = 0), plus identical control units.
extremal_panel <- function(delta_pre, delta_post, psi = 1.3, n_ctrl = 5, seed = 1) {
  set.seed(seed)
  T0 <- length(delta_pre)
  n_t <- T0 + length(delta_post)
  delta <- c(delta_pre - delta_pre[T0], delta_post + 0)
  yc <- cumsum(c(0, rnorm(n_t - 1)))
  post <- seq_len(n_t) > T0
  rbind(
    data.frame(unit = 1, time = seq_len(n_t), y = yc + delta + psi * post,
               treatment = as.numeric(post)),
    do.call(rbind, lapply(seq_len(n_ctrl), function(j)
      data.frame(unit = 1 + j, time = seq_len(n_t), y = yc, treatment = 0))))
}

dd_bounds_unit1 <- function(panel, ...) {
  r <- did_bounds(panel, "unit", "time", "y", "treatment", z_treated = 1,
                  z_control = 1, ...)
  r <- r[r$unit == 1, ]
  r[order(r$time), ]
}

test_that("TWFE first-order relative magnitudes: formula and tightness", {
  dpre <- c(0.3, -0.2, 0.5, 0.1, -1.5, 0.2)              # T0 = 6 (anchored to 0)
  e <- c((dpre - dpre[6])[1:5], 0)                        # errors incl. reference
  m1 <- max(abs(diff(e)))
  m1_excl <- max(abs(diff(e[-length(e)])))
  for (inc in c(TRUE, FALSE)) {
    m <- if (inc) m1 else m1_excl
    # extremal upward path: each post change equals m
    dpost <- m * (1:3)
    p <- extremal_panel(dpre, dpost)
    r <- dd_bounds_unit1(p, estimator = "twfe", norm = "max_diff",
                         include_reference = inc)
    expect_equal(r$error_scale, m * (1:3), tolerance = 1e-9)
    expect_equal(r$shift, rep(0, 3))
    expect_equal(r$lower, rep(1.3, 3), tolerance = 1e-9)    # truth at the lower end
    # extremal downward path: truth at the upper end
    r2 <- dd_bounds_unit1(extremal_panel(dpre, -dpost), estimator = "twfe",
                          norm = "max_diff", include_reference = inc)
    expect_equal(r2$upper, rep(1.3, 3), tolerance = 1e-9)
  }
  expect_gt(m1, m1_excl)   # the reference pair matters for this path
})

test_that("TWFE second-order relative magnitudes and smoothness: formulas and tightness", {
  dpre <- c(0.3, -0.2, 0.5, 0.1, -0.4, 0.2)
  e <- c((dpre - dpre[6])[1:5], 0)
  n <- length(e)
  m2 <- max(abs(diff(e, differences = 2)))
  a0 <- e[n] - e[n - 1]
  ks <- 1:3
  center <- ks * a0
  # extremal: every post second difference equals +m2
  slope <- a0 + m2 * (1:3)
  dpost <- cumsum(slope)
  r <- dd_bounds_unit1(extremal_panel(dpre, dpost), estimator = "twfe",
                       norm = "max_diff2")
  expect_equal(r$shift, center, tolerance = 1e-9)
  expect_equal(r$error_scale, m2 * ks * (ks + 1) / 2, tolerance = 1e-9)
  expect_equal(r$lower, rep(1.3, 3), tolerance = 1e-9)
  # extremal downward
  dpost2 <- cumsum(a0 - m2 * (1:3))
  r2 <- dd_bounds_unit1(extremal_panel(dpre, dpost2), estimator = "twfe",
                        norm = "max_diff2")
  expect_equal(r2$upper, rep(1.3, 3), tolerance = 1e-9)
  # smoothness with absolute M = z: second differences bounded by z
  M <- 0.4
  slope_sd <- a0 + M * (1:3)
  rs <- did_bounds(extremal_panel(dpre, cumsum(slope_sd)), "unit", "time", "y",
                   "treatment", estimator = "twfe", norm = "sd",
                   z_treated = M, z_control = M)
  rs <- rs[rs$unit == 1, ]; rs <- rs[order(rs$time), ]
  expect_equal(rs$shift, center, tolerance = 1e-9)
  expect_equal(rs$lower, rep(1.3, 3), tolerance = 1e-9)
  # M = 0 extrapolates the last pre-treatment trend: bounds collapse onto the truth
  r0 <- did_bounds(extremal_panel(dpre, cumsum(rep(a0, 3))), "unit", "time", "y",
                   "treatment", estimator = "twfe", norm = "sd", z_treated = 0,
                   z_control = 0)
  r0 <- r0[r0$unit == 1, ]
  expect_equal(r0$lower, rep(1.3, 3), tolerance = 1e-9)
  expect_equal(r0$upper, rep(1.3, 3), tolerance = 1e-9)
})

test_that("first-difference relative magnitudes, smoothness and per-step rules: formulas and tightness", {
  dpre <- c(0.3, -0.2, 0.5, 0.1, -0.4, 0.2)
  d <- dpre - dpre[6]
  u <- diff(d)                       # one-step errors for s = 2..T0
  n <- length(u); ks <- 1:3
  # --- max_diff: u drifts by at most m1 per step from u_T0
  m1 <- max(abs(diff(u)))
  upost <- u[n] + m1 * (1:3)
  dpost <- cumsum(upost)             # delta_{T0+k} (delta_T0 = 0)
  r <- dd_bounds_unit1(extremal_panel(dpre, dpost), norm = "max_diff")
  expect_equal(r$shift, ks * u[n], tolerance = 1e-9)
  expect_equal(r$error_scale, m1 * ks * (ks + 1) / 2, tolerance = 1e-9)
  expect_equal(r$lower, rep(1.3, 3), tolerance = 1e-9)
  # --- max_diff2: second differences of u bounded by m2
  m2 <- max(abs(diff(u, differences = 2)))
  a0 <- u[n] - u[n - 1]
  upost2 <- u[n] + a0 * (1:3) + m2 * (1:3) * (2:4) / 2
  r2 <- dd_bounds_unit1(extremal_panel(dpre, cumsum(upost2)), norm = "max_diff2")
  expect_equal(r2$shift, ks * u[n] + a0 * ks * (ks + 1) / 2, tolerance = 1e-9)
  expect_equal(r2$error_scale, m2 * ks * (ks + 1) * (ks + 2) / 6, tolerance = 1e-9)
  expect_equal(r2$lower, rep(1.3, 3), tolerance = 1e-9)
  # --- sd with absolute M
  M <- 0.15
  upost3 <- u[n] + a0 * (1:3) + M * (1:3) * (2:4) / 2
  r3 <- did_bounds(extremal_panel(dpre, cumsum(upost3)), "unit", "time", "y",
                   "treatment", norm = "sd", z_treated = M, z_control = M)
  r3 <- r3[r3$unit == 1, ]; r3 <- r3[order(r3$time), ]
  expect_equal(r3$lower, rep(1.3, 3), tolerance = 1e-9)
  # --- max_step: every post-treatment one-step error equals +max|u|
  mx <- max(abs(u))
  r4 <- dd_bounds_unit1(extremal_panel(dpre, cumsum(rep(mx, 3))), norm = "max_step")
  expect_equal(r4$error_scale, mx * ks, tolerance = 1e-9)
  expect_equal(r4$shift, rep(0, 3))
  expect_equal(r4$lower, rep(1.3, 3), tolerance = 1e-9)
  r5 <- dd_bounds_unit1(extremal_panel(dpre, cumsum(rep(-mx, 3))), norm = "max_step")
  expect_equal(r5$upper, rep(1.3, 3), tolerance = 1e-9)
})

test_that("admissible random error paths stay within the bounds", {
  set.seed(11)
  dpre <- cumsum(rnorm(8, sd = 0.3)); T0 <- length(dpre)
  d <- dpre - dpre[T0]
  u <- diff(d)
  n <- length(u)
  m1 <- max(abs(diff(u))); m2 <- max(abs(diff(u, differences = 2)))
  a0 <- u[n] - u[n - 1]
  for (rep in 1:25) {
    # path with second differences uniformly in [-m2, m2]
    s2 <- runif(3, -m2, m2)
    slope <- a0 + cumsum(s2)
    upost <- u[n] + cumsum(slope)
    dpost <- cumsum(upost)
    r <- dd_bounds_unit1(extremal_panel(dpre, dpost), norm = "max_diff2")
    expect_true(all(r$lower <= 1.3 + 1e-9 & r$upper >= 1.3 - 1e-9))
    # path with first differences of u in [-m1, m1]
    upost1 <- u[n] + cumsum(runif(3, -m1, m1))
    r1 <- dd_bounds_unit1(extremal_panel(dpre, cumsum(upost1)), norm = "max_diff")
    expect_true(all(r1$lower <= 1.3 + 1e-9 & r1$upper >= 1.3 - 1e-9))
  }
})

test_that("existing max_diff behaviour is unchanged and tipping points hold for new rules", {
  d <- make_panel(40, n_units = 16, n_pre = 8)
  for (nm in c("max_diff2", "sd", "max_step")) {
    for (est in c("fd", "twfe")) {
      if (nm == "max_step" && est == "twfe") next
      r <- did_bounds(d, "unit", "time", "y", "treatment", norm = nm,
                      estimator = est, z_treated = 1, z_control = 1)
      tp <- tipping_point(r)
      for (k in 1:3) {
        u <- tp$unit[k]
        z <- tp$tipping_point[k]
        rr <- did_bounds(d, "unit", "time", "y", "treatment", norm = nm,
                         estimator = est, z_treated = z, z_control = z)
        row <- rr[rr$unit == u, ]
        expect_equal(min(abs(c(row$lower, row$upper))), 0, tolerance = 1e-8,
                     info = paste(nm, est))
      }
    }
  }
  # include_reference matters only for twfe + max_diff
  a <- did_bounds(d, "unit", "time", "y", "treatment", estimator = "twfe",
                  norm = "max_diff")
  b <- did_bounds(d, "unit", "time", "y", "treatment", estimator = "twfe",
                  norm = "max_diff", include_reference = TRUE)
  expect_true(all(b$error_scale >= a$error_scale - 1e-12))
  expect_true(any(b$error_scale > a$error_scale + 1e-12))
  f1 <- did_bounds(d, "unit", "time", "y", "treatment", norm = "max_diff")
  f2 <- did_bounds(d, "unit", "time", "y", "treatment", norm = "max_diff",
                   include_reference = TRUE)
  expect_equal(f1$error_scale, f2$error_scale)
})

test_that("new rules validate their inputs", {
  d <- make_panel(41, n_units = 16, n_pre = 8)
  expect_error(did_bounds(d, "unit", "time", "y", "treatment", norm = "max_step",
                          estimator = "twfe"), "max_step")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment", norm = "sd",
                          estimator = "cits"), "supports")
  short <- d[d$time >= 7, ]    # two pre-treatment periods
  expect_error(did_bounds(short, "unit", "time", "y", "treatment",
                          norm = "max_diff2"), "Not enough")
  three <- d[d$time >= 6, ]    # three pre-treatment periods: sd (fd) ok, max_diff2 (fd) not
  expect_error(did_bounds(three, "unit", "time", "y", "treatment",
                          norm = "max_diff2"), "Not enough")
  expect_s3_class(did_bounds(three, "unit", "time", "y", "treatment", norm = "sd"),
                  "itebounds")
})
