test_that("estimates and bounds match a brute-force oracle for all norms", {
  d <- make_panel(1)
  for (nm in c("max", "mean_abs", "rms", "l2", "max_diff")) {
    res <- did_bounds(d, "unit", "time", "y", "treatment", norm = nm,
                      z_treated = 1.5, z_control = 2.5)
    o <- oracle_single(d, norm = nm, z_t = 1.5, z_c = 2.5)
    res <- res[order(res$unit), ]
    expect_equal(res$unit, o$unit)
    expect_equal(res$estimate, o$estimate, tolerance = 1e-10, info = nm)
    expect_equal(res$lower, o$lower, tolerance = 1e-10, info = nm)
    expect_equal(res$upper, o$upper, tolerance = 1e-10, info = nm)
  }
})

test_that("twfe long-difference variant matches the oracle", {
  d <- make_panel(2)
  res <- did_bounds(d, "unit", "time", "y", "treatment", estimator = "twfe",
                    z_treated = 2, z_control = 2)
  o <- oracle_single(d, estimator = "twfe", z_t = 2, z_c = 2)
  res <- res[order(res$unit), ]
  expect_equal(res$lower, o$lower, tolerance = 1e-10)
  expect_equal(res$upper, o$upper, tolerance = 1e-10)
})

test_that("pairs of z values are used element-wise", {
  d <- make_panel(3)
  res <- did_bounds(d, "unit", "time", "y", "treatment",
                    z_treated = c(1, 2), z_control = c(3, 4))
  expect_equal(sort(unique(res$z_set)), 1:2)
  tr <- res[res$group == "treated", ]
  ct <- res[res$group == "control", ]
  expect_equal(tr$z, c(1, 2)[tr$z_set])
  expect_equal(ct$z, c(3, 4)[ct$z_set])
  expect_equal(tr$tau, tr$z * tr$error_scale)
  # z_control defaults to z_treated
  res2 <- did_bounds(d, "unit", "time", "y", "treatment", z_treated = c(1, 2))
  expect_equal(res2$z, c(1, 2)[res2$z_set])
})

test_that("sign classification and tipping points are consistent", {
  d <- make_panel(4, n_units = 24)
  res <- did_bounds(d, "unit", "time", "y", "treatment")
  s <- res$sign
  expect_true(all(s[res$lower > 0] == "positive"))
  expect_true(all(s[res$upper < 0] == "negative"))
  expect_true(all(s[res$lower <= 0 & res$upper >= 0] == "inconclusive"))
  tp <- tipping_point(res)
  expect_equal(nrow(tp), length(unique(res$unit)))
  for (k in seq_len(nrow(tp))) {
    u <- tp$unit[k]
    zz <- tp$tipping_point[k]
    dd <- did_bounds(d, "unit", "time", "y", "treatment",
                     z_treated = zz, z_control = zz)
    row <- dd[dd$unit == u, ]
    expect_equal(min(abs(c(row$lower, row$upper))), 0, tolerance = 1e-8)
    # just below the tipping point the sign is determined, just above it is not
    below <- did_bounds(d, "unit", "time", "y", "treatment",
                        z_treated = zz * 0.99, z_control = zz * 0.99)
    above <- did_bounds(d, "unit", "time", "y", "treatment",
                        z_treated = zz * 1.01, z_control = zz * 1.01)
    expect_true(below$sign[below$unit == u] %in% c("positive", "negative"))
    expect_equal(above$sign[above$unit == u], "inconclusive")
  }
})

test_that("bounds are valid when the half-width equals the true counterfactual error", {
  d <- make_panel(5, n_units = 30)
  truth <- unique(d[, c("unit", "psi_i")])
  res <- did_bounds(d, "unit", "time", "y", "treatment", tau = 0)
  m <- merge(res, truth, by = "unit")
  tau_star <- abs(m$estimate - m$psi_i)
  tau_vec <- stats::setNames(tau_star + 1e-9, m$unit)
  res2 <- did_bounds(d, "unit", "time", "y", "treatment", tau = tau_vec)
  m2 <- merge(res2, truth, by = "unit")
  expect_true(all(m2$lower <= m2$psi_i + 1e-8 & m2$upper >= m2$psi_i - 1e-8))
  res3 <- did_bounds(d, "unit", "time", "y", "treatment",
                     tau = stats::setNames(pmax(tau_star - 1e-3, 0), m$unit))
  m3 <- merge(res3, truth, by = "unit")
  nz <- tau_star > 1e-2
  expect_true(any(nz))
  expect_true(all(m3$lower[nz] > m3$psi_i[nz] | m3$upper[nz] < m3$psi_i[nz]))
})

test_that("with parallel trends the working estimate is exact for treated units", {
  d <- make_panel(6, n_units = 20, eps_sd = 0, psi_sd = 0.7)
  truth <- unique(d[, c("unit", "psi_i")])
  res <- did_bounds(d, "unit", "time", "y", "treatment")
  m <- merge(res[res$group == "treated" & res$z_set == 1, ], truth, by = "unit")
  expect_equal(m$estimate, m$psi_i, tolerance = 1e-10)
  expect_equal(m$tau, rep(0, nrow(m)), tolerance = 1e-10)
  # for untreated units the working model targets the average treated effect
  ct <- res[res$group == "control" & res$z_set == 1, ]
  avg_treated <- mean(truth$psi_i[truth$unit %in% res$unit[res$group == "treated"]])
  expect_equal(ct$estimate, rep(avg_treated, nrow(ct)), tolerance = 1e-10)
})

test_that("fixed tau uses no pre-treatment data", {
  d <- make_panel(7)
  d1 <- d[d$time >= max(d$time) - 1, ]   # only one pre-treatment period
  res <- did_bounds(d1, "unit", "time", "y", "treatment", tau = 0.75)
  expect_equal(res$upper - res$lower, rep(1.5, nrow(res)), tolerance = 1e-12)
  expect_true(all(is.na(res$z)))
  expect_equal(res$tipping_point, abs(res$estimate), tolerance = 1e-12)
  expect_error(did_bounds(d1, "unit", "time", "y", "treatment"),
               "Not enough pre-treatment periods")
})

test_that("year-by-year OLS coefficients equal the pre-treatment errors", {
  d <- make_panel(8, n_units = 12, n_pre = 5)
  e <- pre_period_errors(d, "unit", "time", "y", "treatment")
  d$dy <- ave(d$y, d$unit, FUN = function(v) c(NA, diff(v)))
  i <- 1
  grp <- unique(d$ever_treated[d$unit == i])
  dat <- d[d$unit == i | d$ever_treated != grp, ]
  dat$focal <- as.numeric(dat$unit == i)
  coefs <- sapply(2:5, function(t) {
    dd <- dat[dat$time == t, ]
    unname(coef(lm(dy ~ focal, data = dd))["focal"])
  })
  ei <- e[e$unit == i, ]
  # lm gives focal minus comparison for treated focal units; for untreated focal
  # units the package orients errors as (comparison minus focal)
  side <- if (grp == 1) 1 else -1
  expect_equal(side * ei$error, coefs, tolerance = 1e-10)
})

test_that("twfe errors equal fixest event-study coefficients", {
  skip_if_not_installed("fixest")
  d <- make_panel(9, n_units = 10, n_pre = 4)
  T0 <- max(d$time) - 1
  e <- pre_period_errors(d, "unit", "time", "y", "treatment", estimator = "twfe")
  i <- 2
  grp <- unique(d$ever_treated[d$unit == i])
  dat <- d[d$unit == i | d$ever_treated != grp, ]
  dat$focal <- as.numeric(dat$unit == i)
  fit <- fixest::feols(y ~ i(time, focal, ref = T0) | unit + time, data = dat)
  cf <- stats::coef(fit)
  ei <- e[e$unit == i, ]
  side <- if (grp == 1) 1 else -1
  expect_equal(unname(side * ei$error),
               unname(cf[paste0("time::", ei$period, ":focal")]),
               tolerance = 1e-8)
})

test_that("pre_period_errors reproduces the error scale used by did_bounds", {
  d <- make_panel(10)
  e <- pre_period_errors(d, "unit", "time", "y", "treatment")
  res <- did_bounds(d, "unit", "time", "y", "treatment", z_treated = 1)
  mx <- tapply(abs(e$error), e$unit, max)
  r1 <- res[res$z_set == 1, ]
  expect_equal(as.vector(mx[as.character(r1$unit)]), r1$error_scale, tolerance = 1e-10)
})
