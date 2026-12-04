test_that("input validation gives informative errors", {
  d <- make_panel(20)
  expect_error(did_bounds("x", "unit", "time", "y", "treatment"), "data frame")
  expect_error(did_bounds(d, "unit", "time", "nope", "treatment"), "not found")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          z_treated = c(1, 2), z_control = 1), "same length")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          z_treated = -1), "non-negative")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment", tau = -1),
               "non-negative")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment", carryover = -1),
               "carryover")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          pre_period_end = 100), "pre_period_end")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          post_periods = 1), "after")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          tau = c(a = 1, b = 2)), "named by unit")

  bad <- d; bad$treatment[1] <- -1
  expect_error(did_bounds(bad, "unit", "time", "y", "treatment"), "non-negative integers")
  bad <- d; bad$treatment[1] <- 0.5
  expect_error(did_bounds(bad, "unit", "time", "y", "treatment"), "non-negative integers")
  bad <- d; bad$treatment[1] <- NA
  expect_error(did_bounds(bad, "unit", "time", "y", "treatment"), "missing")
  bad <- rbind(d, d[1, ])
  expect_error(did_bounds(bad, "unit", "time", "y", "treatment"), "multiple rows")
  none <- d; none$treatment <- 0
  expect_error(did_bounds(none, "unit", "time", "y", "treatment"), "No unit")
  bad <- d; bad$time <- as.character(bad$time)
  expect_error(did_bounds(bad, "unit", "time", "y", "treatment"), "numeric")
  bad <- d; bad$treatment <- 1
  expect_error(did_bounds(bad, "unit", "time", "y", "treatment"),
               "first period")
})

test_that("warnings are issued for questionable settings", {
  d <- make_panel(21)
  expect_warning(did_bounds(d, "unit", "time", "y", "treatment",
                            z_treated = 2, z_control = 1), "smaller")
  d3 <- d[d$time >= max(d$time) - 2, ]   # two pre-treatment periods
  expect_warning(r <- did_bounds(d3, "unit", "time", "y", "treatment",
                                 norm = "max_diff"), "Using norm")
  expect_equal(attr(r, "settings")$norm, "max")
})

test_that("missing outcomes give NA results with a warning", {
  d <- make_panel(22)
  d$y[d$unit == 3 & d$time == max(d$time)] <- NA
  expect_warning(r <- did_bounds(d, "unit", "time", "y", "treatment"), NA)
  expect_false(3 %in% r$unit)    # unit with missing post outcome is skipped
  d <- make_panel(22)
  d$y[d$unit == 3 & d$time == 3] <- NA   # missing in a pre-period
  r <- did_bounds(d, "unit", "time", "y", "treatment")
  expect_true(3 %in% r$unit)
})

test_that("no comparison units yields NA with a warning", {
  d <- make_panel(23, n_units = 12, n_post = 2)   # everyone adopts at the first post period
  # nobody switches treatment on exactly at the second post period
  expect_warning(
    r <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = 7,
                    control_target = "switch_on", tau = 1),
    "no valid comparison")
  expect_true(all(is.na(r$estimate[r$group == "control"])))
  expect_true(all(is.na(r$lower[r$group == "control"])))
  expect_false(any(is.na(r$estimate[r$group == "treated"])))
})

test_that("results are invariant to row order and unit labels", {
  d <- make_panel(24)
  r1 <- did_bounds(d, "unit", "time", "y", "treatment")
  d2 <- d[sample(nrow(d)), ]
  r2 <- did_bounds(d2, "unit", "time", "y", "treatment")
  expect_equal(r1[order(r1$unit, r1$z_set), c("unit", "lower", "upper")],
               r2[order(r2$unit, r2$z_set), c("unit", "lower", "upper")],
               ignore_attr = TRUE)
  d$unit <- paste0("S", d$unit)
  r3 <- did_bounds(d, "unit", "time", "y", "treatment")
  expect_equal(sort(r3$lower), sort(r1$lower), tolerance = 1e-12)
  expect_type(r3$unit, "character")
})

test_that("shifting the outcome or rescaling it behaves as expected", {
  d <- make_panel(25)
  r <- did_bounds(d, "unit", "time", "y", "treatment")
  d2 <- d; d2$y <- 3 * d$y + 10
  r2 <- did_bounds(d2, "unit", "time", "y", "treatment")
  expect_equal(r2$estimate, 3 * r$estimate, tolerance = 1e-10)
  expect_equal(r2$lower, 3 * r$lower, tolerance = 1e-10)
  expect_equal(r2$upper, 3 * r$upper, tolerance = 1e-10)
  expect_equal(r2$tipping_point, r$tipping_point, tolerance = 1e-10)
  # negative scaling flips the sign and the interval
  d3 <- d; d3$y <- -d$y
  r3 <- did_bounds(d3, "unit", "time", "y", "treatment")
  expect_equal(r3$lower, -r$upper, tolerance = 1e-10)
  expect_equal(r3$upper, -r$lower, tolerance = 1e-10)
})

test_that("bounds widen weakly in z and tipping points do not depend on z", {
  d <- make_panel(26)
  r <- did_bounds(d, "unit", "time", "y", "treatment", z_treated = c(0, 1, 2))
  for (u in unique(r$unit)) {
    ru <- r[r$unit == u, ]
    ru <- ru[order(ru$z_set), ]
    expect_true(all(diff(ru$upper - ru$lower) >= -1e-12))
    expect_equal(length(unique(ru$tipping_point)), 1)
  }
  # z = 0 collapses the bounds to the working estimate
  r0 <- r[r$z_set == 1, ]
  expect_equal(r0$lower, r0$estimate)
  expect_equal(r0$upper, r0$estimate)
})

test_that("print, summary, tipping_point and plot methods work", {
  d <- make_panel(27, n_units = 20)
  r <- did_bounds(d, "unit", "time", "y", "treatment")
  expect_output(print(r), "itebounds")
  s <- summary(r)
  expect_s3_class(s, "summary.itebounds")
  expect_equal(sum(s$n[s$z_set == 1]), length(unique(r$unit)))
  expect_equal(s$positive + s$negative + s$inconclusive + s$missing, s$n)
  expect_output(print(s), "Sign classification")
  expect_error(tipping_point(data.frame(a = 1)), "did_bounds")
  skip_if_not_installed("ggplot2")
  p <- plot(r)
  expect_s3_class(p, "ggplot")
  expect_error(plot(r, z_set = 99), "No rows")
})

test_that("simulate_did_panel returns a well-formed panel", {
  set.seed(1)
  d <- simulate_did_panel(n_units = 12, n_pre = 4, n_post = 2, staggered = TRUE,
                          n_versions = 2)
  expect_equal(nrow(d), 12 * 6)
  expect_true(all(c("unit", "time", "y", "treatment", "ever_treated", "adopt_time",
                    "y0", "y1", "psi_i") %in% names(d)))
  expect_true(all(d$treatment[d$time < 5] == 0))
  expect_true(all(d$treatment %in% c(0, 1, 2)))
  expect_true(all(d$adopt_time[d$ever_treated == 0] == Inf))
  expect_true(all(d$adopt_time[d$ever_treated == 1] %in% c(5, 6)))
  expect_equal(d$y, ifelse(d$treatment > 0, d$y1, d$y0), tolerance = 1e-12)
  expect_error(simulate_did_panel(n_units = 1))
})

test_that("sign_counts counts conclusive specifications per unit", {
  d <- make_panel(28, n_units = 20)
  specs <- list(
    a = did_bounds(d, "unit", "time", "y", "treatment"),
    b = did_bounds(d, "unit", "time", "y", "treatment", norm = "max_diff"),
    c = did_bounds(d, "unit", "time", "y", "treatment", estimator = "twfe"))
  sc <- sign_counts(specs)
  expect_equal(nrow(sc), length(unique(d$unit)))
  expect_equal(sc$positive + sc$negative + sc$inconclusive, sc$n)
  expect_true(all(sc$n == 3))
  manual <- sapply(sc$unit, function(u) {
    sum(sapply(specs, function(s) {
      r <- s[s$unit == u & s$z_set == max(s$z_set), ]
      r$sign == "positive"
    }))
  })
  expect_equal(sc$positive, as.integer(manual))
  expect_equal(sign_counts(specs[[1]])$n, rep(1, nrow(sc)))
  expect_error(sign_counts(list(1, 2)), "list of objects")
})
