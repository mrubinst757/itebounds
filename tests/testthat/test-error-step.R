test_that("error_step = 'one' matches 'horizon' at the first post period", {
  d <- make_panel(60, n_units = 20, n_pre = 6, n_post = 3)
  a <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = 7,
                  error_step = "horizon")
  b <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = 7,
                  error_step = "one")
  expect_equal(a$lower, b$lower, tolerance = 1e-12)
  expect_equal(a$error_scale, b$error_scale, tolerance = 1e-12)
})

test_that("error_step controls which pre-period errors are summarized, without scaling by k", {
  d <- make_panel(61, n_units = 24, n_pre = 8, n_post = 3)
  k <- 3
  T0 <- 8
  for (es in c("horizon", "one")) {
    res <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = T0 + k,
                      error_step = es, norm = "max")
    e <- pre_period_errors(d, "unit", "time", "y", "treatment",
                           horizon = T0 + k, error_step = es)
    expected <- tapply(abs(e$error), e$unit, max)
    got <- tapply(res$error_scale, res$unit, function(x) x[1])
    nm <- intersect(names(expected), names(got))
    expect_gt(length(nm), 10)
    expect_equal(unname(got[nm]), unname(expected[nm]), tolerance = 1e-12,
                 info = es)
    # the half-width is z times the summary: no extra factor of k
    expect_equal(res$tau, res$z * res$error_scale, tolerance = 1e-12)
  }
  # the two settings use different numbers of errors and different errors
  a <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = T0 + k,
                  error_step = "horizon")
  b <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = T0 + k,
                  error_step = "one")
  expect_lt(max(a$n_errors), max(b$n_errors))
  expect_false(isTRUE(all.equal(a$error_scale, b$error_scale)))
})

test_that("error_step applies to custom summaries and to cits", {
  d <- make_panel(62, n_units = 20, n_pre = 9, n_post = 3)
  f <- function(u) mean(abs(u))
  a <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = 12,
                  summary_fun = f, error_step = "one")
  b <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = 12,
                  norm = "mean_abs", error_step = "one")
  expect_equal(a$lower, b$lower, tolerance = 1e-12)

  ch <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = 12,
                   estimator = "cits", error_step = "horizon")
  co <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = 12,
                   estimator = "cits", error_step = "one")
  e1 <- pre_period_errors(d, "unit", "time", "y", "treatment", horizon = 12,
                          estimator = "cits", error_step = "one")
  exp1 <- tapply(abs(e1$error), e1$unit, max)
  got <- tapply(co$error_scale, co$unit, function(x) x[1])
  nm <- intersect(names(exp1), names(got))
  expect_gt(length(nm), 8)
  expect_equal(unname(got[nm]), unname(exp1[nm]), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(ch$error_scale, co$error_scale)))
})

test_that("error_step is ignored by twfe and by the trend rules, and is validated", {
  d <- make_panel(63, n_units = 20, n_pre = 8, n_post = 3)
  for (args in list(list(estimator = "twfe"), list(norm = "max_diff"),
                    list(norm = "max_step"), list(norm = "ar"))) {
    a <- do.call(did_bounds, c(list(d, "unit", "time", "y", "treatment",
                                    post_periods = 11, error_step = "horizon"), args))
    b <- do.call(did_bounds, c(list(d, "unit", "time", "y", "treatment",
                                    post_periods = 11, error_step = "one"), args))
    expect_equal(a$lower, b$lower, tolerance = 1e-12, info = names(args))
    expect_equal(a$upper, b$upper, tolerance = 1e-12, info = names(args))
  }
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          error_step = "two"), "should be one of")
  r <- did_bounds(d, "unit", "time", "y", "treatment", post_periods = 11,
                  error_step = "one")
  expect_equal(attr(r, "settings")$error_step, "one")
  expect_output(print(r), "one-step errors")
})
