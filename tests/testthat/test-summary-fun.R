test_that("summary_fun reproduces the built-in summaries and works with cits", {
  d <- make_panel(50, n_units = 16, n_pre = 7)
  for (pair in list(list("max", function(u) max(abs(u))),
                    list("mean_abs", function(u) mean(abs(u))),
                    list("rms", function(u) sqrt(mean(u^2))),
                    list("l2", function(u) sqrt(sum(u^2))))) {
    a <- did_bounds(d, "unit", "time", "y", "treatment", norm = pair[[1]],
                    z_treated = 1.3, z_control = 2.2)
    b <- did_bounds(d, "unit", "time", "y", "treatment", summary_fun = pair[[2]],
                    z_treated = 1.3, z_control = 2.2)
    expect_equal(b$lower, a$lower, tolerance = 1e-12)
    expect_equal(b$upper, a$upper, tolerance = 1e-12)
    expect_equal(attr(b, "settings")$norm, "custom")
  }
  # a custom summary: the median absolute error (positively homogeneous)
  med <- function(u) median(abs(u))
  r <- did_bounds(d, "unit", "time", "y", "treatment", summary_fun = med,
                  z_treated = 1, z_control = 1)
  e <- pre_period_errors(d, "unit", "time", "y", "treatment")
  expect_equal(r$error_scale[r$unit == 3][1],
               median(abs(e$error[e$unit == 3])), tolerance = 1e-12)
  # works with the CITS working model too
  c1 <- did_bounds(d, "unit", "time", "y", "treatment", estimator = "cits",
                   norm = "mean_abs", z_treated = 1, z_control = 1)
  c2 <- did_bounds(d, "unit", "time", "y", "treatment", estimator = "cits",
                   summary_fun = function(u) mean(abs(u)), z_treated = 1,
                   z_control = 1)
  expect_equal(c2$lower, c1$lower, tolerance = 1e-12)
})

test_that("summary_fun is validated and norm is ignored with a warning", {
  d <- make_panel(51, n_units = 12, n_pre = 6)
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          summary_fun = "max"), "function")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          summary_fun = function(u) -1), "nonnegative")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          summary_fun = function(u) c(1, 2)), "single")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          summary_fun = function(u) max(abs(u)) + 1),
               "homogeneous")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          summary_fun = function(u) max(u)),   # not even in |c|
               "homogeneous")
  expect_warning(did_bounds(d, "unit", "time", "y", "treatment", norm = "rms",
                            summary_fun = function(u) max(abs(u))), "ignored")
})

test_that("rescaling invariance holds for homogeneous summaries only", {
  d <- make_panel(52, n_units = 14, n_pre = 6)
  d2 <- d; d2$y <- 4 * d$y
  f <- function(u) mean(abs(u))
  a <- did_bounds(d, "unit", "time", "y", "treatment", summary_fun = f)
  b <- did_bounds(d2, "unit", "time", "y", "treatment", summary_fun = f)
  expect_equal(b$lower, 4 * a$lower, tolerance = 1e-10)
  expect_equal(b$tipping_point, a$tipping_point, tolerance = 1e-10)
})
