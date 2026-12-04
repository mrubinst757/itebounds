oracle_cits <- function(d, i, t_post, T0, window = Inf, norm = "max", z = 1) {
  Y <- wide_panel(d)
  ever <- tapply(d$ever_treated, d$unit, max)[rownames(Y)]
  i <- as.character(i)
  side <- if (ever[i] == 1) 1 else -1
  comp <- setdiff(rownames(Y)[ever != ever[i]], i)
  g <- Y[i, ] - colMeans(Y[comp, , drop = FALSE])
  pred <- function(end, target) {
    idx <- max(1, end - window + 1):end
    fit <- lm(g[idx] ~ idx)
    unname(coef(fit)[1] + coef(fit)[2] * target)
  }
  ti <- match(t_post, as.numeric(colnames(Y)))
  k <- ti - T0
  est <- side * (g[ti] - pred(T0, ti))
  s <- (3 + k):T0
  u <- sapply(s, function(ss) side * (g[ss] - pred(ss - k, ss)))
  scale <- switch(norm, max = max(abs(u)), mean_abs = mean(abs(u)),
                  rms = sqrt(mean(u^2)), l2 = sqrt(sum(u^2)))
  list(estimate = unname(est), scale = scale, errors = unname(u),
       lower = unname(est) - z * scale, upper = unname(est) + z * scale)
}

test_that("cits working model matches an independent implementation", {
  d <- make_panel(30, n_units = 20, n_pre = 7)
  T0 <- max(d$time) - 1
  for (nm in c("max", "mean_abs", "rms", "l2")) {
    res <- did_bounds(d, "unit", "time", "y", "treatment", estimator = "cits",
                      norm = nm, z_treated = 1.5, z_control = 2.5)
    for (i in 1:8) {
      row <- res[res$unit == i, ]
      zz <- if (row$group == "treated") 1.5 else 2.5
      o <- oracle_cits(d, i, max(d$time), T0, norm = nm, z = zz)
      expect_equal(row$estimate, o$estimate, tolerance = 1e-9, info = nm)
      expect_equal(row$lower, o$lower, tolerance = 1e-9, info = nm)
      expect_equal(row$upper, o$upper, tolerance = 1e-9, info = nm)
    }
  }
  # window restricts the periods used to fit each trend
  res3 <- did_bounds(d, "unit", "time", "y", "treatment", estimator = "cits",
                     cits_window = 4, z_treated = 1, z_control = 1)
  for (i in 1:6) {
    o <- oracle_cits(d, i, max(d$time), T0, window = 4)
    expect_equal(res3$lower[res3$unit == i], o$lower, tolerance = 1e-9)
  }
  # pre_period_errors returns the same out-of-sample errors
  e <- pre_period_errors(d, "unit", "time", "y", "treatment", estimator = "cits")
  o <- oracle_cits(d, 2, max(d$time), T0)
  expect_equal(e$error[e$unit == 2], o$errors, tolerance = 1e-9)
  expect_equal(e$period[e$unit == 2], 4:T0)
})

test_that("cits handles several horizons and staggered histories", {
  d <- make_panel(31, n_units = 24, n_pre = 8, n_post = 2)
  T0 <- 8
  res <- did_bounds(d, "unit", "time", "y", "treatment", estimator = "cits",
                    z_treated = 1, z_control = 1)
  for (t in c(9, 10)) {
    for (i in 1:5) {
      row <- res[res$unit == i & res$time == t, ]
      o <- oracle_cits(d, i, t, T0)
      expect_equal(row$estimate, o$estimate, tolerance = 1e-9)
      expect_equal(row$upper, o$upper, tolerance = 1e-9)
    }
  }
})

test_that("cits corrects linear differential trends that first differences cannot", {
  set.seed(5)
  n <- 40; n_t <- 8; psi <- 1
  a <- rep(c(1, 0), each = n / 2)
  d <- do.call(rbind, lapply(seq_len(n), function(i) {
    t <- seq_len(n_t)
    y <- 0.5 * a[i] * t + rnorm(n_t, sd = 0.05) + psi * a[i] * (t == n_t)
    data.frame(unit = i, time = t, y = y, treatment = a[i] * (t == n_t),
               ever_treated = a[i])
  }))
  did <- did_bounds(d, "unit", "time", "y", "treatment", z_treated = 1)
  cits <- did_bounds(d, "unit", "time", "y", "treatment", estimator = "cits",
                     z_treated = 1)
  tr <- did$unit[did$group == "treated"]
  err_did <- abs(did$estimate[did$unit %in% tr & did$z_set == 1] - psi)
  err_cits <- abs(cits$estimate[cits$unit %in% tr & cits$z_set == 1] - psi)
  expect_gt(median(err_did), 0.4)
  expect_lt(median(err_cits), 0.2)
})

# AR calibration -------------------------------------------------------------

oracle_ar <- function(u1, k, p = 1) {
  fit <- suppressWarnings(arima(u1, order = c(p, 0, 0), method = "CSS",
                                include.mean = TRUE))
  phi <- unname(fit$coef[seq_len(p)])
  mu <- unname(fit$coef["intercept"])
  # forecasts by recursion on the demeaned series
  x <- c(u1 - mu)
  fc <- numeric(k)
  hist <- x
  for (j in seq_len(k)) {
    nxt <- sum(phi * rev(tail(hist, p)))
    fc[j] <- nxt
    hist <- c(hist, nxt)
  }
  psi <- numeric(k); psi[1] <- 1                       # psi_0 = 1
  if (k > 1) for (l in 2:k) {
    psi[l] <- sum(sapply(seq_len(min(p, l - 1)), function(j) phi[j] * psi[l - j]))
  }
  cn <- cumsum(psi)
  list(shift = sum(fc + mu), scale = sqrt(fit$sigma2 * sum(cn^2)))
}

test_that("AR calibration matches an independent forecast for several horizons", {
  d <- make_panel(32, n_units = 20, n_pre = 10, n_post = 3)
  res <- did_bounds(d, "unit", "time", "y", "treatment", norm = "ar",
                    z_treated = 2, z_control = 2)
  for (i in 1:6) {
    e1 <- pre_period_errors(d, "unit", "time", "y", "treatment", one_step = TRUE)
    u1 <- e1$error[e1$unit == i]
    for (t in 11:13) {
      k <- t - 10
      o <- oracle_ar(u1, k)
      row <- res[res$unit == i & res$time == t, ]
      expect_equal(row$shift, o$shift, tolerance = 1e-8)
      expect_equal(row$error_scale, o$scale, tolerance = 1e-8)
      expect_equal(row$lower, row$estimate - o$shift - 2 * o$scale, tolerance = 1e-8)
      expect_equal(row$upper, row$estimate - o$shift + 2 * o$scale, tolerance = 1e-8)
    }
  }
  # AR(2)
  res2 <- did_bounds(d, "unit", "time", "y", "treatment", norm = "ar",
                     ar_order = 2, post_periods = 11)
  e1 <- pre_period_errors(d, "unit", "time", "y", "treatment", one_step = TRUE)
  o2 <- oracle_ar(e1$error[e1$unit == 1], 1, p = 2)
  expect_equal(res2$error_scale[res2$unit == 1][1], o2$scale, tolerance = 1e-8)
})

test_that("AR centering reduces bias when violations of parallel trends persist", {
  set.seed(7)
  n <- 80; n_t <- 12; psi <- 1
  a <- rbinom(n, 1, 0.5)
  d <- do.call(rbind, lapply(seq_len(n), function(i) {
    drift <- numeric(n_t); drift[1] <- rnorm(1, sd = 0.3)
    for (t in 2:n_t) drift[t] <- 0.9 * drift[t - 1] + rnorm(1, sd = 0.05)
    y <- cumsum(drift) + psi * a[i] * (seq_len(n_t) == n_t)
    data.frame(unit = i, time = seq_len(n_t), y = y,
               treatment = a[i] * (seq_len(n_t) == n_t), ever_treated = a[i])
  }))
  ar <- did_bounds(d, "unit", "time", "y", "treatment", norm = "ar",
                   z_treated = 1, z_control = 1)
  tr <- ar[ar$group == "treated" & !is.na(ar$estimate), ]
  centered <- tr$estimate - tr$shift
  expect_lt(mean(abs(centered - psi)), mean(abs(tr$estimate - psi)))
})

test_that("new options are validated", {
  d <- make_panel(33, n_units = 16, n_pre = 8)
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          estimator = "cits", norm = "max_diff"), "supports")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          estimator = "cits", norm = "ar"), "requires")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          estimator = "twfe", norm = "ar"), "requires")
  d$x <- 1
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          estimator = "cits", covariates = "x"), "Covariate")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment", ar_order = 0),
               "ar_order")
  expect_error(did_bounds(d, "unit", "time", "y", "treatment",
                          estimator = "cits", cits_window = 2), "cits_window")
  short <- d[d$time >= 7, ]       # 2 pre-treatment periods
  expect_error(did_bounds(short, "unit", "time", "y", "treatment",
                          estimator = "cits"), "Not enough")
  expect_error(did_bounds(short, "unit", "time", "y", "treatment",
                          norm = "ar"), "Not enough")
})
