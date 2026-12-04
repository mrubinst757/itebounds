# Independent brute-force implementation of the estimator for a single
# treatment time (written without the package internals), used as an oracle.

wide_panel <- function(d, value = "y") {
  units <- sort(unique(d$unit)); times <- sort(unique(d$time))
  m <- matrix(NA_real_, length(units), length(times),
              dimnames = list(units, times))
  m[cbind(match(d$unit, units), match(d$time, times))] <- d[[value]]
  m
}

# Oracle for the last period as the single post period; binary treatment given
# by the unit-level indicator `ever_treated`.
oracle_single <- function(d, norm = "max", estimator = "fd", z_t = 1, z_c = 1) {
  Y <- wide_panel(d)
  ever <- tapply(d$ever_treated, d$unit, max)[rownames(Y)]
  nT <- ncol(Y); T0 <- nT - 1L
  res <- lapply(rownames(Y), function(i) {
    side <- if (ever[i] == 1) 1 else -1
    comp <- setdiff(rownames(Y)[ever != ever[i]], i)
    chg <- function(s, b) mean(Y[comp, s] - Y[comp, b])
    psi <- side * ((Y[i, nT] - Y[i, T0]) - chg(nT, T0))
    one_step <- function() {
      sapply(2:T0, function(s) side * ((Y[i, s] - Y[i, s - 1]) - chg(s, s - 1)))
    }
    if (norm == "max_diff") {
      u1 <- one_step()
      scale <- max(abs(diff(u1))); shift <- u1[length(u1)]
    } else if (estimator == "fd") {
      u <- one_step()
      scale <- switch(norm, max = max(abs(u)), mean_abs = mean(abs(u)),
                      rms = sqrt(mean(u^2)), l2 = sqrt(sum(u^2)))
      shift <- 0
    } else {
      u <- sapply(1:(T0 - 1), function(s) side * ((Y[i, s] - Y[i, T0]) - chg(s, T0)))
      scale <- max(abs(u)); shift <- 0
    }
    z <- if (side > 0) z_t else z_c
    data.frame(unit = as.numeric(i), estimate = psi, scale = scale,
               lower = psi - shift - z * scale, upper = psi - shift + z * scale)
  })
  do.call(rbind, res)
}

make_panel <- function(seed = 1, n_units = 16, n_pre = 5, ...) {
  set.seed(seed)
  simulate_did_panel(n_units = n_units, n_pre = n_pre, ...)
}
