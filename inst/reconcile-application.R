suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr)
})
setwd("C:/Users/mrubinstein/OneDrive - RAND Corporation/Documents/state-heterogeneity")
suppressMessages(source("01-analysis/R/bound-funs.R"))
suppressMessages(pkgload::load_all("itebounds", quiet = TRUE))

d <- readRDS("01-analysis/_data/analysis-data-fake.RDS")
d <- mutate(d, dataset = "full")

# --- application code ---------------------------------------------------------
app_full <- d
app_trim <- filter(d, year >= 2011)   # dY for 2011 uses 2010 as base
ols_est  <- state_estimates(app_trim, "ols") %>% mutate(dataset = "full")
twfe_est <- state_estimates(app_full, "twfe") %>% mutate(dataset = "full")
ols_abs  <- calculate_bounds(ols_est, "ols", "max_abs", c(1, 1.5, 2), c(1, 1.5, 2))
ols_diff <- calculate_bounds(ols_est, "ols", "max_diff", c(1, 1.5, 2), c(1, 1.5, 2))
twfe_abs <- calculate_bounds(twfe_est, "twfe", "max_abs", c(1, 1.5, 2), c(1, 1.5, 2))
twfe_diff <- calculate_bounds(twfe_est, "twfe", "max_diff", c(1, 1.5, 2), c(1, 1.5, 2))

# --- itebounds ----------------------------------------------------------------
pk <- function(norm, estimator, data) {
  r <- did_bounds(data, "state", "year", "Y", "aca_ever", pre_period_end = 2013, norm = norm,
                  estimator = estimator, z_treated = c(1, 1.5, 2),
                  z_control = c(1, 1.5, 2))
  as.data.frame(r)
}

cmp <- function(app, pkgres, label) {
  m <- merge(transmute(app, state, M, lb, ub),
             transmute(pkgres, state = unit, M = z, plb = lower, pub = upper),
             by = c("state", "M"))
  cat(label, ": n =", nrow(m), " max|lb diff| =", signif(max(abs(m$lb - m$plb)), 3),
      " max|ub diff| =", signif(max(abs(m$ub - m$pub)), 3), "\n")
  invisible(m)
}
cmp(ols_abs,  pk("max", "fd", d), "OLS  max_abs ")
cmp(ols_diff, pk("max_diff", "fd", d), "OLS  max_diff")
cmp(twfe_abs, pk("max", "twfe", d), "TWFE max_abs ")
cmp(twfe_diff, pk("max_diff", "twfe", d), "TWFE max_diff")
