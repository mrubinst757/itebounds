# itebounds

Bounds on state-specific (unit-level) treatment effects from
difference-in-differences, implementing the approach of

> Rubinstein, Schuler, Stuart, Stein, Griswold, Stone, and Griffin.
> *State policy heterogeneity analyses: considerations and proposals.*
> Journal of Causal Inference.

State-specific effects $\psi_i = Y_i(1) - Y_i(0)$ cannot be point identified,
because one potential outcome is never observed for each state. `itebounds`

1. predicts each state's missing counterfactual with a unit-level
   difference-in-differences working model, giving an estimate $\hat\psi_i$;
2. uses the working model's own prediction errors in the pre-treatment periods
   to calibrate a sensitivity analysis; and
3. reports bounds $\hat\psi_i \pm Z\,f(\tilde\epsilon_i)$, where $f$ is a summary of the errors (e.g., the largest absolute error), over a range of
   sensitivity parameters $Z$, with a tipping point for each state.

## Installation

```r
# from the package directory
install.packages("itebounds", repos = NULL, type = "source")
# or, during development
devtools::load_all("itebounds")
```

## Quick start

```r
library(itebounds)

panel <- simulate_did_panel(n_units = 30, n_pre = 6)
res <- did_bounds(panel, unit = "unit", time = "time", outcome = "y",
                  treatment = "treatment",
                  z_treated = c(1, 1.5, 2), z_control = c(2, 3, 4))
summary(res)
tipping_point(res)
plot(res)
```

## Functionality

| Feature in the paper | Where |
|---|---|
| Unit-level DiD working estimate for treated and untreated states | `did_bounds()` |
| Pre-treatment prediction errors, `Z * f(errors)` calibration with a summary function `f` (max, mean absolute, RMS, L2, or user-supplied) | `did_bounds(norm = ...)`, `did_bounds(summary_fun = ...)`, `pre_period_errors()` |
| Larger sensitivity parameter for untreated states (`Z_1 > Z_0`) | `z_treated`, `z_control` |
| Relative-magnitudes ("max difference") rule, first and second order; smoothness; per-step level rule (Rambachan-Roth type) | `norm = "max_diff"`, `"max_diff2"`, `"sd"`, `"max_step"`, `include_reference` |
| First-difference and TWFE (event-study) variants | `estimator = "fd"` / `"twfe"` |
| Comparative interrupted time-series working model (Discussion) | `estimator = "cits"`, `cits_window` |
| Autoregressive model of the evolution of the errors (Discussion; experimental) | `norm = "ar"`, `ar_order` |
| Fixed half-width with no pre-treatment data | `tau = ` |
| Tipping points | `tipping_point()`, column `tipping_point` |
| Covariate adjustment (stratified, linear) | `covariates`, `covariate_method` |
| Coarsened treatment: pooled, assumed version, union of versions | `versions`, `assumed_version` |
| Multiple post-treatment periods, staggered adoption, no-carryover | `post_periods`, time-varying `treatment`, `carryover` |
| Other contrasts (final period only, switch-on) | `treated_target`, `control_target` |
| Simulation from the paper's data-generating process | `simulate_did_panel()` |

See `vignette("itebounds")` for a worked tour and `?did_bounds` for the full
description of the methods and arguments.

## Validation

* `tests/testthat/` compares the estimates and bounds to independent
  brute-force implementations (single and multiple post-treatment periods,
  staggered adoption, covariates, treatment versions) and checks algebraic
  properties (validity when the half-width equals the true error, exactness
  under parallel trends, tipping points, invariance to row order and outcome
  scaling).
* The first-difference errors equal the year-by-year `lm()` coefficients and
  the TWFE errors equal `fixest::feols()` event-study coefficients.
* `inst/reconcile-application.R` reproduces the bounds from the paper's
  application code to machine precision.
