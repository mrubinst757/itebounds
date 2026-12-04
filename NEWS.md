# itebounds 0.2.0

* Rewritten to implement the methods of the paper end to end with a single
  entry point, `did_bounds()`. The previous exploratory functions
  (`state_estimates()`, `calculate_bounds()`, `cits_estimates()`,
  `cross_sectional_estimates()`, `multi_period_estimates()`,
  `ar_sensitivity()`) are removed and replaced by `did_bounds()`, which covers covariates, coarsened treatments,
  multiple post-treatment periods and staggered adoption.
* New: `error_step` argument (`"horizon"`, the default, or `"one"`) controlling
  whether the level summaries use errors of the same step length as the
  post-treatment horizon or adjacent-period errors; `pre_period_errors()` gains
  the same argument (`one_step` is deprecated).
* `plot()` now capitalizes labels (Treated/Control; Negative/Positive/Inconclusive; Sign) and gains `show_tipping = TRUE` to print each unit's tipping point beside its interval.
* New test cross-checking identified sets against Rambachan-Roth `HonestDiD` (added to Suggests).
* New `sd_include_pre` argument: with `norm = "sd"`, also require the pre-treatment second differences to be at most `z` (as in `Delta^SD`); smaller `z` give `NA` bounds.
* `norm = "ar"` is now documented as experimental (one-time message per session).
* New: `summary_fun` argument, a user-supplied summary function `f` of the
  pre-treatment errors (positively homogeneous, not necessarily a norm); the
  bound half-width is `z * f(errors)`. The built-in `"max"`, `"mean_abs"`,
  `"rms"`, `"l2"` options are special cases.
* New: `estimator = "cits"` (comparative linear-trend working model with
  out-of-sample error calibration) and `norm = "ar"` (autoregressive forecast of
  the post-treatment error), the two time-series options mentioned in the
  paper's Discussion.
* New: Rambachan-Roth type rules for extrapolating the evolution of the errors:
  `norm = "max_diff2"` (second-order relative magnitudes), `"sd"` (smoothness
  with an absolute bound) and `"max_step"` (level bound accumulated per step),
  plus `include_reference` for the TWFE relative-magnitudes rule.
* New: `pre_period_errors()`, `tipping_point()`, `simulate_did_panel()`,
  `print`, `summary` and `plot` methods.
* Fixed: the previous implementation hard-coded column names, computed the
  first difference as a lag, swapped the treated/untreated sensitivity
  parameters and relied on regression output formatting.
* Added a test suite and a vignette.
