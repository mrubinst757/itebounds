#' itebounds: Bounds on State-Specific Treatment Effects from Difference-in-Differences
#'
#' Implements the partial-identification approach to state-specific (unit-level)
#' treatment effects described in "State policy heterogeneity analyses:
#' considerations and proposals". For every unit (e.g., state) the package
#' forms a unit-level difference-in-differences working estimate of the
#' unobserved counterfactual outcome, uses prediction errors of the same working
#' model in the pre-treatment periods to calibrate a sensitivity parameter, and
#' reports bounds on the state-specific effect
#' \eqn{\psi_i = Y_i(1) - Y_i(0)}.
#'
#' @section Main functions:
#' \describe{
#'   \item{[did_bounds()]}{Estimates the state-specific effects and computes
#'     bounds for each unit, post-treatment period, and value of the sensitivity
#'     parameter. Supports covariate adjustment, coarsened (multi-version)
#'     treatments, multiple post-treatment periods, and staggered adoption.}
#'   \item{[pre_period_errors()]}{Returns the pre-treatment prediction errors
#'     used to calibrate the bounds, for diagnostics.}
#'   \item{[tipping_point()]}{Returns, for each unit, the smallest value of the
#'     sensitivity parameter at which the bounds contain zero.}
#'   \item{[simulate_did_panel()]}{Simulates panels from the data-generating
#'     process of the paper's appendix, with the true effects retained.}
#' }
#'
#' @section Notation:
#' Units are indexed by \eqn{i}, periods by \eqn{t}. \eqn{T_0} is the final
#' pre-treatment period. For a treated unit the missing counterfactual is the
#' untreated outcome, for an untreated unit it is the outcome under treatment.
#' The working model predicts the counterfactual by adding to the unit's own
#' outcome at \eqn{T_0} the average change among comparison units, i.e., those
#' whose treatment history equals the counterfactual history of interest.
#'
#' @references
#' Rubinstein, M., Schuler, M. S., Stuart, E. A., Stein, B. D., Griswold, M.,
#' Stone, E. M., and Griffin, B. A. State policy heterogeneity analyses:
#' considerations and proposals. *Journal of Causal Inference*.
#'
#' Manski, C. F. and Pepper, J. (2018). How do right-to-carry laws affect
#' crime rates? Coping with ambiguity using bounded-variation assumptions.
#' *Review of Economics and Statistics*.
#'
#' Rambachan, A. and Roth, J. (2023). A more credible approach to parallel
#' trends. *Review of Economic Studies*.
#'
#' @importFrom stats lm.fit setNames
#' @importFrom rlang .data
#' @importFrom utils head tail
"_PACKAGE"
