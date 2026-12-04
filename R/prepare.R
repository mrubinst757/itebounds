#' Reshape a long panel into the matrices used internally
#'
#' Validates the inputs of [did_bounds()] and friends and converts the long
#' panel into an outcome matrix `Y` and a treatment matrix `D` (units by
#' periods), a covariate matrix `X` measured at the final pre-treatment period,
#' and the indices of the final pre-treatment period and of the post-treatment
#' periods.
#'
#' @param data Long panel data frame.
#' @param unit,time,outcome,treatment Column names.
#' @param covariates Optional character vector of unit-level covariate names.
#' @param pre_period_end Final pre-treatment period (value of `time`), or `NULL`
#'   to infer it as the period before the first period in which any unit has a
#'   positive treatment value.
#' @param post_periods Post-treatment periods to evaluate, or `NULL` for all
#'   periods after `pre_period_end`.
#'
#' @return A list with elements `Y`, `D`, `X`, `units`, `times`, `T0`
#'   (position of the final pre-treatment period) and `post` (positions of the
#'   post-treatment periods).
#'
#' @keywords internal
#' @noRd
dd_prepare <- function(data, unit, time, outcome, treatment,
                       covariates = NULL, pre_period_end = NULL,
                       post_periods = NULL) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  for (arg in c("unit", "time", "outcome", "treatment")) {
    v <- get(arg)
    if (!is.character(v) || length(v) != 1L) {
      stop("`", arg, "` must be a single column name.", call. = FALSE)
    }
  }
  needed <- c(unit, time, outcome, treatment, covariates)
  missing_cols <- setdiff(needed, names(data))
  if (length(missing_cols) > 0L) {
    stop("Column(s) not found in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  data <- as.data.frame(data)

  if (!is.numeric(data[[time]])) {
    stop("`time` column must be numeric (e.g., a year).", call. = FALSE)
  }
  if (!is.numeric(data[[outcome]])) {
    stop("`outcome` column must be numeric.", call. = FALSE)
  }
  trt <- data[[treatment]]
  if (is.logical(trt)) trt <- as.numeric(trt)
  if (!is.numeric(trt)) {
    stop("`treatment` column must be numeric (0 = untreated; positive integers ",
         "index treatment versions).", call. = FALSE)
  }
  if (anyNA(trt)) {
    stop("`treatment` contains missing values.", call. = FALSE)
  }
  if (any(trt < 0) || any(trt != round(trt))) {
    stop("`treatment` must contain non-negative integers ",
         "(0 = untreated; positive integers index treatment versions).",
         call. = FALSE)
  }
  if (anyDuplicated(data[, c(unit, time)]) > 0L) {
    stop("`data` contains multiple rows for some unit-time combinations.",
         call. = FALSE)
  }

  units <- sort(unique(data[[unit]]))
  times <- sort(unique(data[[time]]))
  ui <- match(data[[unit]], units)
  ti <- match(data[[time]], times)

  Y <- matrix(NA_real_, length(units), length(times),
              dimnames = list(as.character(units), as.character(times)))
  D <- Y
  Y[cbind(ui, ti)] <- data[[outcome]]
  D[cbind(ui, ti)] <- trt

  # Final pre-treatment period
  if (is.null(pre_period_end)) {
    any_treated <- colSums(D > 0, na.rm = TRUE) > 0
    if (!any(any_treated)) {
      stop("No unit has a positive `treatment` value; cannot identify the ",
           "pre-treatment period.", call. = FALSE)
    }
    first_treated <- unname(which(any_treated)[1L])
    if (first_treated == 1L) {
      stop("Treatment is present in the first period of the panel, so there ",
           "is no pre-treatment period. Supply `pre_period_end` if the ",
           "treatment column is not zero before adoption.", call. = FALSE)
    }
    T0 <- first_treated - 1L
  } else {
    T0 <- match(pre_period_end, times)
    if (length(pre_period_end) != 1L || is.na(T0)) {
      stop("`pre_period_end` must be a single value of `time` present in ",
           "`data`.", call. = FALSE)
    }
    if (T0 >= length(times)) {
      stop("`pre_period_end` is the last period; there is no post-treatment ",
           "period.", call. = FALSE)
    }
  }

  if (is.null(post_periods)) {
    post <- seq.int(T0 + 1L, length(times))
  } else {
    post <- match(post_periods, times)
    if (anyNA(post)) {
      stop("`post_periods` contains values not present in `time`.",
           call. = FALSE)
    }
    if (any(post <= T0)) {
      stop("`post_periods` must all come after `pre_period_end`.",
           call. = FALSE)
    }
    post <- sort(unique(post))
  }

  # Unit-level covariates at T0
  X <- NULL
  if (!is.null(covariates)) {
    cov_rows <- data[data[[time]] == times[T0], c(unit, covariates), drop = FALSE]
    X <- matrix(NA_real_, length(units), length(covariates),
                dimnames = list(as.character(units), covariates))
    for (cv in covariates) {
      if (!is.numeric(cov_rows[[cv]])) {
        stop("Covariate `", cv, "` must be numeric; encode factors as ",
             "indicator variables.", call. = FALSE)
      }
      X[cbind(match(cov_rows[[unit]], units), match(cv, covariates))] <-
        cov_rows[[cv]]
    }
    if (anyNA(X)) {
      stop("Covariates must be observed for every unit in the final ",
           "pre-treatment period.", call. = FALSE)
    }
  }

  list(Y = Y, D = D, X = X, units = units, times = times, T0 = T0, post = post)
}

#' Validate a vector of sensitivity parameters
#' @keywords internal
#' @noRd
dd_check_z <- function(z, name) {
  if (!is.numeric(z) || length(z) < 1L || anyNA(z) || any(z < 0)) {
    stop("`", name, "` must be a numeric vector of non-negative values.",
         call. = FALSE)
  }
  z
}
