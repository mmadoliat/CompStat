# Lecture 14: Monte Carlo methods in inference -----------------------------------

#' Monte Carlo estimate of the mean squared error of an estimator
#'
#' Generates `m` independent samples from a known model, computes the estimator
#' for each of them, and averages the squared errors.
#'
#' @param estimator A function of one sample that returns one number.
#' @param r_gen A function without arguments that generates one new sample.
#' @param theta The true value of the parameter in the model used by `r_gen`.
#' @param m Number of replicates (samples).
#' @return A list with `mse`, its Monte Carlo standard error `se`, and the
#'   estimated `bias` of the estimator.
#' @details The estimated MSE is the mean of the squared errors, so its standard
#'   error is the standard deviation of the *squared errors* divided by `sqrt(m)`.
#' @examples
#' set.seed(1)
#' mc_mse(median, function() rnorm(20), theta = 0, m = 2000)
#' mc_mse(function(x) mean(x, trim = 0.1), function() rnorm(20), theta = 0, m = 2000)
#' @export
mc_mse <- function(estimator, r_gen, theta, m = 10000) {
  check_function(estimator)
  check_function(r_gen)
  check_one_number(theta)
  check_replicates(m)
  estimates <- numeric(m)
  for (j in seq_len(m)) {
    value <- estimator(r_gen())
    if (!is.numeric(value) || length(value) != 1L) {
      stop("`estimator` must return a single number.", call. = FALSE)
    }
    estimates[j] <- value
  }
  errors <- estimates - theta
  list(mse = mean(errors^2), se = stats::sd(errors^2) / sqrt(m), bias = mean(errors))
}

#' Empirical confidence level of an interval procedure
#'
#' Generates `m` independent samples from a known model, computes the interval
#' for each of them, and reports the proportion of intervals that contain the
#' true parameter.
#'
#' @param ci_fun A function of one sample that returns the lower and the upper
#'   limit. Use `-Inf`, `Inf`, or the end of the parameter space for one-sided
#'   intervals.
#' @inheritParams mc_mse
#' @return A list with the empirical `coverage` and its standard error `se`.
#' @examples
#' upper <- function(x) c(0, 19 * var(x) / qchisq(0.05, 19))
#' set.seed(1)
#' mc_coverage(upper, function() rnorm(20, sd = 2), theta = 4, m = 2000)
#' mc_coverage(upper, function() rchisq(20, df = 2), theta = 4, m = 2000)
#' @export
mc_coverage <- function(ci_fun, r_gen, theta, m = 10000) {
  check_function(ci_fun)
  check_function(r_gen)
  check_one_number(theta)
  check_replicates(m)
  hit <- logical(m)
  for (j in seq_len(m)) {
    ci <- ci_fun(r_gen())
    if (!is.numeric(ci) || length(ci) != 2L || anyNA(ci)) {
      stop("`ci_fun` must return two numbers: lower and upper limit.", call. = FALSE)
    }
    hit[j] <- ci[1] <= theta && theta <= ci[2]
  }
  p <- mean(hit)
  list(coverage = p, se = sqrt(p * (1 - p) / m))
}

check_one_number <- function(x, name = deparse(substitute(x))) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x)) {
    stop("`", name, "` must be a single number.", call. = FALSE)
  }
  invisible(x)
}

check_replicates <- function(m) {
  check_count(m, "m")
  if (m < 2) stop("`m` must be at least 2.", call. = FALSE)
  invisible(m)
}
