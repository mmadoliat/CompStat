# Lecture 1: simulated probabilities ------------------------------------------

#' Monte Carlo estimate of a probability
#'
#' Repeats a random experiment that is either a success (`TRUE`) or a failure
#' (`FALSE`), and reports the proportion of successes with its standard error.
#'
#' @param trial A function without required arguments. Each call runs the
#'   experiment once and returns a single `TRUE` or `FALSE`.
#' @param R Number of independent repetitions.
#' @return A list with `estimate` (the proportion of `TRUE`), `se` (its
#'   estimated standard error, `sqrt(p * (1 - p) / R)`), and `trials` (the
#'   logical vector of all `R` results, e.g. for a plot of the running
#'   proportion).
#' @examples
#' set.seed(1)
#' # six or more equal results in a row somewhere in 100 flips
#' run_of_six <- function() max(rle(rbinom(100, 1, 0.5))$lengths) >= 6
#' out <- mc_prob(run_of_six, R = 2000)
#' out$estimate
#' out$se
#'
#' # running proportion
#' plot(cumsum(out$trials) / seq_along(out$trials), type = "l",
#'      xlab = "trials", ylab = "proportion")
#' @export
mc_prob <- function(trial, R = 10000) {
  check_function(trial)
  check_count(R)
  trials <- logical(R)
  for (r in seq_len(R)) {
    result <- trial()
    if (!is.logical(result) || length(result) != 1L || is.na(result)) {
      stop("`trial()` must return a single TRUE or FALSE.", call. = FALSE)
    }
    trials[r] <- result
  }
  estimate <- mean(trials)
  list(estimate = estimate, se = sqrt(estimate * (1 - estimate) / R), trials = trials)
}
