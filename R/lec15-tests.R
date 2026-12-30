# Lecture 15: Monte Carlo methods for hypothesis tests ---------------------------

#' Monte Carlo estimate of the rejection rate of a test
#'
#' Generates `m` samples, computes the p-value of each, and reports the
#' proportion of p-values that are at most `alpha`. If `r_gen` generates data for
#' which the null hypothesis is true, this is the empirical Type I error rate. If
#' `r_gen` generates data from an alternative, it is the empirical power.
#'
#' @param p_fun A function of one generated data set that returns a p-value.
#' @param r_gen A function without arguments that generates one new data set. For
#'   a two-sample test it can return a list with both samples.
#' @param m Number of replicates.
#' @param alpha Significance level.
#' @return A list with the rejection rate `power` and its standard error `se`.
#' @examples
#' p_t <- function(x) t.test(x, mu = 500, alternative = "greater")$p.value
#' set.seed(1)
#' mc_power(p_t, function() rnorm(20, 500, 100), m = 500)   # Type I error rate
#' mc_power(p_t, function() rnorm(20, 560, 100), m = 500)   # power at 560
#'
#' # a two-sample test: r_gen returns a list
#' mc_power(function(d) var.test(d$x, d$y)$p.value,
#'          function() list(x = rnorm(20), y = rnorm(20, sd = 2)), m = 500)
#' @export
mc_power <- function(p_fun, r_gen, m = 1000, alpha = 0.05) {
  check_function(p_fun)
  check_function(r_gen)
  check_count(m)
  check_prob(alpha)
  p <- numeric(m)
  for (j in seq_len(m)) {
    value <- p_fun(r_gen())
    if (!is.numeric(value) || length(value) != 1L || is.na(value) || value < 0 || value > 1) {
      stop("`p_fun` must return a single p-value between 0 and 1.", call. = FALSE)
    }
    p[j] <- value
  }
  power <- mean(p <= alpha)
  list(power = power, se = sqrt(power * (1 - power) / m))
}

#' The Count Five test for equal variances
#'
#' Centers both samples and counts, for each sample, the values outside the range
#' of the other sample. The hypothesis of equal variances is rejected if one of
#' the counts is larger than five.
#'
#' @param x,y Numeric vectors, the two samples.
#' @return A list with the two extreme `counts` and the decision `reject`
#'   (`TRUE` or `FALSE`).
#' @details The level is about 0.055 for two normal samples of size 20. The test
#'   does not control the Type I error rate if the sample sizes are different, so
#'   the function gives a warning in that case.
#' @references
#' McGrath and Yeh (2005), *The American Statistician*, 59, 47-53. The version
#' here follows Rizzo, *Statistical Computing with R*, Example 7.14.
#' @examples
#' set.seed(1)
#' count_five(rnorm(20), rnorm(20, sd = 3))
#' @export
count_five <- function(x, y) {
  check_numeric(x)
  check_numeric(y)
  if (length(x) < 2 || length(y) < 2) {
    stop("Both samples need at least two values.", call. = FALSE)
  }
  if (length(x) != length(y)) {
    warning("Count Five does not control the Type I error rate for unequal sample sizes.",
            call. = FALSE)
  }
  X <- x - mean(x)
  Y <- y - mean(y)
  counts <- c(x = sum(X > max(Y)) + sum(X < min(Y)),
              y = sum(Y > max(X)) + sum(Y < min(X)))
  list(counts = counts, reject = max(counts) > 5)
}
