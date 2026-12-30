# Lecture 6: generating random variables ----------------------------------------

#' Inverse transform method
#'
#' Generates `n` uniform random numbers and sends them through a quantile
#' function (the inverse of the cdf).
#'
#' @param n Number of random values.
#' @param qf A vectorized quantile function, e.g. `qexp` or
#'   `function(u) u^(1/3)`.
#' @param ... Further arguments for `qf`, e.g. `rate = 2`.
#' @return A vector of length `n`.
#' @examples
#' set.seed(1)
#' x <- r_inverse(1000, qexp, rate = 2)
#' c(mean(x), 1 / 2)
#' r_inverse(5, function(u) u^(1/3))     # density 3 x^2 on (0, 1)
#' @export
r_inverse <- function(n, qf, ...) {
  check_count(n)
  check_function(qf)
  x <- qf(stats::runif(n), ...)
  if (length(x) != n) stop("`qf` must be vectorized: one value per uniform number.", call. = FALSE)
  x
}

#' Inverse transform method for a discrete distribution
#'
#' Delivers `x[i]` when `F(x[i-1]) < u <= F(x[i])`, where `F` is the cumulative
#' sum of `p`.
#'
#' @param n Number of random values.
#' @param x Vector of possible values.
#' @param p Probabilities of the values, same length as `x`, sum 1.
#' @return A vector of `n` elements of `x`.
#' @examples
#' set.seed(1)
#' p <- c(.10, .25, .20, .25, .15, .05)
#' party <- r_discrete(1000, 1:6, p)
#' rbind(table(party) / 1000, p)
#' @export
r_discrete <- function(n, x, p) {
  check_count(n)
  check_numeric(p)
  if (length(x) != length(p)) stop("`x` and `p` must have the same length.", call. = FALSE)
  if (any(p < 0) || abs(sum(p) - 1) > 1e-8) {
    stop("`p` must be nonnegative and sum to 1.", call. = FALSE)
  }
  Fx <- cumsum(p)
  Fx[length(Fx)] <- 1                                    # protect against rounding
  x[findInterval(stats::runif(n), Fx, left.open = TRUE) + 1]
}

#' Logarithmic distribution
#'
#' Random values with `P(X = x) = a theta^x / x` for `x = 1, 2, ...` and
#' `a = -1 / log(1 - theta)`, generated from two uniform numbers per value.
#'
#' @param n Number of random values.
#' @param theta Parameter between 0 and 1.
#' @return A vector of positive whole numbers.
#' @examples
#' set.seed(1)
#' x <- r_logarithmic(1000, 0.5)
#' c(mean(x), -0.5 / (0.5 * log(0.5)))
#' @export
r_logarithmic <- function(n, theta) {
  check_count(n)
  check_prob(theta)
  u <- stats::runif(n)
  v <- stats::runif(n)
  floor(1 + log(v) / log1p(-(1 - theta)^u))
}

#' Acceptance-rejection method
#'
#' Proposes values from a density (or pmf) `g` and accepts a proposal `y` with
#' probability `f(y) / (c g(y))`.
#'
#' @param n Number of accepted values to return.
#' @param target Target density or pmf `f`, vectorized.
#' @param r_prop Function of `m` that returns `m` proposals from `g`.
#' @param d_prop Density or pmf `g` of the proposal, vectorized.
#' @param c A constant with `f(y) <= c g(y)` for all `y`.
#' @return A list with the accepted values `x`, the number `tried` of proposals
#'   that were needed, and the acceptance `rate`, which is close to `1 / c`.
#' @examples
#' set.seed(1)
#' b22 <- accept_reject(1000, function(x) 6 * x * (1 - x), runif, dunif, c = 1.5)
#' b22$rate                              # close to 1 / 1.5
#' @export
accept_reject <- function(n, target, r_prop, d_prop, c) {
  check_count(n)
  check_function(target)
  check_function(r_prop)
  check_function(d_prop)
  check_numeric(c)
  if (length(c) != 1L || c < 1) stop("`c` must be a single number, at least 1.", call. = FALSE)
  x <- NULL
  tried <- 0
  while (length(x) < n) {
    m <- ceiling(1.2 * c * (n - length(x))) + 10         # propose in batches
    y <- r_prop(m)
    ratio <- target(y) / (c * d_prop(y))
    if (any(ratio > 1 + 1e-8)) stop("`c` is too small: target(y) > c * d_prop(y).", call. = FALSE)
    keep <- which(stats::runif(m) < ratio)
    need <- n - length(x)
    if (length(keep) >= need) {                          # stop at the n-th success
      keep <- keep[seq_len(need)]
      m <- keep[need]
    }
    x <- base::c(x, y[keep])
    tried <- tried + m
  }
  list(x = x, tried = tried, rate = n / tried)
}
