# Lecture 13: importance and stratified sampling -----------------------------------

#' Importance sampling
#'
#' Estimates the integral of `g` as the average of `g(X) / d_phi(X)`, where `X` is
#' drawn from the importance function with density `d_phi`. The variance is small
#' when the ratio `g / d_phi` is nearly constant.
#'
#' To estimate the expected value of `h(X)` under a density `f`, use
#' `g = function(x) h(x) * f(x)`.
#'
#' @param g The function to integrate, vectorized. It must be 0 outside of the
#'   region of integration.
#' @param r_phi A function of `m` that returns `m` draws from the importance function.
#' @param d_phi The density of the importance function, vectorized. It must be
#'   positive wherever `g` is not 0.
#' @param m Number of draws.
#' @return A list with `estimate` and `se`. The standard error is not reliable if
#'   the tails of `d_phi` are lighter than those of `g`.
#' @examples
#' # P(Z > 4) with a shifted exponential distribution
#' set.seed(1)
#' mc_importance(function(x) dnorm(x) * (x > 4),
#'               r_phi = function(m) 4 + rexp(m, 4),
#'               d_phi = function(x) dexp(x - 4, 4))
#' pnorm(4, lower.tail = FALSE)
#' @export
mc_importance <- function(g, r_phi, d_phi, m = 10000) {
  check_function(g)
  check_function(r_phi)
  check_function(d_phi)
  check_count(m)
  if (m < 2) stop("`m` must be at least 2.", call. = FALSE)
  x <- r_phi(m)
  if (!is.numeric(x) || length(x) != m) stop("`r_phi(m)` must return m numbers.", call. = FALSE)
  d <- eval_at(d_phi, x)
  if (any(d <= 0)) stop("`d_phi` must be positive at every draw of `r_phi`.", call. = FALSE)
  y <- eval_at(g, x) / d
  list(estimate = mean(y), se = stats::sd(y) / sqrt(m))
}

#' Stratified sampling
#'
#' Divides the interval into `k` strata of equal length and puts `m / k` uniform
#' points into each of them. This removes the part of the variance that comes from
#' the different means of `g` in the strata.
#'
#' @inheritParams mc_integrate
#' @param m Total number of random points, a multiple of `k`.
#' @param k Number of strata. Every stratum needs at least two points.
#' @return A list with `estimate` and `se`.
#' @examples
#' # Rizzo, Example 6.13
#' g <- function(x) exp(-x) / (1 + x^2)
#' set.seed(1)
#' mc_stratified(g, 0, 1, m = 10000, k = 1)$se
#' mc_stratified(g, 0, 1, m = 10000, k = 10)
#' @export
mc_stratified <- function(g, a, b, m = 10000, k = 10) {
  check_function(g)
  check_interval(a, b)
  check_count(m)
  check_count(k)
  r <- m / k
  if (r != round(r) || r < 2) {
    stop("`m` must be a multiple of `k` with at least two points per stratum.", call. = FALSE)
  }
  left <- rep(a + (b - a) * (seq_len(k) - 1) / k, each = r)
  x <- left + stats::runif(m) * (b - a) / k
  y <- matrix((b - a) * eval_at(g, x), nrow = r)         # one column per stratum
  list(estimate = mean(y), se = sqrt(sum(apply(y, 2, stats::var)) / r) / k)
}
