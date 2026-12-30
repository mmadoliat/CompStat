# Lecture 11: Monte Carlo integration ---------------------------------------------

# checks shared by the functions of Lectures 11 to 13
check_interval <- function(a, b) {
  ok <- is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L &&
    is.finite(a) && is.finite(b) && a < b
  if (!ok) stop("`a` and `b` must be finite numbers with a < b.", call. = FALSE)
  invisible(TRUE)
}

# evaluate a function at a vector and insist on one finite value per point
eval_at <- function(f, x, name = deparse(substitute(f))) {
  y <- f(x)
  if (!(is.numeric(y) || is.logical(y)) || length(y) != length(x)) {
    stop("`", name, "` must return one number for each element of its argument. ",
         "See ?Vectorize.", call. = FALSE)
  }
  if (!all(is.finite(y))) {
    stop("`", name, "` returned values that are not finite.", call. = FALSE)
  }
  as.numeric(y)
}

#' Simple Monte Carlo integration
#'
#' Mean-value estimate of the integral of `g` over a finite interval: `b - a`
#' times the average of `g` at `m` uniform random points, with the standard error
#' and a confidence interval from the Central Limit Theorem.
#'
#' @param g A vectorized function: `g(x)` returns one value for each element of `x`.
#' @param a,b Finite limits of integration, `a < b`.
#' @param m Number of random points.
#' @param level Confidence level.
#' @return A list with `estimate`, `se` and the vector `ci` (lower, upper).
#' @examples
#' set.seed(1)
#' mc_integrate(function(x) exp(-x), 2, 4)
#' exp(-2) - exp(-4)
#'
#' # length of one arch of the sine curve
#' mc_integrate(function(x) sqrt(1 + cos(x)^2), 0, pi)
#' @export
mc_integrate <- function(g, a, b, m = 10000, level = 0.95) {
  check_function(g)
  check_interval(a, b)
  check_count(m)
  check_prob(level)
  if (m < 2) stop("`m` must be at least 2.", call. = FALSE)
  y <- (b - a) * eval_at(g, stats::runif(m, a, b))
  estimate <- mean(y)
  se <- stats::sd(y) / sqrt(m)
  z <- stats::qnorm((1 + level) / 2)
  list(estimate = estimate, se = se, ci = estimate + c(-1, 1) * z * se)
}
