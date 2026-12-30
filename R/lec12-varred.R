# Lecture 12: variance reduction ---------------------------------------------------

#' Monte Carlo integration with antithetic variables
#'
#' Evaluates `g` at `m / 2` uniform points `x` and at their mirror images
#' `a + b - x`. For a monotone `g` the two values are negatively correlated, so
#' their mean has a smaller variance than the mean of two independent values.
#'
#' The standard error is computed from the `m / 2` pair means, because the `m`
#' single values are not independent.
#'
#' @inheritParams mc_integrate
#' @param m Number of evaluations of `g`. Must be even and at least 4.
#' @return A list with `estimate` and `se`.
#' @seealso [mc_integrate()], [mc_control()]
#' @examples
#' g <- function(u) 8 * u^3
#' set.seed(1)
#' mc_integrate(g, 0, 1, m = 1000)$se
#' mc_antithetic(g, 0, 1, m = 1000)
#' @export
mc_antithetic <- function(g, a, b, m = 10000) {
  check_function(g)
  check_interval(a, b)
  check_count(m)
  if (m %% 2 != 0 || m < 4) stop("`m` must be an even number, at least 4.", call. = FALSE)
  x <- stats::runif(m / 2, a, b)
  y <- (b - a) * (eval_at(g, x) + eval_at(g, a + b - x)) / 2
  list(estimate = mean(y), se = stats::sd(y) / sqrt(m / 2))
}

#' Monte Carlo integration with a control variate
#'
#' Uses a function `f` with a known mean to correct the simple Monte Carlo
#' estimate. The optimal coefficient is estimated by the regression of `g(X)` on
#' `f(X)`, and the estimate is the fitted value at the known mean `mu_f`.
#'
#' @inheritParams mc_integrate
#' @param f The control variate, a vectorized function that is correlated with `g`.
#' @param mu_f The exact mean of `f(X)` for `X` uniform on `(a, b)`. This is the
#'   integral of `f` divided by `b - a`.
#' @return A list with `estimate` and `se`.
#' @seealso [mc_integrate()], [mc_antithetic()]
#' @examples
#' # Rizzo, Examples 6.8 and 6.9
#' g <- function(x) exp(-x) / (1 + x^2)
#' f <- function(x) exp(-0.5) / (1 + x^2)
#' set.seed(1)
#' mc_control(g, f, mu_f = exp(-0.5) * pi / 4, a = 0, b = 1)
#' @export
mc_control <- function(g, f, mu_f, a, b, m = 10000) {
  check_function(g)
  check_function(f)
  check_numeric(mu_f)
  if (length(mu_f) != 1L) stop("`mu_f` must be a single number.", call. = FALSE)
  check_interval(a, b)
  check_count(m)
  if (m < 3) stop("`m` must be at least 3.", call. = FALSE)
  x <- stats::runif(m, a, b)
  y <- (b - a) * eval_at(g, x)
  fx <- eval_at(f, x)
  if (stats::var(fx) == 0) stop("The control variate `f` is constant.", call. = FALSE)
  c_star <- -stats::cov(y, fx) / stats::var(fx)          # minus the regression slope
  estimate <- mean(y) + c_star * (mean(fx) - mu_f)
  residuals <- y - mean(y) + c_star * (fx - mean(fx))
  list(estimate = estimate, se = sqrt(sum(residuals^2) / (m - 2) / m))
}
