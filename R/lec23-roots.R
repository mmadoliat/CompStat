# Lecture 23: roots and integrals --------------------------------------------------

#' Root of a function by bisection
#'
#' Halves an interval with a sign change until it is not longer than `tol`. The
#' number of steps is known in advance: `ceiling(log2((b - a) / tol))`.
#'
#' @param f A continuous function of one number.
#' @param a,b Endpoints with `a < b`. `f(a)` and `f(b)` must have opposite signs.
#' @param tol The final interval is not longer than `tol`.
#' @return A list with `root` (the midpoint of the final interval), `iter` (the
#'   number of steps), and `trace`, a data frame with one row per step: the
#'   interval `a`, `b`, its midpoint `m`, and the function value `f_m`.
#' @examples
#' # median of the Gamma(2, 1) distribution
#' out <- bisection(function(x) pgamma(x, shape = 2) - 0.5, a = 0, b = 4)
#' out$root
#' head(out$trace, 5)
#' @export
bisection <- function(f, a, b, tol = 1e-8) {
  check_function(f)
  check_interval(a, b)
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) || tol <= 0) {
    stop("`tol` must be a single positive number.", call. = FALSE)
  }
  fa <- f(a)
  fb <- f(b)
  if (anyNA(c(fa, fb))) stop("`f` is not defined at an endpoint.", call. = FALSE)
  if (sign(fa) * sign(fb) > 0) {
    stop("`f(a)` and `f(b)` must have opposite signs.", call. = FALSE)
  }
  rows <- list()
  while (b - a > tol) {
    m <- (a + b) / 2
    if (m <= a || m >= b) break       # no number between a and b on the computer
    fm <- f(m)
    if (is.na(fm)) stop("`f` is not defined at ", m, ".", call. = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(a = a, b = b, m = m, f_m = fm)
    if (sign(fa) * sign(fm) <= 0) {
      b <- m
    } else {
      a <- m
      fa <- fm
    }
  }
  trace <- if (length(rows)) do.call(rbind, rows) else
    data.frame(a = numeric(0), b = numeric(0), m = numeric(0), f_m = numeric(0))
  list(root = (a + b) / 2, iter = length(rows), trace = trace)
}

check_interval <- function(a, b) {
  if (!is.numeric(a) || !is.numeric(b) || length(a) != 1L || length(b) != 1L ||
      !is.finite(a) || !is.finite(b) || a >= b) {
    stop("`a` and `b` must be finite numbers with a < b.", call. = FALSE)
  }
}

# values of f on an equally spaced grid, with a check that f is vectorized
grid_values <- function(f, a, b, n) {
  y <- f(seq(a, b, length.out = n + 1))
  if (length(y) != n + 1) {
    stop("`f` must return one value for each element of its argument.", call. = FALSE)
  }
  y
}

#' Trapezoid and Simpson rules
#'
#' Approximate \eqn{\int_a^b f(x)\,dx}{the integral of f from a to b} with `n`
#' intervals of equal width \eqn{h=(b-a)/n}. The trapezoid rule replaces `f` by a
#' line on each interval (error of order \eqn{h^2}), Simpson's rule by a parabola
#' on each pair of intervals (error of order \eqn{h^4}).
#'
#' @param f A function that accepts a vector.
#' @param a,b Finite limits, `a < b`.
#' @param n Number of intervals. It must be even for `simpson()`.
#' @return The approximate value of the integral.
#' @examples
#' pnorm(2) - pnorm(0)
#' trapezoid(dnorm, 0, 2, n = 4)
#' simpson(dnorm, 0, 2, n = 4)
#' @export
trapezoid <- function(f, a, b, n = 100) {
  check_function(f)
  check_interval(a, b)
  check_count(n)
  y <- grid_values(f, a, b, n)
  (b - a) / n * (sum(y) - (y[1] + y[n + 1]) / 2)
}

#' @rdname trapezoid
#' @export
simpson <- function(f, a, b, n = 100) {
  check_function(f)
  check_interval(a, b)
  check_count(n)
  if (n %% 2 != 0) stop("`n` must be even for Simpson's rule.", call. = FALSE)
  w <- c(1, rep(c(4, 2), length.out = n - 1), 1)
  (b - a) / (3 * n) * sum(w * grid_values(f, a, b, n))
}
