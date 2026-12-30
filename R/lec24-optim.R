# Lecture 24: optimization --------------------------------------------------------

#' Golden-section search for a minimum
#'
#' Finds the minimum of a function of one variable that has a single valley
#' between `a` and `b`. Every step shrinks the bracket by the factor 0.618 and
#' costs one new function value. To maximize `f`, minimize `function(x) -f(x)`.
#'
#' @param f A function of one number that returns one number.
#' @param a,b End points of the first bracket, `a < b`.
#' @param tol The search stops when the bracket is shorter than `tol`.
#' @return A list with `par` (the midpoint of the last bracket), `iter` (number
#'   of steps), and `trace`, a data frame with the bracket `a`, `b` after every
#'   step (row 1 is the start).
#' @seealso [stats::optimize()] is faster and has the same purpose.
#' @examples
#' golden_section(function(x) (x - 2)^2, 0, 5)$par
#' f <- function(x) log(x + log(x)) / log(1 + x)       # Example 14.1, a maximum
#' golden_section(function(x) -f(x), 4, 8)$par
#' @export
golden_section <- function(f, a, b, tol = 1e-6) {
  check_function(f)
  opt_check_interval(a, b)
  opt_check_positive(tol)
  phi <- (sqrt(5) - 1) / 2
  x1 <- b - phi * (b - a)
  x2 <- a + phi * (b - a)
  f1 <- f(x1)
  f2 <- f(x2)
  if (!is.numeric(f1) || length(f1) != 1L || is.na(f1) || is.na(f2)) {
    stop("`f` must return one number, without missing values, on [a, b].", call. = FALSE)
  }
  low <- a
  high <- b
  # rounding error limits the length of the bracket, so we also stop when an
  # interior point can no longer be told apart from an end point
  while (b - a > tol && x1 > a && x2 < b && x1 < x2) {
    if (f1 < f2) {
      b <- x2
      x2 <- x1
      f2 <- f1
      x1 <- b - phi * (b - a)
      f1 <- f(x1)
    } else {
      a <- x1
      x1 <- x2
      f1 <- f2
      x2 <- a + phi * (b - a)
      f2 <- f(x2)
    }
    low <- c(low, a)
    high <- c(high, b)
  }
  list(par = (a + b) / 2, iter = length(low) - 1L, trace = data.frame(a = low, b = high))
}

#' Newton's method for optimization
#'
#' Looks for a point where the gradient is zero with the steps
#' `x - solve(hess(x), gr(x))`. The result is a minimum if the Hessian matrix is
#' positive definite there. Give the gradient and the Hessian of **minus** the
#' log-likelihood to find a maximum likelihood estimate.
#'
#' @param gr Function of the parameter vector that returns the gradient.
#' @param hess Function of the parameter vector that returns the Hessian matrix
#'   (a single number is fine for one parameter).
#' @param x0 Starting value, a number or a vector.
#' @param tol The method stops when no element of the step is larger than `tol`.
#' @param max_iter Maximum number of steps.
#' @return A list with `par`, `iter`, and `trace`, a matrix with one row per
#'   iterate (row 1 is the start). A warning is given if `max_iter` steps were
#'   not enough.
#' @examples
#' # exponential waiting times with mean 4: the MLE of the rate is 1/4
#' gr <- function(l) -(1 / l - 4)
#' hess <- function(l) 1 / l^2
#' newton_opt(gr, hess, x0 = 0.1)$trace
#' @export
newton_opt <- function(gr, hess, x0, tol = 1e-8, max_iter = 100) {
  check_function(gr)
  check_function(hess)
  check_numeric(x0)
  opt_check_positive(tol)
  check_count(max_iter)
  x <- as.numeric(x0)
  trace <- list(x)
  converged <- FALSE
  for (k in seq_len(max_iter)) {
    H <- as.matrix(hess(x))
    g <- as.numeric(gr(x))
    if (length(g) != length(x) || !identical(dim(H), rep(length(x), 2L))) {
      stop("`gr` must return one number per parameter, and `hess` a square matrix.", call. = FALSE)
    }
    step <- if (all(is.finite(c(H, g)))) tryCatch(solve(H, g), error = function(e) NA) else NA
    if (anyNA(step) || any(abs(x - step) > 1e10)) {
      stop("Newton's method failed at step ", k, ". Try another starting value.", call. = FALSE)
    }
    x <- x - step
    trace[[k + 1L]] <- x
    if (max(abs(step)) < tol) {
      converged <- TRUE
      break
    }
  }
  if (!converged) warning("No convergence in ", max_iter, " steps.", call. = FALSE)
  list(par = x, iter = length(trace) - 1L, trace = do.call(rbind, trace))
}

#' Gradient descent with a fixed step size
#'
#' Repeats `x - step * gr(x)`. Many cheap steps: no second derivatives and no
#' linear system. The step size must be small enough for the steepest direction.
#'
#' @inheritParams newton_opt
#' @param step The step size (learning rate), a positive number.
#' @param tol The method stops when no element of the gradient is larger than `tol`.
#' @return A list with `par`, `iter`, and `trace`, a matrix with one row per
#'   iterate (row 1 is the start). A warning is given if `max_iter` steps were
#'   not enough.
#' @examples
#' gr <- function(b) c(2 * (b[1] - 1), 20 * (b[2] + 2))   # minimum at (1, -2)
#' fit <- grad_descent(gr, x0 = c(0, 0), step = 0.04)
#' fit$par
#' fit$iter
#' @export
grad_descent <- function(gr, x0, step = 0.1, tol = 1e-6, max_iter = 10000) {
  check_function(gr)
  check_numeric(x0)
  opt_check_positive(step)
  opt_check_positive(tol)
  check_count(max_iter)
  x <- as.numeric(x0)
  trace <- matrix(NA_real_, max_iter + 1L, length(x))
  trace[1L, ] <- x
  k <- 0L
  g <- as.numeric(gr(x))
  if (length(g) != length(x)) stop("`gr` must return one number per parameter.", call. = FALSE)
  while (k < max_iter && max(abs(g)) > tol) {
    x <- x - step * g
    k <- k + 1L
    trace[k + 1L, ] <- x
    g <- as.numeric(gr(x))
    if (anyNA(g) || any(abs(x) > 1e10)) {
      stop("Gradient descent failed at step ", k, ". Try a smaller `step`.", call. = FALSE)
    }
  }
  if (max(abs(g)) > tol) warning("No convergence in ", max_iter, " steps.", call. = FALSE)
  list(par = x, iter = k, trace = trace[seq_len(k + 1L), , drop = FALSE])
}

# checks that only this file needs
opt_check_positive <- function(x, name = deparse(substitute(x))) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0) {
    stop("`", name, "` must be a single positive number.", call. = FALSE)
  }
  invisible(x)
}

opt_check_interval <- function(a, b) {
  if (!is.numeric(a) || !is.numeric(b) || length(a) != 1L || length(b) != 1L ||
      !is.finite(a) || !is.finite(b) || a >= b) {
    stop("`a` and `b` must be single finite numbers with a < b.", call. = FALSE)
  }
  invisible(NULL)
}
