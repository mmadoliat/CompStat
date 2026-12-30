# Lecture 22: computer arithmetic -------------------------------------------------

#' Logarithm of a sum of exponentials
#'
#' Computes \eqn{\log\sum_i e^{x_i}}{log(sum(exp(x)))} without overflow or
#' underflow, by subtracting the largest element first.
#'
#' @param x A numeric vector, for example logarithms of weights times densities.
#'   Elements `-Inf` (a probability of zero) are allowed.
#' @return A single number.
#' @examples
#' a <- c(-1000, -1001, -1003)
#' log(sum(exp(a)))                 # -Inf: every term underflows
#' log_sum_exp(a)
#' exp(a - log_sum_exp(a))          # posterior probabilities of three groups
#' @export
log_sum_exp <- function(x) {
  check_numeric(x)
  if (length(x) < 1L) stop("`x` is empty.", call. = FALSE)
  m <- max(x)
  if (is.infinite(m)) return(m)     # all terms are zero, or one term is infinite
  m + log(sum(exp(x - m)))
}

#' Numerical derivative by a finite difference
#'
#' The forward difference is \eqn{(f(x+h)-f(x))/h}, the central difference is
#' \eqn{(f(x+h)-f(x-h))/(2h)}. A small step reduces the truncation error but
#' increases the rounding error; the default step balances the two.
#'
#' @param f A function of one variable that accepts a vector.
#' @param x Points where the derivative is needed.
#' @param h The step. By default `max(1, |x|)` times
#'   \eqn{\epsilon^{1/3}}{eps^(1/3)} (central) or \eqn{\sqrt\epsilon}{sqrt(eps)}
#'   (forward), where \eqn{\epsilon}{eps} is `.Machine$double.eps`.
#' @param method `"central"` or `"forward"`.
#' @return A numeric vector with one derivative for each element of `x`.
#' @examples
#' num_deriv(sin, x = pi / 3)                       # cos(pi / 3) = 0.5
#' num_deriv(exp, x = 1, h = 1e-14, method = "forward") - exp(1)   # h is too small
#' @export
num_deriv <- function(f, x, h = NULL, method = c("central", "forward")) {
  check_function(f)
  check_numeric(x)
  method <- match.arg(method)
  if (is.null(h)) {
    eps <- .Machine$double.eps
    h <- pmax(1, abs(x)) * (if (method == "central") eps^(1 / 3) else sqrt(eps))
  } else {
    check_numeric(h)
    if (any(h <= 0)) stop("`h` must be positive.", call. = FALSE)
  }
  h <- (x + h) - x                  # now the difference of x + h and x is exactly h
  if (any(h == 0)) stop("`h` is too small: x + h equals x on the computer.", call. = FALSE)
  if (method == "central") (f(x + h) - f(x - h)) / (2 * h) else (f(x + h) - f(x)) / h
}

#' Sample variance in one pass
#'
#' Welford's algorithm: the mean and the sum of squared deviations are updated
#' with every new observation. It needs one pass through the data, like the
#' formula \eqn{(\sum x_i^2-n\bar x^2)/(n-1)}{(sum(x^2) - n mean(x)^2) / (n - 1)}, but it does not
#' subtract two large, nearly equal numbers.
#'
#' @param x A numeric vector.
#' @return The sample variance; `NA` for fewer than two observations.
#' @examples
#' y <- 1e9 + c(4, 7, 13, 16)
#' (sum(y^2) - 4 * mean(y)^2) / 3   # wrong
#' var_online(y)                    # 30
#' @export
var_online <- function(x) {
  check_numeric(x)
  n <- length(x)
  if (n < 2L) return(NA_real_)
  m <- S <- 0
  for (k in seq_len(n)) {
    d <- x[k] - m                   # distance to the old mean
    m <- m + d / k
    S <- S + d * (x[k] - m)         # times distance to the new mean
  }
  S / (n - 1)
}
