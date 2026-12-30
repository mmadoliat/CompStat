# Lecture 3: point estimation --------------------------------------------------

check_gamma_data <- function(x) {
  check_numeric(x, "x")
  if (length(x) < 2L || any(x <= 0) || any(!is.finite(x))) {
    stop("`x` must have at least two positive, finite values.", call. = FALSE)
  }
  if (all(x == x[1])) stop("All values of `x` are equal.", call. = FALSE)
  invisible(x)
}

#' Method of moments for the gamma distribution
#'
#' Matches the mean `shape / rate` and the variance `shape / rate^2` with the
#' sample mean and the sample variance (divisor `n`).
#'
#' @param x Numeric vector of positive observations.
#' @return A named vector with the estimates of `shape` and `rate`.
#' @seealso [gamma_mle()], which uses these estimates as starting values.
#' @examples
#' set.seed(1)
#' gamma_mom(rgamma(100, shape = 3, rate = 2))
#' @export
gamma_mom <- function(x) {
  check_gamma_data(x)
  m <- mean(x)
  s2u <- mean((x - m)^2)
  c(shape = m^2 / s2u, rate = m / s2u)
}

#' Maximum likelihood for the gamma distribution
#'
#' Minimizes the negative log-likelihood numerically with [stats::optim()],
#' starting at the method of moments estimates. The data are divided by their
#' mean before the optimization, so that both parameters have a similar size,
#' and the results are transformed back.
#'
#' @inheritParams gamma_mom
#' @return A list with `estimate` (shape and rate), `se` (standard errors from
#'   the inverse of the Hessian matrix), `loglik` (maximum of the
#'   log-likelihood), and `convergence` (0 means that `optim()` succeeded).
#' @examples
#' set.seed(1)
#' x <- rgamma(100, shape = 3, rate = 2)
#' fit <- gamma_mle(x)
#' rbind(mom = gamma_mom(x), mle = fit$estimate, se = fit$se)
#' @export
gamma_mle <- function(x) {
  start <- gamma_mom(x)
  m <- mean(x)
  z <- x / m                                     # z has mean 1 and rate * m as its rate
  nll <- function(theta) {
    -sum(stats::dgamma(z, shape = theta[1], rate = theta[2], log = TRUE))
  }
  fit <- stats::optim(c(start[["shape"]], start[["rate"]] * m), nll, method = "L-BFGS-B",
                      lower = c(1e-6, 1e-6), control = list(factr = 1e4), hessian = TRUE)
  scale <- c(1, 1 / m)
  estimate <- stats::setNames(fit$par * scale, c("shape", "rate"))
  se <- stats::setNames(sqrt(diag(solve(fit$hessian))) * scale, c("shape", "rate"))
  loglik <- sum(stats::dgamma(x, shape = estimate[[1]], rate = estimate[[2]], log = TRUE))
  list(estimate = estimate, se = se, loglik = loglik, convergence = fit$convergence)
}

#' Bayes estimation of a proportion with a beta prior
#'
#' For `y` successes in `n` trials and a Beta(`alpha`, `beta`) prior, the
#' posterior distribution of the success probability is
#' Beta(`alpha + y`, `beta + n - y`).
#'
#' @param y Number of successes.
#' @param n Number of trials.
#' @param alpha,beta Parameters of the beta prior. The default is the uniform
#'   prior. The prior counts like `alpha + beta` extra trials with `alpha`
#'   successes.
#' @param level Probability of the equal-tailed credible interval.
#' @return A list with the posterior `mean`, the posterior variance `var`, the
#'   credible `interval`, and the parameters of the `posterior` distribution.
#' @examples
#' binom_bayes(7, 10, alpha = 2, beta = 2)
#'
#' # the prior matters less and less
#' sapply(c(10, 100, 1000), function(n) binom_bayes(0.7 * n, n, 2, 8)$mean)
#' @export
binom_bayes <- function(y, n, alpha = 1, beta = 1, level = 0.95) {
  check_count(n)
  if (!is.numeric(y) || length(y) != 1L || is.na(y) || y < 0 || y > n || y != round(y)) {
    stop("`y` must be a whole number between 0 and `n`.", call. = FALSE)
  }
  for (v in list(alpha, beta)) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v <= 0) {
      stop("`alpha` and `beta` must be positive numbers.", call. = FALSE)
    }
  }
  check_prob(level)
  a <- alpha + y
  b <- beta + n - y
  tail <- (1 - level) / 2
  list(mean = a / (a + b),
       var = a * b / ((a + b)^2 * (a + b + 1)),
       interval = c(lower = stats::qbeta(tail, a, b), upper = stats::qbeta(1 - tail, a, b)),
       posterior = c(alpha = a, beta = b))
}
