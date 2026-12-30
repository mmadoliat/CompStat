# Lecture 25: the EM algorithm -----------------------------------------------------

# log(rowSums(exp(L))) without overflow or underflow (Lecture 22)
row_log_sum_exp <- function(L) {
  m <- apply(L, 1L, max)
  m + log(rowSums(exp(L - m)))
}

# one run of EM from given starting values
em_mix_run <- function(x, p, mean, sd, sd_min, tol, max_iter) {
  loglik <- numeric(0)
  converged <- FALSE
  for (i in seq_len(max_iter + 1L)) {
    L <- vapply(seq_along(p), function(j) {
      log(p[j]) + stats::dnorm(x, mean[j], sd[j], log = TRUE)
    }, numeric(length(x)))
    log_f <- row_log_sum_exp(L)
    posterior <- exp(L - log_f)                                       # E step
    loglik[i] <- sum(log_f)
    if (i > 1L && loglik[i] - loglik[i - 1L] < tol) {
      converged <- TRUE
      break
    }
    if (i > max_iter) break
    n_j <- colSums(posterior)                                         # M step
    if (any(n_j < 1e-8)) break                                        # an empty component
    p <- n_j / length(x)
    mean <- colSums(posterior * x) / n_j
    sd <- pmax(sqrt(colSums(posterior * outer(x, mean, "-")^2) / n_j), sd_min)
  }
  list(p = p, mean = mean, sd = sd, loglik = loglik, posterior = posterior,
       converged = converged)
}

#' EM algorithm for a mixture of normal distributions
#'
#' Fits a mixture of `k` normal distributions with different means and standard
#' deviations. The algorithm runs from several random starts, and the run with
#' the largest log-likelihood is returned.
#'
#' The likelihood of a normal mixture has no maximum: it goes to infinity when a
#' component sits on one data value and its standard deviation goes to 0.
#' `sd_min` is a lower limit for the standard deviations that excludes these
#' useless solutions. Look at `sd` in the result: a value equal to `sd_min`
#' means that a component has collapsed.
#'
#' @param x Numeric vector of observations.
#' @param k Number of components.
#' @param start Optional list with the vectors `p`, `mean` and `sd` of length
#'   `k`. If it is given, there is one run from this start.
#' @param n_start Number of random starts (used when `start` is `NULL`).
#' @param sd_min Lower limit for the standard deviations.
#' @param tol The algorithm stops when the log-likelihood increases by less than
#'   `tol`.
#' @param max_iter Maximum number of iterations per run.
#' @return A list with the mixing probabilities `p`, the vectors `mean` and `sd`
#'   (components are sorted by their means), the vector `loglik` (the value at the
#'   start and after every iteration), the matrix `posterior` of membership
#'   probabilities with one row per observation, `bic` (small is good), and
#'   `converged`.
#' @examples
#' set.seed(1)
#' fit <- em_normal_mix(faithful$waiting, k = 2)
#' fit[c("p", "mean", "sd", "bic")]
#' all(diff(fit$loglik) > -1e-8)            # the log-likelihood never goes down
#' round(head(fit$posterior), 3)
#' @export
em_normal_mix <- function(x, k, start = NULL, n_start = 10,
                          sd_min = 0.05 * stats::sd(x), tol = 1e-8, max_iter = 2000) {
  check_numeric(x)
  check_count(k)
  check_count(n_start)
  check_count(max_iter)
  if (length(unique(x)) < max(2L, k)) {
    stop("`x` needs at least ", max(2L, k), " different values.", call. = FALSE)
  }
  if (!is.numeric(sd_min) || length(sd_min) != 1L || is.na(sd_min) || sd_min <= 0) {
    stop("`sd_min` must be a single positive number.", call. = FALSE)
  }
  x <- as.numeric(x)
  if (is.null(start)) {
    s <- stats::sd(x)
    starts <- lapply(seq_len(n_start), function(i) {
      list(p = rep(1 / k, k), mean = sample(unique(x), k), sd = rep(max(s / k, sd_min), k))
    })
  } else {
    ok <- is.list(start) && all(c("p", "mean", "sd") %in% names(start)) &&
      all(lengths(start[c("p", "mean", "sd")]) == k) && all(start$p > 0) && all(start$sd > 0)
    if (!ok) {
      stop("`start` must be a list with positive `p`, `mean`, and positive `sd` of length `k`.",
           call. = FALSE)
    }
    starts <- list(list(p = start$p / sum(start$p), mean = start$mean, sd = pmax(start$sd, sd_min)))
  }
  runs <- lapply(starts, function(s) em_mix_run(x, s$p, s$mean, s$sd, sd_min, tol, max_iter))
  final <- vapply(runs, function(r) r$loglik[length(r$loglik)], numeric(1))
  best <- runs[[which.max(final)]]
  if (!best$converged) warning("No convergence in ", max_iter, " iterations.", call. = FALSE)
  o <- order(best$mean)
  list(p = best$p[o], mean = best$mean[o], sd = best$sd[o], loglik = best$loglik,
       posterior = best$posterior[, o, drop = FALSE],
       bic = (3 * k - 1) * log(length(x)) - 2 * max(final), converged = best$converged)
}

#' EM algorithm for the genetic linkage model
#'
#' Four classes with probabilities `1/2 + theta/4`, `(1 - theta)/4`,
#' `(1 - theta)/4`, `theta/4` (Rao, 1973). The hidden part is the share of the
#' first class that belongs to `theta/4`.
#'
#' @param y Vector of the four observed counts.
#' @param theta0 Starting value between 0 and 1.
#' @param tol The algorithm stops when `theta` changes by less than `tol`.
#' @param max_iter Maximum number of iterations.
#' @return A list with the estimate `theta`, its standard error `se` (from the
#'   second derivative of the observed log-likelihood), `iter`, and `trace`, a
#'   data frame with `theta`, the filled-in count `x2` that it implies, and the
#'   log-likelihood (row 1 is the start).
#' @examples
#' em_linkage(c(125, 18, 20, 34), theta0 = 0.5)
#' @export
em_linkage <- function(y, theta0 = 0.5, tol = 1e-10, max_iter = 1000) {
  check_numeric(y)
  if (length(y) != 4L || any(y < 0) || sum(y) == 0) {
    stop("`y` must be a vector of four counts.", call. = FALSE)
  }
  check_prob(theta0)
  check_count(max_iter)
  e_step <- function(theta) y[1] * theta / (2 + theta)
  # 0 * log(0) = 0 at the ends of the interval
  xlogy <- function(n, p) if (n == 0) 0 else n * log(p)
  loglik <- function(theta) {
    xlogy(y[1], 2 + theta) + xlogy(y[2] + y[3], 1 - theta) + xlogy(y[4], theta)
  }
  theta <- theta0
  for (i in seq_len(max_iter)) {
    x2 <- e_step(theta[i])                                            # E step
    theta[i + 1L] <- (x2 + y[4]) / (x2 + y[2] + y[3] + y[4])          # M step
    if (abs(theta[i + 1L] - theta[i]) < tol) break
  }
  that <- theta[length(theta)]
  info <- y[1] / (2 + that)^2 + (y[2] + y[3]) / (1 - that)^2 + y[4] / that^2
  list(theta = that, se = if (is.finite(info)) 1 / sqrt(info) else NA_real_,
       iter = length(theta) - 1L,
       trace = data.frame(theta = theta, x2 = e_step(theta),
                          loglik = vapply(theta, loglik, numeric(1))))
}
