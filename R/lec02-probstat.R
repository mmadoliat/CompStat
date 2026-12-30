# Lecture 2: summaries of simulated estimates, Markov chains -------------------

#' Mean, bias, standard error and MSE of simulated estimates
#'
#' Summarizes the results of a simulation study: many estimates of the same
#' known parameter value.
#'
#' @param estimates Numeric vector with one estimate per simulated sample.
#' @param truth The true value of the parameter in the simulation.
#' @return A named vector with `mean`, `bias` (mean minus truth), `se` (standard
#'   deviation of the estimates) and `mse` (mean squared error).
#' @examples
#' set.seed(1)
#' s2 <- replicate(2000, var(rnorm(10, sd = 2)))
#' rbind(unbiased = mc_summary(s2, 4), mle = mc_summary(0.9 * s2, 4))
#' @export
mc_summary <- function(estimates, truth) {
  check_numeric(estimates)
  check_numeric(truth)
  if (length(estimates) < 2L) stop("`estimates` needs at least two values.", call. = FALSE)
  if (length(truth) != 1L) stop("`truth` must be a single number.", call. = FALSE)
  c(mean = mean(estimates), bias = mean(estimates) - truth,
    se = stats::sd(estimates), mse = mean((estimates - truth)^2))
}

# a square matrix with non-negative entries whose rows sum to one
check_transition <- function(P) {
  check_matrix(P, "P")
  if (nrow(P) != ncol(P)) stop("`P` must be a square matrix.", call. = FALSE)
  if (any(P < 0) || any(abs(rowSums(P) - 1) > 1e-8)) {
    stop("Each row of `P` must be a probability distribution.", call. = FALSE)
  }
  invisible(P)
}

#' Simulate a finite Markov chain
#'
#' The next state is drawn from the row of the transition matrix that belongs
#' to the current state.
#'
#' @param n Length of the chain, including the initial state.
#' @param P Transition matrix. Row `i` is the distribution of the next state
#'   when the current state is `i`.
#' @param init Initial state, a number between 1 and `nrow(P)`.
#' @return An integer vector of length `n` with the visited states.
#' @seealso [stationary()] for the long-run fractions of time in each state.
#' @examples
#' P <- rbind(sunny = c(0.8, 0.2), rainy = c(0.4, 0.6))
#' set.seed(1)
#' x <- markov_chain(2000, P)
#' table(x) / 2000
#' @export
markov_chain <- function(n, P, init = 1) {
  check_count(n)
  check_transition(P)
  check_count(init)
  k <- nrow(P)
  if (init > k) stop("`init` must be one of the states 1, ..., nrow(P).", call. = FALSE)
  x <- integer(n)
  x[1] <- as.integer(init)
  for (t in seq_len(n - 1)) {
    x[t + 1] <- sample.int(k, 1, prob = P[x[t], ])
  }
  x
}

#' Stationary distribution of a finite Markov chain
#'
#' Solves the linear equations `pi = pi P` together with `sum(pi) = 1`.
#'
#' @inheritParams markov_chain
#' @return The vector of stationary probabilities, with the row names of `P`.
#' @examples
#' P <- rbind(sunny = c(0.8, 0.2), rainy = c(0.4, 0.6))
#' stationary(P)
#' @export
stationary <- function(P) {
  check_transition(P)
  k <- nrow(P)
  A <- rbind(t(P) - diag(k), rep(1, k))        # k equations plus the sum
  fit <- qr(A)
  if (fit$rank < k) {
    stop("The stationary distribution is not unique for this `P`.", call. = FALSE)
  }
  p <- qr.coef(fit, c(rep(0, k), 1))
  p <- pmax(p, 0)                              # remove rounding errors such as -1e-17
  stats::setNames(p / sum(p), rownames(P))
}
