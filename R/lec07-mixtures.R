# Lecture 7: mixtures and multivariate generators -------------------------------

#' Univariate normal mixture
#'
#' Chooses a component for every observation, then draws the value from that
#' component. No normal variables are added.
#'
#' @param n Number of random values.
#' @param p Mixing probabilities, one per component, sum 1.
#' @param mean,sd Means and standard deviations of the components. A single
#'   `sd` is used for all components.
#' @return A vector of length `n`.
#' @examples
#' set.seed(1)
#' # half of the riders take the express bus, half take the local bus
#' x <- r_norm_mix(1000, p = c(.5, .5), mean = c(20, 35), sd = c(2, 3))
#' hist(x, breaks = 40)
#' @export
r_norm_mix <- function(n, p, mean, sd) {
  check_count(n)
  check_numeric(p)
  check_numeric(mean)
  check_numeric(sd)
  if (any(p < 0) || abs(sum(p) - 1) > 1e-8) {
    stop("`p` must be nonnegative and sum to 1.", call. = FALSE)
  }
  if (length(sd) == 1L) sd <- rep(sd, length(p))
  if (length(mean) != length(p) || length(sd) != length(p)) {
    stop("`p`, `mean` and `sd` need one value per component.", call. = FALSE)
  }
  if (any(sd <= 0)) stop("`sd` must be positive.", call. = FALSE)
  k <- sample.int(length(p), size = n, replace = TRUE, prob = p)
  stats::rnorm(n, mean = mean[k], sd = sd[k])
}

#' Multivariate normal random vectors
#'
#' Computes a factor `Q` with `t(Q) %*% Q` equal to `Sigma` and returns
#' `Z %*% Q` plus the mean, where `Z` holds independent standard normal values.
#'
#' @param n Number of random vectors.
#' @param mu Mean vector of length d.
#' @param Sigma Covariance matrix, d by d.
#' @param method How `Sigma` is factored: spectral decomposition (`"eigen"`),
#'   singular value decomposition (`"svd"`) or Choleski factorization
#'   (`"chol"`, only for a positive definite `Sigma`).
#' @return An `n` by d matrix. Each row is one random vector.
#' @examples
#' set.seed(1)
#' Sigma <- matrix(c(4, 2, 2, 5), 2)
#' X <- r_mvn(1000, mu = c(10, 20), Sigma, method = "chol")
#' colMeans(X)
#' cov(X)
#' @export
r_mvn <- function(n, mu, Sigma, method = c("eigen", "svd", "chol")) {
  method <- match.arg(method)
  check_count(n)
  check_numeric(mu)
  check_matrix(Sigma)
  d <- length(mu)
  if (nrow(Sigma) != d || ncol(Sigma) != d) {
    stop("`Sigma` must be a square matrix that matches the length of `mu`.", call. = FALSE)
  }
  if (!isSymmetric(unname(Sigma))) stop("`Sigma` must be symmetric.", call. = FALSE)
  lambda <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  if (min(lambda) < -1e-8 * max(abs(lambda))) {
    stop("`Sigma` is not a covariance matrix: it has a negative eigenvalue.", call. = FALSE)
  }
  if (method == "chol" && min(lambda) <= 1e-12 * max(abs(lambda))) {
    stop("`Sigma` is singular: use method = \"eigen\" or \"svd\".", call. = FALSE)
  }
  Q <- switch(method,
    eigen = {
      e <- eigen(Sigma, symmetric = TRUE)
      e$vectors %*% diag(sqrt(pmax(e$values, 0)), d) %*% t(e$vectors)
    },
    svd = {
      s <- svd(Sigma)
      s$u %*% diag(sqrt(s$d), d) %*% t(s$v)
    },
    chol = chol(Sigma))
  Z <- matrix(stats::rnorm(n * d), nrow = n, ncol = d)
  X <- Z %*% Q + matrix(mu, n, d, byrow = TRUE)
  colnames(X) <- names(mu)
  X
}

#' Uniform random points on the unit sphere
#'
#' Divides vectors of independent standard normal values by their length.
#'
#' @param n Number of points.
#' @param d Dimension of the space. `d = 2` gives points on a circle.
#' @return An `n` by `d` matrix whose rows have length 1.
#' @examples
#' set.seed(1)
#' U <- r_sphere(200, 2)
#' plot(U, asp = 1)
#' range(rowSums(U^2))
#' @export
r_sphere <- function(n, d) {
  check_count(n)
  check_count(d)
  Z <- matrix(stats::rnorm(n * d), nrow = n, ncol = d)
  Z / sqrt(rowSums(Z^2))
}
