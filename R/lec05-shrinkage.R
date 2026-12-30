# Lecture 5: ridge regression and the lasso --------------------------------------

#' Soft-thresholding
#'
#' Moves every number towards zero by `g` and stops at zero:
#' \eqn{S(z, g) = sign(z) (|z| - g)_+}.
#'
#' @param z Numeric vector.
#' @param g Threshold (a nonnegative number).
#' @return A numeric vector of the same length as `z`.
#' @examples
#' soft_threshold(c(-5, -1, 0.5, 3), 2)
#' @export
soft_threshold <- function(z, g) {
  check_numeric(z)
  check_numeric(g)
  if (any(g < 0)) stop("`g` must not be negative.", call. = FALSE)
  sign(z) * pmax(abs(z) - g, 0)
}

#' Ridge regression and the lasso
#'
#' `ridge()` minimizes \eqn{RSS + \lambda \sum \beta_j^2}{RSS + lambda * sum(beta^2)}
#' with the closed formula, `lasso_cd()` minimizes
#' \eqn{RSS + \lambda \sum |\beta_j|}{RSS + lambda * sum(abs(beta))} by coordinate
#' descent. The predictors are standardized first (mean 0 and standard deviation 1
#' with divisor `n`), the penalty applies to the standardized coefficients, and the
#' intercept is not penalized. The result is returned in the original units.
#'
#' The package `glmnet` minimizes \eqn{RSS / (2n) + \lambda_g \sum |\beta_j|} for
#' the lasso, so the same solution has \eqn{\lambda_g = \lambda / (2n)}.
#'
#' @param X Numeric matrix of predictors, without a column of ones.
#' @param y Numeric response.
#' @param lambda A single nonnegative number, the penalty.
#' @param tol Coordinate descent stops when no standardized coefficient changes by
#'   more than `tol` in one round.
#' @param max_iter Largest number of rounds.
#' @return A named vector: the intercept and one coefficient per predictor.
#' @examples
#' X <- as.matrix(mtcars[, -1])
#' round(cbind(least.squares = ridge(X, mtcars$mpg, 0),
#'             ridge = ridge(X, mtcars$mpg, 12),
#'             lasso = lasso_cd(X, mtcars$mpg, 40)), 2)
#' @name shrinkage
NULL

#' @rdname shrinkage
#' @export
ridge <- function(X, y, lambda) {
  s <- standardize_data(X, y)
  check_lambda(lambda)
  original_units(ridge_fit(s$X, s$y, lambda), s)
}

#' @rdname shrinkage
#' @export
lasso_cd <- function(X, y, lambda, tol = 1e-7, max_iter = 10000) {
  s <- standardize_data(X, y)
  check_lambda(lambda)
  check_count(max_iter)
  original_units(lasso_fit(s$X, s$y, lambda, tol = tol, max_iter = max_iter), s)
}

#' Choose the penalty by cross-validation
#'
#' Splits the rows at random into `K` folds and predicts every fold with the model
#' that was fitted on the other folds. Means and standard deviations for the
#' standardization come from the training folds only.
#'
#' @inheritParams shrinkage
#' @param lambdas Numeric vector of penalties to compare.
#' @param method `"ridge"` or `"lasso"`.
#' @param K Number of folds.
#' @return A list with `cv` (a data frame with the columns `lambda`, `error`, `se`),
#'   `best` (the penalty with the smallest error) and `one_se` (the largest penalty
#'   whose error is within one standard error of the smallest).
#' @examples
#' set.seed(1)
#' cv <- cv_lambda(as.matrix(mtcars[, -1]), mtcars$mpg,
#'                 lambdas = 10^seq(-1, 3, length = 15), method = "ridge", K = 8)
#' cv$best
#' @export
cv_lambda <- function(X, y, lambdas, method = c("ridge", "lasso"), K = 10) {
  method <- match.arg(method)
  X <- as_X(X)
  check_numeric(y)
  check_numeric(lambdas)
  if (any(lambdas < 0)) stop("`lambdas` must not be negative.", call. = FALSE)
  check_count(K)
  n <- nrow(X)
  if (length(y) != n) stop("`y` must have one value per row of `X`.", call. = FALSE)
  if (K < 2 || K > n) stop("`K` must be between 2 and the number of rows.", call. = FALSE)
  # from the largest to the smallest penalty: each lasso fit starts at the last one
  lambda <- sort(unique(lambdas), decreasing = TRUE)
  fold <- sample(rep(seq_len(K), length.out = n))
  errors <- matrix(vapply(seq_len(K), function(k) {
    train <- fold != k
    s <- standardize_data(X[train, , drop = FALSE], y[train])
    Z <- sweep(sweep(X[!train, , drop = FALSE], 2, s$center), 2, s$scale, "/")
    beta <- numeric(ncol(X))
    vapply(lambda, function(l) {
      beta <<- if (method == "ridge") ridge_fit(s$X, s$y, l) else lasso_fit(s$X, s$y, l, beta)
      mean((y[!train] - s$y_mean - drop(Z %*% beta))^2)
    }, numeric(1))
  }, numeric(length(lambda))), nrow = length(lambda))
  cv <- data.frame(lambda = lambda, error = rowMeans(errors),
                   se = apply(errors, 1, stats::sd) / sqrt(K))
  i <- which.min(cv$error)
  list(cv = cv, best = cv$lambda[i],
       one_se = max(cv$lambda[cv$error <= cv$error[i] + cv$se[i]]))
}

# internal helpers ----------------------------------------------------------------

as_X <- function(X) {
  if (is.data.frame(X) || is.null(dim(X))) X <- as.matrix(X)
  check_matrix(X, "X")
  X
}

check_lambda <- function(lambda) {
  if (!is.numeric(lambda) || length(lambda) != 1L || is.na(lambda) || lambda < 0) {
    stop("`lambda` must be a single nonnegative number.", call. = FALSE)
  }
}

standardize_data <- function(X, y) {
  X <- as_X(X)
  check_numeric(y)
  if (length(y) != nrow(X)) stop("`y` must have one value per row of `X`.", call. = FALSE)
  center <- colMeans(X)
  scale <- sqrt(colMeans(sweep(X, 2, center)^2))
  if (any(scale == 0)) stop("A predictor is constant.", call. = FALSE)
  list(X = sweep(sweep(X, 2, center), 2, scale, "/"), y = y - mean(y),
       center = center, scale = scale, y_mean = mean(y), names = colnames(X))
}

original_units <- function(beta, s) {
  b <- beta / s$scale
  names(b) <- if (is.null(s$names)) paste0("x", seq_along(b)) else s$names
  c("(Intercept)" = s$y_mean - sum(b * s$center), b)
}

# least squares for lambda = 0 can be singular, so the QR of the enlarged data is used
ridge_fit <- function(X, y, lambda) {
  p <- ncol(X)
  QR <- qr(rbind(X, sqrt(lambda) * diag(p)))
  if (QR$rank < p) stop("With `lambda = 0` the predictors must be linearly independent.", call. = FALSE)
  drop(qr.coef(QR, c(y, numeric(p))))
}

lasso_fit <- function(X, y, lambda, beta = numeric(ncol(X)), tol = 1e-7, max_iter = 10000) {
  xx <- colSums(X^2)
  r <- drop(y - X %*% beta)
  for (it in seq_len(max_iter)) {
    old <- beta
    for (j in seq_along(beta)) {
      z <- sum(X[, j] * r) + xx[j] * beta[j]
      beta[j] <- sign(z) * max(abs(z) - lambda / 2, 0) / xx[j]
      r <- r - X[, j] * (beta[j] - old[j])
    }
    if (max(abs(beta - old)) < tol) return(beta)
  }
  warning("Coordinate descent did not converge; increase `max_iter`.", call. = FALSE)
  beta
}
