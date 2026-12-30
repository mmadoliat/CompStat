# Lecture 4: linear regression and KNN regression ------------------------------

#' Least squares from scratch
#'
#' Fits a linear model with an intercept by the QR decomposition, the method that
#' [stats::lm()] uses. The matrix \eqn{X^T X} is never formed.
#'
#' @param X A numeric matrix (or a vector for one predictor), one row per
#'   observation, **without** a column of ones.
#' @param y Numeric response.
#' @return A list with the matrix `coefficients` (estimate, standard error,
#'   t value and p-value), `sigma` (residual standard error), `r2`, `fitted`, and
#'   `residuals`.
#' @examples
#' fit <- ols(as.matrix(mtcars[, c("wt", "hp")]), mtcars$mpg)
#' fit$coefficients
#' fit$r2
#' @export
ols <- function(X, y) {
  X <- as_predictors(X)
  check_numeric(y)
  y <- as.vector(y)
  n <- nrow(X)
  if (length(y) != n) stop("`y` must have one value per row of `X`.", call. = FALSE)
  Z <- cbind("(Intercept)" = 1, X)
  p <- ncol(Z)
  if (n <= p) stop("More observations than coefficients are needed.", call. = FALSE)
  QR <- qr(Z)
  if (QR$rank < p) stop("The columns of `X` are linearly dependent.", call. = FALSE)
  beta <- qr.coef(QR, y)
  fitted <- drop(Z %*% beta)
  residuals <- y - fitted
  rss <- sum(residuals^2)
  sigma <- sqrt(rss / (n - p))
  se <- sigma * sqrt(diag(chol2inv(qr.R(QR))))
  t <- beta / se
  coefficients <- cbind(estimate = beta, se = se, t = t,
                        p.value = 2 * stats::pt(-abs(t), n - p))
  rownames(coefficients) <- colnames(Z)
  list(coefficients = coefficients, sigma = sigma,
       r2 = 1 - rss / sum((y - mean(y))^2),
       fitted = unname(fitted), residuals = unname(residuals))
}

#' Variance inflation factors
#'
#' Regresses every predictor on all other predictors. The variance of a
#' coefficient is `vif` times larger than it would be with uncorrelated
#' predictors.
#'
#' @param X A numeric matrix with at least two columns, one per predictor.
#' @return A numeric vector with one value per column of `X`.
#' @examples
#' vif(as.matrix(mtcars[, c("cyl", "disp", "wt", "qsec")]))
#' @export
vif <- function(X) {
  X <- as_predictors(X)
  if (ncol(X) < 2) stop("`X` needs at least two columns.", call. = FALSE)
  out <- vapply(seq_len(ncol(X)), function(j) {
    x <- X[, j]
    e <- qr.resid(qr(cbind(1, X[, -j, drop = FALSE])), x)
    tss <- sum((x - mean(x))^2)
    rss <- sum(e^2)
    if (rss < 1e-14 * tss) Inf else tss / rss
  }, numeric(1))
  stats::setNames(out, colnames(X))
}

#' K nearest neighbor regression
#'
#' Predicts the response at every new point by the average response of the `k`
#' closest training points (Euclidean distance). Standardize the predictors first
#' if they have different units.
#'
#' @param X_train Numeric matrix of training predictors (or a vector for one
#'   predictor).
#' @param y_train Numeric training responses.
#' @param X_new Numeric matrix (or vector) of points at which to predict.
#' @param k Number of neighbors.
#' @return A numeric vector with one prediction per row of `X_new`. Of several
#'   training points at the same distance, the one that comes first is used.
#' @examples
#' knn_reg(cars$speed, cars$dist, X_new = c(10, 15, 20), k = 5)
#' @export
knn_reg <- function(X_train, y_train, X_new, k) {
  X_train <- as_predictors(X_train)
  X_new <- as_predictors(X_new)
  check_numeric(y_train)
  check_count(k)
  if (length(y_train) != nrow(X_train)) {
    stop("`y_train` must have one value per row of `X_train`.", call. = FALSE)
  }
  if (ncol(X_new) != ncol(X_train)) {
    stop("`X_new` and `X_train` must have the same number of columns.", call. = FALSE)
  }
  if (k > nrow(X_train)) stop("`k` is larger than the number of training points.", call. = FALSE)
  tX <- t(X_train)
  vapply(seq_len(nrow(X_new)), function(i) {
    d <- colSums((tX - X_new[i, ])^2)
    mean(y_train[order(d)[seq_len(k)]])
  }, numeric(1))
}

# a vector is one predictor; data frames with numeric columns are accepted
as_predictors <- function(X, name = deparse(substitute(X))) {
  if (is.null(dim(X)) || is.data.frame(X)) X <- as.matrix(X)
  check_matrix(X, name)
  X
}
