# Lecture 10: visualization of multivariate data --------------------------------

#' Andrews curves
#'
#' Turns an observation `(x1, x2, ..., xd)` into the function
#' `x1 / sqrt(2) + x2 sin(t) + x3 cos(t) + x4 sin(2t) + x5 cos(2t) + ...`.
#'
#' @param x A numeric vector (one observation), or a matrix whose rows are the
#'   observations.
#' @param t Points at which the curve is evaluated, usually between `-pi` and
#'   `pi`.
#' @return For a vector: the values of the curve at `t`. For a matrix: a matrix
#'   with one column per observation and one row per element of `t`.
#' @examples
#' t <- seq(-pi, pi, length.out = 101)
#' plot(t, andrews_curve(c(1, 2, 0.5), t), type = "l")
#' @export
andrews_curve <- function(x, t) {
  check_numeric(x)
  check_numeric(t)
  one <- is.null(dim(x))
  X <- if (one) matrix(x, nrow = 1) else as.matrix(x)
  basis <- vapply(seq_len(ncol(X)), function(j) {
    k <- j %/% 2                                          # frequency 0, 1, 1, 2, 2, ...
    if (j == 1) rep(1 / sqrt(2), length(t)) else if (j %% 2 == 0) sin(k * t) else cos(k * t)
  }, numeric(length(t)))
  basis <- matrix(basis, nrow = length(t))
  out <- basis %*% t(X)
  if (one) drop(out) else out
}

#' Plot Andrews curves
#'
#' Standardizes the variables and draws one curve per observation. Observations
#' that are close to each other give curves that are close to each other.
#'
#' @param X A numeric matrix or data frame, observations in rows.
#' @param group Optional vector with a group label per observation (colors).
#' @param scale Should the variables be standardized first?
#' @param ... Further arguments for [graphics::matplot()].
#' @return The matrix of curve values, invisibly.
#' @examples
#' plot_andrews(iris[, 1:4], iris$Species)
#' @export
plot_andrews <- function(X, group = NULL, scale = TRUE, ...) {
  X <- as.matrix(X)
  check_matrix(X)
  if (is.null(group)) group <- rep(1, nrow(X))
  if (length(group) != nrow(X)) stop("`group` needs one label per row of `X`.", call. = FALSE)
  group <- as.factor(group)
  if (scale) X <- base::scale(X)
  t <- seq(-pi, pi, length.out = 201)
  curves <- andrews_curve(X, t)
  pal <- rep_len(c("#003366", "#e36414", "#FFCC00", "#F26BAA", "#A7D5E8"), nlevels(group))
  graphics::matplot(t, curves, type = "l", lty = 1, col = pal[group], xlab = "t", ylab = "f(t)", ...)
  if (nlevels(group) > 1) {
    graphics::legend("topright", levels(group), col = pal, lwd = 3, bty = "n")
  }
  invisible(curves)
}

#' Principal components from the singular value decomposition
#'
#' Centers the columns (and divides them by their standard deviations when
#' `scale = TRUE`), then computes the svd. The result agrees with
#' [stats::prcomp()] up to the signs of the components.
#'
#' @param X A numeric matrix or data frame, observations in rows.
#' @param scale Should the variables be divided by their standard deviations?
#'   Use `TRUE` when they are measured in different units.
#' @return A list with `sdev` (standard deviations of the components),
#'   `loadings` (directions, in columns), `scores` (the data in the new
#'   coordinates) and `prop_var` (proportion of the variance per component).
#' @examples
#' p <- pca_svd(iris[, 1:4])
#' round(p$prop_var, 3)
#' plot(p$scores[, 1:2], col = iris$Species)
#' @export
pca_svd <- function(X, scale = TRUE) {
  X <- as.matrix(X)
  check_matrix(X)
  if (nrow(X) < 2) stop("`X` needs at least two rows.", call. = FALSE)
  if (scale && any(apply(X, 2, stats::sd) == 0)) {
    stop("A constant column cannot be scaled.", call. = FALSE)
  }
  Xc <- base::scale(X, center = TRUE, scale = scale)
  s <- svd(Xc)
  sdev <- s$d / sqrt(nrow(X) - 1)
  pc <- paste0("PC", seq_along(sdev))
  loadings <- s$v
  dimnames(loadings) <- list(colnames(X), pc)
  scores <- s$u %*% diag(s$d, length(s$d))
  dimnames(scores) <- list(rownames(X), pc)
  list(sdev = sdev, loadings = loadings, scores = scores,
       prop_var = stats::setNames(sdev^2 / sum(sdev^2), pc))
}
