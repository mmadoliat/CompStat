# Lecture 18: object-oriented programming, the S3 class "knnreg" ----------------

# low-level constructor: builds the object, assumes good input
new_knnreg <- function(x, y, k) {
  structure(list(x = x, y = y, k = k, center = colMeans(x), scale = apply(x, 2, stats::sd)),
            class = "knnreg")
}

# validator: checks the values, returns the object
validate_knnreg <- function(obj) {
  if (nrow(obj$x) != length(obj$y)) {
    stop("`x` and `y` must have the same number of observations.", call. = FALSE)
  }
  if (obj$k > nrow(obj$x)) stop("`k` must be between 1 and n.", call. = FALSE)
  if (any(!is.finite(obj$scale) | obj$scale == 0)) {
    stop("Every column of `x` must have a positive standard deviation.", call. = FALSE)
  }
  obj
}

#' k-nearest-neighbor regression as an S3 class
#'
#' `knnreg()` stores the training data in an object of class `"knnreg"`. The
#' prediction at a new point is the mean response of the `k` nearest training
#' points. Predictors are scaled with the means and standard deviations of the
#' training data.
#'
#' @param x A numeric matrix or data frame of predictors.
#' @param y A numeric response vector.
#' @param k Number of neighbors.
#' @return An object of class `"knnreg"`: a list with `x`, `y`, `k`, `center` and
#'   `scale`. It has methods for [print()], [summary()], [predict()] and [plot()].
#' @examples
#' fit <- knnreg(mtcars[, c("wt", "qsec")], mtcars$mpg, k = 5)
#' fit
#' summary(fit)
#' predict(fit, data.frame(wt = c(2, 3.5), qsec = c(20, 17)))
#' plot(fit)
#' @export
knnreg <- function(x, y, k = 5) {
  x <- as.matrix(x)
  check_matrix(x)
  check_numeric(y)
  check_count(k)
  validate_knnreg(new_knnreg(x, as.numeric(y), as.integer(k)))
}

#' @rdname knnreg-methods
#' @export
print.knnreg <- function(x, ...) {
  cat("k-NN regression with k =", x$k, "\n")
  cat("n =", nrow(x$x), "observations, p =", ncol(x$x), "predictors\n")
  invisible(x)
}

#' Methods for the class "knnreg"
#'
#' @name knnreg-methods
#' @param x,object An object of class `"knnreg"`, or for the last method an
#'   object of class `"summary.knnreg"`.
#' @param newdata A matrix or data frame with the same predictors as the training
#'   data. The default is the training data.
#' @param k Number of neighbors. The default is the value stored in the object.
#' @param ... Further arguments. `plot()` passes them on to
#'   [graphics::plot.default()]; the other methods ignore them.
#' @return `predict()` returns a numeric vector, `summary()` a list of class
#'   `"summary.knnreg"` with the root mean squared error and the R squared of the
#'   training data. `print()` and `plot()` return their argument invisibly.
#' @seealso [knnreg()]
#' @examples
#' fit <- knnreg(faithful["waiting"], faithful$eruptions, k = 20)
#' predict(fit, data.frame(waiting = c(50, 80)))
#' plot(fit, main = "Old Faithful")
NULL

#' @rdname knnreg-methods
#' @export
predict.knnreg <- function(object, newdata = object$x, k = object$k, ...) {
  check_count(k)
  if (k > nrow(object$x)) stop("`k` must be between 1 and n.", call. = FALSE)
  vars <- colnames(object$x)
  if (!is.null(vars) && !is.null(colnames(newdata))) {
    if (!all(vars %in% colnames(newdata))) {
      stop("`newdata` must contain the columns ", paste(vars, collapse = ", "), ".", call. = FALSE)
    }
    newdata <- newdata[, vars, drop = FALSE]
  }
  newdata <- as.matrix(newdata)
  check_matrix(newdata)
  if (ncol(newdata) != ncol(object$x)) {
    stop("`newdata` must have ", ncol(object$x), " column(s).", call. = FALSE)
  }
  train <- t(scale(object$x, object$center, object$scale))
  new <- scale(newdata, object$center, object$scale)
  unname(apply(new, 1, function(x0) {
    d <- colSums((train - x0)^2)
    mean(object$y[order(d)[seq_len(k)]])
  }))
}

#' @rdname knnreg-methods
#' @export
summary.knnreg <- function(object, ...) {
  e <- object$y - stats::predict(object)
  structure(list(k = object$k, n = length(e), rmse = sqrt(mean(e^2)),
                 r2 = 1 - sum(e^2) / sum((object$y - mean(object$y))^2)),
            class = "summary.knnreg")
}

#' @rdname knnreg-methods
#' @export
print.summary.knnreg <- function(x, ...) {
  cat(sprintf("k-NN regression: k = %d, n = %d\n", x$k, x$n))
  cat(sprintf("training RMSE = %.3f, R2 = %.3f\n", x$rmse, x$r2))
  invisible(x)
}

#' @rdname knnreg-methods
#' @export
plot.knnreg <- function(x, ...) {
  arguments <- list(x = stats::predict(x), y = x$y, xlab = "fitted", ylab = "observed", pch = 19)
  arguments <- utils::modifyList(arguments, list(...))
  do.call(graphics::plot, arguments)
  graphics::abline(0, 1, lty = 2)
  invisible(x)
}
