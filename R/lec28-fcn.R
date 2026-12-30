# Lecture 28: classification with softmax and cross-entropy ----------------------

#' One-hot encoding of labels
#'
#' Turns a vector of labels into a 0/1 matrix with one column per class.
#'
#' @param y A vector or factor of labels without missing values.
#' @param classes The possible labels, in the order of the columns. The default is
#'   the levels of a factor, or the sorted distinct values of `y`.
#' @return A numeric matrix with one row per label. Every row has a single 1.
#' @examples
#' one_hot(c("cat", "dog", "cat"))
#' one_hot(c(5, 0, 4), classes = 0:9)
#' @export
one_hot <- function(y, classes = if (is.factor(y)) levels(y) else sort(unique(y))) {
  if (!is.atomic(y) || length(y) == 0L || anyNA(y)) {
    stop("`y` must be a vector of labels without missing values.", call. = FALSE)
  }
  force(classes)                        # before the factor is turned into text
  if (is.factor(y)) y <- as.character(y)
  if (anyDuplicated(classes)) stop("`classes` must be distinct.", call. = FALSE)
  if (!all(y %in% classes)) stop("Every label must be one of the `classes`.", call. = FALSE)
  Y <- outer(y, classes, "==") * 1
  dimnames(Y) <- list(NULL, classes)
  Y
}

#' Softmax: from scores to probabilities
#'
#' Computes `exp(z_k) / sum(exp(z_j))` for every row, after subtracting the largest
#' score of the row, so that large scores do not overflow.
#'
#' @param Z A numeric matrix of scores, one row per observation and one column per
#'   class. A vector is treated as one row.
#' @return A matrix of the same shape. Every row is positive and adds up to 1.
#' @examples
#' softmax(rbind(c(2, 1, 0), c(1002, 1001, 1000)))
#' @export
softmax <- function(Z) {
  if (is.null(dim(Z))) Z <- matrix(Z, nrow = 1, dimnames = list(NULL, names(Z)))
  check_matrix(Z)
  E <- exp(Z - apply(Z, 1, max))
  E / rowSums(E)
}

#' Cross-entropy loss
#'
#' The average of minus the logarithm of the predicted probability of the true class.
#'
#' @param P A matrix of predicted probabilities, one row per observation.
#' @param Y The true classes: a one-hot matrix of the same shape (see [one_hot()]), or
#'   a vector with the column number of the true class in every row.
#' @return A single number. It is 0 for a perfect prediction and `log(K)` if all `K`
#'   classes get the same probability.
#' @examples
#' P <- rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6))
#' cross_entropy(P, rbind(c(1, 0, 0), c(0, 1, 0)))
#' cross_entropy(P, c(1, 2))
#' @export
cross_entropy <- function(P, Y) {
  check_matrix(P)
  if (any(P < 0) || any(abs(rowSums(P) - 1) > 1e-3)) {
    stop("The rows of `P` must be probabilities that add up to 1.", call. = FALSE)
  }
  check_numeric(Y)
  if (is.null(dim(Y))) {
    if (length(Y) != nrow(P) || !all(Y %in% seq_len(ncol(P)))) {
      stop("`Y` must hold one column number of `P` for every row of `P`.", call. = FALSE)
    }
    p <- P[cbind(seq_len(nrow(P)), Y)]
  } else {
    if (!identical(dim(P), dim(Y))) stop("`P` and `Y` must have the same shape.", call. = FALSE)
    if (!all(Y %in% c(0, 1)) || any(rowSums(Y) != 1)) {
      stop("Every row of `Y` must have a single 1.", call. = FALSE)
    }
    p <- rowSums(P * Y)
  }
  -mean(log(p))
}

#' Confusion matrix
#'
#' Counts how often each true class (rows) is predicted as each class (columns).
#' Both sides have the same classes in the same order, also if a class never occurs
#' among the predictions, so that the diagonal holds the correct predictions.
#'
#' @param truth A vector or factor of true classes.
#' @param pred A vector or factor of predicted classes, of the same length.
#' @return A matrix of counts with dimension names `truth` and `pred`.
#' @examples
#' m <- confusion(c("a", "b", "b", "c"), c("a", "b", "c", "c"))
#' m
#' sum(diag(m)) / sum(m)        # accuracy
#' diag(m) / rowSums(m)         # recall of every class
#' @export
confusion <- function(truth, pred) {
  if (length(truth) != length(pred) || length(truth) == 0L) {
    stop("`truth` and `pred` must have the same positive length.", call. = FALSE)
  }
  if (anyNA(truth) || anyNA(pred)) stop("Missing values are not allowed.", call. = FALSE)
  classes <- if (is.factor(truth) || is.factor(pred)) {
    union(levels(as.factor(truth)), levels(as.factor(pred)))
  } else {
    sort(unique(c(truth, pred)))
  }
  m <- table(factor(truth, classes), factor(pred, classes))
  matrix(as.integer(m), length(classes), dimnames = list(truth = classes, pred = classes))
}
