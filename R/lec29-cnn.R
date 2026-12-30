# Lecture 29: convolution and pooling --------------------------------------------

#' Output size of a convolution
#'
#' Computes `floor((n - f + 2 * padding) / stride) + 1`, the number of positions of a
#' filter of size `f` along an image of size `n`.
#'
#' @param n Size of the input (rows or columns). May be a vector.
#' @param f Size of the filter.
#' @param padding Number of zeros added on each side.
#' @param stride Step between two positions of the filter.
#' @return The output size, a whole number. Positions that do not fit completely are
#'   not counted, as in Keras.
#' @examples
#' conv_size(28, 3)
#' conv_size(7, 3, stride = 1:3)      # with stride 3 the last position does not fit
#' conv_size(32, 5, padding = 2)      # "same" padding: (f - 1) / 2
#' @export
conv_size <- function(n, f, padding = 0, stride = 1) {
  check_numeric(n)
  check_numeric(f)
  check_numeric(padding)
  check_numeric(stride)
  if (any(padding < 0) || any(stride < 1)) {
    stop("`padding` must be at least 0 and `stride` at least 1.", call. = FALSE)
  }
  if (any(f > n + 2 * padding)) stop("The filter is larger than the (padded) image.", call. = FALSE)
  floor((n - f + 2 * padding) / stride) + 1
}

#' Two-dimensional convolution
#'
#' Slides the filter `K` over the image `X`. At every position the entries are
#' multiplied and added. As in all neural network libraries, the filter is not flipped.
#'
#' @param X A numeric matrix, the image.
#' @param K A numeric matrix, the filter (kernel).
#' @param padding Number of rows and columns of zeros around the image.
#' @param stride Step between two positions of the filter.
#' @return A matrix, the feature map. Its size is given by [conv_size()].
#' @seealso [max_pool()]
#' @examples
#' X <- rbind(c(0, 3, 3, 0, 0), c(0, 3, 3, 0, 0), c(0, 0, 3, 3, 0),
#'            c(0, 0, 3, 3, 0), c(0, 0, 0, 3, 3))
#' conv2d(X, rbind(c(-1, 1), c(-1, 1)))
#' edges <- conv2d(volcano, rbind(c(-1, 0, 1), c(-2, 0, 2), c(-1, 0, 1)))
#' image(edges)
#' @export
conv2d <- function(X, K, padding = 0, stride = 1) {
  check_matrix(X)
  check_matrix(K)
  p <- padding
  n <- nrow(X); m <- ncol(X); f <- nrow(K); h <- ncol(K)
  A <- matrix(0, conv_size(n, f, p, stride), conv_size(m, h, p, stride))
  P <- matrix(0, n + 2 * p, m + 2 * p)
  P[p + seq_len(n), p + seq_len(m)] <- X
  for (i in seq_len(nrow(A))) for (j in seq_len(ncol(A))) {
    A[i, j] <- sum(P[(i - 1) * stride + seq_len(f), (j - 1) * stride + seq_len(h)] * K)
  }
  A
}

#' Max pooling
#'
#' Cuts a matrix into blocks of `size` x `size` and keeps the largest value of every
#' block. Rows and columns that do not fill a complete block are dropped, as in Keras.
#'
#' @param X A numeric matrix, for example a feature map from [conv2d()].
#' @param size Size of the blocks.
#' @return A matrix with `nrow(X) %/% size` rows and `ncol(X) %/% size` columns.
#' @examples
#' max_pool(rbind(c(5, 6, 7, 8), c(2, 10, 4, 11), c(7, 9, 3, 5), c(8, 6, 7, 1)))
#' @export
max_pool <- function(X, size = 2) {
  check_matrix(X)
  check_count(size)
  n <- nrow(X) %/% size; m <- ncol(X) %/% size
  if (n < 1 || m < 1) stop("`size` is larger than the matrix.", call. = FALSE)
  r <- (row(X) - 1) %/% size + 1
  c <- (col(X) - 1) %/% size + 1
  keep <- r <= n & c <= m
  matrix(tapply(X[keep], list(r[keep], c[keep]), max), n, m)
}
