# Lecture 9: hierarchical clustering -----------------------------------------------

#' Agglomerative clustering from scratch
#'
#' Starts with every point in its own cluster and merges the two closest clusters
#' until only one is left. The dissimilarity of two clusters is the smallest
#' (`"single"`), largest (`"complete"`) or average (`"average"`) dissimilarity of
#' their points. All pairs of clusters are compared in every round, so this is a
#' function to learn from; use [stats::hclust()] for large data.
#'
#' @param D A `dist` object or a symmetric matrix of dissimilarities.
#' @param linkage `"single"`, `"complete"` or `"average"`.
#' @return A list in the format of [stats::hclust()]: `merge`, a matrix with one row
#'   per merge (a negative number is a single point, a positive number is the
#'   cluster that was formed in that row), and `height`, the dissimilarity of the
#'   two clusters at each merge.
#' @examples
#' x <- c(A = 9, B = 22, C = 0, D = 15, E = 4)
#' hclust_simple(dist(x), "single")
#' hclust_simple(dist(x), "complete")$height
#' @export
hclust_simple <- function(D, linkage = c("single", "complete", "average")) {
  linkage <- match.arg(linkage)
  D <- as.matrix(D)
  check_matrix(D)
  n <- nrow(D)
  if (n < 2 || ncol(D) != n || !isSymmetric(unname(D))) {
    stop("`D` must be a dist object or a symmetric matrix with at least two rows.", call. = FALSE)
  }
  link <- switch(linkage, single = min, complete = max, average = mean)
  groups <- as.list(seq_len(n))                  # the points of every current cluster
  id <- -seq_len(n)                              # its number in the notation of hclust()
  merge <- matrix(0L, n - 1, 2)
  height <- numeric(n - 1)
  for (s in seq_len(n - 1)) {
    pairs <- utils::combn(length(groups), 2)
    d <- apply(pairs, 2, function(p) link(D[groups[[p[1]]], groups[[p[2]]]]))
    p <- pairs[, which.min(d)]
    height[s] <- min(d)
    pair <- id[p]
    # order as in hclust(): single points first, then clusters by their number
    merge[s, ] <- if (all(pair < 0)) sort(pair, decreasing = TRUE) else sort(pair)
    groups <- c(groups[-p], list(unlist(groups[p])))
    id <- c(id[-p], s)
  }
  list(merge = merge, height = height)
}

#' Calinski-Harabasz index
#'
#' Between-cluster variation per degree of freedom divided by within-cluster
#' variation per degree of freedom:
#' \eqn{CH = \frac{B / (K - 1)}{W / (n - K)}}{CH = (B / (K - 1)) / (W / (n - K))}.
#' Larger is better. Compare the values of several clusterings of the same data to
#' choose the number of clusters. The index is not defined for one cluster.
#'
#' @param X Numeric matrix or data frame, one row per point (or a vector).
#' @param cluster Vector or factor of cluster labels, one per row of `X`.
#' @return A single number.
#' @examples
#' X <- scale(USArrests)
#' tree <- hclust(dist(X), "complete")
#' sapply(2:6, function(k) ch_index(X, cutree(tree, k)))
#' @export
ch_index <- function(X, cluster) {
  X <- as.matrix(X)
  check_matrix(X)
  n <- nrow(X)
  if (length(cluster) != n || anyNA(cluster)) {
    stop("`cluster` must have one label per row of `X`.", call. = FALSE)
  }
  rows <- split(seq_len(n), as.character(cluster))
  K <- length(rows)
  if (K < 2 || K >= n) stop("The number of clusters must be between 2 and n - 1.", call. = FALSE)
  variation <- function(Z) sum(sweep(Z, 2, colMeans(Z))^2)
  within <- sum(vapply(rows, function(i) variation(X[i, , drop = FALSE]), numeric(1)))
  between <- variation(X) - within
  (between / (K - 1)) / (within / (n - K))
}
