# Lecture 8: K-means clustering ----------------------------------------------------

#' Within-cluster variation of a clustering
#'
#' The sum of the squared Euclidean distances of all points to the average of their
#' cluster, the criterion that K-means tries to minimize.
#'
#' @param X Numeric matrix or data frame, one row per point (or a vector).
#' @param cluster Vector or factor of cluster labels, one per row of `X`.
#' @return A single number.
#' @examples
#' X <- rbind(c(0.7, 0), c(1, 0.4), c(0, 0.7), c(0.3, 0.6), c(0.4, 1))
#' wcss(X, c(1, 1, 2, 2, 2))
#' wcss(X, c(1, 1, 2, 1, 2))
#' @export
wcss <- function(X, cluster) {
  X <- as.matrix(X)
  check_matrix(X)
  if (length(cluster) != nrow(X) || anyNA(cluster)) {
    stop("`cluster` must have one label per row of `X`.", call. = FALSE)
  }
  sum(vapply(split(seq_len(nrow(X)), as.character(cluster)), function(i) {
    Z <- X[i, , drop = FALSE]
    sum(sweep(Z, 2, colMeans(Z))^2)
  }, numeric(1)))
}

#' K-means clustering with Lloyd's algorithm
#'
#' Repeats two steps until no label changes: label every point by the closest
#' center, move every center to the average of its points. The algorithm runs from
#' `n_start` random starts (`K` randomly chosen rows of `X`), and the result with
#' the smallest within-cluster variation is returned. A center that loses all its
#' points stays where it is.
#'
#' @param X Numeric matrix or data frame, one row per point.
#' @param K Number of clusters, or a matrix with one starting center per row. With
#'   given centers there is only one run.
#' @param n_start Number of random starts.
#' @param max_iter Largest number of rounds per start.
#' @return A list with
#'   \describe{
#'     \item{cluster}{the labels, from 1 to `K`}
#'     \item{centers}{a matrix with one center per row}
#'     \item{wcss}{the within-cluster variation}
#'     \item{trace}{the criterion after every half step (label, move, label, ...)
#'       of the best run; it never increases}
#'   }
#' @examples
#' set.seed(1)
#' fit <- kmeans_lloyd(scale(USArrests), K = 3)
#' fit$wcss
#' fit$trace
#' # the activity of Lecture 8: two starts, two different answers
#' six <- cbind(c(5, 6, 7, 3, 7, 8), c(6, 6, 6, 2, 2, 2))
#' kmeans_lloyd(six, K = six[c(2, 4), ])$wcss
#' kmeans_lloyd(six, K = six[c(1, 2), ])$wcss
#' @export
kmeans_lloyd <- function(X, K, n_start = 10, max_iter = 100) {
  X <- as.matrix(X)
  check_matrix(X)
  check_count(n_start)
  check_count(max_iter)
  if (is.matrix(K)) {
    check_matrix(K)
    if (ncol(K) != ncol(X)) stop("The centers must have as many columns as `X`.", call. = FALSE)
    return(lloyd_run(X, K, max_iter))
  }
  check_count(K)
  if (K > nrow(unique(X))) stop("`K` is larger than the number of different points.", call. = FALSE)
  candidates <- which(!duplicated(X))           # two centers must not start at the same place
  best <- NULL
  for (s in seq_len(n_start)) {
    start <- candidates[sample.int(length(candidates), K)]
    fit <- lloyd_run(X, X[start, , drop = FALSE], max_iter)
    if (is.null(best) || fit$wcss < best$wcss) best <- fit
  }
  best
}

# one run from given centers
lloyd_run <- function(X, centers, max_iter) {
  K <- nrow(centers)
  rownames(centers) <- seq_len(K)
  colnames(centers) <- colnames(X)
  tX <- t(X)
  cluster <- integer(nrow(X))
  trace <- numeric(0)
  converged <- FALSE
  for (it in seq_len(max_iter)) {
    D <- matrix(vapply(seq_len(K), function(k) colSums((tX - centers[k, ])^2),
                       numeric(nrow(X))), nrow = nrow(X))
    new <- max.col(-D, ties.method = "first")
    if (all(new == cluster)) {
      converged <- TRUE
      break
    }
    cluster <- new
    trace <- c(trace, sum(D[cbind(seq_along(cluster), cluster)]))
    for (k in unique(cluster)) centers[k, ] <- colMeans(X[cluster == k, , drop = FALSE])
    trace <- c(trace, sum((X - centers[cluster, , drop = FALSE])^2))
  }
  if (!converged) warning("No convergence after `max_iter` rounds.", call. = FALSE)
  list(cluster = stats::setNames(cluster, rownames(X)), centers = centers,
       wcss = trace[length(trace)], trace = trace)
}
