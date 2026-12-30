six <- cbind(c(5, 6, 7, 3, 7, 8), c(6, 6, 6, 2, 2, 2))

test_that("wcss equals the pairwise formula", {
  X <- rbind(c(0.7, 0), c(1, 0.4), c(0, 0.7), c(0.3, 0.6), c(0.4, 1))
  cl <- c("a", "a", "b", "b", "b")
  D <- as.matrix(dist(X))^2
  pairs <- sum(D[1:2, 1:2]) / 2 / 2 + sum(D[3:5, 3:5]) / 3 / 2
  expect_equal(wcss(X, cl), pairs)
  expect_equal(wcss(X, 1:5), 0)
  expect_equal(wcss(X, factor(cl)), wcss(X, c(2, 2, 1, 1, 1)))
  expect_equal(wcss(c(1, 2, 6, 7, 9), c(1, 1, 2, 2, 2)), 0.5 + 14 / 3)
  expect_error(wcss(X, 1:4), "one label per row")
})

test_that("given centers reproduce the activity of Lecture 8", {
  a <- kmeans_lloyd(six, K = six[c(2, 4), ])
  b <- kmeans_lloyd(six, K = six[c(1, 2), ])
  expect_equal(a$cluster, c(1, 1, 1, 2, 2, 2))
  expect_equal(unname(a$centers), rbind(c(6, 6), c(6, 2)))
  expect_equal(c(a$wcss, b$wcss), c(16, 28))
})

test_that("many starts find the best of all clusterings", {
  cl <- as.matrix(expand.grid(1, 1:2, 1:2, 1:2, 1:2, 1:2))[-1, ]
  best <- min(apply(cl, 1, function(k) wcss(six, k)))
  set.seed(1)
  expect_equal(kmeans_lloyd(six, K = 2, n_start = 30)$wcss, best)
})

test_that("the trace never increases and the result agrees with kmeans", {
  X <- scale(USArrests)
  set.seed(1)
  fit <- kmeans_lloyd(X, K = 3, n_start = 20)
  ref <- kmeans(X, 3, nstart = 50)
  expect_true(all(diff(fit$trace) <= 1e-10))
  expect_equal(fit$wcss, ref$tot.withinss, tolerance = 0.01)     # Hartigan-Wong can be a bit better
  expect_equal(fit$wcss, wcss(X, fit$cluster))
  expect_equal(dim(fit$centers), c(3, 4))
  lloyd <- kmeans(X, centers = X[1:3, ], algorithm = "Lloyd", iter.max = 100)
  expect_equal(unname(kmeans_lloyd(X, K = X[1:3, ])$cluster), unname(lloyd$cluster))
})

test_that("special cases", {
  expect_equal(kmeans_lloyd(six, K = 1)$wcss, wcss(six, rep(1, 6)))
  expect_equal(kmeans_lloyd(six, K = 6)$wcss, 0)
  far <- kmeans_lloyd(six, K = rbind(c(6, 4), c(100, 100)))     # one center never gets a point
  expect_true(all(far$cluster == 1))
  expect_error(kmeans_lloyd(rbind(six[1, ], six[1, ]), K = 2), "different points")
  expect_warning(kmeans_lloyd(six, K = six[c(2, 4), ], max_iter = 1), "convergence")
})
