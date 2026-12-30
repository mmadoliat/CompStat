test_that("conv_size agrees with the slides", {
  expect_equal(conv_size(7, 3, stride = 1:3), c(5, 3, 2))
  expect_equal(conv_size(32, 5), 28)
  expect_equal(conv_size(c(28, 32), 3, padding = 1), c(28, 32))
  expect_equal(conv_size(10, 4, padding = 1, stride = 2), 5)
  expect_error(conv_size(3, 5), "larger than")
  expect_error(conv_size(7, 3, stride = 0), "at least 1")
})

test_that("conv2d gives the feature map of the group activity", {
  X <- rbind(c(0, 3, 3, 0, 0), c(0, 3, 3, 0, 0), c(0, 0, 3, 3, 0), c(0, 0, 3, 3, 0), c(0, 0, 0, 3, 3))
  A <- conv2d(X, rbind(c(-1, 1), c(-1, 1)))
  expect_equal(A, rbind(c(6, 0, -6, 0), c(3, 3, -3, -3), c(0, 6, 0, -6), c(0, 3, 3, -3)))
  expect_equal(max_pool(pmax(A, 0)), rbind(c(6, 0), c(6, 3)))
})

test_that("conv2d agrees with stats::convolve and with a direct matrix product", {
  set.seed(1)
  x <- rnorm(9); w <- rnorm(3)
  expect_equal(drop(conv2d(rbind(x), rbind(w))), convolve(x, w, type = "filter"))
  X <- matrix(rnorm(42), 6, 7); K <- matrix(rnorm(9), 3)
  A <- conv2d(X, K, padding = 1, stride = 2)
  expect_equal(dim(A), c(conv_size(6, 3, 1, 2), conv_size(7, 3, 1, 2)))
  P <- rbind(0, cbind(0, X, 0), 0)
  expect_equal(A[2, 3], sum(P[3:5, 5:7] * K))
  expect_equal(conv2d(X, matrix(c(0, 0, 0, 0, 1, 0, 0, 0, 0), 3), padding = 1), X)
})

test_that("a shifted image gives a shifted feature map", {
  set.seed(2)
  X <- matrix(rnorm(36), 6); K <- matrix(rnorm(4), 2)
  A <- conv2d(X, K); B <- conv2d(cbind(0, X[, 1:5]), K)
  expect_equal(B[, 2:5], A[, 1:4])
})

test_that("max_pool drops incomplete blocks", {
  X <- matrix(1:25, 5, byrow = TRUE) + 0
  expect_equal(max_pool(X), rbind(c(7, 9), c(17, 19)))
  expect_equal(max_pool(X, 5), matrix(25))
  expect_equal(max_pool(X, 1), X)
  expect_error(max_pool(X, 6), "larger than")
  expect_error(max_pool(1:4), "matrix")
})
