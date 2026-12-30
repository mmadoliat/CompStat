test_that("one_hot has one 1 per row, in the right column", {
  Y <- one_hot(c(5, 0, 4, 1), classes = 0:9)
  expect_equal(dim(Y), c(4L, 10L))
  expect_equal(unname(rowSums(Y)), rep(1, 4))
  expect_equal(max.col(Y) - 1, c(5, 0, 4, 1))
  expect_equal(colnames(one_hot(factor(c("b", "a"), levels = c("b", "a", "c")))), c("b", "a", "c"))
  expect_error(one_hot(c(1, NA)), "missing")
  expect_error(one_hot(c(1, 12), classes = 0:9), "one of the")
})

test_that("softmax gives probabilities, is shift invariant and does not overflow", {
  P <- softmax(rbind(log(c(6, 3, 1)), c(2, 1, 0), c(1002, 1001, 1000)))
  expect_equal(P[1, ], c(0.6, 0.3, 0.1))
  expect_equal(P[2, ], P[3, ])
  expect_equal(rowSums(P), rep(1, 3))
  expect_equal(softmax(c(1.7, 0))[1, 1], plogis(1.7))
  expect_error(softmax("a"), "numeric matrix")
})

test_that("cross_entropy is minus the mean log-likelihood", {
  P <- rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6))
  expect_equal(cross_entropy(P, rbind(c(1, 0, 0), c(0, 1, 0))), -(log(0.7) + log(0.3)) / 2)
  expect_equal(cross_entropy(P, c(1, 2)), -(log(0.7) + log(0.3)) / 2)
  expect_equal(cross_entropy(matrix(1 / 10, 3, 10), c(1, 5, 10)), log(10))
  fit <- glm(am ~ wt, binomial, mtcars); p <- unname(fitted(fit))
  expect_equal(cross_entropy(cbind(1 - p, p), mtcars$am + 1), deviance(fit) / (2 * nrow(mtcars)))
  expect_error(cross_entropy(P, rbind(1:3)), "same shape")
  expect_error(cross_entropy(2 * P, c(1, 2)), "add up to 1")
})

test_that("the gradient of cross-entropy with respect to the scores is p - y", {
  z <- c(0.3, -1, 2); y <- c(0, 0, 1)
  loss <- function(z) cross_entropy(softmax(z), rbind(y))
  numerical <- sapply(1:3, function(k) { h <- replace(numeric(3), k, 1e-5); (loss(z + h) - loss(z - h)) / 2e-5 })
  expect_equal(numerical, drop(softmax(z)) - y, tolerance = 1e-6)
})

test_that("confusion is square and has the correct predictions on the diagonal", {
  m <- confusion(c("a", "b", "b", "c"), c("a", "b", "b", "b"))
  expect_equal(dim(m), c(3L, 3L))
  expect_equal(unname(diag(m)), c(1L, 2L, 0L))
  expect_equal(m["c", "b"], 1L)
  expect_equal(sum(m), 4L)
  expect_error(confusion(1:3, 1:2), "same positive length")
})
