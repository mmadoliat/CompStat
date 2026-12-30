test_that("mc_summary satisfies the MSE decomposition", {
  x <- c(1, 2, 4, 9)
  s <- mc_summary(x, truth = 3)
  expect_named(s, c("mean", "bias", "se", "mse"))
  expect_equal(s[["bias"]], 1)
  expect_equal(s[["mse"]], mean((x - 3)^2))
  n <- length(x)
  expect_equal(s[["mse"]], s[["bias"]]^2 + s[["se"]]^2 * (n - 1) / n)
  expect_error(mc_summary(1, 0), "at least two")
  expect_error(mc_summary(x, c(1, 2)), "single")
})

test_that("stationary solves the balance equations", {
  P <- rbind(sunny = c(0.8, 0.2), rainy = c(0.4, 0.6))
  expect_equal(stationary(P), c(sunny = 2 / 3, rainy = 1 / 3))
  alpha <- 0.1
  D <- matrix(alpha, 4, 4); diag(D) <- 1 - 3 * alpha       # Example 2.7
  expect_equal(stationary(D), rep(0.25, 4))
  set.seed(1)
  Q <- matrix(runif(25), 5); Q <- Q / rowSums(Q)
  p <- stationary(Q)
  expect_equal(drop(p %*% Q), p)
  expect_equal(sum(p), 1)
  expect_error(stationary(diag(2)), "not unique")
  expect_equal(stationary(rbind(c(1, 0), c(0.5, 0.5))), c(1, 0))      # absorbing state
})

test_that("markov_chain moves only where P allows and has the right long-run fractions", {
  cycle <- rbind(c(0, 1, 0), c(0, 0, 1), c(1, 0, 0))
  expect_equal(markov_chain(7, cycle, init = 2), c(2, 3, 1, 2, 3, 1, 2))
  P <- rbind(c(0.8, 0.2), c(0.4, 0.6))
  set.seed(1)
  x <- markov_chain(20000, P)
  expect_equal(mean(x == 1), 2 / 3, tolerance = 0.03)
  expect_equal(markov_chain(1, P, init = 2), 2L)
  expect_error(markov_chain(10, P, init = 3), "init")
  expect_error(markov_chain(10, P[, 2:1] + 0.1), "probability")
  expect_error(markov_chain(10, P[1, , drop = FALSE]), "square")
})
