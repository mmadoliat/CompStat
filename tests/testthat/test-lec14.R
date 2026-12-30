test_that("mc_mse agrees with the exact MSE of the sample mean", {
  set.seed(1)
  r <- mc_mse(mean, function() rnorm(20, mean = 3), theta = 3, m = 5000)
  expect_lt(abs(r$mse - 1 / 20), 4 * r$se)
  expect_equal(r$se, (1 / 20) * sqrt(2 / 5000), tolerance = 0.1)   # chi-square argument
  expect_lt(abs(r$bias), 4 * sqrt(1 / 20 / 5000))
})

test_that("mc_mse uses the standard error of the squared errors", {
  values <- c(9, 12, 10, 8, 13); k <- 0
  gen <- function() { k <<- k + 1; values[k] }
  r <- mc_mse(identity, gen, theta = 10, m = 5)
  expect_equal(r$bias, 0.4)
  expect_equal(r$mse, 3.6)
  expect_equal(r$se, sd(c(1, 4, 0, 4, 9)) / sqrt(5))
})

test_that("mc_coverage reproduces the variance interval of the lecture", {
  upper <- function(x) c(0, 19 * var(x) / qchisq(.05, 19))
  set.seed(2)
  ok <- mc_coverage(upper, function() rnorm(20, 0, 2), theta = 4, m = 4000)
  bad <- mc_coverage(upper, function() rchisq(20, 2), theta = 4, m = 4000)
  expect_lt(abs(ok$coverage - .95), 4 * ok$se)
  expect_lt(bad$coverage, .82)
  expect_equal(ok$se, sqrt(ok$coverage * (1 - ok$coverage) / 4000))
})

test_that("mc_coverage agrees with the exact dice answer", {
  wald <- function(x) { p <- mean(x); p + c(-1, 1) * 1.96 * sqrt(p * (1 - p) / 10) }
  set.seed(3)
  r <- mc_coverage(wald, function() rbinom(10, 1, 1 / 6), theta = 1 / 6, m = 4000)
  expect_lt(abs(r$coverage - sum(dbinom(1:4, 10, 1 / 6))), 4 * r$se)
})

test_that("wrong input gives clear errors", {
  expect_error(mc_mse("mean", function() rnorm(5), 0), "function")
  expect_error(mc_mse(range, function() rnorm(5), 0, m = 5), "single number")
  expect_error(mc_mse(mean, function() rnorm(5), 0, m = 1), "at least 2")
  expect_error(mc_mse(mean, function() rnorm(5), c(0, 1), m = 5), "theta")
  expect_error(mc_coverage(mean, function() rnorm(5), 0, m = 5), "two numbers")
})
