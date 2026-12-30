test_that("r_inverse sends uniforms through the quantile function", {
  set.seed(1); x <- r_inverse(50, qexp, rate = 2)
  set.seed(1); u <- runif(50)
  expect_equal(x, -log(1 - u) / 2)
  set.seed(2)
  y <- r_inverse(2e4, function(u) u^(1/3))
  expect_equal(mean(y), 3 / 4, tolerance = 0.01)
  expect_gt(ks.test(y, function(q) q^3)$p.value, 0.001)
  expect_error(r_inverse(5, function(u) mean(u)), "vectorized")
  expect_error(r_inverse(5, "qexp"), "function")
})

test_that("r_discrete follows F(x[i-1]) < u <= F(x[i])", {
  p <- c(.10, .25, .20, .25, .15, .05)
  set.seed(3); x <- r_discrete(200, 1:6, p)
  set.seed(3); u <- runif(200)
  byhand <- sapply(u, function(ui) sum(ui > cumsum(p)) + 1)
  expect_equal(x, byhand)
  set.seed(4); z <- r_discrete(2e4, 1:6, p)
  expect_gt(chisq.test(tabulate(z, 6), p = p)$p.value, 0.001)
  set.seed(5)
  expect_false("b" %in% r_discrete(1000, c("a", "b", "c"), c(.5, 0, .5)))
  expect_error(r_discrete(5, 1:3, c(.5, .5)), "same length")
  expect_error(r_discrete(5, 1:2, c(.5, .6)), "sum to 1")
})

test_that("r_logarithmic has the right pmf", {
  theta <- 0.5
  set.seed(6); x <- r_logarithmic(2e4, theta)
  k <- 1:8
  p <- -1 / log(1 - theta) * theta^k / k
  obs <- c(tabulate(x, 8), sum(x > 8))
  expect_gt(chisq.test(obs, p = c(p, 1 - sum(p)))$p.value, 0.001)
  expect_true(all(x >= 1 & x == round(x)))
  expect_error(r_logarithmic(5, 1), "between 0 and 1")
})

test_that("accept_reject returns n values from the target at rate 1/c", {
  f <- function(x) 6 * x * (1 - x)
  set.seed(7); a <- accept_reject(1e4, f, runif, dunif, c = 1.5)
  expect_length(a$x, 1e4)
  expect_equal(a$rate, 1 / 1.5, tolerance = 0.03)
  expect_equal(a$rate, 1e4 / a$tried)
  expect_gt(ks.test(a$x, pbeta, 2, 2)$p.value, 0.001)
  set.seed(8); b <- accept_reject(1e4, f, runif, dunif, c = 6)
  expect_equal(b$rate, 1 / 6, tolerance = 0.05)
})

test_that("accept_reject works for a pmf and detects a wrong constant", {
  p <- c(.10, .25, .20, .25, .15, .05)
  die <- function(m) sample(1:6, m, replace = TRUE)
  set.seed(9)
  a <- accept_reject(1e4, function(y) p[y], die, function(y) rep(1 / 6, length(y)), c = 1.5)
  expect_gt(chisq.test(tabulate(a$x, 6), p = p)$p.value, 0.001)
  expect_error(accept_reject(100, function(x) 6 * x * (1 - x), runif, dunif, c = 1.2), "too small")
  expect_error(accept_reject(100, dnorm, rcauchy, dcauchy, c = 0.5), "at least 1")
})
