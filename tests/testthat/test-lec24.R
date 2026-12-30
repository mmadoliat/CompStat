test_that("golden_section agrees with optimize", {
  f <- function(x) log(x + log(x)) / log(1 + x)
  g <- golden_section(function(x) -f(x), 4, 8)
  expect_equal(g$par, optimize(f, c(4, 8), maximum = TRUE, tol = 1e-8)$maximum, tolerance = 1e-5)
  expect_equal(g$iter, ceiling(log(1e-6 / 4) / log((sqrt(5) - 1) / 2)))
  len <- g$trace$b - g$trace$a
  expect_equal(len[-1] / len[-length(len)], rep((sqrt(5) - 1) / 2, g$iter), tolerance = 1e-6)
  expect_equal(nrow(g$trace), g$iter + 1)
})

test_that("golden_section stops when the tolerance is too small", {
  g <- golden_section(function(x) (x - 2)^2, 0, 5, tol = 1e-300)
  expect_equal(g$par, 2, tolerance = 1e-6)
  expect_error(golden_section(function(x) x, 2, 1), "a < b")
  expect_error(golden_section(3, 0, 1), "function")
})

test_that("Newton squares the error for the exponential rate", {
  gr <- function(l) -(1 / l - 4)
  hess <- function(l) 1 / l^2
  fit <- newton_opt(gr, hess, 0.1)
  expect_equal(fit$par, 0.25)
  e <- fit$trace[1:4, 1] - 0.25
  expect_equal(e[-1], -4 * e[-4]^2)
  expect_equal(fit$trace[2:4, 1], c(0.16, 0.2176, 0.24579), tolerance = 1e-4)
  expect_error(newton_opt(gr, hess, 0.6), "starting value")
})

test_that("Newton and gradient descent find the gamma MLE", {
  set.seed(4750)
  x <- rgamma(200, shape = 5, rate = 2)
  gr <- function(t) c(digamma(t[1]) - log(t[2]) - mean(log(x)), mean(x) - t[1] / t[2])
  hess <- function(t) matrix(c(trigamma(t[1]), -1 / t[2], -1 / t[2], t[1] / t[2]^2), 2)
  nt <- newton_opt(gr, hess, c(2, 0.5))
  gd <- grad_descent(gr, c(2, 0.5), step = 0.5)
  u <- uniroot(function(l) digamma(l * mean(x)) - mean(log(x)) - log(l), c(0.01, 100), tol = 1e-10)$root
  expect_equal(nt$par, c(u * mean(x), u), tolerance = 1e-6)
  expect_equal(gd$par, nt$par, tolerance = 1e-3)
  expect_lt(nt$iter, 10)
  expect_gt(gd$iter, 100)
  expect_equal(dim(gd$trace), c(gd$iter + 1, 2))
})

test_that("gradient descent reports problems", {
  gr <- function(b) 2 * b
  expect_error(grad_descent(gr, 1, step = 2), "smaller")
  expect_warning(grad_descent(gr, 1, step = 0.001, max_iter = 5), "No convergence")
  expect_equal(grad_descent(gr, 0)$iter, 0)
  expect_error(grad_descent(gr, 1, step = -1), "positive")
})
