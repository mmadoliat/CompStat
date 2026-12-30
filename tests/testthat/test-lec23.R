test_that("bisection reproduces the class activity", {
  out <- bisection(function(x) 1 - (1 + x) * exp(-x) - 0.5, 0, 4, tol = 1e-6)
  expect_equal(out$iter, 22)
  expect_equal(out$trace$m[1:5], c(2, 1, 1.5, 1.75, 1.625))
  expect_equal(c(out$trace$a[6], out$trace$b[6]), c(1.625, 1.75))
  expect_lt(abs(out$root - qgamma(0.5, 2)), 1e-6)
})

test_that("bisection solves Example 13.6 and handles special cases", {
  f <- function(y, a = 0.5, n = 20) a^2 + y^2 + 2 * a * y / (n - 1) - (n - 2)
  exact <- -0.5 / 19 + sqrt(18 - 0.5^2 + (0.5 / 19)^2)
  expect_lt(abs(bisection(f, 0, 100, tol = 1e-10)$root - exact), 1e-10)
  expect_equal(bisection(function(x) 1 - x, 0, 4)$root, 1, tolerance = 1e-7)     # decreasing
  expect_lt(abs(bisection(function(x) x, 0, 1)$root), 1e-8)                      # root at an endpoint
  expect_lt(bisection(function(x) x - pi, 3, 4, tol = 1e-300)$iter, 60)          # stops at rounding
  expect_error(bisection(function(x) x^2 + 1, -1, 1), "opposite signs")
  expect_error(bisection(sin, 4, 3), "a < b")
})

test_that("trapezoid and Simpson have the right order", {
  expect_equal(trapezoid(function(x) 2 * x + 1, 0, 3, 1), 12)
  expect_equal(simpson(function(x) x^3 - x, 0, 2, 2), 2)       # exact for cubics
  expect_equal(trapezoid(dnorm, 0, 2, 4), 0.4750101, tolerance = 1e-6)
  exact <- pnorm(2) - pnorm(0)
  et <- sapply(c(16, 32), function(n) trapezoid(dnorm, 0, 2, n) - exact)
  es <- sapply(c(16, 32), function(n) simpson(dnorm, 0, 2, n) - exact)
  expect_equal(et[1] / et[2], 4, tolerance = 0.01)
  expect_equal(es[1] / es[2], 16, tolerance = 0.05)
  expect_error(simpson(dnorm, 0, 1, 3), "even")
  expect_error(trapezoid(function(x) 1, 0, 1, 4), "one value for each")
})
