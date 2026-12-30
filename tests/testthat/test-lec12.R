test_that("antithetic variables have the theoretical variance", {
  g <- function(u) 8 * u^3                    # pair mean 4 - 12 u (1 - u), variance 0.8
  set.seed(1)
  fit <- mc_antithetic(g, 0, 1, m = 1e5)
  expect_lt(abs(fit$estimate - 2), 4 * fit$se)
  expect_equal(fit$se, sqrt(0.8 / 5e4), tolerance = 0.02)
})

test_that("antithetic pairs are exact for a line and useless for a symmetric function", {
  set.seed(2)
  fit <- mc_antithetic(function(x) 3 + 2 * x, 1, 4, m = 100)
  expect_equal(fit$estimate, 24)
  expect_equal(fit$se, 0)
  h <- function(x) (x - 0.5)^2
  set.seed(3)
  ratio <- mc_antithetic(h, 0, 1, 1e5)$se / mc_integrate(h, 0, 1, 1e5)$se
  expect_equal(ratio, sqrt(2), tolerance = 0.03)
})

test_that("mc_control is the regression estimator of Example 6.9", {
  g <- function(x) exp(-x) / (1 + x^2)
  f <- function(x) exp(-0.5) / (1 + x^2)
  mu <- exp(-0.5) * pi / 4
  set.seed(510); fit <- mc_control(g, f, mu, 0, 1, m = 10000)
  set.seed(510); u <- runif(10000)
  L <- lm(y ~ fx, data.frame(y = g(u), fx = f(u)))
  expect_equal(fit$estimate, unname(sum(coef(L) * c(1, mu))))
  expect_equal(fit$se, summary(L)$sigma / 100)
  expect_lt(abs(fit$estimate - integrate(g, 0, 1)$value), 4 * fit$se)
})

test_that("a perfectly correlated control variate gives the exact answer", {
  set.seed(4)
  fit <- mc_control(function(x) 1 + 2 * x^2, function(x) x^2, mu_f = 13 / 3, a = 1, b = 3, m = 50)
  expect_equal(fit$estimate, 2 + 2 * 26 / 3)
  expect_equal(fit$se, 0)
})

test_that("bad arguments are rejected", {
  expect_error(mc_antithetic(exp, 0, 1, m = 101), "even")
  expect_error(mc_control(exp, function(x) 0 * x + 2, 2, 0, 1), "constant")
  expect_error(mc_control(exp, identity, c(0.5, 1), 0, 1), "single number")
})
