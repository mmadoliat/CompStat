test_that("mc_integrate estimates Examples 6.1 and 6.2 with a correct standard error", {
  g <- function(x) exp(-x)
  set.seed(1)
  fit <- mc_integrate(g, 0, 1, m = 1e5)
  expect_lt(abs(fit$estimate - (1 - exp(-1))), 4 * fit$se)
  theory <- sqrt(((1 - exp(-2)) / 2 - (1 - exp(-1))^2) / 1e5)
  expect_equal(fit$se, theory, tolerance = 0.02)
  set.seed(1)
  fit <- mc_integrate(g, 2, 4, m = 1e5)
  expect_lt(abs(fit$estimate - (exp(-2) - exp(-4))), 4 * fit$se)
})

test_that("the result is the textbook formula and the interval has the right level", {
  set.seed(2); fit <- mc_integrate(sin, 1, 3, m = 500, level = 0.9)
  set.seed(2); x <- runif(500, 1, 3)
  expect_equal(fit$estimate, 2 * mean(sin(x)))
  expect_equal(fit$se, 2 * sd(sin(x)) / sqrt(500))
  expect_equal(fit$ci, fit$estimate + c(-1, 1) * qnorm(0.95) * fit$se)
})

test_that("mc_integrate protects against common mistakes", {
  expect_error(mc_integrate(function(x) 1, 0, 1), "one number for each")
  expect_error(mc_integrate(function(x) 1 / (x - x), 0, 1), "not finite")
  expect_error(mc_integrate(dnorm, 0, Inf), "finite")
  expect_error(mc_integrate(dnorm, 1, 0), "a < b")
  expect_error(mc_integrate("dnorm", 0, 1), "function")
  expect_silent(mc_integrate(function(x) x > 0.5, 0, 1, m = 100))
})
