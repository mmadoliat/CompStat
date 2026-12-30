g <- function(x) exp(-x - log(1 + x^2)) * (x > 0) * (x < 1)
truth <- integrate(function(x) exp(-x) / (1 + x^2), 0, 1)$value

test_that("importance sampling finds a rare event", {
  tail4 <- function(x) dnorm(x) * (x > 4)
  set.seed(1)
  fit <- mc_importance(tail4, function(m) 4 + rexp(m, 4), function(x) dexp(x - 4, 4))
  expect_lt(abs(fit$estimate - pnorm(-4)), 4 * fit$se)
  expect_lt(fit$se / fit$estimate, 0.002)
})

test_that("the perfect importance function has standard error 0", {
  set.seed(2)
  fit <- mc_importance(function(x) 5 * exp(-2 * x), function(m) rexp(m, 2), function(x) dexp(x, 2), m = 20)
  expect_equal(fit$estimate, 2.5)
  expect_equal(fit$se, 0)
})

test_that("f3 is better than f0 in Example 6.11", {
  q3 <- function(m) -log(1 - runif(m) * (1 - exp(-1)))
  set.seed(3)
  f3 <- mc_importance(g, q3, function(x) exp(-x) / (1 - exp(-1)))
  f0 <- mc_importance(g, runif, dunif)
  expect_lt(abs(f3$estimate - truth), 4 * f3$se)
  expect_equal(f0$se, sqrt(0.060031 / 1e4), tolerance = 0.03)
  expect_equal(f3$se, sqrt(0.0093792 / 1e4), tolerance = 0.03)
})

test_that("stratified sampling has the theoretical variance", {
  set.seed(4)
  fit <- mc_stratified(g, 0, 1, m = 10000, k = 10)
  expect_lt(abs(fit$estimate - truth), 4 * fit$se)
  expect_equal(fit$se, sqrt(0.00060382 / 1e4), tolerance = 0.03)
  est <- replicate(500, mc_stratified(g, 0, 1, m = 40, k = 4)$estimate)
  expect_equal(sd(est), sqrt(0.0037792 / 40), tolerance = 0.15)
})

test_that("one stratum is simple Monte Carlo, also on a general interval", {
  set.seed(5); one <- mc_stratified(sin, 1, 3, m = 200, k = 1)
  set.seed(5); simple <- mc_integrate(sin, 1, 3, m = 200)
  expect_equal(one$estimate, simple$estimate)
  expect_equal(one$se, simple$se)
  set.seed(6); fit <- mc_stratified(sin, 1, 3, m = 1000, k = 20)
  expect_lt(abs(fit$estimate - (cos(1) - cos(3))), 4 * fit$se)
})

test_that("bad arguments are rejected", {
  expect_error(mc_stratified(g, 0, 1, m = 100, k = 7), "multiple")
  expect_error(mc_stratified(g, 0, 1, m = 10, k = 10), "two points")
  expect_error(mc_importance(g, function(m) runif(5), dunif), "m numbers")
  expect_error(mc_importance(g, function(m) rep(2, m), dunif), "positive")
})
