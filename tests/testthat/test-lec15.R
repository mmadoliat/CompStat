test_that("mc_power gives the Type I error rate under the null hypothesis", {
  z_p <- function(x) pnorm(mean(x) * sqrt(length(x)), lower.tail = FALSE)
  set.seed(1)
  r <- mc_power(z_p, function() rnorm(20), m = 5000)
  expect_lt(abs(r$power - .05), 4 * r$se)
})

test_that("mc_power agrees with the exact power of the t test", {
  p_t <- function(x) t.test(x, mu = 500, alternative = "greater")$p.value
  set.seed(2)
  r <- mc_power(p_t, function() rnorm(20, 560, 100), m = 1500)
  exact <- 1 - pt(qt(.95, 19), 19, ncp = 0.6 * sqrt(20))
  expect_lt(abs(r$power - exact), 4 * r$se)
  expect_equal(r$se, sqrt(r$power * (1 - r$power) / 1500))
})

test_that("mc_power accepts two-sample data in a list", {
  set.seed(3)
  r <- mc_power(function(d) var.test(d$x, d$y)$p.value,
                function() list(x = rnorm(20), y = rnorm(20, sd = 4)), m = 200)
  expect_gt(r$power, .95)
})

test_that("count_five counts the extreme points after centering", {
  x <- c(-1, 0, 1, 0, 0, 0)
  y <- c(-5, 5, -4, 4, -3, 3)
  r <- count_five(x + 100, y - 7)
  expect_equal(r$counts, c(x = 0, y = 6))
  expect_true(r$reject)
  expect_false(count_five(x, x)$reject)
  expect_equal(count_five(y, x)$counts, c(x = 6, y = 0))
})

test_that("the level of count_five is near 0.055 for n = 20", {
  set.seed(4)
  rate <- mean(replicate(4000, count_five(rnorm(20), rnorm(20))$reject))
  expect_lt(abs(rate - .055), .016)
  expect_warning(count_five(rnorm(20), rnorm(30)), "unequal")
})

test_that("wrong input gives clear errors", {
  expect_error(mc_power(function(x) 2, function() 1, m = 3), "p-value")
  expect_error(mc_power(function(x) .5, function() 1, m = 3, alpha = 5), "alpha")
  expect_error(count_five("a", 1:3), "numeric")
  expect_error(count_five(1, 2), "at least two")
})
