test_that("time_exprs ranks a slow and a fast expression", {
  x <- runif(2e4)
  tab <- time_exprs(loop = {
    s <- 0
    for (xi in x) s <- s + xi^2
  }, sum(x), times = 3)
  expect_s3_class(tab, "data.frame")
  expect_equal(tab$expr, c("loop", "sum(x)"))
  expect_true(all(tab$median > 0))
  expect_equal(min(tab$relative), 1)
  expect_gt(tab$relative[1], tab$relative[2])
  expect_error(time_exprs(), "at least one")
  expect_error(time_exprs(1, times = 0), "times")
})

test_that("time_exprs sees the variables of the caller", {
  f <- function(z) time_exprs(mean(z), times = 2)
  expect_equal(nrow(f(1:10)), 1)
})

test_that("sim_replicate is reproducible and keeps the user's generator", {
  f <- function(n) mean(rexp(n))
  set.seed(1); a0 <- runif(1); b0 <- runif(1)
  set.seed(1)
  a1 <- runif(1)
  r1 <- sim_replicate(20, f, seed = 5, n = 10)
  b1 <- runif(1)
  expect_equal(c(a0, b0), c(a1, b1))
  expect_identical(r1, sim_replicate(20, f, seed = 5, n = 10))
  expect_false(identical(r1, sim_replicate(20, f, seed = 6, n = 10)))
  expect_length(unique(r1), 20)
  # the first replicates do not depend on R
  expect_identical(r1[1:5], sim_replicate(5, f, seed = 5, n = 10))
  expect_equal(RNGkind()[1], "Mersenne-Twister")
  expect_equal(dim(sim_replicate(4, function() rnorm(3), seed = 1)), c(3L, 4L))
  expect_error(sim_replicate(0, f, seed = 1), "R")
  expect_error(sim_replicate(5, f, seed = "a"), "seed")
})

test_that("two cores give the same numbers as one", {
  skip_on_cran()
  f <- function(x) median(sample(x, replace = TRUE))
  one <- sim_replicate(50, f, seed = 4750, cores = 1, x = rivers)
  two <- sim_replicate(50, f, seed = 4750, cores = 2, x = rivers)
  expect_identical(one, two)
  expect_equal(sd(one), 26, tolerance = 0.6)
})

test_that("very fast expressions get a positive time", {
  tab <- time_exprs(loop = for (i in 1:1000) i^2, vector = (1:1000)^2, times = 5)
  expect_true(all(is.finite(tab$relative)))
  expect_gt(tab$median[2], 1e-8)
  expect_gt(tab$relative[1], 1)
})
