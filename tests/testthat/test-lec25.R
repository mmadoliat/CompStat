test_that("em_normal_mix reproduces the Old Faithful example of the lecture", {
  skip_if_not_installed("MASS")
  w <- MASS::geyser$waiting
  fit <- em_normal_mix(w, 2, start = list(p = c(.3, .7), mean = c(55, 80), sd = c(4, 7)))
  expect_equal(fit$p[1], 0.308, tolerance = 1e-2)
  expect_equal(fit$mean, c(54.203, 80.360), tolerance = 1e-4)
  expect_equal(fit$sd, c(4.952, 7.508), tolerance = 1e-3)
  expect_true(all(diff(fit$loglik) > -1e-8))
  expect_equal(rowSums(fit$posterior), rep(1, length(w)))
  ll <- sum(log(fit$p[1] * dnorm(w, fit$mean[1], fit$sd[1]) + fit$p[2] * dnorm(w, fit$mean[2], fit$sd[2])))
  expect_equal(tail(fit$loglik, 1), ll)
})

test_that("random starts and one component work", {
  set.seed(1)
  x <- c(rnorm(100, 0), rnorm(200, 6, 2))
  a <- em_normal_mix(x, 2)
  expect_lt(a$mean[1], a$mean[2])
  expect_equal(a$p[1], 1 / 3, tolerance = 0.2)
  one <- em_normal_mix(x, 1)
  expect_equal(one$mean, mean(x))
  expect_equal(one$sd, sqrt(mean((x - mean(x))^2)))
  expect_lt(a$bic, one$bic)
})

test_that("the lower limit prevents a collapse, and far points give no NaN", {
  set.seed(2)
  x <- c(rep(5, 10), rnorm(50))
  fit <- em_normal_mix(x, 2, sd_min = 0.1)
  expect_true(all(fit$sd >= 0.1))
  expect_true(all(is.finite(fit$loglik)))
  far <- em_normal_mix(c(rnorm(30), 1e4), 2,
                       start = list(p = c(.5, .5), mean = c(0, 1), sd = c(1, 1)))
  expect_false(anyNA(far$posterior))
  expect_error(em_normal_mix(c(1, 1, 1), 2), "different")
  expect_error(em_normal_mix(x, 2, start = list(p = 1)), "start")
})

test_that("em_linkage gives the MLE and climbs", {
  y <- c(125, 18, 20, 34)
  fit <- em_linkage(y, theta0 = 4 * 34 / 197)
  score <- function(t) y[1] / (2 + t) - (y[2] + y[3]) / (1 - t) + y[4] / t
  expect_equal(fit$theta, uniroot(score, c(.01, .99), tol = 1e-12)$root, tolerance = 1e-8)
  expect_equal(fit$trace$theta[2:4], c(0.63488, 0.62789, 0.62696), tolerance = 1e-4)
  expect_true(all(diff(fit$trace$loglik) > -1e-10))
  expect_equal(fit$se, 0.05147, tolerance = 1e-3)
  expect_equal(em_linkage(y, 0.05)$theta, fit$theta, tolerance = 1e-8)
  expect_equal(em_linkage(c(10, 0, 0, 5), 0.5)$theta, 1)
  expect_error(em_linkage(1:3), "four")
  expect_error(em_linkage(y, 1), "between")
})
