test_that("gamma_mom matches the first two moments", {
  x <- c(0.5, 1.2, 2.7, 3.1, 0.9)
  est <- gamma_mom(x)
  expect_named(est, c("shape", "rate"))
  expect_equal(est[["shape"]] / est[["rate"]], mean(x))
  expect_equal(est[["shape"]] / est[["rate"]]^2, mean(x^2) - mean(x)^2)
  expect_error(gamma_mom(c(1, -2)), "positive")
  expect_error(gamma_mom(c(2, 2)), "equal")
})

test_that("gamma_mle solves the likelihood equations", {
  set.seed(1)
  x <- rgamma(200, shape = 3, rate = 2)
  fit <- gamma_mle(x)
  r <- fit$estimate[["shape"]]
  expect_equal(fit$convergence, 0)
  expect_equal(r / fit$estimate[["rate"]], mean(x), tolerance = 1e-4)
  expect_equal(log(r) - digamma(r), log(mean(x)) - mean(log(x)), tolerance = 1e-3)
  mom <- gamma_mom(x)
  expect_gte(fit$loglik, sum(dgamma(x, mom[["shape"]], mom[["rate"]], log = TRUE)))
  # standard errors from the exact information matrix
  lambda <- fit$estimate[["rate"]]
  info <- 200 * matrix(c(trigamma(r), -1 / lambda, -1 / lambda, r / lambda^2), 2)
  expect_equal(unname(fit$se), sqrt(diag(solve(info))), tolerance = 1e-2)
})

test_that("gamma_mle does not depend on the unit of measurement", {
  set.seed(2)
  x <- rgamma(100, shape = 0.8, rate = 1)
  a <- gamma_mle(x)
  b <- gamma_mle(1e5 * x)
  expect_equal(a$estimate[["shape"]], b$estimate[["shape"]], tolerance = 1e-4)
  expect_equal(a$estimate[["rate"]], 1e5 * b$estimate[["rate"]], tolerance = 1e-4)
})

test_that("binom_bayes has the beta posterior", {
  fit <- binom_bayes(14, 20, alpha = 2, beta = 2)
  w <- 20 / 24
  expect_equal(fit$mean, w * 14 / 20 + (1 - w) * 0.5)
  expect_equal(fit$posterior, c(alpha = 16, beta = 8))
  p2 <- integrate(function(p) p^2 * dbeta(p, 16, 8), 0, 1)$value
  expect_equal(fit$var, p2 - fit$mean^2, tolerance = 1e-6)
  expect_equal(unname(diff(pbeta(fit$interval, 16, 8))), 0.95)
  expect_equal(binom_bayes(0, 5)$mean, 1 / 7)
  expect_error(binom_bayes(6, 5), "between 0")
  expect_error(binom_bayes(1, 5, alpha = 0), "positive")
})
