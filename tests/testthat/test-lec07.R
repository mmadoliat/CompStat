test_that("r_norm_mix is a mixture, not a sum", {
  p <- c(.5, .5); m <- c(20, 35); s <- c(2, 3)
  set.seed(1); x <- r_norm_mix(4e4, p, m, s)
  expect_equal(mean(x), sum(p * m), tolerance = 0.01)
  v <- sum(p * (s^2 + m^2)) - sum(p * m)^2
  expect_equal(var(x), v, tolerance = 0.03)
  Fmix <- function(q) .5 * pnorm(q, 20, 2) + .5 * pnorm(q, 35, 3)
  expect_gt(ks.test(x, Fmix)$p.value, 0.001)
  set.seed(2)
  expect_equal(sd(r_norm_mix(4e4, c(.3, .7), c(0, 0), sd = 2)), 2, tolerance = 0.03)
  expect_error(r_norm_mix(5, c(.5, .4), c(0, 1), 1), "sum to 1")
  expect_error(r_norm_mix(5, c(.5, .5), 0, 1), "one value per component")
  expect_error(r_norm_mix(5, c(.5, .5), c(0, 1), -1), "positive")
})

test_that("all three factorizations give the requested mean and covariance", {
  mu <- c(a = 10, b = 20, c = -5)
  Sigma <- matrix(c(4, 2, 1, 2, 5, -1, 1, -1, 3), 3)
  for (m in c("eigen", "svd", "chol")) {
    set.seed(3); X <- r_mvn(5e4, mu, Sigma, method = m)
    expect_equal(dim(X), c(5e4, 3))
    expect_equal(colMeans(X), mu, tolerance = 0.01)
    expect_lt(max(abs(cov(X) - Sigma)), 0.15)
  }
  set.seed(4); A <- r_mvn(10, mu, Sigma, "eigen")
  set.seed(4); B <- r_mvn(10, mu, Sigma, "svd")
  expect_equal(A, B)
})

test_that("r_mvn uses the Choleski factor row by row", {
  Sigma <- matrix(c(4, 2, 2, 5), 2)
  set.seed(5); X <- r_mvn(20, c(0, 0), Sigma, "chol")
  set.seed(5); Z <- matrix(rnorm(40), 20)
  expect_equal(X, cbind(2 * Z[, 1], Z[, 1] + 2 * Z[, 2]))
  set.seed(6); expect_equal(dim(r_mvn(7, 1, matrix(4), "eigen")), c(7L, 1L))
  expect_error(r_mvn(5, c(0, 0), matrix(c(1, 2, 2, 1), 2)), "negative eigenvalue")
  expect_error(r_mvn(5, c(0, 0), matrix(c(1, 0, .5, 1), 2)), "symmetric")
  expect_error(r_mvn(5, 0, diag(2)), "matches")
  # a singular matrix: eigen works, Choleski explains why it does not
  S1 <- matrix(1, 2, 2)
  set.seed(8); X <- r_mvn(10, c(0, 0), S1, "eigen")
  expect_equal(X[, 1], X[, 2])
  expect_error(r_mvn(5, c(0, 0), S1, "chol"), "singular")
})

test_that("r_sphere returns unit vectors without a preferred direction", {
  set.seed(7); U <- r_sphere(2e4, 3)
  expect_equal(rowSums(U^2), rep(1, 2e4))
  expect_lt(max(abs(colMeans(U))), 0.02)
  expect_equal(cov(U), diag(3) / 3, tolerance = 0.03)
  # on the ordinary sphere every coordinate is uniform on (-1, 1)
  expect_gt(ks.test(U[, 1], punif, -1, 1)$p.value, 0.001)
})
