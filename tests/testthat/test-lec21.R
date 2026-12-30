test_that("hist_bins follows the three rules", {
  set.seed(1); x <- rnorm(500)
  expect_equal(hist_bins(x, "sturges")$nclass, nclass.Sturges(x))
  expect_equal(hist_bins(x, "fd")$nclass, nclass.FD(x))
  s <- hist_bins(x, "scott")
  expect_equal(s$width, 3.49 * sd(x) * 500^(-1/3))
  expect_length(s$breaks, s$nclass + 1)
  expect_equal(sum(hist(x, breaks = s$breaks, plot = FALSE)$counts), 500)
  expect_error(hist_bins(rep(1, 5)), "different values")
})

test_that("kde gives the values of the class activity", {
  x <- c(2, 3, 5, 6, 10)
  expect_equal(kde(x, c(4, 6, 8), h = 2, kernel = "triangular"), c(0.10, 0.15, 0))
  expect_equal(kde(x, c(4, 6, 8), h = 4, kernel = "triangular"), c(0.125, 0.10, 0.0625))
  expect_equal(kde(c(1, 4, 6), c(3.5, 5), h = 2, kernel = "rectangular"), c(1/12, 1/6))
})

test_that("kde integrates to one for every kernel and agrees with density()", {
  x <- c(2, 3, 5, 6, 10)
  for (k in c("gaussian", "epanechnikov", "rectangular", "triangular", "biweight")) {
    g <- seq(-20, 30, by = 0.001)
    expect_equal(sum(kde(x, g, h = 1.7, kernel = k)) * 0.001, 1, tolerance = 1e-3)
  }
  d <- density(x, bw = 1.3, n = 4096)
  expect_equal(approx(d$x, d$y, xout = 4)$y, kde(x, 4, h = 1.3), tolerance = 1e-3)
  expect_error(kde(x, 4, h = -1), "positive")
})

test_that("bw_lcv is leave-one-out and picks the largest score", {
  set.seed(2); x <- rnorm(30)
  h <- c(0.2, 0.5, 1)
  direct <- sapply(h, function(b)
    sum(log(sapply(seq_along(x), function(i) kde(x[-i], x[i], h = b)))))
  fit <- bw_lcv(x, h)
  expect_equal(fit$scores$lcv, direct)
  expect_equal(fit$h, h[which.max(direct)])
  expect_true(all(is.finite(bw_lcv(c(0, 1, 100), h = 0.5)$scores$lcv)))    # no underflow
})
