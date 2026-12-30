test_that("andrews_curve follows the definition", {
  t <- seq(-pi, pi, length.out = 7)
  x <- c(1, 2, 3, 4, 5)
  f <- 1 / sqrt(2) + 2 * sin(t) + 3 * cos(t) + 4 * sin(2 * t) + 5 * cos(2 * t)
  expect_equal(andrews_curve(x, t), f)
  X <- rbind(x, 2 * x)
  expect_equal(unname(andrews_curve(X, t)), cbind(f, 2 * f), ignore_attr = TRUE)
  expect_equal(andrews_curve(3, 0), 3 / sqrt(2))
  expect_error(andrews_curve("a", 0), "numeric")
})

test_that("Andrews curves preserve distances: integral of the squared difference is pi d^2", {
  a <- c(1, -2, 0.5, 3); b <- c(0, 1, 2, -1)
  g <- function(t) (andrews_curve(a, t) - andrews_curve(b, t))^2
  expect_equal(integrate(g, -pi, pi)$value, pi * sum((a - b)^2), tolerance = 1e-6)
})

test_that("plot_andrews draws and returns the curves", {
  pdf(NULL); on.exit(dev.off())
  z <- plot_andrews(iris[, 1:4], iris$Species)
  expect_equal(dim(z), c(201L, 150L))
  expect_error(plot_andrews(iris[, 1:4], 1:3), "one label per row")
})

test_that("pca_svd agrees with prcomp up to sign", {
  for (sc in c(TRUE, FALSE)) {
    p <- pca_svd(USArrests, scale = sc)
    r <- prcomp(USArrests, scale. = sc)
    expect_equal(p$sdev, r$sdev)
    expect_equal(abs(p$loadings), abs(r$rotation))
    expect_equal(abs(p$scores), abs(r$x))
    expect_equal(sum(p$prop_var), 1)
  }
  expect_equal(crossprod(p$loadings), diag(4), ignore_attr = TRUE)
  expect_error(pca_svd(cbind(1, 1:5)), "constant")
})
