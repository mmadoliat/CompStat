test_that("ols agrees with lm", {
  X <- as.matrix(mtcars[, c("wt", "hp", "qsec")])
  fit <- ols(X, mtcars$mpg)
  ref <- lm(mpg ~ wt + hp + qsec, mtcars)
  expect_equal(unname(fit$coefficients), unname(summary(ref)$coefficients))
  expect_equal(rownames(fit$coefficients), names(coef(ref)))
  expect_equal(fit$sigma, summary(ref)$sigma)
  expect_equal(fit$r2, summary(ref)$r.squared)
  expect_equal(fit$fitted, unname(fitted(ref)))
  expect_equal(sum(fit$residuals), 0)
})

test_that("ols solves the activity of Lecture 4", {
  fit <- ols(0:4, c(3, 5, 4, 8, 10))
  expect_equal(unname(fit$coefficients[, "estimate"]), c(2.6, 1.7))
  expect_equal(sum(fit$residuals^2), 5.1)
})

test_that("ols reports problems", {
  expect_error(ols(cbind(1:10, 2 * (1:10)), rnorm(10)), "dependent")
  expect_error(ols(1:3, 1:4), "one value per row")
  expect_error(ols(matrix("a", 3, 1), 1:3), "numeric")
})

test_that("vif is 1 / (1 - R^2)", {
  X <- as.matrix(mtcars[, c("cyl", "disp", "wt")])
  r2 <- summary(lm(disp ~ cyl + wt, mtcars))$r.squared
  expect_equal(vif(X)[["disp"]], 1 / (1 - r2))
  expect_named(vif(X), colnames(X))
  expect_equal(vif(cbind(a = c(-1, -1, 1, 1), b = c(-1, 1, -1, 1))), c(a = 1, b = 1))
  expect_equal(unname(vif(cbind(1:5, 2 * (1:5)))), c(Inf, Inf))
})

test_that("knn_reg has the right limits", {
  x <- c(1, 2, 4, 7); y <- c(3, 1, 5, 9)
  expect_equal(knn_reg(x, y, x, k = 1), y)
  expect_equal(knn_reg(x, y, c(0, 10), k = 4), rep(mean(y), 2))
  expect_equal(knn_reg(x, y, 3.5, k = 2), mean(c(5, 1)))
  expect_error(knn_reg(x, y, 1, k = 5), "larger")
  expect_error(knn_reg(x, y, cbind(1, 2), k = 1), "same number of columns")
})

test_that("knn_reg agrees with FNN in two dimensions", {
  skip_if_not_installed("FNN")
  set.seed(1)
  X <- matrix(rnorm(100), 50); y <- rnorm(50); Z <- matrix(rnorm(20), 10)
  expect_equal(knn_reg(X, y, Z, k = 7), FNN::knn.reg(X, Z, y, k = 7)$pred)
})
