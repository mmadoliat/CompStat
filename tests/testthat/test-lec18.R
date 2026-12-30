X <- mtcars[, c("wt", "qsec")]

test_that("knnreg builds a valid object and rejects bad input", {
  fit <- knnreg(X, mtcars$mpg, k = 5)
  expect_s3_class(fit, "knnreg")
  expect_named(fit, c("x", "y", "k", "center", "scale"))
  expect_error(knnreg(X, mtcars$mpg, k = 100), "between 1 and n")
  expect_error(knnreg(X, mtcars$mpg[-1]), "same number")
  expect_error(knnreg(X, mtcars$mpg, k = 0), "positive whole number")
  expect_error(knnreg(cbind(X, one = 1), mtcars$mpg), "standard deviation")
})

test_that("extreme values of k give known predictions", {
  one <- knnreg(X, mtcars$mpg, k = 1)
  expect_equal(predict(one), mtcars$mpg)
  all <- knnreg(X, mtcars$mpg, k = 32)
  expect_equal(predict(all, data.frame(wt = 3, qsec = 18)), mean(mtcars$mpg))
  expect_equal(predict(one, k = 32), rep(mean(mtcars$mpg), 32))
})

test_that("predict agrees with a direct computation and matches columns by name", {
  fit <- knnreg(X, mtcars$mpg, k = 3)
  new <- data.frame(wt = 2.5, qsec = 19)
  d <- ((X$wt - 2.5) / sd(X$wt))^2 + ((X$qsec - 19) / sd(X$qsec))^2
  expect_equal(predict(fit, new), mean(mtcars$mpg[order(d)[1:3]]))
  expect_equal(predict(fit, new[, 2:1]), predict(fit, new))
  expect_error(predict(fit, data.frame(wt = 2.5)), "qsec")
  expect_error(predict(fit, new, k = 33), "between 1 and n")
})

test_that("print, summary and plot do their job", {
  fit <- knnreg(X, mtcars$mpg, k = 5)
  expect_output(print(fit), "k = 5")
  s <- summary(fit)
  expect_s3_class(s, "summary.knnreg")
  expect_equal(s$rmse, sqrt(mean((mtcars$mpg - predict(fit))^2)))
  expect_output(print(s), "RMSE")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(fit, main = "test"), fit)
})
