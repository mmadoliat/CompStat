patch_yz <- data.frame(
  z = c(8406, 2342, 8187, 8459, 4795, 3516, 4796, 10238),
  y = c(-1200, 2601, -2705, 1982, -1290, 351, -638, -2719))
ratio <- function(d) mean(d$y) / mean(d$z)

test_that("jackknife reproduces Examples 8.6 and 8.7", {
  j <- jackknife(patch_yz, ratio)
  expect_equal(j$bias, 0.008002488, tolerance = 1e-6)
  expect_equal(j$se, 0.1055278, tolerance = 1e-6)
  expect_equal(mean(j$pseudovalues), j$estimate - j$bias)
  expect_equal(sd(j$pseudovalues) / sqrt(8), j$se)
})

test_that("the jackknife is exact for the mean and for the plug-in variance", {
  x <- c(2, 6, 6, 10, 26)
  expect_equal(jackknife(x, mean)$se, sd(x) / sqrt(5))
  expect_equal(jackknife(x, mean)$bias, 0)
  expect_equal(jackknife(x, mean)$pseudovalues, x)
  j <- jackknife(x, function(x) mean((x - mean(x))^2))
  expect_equal(j$replicates, c(68, 83, 83, 88, 8))
  expect_equal(j$estimate - j$bias, var(x))
  expect_equal(j$se, sqrt(3544))
})

test_that("the jackknife shows its failure for the median", {
  x <- c(29, 79, 41, 86, 91, 5, 50, 83, 51, 42)
  j <- jackknife(x, median)
  expect_setequal(j$replicates, c(50, 51))
  expect_equal(j$se, 1.5)
})

test_that("jack_after_boot gives values like the lecture", {
  set.seed(1)
  r <- jack_after_boot(patch_yz, ratio, B = 3000)
  expect_equal(r$se, 0.101, tolerance = 0.1)
  expect_equal(r$se_jack, 0.029, tolerance = 0.25)
  expect_error(jack_after_boot(1:10, mean, B = 2), "Increase")
})

test_that("boot_lm agrees with the least squares standard errors", {
  set.seed(2)
  d <- data.frame(x = 1:60)
  d$y <- 1 + 2 * d$x + rnorm(60)
  se_lm <- summary(lm(y ~ x, d))$coefficients[, 2]
  for (method in c("cases", "residuals")) {
    b <- boot_lm(y ~ x, d, method = method, B = 800)
    expect_equal(b$estimate, coef(lm(y ~ x, d)))
    expect_equal(b$se, se_lm, tolerance = 0.2)
    expect_equal(dim(b$replicates), c(800L, 2L))
  }
})

test_that("boot_lm treats x as fixed only when residuals are resampled", {
  set.seed(3)                                   # variance grows with x
  d <- data.frame(x = seq(0, 1, length.out = 100))
  d$y <- d$x + d$x^3 * rnorm(100, sd = 3)
  cases <- boot_lm(y ~ x, d, "cases", B = 800)$se["x"]
  resid <- boot_lm(y ~ x, d, "residuals", B = 800)$se["x"]
  expect_gt(cases, resid)
  b <- boot_lm(log(dist) ~ log(speed), cars, "residuals", B = 50)
  expect_named(b$se, c("(Intercept)", "log(speed)"))
})

test_that("wrong input gives clear errors", {
  expect_error(jackknife(1:5, "mean"), "function")
  expect_error(jackknife(1, mean), "at least two")
  expect_error(jackknife(1:5, range), "single number")
  expect_error(boot_lm(dist ~ speed, as.matrix(cars)), "data frame")
})
