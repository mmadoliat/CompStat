test_that("boot_se agrees with the exact bootstrap standard error of a mean", {
  x <- c(5, 8, 10, 14, 20, 45)
  exact <- sqrt(mean((x - mean(x))^2) / 6)
  set.seed(1)
  b <- boot_se(x, mean, B = 5000)
  expect_equal(b$estimate, mean(x))
  expect_equal(b$se, exact, tolerance = 0.05)
  expect_length(b$replicates, 5000)
})

test_that("rows stay together for matrices and data frames", {
  d <- data.frame(a = 1:10, b = 2 * (1:10))
  set.seed(1)
  expect_equal(boot_se(d, function(z) cor(z$a, z$b), B = 50)$se, 0)
})

test_that("intervals have the definitions from the lecture", {
  x <- c(5, 8, 10, 14, 20, 45)
  set.seed(1); ci <- boot_ci(x, mean, B = 2000)
  set.seed(1); b <- boot_se(x, mean, B = 2000)
  q <- quantile(b$replicates, c(.025, .975), names = FALSE)
  expect_equal(unname(ci["percentile", ]), q)
  expect_equal(unname(ci["basic", ]), 2 * mean(x) - rev(q))
  expect_equal(unname(ci["normal", ]), mean(x) + c(-1, 1) * qnorm(.975) * b$se)
  expect_true(all(ci[, "lower"] < ci[, "upper"]))
})

test_that("BCa is close to boot::boot.ci", {
  skip_if_not_installed("boot")
  law <- cbind(c(576, 635, 558, 578, 666, 580, 555, 661, 651, 605, 653, 575, 545, 572, 594),
               c(3.39, 3.30, 2.81, 3.03, 3.44, 3.07, 3.00, 3.43, 3.36, 3.13, 3.12, 2.74, 2.76, 2.88, 2.96))
  r <- function(d) cor(d[, 1], d[, 2])
  set.seed(2); mine <- boot_ci(law, r, B = 5000, type = "bca")
  set.seed(3); ref <- boot::boot.ci(boot::boot(law, function(d, i) r(d[i, ]), 5000), type = "bca")$bca[4:5]
  expect_equal(unname(mine[1, ]), ref, tolerance = 0.06)
})

test_that("loocv matches the leverage shortcut", {
  fit <- lm(dist ~ speed, cars)
  expect_equal(loocv(dist ~ speed, cars), mean((resid(fit) / (1 - hatvalues(fit)))^2))
  expect_error(boot_se(1:5, "mean"), "function")
  expect_error(boot_se(1, mean), "at least two")
})
