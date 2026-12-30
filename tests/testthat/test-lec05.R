X <- as.matrix(mtcars[, -1])
y <- mtcars$mpg
sd_n <- apply(X, 2, function(x) sqrt(mean((x - mean(x))^2)))

test_that("soft_threshold", {
  expect_equal(soft_threshold(c(-5, -1, 0.5, 3), 2), c(-3, 0, 0, 1))
  expect_equal(soft_threshold(c(24, -15, 9, -4), 10) / 10, c(1.4, -0.5, 0, 0))
  expect_error(soft_threshold(1, -1), "negative")
})

test_that("lambda = 0 is least squares for both methods", {
  ref <- coef(lm(mpg ~ ., mtcars))
  expect_equal(ridge(X, y, 0), ref)
  expect_equal(lasso_cd(X, y, 0, tol = 1e-10, max_iter = 1e5), ref, tolerance = 1e-5)
})

test_that("ridge satisfies its normal equations", {
  Xs <- scale(X, scale = sd_n)
  b <- ridge(X, y, 15)[-1] * sd_n
  expect_equal(unname(drop(crossprod(Xs) %*% b + 15 * b)), unname(drop(crossprod(Xs, y - mean(y)))))
  expect_lt(max(abs(ridge(X, y, 1e8)[-1] * sd_n)), 1e-4)
  expect_equal(unname(ridge(X, y, 1e10)[1]), mean(y), tolerance = 1e-5)
})

test_that("the lasso satisfies the optimality conditions", {
  Xs <- scale(X, scale = sd_n)
  lambda <- 40
  b <- lasso_cd(X, y, lambda, tol = 1e-10)[-1] * sd_n
  g <- 2 * drop(crossprod(Xs, y - mean(y) - Xs %*% b))
  on <- b != 0
  expect_true(any(on) && any(!on))
  expect_equal(unname(g[on]), unname(lambda * sign(b[on])), tolerance = 1e-6)
  expect_true(all(abs(g[!on]) <= lambda))
  expect_true(all(lasso_cd(X, y, 2 * max(abs(crossprod(Xs, y))) + 1e-6)[-1] == 0))
})

test_that("the lasso agrees with glmnet", {
  skip_if_not_installed("glmnet")
  g <- suppressWarnings(glmnet::glmnet(X, y, lambda = 50 / (2 * nrow(X)), thresh = 1e-14))
  expect_equal(unname(lasso_cd(X, y, 50)), as.vector(coef(g)), tolerance = 1e-5)
})

test_that("cv_lambda", {
  set.seed(1)
  cv <- cv_lambda(X, y, c(0, 1, 10, 100, 1000), "ridge", K = 8)
  expect_named(cv, c("cv", "best", "one_se"))
  expect_equal(nrow(cv$cv), 5)
  expect_true(cv$best %in% c(10, 100))
  expect_gte(cv$one_se, cv$best)
  set.seed(1); a <- cv_lambda(X, y, 40, "lasso", K = 32)      # leave-one-out, one value
  e <- vapply(1:32, function(i) y[i] - sum(c(1, X[i, ]) * lasso_cd(X[-i, ], y[-i], 40)), 1)
  expect_equal(a$cv$error, mean(e^2), tolerance = 1e-5)
  expect_error(cv_lambda(X, y, 1, K = 40), "between")
})

test_that("input checks", {
  expect_error(ridge(X, y, -1), "nonnegative")
  expect_error(ridge(cbind(X, 1), y, 1), "constant")
  expect_error(lasso_cd(X, y[-1], 1), "one value per row")
})
