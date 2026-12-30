test_that("one step of nn_fit moves the weights against the numerical gradient", {
  set.seed(1)
  X <- matrix(rnorm(30), 10, 3); y <- rnorm(10); H <- 4; step <- 0.01
  # the same random start as in nn_fit()
  set.seed(7)
  w <- list(W1 = matrix(rnorm(H * 3), H), b1 = rnorm(H), W2 = rnorm(H, sd = 1 / sqrt(H)), b2 = 0,
            activation = "tanh")
  loss <- function(w) mean((nn_predict(w, X) - y)^2)
  fit <- nn_fit(X, y, hidden = H, step = step, epochs = 1, seed = 7)
  expect_equal(fit$loss, loss(w))
  for (k in c("W1", "b1", "W2", "b2")) {
    numerical <- w[[k]]
    for (i in seq_along(w[[k]])) {
      up <- down <- w
      up[[k]][i] <- up[[k]][i] + 1e-5; down[[k]][i] <- down[[k]][i] - 1e-5
      numerical[i] <- (loss(up) - loss(down)) / 2e-5
    }
    expect_equal((w[[k]] - fit[[k]]) / step, numerical, tolerance = 1e-6, ignore_attr = TRUE)
  }
})

test_that("a linear network is the least squares fit", {
  X <- scale(as.matrix(mtcars[, c("wt", "hp")])); y <- mtcars$mpg
  fit <- nn_fit(X, y, hidden = 5, step = 0.02, epochs = 3000, activation = "identity")
  b <- c(fit$b2 + sum(fit$W2 * fit$b1), drop(fit$W2 %*% fit$W1))
  expect_equal(unname(b), unname(coef(lm(y ~ X))), tolerance = 1e-5)
  expect_equal(nn_predict(fit, X), unname(fitted(lm(y ~ X))), tolerance = 1e-5, ignore_attr = TRUE)
})

test_that("the network learns a curve and is reproducible", {
  x <- seq(-3, 3, length.out = 80); y <- sin(2 * x) + 0.3 * x
  fit <- nn_fit(cbind(x), y, hidden = 10, epochs = 1500)
  expect_lt(fit$loss[1500], 0.1 * mean(resid(lm(y ~ x))^2))
  expect_identical(fit, nn_fit(cbind(x), y, hidden = 10, epochs = 1500))
  shorter <- nn_fit(cbind(x), y, hidden = 10, epochs = 1499)
  expect_equal(mean((nn_predict(shorter, cbind(x)) - y)^2), fit$loss[1500])
})

test_that("bad input gives a clear message", {
  X <- cbind(1:5); y <- 1:5
  expect_error(nn_fit(1:5, y), "matrix")
  expect_error(nn_fit(X, 1:4), "every row")
  expect_error(nn_fit(X, y, step = -1), "positive")
  expect_error(nn_fit(1000 * X, 1000 * y, step = 1, activation = "identity"), "smaller `step`")
  expect_error(nn_predict(nn_fit(X, y, epochs = 1), cbind(1:3, 1:3)), "1 column")
  expect_error(nn_predict(list(), X), "nn_fit")
})
