# Lecture 27: a neural network from scratch --------------------------------------

# activation functions; slope is the derivative written as a function of z = act(a)
nn_activation <- function(name) {
  switch(name,
    tanh     = list(act = tanh, slope = function(z) 1 - z^2),
    identity = list(act = identity, slope = function(z) 1))
}

# forward and backward pass: gradient of the mean squared error for all weights
nn_grad <- function(w, X, y, act, slope) {
  Z <- act(X %*% t(w$W1) + rep(w$b1, each = nrow(X)))
  yhat <- drop(Z %*% w$W2) + w$b2
  g <- 2 * (yhat - y) / nrow(X)
  D <- outer(g, w$W2) * slope(Z)
  list(W1 = t(D) %*% X, b1 = colSums(D), W2 = drop(t(Z) %*% g), b2 = sum(g),
       loss = mean((yhat - y)^2))
}

#' Fit a neural network with one hidden layer
#'
#' Trains the network `yhat = W2 act(W1 x + b1) + b2` by full-batch gradient descent
#' on the mean squared error. The gradient is computed by backpropagation in base R.
#'
#' @param X A numeric matrix with one row per observation. Scale the columns first.
#' @param y A numeric response vector.
#' @param hidden Number of hidden units.
#' @param step Step size of gradient descent.
#' @param epochs Number of passes through the data (here also the number of steps).
#' @param seed Seed for the random start, or `NULL` to use the current random state.
#' @param activation `"tanh"`, or `"identity"` for a network that is only a linear
#'   regression.
#' @return A list with the weights `W1` (hidden x inputs), `b1`, `W2`, `b2`, the
#'   training `loss` before each step, and the name of the `activation`.
#' @seealso [nn_predict()]
#' @examples
#' x <- seq(-3, 3, length.out = 100)
#' y <- sin(2 * x) + 0.3 * x
#' fit <- nn_fit(cbind(x), y, hidden = 8, epochs = 500)
#' plot(fit$loss, type = "l", log = "y", xlab = "epoch", ylab = "loss")
#' plot(x, y)
#' lines(x, nn_predict(fit, cbind(x)), lwd = 2)
#' @export
nn_fit <- function(X, y, hidden = 10, step = 0.1, epochs = 1000, seed = 4750,
                   activation = c("tanh", "identity")) {
  check_matrix(X)
  check_numeric(y)
  check_count(hidden)
  check_count(epochs)
  activation <- match.arg(activation)
  if (length(y) != nrow(X)) stop("`y` must have one value for every row of `X`.", call. = FALSE)
  if (!is.numeric(step) || length(step) != 1L || is.na(step) || step <= 0) {
    stop("`step` must be a single positive number.", call. = FALSE)
  }
  f <- nn_activation(activation)
  if (!is.null(seed)) set.seed(seed)
  w <- list(W1 = matrix(stats::rnorm(hidden * ncol(X)), hidden), b1 = stats::rnorm(hidden),
            W2 = stats::rnorm(hidden, sd = 1 / sqrt(hidden)), b2 = 0)
  loss <- numeric(epochs)
  for (e in seq_len(epochs)) {
    G <- nn_grad(w, X, y, f$act, f$slope)
    if (!is.finite(G$loss)) {
      stop("The loss is not finite after ", e - 1, " epochs. Use a smaller `step`, or scale `X` and `y`.",
           call. = FALSE)
    }
    loss[e] <- G$loss
    for (k in names(w)) w[[k]] <- w[[k]] - step * G[[k]]
  }
  c(w, list(loss = loss, activation = activation))
}

#' Predictions of a neural network
#'
#' The forward pass of a network fitted by [nn_fit()].
#'
#' @param fit A list returned by [nn_fit()].
#' @param X A numeric matrix with the same columns as the training data.
#' @return A numeric vector with one prediction per row of `X`.
#' @examples
#' fit <- nn_fit(scale(cars$speed), cars$dist / 10, hidden = 3, epochs = 200)
#' nn_predict(fit, scale(cars$speed)[1:5, , drop = FALSE])
#' @export
nn_predict <- function(fit, X) {
  if (!is.list(fit) || !all(c("W1", "b1", "W2", "b2", "activation") %in% names(fit))) {
    stop("`fit` must be a result of nn_fit().", call. = FALSE)
  }
  check_matrix(X)
  if (ncol(X) != ncol(fit$W1)) {
    stop("`X` must have ", ncol(fit$W1), " column(s), like the training data.", call. = FALSE)
  }
  Z <- nn_activation(fit$activation)$act(X %*% t(fit$W1) + rep(fit$b1, each = nrow(X)))
  drop(Z %*% fit$W2) + fit$b2
}
