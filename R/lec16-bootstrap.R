# Lecture 16: the bootstrap ------------------------------------------------------

# rows of a matrix or data frame, elements of a vector
n_obs <- function(x) if (is.null(dim(x))) length(x) else nrow(x)
take <- function(x, i) if (is.null(dim(x))) x[i] else x[i, , drop = FALSE]

#' Bootstrap estimates of standard error and bias
#'
#' Resamples the observations with replacement and recomputes the statistic.
#'
#' @param x A vector, or a matrix or data frame whose rows are the observations.
#' @param statistic A function of the (resampled) data that returns one number.
#' @param B Number of bootstrap replicates.
#' @return A list with `estimate`, `se`, `bias`, and the vector `replicates`.
#' @examples
#' set.seed(1)
#' boot_se(c(5, 8, 10, 14, 20, 45), median, B = 500)[1:3]
#' @export
boot_se <- function(x, statistic, B = 1000) {
  check_function(statistic)
  check_count(B)
  n <- n_obs(x)
  if (n < 2) stop("`x` needs at least two observations.", call. = FALSE)
  estimate <- statistic(x)
  if (!is.numeric(estimate) || length(estimate) != 1L) {
    stop("`statistic` must return a single number.", call. = FALSE)
  }
  replicates <- numeric(B)
  for (b in seq_len(B)) {
    replicates[b] <- statistic(take(x, sample.int(n, replace = TRUE)))
  }
  list(estimate = estimate, se = stats::sd(replicates),
       bias = mean(replicates) - estimate, replicates = replicates)
}

#' Bootstrap confidence intervals
#'
#' Normal, basic, percentile, and BCa intervals computed from the same bootstrap
#' replicates.
#'
#' @inheritParams boot_se
#' @param level Confidence level.
#' @param type One or more of `"normal"`, `"basic"`, `"percentile"`, `"bca"`.
#' @return A matrix with one row per interval type and columns `lower`, `upper`.
#' @examples
#' set.seed(1)
#' x <- rexp(20)
#' boot_ci(x, mean, B = 1000)
#' @export
boot_ci <- function(x, statistic, B = 2000, level = 0.95,
                    type = c("normal", "basic", "percentile", "bca")) {
  type <- match.arg(type, several.ok = TRUE)
  check_prob(level)
  b <- boot_se(x, statistic, B)
  alpha <- c((1 - level) / 2, (1 + level) / 2)
  q <- stats::quantile(b$replicates, alpha, names = FALSE)
  bca <- function() {
    z0 <- stats::qnorm(mean(b$replicates < b$estimate))
    if (!is.finite(z0)) stop("BCa is not defined: all replicates are on one side.", call. = FALSE)
    n <- n_obs(x)
    jack <- vapply(seq_len(n), function(i) statistic(take(x, -i)), numeric(1))
    d <- mean(jack) - jack
    a <- if (all(d == 0)) 0 else sum(d^3) / (6 * sum(d^2)^1.5)
    z <- z0 + stats::qnorm(alpha)
    stats::quantile(b$replicates, stats::pnorm(z0 + z / (1 - a * z)), names = FALSE)
  }
  out <- t(vapply(type, function(k) switch(k,
    normal     = b$estimate + stats::qnorm(alpha) * b$se,
    basic      = 2 * b$estimate - rev(q),
    percentile = q,
    bca        = bca()), numeric(2)))
  colnames(out) <- c("lower", "upper")
  out
}

#' Leave-one-out cross-validation for a linear model
#'
#' Predicts every observation from the model that was fitted without it.
#'
#' @param formula A model formula for [stats::lm()]. The left-hand side may be a
#'   transformation of the response, e.g. `log(y) ~ x`.
#' @param data A data frame.
#' @param back Function that transforms predictions back to the scale of the
#'   response, e.g. `exp` when the left-hand side is `log(y)`.
#' @return The mean squared prediction error on the scale of the response.
#' @examples
#' loocv(dist ~ speed, cars)
#' loocv(log(dist) ~ speed, cars, back = exp)
#' @export
loocv <- function(formula, data, back = identity) {
  check_function(back)
  response <- all.vars(formula)[1]
  if (!response %in% names(data)) stop("The response must be a column of `data`.", call. = FALSE)
  e <- vapply(seq_len(nrow(data)), function(k) {
    fit <- stats::lm(formula, data = data[-k, , drop = FALSE])
    data[[response]][k] - back(stats::predict(fit, data[k, , drop = FALSE]))
  }, numeric(1))
  mean(e^2)
}
