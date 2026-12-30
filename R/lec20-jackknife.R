# Lecture 20: the jackknife and resampling applications --------------------------

# number of observations, and a subset of them, for vectors and for rows
jack_size <- function(x) if (is.null(dim(x))) length(x) else nrow(x)
jack_take <- function(x, i) if (is.null(dim(x))) x[i] else x[i, , drop = FALSE]

jack_statistic <- function(statistic, x) {
  value <- statistic(x)
  if (!is.numeric(value) || length(value) != 1L) {
    stop("`statistic` must return a single number.", call. = FALSE)
  }
  value
}

#' Jackknife estimates of bias and standard error
#'
#' Leaves out one observation at a time and recomputes the statistic. There is no
#' randomness in the result.
#'
#' @param x A vector, or a matrix or data frame whose rows are the observations.
#' @param statistic A function of the data that returns one number. It should be
#'   smooth: the jackknife standard error fails for the median.
#' @return A list with `estimate`, `bias`, `se`, the leave-one-out `replicates`,
#'   and the `pseudovalues`. The bias-corrected estimate is `estimate - bias`,
#'   which is also the mean of the pseudovalues.
#' @examples
#' waiting <- c(2, 6, 6, 10, 26)
#' plug_in_var <- function(x) mean((x - mean(x))^2)
#' j <- jackknife(waiting, plug_in_var)
#' j$estimate - j$bias     # the same as var(waiting)
#' @export
jackknife <- function(x, statistic) {
  check_function(statistic)
  n <- jack_size(x)
  if (n < 2) stop("`x` needs at least two observations.", call. = FALSE)
  estimate <- jack_statistic(statistic, x)
  replicates <- numeric(n)
  for (i in seq_len(n)) replicates[i] <- jack_statistic(statistic, jack_take(x, -i))
  center <- mean(replicates)
  list(estimate = estimate,
       bias = (n - 1) * (center - estimate),
       se = sqrt((n - 1) / n * sum((replicates - center)^2)),
       replicates = replicates,
       pseudovalues = n * estimate - (n - 1) * replicates)
}

#' Jackknife-after-bootstrap
#'
#' Estimates the standard error of a bootstrap standard error. For every
#' observation, only the bootstrap samples that do not contain it are used, so no
#' second level of resampling is needed.
#'
#' @inheritParams jackknife
#' @param B Number of bootstrap samples.
#' @return A list with the bootstrap standard error `se` and its jackknife
#'   standard error `se_jack`.
#' @examples
#' set.seed(1)
#' jack_after_boot(rexp(15), mean, B = 1000)
#' @export
jack_after_boot <- function(x, statistic, B = 2000) {
  check_function(statistic)
  check_count(B)
  n <- jack_size(x)
  if (n < 2) stop("`x` needs at least two observations.", call. = FALSE)
  replicates <- numeric(B)
  missing_obs <- matrix(TRUE, B, n)            # is observation i missing in sample b?
  for (b in seq_len(B)) {
    i <- sample.int(n, replace = TRUE)
    missing_obs[b, i] <- FALSE
    replicates[b] <- jack_statistic(statistic, jack_take(x, i))
  }
  if (any(colSums(missing_obs) < 2)) {
    stop("Too few bootstrap samples without some observation. Increase `B`.", call. = FALSE)
  }
  se_i <- vapply(seq_len(n), function(i) stats::sd(replicates[missing_obs[, i]]), numeric(1))
  list(se = stats::sd(replicates),
       se_jack = sqrt((n - 1) / n * sum((se_i - mean(se_i))^2)))
}

#' Bootstrap a linear regression
#'
#' Resamples the rows of the data (`"cases"`) or the centered modified residuals
#' of the fitted model (`"residuals"`), and refits the model each time.
#'
#' @param formula A model formula for [stats::lm()].
#' @param data A data frame. Rows with missing values in the model variables are
#'   removed.
#' @param method `"cases"` works also if the model is not exactly right or the
#'   variance is not constant. `"residuals"` treats the predictors as fixed and
#'   assumes a correct model with constant variance.
#' @param B Number of bootstrap samples.
#' @return A list with the least squares `estimate`, the bootstrap `se` and `bias`
#'   of every coefficient, and the `B` by `p` matrix `replicates`.
#' @examples
#' set.seed(1)
#' b <- boot_lm(dist ~ speed, cars, method = "cases", B = 200)
#' rbind(estimate = b$estimate, se = b$se)
#' @export
boot_lm <- function(formula, data, method = c("cases", "residuals"), B = 1000) {
  method <- match.arg(method)
  check_count(B)
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  fit <- stats::lm(formula, data = data)
  X <- stats::model.matrix(fit)
  y <- stats::model.response(stats::model.frame(fit))
  if (anyNA(stats::coef(fit))) stop("The predictors are linearly dependent.", call. = FALSE)
  n <- nrow(X)
  h <- stats::hatvalues(fit)
  if (method == "residuals") {
    if (any(h > 1 - 1e-8)) stop("An observation has leverage 1.", call. = FALSE)
    r <- stats::residuals(fit) / sqrt(1 - h)       # modified residuals
    r <- r - mean(r)
    fitted <- stats::fitted(fit)
  }
  replicates <- matrix(NA_real_, B, ncol(X), dimnames = list(NULL, colnames(X)))
  for (b in seq_len(B)) {
    i <- sample.int(n, replace = TRUE)
    replicates[b, ] <- if (method == "cases") {
      stats::lm.fit(X[i, , drop = FALSE], y[i])$coefficients
    } else {
      stats::lm.fit(X, fitted + r[i])$coefficients
    }
  }
  estimate <- stats::coef(fit)
  list(estimate = estimate, se = apply(replicates, 2, stats::sd, na.rm = TRUE),
       bias = colMeans(replicates, na.rm = TRUE) - estimate, replicates = replicates)
}
