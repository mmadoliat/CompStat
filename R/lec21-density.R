# Lecture 21: density estimation -------------------------------------------------

# kernels on their natural scale, as in Table 12.2 of Rizzo (2019)
kernel_fun <- function(kernel) {
  switch(kernel,
    gaussian     = function(t) stats::dnorm(t),
    epanechnikov = function(t) ifelse(abs(t) < 1, 0.75 * (1 - t^2), 0),
    rectangular  = function(t) ifelse(abs(t) < 1, 0.5, 0),
    triangular   = function(t) pmax(0, 1 - abs(t)),
    biweight     = function(t) ifelse(abs(t) < 1, 15 / 16 * (1 - t^2)^2, 0))
}

check_bandwidth <- function(h, name = deparse(substitute(h))) {
  check_numeric(h, name)
  if (length(h) < 1L || any(h <= 0)) stop("`", name, "` must be positive.", call. = FALSE)
  invisible(h)
}

#' Bins of a histogram by three classical rules
#'
#' Computes the number of classes and the bin width by the rule of Sturges, by
#' Scott's normal reference rule, or by the Freedman-Diaconis rule. Unlike
#' [graphics::hist()], the breaks are not moved to round numbers.
#'
#' @param x A numeric vector with at least two different values.
#' @param rule `"sturges"`, `"scott"` or `"fd"`.
#' @return A list with `nclass` (number of classes), `width` (the bin width of the
#'   rule), and `breaks` (`nclass + 1` equally spaced breaks that cover the data).
#' @examples
#' hist_bins(faithful$waiting, "scott")
#' x <- faithful$waiting
#' hist(x, breaks = hist_bins(x, "fd")$breaks, freq = FALSE)
#' @export
hist_bins <- function(x, rule = c("sturges", "scott", "fd")) {
  check_numeric(x)
  rule <- match.arg(rule)
  n <- length(x)
  r <- range(x)
  if (n < 2L || r[1] == r[2]) stop("`x` needs at least two different values.", call. = FALSE)
  if (rule == "sturges") {
    nclass <- ceiling(1 + log2(n))
    width <- diff(r) / nclass
  } else {
    width <- if (rule == "scott") 3.49 * stats::sd(x) * n^(-1 / 3) else 2 * stats::IQR(x) * n^(-1 / 3)
    if (width <= 0) stop("The interquartile range is 0; use another rule.", call. = FALSE)
    nclass <- ceiling(diff(r) / width)
  }
  breaks <- r[1] + width * 0:nclass
  breaks[nclass + 1] <- max(breaks[nclass + 1], r[2])     # rounding must not lose the maximum
  list(nclass = nclass, width = width, breaks = breaks)
}

#' Kernel density estimate at given points
#'
#' Evaluates \eqn{\hat f(x) = \frac{1}{nh}\sum_i K((x - x_i)/h)}{f(x) = sum_i K((x - x_i)/h) / (nh)}.
#' The bandwidth `h` is used exactly as in this formula. In [stats::density()] the
#' argument `bw` is the standard deviation of the kernel instead; the two agree
#' for the Gaussian kernel.
#'
#' @param x The observations.
#' @param at The points where the density is estimated.
#' @param h The bandwidth. The default is [stats::bw.nrd0()].
#' @param kernel The kernel \eqn{K}.
#' @return A numeric vector of density estimates, one for each element of `at`.
#' @examples
#' # five bus delays, triangular kernel
#' kde(c(2, 3, 5, 6, 10), at = c(4, 6, 8), h = 2, kernel = "triangular")
#' g <- seq(30, 110, by = 0.5)
#' plot(g, kde(faithful$waiting, g, h = 3), type = "l")
#' @export
kde <- function(x, at = x, h = stats::bw.nrd0(x),
                kernel = c("gaussian", "epanechnikov", "rectangular", "triangular", "biweight")) {
  check_numeric(x)
  check_numeric(at)
  if (length(x) < 1L) stop("`x` is empty.", call. = FALSE)
  check_bandwidth(h)
  if (length(h) != 1L) stop("`h` must be a single number.", call. = FALSE)
  K <- kernel_fun(match.arg(kernel))
  vapply(at, function(a) mean(K((a - x) / h)) / h, numeric(1))
}

#' Bandwidth by leave-one-out likelihood cross-validation
#'
#' For every bandwidth in `h`, each observation is predicted by the Gaussian
#' kernel density estimate of the other observations. The score is the sum of the
#' logarithms of these densities, and the best bandwidth has the largest score.
#'
#' @param x The observations.
#' @param h A vector of candidate bandwidths. By default, 40 values between 0.1
#'   and 1.5 times the normal reference bandwidth [stats::bw.nrd()].
#' @return A list with `h`, the best bandwidth, and `scores`, a data frame with
#'   columns `h` and `lcv`.
#' @examples
#' fit <- bw_lcv(faithful$waiting, h = seq(1, 8, by = 0.25))
#' fit$h
#' plot(lcv ~ h, data = fit$scores, type = "b")
#' @export
bw_lcv <- function(x, h = seq(0.1, 1.5, length.out = 40) * stats::bw.nrd(x)) {
  check_numeric(x)
  n <- length(x)
  if (n < 3L) stop("`x` needs at least three observations.", call. = FALSE)
  check_bandwidth(h)
  D2 <- outer(x, x, "-")^2
  lcv <- vapply(h, function(b) {
    L <- -D2 / (2 * b^2)                                   # log kernel, without constants
    diag(L) <- -Inf                                        # leave out the observation itself
    m <- apply(L, 1, max)                                  # log-sum-exp, see Lecture 22
    sum(m + log(rowSums(exp(L - m)))) - n * log((n - 1) * b * sqrt(2 * pi))
  }, numeric(1))
  list(h = h[which.max(lcv)], scores = data.frame(h = h, lcv = lcv))
}
