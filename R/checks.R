# Small internal input checks used by every lecture file -----------------------

check_numeric <- function(x, name = deparse(substitute(x))) {
  if (!is.numeric(x) || anyNA(x)) {
    stop("`", name, "` must be numeric without missing values.", call. = FALSE)
  }
  invisible(x)
}

check_count <- function(n, name = deparse(substitute(n))) {
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != round(n)) {
    stop("`", name, "` must be a single positive whole number.", call. = FALSE)
  }
  invisible(n)
}

check_prob <- function(p, name = deparse(substitute(p))) {
  if (!is.numeric(p) || length(p) != 1L || is.na(p) || p <= 0 || p >= 1) {
    stop("`", name, "` must be a single number between 0 and 1.", call. = FALSE)
  }
  invisible(p)
}

check_matrix <- function(X, name = deparse(substitute(X))) {
  if (!is.matrix(X) || !is.numeric(X) || anyNA(X)) {
    stop("`", name, "` must be a numeric matrix without missing values.", call. = FALSE)
  }
  invisible(X)
}

check_function <- function(f, name = deparse(substitute(f))) {
  if (!is.function(f)) stop("`", name, "` must be a function.", call. = FALSE)
  invisible(f)
}
