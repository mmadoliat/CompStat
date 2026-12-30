# Lecture 26: programming topics ---------------------------------------------------

#' A small benchmark for R expressions
#'
#' Runs every expression many times and compares the median times. Expressions
#' that are too fast for the clock are repeated inside each run.
#'
#' Times depend on the computer and on other programs that are running. Compare
#' the column `relative`, not the seconds. The packages microbenchmark and bench
#' do the same job more precisely.
#'
#' @param ... Expressions, optionally with names, e.g. `loop = f(x), fast = g(x)`.
#' @param times Number of timed runs per expression.
#' @return A data frame with one row per expression: `expr` (name or code),
#'   `median` (seconds for one evaluation), and `relative` (1 = the fastest).
#' @examples
#' x <- runif(1e4)
#' time_exprs(loop = {s <- 0; for (xi in x) s <- s + xi}, vectorized = sum(x), times = 5)
#' @export
time_exprs <- function(..., times = 25) {
  check_count(times)
  exprs <- eval(substitute(alist(...)))
  if (length(exprs) == 0L) stop("Give at least one expression.", call. = FALSE)
  envir <- parent.frame()
  labels <- vapply(exprs, function(e) paste(deparse(e, width.cutoff = 60L), collapse = " "), "")
  if (!is.null(names(exprs))) labels <- ifelse(names(exprs) == "", labels, names(exprs))

  now <- function() as.numeric(Sys.time())
  run <- function(e, inner) {
    f <- eval(call("function", NULL, e), envir)
    start <- now()
    for (i in seq_len(inner)) f()
    now() - start
  }
  # repeat an expression until one timed run lasts about 5 milliseconds; the
  # minimum of three runs is not fooled by an interruption of the computer
  inner <- vapply(exprs, function(e) {
    k <- 1
    while (k < 1e6 && min(run(e, k), run(e, k), run(e, k)) < 0.005) k <- k * 4
    k
  }, numeric(1))
  seconds <- matrix(NA_real_, times, length(exprs))
  for (r in seq_len(times)) {                          # alternate the expressions
    for (j in seq_along(exprs)) seconds[r, j] <- run(exprs[[j]], inner[j]) / inner[j]
  }
  med <- pmax(apply(seconds, 2L, stats::median), .Machine$double.eps)
  data.frame(expr = unname(labels), median = med, relative = med / min(med))
}

#' Reproducible replicates of a simulation, on one or several cores
#'
#' Like [base::replicate()], but every replicate has its own stream of random
#' numbers (L'Ecuyer's generator). The result depends only on `seed`, not on the
#' number of cores. The state of your own random number generator is restored
#' afterwards.
#'
#' With `cores > 1` the function starts new R processes, which works on every
#' operating system. These processes know nothing about your workspace: `fun`
#' may use only its own arguments, functions of base R and stats, and other
#' packages in the form `pkg::name()`. Starting the processes takes about a
#' second, so several cores pay off only for long simulations.
#'
#' @param R Number of replicates.
#' @param fun Function that computes one replicate.
#' @param seed A whole number.
#' @param cores Number of R processes.
#' @param ... Further arguments of `fun`, for example the data.
#' @return A vector, a matrix with one column per replicate, or a list, as in
#'   [base::sapply()].
#' @examples
#' # bootstrap standard error of a median
#' b <- sim_replicate(200, function(x) median(sample(x, replace = TRUE)),
#'                    seed = 1, x = rivers)
#' sd(b)
#' \donttest{
#' # the same numbers with two cores
#' b2 <- sim_replicate(200, function(x) median(sample(x, replace = TRUE)),
#'                     seed = 1, cores = 2, x = rivers)
#' identical(b, b2)
#' }
#' @export
sim_replicate <- function(R, fun, seed, cores = 1, ...) {
  check_count(R)
  check_function(fun)
  check_count(cores)
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) || seed != round(seed)) {
    stop("`seed` must be a single whole number.", call. = FALSE)
  }
  args <- list(...)
  # remember the generator of the user, and restore it at the end
  global <- globalenv()
  old_kind <- RNGkind()
  old_seed <- if (exists(".Random.seed", global, inherits = FALSE)) get(".Random.seed", global)
  on.exit({
    RNGkind(old_kind[1L], old_kind[2L], old_kind[3L])
    if (is.null(old_seed)) rm(".Random.seed", envir = global) else assign(".Random.seed", old_seed, global)
  })
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  streams <- vector("list", R)
  streams[[1L]] <- get(".Random.seed", global)
  for (i in seq_len(R - 1L)) streams[[i + 1L]] <- parallel::nextRNGStream(streams[[i]])

  # runs on the workers, so it must not depend on this package or this environment
  one <- function(stream, fun, args) {
    assign(".Random.seed", stream, envir = globalenv())
    do.call(fun, args)
  }
  environment(one) <- globalenv()
  if (cores == 1L) {
    out <- lapply(streams, one, fun = fun, args = args)
  } else {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    out <- parallel::clusterMap(cl, one, streams, MoreArgs = list(fun = fun, args = args),
                                .scheduling = "static", USE.NAMES = FALSE)
  }
  simplify2array(out, higher = FALSE)
}
