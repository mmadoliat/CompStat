# Lecture 17: interactive apps with Shiny ---------------------------------------

#' Interactive apps of the course
#'
#' Lists the Shiny apps that come with the package, or starts one of them.
#'
#' The apps are ordinary files in the installed package. To change one, copy it:
#' `file.copy(system.file("shiny/geyser/app.R", package = "CompStat"), "app.R")`.
#' They need the package shiny, and the k-NN explorer also needs ggplot2.
#'
#' @param name Name of the app: `"geyser"` (histogram and density of the Old
#'   Faithful data) or `"knn-explorer"` (k-nearest-neighbor regression). If it is
#'   missing, the names of all apps are returned.
#' @param ... Further arguments for `shiny::runApp()`, for example `port`.
#' @return Without `name`, a character vector with the names of the apps.
#'   Otherwise the function runs the app and returns when it is closed.
#' @examples
#' run_app()
#' if (interactive()) run_app("geyser")
#' @export
run_app <- function(name, ...) {
  folder <- system.file("shiny", package = "CompStat")
  apps <- list.dirs(folder, full.names = FALSE, recursive = FALSE)
  if (missing(name)) return(apps)
  if (!is.character(name) || length(name) != 1L || !name %in% apps) {
    stop("`name` must be one of: ", paste(dQuote(apps, FALSE), collapse = ", "), call. = FALSE)
  }
  needed <- c("shiny", if (name == "knn-explorer") "ggplot2")
  found <- vapply(needed, requireNamespace, logical(1), quietly = TRUE)
  if (!all(found)) {
    stop("Please install first: ", paste(needed[!found], collapse = ", "), call. = FALSE)
  }
  shiny::runApp(file.path(folder, name), ...)
}
