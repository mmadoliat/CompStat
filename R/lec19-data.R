# Lecture 19: data sets of the package -------------------------------------------
# The data are in data/*.rda. This file only holds their documentation. They were
# saved with save(law, file = "data/law.rda", compress = "xz"), and so on.

#' Law school data
#'
#' Average LSAT score and average undergraduate GPA of the entering class at 15
#' law schools. The standard example for the bootstrap and the jackknife of a
#' correlation (Lectures 16 and 20).
#'
#' @format A data frame with 15 rows and 2 columns:
#' \describe{
#'   \item{LSAT}{average score on the law school admission test}
#'   \item{GPA}{average undergraduate grade point average}
#' }
#' @source Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
#'   Bootstrap*. Chapman & Hall. The same values are in the R package bootstrap.
#' @examples
#' cor(law$LSAT, law$GPA)
"law"

#' Hormone patch data
#'
#' Hormone level in the blood of eight subjects after wearing a placebo patch, a
#' patch from the old manufacturing site, and a patch from the new site. The
#' ratio `mean(y) / mean(z)` measures bioequivalence (Lectures 16 and 20).
#'
#' @format A data frame with 8 rows and 6 columns:
#' \describe{
#'   \item{subject}{subject number}
#'   \item{placebo}{level with the placebo patch}
#'   \item{oldpatch}{level with the old patch}
#'   \item{newpatch}{level with the new patch}
#'   \item{z}{oldpatch - placebo}
#'   \item{y}{newpatch - oldpatch}
#' }
#' @source Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
#'   Bootstrap*. Chapman & Hall. The same values are in the R package bootstrap.
#' @examples
#' mean(patch$y) / mean(patch$z)
"patch"

#' Iron content of slag
#'
#' Iron content of crushed blast-furnace slag, measured by a chemical test
#' (accurate) and by a magnetic test (cheap). Used to compare regression models by
#' cross-validation (Lectures 16 and 20).
#'
#' @format A data frame with 53 rows and 2 columns:
#' \describe{
#'   \item{chemical}{iron content by the chemical test (percent)}
#'   \item{magnetic}{iron content by the magnetic test (percent)}
#' }
#' @source Hand, D. J., Daly, F., Lunn, A. D., McConway, K. J. and Ostrowski, E.
#'   (1994). *A Handbook of Small Data Sets*. Chapman & Hall.
#' @examples
#' plot(magnetic ~ chemical, data = iron)
#' loocv(magnetic ~ chemical, iron)
"iron"
