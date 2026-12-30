app_dir <- function(name) system.file("shiny", name, package = "CompStat")

test_that("run_app lists the apps and rejects unknown names", {
  expect_setequal(run_app(), c("geyser", "knn-explorer"))
  expect_error(run_app("nothing"), "geyser")
  expect_error(run_app(1), "must be one of")
})

test_that("the geyser app draws, and the bandwidth matters only with the density", {
  skip_if_not_installed("shiny")
  shiny::testServer(app_dir("geyser"), {
    session$setInputs(n_breaks = "20", individual_obs = TRUE, density = FALSE, bw_adjust = 1)
    first <- output$main_plot$src
    expect_true(nzchar(first))
    session$setInputs(bw_adjust = 3)
    expect_identical(output$main_plot$src, first)
    session$setInputs(density = TRUE)
    second <- output$main_plot$src
    session$setInputs(bw_adjust = 1)
    expect_false(identical(output$main_plot$src, second))
  })
})

test_that("the k-NN app keeps its split when k changes, and k = 1 interpolates", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("ggplot2")
  shiny::testServer(app_dir("knn-explorer"), {
    session$setInputs(k = 5, resample = 0)
    before <- split()
    expect_equal(nrow(before$train) + nrow(before$test), nrow(mtcars))
    expect_length(predicted()$preds, nrow(before$test))
    session$setInputs(k = 1)
    expect_identical(split(), before)
    expect_match(output$trainPerf, "MSE = 0.00")
    expect_true(nzchar(output$predPlot$src))
    session$setInputs(resample = 1)
    expect_false(identical(split(), before))
  })
})
