test_that("the data sets have the documented shape", {
  expect_equal(dim(law), c(15, 2))
  expect_named(patch, c("subject", "placebo", "oldpatch", "newpatch", "z", "y"))
  expect_equal(nrow(patch), 8)
  expect_equal(dim(iron), c(53, 2))
  expect_named(iron, c("chemical", "magnetic"))
})

test_that("the data give the results of the lectures", {
  expect_equal(cor(law$LSAT, law$GPA), 0.7763745, tolerance = 1e-6)
  expect_equal(patch$z, patch$oldpatch - patch$placebo)
  expect_equal(patch$y, patch$newpatch - patch$oldpatch)
  expect_equal(mean(patch$y) / mean(patch$z), -0.0713061, tolerance = 1e-6)
  expect_equal(loocv(magnetic ~ chemical, iron), 19.55644, tolerance = 1e-6)
})
