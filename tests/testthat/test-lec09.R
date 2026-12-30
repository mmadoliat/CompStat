test_that("hclust_simple agrees with hclust", {
  set.seed(1)
  D <- dist(matrix(rnorm(60), 20))
  for (m in c("single", "complete", "average")) {
    a <- hclust_simple(D, m)
    b <- hclust(D, m)
    expect_equal(a$height, b$height, info = m)
    expect_equal(a$merge, b$merge, info = m, ignore_attr = TRUE)
  }
})

test_that("the activity of Lecture 9", {
  D <- dist(c(A = 9, B = 22, C = 0, D = 15, E = 4))
  expect_equal(hclust_simple(D, "single")$height, c(4, 5, 6, 7))
  expect_equal(hclust_simple(D, "complete")$height, c(4, 6, 13, 22))
  expect_equal(hclust_simple(as.matrix(D))$height, c(4, 5, 6, 7))     # default: single
})

test_that("the seven points: average linkage as on the slides", {
  P <- rbind(c(.89, .95), c(.27, .66), c(.38, .63), c(.57, .06), c(.90, .20), c(.20, .17), c(.89, .69))
  expect_equal(round(hclust_simple(dist(P), "average")$height, 2), c(.11, .26, .36, .49, .64, .72))
})

test_that("hclust_simple checks its input", {
  expect_error(hclust_simple(matrix(1:6, 2)), "symmetric")
  expect_error(hclust_simple(dist(1:3), "ward"), "should be one of")
})

test_that("ch_index is the F statistic in one dimension", {
  x <- mtcars$mpg
  g <- mtcars$cyl
  expect_equal(ch_index(x, g), summary(aov(x ~ factor(g)))[[1]][1, "F value"])
})

test_that("ch_index uses between and within variation of kmeans", {
  X <- scale(USArrests)
  set.seed(1)
  km <- kmeans(X, 4, nstart = 10)
  expect_equal(ch_index(X, km$cluster), (km$betweenss / 3) / (km$tot.withinss / 46))
  expect_error(ch_index(X, rep(1, 50)), "between 2")
  expect_error(ch_index(X, 1:49), "one label per row")
})
