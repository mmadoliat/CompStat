test_that("mc_prob estimates known probabilities within simulation error", {
  set.seed(1)
  out <- mc_prob(function() any(sample(1:6, 4, replace = TRUE) == 6), R = 5000)
  expect_lt(abs(out$estimate - (1 - (5 / 6)^4)), 4 * out$se)
  expect_length(out$trials, 5000)
  expect_equal(out$estimate, mean(out$trials))
  expect_equal(out$se, sqrt(out$estimate * (1 - out$estimate) / 5000))
})

test_that("mc_prob agrees with the birthday problem", {
  set.seed(2)
  out <- mc_prob(function() any(duplicated(sample(1:365, 25, replace = TRUE))), R = 5000)
  expect_lt(abs(out$estimate - pbirthday(25)), 4 * out$se)
})

test_that("mc_prob handles certain events and bad input", {
  sure <- mc_prob(function() TRUE, R = 10)
  expect_equal(sure$estimate, 1)
  expect_equal(sure$se, 0)
  expect_error(mc_prob(function() 0.3, R = 10), "TRUE or FALSE")
  expect_error(mc_prob(TRUE), "function")
  expect_error(mc_prob(function() TRUE, R = 0), "positive")
})
