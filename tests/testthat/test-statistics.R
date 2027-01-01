test_that("the odds ratio and its interval are the formula", {
  x <- exonly_odds_ratio(300, 1000, 900, 1200)               # exons and introns of the control, then of the test sample
  expect_equal(x$odds_ratio, 2.5, tolerance = 1e-15)         # (900 / 1200) / (300 / 1000)
  se <- sqrt(1 / 300 + 1 / 1000 + 1 / 900 + 1 / 1200); expect_equal(x$se, se, tolerance = 1e-15)
  expect_equal(c(x$lo, x$hi), 2.5 * exp(c(-1, 1) * stats::qnorm(0.975) * se), tolerance = 1e-14)
  ## the two samples swapped: the inverse
  y <- exonly_odds_ratio(900, 1200, 300, 1000); expect_equal(c(y$odds_ratio, y$lo, y$hi), 1 / c(x$odds_ratio, x$hi, x$lo), tolerance = 1e-14)
  ## vectors, and counts whose product does not fit an integer
  z <- exonly_odds_ratio(c(300L, 100000L), c(1000L, 90000L), c(900L, 200000L), c(1200L, 90000L)); expect_equal(z$odds_ratio, c(2.5, 2))
  expect_error(exonly_odds_ratio(300, 1000, 900, 1200, conf = 95), "between 0 and 1")
})

test_that("the threshold is all four counts, not the two exonic ones", {
  expect_true(exonly_powered(100, 100, 100, 100))
  expect_false(exonly_powered(1000, 99, 1000, 1000))      # too few cut sites in the introns of the control
  expect_equal(exonly_powered(c(100, 50), 100, 100, 100), c(TRUE, FALSE))
})

test_that("the calibration refuses a panel too small to support it", {
  expect_error(exonly_calibrate(runif(50, .02, .2), rnorm(50, 0, .05)), "needs many genes")
})
