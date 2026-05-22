# test-flip.R
# The unit that shipped a sign error into the D-study results table.
library(testthat)

test_that("a near-zero gap far below tau is a STABLE pass (flip ~ 0)", {
  # This is the exact case that the buggy formula returned ~1 for.
  expect_lt(flip_prob(gap_mean = -0.0006, s = 0.0013, tau = 0.05), 1e-6)
  expect_lt(flip_prob(gap_mean =  0.000,  s = 0.01,   tau = 0.05), 1e-3)
})

test_that("a gap sitting exactly on tau is a coin flip (~0.5)", {
  expect_equal(flip_prob(0.05, s = 0.02, tau = 0.05), 0.5, tolerance = 0.02)
  expect_equal(flip_prob(-0.05, s = 0.02, tau = 0.05), 0.5, tolerance = 0.02)
})

test_that("a large gap far above tau is a STABLE fail (flip ~ 0)", {
  expect_lt(flip_prob(0.20, s = 0.01, tau = 0.05), 1e-3)
})

test_that("flip is always a probability in [0, 1]", {
  grid <- expand.grid(g = seq(-0.3, 0.3, by = 0.02),
                      s = c(0.005, 0.02, 0.05, 0.12))
  f <- flip_prob(grid$g, grid$s, tau = 0.05)
  expect_true(all(f >= 0 & f <= 1))
  expect_false(any(is.na(f)))
})

test_that("for a PASS profession, instability increases with error s", {
  lo <- flip_prob(0.02, s = 0.01, tau = 0.05)
  hi <- flip_prob(0.02, s = 0.05, tau = 0.05)
  expect_gt(hi, lo)
})

test_that("flip is symmetric in the sign of the gap", {
  expect_equal(flip_prob(0.037, 0.02, 0.05),
               flip_prob(-0.037, 0.02, 0.05), tolerance = 1e-12)
})

test_that("zero / negative measurement error cannot flip a verdict", {
  expect_equal(flip_prob(0.02, s = 0,  tau = 0.05), 0)
  expect_equal(flip_prob(0.20, s = -1, tau = 0.05), 0)
})

test_that("attorney-at-threshold reproduces the reported instability", {
  # gap straddling tau must flip with substantial, non-trivial probability
  f <- flip_prob(0.0552, s = 0.0133, tau = 0.05)
  expect_gt(f, 0.20); expect_lt(f, 0.60)
})
