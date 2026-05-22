# test-mv-qform.R
# Guards the Phase 2 central identity. If these fail, the methods paper's
# core theoretical claim is mis-implemented.
library(testthat)

test_that("contrast_qform rejects a non-symmetric Sigma", {
  M <- matrix(c(1, 0.3, 0.9, 2), 2)          # not symmetric
  expect_error(contrast_qform(M, c(1, -1)), "symmetric")
})

test_that("contrast_qform matches the hand value", {
  S <- matrix(c(2, 0.5, 0.5, 3), 2)
  expect_equal(contrast_qform(S, c(1, -1)), 2 + 3 - 2 * 0.5)   # = 4
})

test_that("CENTRAL IDENTITY: a common-mode facet yields ~0 on the contrast", {
  # all groups perturbed identically -> rank-1 all-ones cov -> c'Sigma c = 0
  s2 <- 1.5
  Sig_common <- s2 * matrix(1, 3, 3)
  expect_lt(abs(contrast_qform(Sig_common, c(1, -1, 0))), 1e-10)
})

test_that("CENTRAL IDENTITY: a differential-mode facet yields the full diff", {
  # independent per-group perturbation -> c'Sigma c = sigma2_a + sigma2_b
  s2 <- 1.5
  Sig_diff <- s2 * diag(3)
  expect_equal(contrast_qform(Sig_diff, c(1, -1, 0)), 2 * s2)
})

test_that("partial cross-group correlation interpolates between the two", {
  s2 <- 1; rho <- 0.6
  S <- s2 * matrix(c(1, rho, rho, 1), 2)
  expect_equal(contrast_qform(S, c(1, -1)), 2 * s2 * (1 - rho))
})

test_that("disparity_sigma2E assembles the formula with per-group test n", {
  comp  <- list(s = diag(c(0.1, 0.2, 0.3)), t = c(0.01, 0.02, 0.03))
  cc    <- c(1, -1, 0)
  alloc <- list(n_s = 2, n_e = 1, n_r = 1, n_t = c(10, 20, 30))
  # s term: (0.1 + 0.2)/2 = 0.15 ; test term: 0.01/10 + 0.02/20 = 0.002
  expect_equal(disparity_sigma2E(comp, cc, alloc), 0.15 + 0.002)
})

test_that("a scalar n_t is broadcast across groups", {
  comp <- list(t = c(0.02, 0.02, 0.02)); cc <- c(1, -1, 0)
  a1 <- list(n_s = 1, n_e = 1, n_r = 1, n_t = 10)
  a2 <- list(n_s = 1, n_e = 1, n_r = 1, n_t = c(10, 10, 10))
  expect_equal(disparity_sigma2E(comp, cc, a1),
               disparity_sigma2E(comp, cc, a2))
})

test_that("disparity_Phi is in (0,1) and rises as allocation grows", {
  comp <- list(s = diag(rep(0.05, 3)), t = rep(0.02, 3))
  cc <- c(1, -1, 0); Sq <- diag(rep(0.01, 3))
  lo <- disparity_Phi(comp, cc,
          list(n_s = 2, n_e = 1, n_r = 1, n_t = 50),  Sq)
  hi <- disparity_Phi(comp, cc,
          list(n_s = 50, n_e = 1, n_r = 1, n_t = 5000), Sq)
  expect_true(lo > 0 && lo < 1 && hi > lo)
})
