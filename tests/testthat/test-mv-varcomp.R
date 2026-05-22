# test-mv-varcomp.R
library(testthat)

test_that("mv_varcomp_2way rejects an unbalanced design", {
  Y <- matrix(rnorm(30), 10, 3)
  q <- c(1,1,1,2,2,3,3,3,4,4); f <- c(1,2,3,1,2,1,2,3,1,2)
  expect_error(mv_varcomp_2way(Y, q, f), "balanced")
})

test_that("it recovers known Sigma_q / Sigma_f / Sigma_e from large data", {
  set.seed(20260518)
  G <- 3; Q <- 350; F <- 150            # F large: Sigma_f has only F-1 df
  Sq <- matrix(c( .020, .010, .004,
                  .010, .030, .006,
                  .004, .006, .025), 3, byrow = TRUE)
  Sf <- matrix(c( .015,-.005, .002,
                 -.005, .018, .001,
                  .002, .001, .012), 3, byrow = TRUE)
  Se <- diag(c(.040, .050, .045))

  aq <- rmvn(Q, Sq); bf <- rmvn(F, Sf)
  grid <- expand.grid(q = 1:Q, f = 1:F)
  Y  <- aq[grid$q, ] + bf[grid$f, ] + rmvn(nrow(grid), Se)

  est <- mv_varcomp_2way(Y, grid$q, grid$f)
  rel <- function(A, B) norm(A - B, "F") / norm(B, "F")   # stable metric
  expect_lt(rel(est$Sigma_q, Sq), 0.15)   # ~ Q-1 = 349 df
  expect_lt(rel(est$Sigma_f, Sf), 0.20)   # ~ F-1 = 149 df (noisier)
  expect_lt(rel(est$Sigma_e, Se), 0.06)   # huge df
})

test_that("the recovered matrices are symmetric", {
  set.seed(7)
  Q <- 120; F <- 30
  aq <- rmvn(Q, diag(c(.02,.03))); bf <- rmvn(F, diag(c(.01,.02)))
  grid <- expand.grid(q = 1:Q, f = 1:F)
  Y <- aq[grid$q, ] + bf[grid$f, ] + rmvn(nrow(grid), diag(c(.04,.05)))
  est <- mv_varcomp_2way(Y, grid$q, grid$f)
  expect_equal(est$Sigma_q, t(est$Sigma_q), tolerance = 1e-12)
  expect_equal(est$Sigma_f, t(est$Sigma_f), tolerance = 1e-12)
})
