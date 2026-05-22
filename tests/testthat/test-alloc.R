# test-alloc.R
library(testthat)

test_that("the closed form is feasible and meets the Cauchy-Schwarz bound", {
  set.seed(1)
  cc <- c(1, -1, 0, 0); sigma_t <- c(0.05, 0.09, 0.02, 0.03)
  kappa <- c(1, 2.5, 1, 1); B <- 1000
  a <- optimal_alloc(sigma_t, cc, kappa, B)
  expect_equal(a$budget_used, B, tolerance = 1e-8)      # budget binds
  expect_equal(a$achieved, a$bound, tolerance = 1e-8)   # optimality identity
})

test_that("no random feasible allocation beats the closed form", {
  set.seed(2)
  cc <- c(1, -1, 0); sigma_t <- c(0.04, 0.10, 0.02)
  kappa <- c(1, 3, 1); B <- 500
  a <- optimal_alloc(sigma_t, cc, kappa, B)
  err <- function(n) sum((cc^2 * sigma_t^2)[n > 0] / n[n > 0])
  worse <- replicate(400, {
    raw <- rexp(3); n <- B * raw / sum(kappa * raw)     # random feasible
    err(n) >= a$achieved - 1e-9
  })
  expect_true(all(worse))                               # closed form optimal
})

test_that("a noisier subgroup gets proportionally more labels", {
  cc <- c(1, -1, 0); kappa <- rep(1, 3); B <- 300
  base <- optimal_alloc(c(0.05, 0.05, 0.02), cc, kappa, B)$n_t
  noisier <- optimal_alloc(c(0.05, 0.10, 0.02), cc, kappa, B)$n_t
  expect_gt(noisier[2] / sum(noisier), base[2] / sum(base))
})

test_that("a costlier subgroup gets fewer labels, all else equal", {
  cc <- c(1, -1); sigma_t <- c(0.05, 0.05); B <- 200
  cheap <- optimal_alloc(sigma_t, cc, c(1, 1), B)$n_t
  dear  <- optimal_alloc(sigma_t, cc, c(1, 4), B)$n_t
  expect_lt(dear[2] / sum(dear), cheap[2] / sum(cheap))
})

test_that("a contrast with no weight anywhere is rejected", {
  expect_error(optimal_alloc(c(0.1, 0.1), c(0, 0), c(1, 1), 100),
               "degenerate")
})
