# test-varcomp.R
library(testthat)

vc <- function(...) {
  a <- list(...)
  data.frame(grp = names(a), vcov = unlist(a, use.names = FALSE),
             stringsAsFactors = FALSE)
}

test_that("sigma_E is the sqrt of the three named within-profession terms", {
  v <- vc("profession" = 4.3e-3, "profession:s" = 1.6e-5,
          "profession:es" = 3.6e-5, "Residual" = 8.1e-5)
  expect_equal(sigma_E_from_varcomp(v),
               sqrt(1.6e-5 + 3.6e-5 + 8.1e-5), tolerance = 1e-12)
})

test_that("a missing variance component contributes zero, not an error", {
  v <- vc("profession" = 1e-3, "Residual" = 4e-5)   # no prof:s / prof:es
  expect_equal(sigma_E_from_varcomp(v), sqrt(4e-5), tolerance = 1e-12)
})

test_that("sigma_E is finite and strictly positive on a non-degenerate fit", {
  v <- vc("profession:s" = 1e-5, "profession:es" = 2e-5, "Residual" = 5e-5)
  s <- sigma_E_from_varcomp(v)
  expect_true(is.finite(s) && s > 0)
})

test_that("an all-zero variance table yields zero, not NaN", {
  v <- vc("profession:s" = 0, "profession:es" = 0, "Residual" = 0)
  expect_equal(sigma_E_from_varcomp(v), 0)
})
