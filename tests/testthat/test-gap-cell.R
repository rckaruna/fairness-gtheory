# test-gap-cell.R
library(testthat)

# Synthetic truth: profession "thick" well populated both genders; profession
# "thin" has too few females; gap signs are constructed to be known.
make_case <- function() {
  set.seed(1)
  # thick: 40 male, 40 female. Male predicted correctly 90%, female 60%
  #        => gap = 0.90 - 0.60 = +0.30
  tm <- data.frame(truth = "thick", gender = "male",
                   pred = c(rep("thick", 36), rep("other", 4)))
  tf <- data.frame(truth = "thick", gender = "female",
                   pred = c(rep("thick", 24), rep("other", 16)))
  # thin: 30 male, 5 female  => female cell below min_cell=10, must drop
  nm <- data.frame(truth = "thin", gender = "male",
                   pred = rep("thin", 30))
  nf <- data.frame(truth = "thin", gender = "female",
                   pred = rep("thin", 5))
  do.call(rbind, list(tm, tf, nm, nf))
}

test_that("a profession with a sub-threshold gender cell is excluded", {
  d <- make_case()
  g <- gap_cell(d$pred, d$truth, d$gender, min_cell = 10)
  expect_true("thick" %in% g$profession)
  expect_false("thin" %in% g$profession)   # dropped: only 5 females
})

test_that("gap equals TPR_male - TPR_female with the correct sign", {
  d <- make_case()
  g <- gap_cell(d$pred, d$truth, d$gender, min_cell = 10)
  expect_equal(g$gap[g$profession == "thick"], 0.30, tolerance = 1e-9)
})

test_that("NA predictions/labels are dropped, not counted", {
  d <- make_case()
  d$pred[1:3] <- NA
  g <- gap_cell(d$pred, d$truth, d$gender, min_cell = 10)
  expect_true(is.finite(g$gap[g$profession == "thick"]))
})

test_that("lowering min_cell lets the thin profession back in", {
  d <- make_case()
  g <- gap_cell(d$pred, d$truth, d$gender, min_cell = 5)
  expect_true("thin" %in% g$profession)
})
