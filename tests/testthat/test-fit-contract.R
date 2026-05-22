# test-fit-contract.R
library(testthat)

test_that("FROZEN TF-IDF is transform-only: re-transform is order-invariant", {
  # This is the regression test for the IDF-drift bug. If the transform
  # secretly re-fit IDF, transforming B in between would change A's vectors.
  skip_if_not_installed("text2vec"); skip_if_not_installed("Matrix")
  d  <- synth_corpus()
  fp <- frozen_pipeline(d$text)

  A <- d$text[1:20]; B <- d$text[40:70]
  xa1 <- as.matrix(fp$dtm_fn(A))
  xb  <- as.matrix(fp$dtm_fn(B))      # seeing B must not move the IDF
  xa2 <- as.matrix(fp$dtm_fn(A))

  expect_equal(xa1, xa2, tolerance = 1e-12)   # would FAIL under the old bug
  expect_equal(ncol(xa1), fp$n_features)      # feature dim is frozen
  expect_equal(ncol(xb),  fp$n_features)
})

test_that("fit_one honours its contract on a healthy draw", {
  skip_if_not_installed("text2vec"); skip_if_not_installed("glmnet")
  d  <- synth_corpus()
  fp <- frozen_pipeline(d$text)
  Xeval <- fp$dtm_fn(d$text)
  lev   <- sort(unique(d$cls))

  fo <- fit_one(d$text, d$cls, fp$dtm_fn, fit_fn, pred_fn, Xeval,
                all_levels = lev)
  expect_false(is.null(fo))
  expect_s3_class(fo$pred, "factor")
  expect_identical(levels(fo$pred), lev)              # full level set
  expect_equal(length(fo$pred), nrow(Xeval))          # length contract
  expect_setequal(fo$modeled, lev)                    # all 3 classes learnable
})

test_that("fit_one returns NULL on a class-starved (degenerate) draw", {
  skip_if_not_installed("text2vec"); skip_if_not_installed("glmnet")
  d  <- synth_corpus()
  fp <- frozen_pipeline(d$text)
  Xeval <- fp$dtm_fn(d$text)

  # Only 1 usable class after the >=5 rule -> must be NULL, not a crash
  starved <- rbind(d[d$cls == "alpha", ][1:30, ],
                   d[d$cls == "beta",  ][1:2,  ])
  fo <- fit_one(starved$text, starved$cls, fp$dtm_fn, fit_fn, pred_fn,
                Xeval, all_levels = sort(unique(d$cls)))
  expect_null(fo)
})
