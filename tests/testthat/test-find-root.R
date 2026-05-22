# test-find-root.R
library(testthat)

test_that("find_root climbs to an .Rproj marker from a nested dir", {
  base <- tempfile("proj_"); dir.create(file.path(base, "R", "sub"),
                                        recursive = TRUE)
  writeLines("Version: 1.0", file.path(base, "thing.Rproj"))
  expect_identical(normalizePath(find_root(file.path(base, "R", "sub"))),
                   normalizePath(base))
})

test_that("find_root recognises the .here sentinel", {
  base <- tempfile("proj_"); dir.create(file.path(base, "R"),
                                        recursive = TRUE)
  file.create(file.path(base, ".here"))
  expect_identical(normalizePath(find_root(file.path(base, "R"))),
                   normalizePath(base))
})

test_that("find_root recognises the R/ + data/ structure", {
  base <- tempfile("proj_")
  dir.create(file.path(base, "R"),    recursive = TRUE)
  dir.create(file.path(base, "data"), recursive = TRUE)
  dir.create(file.path(base, "R", "x"))
  expect_identical(normalizePath(find_root(file.path(base, "R", "x"))),
                   normalizePath(base))
})

test_that("with no marker, find_root falls back to start (never '/')", {
  base <- tempfile("nomark_"); dir.create(base)
  expect_identical(normalizePath(find_root(base)), normalizePath(base))
})
