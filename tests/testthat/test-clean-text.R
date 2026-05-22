# test-clean-text.R
library(testthat)

test_that("ASCII text is preserved exactly", {
  x <- "Dr. Rogers joined the department in 2015."
  expect_identical(clean_txt(x), x)
})

test_that("non-ASCII (accents) is folded away, length preserved", {
  expect_identical(clean_txt("caf\u00e9"), "caf")        # cafe' -> caf
  expect_identical(clean_txt("na\u00efve"), "nave")
  expect_length(clean_txt(c("a\u00e9", "b", "c\u00fc")), 3)
})

test_that("the U+FFFF noncharacter (the J<?>Research case) is removed", {
  # valid UTF-8 code point but aborts utf8towcs; must be stripped, not kept
  s <- paste0("J", intToUtf8(0xFFFF), "Research")
  out <- clean_txt(s)
  expect_identical(out, "JResearch")
  expect_silent(tolower(out))         # the operation that used to crash
})

test_that("invalid UTF-8 byte sequences are dropped", {
  bad <- rawToChar(as.raw(c(0x41, 0xFF, 0x42)))   # A <invalid> B
  Encoding(bad) <- "UTF-8"
  expect_identical(clean_txt(bad), "AB")
})

test_that("NA becomes empty string and vector length is stable", {
  expect_identical(clean_txt(c(NA, "ok", NA)), c("", "ok", ""))
})

test_that("prep lowercases on top of cleaning", {
  expect_identical(prep("ABC \u00c9"), "abc ")
})
