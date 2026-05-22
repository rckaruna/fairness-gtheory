# run_tests.R
# Run from the project root:  source("run_tests.R")
stopifnot(requireNamespace("testthat", quietly = TRUE))

root <- normalizePath(getwd())
lib  <- file.path(root, "R", "lib_gstudy.R")
if (!file.exists(lib)) lib <- file.path(root, "lib_gstudy.R")
source(lib)

testthat::test_dir(
  file.path(root, "tests", "testthat"),
  env = environment(),
  stop_on_failure = TRUE,
  reporter = "summary"
)
cat("\nAll suites passed.\n")
