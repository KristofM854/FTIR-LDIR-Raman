# run_tests.R --changed: which test files run for a set of changed files.

sys.source(file.path(REPO_ROOT, "run_tests.R"), envir = rt <- new.env())

test_that("changed files map to the tests that name them, plus the smoke tests", {
  d <- withr::local_tempdir()
  writeLines('sys.source(file.path(REPO_ROOT, "R", "ldir_sam.R"))', file.path(d, "test-ldir-sam.R"))
  writeLines('source("shiny_app/global.R")', file.path(d, "test-view.R"))
  for (t in rt$SMOKE_TESTS) writeLines("# smoke", file.path(d, paste0("test-", t, ".R")))
  s <- rt$select_tests(c("R/ldir_sam.R", "README.md"), test_dir = d)
  expect_false(s$full)
  expect_setequal(s$tests, c("ldir-sam", rt$SMOKE_TESTS))
  expect_true(any(grepl("README.md: documentation", s$why)))
  # a test file runs itself; a source file no test names: smoke tests only
  s <- rt$select_tests(c(file.path("tests/testthat", "test-view.R"), "tools/other.R"), test_dir = d)
  expect_true("view" %in% s$tests)
  expect_match(s$why[2], "no test names it")
  # documentation only: nothing
  s <- rt$select_tests(c("docs/validation.md", "CHANGELOG.md"), test_dir = d)
  expect_length(s$tests, 0)
  # the core of the pipeline: the full suite
  s <- rt$select_tests(c("README.md", "R/07_match.R"), test_dir = d)
  expect_true(s$full)
  expect_setequal(s$tests, c("ldir-sam", "view", rt$SMOKE_TESTS))
})
