#!/usr/bin/env Rscript
# Run the project's test suite:
#   Rscript run_tests.R                      # every test file
#   Rscript run_tests.R ldir-sam manifest    # only these test files (test-<name>.R)
#   Rscript run_tests.R --changed            # the tests of the files changed since HEAD
#                                            # (staged, unstaged and new files)
#   Rscript run_tests.R --changed=origin/main  # ... since another commit
#   Rscript run_tests.R --changed --dry-run  # only show what would run
#
# --changed picks the tests for the changed files:
#   - a changed test file runs itself;
#   - a changed source file (R/, shiny_app/, tools/, main.R, inst/python/) runs
#     every test file that names it (the tests source their modules by name),
#     plus the quick smoke test (SMOKE_TESTS);
#   - a change to the core of the pipeline (CORE_FILES: ingest, coordinates,
#     alignment, matching, agreement, detection rates, the pipeline driver), to
#     the test setup or to the dependencies runs the full suite;
#   - documentation (*.md, docs/, CHANGELOG) runs nothing.
# CI runs the full suite on every pull request regardless.
#
# Requires: testthat, RANN, clue (the packages the tested modules touch).
# The suite sources the R/ modules directly — no installation step needed.

if (!requireNamespace("testthat", quietly = TRUE))
  stop("testthat is required: install.packages('testthat')")

TEST_DIR <- file.path("tests", "testthat")

# Files whose change can move results anywhere downstream: full suite
CORE_FILES <- c(
  "R/00_config.R", "R/00b_file_input.R", "R/01_ingest.R", "R/01_readers.R",
  "R/01b_ingest_image.R", "R/01c_ingest_ldir.R", "R/02_prefilter.R", "R/03_normalize.R",
  "R/03b_landmark_align.R", "R/03c_procrustes_align.R", "R/04_ransac.R", "R/05_transform.R",
  "R/06_icp_refine.R", "R/07_match.R", "R/08_agreement.R", "R/08b_material_map.R",
  "R/align_and_match.R", "R/align_helpers.R", "R/detection_rates.R", "R/tps_refine.R",
  "R/particle_contract.R", "R/run_pipeline.R", "R/load.R", "R/utils.R",
  "tests/testthat/helper-setup.R", "run_tests.R", "DESCRIPTION", "renv.lock")
# Quick end-to-end check run with every selection (pipeline-synthetic is the
# thorough one but takes minutes: it runs with the full suite)
SMOKE_TESTS <- c("run-folder")

.git_lines <- function(args) {
  out <- suppressWarnings(system2("git", args, stdout = TRUE, stderr = FALSE))
  if (!is.null(attr(out, "status")) && attr(out, "status") != 0)
    stop("git ", paste(args, collapse = " "), " failed: is this a git checkout?")
  out
}

changed_files <- function(base = "HEAD") {
  f <- c(.git_lines(c("diff", "--name-only", base)),
         .git_lines(c("ls-files", "--others", "--exclude-standard")))
  unique(f[nzchar(f)])
}

#' The test files (names without "test-" and ".R") for a set of changed files.
#' @return list(tests = character, full = logical, why = character)
select_tests <- function(files, test_dir = TEST_DIR) {
  test_files <- list.files(test_dir, "^test-.*\\.R$")
  name_of <- function(f) sub("^test-(.*)\\.R$", "\\1", basename(f))
  texts <- vapply(file.path(test_dir, test_files),
                  function(p) paste(readLines(p, warn = FALSE), collapse = "\n"), "")
  tests <- character(0); why <- character(0)
  for (f in files) {
    if (f %in% CORE_FILES || startsWith(f, "tests/testthat/fixtures/"))
      return(list(tests = name_of(test_files), full = TRUE,
                  why = paste0(f, ": core of the pipeline or the test setup -> full suite")))
    if (grepl("\\.md$", f) || startsWith(f, "docs/") || grepl("^(LICENSE|CHANGELOG)", f)) {
      why <- c(why, paste0(f, ": documentation -> no tests")); next
    }
    if (grepl("^tests/testthat/test-.*\\.R$", f)) {
      if (basename(f) %in% test_files) { tests <- c(tests, name_of(f)); why <- c(why, paste0(f, ": itself")) }
      else why <- c(why, paste0(f, ": removed"))
      next
    }
    if (!grepl("\\.(R|py)$", f)) { why <- c(why, paste0(f, ": not code -> no tests")); next }
    hit <- test_files[grepl(basename(f), texts, fixed = TRUE)]
    if (length(hit)) {
      tests <- c(tests, name_of(hit))
      why <- c(why, paste0(f, ": named by ", paste(hit, collapse = ", ")))
    } else why <- c(why, paste0(f, ": no test names it -> smoke tests only"))
    tests <- c(tests, SMOKE_TESTS)
  }
  tests <- intersect(unique(tests), name_of(test_files))
  list(tests = tests, full = FALSE, why = why)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  dry <- "--dry-run" %in% args; args <- setdiff(args, "--dry-run")
  ch <- grep("^--changed(=.*)?$", args, value = TRUE)
  args <- setdiff(args, ch)
  filter <- NULL
  if (length(ch)) {
    base <- if (grepl("=", ch[1])) sub("^--changed=", "", ch[1]) else "HEAD"
    files <- changed_files(base)
    sel <- select_tests(files)
    cat("Changed since ", base, ": ", length(files), " file(s)\n", sep = "")
    cat(paste0("  ", sel$why, "\n"), sep = "")
    if (!sel$full && !length(sel$tests)) { cat("No tests to run.\n"); quit(status = 0) }
    if (!sel$full) args <- c(args, sel$tests)
  }
  if (length(args)) {
    filter <- paste0("^(", paste(gsub("([.+?^$(){}|\\[\\]\\\\])", "\\\\\\1", args), collapse = "|"), ")$")
    cat("Running: ", paste(args, collapse = ", "), "\n", sep = "")
  } else cat("Running: the full suite\n")
  if (dry) quit(status = 0)

  library(testthat)
  res <- test_dir(TEST_DIR, filter = filter, reporter = "summary", stop_on_failure = TRUE)
}
