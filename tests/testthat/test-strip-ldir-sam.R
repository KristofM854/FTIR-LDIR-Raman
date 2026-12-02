# tools/strip_ldir_sam.py: the stripped .sam must give the pipeline exactly the
# particle records of the original (R/ldir_sam.R). Runs with the interpreter
# the pipeline uses; the script needs the Python standard library only.

sys.source(file.path(REPO_ROOT, "R", "ldir_sam.R"), envir = globalenv())

.strip_python <- function() {
  sys.source(file.path(REPO_ROOT, "R", "utils_python.R"), envir = environment())
  py <- suppressWarnings(tryCatch(configure_python(), error = function(e) ""))
  if (!nzchar(py)) py <- unname(Sys.which("python3"))
  py
}

.run_strip <- function(py, src, dst) {
  out <- suppressWarnings(system2(py, c("-I", shQuote(file.path(REPO_ROOT, "tools", "strip_ldir_sam.py")),
                                        shQuote(src), shQuote(dst)), stdout = TRUE, stderr = TRUE))
  list(status = attr(out, "status") %||% 0L, out = out)
}

# A Clarity-like file: particle records between unrelated bytes (images,
# spectra), two analyses (IDs restart), and one class name that is no record
.synthetic_sam <- function(path) {
  set.seed(7)
  pat <- charToRaw(LDIR_SAM_PARTICLE_CLASS)
  i32 <- function(v) writeBin(as.integer(v), raw(), size = 4, endian = "little")
  dbl <- function(v) writeBin(as.numeric(v), raw(), size = 8, endian = "little")
  f32 <- function(v) writeBin(as.numeric(v), raw(), size = 4, endian = "little")
  junk <- function(n) as.raw(sample(0:255, n, replace = TRUE))
  rec <- function(id, n) {
    xy <- as.vector(rbind(runif(n, 0, 1000), runif(n, 0, 1000)))
    c(pat, i32(7), junk(16), as.raw(nchar(id)), charToRaw(id), i32(3), dbl(1.5), junk(8),
      i32(n), i32(0), f32(xy), dbl(100 * n), dbl(10 + n), dbl(5 + n))
  }
  b <- c(charToRaw("Agilent.Clarity project"), junk(3000))
  for (g in 1:2) for (k in 1:12) b <- c(b, rec(paste0("A", k), 3 + k), junk(sample(50:4000, 1)))
  b <- c(b, pat, raw(30), junk(500))
  writeBin(b, path)
  invisible(path)
}

test_that("the stripped file gives the reader exactly the original's particle records", {
  py <- .strip_python()
  skip_if_not(nzchar(py), "no Python interpreter")
  d <- withr::local_tempdir()
  .synthetic_sam(file.path(d, "orig.sam"))
  r <- .run_strip(py, file.path(d, "orig.sam"), file.path(d, "stripped.sam"))
  expect_identical(r$status, 0L)
  expect_true(any(grepl("^24 particle records kept, 1 not decodable", r$out)))
  a <- read_ldir_sam_particles(file.path(d, "orig.sam"))
  b <- read_ldir_sam_particles(file.path(d, "stripped.sam"))
  expect_equal(nrow(a), 24L); expect_equal(max(a$group), 2L)
  expect_identical(a, b)                                   # incl. the outline vertices
  expect_lt(file.size(file.path(d, "stripped.sam")), file.size(file.path(d, "orig.sam")) / 10)
  # Provenance header: the original's name and MD5
  head <- readLines(file.path(d, "stripped.sam"), n = 1, warn = FALSE)
  expect_match(head, paste0("stripped from orig.sam .*MD5 ",
                            unname(tools::md5sum(file.path(d, "orig.sam")))))
})

test_that("dataset A's stripped .sam strips to the same records again", {
  py <- .strip_python()
  skip_if_not(nzchar(py), "no Python interpreter")
  src <- file.path(REPO_ROOT, "examples", "dataset_A", "LDIR_data.sam")
  skip_if_not(file.exists(src))
  d <- withr::local_tempdir()
  r <- .run_strip(py, src, file.path(d, "again.sam"))
  expect_identical(r$status, 0L)
  expect_true(any(grepl("^238 particle records kept, 0 not decodable", r$out)))
  expect_identical(read_ldir_sam_particles(src), read_ldir_sam_particles(file.path(d, "again.sam")))
})

test_that("tools/strip_ldir_sam.R writes the stripped file into every run folder", {
  py <- .strip_python()
  skip_if_not(nzchar(py), "no Python interpreter")
  d <- withr::local_tempdir()
  for (r in c("A", "B", "C")) dir.create(file.path(d, r))
  src <- file.path(d, "A", "project.sam")
  .synthetic_sam(src)
  # The tool with its settings filled in, run from the repository root
  code <- readLines(file.path(REPO_ROOT, "tools", "strip_ldir_sam.R"))
  set <- function(code, name, value) sub(paste0("^", name, " <- .*"), paste(name, "<-", value), code)
  code <- set(code, "src", deparse(src))
  code <- set(code, "python_path", deparse(py))
  i <- grep("^dirs <- c\\($", code); j <- i + which(code[-(1:i)] == ")")[1]
  code <- c(code[1:(i - 1)], paste("dirs <-", paste(deparse(file.path(d, c("A", "B", "C"))), collapse = "")),
            code[(j + 1):length(code)])
  withr::with_dir(REPO_ROOT, suppressMessages(capture.output(eval(parse(text = code), new.env()))))
  out <- file.path(d, c("A", "B", "C"), "LDIR_data.sam")
  expect_true(all(file.exists(out)))
  expect_identical(read_ldir_sam_particles(out[3]), read_ldir_sam_particles(src))
  expect_equal(unname(tools::md5sum(out[1])), unname(tools::md5sum(out[2])))
})
