# Run folder names (R/utils.R): output/YYYY-MM-DD_N_<sample name>.

test_that("the run folder carries the sample name after the date and the day's run number", {
  base <- withr::local_tempdir()
  today <- format(Sys.Date(), "%Y-%m-%d")
  d1 <- suppressMessages(make_run_dir(base, name = "PET_A"))
  d2 <- suppressMessages(make_run_dir(base, name = "Bora2025 A (R4)"))
  d3 <- suppressMessages(make_run_dir(base))
  d4 <- suppressMessages(make_run_dir(base, name = NA))
  expect_identical(basename(c(d1, d2, d3, d4)),
                   paste0(today, c("_1_PET_A", "_2_Bora2025_A_R4", "_3", "_4")))
  expect_true(all(dir.exists(c(d1, d2, d3, d4))))
  # Runs of another day, and folders that are no runs, do not count
  dir.create(file.path(base, "2001-01-01_9_old")); dir.create(file.path(base, "notes"))
  expect_identical(basename(suppressMessages(make_run_dir(base, name = "x"))), paste0(today, "_5_x"))
})

test_that("sample names are made safe for folder names", {
  expect_identical(run_name_slug(" PET / A (ref) "), "PET_A_ref")
  expect_identical(run_name_slug("A - B"), "A_B")
  expect_identical(run_name_slug("--x--"), "x")
  expect_identical(run_name_slug("Sample:1*?<>|\"\\"), "Sample_1")
  expect_identical(run_name_slug(NULL), ""); expect_identical(run_name_slug(NA), "")
  expect_identical(run_name_slug("???"), "")
  long <- run_name_slug(strrep("Faanui SW1L ", 10))
  expect_lte(nchar(long), 40L); expect_false(grepl("[_-]$", long))
  # Accents: their ASCII letter in a UTF-8 locale, else dropped; never bytes
  acc <- run_name_slug("\u00e9t\u00e9 \u2014 A")
  expect_true(acc %in% c("ete_A", "t_A"))
})

test_that("the default sample name is the last two folders the input tables share", {
  root <- "C:/Users/me/OneDrive - IAEA/My Documents/Automatisations/MPs"
  expect_identical(default_sample_name(list(file.path(root, "test-data/PET/A/Raman.csv"),
                                            file.path(root, "test-data/PET/A/LDIR.xlsx"), NULL)),
                   "PET_A")
  # Tables in subfolders of the sample folder: their common folder
  expect_identical(default_sample_name(c("/d/Field_samples/Bora2025/A/perkin/x.xlsx",
                                         "/d/Field_samples/Bora2025/A/raman/y.csv")),
                   "Bora2025_A")
  expect_identical(default_sample_name(list(NULL, "")), "")
  expect_identical(default_sample_name("C:/a.csv"), "")     # nothing but the drive
})
