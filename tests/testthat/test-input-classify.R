# =============================================================================
# test-input-classify.R -- recognising input files by their content
# =============================================================================
# main.R's one-dialog input (classify_input_file() / assign_input_roles() in
# R/00b_file_input.R). Two folders:
#   * dataset A copied under neutral names (t1.csv, i1.png, ...), so only the
#     content can decide;
#   * a header-only copy of the Faanui field sample: the real file names and
#     the columns, sheets and image headers of its exports (no particle data).

.load_classifier <- function() {
  skip_if_not_installed("readxl"); skip_if_not_installed("png")
  for (m in c("measure_raman_placement.R", "ftir_segments.R", "00b_file_input.R"))
    sys.source(file.path(REPO_ROOT, "R", m), envir = globalenv())
}

# Answers questions from a named list (question pattern -> answer) and
# records every question asked
.asker <- function(answers = list()) {
  log <- character(0)
  f <- function(q, choices) {
    log <<- c(log, q)
    for (p in names(answers)) if (grepl(p, q, fixed = TRUE)) return(answers[[p]])
    "not used"
  }
  list(ask = f, asked = function() log)
}

.dataset_a_neutral <- function() {
  d <- withr::local_tempdir(.local_envir = parent.frame())
  a <- file.path(REPO_ROOT, "examples", "dataset_A")
  map <- c(FTIR_perkin.csv = "t1.csv", FTIR_bruker.csv = "t2.csv", Raman_data.csv = "t3.csv",
           LDIR_data.xlsx = "t4.xlsx",
           FTIR_image.png = "i1.png", LDIR_image.png = "i2.png",
           LDIR_image_analyzed.png = "i3.png", Raman_image_small.png = "i4.png",
           README.md = "notes.md")
  for (f in names(map)) file.copy(file.path(a, f), file.path(d, map[[f]]))
  d
}

# A BMP header only (54 bytes): what classify_input_file() reads
.write_bmp_header <- function(path, w, h, bits, ppm) {
  i32 <- function(v) writeBin(as.integer(v), raw(), size = 4, endian = "little")
  i16 <- function(v) writeBin(as.integer(v), raw(), size = 2, endian = "little")
  writeBin(c(charToRaw("BM"), i32(54), i32(0), i32(54), i32(40), i32(w), i32(h), i16(1),
             i16(bits), i32(0), i32(0), i32(ppm), i32(ppm), i32(0), i32(0)), path)
}

.faanui_headers <- function(envir = parent.frame()) {
  skip_if_not_installed("writexl")
  d <- withr::local_tempdir(.local_envir = envir)
  f <- function(x) file.path(d, x)
  ftir_cols <- c("Identifier", "Coord. [pixels]", "Coord. [um]", "Max AAU score",
                 "Spectrum yielding score", "Group", "Group ID", "No. of pixels [-]",
                 "Area on map [um2]", "Major dim [um]", "Minor dim [um]",
                 "Feret min [um]", "Volume [um3]", "Mass [ng]")
  raman_cols <- c("Particle Name", "Material", "HQI", "RamanSignal", "FluorescenceSignal",
                  "Area [um2]", "Aspect Ratio", "Feret Max [um]", "Feret Min [um]",
                  "Visual Center Point X [um]", "Visual Center Point Y [um]")
  ldir_cols <- c("#", "Id", "Width (um)", "Height (um)", "Diameter (um)",
                 "Aspect Ratio", "Area (um2)", "Identification", "Quality", "Is Valid")
  writeLines(paste(ftir_cols, collapse = ";"),
             f("Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260727_lumos.csv"), useBytes = TRUE)
  empty <- function(cols) as.data.frame(stats::setNames(rep(list(character(0)), length(cols)), cols),
                                        check.names = FALSE)
  writexl::write_xlsx(list(Data = empty(ftir_cols)),
                      f("Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260805_perkin.xlsx"))
  writexl::write_xlsx(list(Info = data.frame(a = "Instrument Name", b = "Agilent 8700 LDIR"),
                           Particles = empty(ldir_cols)),
                      f("Comparstic2026 BORA2025 240314 FAANUI SW1L R4 A Au 260721.xlsx"))
  for (lib in c("IAEA", "STJapan"))
    writeLines(paste(raman_cols, collapse = ";"),
               f(paste0("Comparstic2026 Bora2025 240314 Faanui SW1L R4 A ", lib, " 260924.csv")), useBytes = TRUE)
  writeLines(c("Width: 13000", "Height: 13000", "X: -6500", "Y: 6500", "Z: 0", "Rotation: 0"),
             f("Comparstic2026 Bora2025 240314 Faanui SW1L R4 A IAEA 260924.txt"))
  .write_bmp_header(f("Comparstic2026 BORA2025 240314 Faanui SW1L R4 260805_perkin.bmp"), 2000, 2000, 24, 2000)
  .write_bmp_header(f("Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260727_lumos.bmp"), 2048, 1949, 32, 3780)
  .write_bmp_header(f("Comparstic2026 Bora2025 240314 Faanui SW1L R4 A IAEA 260928.bmp"), 22512, 22512, 24, 0)
  # LDIR image and its analyzed image (black with a few coloured particles)
  raw_img <- array(runif(60 * 60 * 3, 0, 0.2), c(60, 60, 3))
  ana <- array(0, c(60, 60, 3)); ana[10:15, 10:15, ] <- rep(c(166, 206, 227) / 255, each = 36)
  ana[30:33, 40:44, ] <- rep(c(251, 154, 153) / 255, each = 20)
  png::writePNG(raw_img, f("Comparstic2026 BORA2025 240314 FAANUI SW1L R4 A Au 260721.png"))
  png::writePNG(ana, f("Comparstic2026 BORA2025 240314 FAANUI SW1L R4 A Au 260721_analyzed.png"))
  # .sam: the Clarity name at byte 112, as in the field file
  writeBin(c(as.raw(c(2, 0, 0, 0, 1, 0, 0, 0, 7, 0, 0, 0, 0x1b, 0, 0, 0)), raw(95),
             charToRaw("Agilent.Clarity.Models"), raw(64)),
           f("Comparstic2026 BORA2025 240314 FAANUI SW1L R4 Au 260721 _(1).sam"))
  d
}

test_that("each kind of file is recognised from its content", {
  .load_classifier()
  d <- .dataset_a_neutral()
  k <- function(x) classify_input_file(file.path(d, x))
  expect_equal(k("t1.csv")$kind, "ftir_table"); expect_true(is.na(k("t1.csv")$role))
  expect_equal(k("t3.csv")$kind, "raman_table")
  expect_equal(k("t4.xlsx")$kind, "ldir_table")
  expect_equal(k("i3.png")$kind, "ldir_analyzed_image")
  expect_equal(k("i2.png")$kind, "image")                  # the raw LDIR scan is not a palette image
  expect_equal(k("notes.md")$kind, "unknown")
  f <- .faanui_headers()
  kf <- function(p) classify_input_file(list.files(f, p, full.names = TRUE))
  expect_equal(kf("lumos\\.bmp$")$role, "ftir_bruker")
  expect_equal(kf("IAEA 260928\\.bmp$")$role, "raman")
  expect_equal(kf("\\.sam$")$kind, "ldir_sam")
  expect_equal(kf("\\.txt$")$kind, "raman_placement")
  expect_equal(kf("perkin\\.xlsx$")$kind, "ftir_table")
})

test_that("dataset A under neutral names: content decides, the rest is asked", {
  .load_classifier()
  d <- .dataset_a_neutral()
  a <- .asker(list("FTIR table t1.csv" = "FTIR (PerkinElmer)",
                   "image is i1.png" = "FTIR (PerkinElmer)", "image is i4.png" = "Raman"))
  r <- assign_input_roles(list.files(d, full.names = TRUE), a$ask)
  p <- lapply(r$paths, basename)
  expect_equal(p$ftir_file, "t1.csv"); expect_equal(p$ftir_bruker_file, "t2.csv")
  expect_equal(p$raman_file, "t3.csv"); expect_equal(p$ldir_file, "t4.xlsx")
  expect_equal(p$ldir_image, "i2.png"); expect_equal(p$ftir_image, "i1.png")
  expect_equal(p$raman_image, "i4.png")
  # The analyzed image is paired with its raw image by size, so its path is passed on
  expect_equal(basename(r$config$ldir_processed_image_path), "i3.png")
  # Asked once for the FTIR tables (the second follows) and once per plain PNG
  expect_length(a$asked(), 3)
  expect_true(any(grepl("not used .*notes.md", r$lines)))
})

test_that("the Faanui folder: one question, which Raman table", {
  .load_classifier()
  f <- .faanui_headers()
  a <- .asker(list("Several Raman tables" =
                     "Comparstic2026 Bora2025 240314 Faanui SW1L R4 A IAEA 260924.csv"))
  r <- assign_input_roles(list.files(f, full.names = TRUE), a$ask)
  p <- lapply(r$paths, basename)
  expect_equal(a$asked(), "Several Raman tables: which one is this run's?")
  expect_match(p$ftir_bruker_file, "lumos\\.csv$")       # paired with the 32-bit Lumos image
  expect_match(p$ftir_bruker_image, "lumos\\.bmp$")
  expect_match(p$ftir_file, "perkin\\.xlsx$")
  expect_match(p$ftir_image, "perkin\\.bmp$")
  expect_match(p$raman_file, "IAEA 260924\\.csv$")
  expect_match(p$raman_image, "260928\\.bmp$")           # a different date than its .txt
  expect_match(p$ldir_file, "Au 260721\\.xlsx$")
  expect_match(p$ldir_image, "Au 260721\\.png$")
  expect_match(basename(r$config$ldir_sam_path), "\\.sam$")
  expect_match(basename(r$config$raman_image_metadata), "\\.txt$")
  # The raw LDIR image has the analyzed image's name: found by the pipeline itself
  expect_null(r$config$ldir_processed_image_path)
  expect_true(any(grepl("^not used .*STJapan", r$lines)))
})

test_that("two candidates for a side file are asked; a side file without its table is not used", {
  .load_classifier()
  f <- .faanui_headers()
  file.copy(list.files(f, "\\.sam$", full.names = TRUE), file.path(f, "second.sam"))
  a <- .asker(list("Several Raman" = "x", "Several LDIR project files" = "second.sam"))
  r <- assign_input_roles(list.files(f, full.names = TRUE), a$ask)
  expect_equal(basename(r$config$ldir_sam_path), "second.sam")
  # Without an LDIR table, the .sam and LDIR images are listed as not used
  g <- .faanui_headers()
  unlink(list.files(g, "Au 260721\\.xlsx$", full.names = TRUE))
  r <- assign_input_roles(list.files(g, full.names = TRUE), .asker(list("Several Raman" = "x"))$ask)
  expect_null(r$config$ldir_sam_path); expect_null(r$paths$ldir_image)
  expect_true(any(grepl("no LDIR table", r$lines)))
})

test_that("a segmented PerkinElmer scan is one FTIR (PerkinElmer) input", {
  .load_classifier()
  d <- withr::local_tempdir()
  a <- file.path(REPO_ROOT, "examples", "dataset_A")
  for (k in 1:3) {
    file.copy(file.path(a, "FTIR_perkin.csv"), file.path(d, sprintf("scan_M%d.csv", k)))
    .write_bmp_header(file.path(d, sprintf("scan_M%d.bmp", k)), 500, 500, 24, 0)
  }
  file.copy(file.path(a, "FTIR_bruker.csv"), file.path(d, "other.csv"))
  file.copy(file.path(a, "Raman_data.csv"), file.path(d, "r.csv"))
  a2 <- .asker()
  r <- assign_input_roles(list.files(d, full.names = TRUE), a2$ask)
  expect_equal(basename(r$paths$ftir_file), "scan_M1.csv")
  expect_equal(basename(r$paths$ftir_image), "scan_M1.bmp")
  # The other FTIR table is then the Bruker one, without a question
  expect_equal(basename(r$paths$ftir_bruker_file), "other.csv")
  expect_length(a2$asked(), 0)
})

# The Faanui folder plus its Perkin_segmented subfolder (3 segments, header
# only), named as the Spotlight exports them: the images carry a different
# name before M<k> than the tables
.faanui_with_segments <- function(envir = parent.frame()) {
  f <- .faanui_headers(envir)
  s <- file.path(f, "Perkin_segmented"); dir.create(s)
  hdr <- readLines(list.files(f, "lumos\\.csv$", full.names = TRUE), n = 1)
  for (k in 1:3) {
    writeLines(hdr, file.path(s, sprintf("Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260805M%d.csv", k)))
    .write_bmp_header(file.path(s, sprintf("Average Abs.( Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260805 )M%d.bmp", k)),
                      3247, 2165, 24, 2000)
  }
  f
}

test_that("a segmented scan in a subfolder is found and joins the selection", {
  .load_classifier()
  f <- .faanui_with_segments()
  sel <- list.files(f, full.names = TRUE, include.dirs = FALSE)
  sel <- sel[!dir.exists(sel)]
  found <- find_segment_scans(sel)
  expect_length(found, 6)
  expect_true(all(dirname(found) == file.path(f, "Perkin_segmented")))
  expect_length(find_segment_scans(c(sel, found)), 0)      # already selected: not added again
})

test_that("the operator chooses between the segmented scan and the single PerkinElmer table", {
  .load_classifier()
  f <- .faanui_with_segments()
  sel <- list.files(f, full.names = TRUE); sel <- sel[!dir.exists(sel)]
  all_files <- c(sel, find_segment_scans(sel))
  raman <- "Comparstic2026 Bora2025 240314 Faanui SW1L R4 A IAEA 260924.csv"
  # The segmented scan
  a <- .asker(list("Several Raman" = raman,
                   "which input is this run's" = "segmented scan Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260805* (3 segments, folder Perkin_segmented)"))
  r <- assign_input_roles(all_files, a$ask)
  expect_equal(basename(r$paths$ftir_file), "Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260805M1.csv")
  expect_equal(basename(r$paths$ftir_image),
               "Average Abs.( Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260805 )M1.bmp")
  expect_equal(sum(grepl("^FTIR \\(PerkinElmer\\) image .*\\)M[123]\\.bmp", r$lines)), 3)
  expect_match(r$paths$ftir_bruker_file, "lumos\\.csv$")
  expect_true(any(grepl("^not used .*perkin\\.xlsx.*segmented scan is used", r$lines)))
  expect_true(any(grepl("^not used .*perkin\\.bmp", r$lines)))
  expect_equal(a$asked(), c("Several Raman tables: which one is this run's?",
                            "FTIR (PerkinElmer): which input is this run's?"))
  # The single table
  b <- .asker(list("Several Raman" = raman,
                   "which input is this run's" = "Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260805_perkin.xlsx"))
  r <- assign_input_roles(all_files, b$ask)
  expect_match(r$paths$ftir_file, "perkin\\.xlsx$")
  expect_match(r$paths$ftir_image, "perkin\\.bmp$")
  expect_equal(sum(grepl("^not used .*M[123]\\.(csv|bmp).*another FTIR \\(PerkinElmer\\) input", r$lines)), 6)
})

test_that("segment tables never take another PerkinElmer image", {
  .load_classifier()
  f <- .faanui_with_segments()
  unlink(list.files(file.path(f, "Perkin_segmented"), "\\.bmp$", full.names = TRUE))
  sel <- list.files(f, full.names = TRUE); sel <- sel[!dir.exists(sel)]
  a <- .asker(list("Several Raman" = "Comparstic2026 Bora2025 240314 Faanui SW1L R4 A IAEA 260924.csv",
                   "which input is this run's" = "segmented scan Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260805* (3 segments, folder Perkin_segmented)"))
  r <- assign_input_roles(c(sel, find_segment_scans(sel)), a$ask)
  expect_match(r$paths$ftir_file, "M1\\.csv$")
  expect_null(r$paths$ftir_image)                         # not the full _perkin.bmp
  expect_true(any(grepl("^not used .*perkin\\.bmp.*own segment images", r$lines)))
  expect_true(any(grepl("segment images .* were not found", r$notes)))
})

test_that("the OPUS side file is read, recognised and given to the Bruker image", {
  .load_classifier()
  sys.source(file.path(REPO_ROOT, "R", "ftir_image_placement.R"), envir = globalenv())
  f <- .faanui_headers()
  opus <- file.path(f, "Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260727_lumos.txt")
  writeLines(c("OPUS image placement (Bruker Lumos)", "Block \"Bitmap\":",
               "PixelSizeX: 7,907902", "PixelSizeY = 7.908996", "Pos. X: 6110.180843",
               "Pos. Y: 604.290875", "Size X: 2048", "Size Y: 1949",
               "Map Origin X: 49564", "Map Origin Y\t6050.38"), opus)
  v <- read_opus_placement(opus)
  expect_equal(v$pixel_size_x_um, 7.907902)               # decimal comma
  expect_equal(v$map_origin_y_um, 6050.38)                 # tab separator
  expect_equal(v$size_x_px, 2048)
  # Exactly the values the config used to carry: the same extent
  ext <- ftir_extent_from_opus(list(opus_ftir_bruker_image = v), "ftir_bruker_image", 2048, 1949)
  expect_equal(ext$xmin, 6110.180843 * 7.907902 - 49564, tolerance = 1e-9)
  expect_equal(find_opus_placement(file.path(f, "Comparstic2026 BORA2025 240314 Faanui SW1L R4 A 260727_lumos.bmp")), opus)
  # The template, not filled in, is not an OPUS file
  expect_null(read_opus_placement(file.path(REPO_ROOT, "inst", "templates", "opus_placement.txt")))
  # The one-dialog input: recognised, and not mistaken for the WITec file
  expect_equal(classify_input_file(opus)$kind, "opus_placement")
  r <- assign_input_roles(list.files(f, full.names = TRUE),
                          .asker(list("Several Raman" = "Comparstic2026 Bora2025 240314 Faanui SW1L R4 A IAEA 260924.csv"))$ask)
  expect_equal(r$config$ftir_bruker_opus_path, opus)
  expect_match(basename(r$config$raman_image_metadata), "IAEA 260924\\.txt$")
  expect_true(any(grepl("^FTIR \\(Bruker\\) OPUS values .*lumos\\.txt", r$lines)))
})

test_that("a BMP over 100 MB is the Raman image, whatever its header", {
  .load_classifier()
  d <- withr::local_tempdir()
  big <- file.path(d, "scan.bmp"); small <- file.path(d, "small.bmp")
  .write_bmp_header(big, 2000, 2000, 32, 3780)     # a header that would say Bruker
  .write_bmp_header(small, 2000, 2000, 32, 3780)
  con <- file(big, "r+b"); seek(con, 100e6 + 1, rw = "write"); writeBin(as.raw(0), con); close(con)
  expect_equal(classify_input_file(big)$role, "raman")
  expect_match(classify_input_file(big)$reason, "100 MB")
  expect_equal(classify_input_file(small)$role, "ftir_bruker")
})

test_that("a lone unclaimed PNG is the LDIR image (only Clarity exports PNG)", {
  .load_classifier()
  d <- .dataset_a_neutral()
  file.remove(file.path(d, c("i1.png", "i3.png", "i4.png")))   # no analyzed image to pair it
  a <- .asker(list("FTIR table t1.csv" = "FTIR (PerkinElmer)"))
  r <- assign_input_roles(list.files(d, full.names = TRUE), a$ask)
  expect_equal(basename(r$paths$ldir_image), "i2.png")
  expect_true(any(grepl("^LDIR image +i2\\.png .*only LDIR exports PNG", r$lines)))
  expect_false(any(grepl("i2.png", a$asked(), fixed = TRUE)))
  # Two unclaimed PNGs: the rule cannot tell, the operator is asked
  file.copy(file.path(REPO_ROOT, "examples", "dataset_A", "FTIR_image.png"), file.path(d, "i1.png"))
  a2 <- .asker(list("FTIR table t1.csv" = "FTIR (PerkinElmer)", "image is i1.png" = "FTIR (PerkinElmer)",
                    "image is i2.png" = "LDIR"))
  r2 <- assign_input_roles(list.files(d, full.names = TRUE), a2$ask)
  expect_true(any(grepl("image is i2.png", a2$asked(), fixed = TRUE)))
  expect_equal(basename(r2$paths$ldir_image), "i2.png")
})

test_that("a Bruker image kept as PNG is found by the OPUS placement next to it", {
  .load_classifier()
  sys.source(file.path(REPO_ROOT, "R", "ftir_image_placement.R"), envir = globalenv())
  d <- .dataset_a_neutral()
  a <- file.path(REPO_ROOT, "examples", "dataset_A")
  file.copy(file.path(a, "FTIR_bruker_image.png"), file.path(d, "i5.png"))
  file.copy(file.path(a, "FTIR_bruker_image.txt"), file.path(d, "i5.txt"))
  file.copy(file.path(a, "FTIR_bruker_image.png"), file.path(d, "i6.png"))  # same image, no OPUS file
  ans <- .asker(list("FTIR table t1.csv" = "FTIR (PerkinElmer)",
                     "image is i1.png" = "FTIR (PerkinElmer)", "image is i4.png" = "Raman"))
  r <- assign_input_roles(list.files(d, full.names = TRUE), ans$ask)
  p <- lapply(r$paths, basename)
  expect_equal(p$ftir_bruker_image, "i5.png")
  expect_equal(basename(r$config$ftir_bruker_opus_path), "i5.txt")
  expect_true(any(grepl("^FTIR \\(Bruker\\) image +i5\\.png .*OPUS placement i5\\.txt", r$lines)))
  # Not mistaken for the PerkinElmer or the Raman image
  expect_equal(p$ftir_image, "i1.png"); expect_equal(p$raman_image, "i4.png")
  # The image size alone does not decide: the identical copy without its OPUS
  # file is not taken (every slot is filled, so it is not even asked about)
  expect_true(any(grepl("not used +i6\\.png", r$lines)))
  expect_false(any(grepl("i5.png|i6.png", ans$asked())))
  # The OPUS pairing outranks a misleading file name
  file.rename(file.path(d, "i5.png"), file.path(d, "raman_scan.png"))
  file.rename(file.path(d, "i5.txt"), file.path(d, "raman_scan.txt"))
  r2 <- assign_input_roles(list.files(d, full.names = TRUE), ans$ask)
  expect_equal(basename(r2$paths$ftir_bruker_image), "raman_scan.png")
})

test_that("OPUS values: side file over the default, values set for the run over the side file", {
  sys.source(file.path(REPO_ROOT, "R", "ftir_image_placement.R"), envir = globalenv())
  def  <- make_config()[["opus_ftir_bruker_image"]]
  file <- list(pixel_size_x_um = 7.5, pixel_size_y_um = 7.5, pos_x_px = 1, pos_y_px = 1,
               map_origin_x_um = 0, map_origin_y_um = 0)
  own  <- utils::modifyList(def, list(map_origin_x_um = 1))
  expect_equal(def$size_x_px, 2048)                                   # the Faanui default is set
  expect_equal(choose_opus_values(def, def, file)$source, "file")
  expect_identical(choose_opus_values(def, def, file)$values, file)
  expect_equal(choose_opus_values(def, def, NULL)$source, "default")
  expect_equal(choose_opus_values(own, def, file)$source, "config")
  expect_equal(choose_opus_values(NULL, def, file)$source, "file")
  expect_equal(choose_opus_values(NULL, def, NULL)$source, "none")
})
