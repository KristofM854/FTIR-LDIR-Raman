# LDIR particle outlines from the Clarity project file (.sam): the reader
# (R/ldir_sam.R) and the exact join. The .sam here is synthetic, written in
# the record layout decoded from a real file (header comment of ldir_sam.R).

local({
  for (m in c("01_ingest.R", "01c_ingest_ldir.R", "ftir_image_placement.R", "ldir_sam.R"))
    sys.source(file.path(REPO_ROOT, "R", m), envir = globalenv())
})

.sam_record <- function(id, x, y, area, w, h) {
  i32 <- function(v) writeBin(as.integer(v), raw(), size = 4, endian = "little")
  f64 <- function(v) writeBin(as.double(v), raw(), size = 8, endian = "little")
  f32 <- function(v) writeBin(as.double(v), raw(), size = 4, endian = "little")
  c(as.raw(0x31), charToRaw("Clarity.Models"), charToRaw(LDIR_SAM_PARTICLE_CLASS),
    i32(8), as.raw(sample(0:255, 16, TRUE)), as.raw(nchar(id)), charToRaw(id),
    i32(1234), f64(41.6), as.raw(rep(0, 8)), i32(length(x)), i32(0),
    f32(as.vector(rbind(x, y))), f64(area), f64(w), f64(h), as.raw(sample(0:255, 40, TRUE)))
}
# Rectangle outline (boundary pixels), x0..x1 by y0..y1, y counted from the bottom
.rect <- function(x0, x1, y0, y1) list(x = c(x0:x1, rep(x1, y1 - y0), x1:x0, rep(x0, y1 - y0)),
                                       y = c(rep(y0, x1 - x0 + 1), (y0 + 1):y1, rep(y1, x1 - x0 + 1), y1:(y0 + 1)))

test_that("the .sam reader decodes ID, outline and sizes; repeated IDs start a new group", {
  set.seed(1)
  r1 <- .rect(337, 467, 1884, 1920); r2 <- .rect(1580, 1632, 2108, 2156)
  b <- c(as.raw(sample(0:255, 500, TRUE)),
         .sam_record("A1", r1$x, r1$y, 39300, 650, 180), as.raw(sample(0:255, 300, TRUE)),
         .sam_record("A2", r2$x, r2$y, 30437.5, 178, 291),
         .sam_record("A1", r1$x, r1$y, 39300, 650, 180))           # a second analysis
  f <- withr::local_tempfile(fileext = ".sam"); writeBin(b, f)
  s <- read_ldir_sam_particles(f, chunk_mb = 0.0005)               # records across chunk borders
  expect_equal(s$particle_id, c("A1", "A2", "A1"))
  expect_equal(s$group, c(1L, 1L, 2L))
  expect_equal(c(s$x_min[1], s$x_max[1], s$y_min[1], s$y_max[1]), c(337, 467, 1884, 1920))
  expect_equal(s$area_um2[1:2], c(39300, 30437.5))
  expect_equal(c(s$width_um[1], s$height_um[1]), c(650, 180))
  expect_equal(s$x_px[1], 402, tolerance = 0.01)
  expect_equal(s$y_px[1], 1902, tolerance = 0.01)
})

test_that("each row is placed at its own outline, scaled by the file's areas", {
  set.seed(2)
  W <- 1000; H <- 800
  # Three particles as rectangles of known pixel area, 5 um/px (area um^2 = 25 x px^2);
  # a second analysis with other areas (a later re-analysis of the scan)
  r <- list(A1 = .rect(100, 139, 600, 619), A2 = .rect(500, 529, 100, 149), A3 = .rect(800, 809, 400, 409))
  px_area <- function(q) { x <- q$x; y <- q$y; abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y)) / 2 }
  recs <- unlist(lapply(names(r), function(id)
    list(.sam_record(id, r[[id]]$x, r[[id]]$y, 25 * px_area(r[[id]]), 1, 1))), recursive = FALSE)
  recs2 <- unlist(lapply(names(r), function(id)
    list(.sam_record(id, r[[id]]$x, r[[id]]$y, 3 * 25 * px_area(r[[id]]), 1, 1))), recursive = FALSE)
  f <- withr::local_tempfile(fileext = ".sam")
  writeBin(c(as.raw(sample(0:255, 300, TRUE)), unlist(recs2), unlist(recs)), f)
  sam <- read_ldir_sam_particles(f)
  ex <- data.frame(particle_id = c("A3", "A1", "A2"),
                   area_um2 = 25 * sapply(r[c("A3", "A1", "A2")], px_area))
  j <- suppressMessages(place_ldir_by_sam(ex, sam, img_w = W, img_h = H))
  expect_equal(attr(j, "scale_um_per_px"), 5)
  expect_true(all(j$coord_source == "sam"))
  # Frame of the image paths: 1-based column, row from the top, (0, 0) at the
  # image centre, y up -> x = (x_px + 1 - W/2) * s, y = (y_px - H/2) * s
  k <- match(ex$particle_id, sam$particle_id[sam$group == 2])
  s2 <- sam[sam$group == 2, ]
  expect_equal(j$x_um, (s2$x_px[k] + 1 - W / 2) * 5)
  expect_equal(j$y_um, (s2$y_px[k] - H / 2) * 5)
  expect_equal(j$image_area_um2, ex$area_um2)              # analysis 2 chosen (areas fit)
  expect_equal(j$image_feret_um[2], sqrt(39^2 + 19^2) * 5) # A1: corner to corner
  ci <- attr(j, "circle_info")
  expect_equal(c(ci$cx_px, ci$cy_px, ci$width, ci$height, ci$scale_um_per_px), c(W / 2, H / 2, W, H, 5))
  expect_true(ci$detected)
  # The outlines in the same frame as x_um / y_um
  ol <- attr(j, "outlines")
  expect_equal(range(ol$x_um[ol$particle_id == "A1"]), (c(100, 139) + 1 - W / 2) * 5)
  expect_equal(range(ol$y_um[ol$particle_id == "A1"]), (c(600, 619) - H / 2) * 5)
  # The records for the viewer: one per particle of the chosen analysis
  expect_equal(nrow(attr(j, "particles")), 3L)
  # A .sam of another scan (areas do not match): not used
  bad <- ex; bad$area_um2 <- bad$area_um2 * 7
  expect_null(suppressMessages(place_ldir_by_sam(bad, sam, W, H)))
  # Outlines outside the image: a warning (wrong image for this scan?)
  expect_message(place_ldir_by_sam(ex, sam, img_w = 300, img_h = 300), "outside the 300 x 300 px")
})

# An exported LDIR image can be turned against the .sam (PP A: a quarter turn).
# The positions stay the .sam's; the turn is measured and recorded for the viewer.
test_that("an LDIR image turned or mirrored against the .sam is detected and recorded", {
  sam_f <- file.path(REPO_ROOT, "examples", "dataset_A", "LDIR_data.sam")
  img_f <- file.path(REPO_ROOT, "examples", "dataset_A", "LDIR_image.png")
  skip_if_not(file.exists(sam_f) && file.exists(img_f))
  sys.source(file.path(REPO_ROOT, "shiny_app", "global.R"), envir = env <- new.env())
  sam <- read_ldir_sam_particles(sam_f)
  ex  <- suppressMessages(ingest_ldir(file.path(REPO_ROOT, "examples", "dataset_A", "LDIR_data.xlsx")))
  img <- png::readPNG(img_f)
  place <- function(im) suppressMessages(place_ldir_by_sam(ex, sam, img_w = dim(im)[2],
                                                           img_h = dim(im)[1], img = im))
  ref <- place(img)
  expect_equal(attr(ref, "circle_info")$image_turn_deg, 0L)
  expect_false(attr(ref, "circle_info")$image_flip_y)
  # the image as Clarity would export it turned: mirrored (y), then rotated ccw
  for (deg in c(90L, 180L, 270L)) for (flip in c(FALSE, TRUE)) {
    turned <- env$rotate_raster_view(env$flip_raster_view(img, flip), deg)
    j <- place(turned)
    ci <- attr(j, "circle_info")
    expect_equal(j$x_um, ref$x_um)                         # positions: the .sam's
    expect_equal(j$y_um, ref$y_um)
    # the viewer turns the image back onto the particles
    expect_equal(env$turn_ldir_raster(turned, ci), img, info = paste(deg, flip))
  }
  # the PP A case is logged
  turned <- env$rotate_raster_view(img, 90L)
  expect_message(place_ldir_by_sam(ex, sam, dim(turned)[2], dim(turned)[1], img = turned),
                 "turned 90 deg counter-clockwise")
  # a featureless image: the turn cannot be told, taken as not turned
  flat <- array(0.1, dim(img))
  expect_message(j <- place_ldir_by_sam(ex, sam, dim(img)[2], dim(img)[1], img = flat),
                 "Could not tell")
  expect_equal(attr(j, "circle_info")$image_turn_deg, 0L)
})

test_that("tools find the .sam next to the LDIR Excel (ldir_place_from_sam)", {
  src <- file.path(REPO_ROOT, "examples", "dataset_A")
  skip_if_not(file.exists(file.path(src, "LDIR_data.sam")))
  d <- withr::local_tempdir()
  file.copy(file.path(src, c("LDIR_data.xlsx", "LDIR_image.png", "LDIR_data.sam")), d)
  ex <- suppressMessages(ingest_ldir(file.path(d, "LDIR_data.xlsx")))
  j <- suppressMessages(ldir_place_from_sam(ex, file.path(d, "LDIR_image.png"),
                                            list(ldir_path = file.path(d, "LDIR_data.xlsx"))))
  expect_true(all(j$coord_source == "sam"))
  expect_equal(attr(j, "scale_um_per_px"), 5, tolerance = 1e-4)
  # no .sam, or two: not used (the tool falls back to the image)
  file.copy(file.path(d, "LDIR_data.sam"), file.path(d, "other.sam"))
  expect_message(j2 <- ldir_place_from_sam(ex, file.path(d, "LDIR_image.png"),
                                           list(ldir_path = file.path(d, "LDIR_data.xlsx"))),
                 "2 .sam files")
  expect_null(j2)
  unlink(file.path(d, c("LDIR_data.sam", "other.sam")))
  expect_null(suppressMessages(ldir_place_from_sam(ex, file.path(d, "LDIR_image.png"),
                                                   list(ldir_path = file.path(d, "LDIR_data.xlsx")))))
})
