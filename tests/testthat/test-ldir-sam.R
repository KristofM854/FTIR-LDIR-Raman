# LDIR particle outlines from the Clarity project file (.sam): the reader
# (R/ldir_sam.R) and the exact join. The .sam here is synthetic, written in
# the record layout decoded from a real file (header comment of ldir_sam.R).

local({
  for (m in c("01c_ingest_ldir.R", "ftir_image_placement.R", "ldir_sam.R"))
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
