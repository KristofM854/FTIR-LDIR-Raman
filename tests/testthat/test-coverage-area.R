# "Outside the area" (R/detection_rates.R): the area an instrument covered is
# its image, mapped into the shared frame with its transform, not the convex
# hull of its particles, which on a sparse filter is much smaller than the scan.

local({
  for (m in c("08_agreement.R", "08b_material_map.R", "align_and_match.R", "detection_rates.R"))
    sys.source(file.path(REPO_ROOT, "R", m), envir = globalenv())
})

# A sparse filter: the Raman particles cover only x, y = 0..1000 um of an image
# spanning -2000..3000 um (its own frame); the shared frame is the Raman frame
# shifted by -100 um. LDIR has a true miss at (2000, 2000) (outside the Raman
# particles' hull, inside the image) and a particle outside the image.
.sparse_filter <- function() {
  mk <- function(ids, x, y, q, extra = 0) data.frame(
    particle_id = ids, x_um = x + extra, y_um = y + extra, x_aligned = x, y_aligned = y,
    feret_max_um = 100, major_um = 100, quality = q, material = "PET",
    stringsAsFactors = FALSE)
  raman <- mk(paste0("R", 1:5), c(0, 1000, 0, 1000, 500) - 100, c(0, 0, 1000, 1000, 500) - 100,
              90, extra = 100)
  ldir <- mk(c(paste0("L", 1:5), "L_miss", "L_out"),
             c(c(0, 1000, 0, 1000, 500) - 100 + 3, 2000, 3500),
             c(c(0, 0, 1000, 1000, 500) - 100 + 2, 2000, 3500), 0.95)
  m <- data.frame(ldir_particle_id = paste0("L", 1:5), raman_particle_id = paste0("R", 1:5),
                  pair_type = "primary", p_true = 0.99, stringsAsFactors = FALSE)
  img <- new_image_object("raman", "raman.png", width_px = 500, height_px = 500,
                          pixel_size_um = 10, origin_px = c(200, 300), provenance = "registration")
  list(aligned = list(raman = raman, ldir = ldir), matches = list(ldir_raman = m), img = img)
}

test_that("a miss outside the particle hull but inside the image is a miss, not outside", {
  f <- .sparse_filter()
  cfg <- make_config()
  areas <- suppressMessages(coverage_areas(f$aligned, list(raman = f$img)))
  expect_identical(areas$raman$source, "image")
  expect_identical(areas$ldir$source, "hull")              # LDIR has no image here
  # the image corners mapped into the shared frame (own frame - 100 um)
  expect_equal(range(areas$raman$x), c(-2100, 2900), tolerance = 1e-9)
  expect_equal(range(areas$raman$y), c(-2100, 2900), tolerance = 1e-9)

  st <- function(ps, id) ps$status[ps$of == "ldir" & ps$particle_id == id]
  hull <- partner_status(f$aligned, f$matches, cfg, gates = list(ldir_raman = 20))
  img  <- partner_status(f$aligned, f$matches, cfg, gates = list(ldir_raman = 20), areas = areas)
  expect_equal(st(hull, "L_miss"), "outside_area")         # the old behaviour
  expect_equal(st(img, "L_miss"), "not_found")
  expect_equal(st(img, "L_out"), "outside_area")
  expect_equal(st(img, "L1"), "matched")

  # The miss now counts: 6 LDIR particles in Raman's area, 5 found
  rate <- function(d) d[d$of == "ldir" & d$found_by == "raman" & d$group == "all" &
                          d$size_class == "all sizes", ]
  d_hull <- suppressMessages(detection_rates(f$aligned, f$matches, cfg, gates = list(ldir_raman = 20)))
  d_img  <- suppressMessages(detection_rates(f$aligned, f$matches, cfg, gates = list(ldir_raman = 20),
                                             areas = areas))
  expect_equal(c(rate(d_hull)$n_base, rate(d_hull)$n_found), c(5, 5))
  expect_equal(c(rate(d_img)$n_base, rate(d_img)$n_found), c(6, 5))
  expect_equal(rate(d_img)$found_by_area, "image")
  expect_equal(unique(d_img$found_by_area[d_img$found_by == "ldir"]), "hull")
})

test_that("an image placed from the particle extent falls back to the hull", {
  f <- .sparse_filter()
  f$img$provenance <- "particle_extent_approx"
  expect_message(areas <- coverage_areas(f$aligned, list(raman = f$img)), "approximately")
  expect_identical(areas$raman$source, "hull")
  ps <- partner_status(f$aligned, f$matches, make_config(), gates = list(ldir_raman = 20),
                       areas = areas)
  expect_equal(ps$status[ps$particle_id == "L_miss"], "outside_area")
})

test_that("an image's data region, when recorded, bounds the area", {
  f <- .sparse_filter()
  f$img$data_region_px <- c(0, 400, 0, 400)                # cols / rows of the raster
  areas <- suppressMessages(coverage_areas(f$aligned, list(raman = f$img)))
  # cols 0..400 -> x -2000..2000 (own) -> -2100..1900; rows 0..400 -> y 3000..-1000 -> 2900..-1100
  expect_equal(range(areas$raman$x), c(-2100, 1900), tolerance = 1e-9)
  expect_equal(range(areas$raman$y), c(-1100, 2900), tolerance = 1e-9)
})

# LDIR scans a circle (the filter) about its image origin: a full-field image's
# corners lie outside the scan, so the LDIR area is the circle clipped to the image.
.full_field_ldir <- function() {
  mk <- function(ids, x, y, q, shift = 0) data.frame(
    particle_id = ids, x_um = x, y_um = y, x_aligned = x + shift, y_aligned = y + shift,
    feret_max_um = 100, major_um = 100, quality = q, material = "PET", stringsAsFactors = FALSE)
  ldir <- mk(paste0("L", 1:4), c(-3000, 3000, 0, 1000), c(-3000, 0, 3000, 1000), 0.95, shift = 50)
  # Raman (the frame): R_corner inside the LDIR image but outside its 13 mm scan
  # circle (8.5 mm from the centre); R_miss inside the circle, nothing of LDIR there
  raman <- mk(c("R1", "R2", "R3", "R4", "R_corner", "R_miss"),
              c(-2950, 3050, 50, 1050, 6050, 4050), c(-2950, 50, 3050, 1050, 6050, 50), 90)
  m <- data.frame(ldir_particle_id = paste0("L", 1:4), raman_particle_id = paste0("R", 1:4),
                  pair_type = "primary", p_true = 0.99, stringsAsFactors = FALSE)
  img <- new_image_object("ldir", "ldir.png", width_px = 1300, height_px = 1300,
                          pixel_size_um = 10, origin_px = c(650, 650),
                          provenance = "processed_full_image")
  list(aligned = list(raman = raman, ldir = ldir), matches = list(ldir_raman = m), img = img)
}

test_that("LDIR: a particle in a corner of a full-field image is outside the scan circle", {
  f <- .full_field_ldir()
  cfg <- make_config()
  areas <- suppressMessages(coverage_areas(f$aligned, list(ldir = f$img),
                                           ldir_scan_diameter_um = 13000))
  expect_identical(areas$ldir$source, "image")
  expect_match(areas$ldir$note, "13000 um scan circle")
  # the circle (radius 6500 um, centre = image origin) in the shared frame (+50 um)
  rr <- sqrt((areas$ldir$x - 50)^2 + (areas$ldir$y - 50)^2)
  expect_true(all(abs(rr - 6500) < 1e-6))
  st <- function(ps, id) ps$status[ps$of == "raman" & ps$particle_id == id]
  rect <- suppressMessages(coverage_areas(f$aligned, list(ldir = f$img)))   # the image only
  ps_rect <- partner_status(f$aligned, f$matches, cfg, gates = list(ldir_raman = 20), areas = rect)
  ps_circ <- partner_status(f$aligned, f$matches, cfg, gates = list(ldir_raman = 20), areas = areas)
  expect_equal(st(ps_rect, "R_corner"), "not_found")        # counted as an LDIR miss before
  expect_equal(st(ps_circ, "R_corner"), "outside_area")
  expect_equal(st(ps_circ, "R_miss"), "not_found")          # a real miss stays one
  d <- suppressMessages(detection_rates(f$aligned, f$matches, cfg, gates = list(ldir_raman = 20),
                                        areas = areas))
  r <- d[d$of == "raman" & d$found_by == "ldir" & d$group == "all" & d$size_class == "all sizes", ]
  expect_equal(c(r$n_base, r$n_found), c(5, 4))             # R_corner not in the base
})

test_that("LDIR: an image cropped inside the scan circle keeps its rectangle", {
  f <- .full_field_ldir()
  # dataset A's case: a 4.8 mm overlay, well inside the 13 mm scan
  f$img <- new_image_object("ldir", "ldir.png", width_px = 1002, height_px = 1002,
                            pixel_size_um = 4.816, origin_px = c(501, 501),
                            provenance = "excel_area_scale")
  a_circ <- suppressMessages(coverage_areas(f$aligned, list(ldir = f$img), ldir_scan_diameter_um = 13000))
  a_rect <- suppressMessages(coverage_areas(f$aligned, list(ldir = f$img)))
  expect_equal(range(a_circ$ldir$x), range(a_rect$ldir$x), tolerance = 1e-9)
  expect_equal(range(a_circ$ldir$y), range(a_rect$ldir$y), tolerance = 1e-9)
  shoelace <- function(a) abs(sum(a$x * c(a$y[-1], a$y[1]) - c(a$x[-1], a$x[1]) * a$y)) / 2
  expect_equal(shoelace(a_circ$ldir), shoelace(a_rect$ldir), tolerance = 1e-9)
})

test_that("the circle is clipped to the image exactly", {
  sq <- function(a) list(c(-a, a), c(-a, a))
  area <- function(p) abs(sum(p$x_um * c(p$y_um[-1], p$y_um[1]) - c(p$x_um[-1], p$x_um[1]) * p$y_um)) / 2
  circ <- .circle_polygon(1, n = 3600L)
  # box inside the circle: the box; circle inside the box: the circle
  b <- sq(0.5); expect_equal(area(.clip_to_box(circ, b[[1]], b[[2]])), 1, tolerance = 1e-9)
  b <- sq(2);   expect_equal(area(.clip_to_box(circ, b[[1]], b[[2]])), pi, tolerance = 1e-5)
  # square of half-width 0.8 cut by the unit circle: area = 4 x the clipped quadrant,
  # computed by integration
  quad <- stats::integrate(function(x) pmin(0.8, sqrt(pmax(0, 1 - x^2))), 0, 0.8)$value
  b <- sq(0.8); expect_equal(area(.clip_to_box(circ, b[[1]], b[[2]])), 4 * quad, tolerance = 1e-5)
  expect_null(.clip_to_box(circ, c(2, 3), c(2, 3)))        # no overlap
})
