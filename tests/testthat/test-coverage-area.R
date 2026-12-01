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
