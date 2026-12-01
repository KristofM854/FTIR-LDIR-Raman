# tools/quality_sensitivity.R: one instrument's cutoff moves at a time.

local({
  for (m in c("08_agreement.R", "08b_material_map.R", "align_and_match.R", "detection_rates.R"))
    sys.source(file.path(REPO_ROOT, "R", m), envir = globalenv())
  sys.source(file.path(REPO_ROOT, "tools", "quality_sensitivity.R"), envir = globalenv())
})

test_that("a shift moves only the chosen instrument's cutoff, also between the two FTIRs", {
  cfg <- make_config()
  mk <- function(q) data.frame(particle_id = seq_along(q), quality = q, material = "PET",
                               stringsAsFactors = FALSE)
  al <- list(ftir_perkin = mk(c(0.68, 0.72, 0.77)), ftir_bruker = mk(c(0.68, 0.72, 0.77)),
             raman = mk(c(66, 72, 80)))
  pass <- function(a, role) quality_passes(a[[role]], role, cfg)
  up <- .qs_shift(al, "ftir_bruker", 0.05, cfg)          # Bruker cutoff 0.75
  expect_identical(pass(up, "ftir_bruker"), c(FALSE, FALSE, TRUE))
  expect_identical(pass(up, "ftir_perkin"), c(FALSE, TRUE, TRUE))   # PerkinElmer unchanged
  down <- .qs_shift(al, "raman", -5, cfg)                 # Raman cutoff 65
  expect_identical(pass(down, "raman"), c(TRUE, TRUE, TRUE))
  expect_identical(.qs_shift(al, "raman", 0, cfg), al)
  expect_identical(.qs_scale_step("raman"), 5)
  expect_identical(.qs_scale_step("ldir"), 0.05)
})

test_that("LDIR identifications are relabelled at the shifted cutoff", {
  cfg <- make_config()                                    # LDIR cutoff 0.85
  ldir <- data.frame(particle_id = 1:3, quality = c(0.82, 0.87, 0.92),
                     material = c("unknown", "PET", "PET"),
                     identification_raw = c("PE", "PET", "PET"), stringsAsFactors = FALSE)
  low <- .qs_shift(list(ldir = ldir), "ldir", -0.05, cfg)$ldir   # cutoff 0.80
  expect_identical(low$material, c("PE", "PET", "PET"))
  high <- .qs_shift(list(ldir = ldir), "ldir", 0.05, cfg)$ldir   # cutoff 0.90
  expect_identical(high$material, c("unknown", "unknown", "PET"))
})
