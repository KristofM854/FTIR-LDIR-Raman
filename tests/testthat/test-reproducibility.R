# Intra-instrument reproducibility engine: registration, spatial linking,
# consensus particles, and concordance/accuracy metrics.

local({
  rdir <- file.path(REPO_ROOT, "R")
  for (m in c("08b_material_map.R", "03b_landmark_align.R", "reproducibility.R"))
    sys.source(file.path(rdir, m), envir = globalenv())
})

# Rigidly move a cloud (rotation + translation + small jitter).
.move <- function(df, deg, tx, ty, jitter = 1.5, seed = 1) {
  set.seed(seed)
  th <- deg * pi / 180
  x <- df$x_um * cos(th) - df$y_um * sin(th) + tx + rnorm(nrow(df), 0, jitter)
  y <- df$x_um * sin(th) + df$y_um * cos(th) + ty + rnorm(nrow(df), 0, jitter)
  df$x_um <- x; df$y_um <- y; df
}

.base_filter <- function(n = 12, seed = 7) {
  set.seed(seed)
  data.frame(
    particle_id  = paste0("p", seq_len(n)),
    x_um = runif(n, 0, 6000), y_um = runif(n, 0, 6000),
    area_um2 = 1000, major_um = 50, minor_um = 40,
    feret_max_um = runif(n, 30, 200),
    material = "Polyethylene terephthalate", quality = 0.9,
    stringsAsFactors = FALSE)
}

test_that("rigid registration recovers a re-seated cloud", {
  a <- .base_filter()
  b <- .move(a, deg = 3, tx = 150, ty = -90)
  reg <- repro_rigid_register(b, a, gate = 400)
  # Aligned b should sit on top of a (within the injected jitter).
  resid <- sqrt((reg$x_aligned - a$x_um)^2 + (reg$y_aligned - a$y_um)^2)
  expect_lt(median(resid), 5)
})

test_that("consensus links particles and surfaces detection + material flips", {
  run1 <- .base_filter()
  run2 <- .move(run1, deg = 3,  tx = 120, ty = -80, seed = 2)
  # Run 3: re-seated the other way, particle p5 not detected, p3 misclassified.
  run3 <- .move(run1[-5, ], deg = -2, tx = -70, ty = 140, seed = 3)
  run3$material[run3$particle_id == "p3"] <- "Polypropylene"

  ref_fam <- classify_family_vec("Polyethylene terephthalate")
  res <- run_reproducibility(list(run1, run2, run3),
                             gate = 50, reference_family = ref_fam)
  s <- res$summary

  # 12 physical particles; p5 seen in 2 of 3 runs, the rest in all 3.
  expect_equal(s$n_consensus, 12L)
  expect_equal(s$detected_in_all, 11L)
  expect_equal(unname(s$detection_breakdown["2"]), 1L)
  expect_equal(unname(s$detection_breakdown["3"]), 11L)

  # One material flip (p3) among the 12 multi-run particles -> 11/12 concordant.
  expect_equal(round(s$material_concordance, 4), round(11 / 12, 4))
  # Accuracy dips below 1 because of the single wrong call, but stays high.
  expect_true(s$accuracy_vs_reference < 1 && s$accuracy_vs_reference > 0.9)

  # Registration is tight, so positional jitter is small.
  expect_lt(s$median_pos_jitter_um, 10)

  # The consensus row for p3 is flagged discordant.
  p3 <- res$consensus[!res$consensus$material_concordant, ]
  expect_equal(nrow(p3), 1L)
})

test_that("run_reproducibility needs at least two runs", {
  expect_error(run_reproducibility(list(.base_filter())))
})

test_that("accuracy accepts a vector reference set (mixed-polymer filter)", {
  run1 <- .base_filter()
  # Add a second polymer so the filter is genuinely mixed.
  run1$material[1:3] <- "Polypropylene"
  run2 <- .move(run1, deg = 2, tx = 100, ty = -60, seed = 5)

  # Reference set contains both materials on the filter.
  ref_fams <- unique(classify_family_vec(c("Polyethylene terephthalate", "Polypropylene")))
  res <- run_reproducibility(list(run1, run2), gate = 50, reference_family = ref_fams)
  s <- res$summary

  # Every particle is one of the two known materials → accuracy should be 1.
  expect_equal(s$accuracy_vs_reference, 1)

  # A reference set that excludes PP → accuracy drops below 1.
  ref_pet_only <- classify_family_vec("Polyethylene terephthalate")
  res2 <- run_reproducibility(list(run1, run2), gate = 50, reference_family = ref_pet_only)
  expect_lt(res2$summary$accuracy_vs_reference, 1)
})

test_that("long table has one row per detected (particle x run) with repro flags", {
  run1 <- .base_filter()
  run2 <- .move(run1, deg = 3,  tx = 120, ty = -80, seed = 2)
  run3 <- .move(run1[-5, ], deg = -2, tx = -70, ty = 140, seed = 3)
  res  <- run_reproducibility(list(run1, run2, run3), gate = 50)
  long <- repro_long_table(res)

  # 12 in all-3 (11) contribute 3 rows, the 2-run particle contributes 2:
  # 11*3 + 1*2 = 35 detections total.
  expect_equal(nrow(long), 35L)
  expect_setequal(unique(long$run), 1:3)
  expect_true(all(c("consensus_id", "x_aligned", "material_family",
                    "n_runs_detected", "material_concordant") %in% names(long)))
  # Every consensus particle's row count equals its n_runs_detected.
  by_c <- tapply(long$run, long$consensus_id, length)
  expect_true(all(by_c == long$n_runs_detected[match(names(by_c), long$consensus_id)]))
})

test_that("long table propagates each run's own coord_match_cost (LDIR join confidence)", {
  run1 <- .base_filter()
  run1$coord_match_cost <- seq(0, 1, length.out = nrow(run1))
  run2 <- .move(run1, deg = 3, tx = 120, ty = -80, seed = 2)
  # .move() carries the column through unchanged; give run2 its own distinct
  # values so a mixup between runs' costs (not just presence/absence) would
  # be caught below.
  run2$coord_match_cost <- seq(1, 0, length.out = nrow(run2))

  res  <- run_reproducibility(list(run1, run2), gate = 50)
  long <- repro_long_table(res)
  expect_true("coord_match_cost" %in% names(long))
  expect_true(all(is.finite(long$coord_match_cost)))

  memb <- res$membership
  runs <- list(run1, run2)
  for (ci in seq_len(nrow(memb))) {
    for (r in 1:2) {
      idx <- memb[ci, r]
      if (is.na(idx)) next
      expected <- runs[[r]]$coord_match_cost[idx]
      got <- long$coord_match_cost[long$consensus_id == ci & long$run == r]
      expect_equal(got, expected)
    }
  }
})

test_that("long table's coord_match_cost is NA for instruments without it (FTIR/Raman)", {
  run1 <- .base_filter()
  run2 <- .move(run1, deg = 3, tx = 120, ty = -80, seed = 2)
  res  <- run_reproducibility(list(run1, run2), gate = 50)
  long <- repro_long_table(res)
  expect_true("coord_match_cost" %in% names(long))
  expect_true(all(is.na(long$coord_match_cost)))
})

test_that("dense, remounted replicates: rotation found, per-run gate, no particle in two groups", {
  for (m in c("01_ingest.R", "align_helpers.R", "03b_landmark_align.R"))
    sys.source(file.path(REPO_ROOT, "R", m), envir = globalenv())
  set.seed(5); n <- 3000; W <- 6500
  truth <- data.frame(tid = seq_len(n), x = runif(n, 0, W), y = runif(n, 0, W),
                      feret = exp(rnorm(n, log(40), 0.6)) + 20)
  mk <- function(deg, seed) {
    set.seed(seed); t <- truth[runif(n) > 0.1, ]; th <- deg * pi / 180
    f <- t$feret * exp(rnorm(nrow(t), 0, 0.05))
    data.frame(particle_id = paste0("p", t$tid), tid = t$tid,
               x_um = t$x * cos(th) - t$y * sin(th) + 300 + rnorm(nrow(t), 0, 3),
               y_um = t$x * sin(th) + t$y * cos(th) - 200 + rnorm(nrow(t), 0, 3),
               feret_max_um = f, major_um = f, minor_um = 0.7 * f, area_um2 = f^2 / 2,
               material = "PET", quality = 90)
  }
  runs <- list(mk(0, 1), mk(120, 2), mk(-75, 3))     # remounted at any angle
  res <- suppressMessages(run_reproducibility(runs, gate = 75, align_gate = 300))
  rot <- vapply(res$runs[-1], function(r) attr(r, "transform")$rotation_deg, 0)
  expect_equal(rot, c(-120, 75), tolerance = 0.5)
  pr <- res$summary$run_pairs
  expect_true(all(pr$gate_um < 20))                  # 3 sigma of ~3-4 um, not 75 um
  m <- res$membership
  # every particle in exactly one consensus particle; none dropped
  expect_equal(sum(!is.na(m)), sum(vapply(runs, nrow, 0L)))
  tid <- sapply(1:3, function(r) ifelse(is.na(m[, r]), NA, runs[[r]]$tid[m[, r]]))
  impure <- apply(tid, 1, function(v) length(unique(v[!is.na(v)])) > 1)
  expect_lt(mean(impure), 0.02)
  truth_all <- length(Reduce(intersect, lapply(runs, `[[`, "tid")))
  expect_equal(res$summary$detected_in_all, truth_all, tolerance = 0.02 * truth_all)
})


# One scan identified against two spectral libraries: same particle IDs and
# positions, different identifications and quality.
test_that("two identifications of one scan are linked by particle ID and compared by library", {
  libA <- .base_filter(n = 10)
  libA$quality <- 90
  libB <- libA
  libB$material[1:2] <- "Polyester"                   # same family (PET), other polymer
  libB$material[3]   <- "Calcium carbonate"; libB$quality[3] <- 50   # below the HQI cutoff
  libB <- libB[c(10:1), ]                              # row order must not matter
  expect_true(repro_same_scan(list(libA, libB)))
  res <- suppressMessages(run_reproducibility(list(libA, libB), quality_cutoff = 70))
  s <- res$summary
  expect_equal(s$link, "particle_id")
  expect_equal(s$n_consensus, 10)
  expect_equal(s$material_concordance, 0.9)            # 9 of 10 same family
  expect_equal(s$polymer_concordance, 0.7)             # 7 of 10 same polymer
  expect_equal(s$n_all_pass, 9); expect_equal(s$n_some_below, 1)
  expect_equal(s$family_concordance_all_pass, 1)
  expect_equal(s$polymer_concordance_all_pass, 7 / 9)
  xt <- repro_family_crosstab(res$consensus, 1, 2)
  expect_equal(xt$n[xt$family_a == "PET" & xt$family_b == "PET"], 9)
  expect_equal(xt$n[xt$family_b == "Mineral"], 1)
  expect_equal(xt$n_both_pass[xt$family_b == "Mineral"], 0)
  # Replicates of a remounted filter carry the same IDs but other positions:
  # linked spatially
  moved <- .move(libA, deg = 3, tx = 120, ty = -80, seed = 2)
  expect_false(repro_same_scan(list(libA, moved)))
  r2 <- suppressMessages(run_reproducibility(list(libA, moved), gate = 50))
  expect_equal(r2$summary$link, "spatial")
})

# Scopes: "plastics" counts the particles some run identified as a synthetic
# polymer above the cutoff; the runs are matched on all particles first.
test_that("the plastics scope counts identified synthetic particles, matched on all", {
  run1 <- .base_filter()                                   # all PET, quality 0.9
  run1$material[1:3] <- "Cellulose"                        # natural: not plastic
  run1$material[4] <- "unknown"
  run1$quality[5] <- 0.5                                   # PET below the cutoff
  run2 <- .move(run1, deg = 3, tx = 120, ty = -80, seed = 2)
  run3 <- .move(run1, deg = -2, tx = -70, ty = 140, seed = 3)
  # p4: unknown in runs 1 and 2, PET above the cutoff in run 3 -> plastic, and
  # still one particle seen in 3 runs (matched before the scope is applied)
  run3$material[4] <- "Polyethylene terephthalate"
  # p6 missing from run 2
  run2 <- run2[run2$particle_id != "p6", ]
  res <- run_reproducibility(list(run1, run2, run3), gate = 50, quality_cutoff = 0.7)
  expect_setequal(names(res$summaries), c("all", "plastics"))
  sa <- res$summaries$all; sp <- res$summaries$plastics
  expect_equal(sa$n_consensus, 12L)
  # plastic: p4 .. p12 except p5 (PET only below the cutoff) -> 8
  expect_equal(sp$n_consensus, 8L)
  expect_equal(sum(res$consensus$plastic), 8L)
  expect_equal(unname(sp$detection_breakdown["3"]), 7L)   # p6 in 2 runs
  expect_equal(sp$counts_per_run, c(8L, 7L, 8L))
  expect_identical(res$summary, sa)
  # the plastic flag reaches the viewer's table
  long <- repro_long_table(res)
  expect_true(all(long$plastic[long$consensus_id %in% which(res$consensus$plastic)]))
  # plots of both scopes
  skip_if_not_installed("ggplot2")
  d <- withr::local_tempdir()
  f <- c(repro_plots(res, d), repro_plots(res, d, scope = "plastics"))
  expect_true(all(file.exists(f)))
  expect_true(file.exists(file.path(d, "repro_detection_consistency_plastics.png")))
})

# tools/reproducibility.R (Excel + image): the LDIR image placement and its
# turn against the .sam reach reproducibility_meta.csv for the Multi-Run tab
test_that("the LDIR tool records run 1's image placement in the meta", {
  skip_if(nzchar(Sys.getenv("SKIP_E2E")), "SKIP_E2E set")
  src <- file.path(REPO_ROOT, "examples", "dataset_A")
  skip_if_not(file.exists(file.path(src, "LDIR_data.sam")))
  d <- withr::local_tempdir()
  xl <- file.path(src, "LDIR_data.xlsx"); im <- file.path(src, "LDIR_image.png")
  out <- withr::with_dir(d, suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"),
    c(shQuote(file.path(REPO_ROOT, "tools", "reproducibility.R")), "ldir",
      shQuote(xl), shQuote(im), shQuote(xl), shQuote(im)), stdout = TRUE, stderr = TRUE)))
  meta_f <- list.files(file.path(d, "output", "reproducibility"), "reproducibility_meta.csv",
                       recursive = TRUE, full.names = TRUE)
  expect_length(meta_f, 1)
  m <- utils::read.csv(meta_f)
  expect_equal(c(m$ldir_cx_px, m$ldir_cy_px, m$ldir_scale_um_per_px), c(501, 501, 5))
  expect_equal(m$ldir_image_turn_deg, 0)
  expect_false(m$ldir_image_flip_y)
})

# Viewer, Multi-Run tab: a comparison from pipeline runs (shiny_app/global.R
# repro_from_runs(), which runs tools/reproducibility.R --runs --out)
test_that("the Multi-Run tab compares pipeline runs, one result per instrument", {
  skip_if(nzchar(Sys.getenv("SKIP_E2E")), "SKIP_E2E set")
  env <- new.env(parent = globalenv())
  withr::with_dir(file.path(REPO_ROOT, "shiny_app"), suppressWarnings(suppressMessages(
    source("global.R", local = env, encoding = "UTF-8"))))
  root <- withr::local_tempdir()
  set.seed(7); n <- 40
  x0 <- runif(n, 0, 4000); y0 <- runif(n, 0, 4000)
  mk_run <- function(name, jitter, ftir = FALSE, src) {
    d <- file.path(root, name)
    for (sub in c("00_manifest", "01_ingested")) dir.create(file.path(d, sub), recursive = TRUE)
    tab <- data.frame(particle_id = paste0("R_", seq_len(n)), x_um = x0 + jitter, y_um = y0 - jitter,
                      feret_max_um = 60, material = "PET", material_family = "PET", quality = 90)
    utils::write.csv(tab, file.path(d, "01_ingested", "raman_ingested.csv"), row.names = FALSE)
    if (ftir) utils::write.csv(transform(tab, quality = 0.9),
                               file.path(d, "01_ingested", "ftir_perkin_ingested.csv"), row.names = FALSE)
    # The input file's path as recorded (since moved): it names the output
    jsonlite::write_json(list(inputs = list(raman = list(path = file.path(root, "data", "PET", src, "raman.csv")))),
                         file.path(d, "00_manifest", "manifest.json"), auto_unbox = TRUE)
    d
  }
  runs <- c(mk_run("2026-10-01_1_PET_A", 0, ftir = TRUE, src = "A"), mk_run("2026-10-01_2_PET_B", 3, src = "B"))
  out <- file.path(root, "repro")
  r <- withr::with_dir(file.path(REPO_ROOT, "shiny_app"), env$repro_from_runs(runs, out))  # as the viewer runs
  expect_equal(r$status, 0L)
  expect_length(r$dirs, 1)                                   # Raman only: FTIR is in one run
  expect_match(basename(r$dirs), "^raman_\\d{8}_\\d{6}_data_PET$")   # + the input data's folder
  expect_true(any(grepl("ftir: in fewer than 2 runs, skipped", r$log)))
  s <- utils::read.csv(file.path(r$dirs, "reproducibility_summary.csv"))
  expect_equal(s$detected_in_all[s$scope == "all"], n)
})
