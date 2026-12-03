# =============================================================================
# reproducibility.R — compare repeat runs of one filter on one instrument
# =============================================================================
# Quantifies intra-instrument reproducibility (and, given the known reference
# plastic, accuracy) across N repeat measurements of the SAME filter on the
# SAME instrument. See R/reproducibility.R for the method.
#
# Usage (interactive — recommended):
#   Rscript tools/reproducibility.R
#   → a menu asks for instrument type, then file-picker dialogs collect
#     replicate files one at a time; Cancel / Escape ends file selection.
#     For LDIR, each data file (the Excel) is immediately followed by an image
#     prompt; a Clarity project file (.sam) next to the Excel is used for the
#     positions, as in the pipeline (else the image is analysed and joined).
#     Finally a second menu picks the reference polymer(s) by number.
#
# Usage (batch / scripted — pass files on the command line):
#   Rscript tools/reproducibility.R <instrument> <run1> <run2> <run3> [...]
#   (instrument = ftir_perkin | ftir_bruker | raman | ldir)
#   For ldir, pass image files interleaved:  ldir <excel1> <img1> <excel2> <img2> ...
#
# Usage (from pipeline runs, one run folder per replicate):
#   Rscript tools/reproducibility.R --runs <run folder> <run folder> ...
#   Every instrument found in >= 2 of the runs, from the runs' particle
#   tables (stitched PerkinElmer segments, LDIR with its image coordinates).
#   Also from the viewer: Multi-Run tab, "New comparison from pipeline runs".
#
# Any mode: --out <folder> writes the result folders there (default
# output/reproducibility).
#
# Usage (all instruments of a precision study at once):
#   Rscript tools/reproducibility.R --design design.csv
#   The design CSV of tools/precision_study.R (instrument, replicate, file),
#   plus an "image" column for LDIR; one result per instrument with >= 2
#   replicates.
#
# Usage (unattended batch without command-line args):
#   Set CONFIG$instrument and CONFIG$runs in the CONFIG block below, then:
#   Rscript tools/reproducibility.R
# =============================================================================

# --- locate repo root and load modules --------------------------------------
.script_path <- tryCatch({
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 1) normalizePath(f) else NA_character_
}, error = function(e) NA_character_)
REPO_ROOT <- if (!is.na(.script_path)) dirname(dirname(.script_path)) else getwd()

# The whole pipeline: the replicate comparison uses its landmark search,
# matcher and positional-error fit (R/reproducibility.R)
source(file.path(REPO_ROOT, "R", "load.R"))
load_pipeline(REPO_ROOT)
for (m in c("reproducibility.R", "precision_study.R"))
  source(file.path(REPO_ROOT, "R", m))

# =============================================================================
# CONFIG — algorithm parameters only.
#
# instrument and runs are set by:
#   1. Command-line arguments (highest priority, for scripted/CI use)
#   2. Interactive file-picker dialogs (when running interactively with no CL args)
#   3. The values you hardcode below (set instrument + runs to non-NULL for
#      unattended batch use without command-line arguments)
# =============================================================================
CONFIG <- list(
  # --- File inputs (NULL = use interactive file picker) ---
  instrument = NULL,   # ftir_perkin | ftir_bruker | raman | ldir
  runs       = NULL,   # list(list(file=..., image=...), ...) — NULL = interactive

  # --- Reference material(s) for accuracy metric (NULL to skip) ---
  # Single string → monotype filter (all particles should be that polymer).
  # Character vector → mixed-polymer reference standard; accuracy = fraction
  #   of calls assigned to any material in the set.
  # NULL → skip accuracy (only concordance reported).
  # Interactive mode fills this from a numbered menu (see
  # .REFERENCE_MATERIALS) and stores polymer FAMILY codes, e.g. "PET".
  # Setting it by hand here accepts any name classify_family() recognises.
  reference_material = NULL,
  match_gate_um  = 75,     # tight: same-instrument localization is precise
  align_gate_um  = 800,    # ICP correspondence gate (absorbs a slight re-seat)

  # --- Output ---
  output_dir = "output/reproducibility",

  # Raman background-image placement (WITec metadata).
  # You normally do NOT need to fill these in: the script auto-resolves the
  # correct per-dataset calibration from the pipeline manifest that processed
  # runs[[1]]$file (by MD5). These fields are a MANUAL OVERRIDE/fallback only —
  # leave them NULL unless no matching pipeline run exists yet.
  raman_image_width_um    = NULL,
  raman_image_height_um   = NULL,
  raman_image_center_x_um = NULL,
  raman_image_center_y_um = NULL,
  # Fixed µm-per-pixel (Priority 2 fallback when the four fields above are NULL).
  raman_um_per_px         = NULL,

  # FTIR / Bruker background-image placement, in the native FTIR scan frame.
  # Leave NULL and the viewer fits the image to the particle extent while
  # preserving its aspect ratio — fine when the particles reach the edges of
  # the scan, wrong (image too small, features offset) when they do not.
  # Fill in the physical size of the exported image to place it exactly; the
  # centre defaults to width/2, height/2, i.e. the scan origin at (0,0).
  ftir_image_width_um     = NULL,
  ftir_image_height_um    = NULL,
  ftir_image_center_x_um  = NULL,
  ftir_image_center_y_um  = NULL
)

# =============================================================================
# Interactive file collection
# =============================================================================

# Reference-standard polymers offered by select_reference_materials(), most
# common first. The stored value is the polymer FAMILY code, which is the only
# thing the accuracy metric consumes: CONFIG$reference_material goes straight
# through classify_family_vec(), and every family code classifies back to
# itself (pinned by tests). Picking from this list therefore cannot mis-spell
# or mis-map a reference.
#
# These are the synthetic and semi-synthetic families from
# R/08b_material_map.R — the complete set the accuracy metric can score. A
# free-text option is deliberately NOT offered: any name outside this list
# classifies as "Unknown" and would silently score nothing, which is exactly
# the failure a typed name used to cause.
.REFERENCE_MATERIALS <- list(
  c("PE",        "Polyethylene (PE, HDPE, LDPE)"),
  c("PP",        "Polypropylene (PP)"),
  c("PET",       "Polyethylene terephthalate (PET, polyester)"),
  c("PS",        "Polystyrene (PS)"),
  c("PVC",       "Polyvinyl chloride (PVC)"),
  c("PA",        "Polyamide / nylon (PA)"),
  c("PMMA",      "Polymethyl methacrylate (PMMA, acrylic)"),
  c("PC",        "Polycarbonate (PC)"),
  c("PU",        "Polyurethane (PU)"),
  c("PTFE",      "Polytetrafluoroethylene (PTFE, Teflon)"),
  c("ABS",       "Styrenic copolymers (ABS, SAN, ASA)"),
  c("Rubber",    "Rubber (SBR, NBR, EPDM, tyre wear)"),
  c("EVA",       "Ethylene vinyl acetate (EVA)"),
  c("POM",       "Polyoxymethylene / polyacetal (POM)"),
  c("Epoxy",     "Epoxy resin"),
  c("Other polymer", "Other synthetic polymer (PVDF, PEEK, silicone, ...)"),
  c("Regenerated cellulose", "Regenerated cellulose (rayon, viscose, cellulose acetate)"),
  c("Acrylate",  "Acrylate / polyacrylamide")
)

#' Pick the reference material(s) for the accuracy metric by number.
#'
#' Mirrors the instrument question: a numbered menu, no typing. Selecting an
#' already-selected polymer removes it again, so a mis-click costs nothing, and
#' a mixed-polymer standard is built up one number at a time.
#'
#' @param .menu Menu function; injectable so the flow can be unit-tested.
#' @return Character vector of family codes, or NULL to skip accuracy.
select_reference_materials <- function(.menu = menu) {
  codes  <- vapply(.REFERENCE_MATERIALS, `[`, character(1), 1L)
  labels <- vapply(.REFERENCE_MATERIALS, `[`, character(1), 2L)
  pad    <- format(codes, width = max(nchar(codes)))
  chosen <- character(0)

  message("")
  message("=== Reference material(s) for the accuracy metric (optional) ===")
  message("  Monotype filter        → pick the one polymer, then Done.")
  message("  Mixed-polymer standard → pick each polymer in turn, then Done.")
  message("  Pick a polymer again to unselect it.")
  message("  Choose 0 to skip accuracy and report concordance only.")

  repeat {
    opts <- paste0(pad, "  ", labels)
    opts[codes %in% chosen] <- paste0(opts[codes %in% chosen], "   <-- selected")
    last <- if (length(chosen))
      paste0("DONE — use: ", paste(chosen, collapse = ", "))
    else
      "DONE — no reference (concordance only)"

    title <- if (length(chosen))
      paste0("Selected: ", paste(chosen, collapse = ", "),
             ". Add another, unselect, or choose DONE.")
    else
      "Which polymer is the reference standard?"

    sel <- .menu(c(opts, last), title = title)
    if (sel == 0L) { chosen <- character(0); break }   # cancelled -> skip
    if (sel == length(opts) + 1L) break                # DONE
    code <- codes[sel]
    chosen <- if (code %in% chosen) setdiff(chosen, code) else c(chosen, code)
  }

  if (length(chosen) == 0L) NULL else chosen
}

#' Prompt for instrument type and replicate files via file-picker dialogs.
#' Cancel on any file dialog finishes the selection.
#' For LDIR, each data file is immediately followed by a companion-image prompt.
#' Returns list(instrument = character, runs = list of list(file, image)).
collect_repro_inputs_interactive <- function() {
  if (!interactive())
    stop("Interactive mode requires an interactive R session.\n",
         "Pass files on the command line:\n",
         "  Rscript tools/reproducibility.R <instrument> <file1> <file2> ...\n",
         "  (ldir: interleave excel+image pairs)")

  # 1. Instrument choice via menu()
  inst_names  <- c("ftir_perkin", "ftir_bruker", "raman", "ldir")
  inst_labels <- c(
    "FTIR — PerkinElmer Spotlight",
    "FTIR — Bruker OPUS / ALPHA / Lumos",
    "Raman — WITec",
    "LDIR — Agilent 8700"
  )
  message("\n=== Reproducibility tool — select instrument ===")
  choice <- menu(inst_labels, title = "Which instrument produced these replicates?")
  if (choice == 0L) stop("No instrument selected. Exiting.")
  instrument <- inst_names[choice]
  message("Instrument: ", instrument)

  # 2. Collect replicate data files one at a time; Cancel ends the loop.
  message("")
  is_ldir <- identical(instrument, "ldir")
  if (is_ldir) {
    message("Select LDIR replicate Excel files one at a time.")
    message("After each Excel file you will be asked for its companion image.")
  } else {
    message("Select replicate data files one at a time.")
  }
  message("Press Cancel (or Escape) when you have selected all replicates.")
  message("")

  runs <- list()
  repeat {
    run_n <- length(runs) + 1
    message("Select run #", run_n, " data file (Cancel to finish)...")
    data_file <- tryCatch(file.choose(), error = function(e) NULL)
    if (is.null(data_file)) { message("Selection complete."); break }
    message("  Data:  ", basename(data_file))

    img_file <- NULL
    if (is_ldir) {
      message("  Select the companion IMAGE for run #", run_n, " (Cancel to skip this run)...")
      img_file <- tryCatch(file.choose(), error = function(e) NULL)
      if (is.null(img_file)) {
        message("  No image chosen — skipping run #", run_n,
                " (LDIR requires a companion image).")
        next
      }
      message("  Image: ", basename(img_file))
    }

    runs[[length(runs) + 1L]] <- list(file = data_file, image = img_file)
  }

  if (length(runs) < 2L)
    stop("At least 2 runs are required (got ", length(runs),
         "). Re-run and select more files.")

  # 3. Optional reference material(s) for accuracy metric — numbered menu,
  #    like the instrument question above, so nothing hinges on spelling.
  ref_material <- select_reference_materials()

  # Echo summary before analysis starts
  message("")
  message("=== ", length(runs), " runs selected ===")
  for (i in seq_along(runs)) {
    r <- runs[[i]]
    if (!is.null(r$image))
      message("  Run ", i, ": ", basename(r$file), " + image: ", basename(r$image))
    else
      message("  Run ", i, ": ", basename(r$file))
  }
  if (!is.null(ref_material))
    message("  Reference: ", paste(ref_material, collapse = ", "))
  else
    message("  Reference: (none — concordance only)")
  message("")

  list(instrument = instrument, runs = runs, reference_material = ref_material)
}

# --- Command-line override (highest priority) --------------------------------
.args <- commandArgs(trailingOnly = TRUE)
# --out <folder>: where the result folders go (default CONFIG$output_dir);
# the viewer's Multi-Run tab passes its reproducibility folder
.o <- match("--out", .args)
if (!is.na(.o)) {
  if (.o == length(.args)) stop("--out needs a folder")
  CONFIG$output_dir <- .args[.o + 1L]
  .args <- .args[-c(.o, .o + 1L)]
}
if (length(.args) >= 2L && identical(.args[1], "--design")) {
  CONFIG$design <- .args[2]
} else if (length(.args) >= 3L && identical(.args[1], "--runs")) {
  CONFIG$run_dirs <- .args[-1]
} else if (length(.args) >= 3L) {
  CONFIG$instrument <- .args[1]
  rest <- .args[-1]
  if (identical(CONFIG$instrument, "ldir")) {
    if (length(rest) %% 2 != 0)
      stop("ldir needs interleaved <excel> <image> pairs")
    CONFIG$runs <- lapply(seq(1, length(rest), by = 2),
                          function(i) list(file = rest[i], image = rest[i + 1L]))
  } else {
    CONFIG$runs <- lapply(rest, function(f) list(file = f, image = NULL))
  }
} else if (is.null(CONFIG$instrument) || is.null(CONFIG$runs)) {
  # Interactive mode: pop up file-picker dialogs
  .inp <- collect_repro_inputs_interactive()
  CONFIG$instrument        <- .inp$instrument
  CONFIG$runs              <- .inp$runs
  CONFIG$reference_material <- .inp$reference_material   # may be NULL, scalar, or vector
}

# The LDIR image placement a pipeline run recorded (manifest ldir_circle), in
# the fields of a circle_info; NULL when the run has none.
ldir_circle_from_manifest <- function(run_dir) {
  m <- tryCatch(jsonlite::fromJSON(file.path(run_dir, "00_manifest", "manifest.json"),
                                   simplifyVector = FALSE), error = function(e) NULL)
  ci <- m$ldir_circle
  if (is.null(ci) || is.null(ci$scale_um_per_px)) return(NULL)
  list(cx_px = ci$cx_px, cy_px = ci$cy_px, radius_px = ci$radius_px,
       scale_um_per_px = ci$scale_um_per_px, width = ci$image_width_px,
       height = ci$image_height_px, method = ci$method %||% NA_character_,
       detected = isTRUE(ci$detected), export_type = NA_character_,
       image_turn_deg = ci$image_turn_deg %||% 0L, image_flip_y = isTRUE(ci$image_flip_y))
}

# --- instrument-agnostic particle acquisition -------------------------------
# Returns a standardized particle frame (x_um/y_um/material/feret...) for one
# run, dispatching on instrument. LDIR coordinates come from the image pipeline.
get_run_particles <- function(instrument, file, image = NULL, config, table = FALSE,
                              run_dir = NULL) {
  ldir_circle <- NULL
  # A pipeline run's particle table: already read, translated, stitched
  # (PerkinElmer segments) and, for LDIR, joined to the image coordinates.
  # For LDIR the image placement (and its turn against the .sam) comes from
  # the run's manifest, as the LDIR tab reads it.
  if (isTRUE(table)) {
    df <- utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE, encoding = "UTF-8")
    df <- df[is.finite(df$x_um) & is.finite(df$y_um), , drop = FALSE]
    if (identical(instrument, "ldir") && !is.null(run_dir))
      attr(df, "ldir_circle") <- ldir_circle_from_manifest(run_dir)
    return(df)
  }
  df <- switch(instrument,
    ftir_perkin = ingest_ftir(file),
    ftir_bruker = ingest_ftir_bruker(file),
    raman       = ingest_raman(file),
    ldir        = {
      raw <- ingest_ldir(file)
      if (is.null(image) || !nzchar(image) || !file.exists(image))
        stop("LDIR run needs a companion image with spatial coordinates: ", file)
      # As in the pipeline: with the Clarity project file (.sam) next to the
      # Excel, each row at its own outline (exact); the image gives only the
      # frame's size and its turn. Else the image is analysed and joined.
      placed <- ldir_place_from_sam(raw, image, list(ldir_path = file))
      if (!is.null(placed)) {
        ldir_circle <- attr(placed, "circle_info")
        placed
      } else {
      diam   <- config$ldir_scan_diameter_um %||% 13000
      bounds <- list(x_min = 0, x_max = diam, y_min = 0, y_max = diam)
      ext <- extract_ldir_image_coords(image, scan_bounds = bounds,
                                       expected_count = nrow(raw), config = config)
      ldir_circle <- ext$circle_info            # captured for image placement
      join_ldir_coords(raw, ext$particles, config = config)
      }
    },
    stop("Unknown instrument: ", instrument))
  if (!all(c("x_um", "y_um") %in% names(df)))
    stop("Run ingestion did not yield x_um/y_um for ", instrument, " (", file, ")")
  df <- df[is.finite(df$x_um) & is.finite(df$y_um), , drop = FALSE]
  attr(df, "ldir_circle") <- ldir_circle
  df
}

# --- run ---------------------------------------------------------------------
# One instrument's replicates: CONFIG$instrument, CONFIG$runs
run_one <- function(CONFIG) {
cfg <- make_config()
if (length(CONFIG$runs) < 2) stop("Need at least 2 runs to compare.")

# Raman calibration: auto-resolve from the pipeline run whose raw Raman file
# matches runs[[1]]$file's content, falling back to the manual CONFIG fields
# above only when no matching run is found. See CONFIG comment above and
# resolve_raman_calibration_from_manifests() in R/utils.R for the rationale.
raman_calibration_source <- "none"
if (identical(CONFIG$instrument, "raman")) {
  run1_file <- CONFIG$runs[[1]]$raw_file %||% CONFIG$runs[[1]]$file
  resolved <- tryCatch(
    resolve_raman_calibration_from_manifests(run1_file,
      CONFIG$runs[[1]]$output_root %||% file.path(REPO_ROOT, "output")),
    error = function(e) NULL)
  if (!is.null(resolved)) {
    log_message("Raman calibration: auto-resolved from pipeline run ", resolved$run_id,
                " (manifest timestamp ", resolved$timestamp, ") for ",
                basename(run1_file), " — width=", resolved$width_um,
                " height=", resolved$height_um, " center=(", resolved$center_x_um,
                ", ", resolved$center_y_um, ")")
    CONFIG$raman_image_width_um    <- resolved$width_um
    CONFIG$raman_image_height_um   <- resolved$height_um
    CONFIG$raman_image_center_x_um <- resolved$center_x_um
    CONFIG$raman_image_center_y_um <- resolved$center_y_um
    raman_calibration_source <- paste0("manifest:", resolved$run_id)
  } else if (!is.null(CONFIG$raman_image_width_um)) {
    log_message("Raman calibration: no pipeline run's manifest matches ",
                basename(run1_file), " (by MD5) — using the manually-entered ",
                "CONFIG$raman_image_* values. Verify these are correct for ",
                "THIS scan, not a leftover from a previous dataset.")
    raman_calibration_source <- "manual"
  } else {
    log_message("Raman calibration: no matching pipeline run and no manual ",
                "CONFIG$raman_image_* values — the Multi-Run viewer will fall ",
                "back to a particle-extent fit for the background image.")
  }
}

log_message("Reproducibility: ", CONFIG$instrument, " — ", length(CONFIG$runs), " runs")
runs <- lapply(CONFIG$runs, function(r)
  get_run_particles(CONFIG$instrument, r$file, r$image, cfg, table = isTRUE(r$table),
                    run_dir = r$run_dir))
for (i in seq_along(runs))
  log_message("  run", i, ": ", nrow(runs[[i]]), " particles (", CONFIG$runs[[i]]$file, ")")

ref_fam <- if (!is.null(CONFIG$reference_material))
             unique(classify_family_vec(CONFIG$reference_material)) else NULL

# The instrument's quality cutoff (Raman HQI, FTIR AAU, LDIR quality), as in
# the pipeline's matching and agreement
q_cut <- .agreement_quality_cutoff(if (startsWith(CONFIG$instrument, "ftir")) "ftir"
                                   else CONFIG$instrument, cfg)
# Run names: the file names (two identifications of one scan against
# different libraries are told apart by them), unique
run_labels <- make.unique(vapply(CONFIG$runs, function(r)
  r$label %||% tools::file_path_sans_ext(basename(r$raw_file %||% r$file)), character(1)), sep = "_")

res <- run_reproducibility(runs,
                           gate = CONFIG$match_gate_um,
                           align_gate = CONFIG$align_gate_um,
                           reference_family = ref_fam, config = cfg,
                           quality_cutoff = q_cut)

# --- write outputs -----------------------------------------------------------
# Each run goes in its own timestamped subfolder so results are never
# overwritten and the Shiny Multi-Run tab can list them side by side.
# Named <instrument>_<time>_<the input data's folder>: the last two folders
# the runs' input files share, as the pipeline names its run folders
# (default_sample_name()), e.g. ldir_20261203_095015_test-data_PP for PP/A-C
src_folder <- default_sample_name(lapply(CONFIG$runs, function(r) r$src_file %||% r$raw_file %||% r$file))
run_id <- paste0(CONFIG$instrument, "_", format(Sys.time(), "%Y%m%d_%H%M%S"),
                 if (nzchar(src_folder)) paste0("_", src_folder) else "")
out <- file.path(CONFIG$output_dir, run_id)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

write.csv(res$consensus, file.path(out, "reproducibility_particles.csv"),
          row.names = FALSE)

# One row per scope (R/reproducibility.R: REPRO_SCOPES): "all" particles, and
# "plastics" -- those some run identified as a synthetic polymer above the
# quality cutoff (the runs are matched on all particles either way)
scope_row <- function(scope) {
s <- res$summaries[[scope]]
data.frame(
  scope                 = scope,
  instrument            = CONFIG$instrument,
  n_runs                = s$n_runs,
  count_mean            = round(s$count_mean, 2),
  count_cv              = round(s$count_cv, 4),
  n_consensus           = s$n_consensus,
  detected_in_all       = s$detected_in_all,
  detected_in_all_frac  = round(s$detected_in_all_frac, 4),
  material_concordance  = round(s$material_concordance, 4),
  # Exact polymer as well as family; and both over the particles every run
  # identified above the quality cutoff
  polymer_concordance   = round(s$polymer_concordance, 4),
  quality_cutoff        = q_cut,
  n_all_pass            = s$n_all_pass,
  n_some_below          = s$n_some_below,
  n_none_pass           = s$n_none_pass,
  family_concordance_all_pass  = round(s$family_concordance_all_pass, 4),
  polymer_concordance_all_pass = round(s$polymer_concordance_all_pass, 4),
  link                  = s$link,
  accuracy_vs_reference = if (is.na(s$accuracy_vs_reference)) NA else round(s$accuracy_vs_reference, 4),
  median_feret_cv       = round(s$median_feret_cv, 4),
  median_pos_jitter_um  = round(s$median_pos_jitter_um, 2),
  # Run-to-run links: gate (3 x the fitted positional error, 10 um .. the
  # match gate), chance share, links skipped as they would join two
  # particles of one run
  gate_um_min           = if (!is.null(s$run_pairs)) round(min(s$run_pairs$gate_um), 1) else NA,
  gate_um_max           = if (!is.null(s$run_pairs)) round(max(s$run_pairs$gate_um), 1) else NA,
  max_chance_share      = round(s$max_chance_share, 4),
  n_link_conflicts      = s$n_link_conflicts,
  stringsAsFactors = FALSE)
}
summary_df <- do.call(rbind, lapply(names(res$summaries), scope_row))
write.csv(summary_df, file.path(out, "reproducibility_summary.csv"), row.names = FALSE)
s <- res$summary
if (!is.null(s$run_pairs))
  write.csv(s$run_pairs, file.path(out, "reproducibility_run_pairs.csv"), row.names = FALSE)
# Material family of run 1 against each other run (two libraries: what B
# calls what A called PET)
xt <- do.call(rbind, lapply(seq_along(runs)[-1], function(j) repro_family_crosstab(res$consensus, 1, j)))
if (!is.null(xt) && nrow(xt)) {
  xt$label_a <- run_labels[xt$run_a]; xt$label_b <- run_labels[xt$run_b]
  write.csv(xt, file.path(out, "reproducibility_crosstab.csv"), row.names = FALSE)
}

# Viewer-ready long table (per run × consensus particle, aligned frame).
long <- repro_long_table(res)
write.csv(long, file.path(out, "reproducibility_points.csv"), row.names = FALSE)

# Backdrop image for the Multi-Run view: copy run 1's image (if supplied) into
# the output dir. The viewer places it at the point extent (aspect-preserving),
# so no calibration is replicated here.
bg_image <- NA_character_
img1 <- CONFIG$runs[[1]]$image
if (!is.null(img1) && nzchar(img1) && file.exists(img1)) {
  bg_image <- paste0("background", tools::file_ext(img1) |> (\(e) if (nzchar(e)) paste0(".", e) else ".png")())
  file.copy(img1, file.path(out, bg_image), overwrite = TRUE)
}
# Per-instrument image-placement metadata so the Multi-Run viewer reproduces
# the single-instrument tab's exact image<->coordinate relationship.
# run1_file/run1_md5 are recorded for every instrument so a reproducibility
# output can always be traced back to the exact raw file it was built from
# (tools/diagnose_multirun_placement.R reads these).
meta <- data.frame(instrument = CONFIG$instrument, n_runs = length(runs),
                   bg_image = bg_image,
                   run1_file = basename(CONFIG$runs[[1]]$raw_file %||% CONFIG$runs[[1]]$file),
                   run1_md5  = file_md5(CONFIG$runs[[1]]$raw_file %||% CONFIG$runs[[1]]$file) %||%
                     NA_character_,
                   stringsAsFactors = FALSE)
if (identical(CONFIG$instrument, "raman")) {
  meta$raman_image_width_um    <- CONFIG$raman_image_width_um    %||% NA_real_
  meta$raman_image_height_um   <- CONFIG$raman_image_height_um   %||% NA_real_
  meta$raman_image_center_x_um <- CONFIG$raman_image_center_x_um %||% NA_real_
  meta$raman_image_center_y_um <- CONFIG$raman_image_center_y_um %||% NA_real_
  meta$raman_um_per_px         <- CONFIG$raman_um_per_px         %||% NA_real_
  meta$raman_calibration_source <- raman_calibration_source
}
if (identical(CONFIG$instrument, "ftir_perkin") ||
    identical(CONFIG$instrument, "ftir_bruker")) {
  # Physical extent of run 1's image, in the native FTIR scan frame. When set,
  # the viewer (place_image_ftir_meta) places the backdrop at exactly these
  # bounds — resize-invariant, so re-exporting the image at a different pixel
  # resolution does not move it. When NULL the viewer falls back to an
  # aspect-preserving fit to the particle extent, which is only correct if the
  # particles happen to reach the edges of the scan; they usually do not, so
  # filling these in is what makes the micrograph land on its blobs.
  meta$ftir_image_width_um    <- CONFIG$ftir_image_width_um    %||% NA_real_
  meta$ftir_image_height_um   <- CONFIG$ftir_image_height_um   %||% NA_real_
  meta$ftir_image_center_x_um <- CONFIG$ftir_image_center_x_um %||% NA_real_
  meta$ftir_image_center_y_um <- CONFIG$ftir_image_center_y_um %||% NA_real_
}
if (identical(CONFIG$instrument, "ldir")) {
  # Run 1's circle calibration, flat (unchanged): this is what the viewer's
  # image placement (place_image_ldir_meta) reads, since only run 1's image
  # is shown as the Multi-Run background.
  ci <- attr(runs[[1]], "ldir_circle")
  if (!is.null(ci)) {
    meta$ldir_cx_px           <- ci$cx_px           %||% NA_real_
    meta$ldir_cy_px           <- ci$cy_px           %||% NA_real_
    meta$ldir_scale_um_per_px <- ci$scale_um_per_px %||% NA_real_
    meta$ldir_image_width_px  <- ci$width           %||% NA_real_
    meta$ldir_image_height_px <- ci$height          %||% NA_real_
    # Image turned against the .sam (place_ldir_by_sam): the viewer turns it back
    meta$ldir_image_turn_deg  <- ci$image_turn_deg  %||% 0L
    meta$ldir_image_flip_y    <- isTRUE(ci$image_flip_y)
  }
  # Every run's own detected circle, so a scan-circle detection drift between
  # repeat runs (a candidate cause of spurious "particles don't match between
  # runs" results - see multi-run placement design notes, `git show 1983824:docs/multirun_image_placement_plan.md`) can be
  # compared at a glance instead of opening each run's own
  # ldir_calibration.txt individually.
  for (i in seq_along(runs)) {
    rci <- attr(runs[[i]], "ldir_circle")
    if (is.null(rci)) next
    meta[[paste0("ldir_run", i, "_cx_px")]]           <- rci$cx_px           %||% NA_real_
    meta[[paste0("ldir_run", i, "_cy_px")]]           <- rci$cy_px           %||% NA_real_
    meta[[paste0("ldir_run", i, "_radius_px")]]       <- rci$radius_px       %||% NA_real_
    meta[[paste0("ldir_run", i, "_scale_um_per_px")]] <- rci$scale_um_per_px %||% NA_real_
    meta[[paste0("ldir_run", i, "_export_type")]]     <- rci$export_type    %||% NA_character_
    meta[[paste0("ldir_run", i, "_method")]]          <- rci$method         %||% NA_character_
    meta[[paste0("ldir_run", i, "_detected")]]        <- isTRUE(rci$detected)
  }
}
for (i in seq_along(run_labels)) meta[[paste0("run", i, "_label")]] <- run_labels[i]
# Each replicate's registration onto run 1: rotation and how it started
for (i in seq_along(res$runs)[-1]) {
  tf <- attr(res$runs[[i]], "transform"); ip <- attr(res$runs[[i]], "initial_pose")
  meta[[paste0("run", i, "_rotation_deg")]] <- round(tf$rotation_deg %||% NA_real_, 2)
  meta[[paste0("run", i, "_pose_start")]]   <- ip$method %||% NA_character_
}
write.csv(meta, file.path(out, "reproducibility_meta.csv"), row.names = FALSE)

plots <- unlist(lapply(names(res$summaries), function(sc)
  repro_plots(res, out, title_prefix = CONFIG$instrument, scope = sc)))

# --- console overview --------------------------------------------------------
log_message(strrep("=", 60))
log_message("Reproducibility summary (", CONFIG$instrument, ")")
log_message("  Runs / counts:        ", paste(s$counts_per_run, collapse = ", "),
            "  (CV ", round(100 * s$count_cv, 1), "%)")
log_message("  Physical particles:   ", s$n_consensus)
log_message("  Detected in all runs: ", s$detected_in_all,
            " (", round(100 * s$detected_in_all_frac, 1), "%)")
log_message("  Runs:                 ", paste(sprintf("%d = %s", seq_along(run_labels), run_labels),
                                             collapse = ", "))
log_message("  Linked by:            ", if (identical(s$link, "particle_id"))
              "particle ID (one scan, several identifications)" else "position (replicates)")
log_message("  Material concordance: ", round(100 * s$material_concordance, 1), "% family, ",
            round(100 * s$polymer_concordance, 1), "% exact polymer")
log_message("  Above the cutoff (", q_cut, ") in every run: ", s$n_all_pass, " particles, ",
            "concordance ", round(100 * s$family_concordance_all_pass, 1), "% family, ",
            round(100 * s$polymer_concordance_all_pass, 1), "% exact; below it in some run: ",
            s$n_some_below, " (in none: ", s$n_none_pass, ")")
if (!is.na(s$accuracy_vs_reference))
  log_message("  Accuracy vs {", paste(CONFIG$reference_material, collapse = ", "), "}: ",
              round(100 * s$accuracy_vs_reference, 1), "%")
sp <- res$summaries$plastics
if (!is.null(sp))
  log_message("  Plastics only:        ", sp$n_consensus, " particles (identified as a synthetic ",
              "polymer above the cutoff in some run), in all runs: ", sp$detected_in_all,
              " (", round(100 * sp$detected_in_all_frac, 1), "%), counts ",
              paste(sp$counts_per_run, collapse = ", "))
log_message("  Median Feret CV:      ", round(100 * s$median_feret_cv, 1), "%")
log_message("  Median jitter:        ", round(s$median_pos_jitter_um, 1), " um")
if (!is.null(s$run_pairs))
  log_message("  Run-to-run gate:      ", paste(sprintf("%d-%d %.0f um", s$run_pairs$run_a,
                                                      s$run_pairs$run_b, s$run_pairs$gate_um),
                                              collapse = ", "),
              " (chance links up to ", round(100 * s$max_chance_share), "%)")
if (isTRUE(s$n_link_conflicts > 0))
  log_message("  Links skipped:        ", s$n_link_conflicts,
              " (would have joined two particles of one run)")
log_message("  Wrote: reproducibility_particles.csv, reproducibility_summary.csv, ",
            length(plots), " plots -> ", out)
invisible(out)
}

if (!is.null(CONFIG$run_dirs)) {
  # One replicate comparison per instrument, each pipeline run a replicate:
  # the run's particle table (no raw files, no LDIR image extraction), its
  # instrument image as the backdrop (placed by the particle extent in the
  # Multi-Run tab), the raw file from its manifest for the Raman calibration
  des <- precision_design_from_runs(CONFIG$run_dirs)
  tool_role <- c(ftir = "ftir_perkin", ftir_bruker = "ftir_bruker", raman = "raman", ldir = "ldir")
  img_key <- c(ftir = "ftir", ftir_bruker = "ftir_bruker", raman = "raman", ldir = "ldir")
  # The raw input file the run's manifest records (exists = FALSE: also when
  # it has moved since, for naming the output by its folder)
  raw_path <- function(run_dir, role, exists = TRUE) {
    mf <- file.path(run_dir, "00_manifest", "manifest.json")
    m <- tryCatch(jsonlite::fromJSON(mf, simplifyVector = FALSE), error = function(e) NULL)
    p <- m$inputs[[img_key[[role]]]]$path
    if (is.null(p) || (exists && !file.exists(p))) NULL else p
  }
  for (role in intersect(names(tool_role), unique(des$instrument))) {
    rows <- which(des$instrument == role)
    if (length(rows) < 2) { log_message(role, ": in fewer than 2 runs, skipped", level = "WARN"); next }
    C <- CONFIG
    C$instrument <- tool_role[[role]]
    C$runs <- lapply(rows, function(k) {
      img <- file.path(des$run_dir[k], "inputs", paste0(img_key[[role]], "_image_canonical.png"))
      list(file = des$file[k], table = TRUE, raw_file = raw_path(des$run_dir[k], role),
           src_file = raw_path(des$run_dir[k], role, exists = FALSE),
           run_dir = des$run_dir[k],
           output_root = dirname(des$run_dir[k]),
           image = if (file.exists(img)) img else NULL)
    })
    tryCatch(run_one(C), error = function(e)
      log_message(tool_role[[role]], ": not compared -- ", conditionMessage(e), level = "WARN"))
  }
} else if (!is.null(CONFIG$design)) {
  # One replicate comparison per instrument of the design
  des <- read_precision_design(CONFIG$design)
  img <- if ("image" %in% names(des)) des$image else rep(NA_character_, nrow(des))
  tool_role <- c(ftir = "ftir_perkin", ftir_bruker = "ftir_bruker", raman = "raman", ldir = "ldir")
  for (role in intersect(names(tool_role), unique(des$instrument))) {
    rows <- which(des$instrument == role)
    rows <- rows[order(des$replicate[rows])]
    if (length(rows) < 2) { log_message(role, ": fewer than 2 replicates, skipped", level = "WARN"); next }
    C <- CONFIG
    C$instrument <- tool_role[[role]]
    C$runs <- lapply(rows, function(k) list(file = des$file[k],
                                            image = if (is.na(img[k]) || !nzchar(img[k])) NULL else img[k]))
    tryCatch(run_one(C), error = function(e)
      log_message(tool_role[[role]], ": not compared -- ", conditionMessage(e), level = "WARN"))
  }
} else {
  run_one(CONFIG)
}
