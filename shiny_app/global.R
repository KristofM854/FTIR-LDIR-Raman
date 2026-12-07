# =============================================================================
# global.R -- Load pipeline output and prepare data for Shiny
# =============================================================================

library(shiny)
library(ggplot2)
library(ggrepel)
library(png)
# rintrojs (guided tour) is loaded in app.R: it is UI-only, and main.R sources
# this file to build the report on machines without the viewer's packages.

# ---- Instrument colours -------------------------------------------------------
# Okabe & Ito (2008), colour-blind safe: the four stay apart under
# deuteranopia, protanopia and tritanopia (checked with colorspace). Each
# instrument has this ONE colour everywhere -- plots, legends and labels; a
# label is a badge filled with it, its text in INSTRUMENT_INK (black or white,
# contrast >= 5:1 on the fill). Particles without a partner are
# UNMATCHED_COLOUR on every instrument.
INSTRUMENT_COLOURS <- c(ftir_pe = "#F0E442", ftir_bruker = "#CC79A7",
                        raman = "#0072B2", ldir = "#D55E00")
INSTRUMENT_INK <- c(ftir_pe = "#000000", ftir_bruker = "#000000",
                    raman = "#FFFFFF", ldir = "#000000")
UNMATCHED_COLOUR <- "#BBBBBB"

#' Instrument key of a key or display name ("FTIR (PerkinElmer)", "FTIR",
#' "ftir", "ftir_perkin", "FTIR (Bruker)", "Raman", "LDIR", ...)
instrument_key <- function(x) {
  x <- tolower(as.character(x))
  ifelse(grepl("bruker", x), "ftir_bruker",
  ifelse(grepl("raman", x), "raman",
  ifelse(grepl("ldir|ld-ir", x), "ldir",
  ifelse(grepl("ftir|ft-ir|perkin", x), "ftir_pe", NA_character_))))
}

#' Colour of an instrument by key or display name
instrument_colour <- function(x) {
  col <- unname(INSTRUMENT_COLOURS[instrument_key(x)])
  col[is.na(col)] <- "grey40"
  col
}

#' An instrument's name as a badge in its colour (UI labels and headers)
instrument_badge <- function(key, label = NULL) {
  labels <- c(ftir_pe = "FTIR (PerkinElmer)", ftir_bruker = "FTIR (Bruker)",
              raman = "Raman", ldir = "LDIR")
  shiny::tags$span(label %||% labels[[key]],
            style = paste0("display:inline-block; padding:2px 10px; border-radius:4px; ",
                           "font-weight:600; background:", INSTRUMENT_COLOURS[[key]],
                           "; color:", INSTRUMENT_INK[[key]], ";"))
}

# %||% is used throughout this app (image offsets, placement fallbacks, etc.)
# but is only DEFINED (guarded) in R/07_match.R / R/09_diagnostics.R, which
# this file does not source. It was silently relying on main.R having been
# run earlier in the same R session (which sources those files) to define it
# globally; a Shiny session started fresh (Rscript/rsconnect/a new R process)
# never gets it, so any code path that actually uses %||% (e.g. placing an
# uploaded background image) fails with "could not find function \"%||%\"".
if (!exists("%||%")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

# Allow large instrument images (TIFF micrographs are commonly 10-40 MB;
# Shiny's default cap is only 5 MB).  NOTE: this limit is enforced by Shiny
# at the HTTP layer BEFORE any server code runs, so an oversized upload can
# never be rescued server-side -- it is rejected outright.  Uploads that pass
# this ceiling are immediately downsized in memory for display (see
# downsample_raster() below), so storage and rendering stay small.
options(shiny.maxRequestSize = 50 * 1024^2)   # 50 MB

# Longest edge (px) to which uploaded background images are downsized.
# 2000 px keeps enough resolution to visually align particles against the
# membrane/micrograph while keeping annotation_raster() rendering fast.
BG_IMAGE_MAX_DIM <- 2000L

# Longest edge (px) of a run's images as the viewer holds them. A field-sample
# micrograph can be 12000+ px a side: read at full size it takes several GB as
# an R array (RGBA doubles), more while plotting, for a plot panel ~1000 px
# wide. Larger images are resized by ImageMagick (Lanczos, so edges stay
# crisp) before they enter R; the image's extent, and so its placement under
# the particles, does not depend on its pixel size.
RUN_IMAGE_MAX_DIM <- 3000L

# Default lower bound (um) for every instrument's Feret Max filter, in the
# viewer's sliders AND in the generated report. Particles below this are
# display/reporting noise. The slider minimum stays 0 so an operator can still
# dial it down; this only sets where it starts.
#
# The PIPELINE is deliberately unaffected: ingest, image recognition,
# alignment, ICP and matching all keep running on every particle, because
# dropping small ones there would change which pairs registration can find.
DEFAULT_MIN_SIZE_UM <- 20


# Locate the pipeline's R/ directory. global.R is sourced from two very
# different working directories: the Shiny app runs with getwd() == shiny_app/
# (so R/ is at ../R), while main.R sources this file from the project root
# (so R/ is at ./R). Hard-coding "../R" broke report generation in the
# pipeline with "cannot open the connection". Resolve it instead of assuming.
.pipeline_r_dir <- local({
  cands <- c(file.path("..", "R"), "R",
             file.path("..", "..", "R"))
  hit <- Filter(function(d) file.exists(file.path(d, "08b_material_map.R")), cands)
  if (length(hit) == 0)
    stop("global.R: cannot locate the pipeline R/ directory from ", getwd())
  hit[[1]]
})

#' A folder typed in the viewer: absolute as given, relative to the project
#' folder (where main.R writes output/), not to shiny_app/ where the app runs
project_path <- function(p) {
  if (grepl("^([A-Za-z]:)?[/\\\\]|^~", p)) return(p)
  file.path(dirname(normalizePath(.pipeline_r_dir, winslash = "/", mustWork = FALSE)), p)
}

# Source canonical material classification from pipeline
# (classify_family_vec, classify_category, classify_category_vec, etc.)
source(file.path(.pipeline_r_dir, "08b_material_map.R"), local = TRUE)

# Wilson intervals for agreement and detection rates (wilson_interval)
source(file.path(.pipeline_r_dir, "rate_intervals.R"), local = TRUE)

# Chance of an unrelated partner (chance_partner_rate): Match Details gives the
# same p_chance as the pipeline's partner status (05_matches/partner_status.csv)
source(file.path(.pipeline_r_dir, "align_helpers.R"), local = TRUE)

# Size agreement statistics and Bland-Altman plot (plot_size_agreement): the
# report redraws the pipeline's plots from the run's matched tables
source(file.path(.pipeline_r_dir, "size_agreement.R"), local = TRUE)

# Dependency-free BMP reader (read_bmp_raster) -- lets load_image_raster()
# handle instrument BMP exports even when magick is not installed.
source(file.path(.pipeline_r_dir, "read_bmp.R"), local = TRUE)

# FTIR image placement (place_ftir_image) -- the ONE function that decides
# where an FTIR / FTIR (Bruker) image sits under its particles. Shared with the
# pipeline (main.R) so the viewer, the report and Multi-Run cannot disagree.
source(file.path(.pipeline_r_dir, "ftir_image_placement.R"), local = TRUE)

# ---------------------------------------------------------------------------
# A pipeline run folder: staged (any 05_matches/matched_*.csv, whatever the
# instrument combination) or legacy flat (matched_particles.csv).
# ---------------------------------------------------------------------------
is_run_dir <- function(run_dir) {
  length(list.files(file.path(run_dir, "05_matches"), pattern = "^matched_.*\\.csv$")) > 0 ||
    file.exists(file.path(run_dir, "matched_particles.csv"))
}

# ---------------------------------------------------------------------------
# List ALL available runs in the output directory (newest first).
# Returns a named character vector suitable for selectInput choices:
#   names = display labels (run_id + git short + timestamp)
#   values = run directory paths
# ---------------------------------------------------------------------------
list_all_runs <- function(output_dir = file.path("..", "output")) {
  if (!dir.exists(output_dir)) return(character(0))

  # Subdirectory runs: detect both staged (05_matches/) and legacy (flat) layouts
  runs <- list.dirs(output_dir, recursive = FALSE, full.names = TRUE)
  runs <- runs[vapply(runs, is_run_dir, logical(1))]

  if (length(runs) == 0) return(character(0))

  # Sort newest first
  runs <- runs[order(file.mtime(runs), decreasing = TRUE)]

  # Build display labels (include manifest info if available)
  labels <- vapply(runs, function(run_dir) {
    run_id <- basename(run_dir)
    m_path <- file.path(run_dir, "00_manifest", "manifest.json")
    if (!file.exists(m_path)) m_path <- file.path(run_dir, "manifest.json")
    if (file.exists(m_path) && requireNamespace("jsonlite", quietly = TRUE)) {
      m <- tryCatch(
        jsonlite::fromJSON(m_path, simplifyVector = FALSE),
        error = function(e) NULL
      )
      if (!is.null(m)) {
        ts  <- if (!is.null(m$timestamp)) substr(m$timestamp, 1, 16) else ""
        git <- if (!is.null(m$git_commit) && !is.na(m$git_commit) &&
                   nzchar(m$git_commit))
                 paste0(" [", substr(m$git_commit, 1, 7), "]") else ""
        stg <- if (!is.null(m$stage)) paste0(" (", m$stage, ")") else ""
        where <- run_input_folder(m, run_dir)
        return(paste0(run_id, if (nzchar(where)) paste0(" \u2014 ", where) else "", git, stg))
      }
    }
    # Fallback: run_id + mtime
    mtime <- format(file.mtime(run_dir), "%Y-%m-%d %H:%M")
    paste0(run_id, " [", mtime, "]")
  }, character(1))

  setNames(runs, labels)
}

#' Where a run's input files came from, for its label in the run list: the
#' folder of the first input file recorded in the manifest (skipping copies
#' inside the run folder, such as stitched FTIR segments), from the folder
#' after "My Documents" / "Documents" on, else its last `n_tail` folders.
#' "" when the manifest records no input path.
run_input_folder <- function(manifest, run_dir = NULL, n_tail = 4L) {
  paths <- unlist(lapply(manifest$inputs, function(x) x$path))
  segs <- unlist(manifest$config_snapshot$ftir_segment_tables)
  paths <- c(paths, segs)
  paths <- paths[!is.na(paths) & nzchar(paths)]
  norm <- function(p) gsub("\\\\", "/", p)
  if (!is.null(run_dir)) {
    rd <- norm(normalizePath(run_dir, winslash = "/", mustWork = FALSE))
    paths <- paths[!startsWith(norm(paths), rd) & !grepl("/inputs/ftir_stitched/", norm(paths))]
  }
  if (length(paths) == 0) return("")
  parts <- strsplit(norm(paths[1]), "/", fixed = TRUE)[[1]]
  parts <- parts[nzchar(parts)]
  folders <- head(parts, -1)
  if (length(folders) == 0) return("")
  doc <- which(tolower(folders) %in% c("my documents", "documents"))
  keep <- if (length(doc)) folders[-seq_len(max(doc))] else tail(folders, n_tail)
  if (length(keep) == 0) keep <- tail(folders, 1)
  paste(keep, collapse = "/")
}

# ---------------------------------------------------------------------------
# Load manifest.json from a run directory (graceful fallback if absent).
# ---------------------------------------------------------------------------
load_run_manifest <- function(run_dir) {
  # Check staged location first, then legacy
  m_path <- file.path(run_dir, "00_manifest", "manifest.json")
  if (!file.exists(m_path)) m_path <- file.path(run_dir, "manifest.json")
  if (!file.exists(m_path)) {
    return(list(
      is_missing = TRUE,
      run_id     = basename(run_dir),
      timestamp  = NA_character_,
      git_commit = NA_character_,
      stage      = NA_character_,
      inputs     = list(),
      ldir_image = NULL,
      config_snapshot = list()
    ))
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    return(list(is_missing = FALSE, run_id = basename(run_dir),
                timestamp = NA_character_, git_commit = NA_character_,
                stage = "unknown", inputs = list(),
                ldir_image = NULL, config_snapshot = list()))
  }
  tryCatch({
    m <- jsonlite::fromJSON(m_path, simplifyVector = FALSE)
    m$is_missing <- FALSE
    # The run's own images are recorded relative to the run folder (so a run
    # can be moved or shared); older manifests hold absolute paths
    for (a in names(m$image_assets)) for (k in names(m$image_assets[[a]])) {
      p <- m$image_assets[[a]][[k]]$path
      if (is.character(p) && length(p) == 1 && nzchar(p) && !file.exists(p) &&
          file.exists(file.path(run_dir, p)))
        m$image_assets[[a]][[k]]$path <- file.path(run_dir, p)
    }
    m
  }, error = function(e) {
    list(is_missing = TRUE, run_id = basename(run_dir),
         timestamp = NA_character_, git_commit = NA_character_,
         stage = "error", error = e$message, inputs = list(),
         ldir_image = NULL, config_snapshot = list())
  })
}


# Resolve a manifest image asset path (preview/canonical/original) for an instrument.
manifest_image_path <- function(manifest, input_name, preferred = c("preview", "canonical", "original"),
                                allow_original = TRUE) {
  preferred <- match.arg(preferred)
  if (is.null(manifest$image_assets) || is.null(manifest$image_assets[[input_name]])) return(NULL)
  asset <- manifest$image_assets[[input_name]]
  node <- asset[[preferred]]
  if (!is.null(node$path) && file.exists(node$path)) return(node$path)
  # Fallback order
  for (alt in c("preview", "canonical", if (allow_original) "original")) {
    node_alt <- asset[[alt]]
    if (!is.null(node_alt$path) && file.exists(node_alt$path)) return(node_alt$path)
  }
  NULL
}

load_png_raster <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NULL)
  png::readPNG(path)
}

# points_df must have numeric columns x and y (in um)
# If your columns are named differently, rename before calling.
build_single_view_plot <- function(points_df, bg_png_path = NULL) {
  stopifnot(is.data.frame(points_df))
  if (!all(c("x", "y") %in% names(points_df))) {
    stop("points_df must contain columns x and y")
  }
  
  x_rng <- range(points_df$x, na.rm = TRUE)
  y_rng <- range(points_df$y, na.rm = TRUE)
  
  # background
  bg_layer <- NULL
  if (!is.null(bg_png_path) && file.exists(bg_png_path)) {
    bg <- load_png_raster(bg_png_path)
    if (!is.null(bg)) {
      bg_layer <- annotation_raster(bg, xmin=x_rng[1], xmax=x_rng[2], ymin=y_rng[1], ymax=y_rng[2])
    }
  }
  
  # aesthetics fallbacks
  if (!("match_status" %in% names(points_df))) points_df$match_status <- "unknown"
  if (!("feret_max_um" %in% names(points_df))) points_df$feret_max_um <- 50
  
  ggplot(points_df, aes(x = x, y = y)) +
    bg_layer +
    geom_point(aes(color = match_status, size = feret_max_um), alpha = 0.9) +
    coord_fixed(expand = FALSE) +
    scale_x_continuous(limits = x_rng, expand = c(0, 0)) +
    scale_y_continuous(limits = y_rng, expand = c(0, 0)) +
    theme_minimal()
}

# ---------------------------------------------------------------------------
# Extract canonical image paths from a run manifest.
# Returns a named list: list(ftir = path|NULL, raman = path|NULL, ldir = path|NULL)
# Paths are verified to exist; falls back to inputs/ folder filenames if needed.
# ---------------------------------------------------------------------------
get_run_image_paths <- function(manifest, run_dir) {
  out <- list(ftir = NULL, raman = NULL, ldir = NULL, ftir_bruker = NULL)

  # Highest priority: images the user uploaded in the viewer, persisted to the
  # run directory by persist_uploaded_image() (app.R).  An explicit upload
  # overrides pipeline-generated images and survives run switches / restarts.
  for (instr in names(out)) {
    up <- file.path(run_dir, "inputs", paste0(instr, "_image_uploaded.png"))
    if (file.exists(up)) out[[instr]] <- up
  }
  if (is.null(manifest) || isTRUE(manifest$is_missing)) return(out)

  # Then manifest$image_assets.  NB: assign only non-NULL results -- writing
  # NULL into a list DROPS the element, after which out$ftir would partial-
  # match out$ftir_bruker and cross-wire the two instruments' images.
  for (nm in c("ftir", "raman", "ldir")) {
    if (is.null(out[[nm]])) {
      # Not the original here: when a run folder has been moved, the recorded
      # canonical path is stale and the original (possibly GBs) would be
      # picked before the run's own inputs/ copy below.
      mp <- manifest_image_path(manifest, paste0(nm, "_image"), preferred = "canonical",
                                allow_original = FALSE)
      if (!is.null(mp)) out[[nm]] <- mp
    }
  }

  # Fallback to run_dir/inputs naming convention (relative)
  for (nm in c("ftir", "raman", "ldir")) {
    if (is.null(out[[nm]])) {
      fb <- file.path(run_dir, "inputs", paste0(nm, "_image_canonical.png"))
      if (file.exists(fb)) out[[nm]] <- fb
    }
  }

  # Last resort: the original source file the user selected at run time
  # (manifest$inputs$<instr>_image$path).  Runs processed without magick have
  # no canonical/preview PNGs in inputs/, but the source image is usually
  # still on disk on the same machine -- and load_image_raster() can read it
  # directly (PNG/JPEG natively, BMP via read_bmp_raster, TIFF via magick).
  for (nm in c("ftir", "raman", "ldir", "ftir_bruker")) {
    if (is.null(out[[nm]])) {
      src <- tryCatch(manifest$inputs[[paste0(nm, "_image")]]$path,
                      error = function(e) NULL)
      if (!is.null(src) && length(src) == 1 && is.character(src) &&
          nzchar(src) && file.exists(src))
        out[[nm]] <- src
    }
  }

  out
}

# ---------------------------------------------------------------------------
# Locate pipeline output.
# Supports two layouts:
#   1. Subdirectory runs:  output/2026-02-16_6/matched_particles.csv
#   2. Flat timestamped:   output/matched_particles_20260216_172156.csv
# Returns a list(dir, format) or NULL.
# ---------------------------------------------------------------------------
find_latest_run <- function(output_dir = file.path("..", "output")) {
  if (!dir.exists(output_dir)) return(NULL)

  # --- Try subdirectory format first (staged or legacy) ---
  runs <- list.dirs(output_dir, recursive = FALSE, full.names = TRUE)
  runs <- runs[vapply(runs, is_run_dir, logical(1))]
  if (length(runs) > 0) {
    runs <- runs[order(file.mtime(runs), decreasing = TRUE)]
    return(list(dir = runs[1], format = "subdir"))
  }

  # --- Try flat timestamped format ---
  flat <- list.files(output_dir, pattern = "^matched_particles.*\\.csv$",
                     full.names = TRUE)
  if (length(flat) > 0) {
    flat <- flat[order(file.mtime(flat), decreasing = TRUE)]
    return(list(dir = output_dir, format = "flat",
                matched_file = flat[1]))
  }

  NULL
}

# ---------------------------------------------------------------------------
# Load pipeline CSVs from either subdirectory or flat format
# ---------------------------------------------------------------------------
load_run_data <- function(run_info) {
  data <- list(run_dir = run_info$dir)

  if (run_info$format == "subdir") {
    rd <- run_info$dir
    is_staged <- dir.exists(file.path(rd, "05_matches"))

    # Helper: resolve file from staged path, fall back to legacy flat path
    resolve <- function(staged_rel, legacy_rel) {
      if (is_staged) {
        fp <- file.path(rd, staged_rel)
        if (file.exists(fp)) return(fp)
      }
      if (!nzchar(legacy_rel)) return(NULL)
      fp2 <- file.path(rd, legacy_rel)
      if (file.exists(fp2)) return(fp2)
      NULL
    }

    # Core match files (staged names <- Part D pairwise naming)
    file_map <- list(
      matched               = c("05_matches/matched_ftir_perkin_raman.csv",
                                 "matched_particles.csv"),
      unmatched_ftir        = c("05_matches/unmatched_ftir_perkin_vs_raman.csv",
                                 "unmatched_ftir.csv"),
      unmatched_raman       = c("05_matches/unmatched_raman_vs_ftir_perkin.csv",
                                 "unmatched_raman.csv"),
      agreement             = c("06_agreement/agreement_summary.csv",
                                 "agreement_summary.csv"),
      matched_ftir_bruker   = c("05_matches/matched_ftir_bruker_raman.csv",
                                 "matched_ftir_bruker_raman.csv"),
      unmatched_ftir_bruker = c("05_matches/unmatched_ftir_bruker_vs_raman.csv",
                                 "unmatched_ftir_bruker.csv"),
      # Cross-instrument (non-Raman) pairwise matches
      matched_bruker_perkin = c("05_matches/matched_ftir_bruker_ftir_perkin.csv",
                                 "matched_ftir_bruker_ftir_perkin.csv"),
      matched_bruker_ldir   = c("05_matches/matched_ftir_bruker_ldir.csv",
                                 "matched_ftir_bruker_ldir.csv"),
      matched_perkin_ldir   = c("05_matches/matched_ldir_ftir_perkin.csv",
                                 "matched_ldir_ftir_perkin.csv"),
      # LDIR -> FTIR (Bruker): a run whose reference is FTIR (Bruker)
      matched_ldir_bruker   = c("05_matches/matched_ldir_ftir_bruker.csv",
                                 "matched_ldir_ftir_bruker.csv"),
      # Every instrument in the run's shared frame (pipeline >= 1.0.0); the
      # instrument frames below fall back to these when a run has no
      # Raman-pair files for an instrument
      aligned_ftir          = c("04_alignment/aligned_ftir_perkin.csv", ""),
      aligned_raman         = c("04_alignment/aligned_raman.csv", ""),
      aligned_ldir          = c("04_alignment/aligned_ldir.csv", ""),
      aligned_ftir_bruker   = c("04_alignment/aligned_ftir_bruker.csv", "")
    )
    for (nm in names(file_map)) {
      fp <- resolve(file_map[[nm]][1], file_map[[nm]][2])
      if (!is.null(fp)) data[[nm]] <- read.csv(fp, stringsAsFactors = FALSE)
    }

    # Transform params
    tp <- resolve("04_alignment/transform_params_ftir_perkin_raman.txt",
                  "transform_params.txt")
    if (!is.null(tp)) data$transform <- parse_transform_params(tp)

    # LDIR files (optional)
    ldir_map <- list(
      ldir_raman_matched   = c("05_matches/matched_ldir_raman.csv",
                                "ldir_raman_matched.csv"),
      unmatched_ldir       = c("05_matches/unmatched_ldir_vs_raman.csv",
                                "unmatched_ldir.csv"),
      triplets             = c("05_matches/triplets_3way.csv",
                                "triplets_3way.csv"),
      ldir_outlines        = c("02_joined/ldir_outlines.csv", ""),
      partner_status       = c("05_matches/partner_status.csv", ""),
      ldir_image_extracted = c("02_joined/ldir_image_extracted.csv",
                                "ldir_image_extracted.csv")
    )
    for (nm in names(ldir_map)) {
      fp <- resolve(ldir_map[[nm]][1], ldir_map[[nm]][2])
      if (!is.null(fp)) data[[nm]] <- read.csv(fp, stringsAsFactors = FALSE)
    }

  } else {
    # Flat: files have timestamps in the name. Find each by prefix.
    find_flat <- function(prefix, ext = "csv") {
      pat <- paste0("^", prefix, ".*\\.", ext, "$")
      hits <- list.files(run_info$dir, pattern = pat, full.names = TRUE)
      if (length(hits) == 0) return(NULL)
      hits[order(file.mtime(hits), decreasing = TRUE)][1]
    }

    for (info in list(
      list(nm = "matched",         prefix = "matched_particles"),
      list(nm = "unmatched_ftir",  prefix = "unmatched_ftir"),
      list(nm = "unmatched_raman", prefix = "unmatched_raman"),
      list(nm = "agreement",       prefix = "agreement_summary")
    )) {
      fp <- find_flat(info$prefix)
      if (!is.null(fp)) data[[info$nm]] <- read.csv(fp, stringsAsFactors = FALSE)
    }
    tp <- find_flat("transform_params", "txt")
    if (!is.null(tp)) data$transform <- parse_transform_params(tp)

    # LDIR files (flat format)
    for (info in list(
      list(nm = "ldir_raman_matched",  prefix = "ldir_raman_matched"),
      list(nm = "unmatched_ldir",      prefix = "unmatched_ldir"),
      list(nm = "triplets",            prefix = "triplets_3way"),
      list(nm = "ldir_image_extracted", prefix = "ldir_image_extracted"),
      list(nm = "matched_bruker_perkin", prefix = "matched_ftir_bruker_ftir_perkin"),
      list(nm = "matched_bruker_ldir",   prefix = "matched_ftir_bruker_ldir"),
      list(nm = "matched_perkin_ldir",   prefix = "matched_ldir_ftir_perkin")
    )) {
      fp <- find_flat(info$prefix)
      if (!is.null(fp)) data[[info$nm]] <- read.csv(fp, stringsAsFactors = FALSE)
    }
  }

  data <- annotate_ldir_gate(data, run_info$dir)
  data <- enrich_material_family(data)
  # An explicit NULL for every table the run does not have: `$` on a list
  # partial-matches, so without it data$matched would return
  # matched_ftir_bruker and data$unmatched_ftir unmatched_ftir_bruker in a run
  # without the FTIR (PerkinElmer) files.
  for (k in RUN_DATA_TABLES) if (!k %in% names(data)) data[k] <- list(NULL)
  data
}

# Every table load_run_data() can return (see the NULL entries above)
RUN_DATA_TABLES <- c(
  "matched", "unmatched_ftir", "unmatched_raman", "agreement", "matched_ftir_bruker",
  "unmatched_ftir_bruker", "matched_bruker_perkin", "matched_bruker_ldir",
  "matched_perkin_ldir", "matched_ldir_bruker", "aligned_ftir", "aligned_raman",
  "aligned_ldir", "aligned_ftir_bruker", "transform", "ldir_raman_matched",
  "unmatched_ldir", "triplets", "ldir_image_extracted")

# ---------------------------------------------------------------------------
# LDIR<->Raman acceptance gate + genuine-match classification
# ---------------------------------------------------------------------------
# ldir_force_complete_match = TRUE makes the pipeline pair EVERY LDIR particle
# with a Raman particle regardless of distance, so "matched" in the raw CSV is
# vacuous -- every LDIR is always paired. The per-pair `match_distance` (aligned
# coordinate Euclidean distance, recomputed after any TPS refinement) is the
# real signal: a pair is a genuine match only when it falls within the LDIR
# acceptance gate. Classifying here, once, keeps the summary, the overlay plot,
# and the hover/tables perfectly consistent -- the image agrees with the table.

# Return the LDIR<->Raman acceptance gate (um) for a run: the gate the run
# used (07_diagnostics/chance_pairs.csv), else the configured one in the run
# manifest's config snapshot, else the pipeline default (20 um).
ldir_acceptance_gate <- function(run_dir) {
  default_gate <- 20    # make_config() match_dist_threshold_ldir_um
  if (is.null(run_dir) || !nzchar(run_dir)) return(default_gate)
  # The gate the run matched LDIR <-> Raman with: since the per-run gate
  # (match_gate_from_sigma, 10-50 um) it is not the configured value but the
  # one recorded in 07_diagnostics/chance_pairs.csv. Re-gating with the
  # configured 20 um would drop pairs the pipeline made and scored.
  ch_path <- file.path(run_dir, "07_diagnostics", "chance_pairs.csv")
  if (file.exists(ch_path)) {
    ch <- tryCatch(utils::read.csv(ch_path, stringsAsFactors = FALSE), error = function(e) NULL)
    g <- suppressWarnings(as.numeric(ch$gate_um[ch$pair %in% "ldir_raman"]))
    g <- g[is.finite(g) & g > 0]
    if (length(g)) return(g[1])
  }
  man <- tryCatch(load_run_manifest(run_dir), error = function(e) NULL)
  cs  <- if (!is.null(man)) man$config_snapshot else NULL
  g <- NULL
  if (!is.null(cs)) {
    g <- cs$match_dist_threshold_ldir_um
    if (is.null(g)) g <- cs$match_dist_threshold_um
  }
  g <- suppressWarnings(as.numeric(unlist(g)))
  g <- g[is.finite(g)]
  if (length(g) == 0 || g[1] <= 0) return(default_gate)
  g[1]
}

# Tag each LDIR<->Raman pair with `within_gate` (TRUE = genuine match). Records
# the resolved gate on data$ldir_match_gate_um for the summary line.
annotate_ldir_gate <- function(data, run_dir) {
  m <- data$ldir_raman_matched
  if (is.null(m) || nrow(m) == 0) return(data)
  gate <- ldir_acceptance_gate(run_dir)
  data$ldir_match_gate_um <- gate
  data$ldir_adaptive_factor <- .ldir_adaptive_factor(run_dir)
  if ("match_distance" %in% names(m)) {
    m$within_gate <- .ldir_within_gate(m, gate, data$ldir_adaptive_factor)
  } else {
    # Legacy CSVs without a per-pair distance: preserve prior behaviour
    # (treat all forced pairs as matched) rather than silently dropping them.
    m$within_gate <- TRUE
  }
  data$ldir_raman_matched <- m
  data
}

# Recompute the within_gate classification against an explicit gate (um), as
# the viewer does with the run's recorded gate (annotate_ldir_gate() reads the
# same value from the manifest).
regate_ldir <- function(data, gate) {
  m <- data$ldir_raman_matched
  if (is.null(m) || nrow(m) == 0) return(data)
  if (is.null(gate) || !is.finite(gate) || gate <= 0) return(data)
  data$ldir_match_gate_um <- gate
  if ("match_distance" %in% names(m)) {
    m$within_gate <- .ldir_within_gate(m, gate, data$ldir_adaptive_factor %||% 0.15)
    data$ldir_raman_matched <- m
  }
  data
}

# The matcher widens the gate for large particles to adaptive_factor x the
# LDIR particle's major axis (match_adaptive_dist_factor); a 428 um particle
# matched at 58 um is within its gate although the base gate is 20 um.
.ldir_within_gate <- function(m, gate, factor) {
  major <- if ("ldir_major_um" %in% names(m)) suppressWarnings(as.numeric(m$ldir_major_um))
           else rep(NA_real_, nrow(m))
  g <- pmax(gate, factor * ifelse(is.na(major), 0, major))
  # A pair the matcher made by its extent rule (a large particle whose centre
  # the two instruments place differently) is not judged by the distance gate
  by_extent <- if ("match_rule" %in% names(m)) m$match_rule %in% "extent" else rep(FALSE, nrow(m))
  !is.na(m$match_distance) & (m$match_distance <= g | by_extent)
}

.ldir_adaptive_factor <- function(run_dir) {
  man <- if (!is.null(run_dir) && nzchar(run_dir))
    tryCatch(load_run_manifest(run_dir), error = function(e) NULL)
  f <- suppressWarnings(as.numeric(unlist(man$config_snapshot$match_adaptive_dist_factor)))
  if (length(f) && is.finite(f[1]) && f[1] >= 0) f[1] else 0.15
}

# Subset of an ldir_raman_matched frame that are genuine (within-gate) matches.
# When the frame has not been annotated (defensive: no within_gate column) every
# pair is treated as genuine, preserving legacy behaviour.
ldir_genuine_pairs <- function(m) {
  if (is.null(m) || nrow(m) == 0) return(m)
  if (!"within_gate" %in% names(m)) return(m)
  m[isTRUE_vec(m$within_gate), , drop = FALSE]
}

# Vectorised isTRUE (NA-safe): TRUE only where the value is exactly TRUE.
isTRUE_vec <- function(x) !is.na(x) & x

# Groups of particles linked by any pair on the overlay: the pairs with Raman
# and the direct ones (FTIR (Bruker) <-> FTIR (PerkinElmer), ... <-> LDIR), so
# a particle found by PerkinElmer and LDIR, or by four instruments of which
# only one pairs with Raman, is one group.
#
# legs: list of list(df = match table, a = list(inst, id, x, y), b = ...) with
#   the column names of each endpoint's instrument key, particle id and
#   aligned coordinates.
# Returns one row per particle: inst, id, x, y, group (integer), n_inst
# (instruments in its group); NULL when there are no pairs.
link_groups <- function(legs) {
  ends <- list(); edges <- list()
  for (l in legs) {
    m <- l$df
    if (is.null(m) || nrow(m) == 0 || !all(c(l$a$id, l$b$id) %in% names(m))) next
    ka <- paste(l$a$inst, m[[l$a$id]], sep = "\r"); kb <- paste(l$b$inst, m[[l$b$id]], sep = "\r")
    edges[[length(edges) + 1]] <- data.frame(a = ka, b = kb, stringsAsFactors = FALSE)
    for (e in list(list(k = ka, s = l$a), list(k = kb, s = l$b)))
      ends[[length(ends) + 1]] <- data.frame(
        key = e$k, inst = e$s$inst, id = as.character(m[[e$s$id]]),
        x = if (e$s$x %in% names(m)) m[[e$s$x]] else NA_real_,
        y = if (e$s$y %in% names(m)) m[[e$s$y]] else NA_real_, stringsAsFactors = FALSE)
  }
  if (length(edges) == 0) return(NULL)
  edges <- do.call(rbind, edges)
  nodes <- do.call(rbind, ends)
  nodes <- nodes[!duplicated(nodes$key), , drop = FALSE]
  # Connected components: every node takes the smallest label of its edges
  # until nothing changes
  comp <- stats::setNames(seq_len(nrow(nodes)), nodes$key)
  repeat {
    lo <- pmin(comp[edges$a], comp[edges$b])
    mins <- tapply(c(lo, lo), c(edges$a, edges$b), min)
    new <- comp; new[names(mins)] <- pmin(comp[names(mins)], mins)
    if (identical(new, comp)) break
    comp <- new
  }
  nodes$group <- as.integer(factor(comp[nodes$key]))
  n_inst <- tapply(nodes$inst, nodes$group, function(v) length(unique(v)))
  nodes$n_inst <- as.integer(n_inst[as.character(nodes$group)])
  nodes$key <- NULL
  rownames(nodes) <- NULL
  nodes
}

# ---- Overlay symbol view ------------------------------------------------------
# One symbol per group of linked particles: a circle in four fixed quarters,
# one per instrument, filled where that instrument found the particle.
# Quarter order (top-left, top-right, bottom-left, bottom-right); colours are
# INSTRUMENT_COLOURS, and the quarter position carries the instrument as
# well, so colour is never the only cue.
SYMBOL_SLOTS  <- c(ftir_pe = 1L, ftir_bruker = 2L, raman = 3L, ldir = 4L)
SYMBOL_COLOURS <- INSTRUMENT_COLOURS
SYMBOL_LABELS <- c(ftir_pe = "FTIR (PerkinElmer)", ftir_bruker = "FTIR (Bruker)",
                   raman = "Raman", ldir = "LDIR")

#' Symbols of the overlay: the linked groups (link_groups()) plus every shown
#' particle in none of them as a one-instrument group.
#'
#' @param grp link_groups() result (or NULL)
#' @param singles Named list, instrument key -> data.frame(particle_id, x, y)
#'   of the particles shown for that instrument
#' @return list(sym = data.frame(group, x, y, combo, n_inst), nodes =
#'   data.frame(inst, id, x, y, group)); combo lists the instruments in
#'   SYMBOL_SLOTS order joined by "+". NULL when there is nothing to show.
overlay_symbol_table <- function(grp, singles) {
  nodes <- if (is.null(grp)) NULL else grp[, c("inst", "id", "x", "y", "group")]
  next_g <- if (is.null(nodes) || nrow(nodes) == 0) 0L else max(nodes$group)
  for (k in names(singles)) {
    d <- singles[[k]]
    if (is.null(d) || nrow(d) == 0) next
    ids <- as.character(d$particle_id)
    keep <- is.finite(d$x) & is.finite(d$y) &
      !(ids %in% if (is.null(nodes)) character(0) else nodes$id[nodes$inst == k])
    if (!any(keep)) next
    nodes <- rbind(nodes, data.frame(inst = k, id = ids[keep], x = d$x[keep], y = d$y[keep],
                                     group = next_g + seq_len(sum(keep)), stringsAsFactors = FALSE))
    next_g <- next_g + sum(keep)
  }
  if (is.null(nodes) || nrow(nodes) == 0) return(NULL)
  slot <- names(SYMBOL_SLOTS)
  combo <- tapply(nodes$inst, nodes$group, function(v) paste(slot[slot %in% v], collapse = "+"))
  g <- names(combo)
  sym <- data.frame(group = as.integer(g),
                    x = as.numeric(tapply(nodes$x, nodes$group, mean, na.rm = TRUE)[g]),
                    y = as.numeric(tapply(nodes$y, nodes$group, mean, na.rm = TRUE)[g]),
                    combo = as.character(combo), stringsAsFactors = FALSE)
  sym$n_inst <- lengths(strsplit(sym$combo, "+", fixed = TRUE))
  list(sym = sym, nodes = nodes)
}

#' Polygons of the symbols: an outline circle per symbol and a filled quarter
#' per instrument that found it. r = radius in data units.
#' @return list(outline = data.frame(x, y, g), quarters = data.frame(x, y, g, inst))
overlay_symbol_geometry <- function(sym, r, n_arc = 8L) {
  n <- nrow(sym)
  t <- seq(0, 2 * pi, length.out = 4L * n_arc + 1L)
  outline <- data.frame(x = rep(sym$x, each = length(t)) + r * cos(t),
                        y = rep(sym$y, each = length(t)) + r * sin(t),
                        g = rep(seq_len(n), each = length(t)))
  spl <- strsplit(sym$combo, "+", fixed = TRUE)
  q <- data.frame(i = rep(seq_len(n), lengths(spl)), inst = unlist(spl), stringsAsFactors = FALSE)
  if (nrow(q) == 0) return(list(outline = outline, quarters = NULL))
  # Quarter start angles: top-left 90, top-right 0, bottom-left 180, bottom-right 270 deg
  a0 <- c(90, 0, 180, 270)[SYMBOL_SLOTS[q$inst]] * pi / 180
  arc <- seq(0, pi / 2, length.out = n_arc)
  m <- length(arc) + 1L
  ang <- as.vector(t(outer(a0, arc, "+")))
  cx <- rep(sym$x[q$i], each = m); cy <- rep(sym$y[q$i], each = m)
  ring <- rep(c(0, rep(1, length(arc))), nrow(q))
  ang_full <- as.vector(rbind(a0, matrix(ang, nrow = length(arc))))
  quarters <- data.frame(x = cx + ring * r * cos(ang_full), y = cy + ring * r * sin(ang_full),
                         g = rep(seq_len(nrow(q)), each = m), inst = rep(q$inst, each = m),
                         stringsAsFactors = FALSE)
  list(outline = outline, quarters = quarters)
}

# Helper: add <prefix>_material_family columns for every <prefix>_material
# column in the named match tables, so the overlay can filter any instrument
# side on harmonized family names -- including the cross-instrument pair tables.
enrich_material_family <- function(data) {
  match_tables <- c("matched", "matched_ftir_bruker", "ldir_raman_matched",
                    "matched_bruker_perkin", "matched_bruker_ldir",
                    "matched_perkin_ldir", "matched_ldir_bruker")
  for (tbl in match_tables) {
    d <- data[[tbl]]
    if (is.null(d) || nrow(d) == 0) next
    mat_cols <- grep("_material$", names(d), value = TRUE)
    for (mc in mat_cols) {
      fam <- sub("_material$", "_material_family", mc)
      d[[fam]] <- classify_family_vec(d[[mc]])
    }
    data[[tbl]] <- d
  }
  data
}

# ---------------------------------------------------------------------------
# Parse transform_params.txt into a structured list
# ---------------------------------------------------------------------------
parse_transform_params <- function(filepath) {
  lines <- readLines(filepath, warn = FALSE)

  get_val <- function(key) {
    pat <- paste0("^", key, ":\\s*")
    idx <- grep(pat, lines)
    if (length(idx) == 0) return(NA)
    trimws(sub(pat, "", lines[idx[1]]))
  }

  get_num <- function(key) as.numeric(get_val(key))

  get_row <- function(key) {
    v <- get_val(key)
    if (is.na(v)) return(NULL)
    as.numeric(strsplit(gsub("\\s+", "", v), ",")[[1]])
  }

  # 3x3 transform matrix (FTIR_norm -> Raman_norm)
  r1 <- get_row("matrix_row1")
  r2 <- get_row("matrix_row2")
  r3 <- get_row("matrix_row3")
  M <- NULL
  if (!is.null(r1) && !is.null(r2) && !is.null(r3)) {
    M <- rbind(r1, r2, r3)
  }

  # FTIR scan bounds (optional -- present in newer pipeline output)
  scan_xmin <- get_num("ftir_scan_xmin")
  scan_xmax <- get_num("ftir_scan_xmax")
  scan_ymin <- get_num("ftir_scan_ymin")
  scan_ymax <- get_num("ftir_scan_ymax")
  scan_bounds <- NULL
  if (!is.na(scan_xmax)) {
    scan_bounds <- list(xmin = scan_xmin, xmax = scan_xmax,
                        ymin = scan_ymin, ymax = scan_ymax)
  }

  list(
    scale         = get_num("scale"),
    rotation_deg  = get_num("rotation_deg"),
    reflected     = tolower(get_val("reflected")) == "true",
    M             = M,
    ftir_centroid  = c(get_num("ftir_centroid_x"), get_num("ftir_centroid_y")),
    raman_centroid = c(get_num("raman_centroid_x"), get_num("raman_centroid_y")),
    ftir_scan_bounds = scan_bounds
  )
}

# ---------------------------------------------------------------------------
# Build the full 3x3 transform: FTIR original coords -> Raman coords
#   x_aligned = M * (x_orig - ftir_centroid) + raman_centroid
# ---------------------------------------------------------------------------
build_full_transform <- function(transform) {
  # Both FTIR aligned and Raman are displayed in the normalized (centered) frame.
  # Pipeline: x_norm = x_orig - ftir_centroid, then x_aligned = M * x_norm.
  # So full transform: subtract ftir centroid, then apply M.  No raman centroid added.
  T1 <- diag(3)
  T1[1, 3] <- -transform$ftir_centroid[1]
  T1[2, 3] <- -transform$ftir_centroid[2]

  # Full: M %*% T1  (maps FTIR original -> normalized aligned frame)
  transform$M %*% T1
}

# ---------------------------------------------------------------------------
# Transform 2D points with a 3x3 homogeneous matrix
# ---------------------------------------------------------------------------
transform_points <- function(x, y, M_full) {
  pts <- rbind(x, y, rep(1, length(x)))
  result <- M_full %*% pts
  list(x = result[1, ], y = result[2, ])
}

# ---------------------------------------------------------------------------
# Build per-instrument data frames from pipeline output
# ---------------------------------------------------------------------------
build_instrument_dfs <- function(data) {
  result <- list()

  # --- FTIR (PerkinElmer) ---
  ftir_parts <- list()
  if (!is.null(data$matched) && nrow(data$matched) > 0) {
    m <- data$matched
    ftir_parts[[1]] <- data.frame(
      particle_id  = m$ftir_particle_id,
      x = m$ftir_x_aligned, y = m$ftir_y_aligned,
      x_orig = m$ftir_x_um, y_orig = m$ftir_y_um,
      area_um2 = m$ftir_area_um2,
      major_um = m$ftir_major_um, minor_um = m$ftir_minor_um,
      feret_max = m$ftir_feret_max_um,
      material = m$ftir_material, quality = m$ftir_quality,
      match_status = "matched", match_id = m$match_id,
      matched_to_raman = TRUE,
      stringsAsFactors = FALSE)
  }
  if (!is.null(data$unmatched_ftir) && nrow(data$unmatched_ftir) > 0) {
    u <- data$unmatched_ftir
    ftir_parts[[length(ftir_parts) + 1]] <- data.frame(
      particle_id = u$particle_id,
      x = u$x_aligned, y = u$y_aligned,
      x_orig = u$x_um, y_orig = u$y_um,
      area_um2 = u$area_um2,
      major_um = u$major_um, minor_um = u$minor_um,
      feret_max = u$feret_max_um,
      material = u$material, quality = u$quality,
      match_status = "unmatched", match_id = NA_integer_,
      matched_to_raman = FALSE,
      stringsAsFactors = FALSE)
  }
  result$ftir <- do.call(rbind, ftir_parts)
  if (!is.null(result$ftir))
    result$ftir$material_family <- classify_family_vec(result$ftir$material)

  # --- Raman ---
  raman_parts <- list()
  if (!is.null(data$matched) && nrow(data$matched) > 0) {
    m <- data$matched
    raman_parts[[1]] <- data.frame(
      particle_id = m$raman_particle_id,
      x = m$raman_x_norm, y = m$raman_y_norm,
      x_orig = m$raman_x_um, y_orig = m$raman_y_um,
      area_um2 = m$raman_area_um2,
      major_um = m$raman_major_um, minor_um = m$raman_minor_um,
      feret_max = m$raman_feret_max_um,
      material = m$raman_material, quality = m$raman_quality,
      match_status = "matched", match_id = m$match_id,
      matched_to_ftir_perkin = TRUE,
      stringsAsFactors = FALSE)
  }
  if (!is.null(data$unmatched_raman) && nrow(data$unmatched_raman) > 0) {
    u <- data$unmatched_raman
    raman_parts[[length(raman_parts) + 1]] <- data.frame(
      particle_id = u$particle_id,
      x = u$x_norm, y = u$y_norm,
      x_orig = u$x_um, y_orig = u$y_um,
      area_um2 = u$area_um2,
      major_um = u$major_um, minor_um = u$minor_um,
      feret_max = u$feret_max_um,
      material = u$material, quality = u$quality,
      match_status = "unmatched", match_id = NA_integer_,
      matched_to_ftir_perkin = FALSE,
      stringsAsFactors = FALSE)
  }
  result$raman <- do.call(rbind, raman_parts)
  if (!is.null(result$raman))
    result$raman$material_family <- classify_family_vec(result$raman$material)

  # Add LDIR->Raman match flag if LDIR-Raman match data available. Only
  # genuine (within-gate) pairs count as matched -- an over-gate forced pairing
  # leaves the Raman particle effectively unmatched to LDIR.
  if (!is.null(result$raman) && nrow(result$raman) > 0 &&
      !is.null(data$ldir_raman_matched) && nrow(data$ldir_raman_matched) > 0) {
    genuine <- ldir_genuine_pairs(data$ldir_raman_matched)
    result$raman$matched_to_ldir <- result$raman$particle_id %in%
      genuine$raman_particle_id
  } else if (!is.null(result$raman) && nrow(result$raman) > 0) {
    result$raman$matched_to_ldir <- FALSE
  }

  # --- LDIR ---
  ldir_parts <- list()
  if (!is.null(data$ldir_raman_matched) && nrow(data$ldir_raman_matched) > 0) {
    m <- data$ldir_raman_matched
    # Safeguard: ensure aligned columns exist; fall back to originals with warning
    has_aligned <- "ldir_x_aligned" %in% names(m)
    if (!has_aligned) {
      message("[Particle Viewer] WARNING: ldir_raman_matched.csv missing ldir_x_aligned; ",
              "falling back to ldir_x_um (original coordinates)")
    }
    # Genuine match = within the acceptance gate. Over-gate rows are forced
    # pairings (ldir_force_complete_match); report them as unmatched LDIR so the
    # summary, the overlay (lone red point), and the tables all agree.
    within <- if ("within_gate" %in% names(m)) isTRUE_vec(m$within_gate) else rep(TRUE, nrow(m))
    ldir_parts[[1]] <- data.frame(
      particle_id = m$ldir_particle_id,
      x = if (has_aligned) m$ldir_x_aligned else m$ldir_x_um,
      y = if (has_aligned) m$ldir_y_aligned else m$ldir_y_um,
      x_orig = m$ldir_x_um, y_orig = m$ldir_y_um,
      area_um2 = m$ldir_area_um2,
      major_um = m$ldir_major_um, minor_um = m$ldir_minor_um,
      feret_max = m$ldir_feret_max_um,
      material = m$ldir_material, quality = m$ldir_quality,
      match_status = ifelse(within, "matched", "unmatched"),
      match_id = ifelse(within, m$match_id, NA_integer_),
      matched_to_raman = within,
      match_score       = if ("match_score"           %in% names(m)) m$match_score           else NA_real_,
      coord_match_cost  = if ("ldir_coord_match_cost" %in% names(m)) m$ldir_coord_match_cost else NA_real_,
      stringsAsFactors = FALSE)
  }
  if (!is.null(data$unmatched_ldir) && nrow(data$unmatched_ldir) > 0) {
    u <- data$unmatched_ldir
    ldir_parts[[length(ldir_parts) + 1]] <- data.frame(
      particle_id = u$particle_id,
      x = if ("x_aligned" %in% names(u)) u$x_aligned else u$x_um,
      y = if ("y_aligned" %in% names(u)) u$y_aligned else u$y_um,
      x_orig = u$x_um, y_orig = u$y_um,
      area_um2 = u$area_um2,
      major_um = u$major_um, minor_um = u$minor_um,
      feret_max = u$feret_max_um,
      material = u$material, quality = u$quality,
      match_status = "unmatched", match_id = NA_integer_,
      matched_to_raman = FALSE,
      match_score      = NA_real_,
      coord_match_cost = if ("coord_match_cost" %in% names(u)) u$coord_match_cost else NA_real_,
      stringsAsFactors = FALSE)
  }
  result$ldir <- if (length(ldir_parts) > 0) do.call(rbind, ldir_parts) else NULL
  if (!is.null(result$ldir))
    result$ldir$material_family <- classify_family_vec(result$ldir$material)

  # --- FTIR Bruker (matched + unmatched, with aligned coordinates when available) ---
  ftir_bruker_parts <- list()
  if (!is.null(data$matched_ftir_bruker) && nrow(data$matched_ftir_bruker) > 0) {
    m <- data$matched_ftir_bruker
    ftir_bruker_parts[[1]] <- data.frame(
      particle_id      = m$ftir_particle_id,
      x                = m$ftir_x_aligned,
      y                = m$ftir_y_aligned,
      x_orig           = m$ftir_x_um,
      y_orig           = m$ftir_y_um,
      area_um2         = m$ftir_area_um2,
      major_um         = m$ftir_major_um,
      minor_um         = m$ftir_minor_um,
      feret_max        = m$ftir_feret_max_um,
      material         = m$ftir_material,
      quality          = m$ftir_quality,
      match_status     = "matched",
      match_id         = m$match_id,
      matched_to_raman = TRUE,
      stringsAsFactors = FALSE)
  }
  if (!is.null(data$unmatched_ftir_bruker) && nrow(data$unmatched_ftir_bruker) > 0) {
    u <- data$unmatched_ftir_bruker
    has_aligned <- "x_aligned" %in% names(u)
    ftir_bruker_parts[[length(ftir_bruker_parts) + 1]] <- data.frame(
      particle_id      = u$particle_id,
      x                = if (has_aligned) u$x_aligned else u$x_um,
      y                = if (has_aligned) u$y_aligned else u$y_um,
      x_orig           = u$x_um,
      y_orig           = u$y_um,
      area_um2         = u$area_um2,
      major_um         = u$major_um,
      minor_um         = u$minor_um,
      feret_max        = u$feret_max_um,
      material         = u$material,
      quality          = u$quality,
      match_status     = "unmatched",
      match_id         = NA_integer_,
      matched_to_raman = FALSE,
      stringsAsFactors = FALSE)
  }
  result$ftir_bruker <- if (length(ftir_bruker_parts) > 0) do.call(rbind, ftir_bruker_parts) else NULL
  if (!is.null(result$ftir_bruker))
    result$ftir_bruker$material_family <- classify_family_vec(result$ftir_bruker$material)

  # Instruments without Raman-pair files (a run without Raman, or Raman
  # without FTIR PerkinElmer): every particle from the shared-frame file.
  # With pair files: add the particles they do not list -- those below the
  # quality cutoff, which are not matched (match_quality_filter) but are
  # still shown.
  for (inst in names(INSTRUMENT_PAIR_COLUMNS)) {
    d <- instrument_df_from_aligned(data, inst)
    if (is.null(d)) next
    cur <- result[[inst]]
    if (is.null(cur) || nrow(cur) == 0) { result[[inst]] <- d; next }
    extra <- d[!d$particle_id %in% as.character(cur$particle_id), , drop = FALSE]
    if (nrow(extra) == 0) next
    for (k in setdiff(names(cur), names(extra)))
      extra[[k]] <- if (is.logical(cur[[k]])) FALSE else NA
    extra$match_status <- "unmatched"
    result[[inst]] <- rbind(cur, extra[, names(cur), drop = FALSE])
  }

  # Pair confidence: the highest p_true of any pair the particle is in (runs
  # before p_true existed: NA)
  for (inst in names(INSTRUMENT_PAIR_COLUMNS)) {
    d <- result[[inst]]
    if (is.null(d) || nrow(d) == 0) next
    best <- rep(NA_real_, nrow(d))
    for (tbl in names(INSTRUMENT_PAIR_COLUMNS[[inst]])) {
      m <- data[[tbl]]
      id_col <- paste0(INSTRUMENT_PAIR_COLUMNS[[inst]][[tbl]], "_particle_id")
      if (is.null(m) || nrow(m) == 0 || !"p_true" %in% names(m) || !id_col %in% names(m)) next
      if (identical(tbl, "ldir_raman_matched")) m <- ldir_genuine_pairs(m)
      p <- m$p_true[match(as.character(d$particle_id), as.character(m[[id_col]]))]
      best <- pmax(best, p, na.rm = TRUE)
    }
    result[[inst]]$p_true <- ifelse(d$match_status == "matched", best, NA_real_)
  }

  # One row per particle: a particle with an additional pair (two particles
  # of one instrument on one of another) appears twice in its match table.
  # The primary pair comes first in the table and is the row kept.
  for (inst in names(result)) {
    d <- result[[inst]]
    if (is.null(d) || nrow(d) == 0 || !"particle_id" %in% names(d)) next
    dup <- duplicated(as.character(d$particle_id))
    if (any(dup)) result[[inst]] <- d[!dup, , drop = FALSE]
  }

  # Above / below the instrument's quality cutoff (the run's settings): the
  # pipeline matches only particles above it
  cut <- quality_cutoffs(tryCatch(load_run_manifest(data$run_dir)$config_snapshot,
                                  error = function(e) NULL))
  for (inst in names(result)) {
    d <- result[[inst]]
    if (is.null(d) || nrow(d) == 0) next
    q <- suppressWarnings(as.numeric(d$quality))
    c0 <- cut[[inst]] %||% 0
    result[[inst]]$passes_cutoff <- if (c0 <= 0 || all(is.na(q))) TRUE else !is.na(q) & q >= c0
  }

  # An explicit NULL for an absent instrument: result$ftir would otherwise
  # partial-match ftir_bruker
  for (k in c("ftir", "raman", "ldir", "ftir_bruker"))
    if (!k %in% names(result)) result[k] <- list(NULL)
  result
}


# Match tables of a run and, per instrument, its column prefix in each
# (the prefixes are fixed per file, whichever instrument was the reference).
INSTRUMENT_PAIR_COLUMNS <- list(
  ftir        = c(matched = "ftir", matched_perkin_ldir = "ftir",
                  matched_bruker_perkin = "ftir_perkin"),
  raman       = c(matched = "raman", matched_ftir_bruker = "raman",
                  ldir_raman_matched = "raman"),
  ldir        = c(ldir_raman_matched = "ldir", matched_perkin_ldir = "ldir",
                  matched_bruker_ldir = "ldir", matched_ldir_bruker = "ldir"),
  ftir_bruker = c(matched_ftir_bruker = "ftir", matched_bruker_perkin = "ftir_bruker",
                  matched_bruker_ldir = "ftir_bruker", matched_ldir_bruker = "ftir_bruker"))

# One instrument's frame from 04_alignment/aligned_<instrument>.csv: every
# particle at x_aligned / y_aligned, "matched" when any match table pairs it.
# matched_to_<other instrument> flags which partner. NULL without the file.
instrument_df_from_aligned <- function(data, inst) {
  a <- data[[paste0("aligned_", inst)]]
  if (is.null(a) || nrow(a) == 0) return(NULL)
  col <- function(k, default = NA) if (k %in% names(a)) a[[k]] else rep(default, nrow(a))
  d <- data.frame(
    particle_id = as.character(a$particle_id),
    x = a$x_aligned, y = a$y_aligned,
    x_orig = col("x_um"), y_orig = col("y_um"),
    area_um2 = col("area_um2"), major_um = col("major_um"), minor_um = col("minor_um"),
    feret_max = col("feret_max_um"), material = col("material", NA_character_),
    quality = col("quality"), stringsAsFactors = FALSE)
  any_match <- rep(FALSE, nrow(d))
  for (other in setdiff(names(INSTRUMENT_PAIR_COLUMNS), inst)) {
    hit <- rep(FALSE, nrow(d))
    for (tbl in intersect(names(INSTRUMENT_PAIR_COLUMNS[[inst]]),
                          names(INSTRUMENT_PAIR_COLUMNS[[other]]))) {
      m <- data[[tbl]]
      id_col <- paste0(INSTRUMENT_PAIR_COLUMNS[[inst]][[tbl]], "_particle_id")
      if (is.null(m) || nrow(m) == 0 || !id_col %in% names(m)) next
      if (identical(tbl, "ldir_raman_matched")) m <- ldir_genuine_pairs(m)
      hit <- hit | d$particle_id %in% as.character(m[[id_col]])
    }
    d[[paste0("matched_to_", if (other == "ftir") "ftir_perkin" else other)]] <- hit
    any_match <- any_match | hit
  }
  d$match_status <- ifelse(any_match, "matched", "unmatched")
  d$match_id <- NA_integer_
  d$material_family <- classify_family_vec(d$material)
  # Which instruments "matched" refers to here (the viewer's labels)
  flags <- grep("^matched_to_", names(d), value = TRUE)
  attr(d, "match_partners") <- unname(INSTRUMENT_DISPLAY[
    sub("^matched_to_", "", flags[vapply(flags, function(f) any(d[[f]]), logical(1))])])
  d
}

# Quality cutoffs per viewer instrument key, from a run's config snapshot
# (pipeline defaults when a value is missing): FTIR AAU, Raman HQI, LDIR quality
quality_cutoffs <- function(cfg = NULL) {
  v <- function(k, d) {
    x <- suppressWarnings(as.numeric(unlist(cfg[[k]])))
    if (length(x) && is.finite(x[1])) x[1] else d
  }
  ftir <- v("ftir_agreement_min_quality", 0.70)
  list(ftir = ftir, ftir_bruker = ftir, raman = v("raman_hqi_threshold", 70),
       ldir = v("ldir_hqi_unknown_threshold", 0.85))
}

#' Unmatched particles that the pipeline could have matched: above the
#' instrument's quality cutoff and the minimum size, as the run log counts
#' them (a particle below either is never offered to the matcher).
#' @param df Viewer instrument frame (match_status, quality, feret_max)
#' @param cutoff Quality cutoff of the instrument (0 / NULL: none)
#' @param min_size min_particle_size_um of the run
count_unmatched_matchable <- function(df, cutoff = 0, min_size = 20) {
  if (is.null(df) || !nrow(df)) return(0L)
  q <- suppressWarnings(as.numeric(df$quality))
  q_ok <- if (is.null(cutoff) || cutoff <= 0 || all(is.na(q))) rep(TRUE, nrow(df)) else !is.na(q) & q >= cutoff
  s <- suppressWarnings(as.numeric(df$feret_max))
  s_ok <- if (is.null(s) || !length(s)) rep(TRUE, nrow(df)) else is.na(s) | s >= min_size
  sum(df$match_status == "unmatched" & q_ok & s_ok)
}

INSTRUMENT_DISPLAY <- c(raman = "Raman", ftir_perkin = "FTIR", ldir = "LDIR",
                        ftir_bruker = "FTIR (Bruker)")

#' The partner(s) an instrument frame's "matched" status refers to: those
#' recorded by instrument_df_from_aligned(), else the frame's classic Raman
#' (or, for Raman, FTIR PerkinElmer) pairing.
match_partner_label <- function(df, default) {
  p <- attr(df, "match_partners")
  if (is.null(p)) default
  else if (length(p) == 0) "another instrument"
  else paste(p, collapse = " / ")
}


# ---------------------------------------------------------------------------
# Plastics summary using canonical classify_family_vec() from 08b_material_map.R
# ---------------------------------------------------------------------------

#' Count unique particles per polymer family and category in a device data frame.
#'
#' Uses classify_family_vec() to map raw material names to canonical families,
#' then classify_category() to group into Synthetic/Semi-synthetic/Natural/...
#'
#' @param df Device data frame from build_instrument_dfs() (must have a
#'   \code{material} column).
#' @return data.frame(family, category, n) sorted by category then n desc,
#'   or an empty frame when no particles have classifiable materials.
summarise_plastics <- function(df) {
  if (is.null(df) || nrow(df) == 0 || !"material" %in% names(df))
    return(data.frame(family = character(0), category = character(0),
                      n = integer(0)))
  families <- classify_family_vec(df$material)
  categories <- classify_category_vec(families)
  # Exclude Unknown
  keep <- families != "Unknown"
  if (!any(keep))
    return(data.frame(family = character(0), category = character(0),
                      n = integer(0)))
  tbl <- as.data.frame(table(family = families[keep]), stringsAsFactors = FALSE)
  names(tbl) <- c("family", "n")
  tbl$n <- as.integer(tbl$n)
  tbl$category <- classify_category_vec(tbl$family)
  # Sort by category (Synthetic first, see material_category_levels), within
  # each by n desc
  cat_order <- material_category_levels
  tbl$cat_rank <- match(tbl$category, cat_order, nomatch = 99)
  tbl <- tbl[order(tbl$cat_rank, -tbl$n), ]
  tbl$cat_rank <- NULL
  rownames(tbl) <- NULL
  tbl
}

# ---------------------------------------------------------------------------
# Coordinate bounds from particle data (safe for NULL / empty inputs)
# ---------------------------------------------------------------------------
compute_bounds <- function(...) {
  dfs <- list(...)
  all_x <- unlist(lapply(dfs, function(d) if (!is.null(d) && nrow(d) > 0) d$x))
  all_y <- unlist(lapply(dfs, function(d) if (!is.null(d) && nrow(d) > 0) d$y))
  all_x <- all_x[is.finite(all_x)]
  all_y <- all_y[is.finite(all_y)]
  if (length(all_x) == 0 || length(all_y) == 0) {
    return(list(x = c(-1000, 1000), y = c(-1000, 1000)))
  }
  pad <- 200
  list(
    x = c(min(all_x) - pad, max(all_x) + pad),
    y = c(min(all_y) - pad, max(all_y) + pad)
  )
}



# Detect image format from file signature (magic bytes)
# Returns: PNG, JPEG, TIFF, BMP, WEBP, or unknown
sniff_image_type <- function(path) {
  if (is.null(path) || !file.exists(path)) return("unknown")
  hdr <- tryCatch(as.integer(readBin(path, "raw", n = 12)), error = function(e) integer(0))
  if (length(hdr) < 4) return("unknown")
  if (hdr[1] == 137 && hdr[2] == 80 && hdr[3] == 78 && hdr[4] == 71) return("PNG")
  if (hdr[1] == 255 && hdr[2] == 216 && hdr[3] == 255) return("JPEG")
  if ((hdr[1] == 73 && hdr[2] == 73 && hdr[3] == 42 && hdr[4] == 0) ||
      (hdr[1] == 77 && hdr[2] == 77 && hdr[3] == 0 && hdr[4] == 42)) return("TIFF")
  if (hdr[1] == 66 && hdr[2] == 77) return("BMP")
  if (length(hdr) >= 12 && hdr[1] == 82 && hdr[2] == 73 && hdr[3] == 70 && hdr[4] == 70 &&
      hdr[9] == 87 && hdr[10] == 69 && hdr[11] == 66 && hdr[12] == 80) return("WEBP")
  "unknown"
}

# ---------------------------------------------------------------------------
# Load an image (any format) as a raster array for ggplot annotation.
# Accepts PNG, JPEG, TIFF, BMP, WEBP regardless of extension.
# Uses magick for broadest format support, with pkg-specific fallbacks.
# annotation_raster places row 1 at ymax (top of plot).  Standard images
# already have row 1 = top of the visual image, which corresponds to max-Y
# in Cartesian / stage coordinates.  So NO vertical flip is needed.
# ---------------------------------------------------------------------------
load_image_raster <- function(path, max_dim = NULL) {
  opaque_if_blank(.load_image_raster(path, max_dim))
}

.load_image_raster <- function(path, max_dim = NULL) {
  # fileInput(multiple = TRUE) delivers a vector of datapaths; the scalar
  # conditions below would then error ("condition has length > 1") and the
  # calling observer would die without ever setting the image.
  if (length(path) > 1) {
    message("[Particle Viewer] load_image_raster: got ", length(path),
            " paths; using the first one only")
    path <- path[1]
  }
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NULL)

  typ <- sniff_image_type(path)

  # Large BMP (WITec micrographs): downsize strip by strip from disk; neither
  # R nor ImageMagick then holds the full image (ImageMagick refuses 1-2 GB
  # files under its default resource limits)
  if (!is.null(max_dim) && typ == "BMP") {
    d <- bmp_dimensions(path)
    if (!is.null(d) && max(d) > max_dim) {
      arr <- tryCatch(read_bmp_downsized(path, max_dim = max_dim), error = function(e) NULL)
      if (!is.null(arr)) {
        message("[Particle Viewer] ", basename(path), ": ", d[[1]], " x ", d[[2]],
                " px shown at ", ncol(arr), " x ", nrow(arr), " px")
        return(arr)
      }
    }
  }

  # Large images: resize in ImageMagick first, so the full-size pixels never
  # become an R array
  if (!is.null(max_dim) && requireNamespace("magick", quietly = TRUE)) {
    arr <- tryCatch({
      img_mg <- magick::image_read(path)
      if (length(img_mg) > 1) img_mg <- img_mg[1]
      info <- magick::image_info(img_mg)
      if (max(info$width, info$height) <= max_dim) NULL else {
        img_mg <- magick::image_resize(img_mg, paste0(max_dim, "x", max_dim))
        img_rgb <- magick::image_convert(img_mg, colorspace = "sRGB")
        out <- magick_bitmap_array(magick::image_data(img_rgb, channels = "rgba")) / 255
        message("[Particle Viewer] ", basename(path), ": ", info$width, " x ", info$height,
                " px shown at ", ncol(out), " x ", nrow(out), " px")
        attr(out, "resized_from_px") <- c(info$width, info$height)
        out
      }
    }, error = function(e) NULL)
    if (!is.null(arr)) return(arr)
  }

  # PNG: always use png::readPNG -- avoids magick's image_data() producing
  # tiled/colour-distorted arrays for RGBA PNGs (e.g. FTIR false-colour images).
  if (typ == "PNG") {
    return(tryCatch(png::readPNG(path), error = function(e) NULL))
  }

  # JPEG: prefer the jpeg package (correct sRGB, no intermediate conversion).
  if (typ == "JPEG" && requireNamespace("jpeg", quietly = TRUE)) {
    return(tryCatch(jpeg::readJPEG(path), error = function(e) NULL))
  }

  # Other formats (TIFF, BMP, WEBP, ...): use magick when available.
  if (requireNamespace("magick", quietly = TRUE)) {
    arr <- tryCatch({
      img_mg  <- magick::image_read(path)
      if (length(img_mg) > 1) img_mg <- img_mg[1]
      img_rgb <- magick::image_convert(img_mg, colorspace = "sRGB")
      raw_data <- magick::image_data(img_rgb, channels = "rgba")
      magick_bitmap_array(raw_data) / 255   # [H, W, 4] RGBA raster
    }, error = function(e) NULL)
    if (!is.null(arr)) return(arr)
  }

  # BMP without magick (or magick failed): dependency-free reader from
  # R/read_bmp.R covers the uncompressed 8/24/32-bit BMPs that instrument
  # software exports.
  if (typ == "BMP") {
    arr <- tryCatch(read_bmp_raster(path), error = function(e) NULL)
    if (!is.null(arr)) return(arr)
    message("[Particle Viewer] read_bmp_raster could not decode ",
            basename(path), " (compressed or unusual BMP variant)")
  }

  # Last-resort extension-based fallback
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tif", "tiff", "bmp", "webp"))
    warning("Install magick for TIFF/WEBP and compressed-BMP support ",
            "in the Shiny viewer.")
  raw <- tryCatch(png::readPNG(path), error = function(e) NULL)
  if (is.null(raw) && requireNamespace("jpeg", quietly = TRUE))
    raw <- tryCatch(jpeg::readJPEG(path), error = function(e) NULL)
  raw
}

# ---------------------------------------------------------------------------
# Downsample a raster array so its longest edge is <= max_dim pixels.
# Uses block-average (box filter) pooling -- antialiased and dependency-free --
# with stride subsampling as a fallback for degenerate aspect ratios.
# Accepts 2D (grayscale) or 3D (H x W x channels) arrays; returns same form.
# The original pixel dimensions are recorded as attributes so callers that
# convert pixels to um (e.g. TIFF DPI metadata, which refers to the ORIGINAL
# file) can correct their scale for the reduced raster.
# ---------------------------------------------------------------------------
downsample_raster <- function(raw, max_dim = BG_IMAGE_MAX_DIM) {
  d <- dim(raw)
  if (is.null(d) || length(d) < 2) return(raw)
  h <- d[1]; w <- d[2]
  if (max(h, w) <= max_dim) return(raw)
  k <- ceiling(max(h, w) / max_dim)

  out <- if (h >= k && w >= k) {
    pool <- function(m) {
      hh <- (nrow(m) %/% k) * k
      ww <- (ncol(m) %/% k) * k
      m <- m[seq_len(hh), seq_len(ww), drop = FALSE]
      m <- rowsum(m, rep(seq_len(hh %/% k), each = k)) / k
      t(rowsum(t(m), rep(seq_len(ww %/% k), each = k))) / k
    }
    if (length(d) == 2) pool(raw)
    else vapply(seq_len(d[3]), function(ch) pool(raw[, , ch]),
                matrix(0, h %/% k, w %/% k))
  } else {
    # Extreme aspect ratio: block pooling would collapse the short axis
    rows <- seq(1, h, by = k)
    cols <- seq(1, w, by = k)
    if (length(d) == 2) raw[rows, cols, drop = FALSE]
    else raw[rows, cols, , drop = FALSE]
  }

  attr(out, "orig_width_px")  <- w
  attr(out, "orig_height_px") <- h
  out
}

# ---------------------------------------------------------------------------
# Auto-detect um-per-pixel scale from TIFF resolution metadata.
# Returns NULL silently when: not a TIFF, magick unavailable, metadata absent,
# or the value looks like a screen-default (72/96/150 DPI) rather than a real
# instrument-calibrated resolution.
# ---------------------------------------------------------------------------
extract_tiff_um_per_px <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  if (sniff_image_type(path) != "TIFF") return(NULL)
  if (!requireNamespace("magick", quietly = TRUE)) return(NULL)
  tryCatch({
    img   <- magick::image_read(path)
    info  <- magick::image_info(img)
    units <- info$units
    if (is.na(units) || units == "Undefined") return(NULL)

    # density may be "NxN" string or numeric
    dens <- info$density
    if (is.character(dens)) dens <- as.numeric(strsplit(dens, "x")[[1]][1])
    if (is.na(dens) || dens <= 0) return(NULL)

    # Convert to um/pixel
    if (units == "PixelsPerCentimeter") {
      um_per_px <- 10000 / dens   # 1 cm = 10 000 \u00b5m
    } else {
      um_per_px <- 25400 / dens   # 1 inch = 25 400 \u00b5m
    }

    # Reject common screen defaults -- these are never real instrument values
    screen_dpis <- c(72, 96, 150, 300)
    effective_dpi <- if (units == "PixelsPerCentimeter") dens * 2.54 else dens
    if (round(effective_dpi) %in% screen_dpis) return(NULL)

    # Sanity: instrument images typically 0.5-50 um/px
    if (um_per_px > 0 && um_per_px < 200) um_per_px else NULL
  }, error = function(e) NULL)
}

# ---------------------------------------------------------------------------
# Resolve the Raman image's physical extent from the WITec Particle Scout
# values stored in the run manifest (config_snapshot$raman_image_width_um /
# height_um / center_x_um / center_y_um).
#
# WITec's panel reports the image center in its video/image frame, whose Y
# axis points DOWN, while the particle export ("Visual Center Point Y") is
# in stage coordinates with Y UP -- the stage-frame center is (cx, -cy).
# Verified on real data (PET A, 2026-07: particles Y [-68, 4877], panel
# Center Y = -4394): with Y negated 100% of particles fall inside the image;
# taken as-reported only 30% do.  Because the convention may vary across
# WITec versions/exports, BOTH interpretations are scored by the fraction of
# particles they contain and the better one wins; below min_frac the
# function returns NULL and the caller falls back to heuristic placement.
#
# cfg            : config_snapshot list from the run manifest
# x_orig, y_orig : particle stage coordinates (um) used to score candidates
# min_frac       : minimum containment fraction to accept
# Returns list(xmin, xmax, ymin, ymax, y_negated, frac_inside) or NULL.
# ---------------------------------------------------------------------------
# Coarse um-per-pixel estimate from the analysed particle areas: in a
# dark-field micrograph the bright (particle) pixels should cover the same
# physical area the instrument reported for those particles, so
# sqrt(sum(area) / bright_px) recovers the scale -- the same self-calibration
# the LDIR processed-image join uses.
#
# Accuracy is only about +/-35% (it moves with where the brightness threshold
# falls), so this is a SANITY CHECK against a grossly misplaced image, never a
# way to set the scale. Returns NULL when the image is not dark-field enough
# for the pixel count to mean anything.
image_scale_from_particle_area <- function(raster, areas_um2, thr = 0.45) {
  if (is.null(raster) || length(dim(raster)) < 2) return(NULL)
  a <- sum(areas_um2[is.finite(areas_um2)])
  if (!is.finite(a) || a <= 0) return(NULL)
  g <- if (length(dim(raster)) == 3) {
    m <- raster[, , 1]
    for (k in seq_len(dim(raster)[3])[-1]) m <- pmax(m, raster[, , k])
    m
  } else raster
  n <- sum(g > thr, na.rm = TRUE)
  if (n < 50 || n / length(g) > 0.20) return(NULL)
  sqrt(a / n)
}

raman_image_extent_from_config <- function(cfg, x_orig, y_orig, min_frac = 0.5) {
  w  <- cfg$raman_image_width_um
  h  <- cfg$raman_image_height_um
  cx <- cfg$raman_image_center_x_um
  cy <- cfg$raman_image_center_y_um
  ok <- function(v) !is.null(v) && is.numeric(v) && length(v) == 1 && is.finite(v)
  if (!ok(w) || !ok(h) || w <= 0 || h <= 0 || !ok(cx) || !ok(cy)) return(NULL)

  fin <- is.finite(x_orig) & is.finite(y_orig)
  x <- x_orig[fin]; y <- y_orig[fin]

  score <- function(cy_stage) {
    ext <- list(xmin = cx - w / 2, xmax = cx + w / 2,
                ymin = cy_stage - h / 2, ymax = cy_stage + h / 2)
    ext$frac_inside <- if (length(x) == 0) 1 else
      mean(x >= ext$xmin & x <= ext$xmax & y >= ext$ymin & y <= ext$ymax)
    ext
  }

  neg <- score(-cy)   # panel value in Y-down video frame -> negate (expected)
  raw <- score(cy)    # panel value already in stage frame
  # From the WITec placement file the centre is known to be in the stage frame
  # (R/measure_raman_placement.R): no guessing.
  if (identical(cfg$raman_image_y_frame, "stage"))
    neg$frac_inside <- -Inf
  best <- if (neg$frac_inside >= raw$frac_inside) {
    c(neg, list(y_negated = TRUE))
  } else {
    c(raw, list(y_negated = FALSE))
  }
  if (best$frac_inside < min_frac) return(NULL)
  best
}

# ---------------------------------------------------------------------------
# Multi-Run image placement -- mirror each single-instrument tab so the
# reproducibility overlay reproduces the exact image<->coordinate relationship.
# Each returns a bare extent list(xmin,xmax,ymin,ymax) in the run-1 (raw) frame,
# or NULL when the required metadata is absent.
# ---------------------------------------------------------------------------

# Single numeric field from a one-row meta data frame (NA if absent/non-finite).
.repro_meta_num <- function(meta, field) {
  if (is.null(meta) || !field %in% names(meta)) return(NA_real_)
  v <- suppressWarnings(as.numeric(meta[[field]][1]))
  if (length(v) == 0 || !is.finite(v)) NA_real_ else v
}

# FTIR / Bruker P1: physical extent recorded by tools/reproducibility.R, in the
# native FTIR scan frame (coordinates are um from the scan origin, so the image
# spans [0,w] x [0,h] unless an explicit centre is given). Resize-invariant:
# re-exporting the image at a different pixel resolution does not move it.
# Mirrors the Raman WITec tier. NULL when the metadata is absent.
place_image_ftir_meta <- function(meta, x, y) {
  w <- .repro_meta_num(meta, "ftir_image_width_um")
  h <- .repro_meta_num(meta, "ftir_image_height_um")
  if (!is.finite(w) || !is.finite(h) || w <= 0 || h <= 0) return(NULL)
  cx <- .repro_meta_num(meta, "ftir_image_center_x_um")
  cy <- .repro_meta_num(meta, "ftir_image_center_y_um")
  if (!is.finite(cx)) cx <- w / 2      # default: scan origin at (0,0)
  if (!is.finite(cy)) cy <- h / 2
  list(xmin = cx - w / 2, xmax = cx + w / 2,
       ymin = cy - h / 2, ymax = cy + h / 2)
}

# FTIR / Bruker P2: aspect-preserving fit to the particle extent.
#
# `raw` is REQUIRED to preserve the aspect ratio. Without it this returns the
# bare particle bounding box, which is what the multi-run overlay used to do --
# annotation_raster() stretches the image to whatever box it is given, so a
# non-square particle hull sheared the micrograph and its features stopped
# lining up with the points (a rectangular scan squeezed into a square hull
# renders as mismatched bands). tools/reproducibility.R documents this backdrop
# as being placed "at the point extent (aspect-preserving)"; passing `raw` is
# what actually honours that.
place_image_particle_extent <- function(x, y, raw = NULL) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) == 0 || length(y) == 0) return(NULL)
  if (is.null(raw))
    return(list(xmin = min(x), xmax = max(x), ymin = min(y), ymax = max(y)))
  # A single point (or perfectly coincident points) has no extent to fit to.
  if (max(x) - min(x) <= 0 && max(y) - min(y) <= 0) return(NULL)
  compute_image_bounds(raw, x, y, padding_um = 0)
}

# Raman P1: WITec width/height/center from meta; Y auto-detected against the
# particles (reuses raman_image_extent_from_config, exactly like the Raman tab).
place_image_raman_meta <- function(meta, x, y) {
  cfg <- list(
    raman_image_width_um    = .repro_meta_num(meta, "raman_image_width_um"),
    raman_image_height_um   = .repro_meta_num(meta, "raman_image_height_um"),
    raman_image_center_x_um = .repro_meta_num(meta, "raman_image_center_x_um"),
    raman_image_center_y_um = .repro_meta_num(meta, "raman_image_center_y_um"),
    raman_image_y_frame     = if (!is.null(meta) && "raman_image_y_frame" %in% names(meta))
                                as.character(meta[["raman_image_y_frame"]][1]))
  ext <- raman_image_extent_from_config(cfg, x, y)
  if (is.null(ext)) return(NULL)
  list(xmin = ext$xmin, xmax = ext$xmax, ymin = ext$ymin, ymax = ext$ymax)
}

# Raman P2: known um-per-pixel scale (from meta, or read from a TIFF backdrop),
# centred on the particle mean -- mirrors raman_native_image_info Priority 2. This
# is the tier the Raman tab uses when no WITec metadata is present.
place_image_raman_umpx <- function(meta, x, y, raw, bg_path = NULL) {
  if (is.null(raw)) return(NULL)
  upp <- .repro_meta_num(meta, "raman_um_per_px")
  if (!is.finite(upp) && !is.null(bg_path))
    upp <- tryCatch(extract_tiff_um_per_px(bg_path), error = function(e) NULL)
  if (is.null(upp) || !is.finite(upp) || upp <= 0) return(NULL)
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) == 0 || length(y) == 0) return(NULL)
  cx <- mean(x); cy <- mean(y)
  # upp refers to the original file's pixels (the raster may be resized)
  k <- (attr(raw, "orig_width_px") %||% attr(raw, "resized_from_px")[1] %||% ncol(raw)) / ncol(raw)
  hw <- ncol(raw) * k * upp / 2; hh <- nrow(raw) * k * upp / 2
  list(xmin = cx - hw, xmax = cx + hw, ymin = cy - hh, ymax = cy + hh)
}

# LDIR: scan-circle calibration from meta (mirrors ldir_native_image_info).
place_image_ldir_meta <- function(meta) {
  s  <- .repro_meta_num(meta, "ldir_scale_um_per_px")
  cx <- .repro_meta_num(meta, "ldir_cx_px");  cy <- .repro_meta_num(meta, "ldir_cy_px")
  w  <- .repro_meta_num(meta, "ldir_image_width_px")
  h  <- .repro_meta_num(meta, "ldir_image_height_px")
  if (any(!is.finite(c(s, cx, cy, w, h))) || s <= 0) return(NULL)
  list(xmin = -cx * s, xmax = (w - cx) * s, ymin = (cy - h) * s, ymax = cy * s)
}

# Dispatch to the instrument-appropriate placement; NULL if unavailable. For
# Raman this runs the same cascade as raman_native_image_info: WITec extent
# (P1) then um-per-pixel scale (P2); P3 (particle-extent fit) is left to the
# caller's fallback. FTIR/Bruker go through place_ftir_image(): recorded
# physical extent (P1), image registration (P2), particle-extent fit (P3).
# `raw` is needed by the Raman P2 tier and by the FTIR P2 fit (which cannot
# preserve the aspect ratio without knowing the raster's pixel dimensions);
# `bg_path` only by Raman P2.
place_image_multirun <- function(instrument, meta, x, y, raw = NULL, bg_path = NULL) {
  switch(as.character(instrument),
    raman = {
      ext <- place_image_raman_meta(meta, x, y)                 # P1: WITec
      if (is.null(ext)) ext <- place_image_raman_umpx(meta, x, y, raw, bg_path)  # P2
      ext
    },
    ftir_perkin = ,
    ftir_bruker = {
      # Same cascade as the FTIR tabs: recorded physical extent (P1), then
      # registration of the image's own particles against the points (P2),
      # then the approximate aspect-preserving fit (P3).
      if (is.null(raw)) {
        ext <- place_image_ftir_meta(meta, x, y)
        if (is.null(ext)) ext <- place_image_particle_extent(x, y, raw)
        return(ext)
      }
      pl <- place_ftir_image(raw, x, y, cfg = meta)
      if (is.null(pl)) NULL else pl[c("xmin", "xmax", "ymin", "ymax", "method")]
    },
    ldir        = place_image_ldir_meta(meta),
    NULL)
}

# ---------------------------------------------------------------------------
# LDIR view rotation -- rotate the whole native LDIR scene (image raster,
# extent, particle coordinates) by a multiple of 90 deg about the origin so
# the LDIR tab can be displayed in the Raman orientation for side-by-side
# comparison.  Display-only: no stored coordinate is modified.
# deg convention: +90 = counter-clockwise, -90 = clockwise, in {0,90,-90,180}.
# ---------------------------------------------------------------------------
rotate_xy_view <- function(x, y, deg) {
  switch(as.character(((deg %% 360) + 360) %% 360),
         "90"  = list(x = -y, y =  x),
         "180" = list(x = -x, y = -y),
         "270" = list(x =  y, y = -x),
         list(x = x, y = y))
}

rotate_extent_view <- function(ext, deg) {
  d <- ((deg %% 360) + 360) %% 360
  if (d == 90)  return(list(xmin = -ext$ymax, xmax = -ext$ymin,
                            ymin =  ext$xmin, ymax =  ext$xmax))
  if (d == 180) return(list(xmin = -ext$xmax, xmax = -ext$xmin,
                            ymin = -ext$ymax, ymax = -ext$ymin))
  if (d == 270) return(list(xmin =  ext$ymin, xmax =  ext$ymax,
                            ymin = -ext$xmax, ymax = -ext$xmin))
  ext[c("xmin", "xmax", "ymin", "ymax")]
}

rotate_raster_view <- function(r, deg) {
  d <- ((deg %% 360) + 360) %% 360
  if (d == 0 || is.null(r)) return(r)
  rot1 <- function(m) {
    if (d == 90)  return(t(m)[ncol(m):1, , drop = FALSE])   # CCW
    if (d == 180) return(m[nrow(m):1, ncol(m):1, drop = FALSE])
    t(m[nrow(m):1, , drop = FALSE])                          # 270 = CW
  }
  if (length(dim(r)) == 2) return(rot1(r))
  ch <- lapply(seq_len(dim(r)[3]), function(k) rot1(r[, , k]))
  # unlist (not array(0, ...)) so an integer raster stays integer
  array(unlist(ch, use.names = FALSE),
        dim = c(nrow(ch[[1]]), ncol(ch[[1]]), length(ch)))
}

# ---------------------------------------------------------------------------
# View mirror -- reflect the scene about the X axis (y -> -y), about the origin
# like the rotations above.  A rotation alone cannot undo a handedness
# difference between two instrument exports, which is why a Y flip is needed
# on top of the four rotations.
#
# Only ONE mirror axis is offered: an X mirror is the same scene as a Y mirror
# followed by a 180 deg rotation, so {0,90,-90,180} x {no flip, flip Y} already
# spans all eight orientations (the dihedral group).
# ---------------------------------------------------------------------------
# An LDIR image turned against the particle frame (the .sam): the pipeline
# records the turn that puts it back (manifest ldir_circle: rotate
# counter-clockwise by image_turn_deg, then mirror y). NULL / 0 / FALSE: the
# raster as it is.
turn_ldir_raster <- function(r, ldir_circle) {
  if (is.null(r) || is.null(ldir_circle)) return(r)
  deg <- suppressWarnings(as.integer(ldir_circle$image_turn_deg %||% 0L))
  if (length(deg) != 1L || is.na(deg)) deg <- 0L
  flip_raster_view(rotate_raster_view(r, deg), isTRUE(ldir_circle$image_flip_y))
}

flip_xy_view <- function(x, y, flip) {
  if (!isTRUE(flip)) return(list(x = x, y = y))
  list(x = x, y = -y)
}

flip_extent_view <- function(ext, flip) {
  if (!isTRUE(flip)) return(ext[c("xmin", "xmax", "ymin", "ymax")])
  list(xmin = ext$xmin, xmax = ext$xmax, ymin = -ext$ymax, ymax = -ext$ymin)
}

flip_raster_view <- function(r, flip) {
  if (!isTRUE(flip) || is.null(r)) return(r)
  # Raster row 1 is the top edge, so reversing rows mirrors vertically.
  f1 <- function(m) m[nrow(m):1, , drop = FALSE]
  if (length(dim(r)) == 2) return(f1(r))
  ch <- lapply(seq_len(dim(r)[3]), function(k) f1(r[, , k]))
  array(unlist(ch, use.names = FALSE),
        dim = c(nrow(ch[[1]]), ncol(ch[[1]]), length(ch)))
}

# Composite view transform: MIRROR FIRST, THEN ROTATE.  All three helpers below
# use that same order, so points, extent and raster stay consistent.
view_transform_xy <- function(x, y, deg, flip = FALSE) {
  f <- flip_xy_view(x, y, flip)
  rotate_xy_view(f$x, f$y, deg)
}

view_transform_extent <- function(ext, deg, flip = FALSE) {
  rotate_extent_view(flip_extent_view(ext, flip), deg)
}

view_transform_raster <- function(r, deg, flip = FALSE) {
  rotate_raster_view(flip_raster_view(r, flip), deg)
}

# Auto LDIR view rotation: directly MEASURE which 90 deg rotation brings the
# LDIR particle cloud into the Raman particle cloud's orientation, by scoring
# each of {0, 90, -90, 180} on how many LDIR particles land on a Raman
# particle after best translation.  Operates on the exact native display
# coordinates (x_orig/y_orig) the viewer plots, so it is immune to the
# instrument export convention, Y-flips, and pipeline transform quirks that
# made the transform-file reconstruction (ldir_total_rotation_deg) unreliable.
# Scale-free: both clouds are centered and normalized to unit RMS radius
# first, so a scale mismatch (e.g. LDIR circle-calibration inflation) does
# not affect the rotation choice.  Returns an integer in {0,90,-90,180};
# falls back to 0 when no rotation clearly beats leaving it unrotated.
#
# .auto_view_best() is the shared engine: it scores a list of candidate view
# transforms (each list(deg=, flip=)) and returns the winning index.  The FIRST
# candidate must be the identity -- it is the fallback whenever nothing scores
# well enough, or when no candidate clearly beats leaving the view as-is.
.auto_view_best <- function(src_x, src_y, ref_x, ref_y, cands) {
  fk <- is.finite(src_x) & is.finite(src_y)
  fr <- is.finite(ref_x) & is.finite(ref_y)
  lx <- src_x[fk]; ly <- src_y[fk]
  rx <- ref_x[fr]; ry <- ref_y[fr]
  if (length(lx) < 4 || length(rx) < 4) return(1L)

  # Scoring is O(n_src * n_ref) per candidate. LDIR clouds are tiny, but an
  # FTIR run can carry thousands of particles -- thin deterministically (no RNG,
  # so the result stays reproducible and cacheable) to keep the tab responsive.
  cap <- 400L
  thin <- function(v, n) if (n <= cap) v else v[round(seq(1, n, length.out = cap))]
  nl <- length(lx); nr <- length(rx)
  lx <- thin(lx, nl); ly <- thin(ly, nl)
  rx <- thin(rx, nr); ry <- thin(ry, nr)

  nrm <- function(x, y) {
    x <- x - mean(x); y <- y - mean(y)
    s <- sqrt(mean(x^2 + y^2)); if (!is.finite(s) || s <= 0) s <- 1
    list(x = x / s, y = y / s)
  }
  L <- nrm(lx, ly); R <- nrm(rx, ry)
  tol <- 0.10   # normalized units (~10% of cloud radius)

  score <- function(cand) {
    p <- view_transform_xy(L$x, L$y, cand$deg, cand$flip)
    dx <- outer(R$x, p$x, "-"); dy <- outer(R$y, p$y, "-")
    # translation voting: densest bin of pairwise offsets, then inlier count
    key <- paste(round(dx / tol), round(dy / tol))
    tb  <- sort(table(key), decreasing = TRUE)
    best <- 0L
    for (k in names(tb)[seq_len(min(6, length(tb)))]) {
      sel <- key == k
      px <- p$x + mean(dx[sel]); py <- p$y + mean(dy[sel])
      d <- sqrt(outer(R$x, px, "-")^2 + outer(R$y, py, "-")^2)
      best <- max(best, sum(apply(d, 2, min) <= tol))
    }
    best
  }

  ns <- vapply(cands, score, integer(1))
  bi <- which.max(ns)
  if (ns[bi] < 4) return(1L)
  # only transform when the winner clearly beats leaving the view as-is
  if (bi != 1L && ns[bi] <= ns[1] + 1L) return(1L)
  bi
}

ldir_auto_view_rotation <- function(ldir_x, ldir_y, raman_x, raman_y) {
  degs  <- c(0L, 90L, -90L, 180L)
  cands <- lapply(degs, function(d) list(deg = d, flip = FALSE))
  degs[.auto_view_best(ldir_x, ldir_y, raman_x, raman_y, cands)]
}

# Auto view transform including a possible mirror -- same measurement as
# ldir_auto_view_rotation() but over all eight orientations, so it can tell a
# 180 deg rotation apart from a Y flip (which look identical for a symmetric
# particle cloud but are different scenes).  Used by the FTIR tabs, where the
# instrument export can differ from Raman in handedness, not just rotation.
# Returns list(deg = <0|90|-90|180>, flip = <TRUE|FALSE>).
auto_view_dihedral <- function(src_x, src_y, ref_x, ref_y) {
  cands <- list()
  for (fl in c(FALSE, TRUE))
    for (d in c(0L, 90L, -90L, 180L))
      cands[[length(cands) + 1L]] <- list(deg = d, flip = fl)
  cands[[.auto_view_best(src_x, src_y, ref_x, ref_y, cands)]]
}

# ---------------------------------------------------------------------------
# Auto view orientation measured from PAIRED coordinates.
#
# Every instrument row already carries both frames: x_orig/y_orig (native --
# what the single-instrument tab plots) and x/y (aligned into Raman space --
# what the overlay plots). That is a per-particle correspondence, so the
# native -> Raman orientation can be measured exactly with a 2D Kabsch fit,
# with no point matching at all.
#
# This is strictly better than cloud matching (auto_view_dihedral): it cannot
# be defeated by the two instruments detecting different particles, by very
# different particle counts, or by a near-symmetric layout where several
# rotations score alike -- the failure mode that left the view unrotated even
# though aligned mode was demonstrably correct.
#
# The fitted angle is snapped to a multiple of 90, since that is all a view
# rotation offers. Mirror-first ordering matches view_transform_xy().
# Returns list(deg, flip, angle, rmse) -- rmse is the residual as a fraction of
# the cloud radius, so the caller can reject a fit that did not converge --
# or NULL when there is too little paired data to decide.
# ---------------------------------------------------------------------------
auto_view_from_pairs <- function(x_native, y_native, x_aligned, y_aligned) {
  if (is.null(x_native) || is.null(x_aligned)) return(NULL)
  ok <- is.finite(x_native) & is.finite(y_native) &
        is.finite(x_aligned) & is.finite(y_aligned)
  if (sum(ok) < 3L) return(NULL)

  ax <- x_native[ok];  ay <- y_native[ok]
  bx <- x_aligned[ok]; by <- y_aligned[ok]
  ax <- ax - mean(ax); ay <- ay - mean(ay)
  bx <- bx - mean(bx); by <- by - mean(by)
  sa <- sum(ax^2 + ay^2); sb <- sum(bx^2 + by^2)
  if (!is.finite(sa) || !is.finite(sb) || sa <= 0 || sb <= 0) return(NULL)

  rms_b <- sqrt(sb / length(bx))
  # Optimal rotation for one handedness: theta = atan2(Sxy - Syx, Sxx + Syy).
  fit <- function(px, py) {
    th <- atan2(sum(px * by) - sum(py * bx), sum(px * bx) + sum(py * by))
    s  <- sqrt(sb / sa)                      # isotropic scale between frames
    qx <- s * (px * cos(th) - py * sin(th))
    qy <- s * (px * sin(th) + py * cos(th))
    list(theta = th, rmse = sqrt(mean((qx - bx)^2 + (qy - by)^2)) / rms_b)
  }
  f_plain <- fit(ax,  ay)
  f_flip  <- fit(ax, -ay)                    # mirror first, then rotate
  best <- if (f_flip$rmse < f_plain$rmse) list(f = f_flip, flip = TRUE)
          else                             list(f = f_plain, flip = FALSE)

  deg <- ((round(best$f$theta * 180 / pi / 90) * 90) %% 360 + 360) %% 360
  if (deg == 270) deg <- -90
  list(deg = as.integer(deg), flip = best$flip,
       angle = best$f$theta * 180 / pi, rmse = best$f$rmse)
}

# Total LDIR -> Raman rotation for a run, snapped to the nearest 90 deg --
# reconstructed from the pipeline's residual rotation
# (04_alignment/transform_params_ldir_raman.txt) plus the pre-rotation
# recorded in the manifest snapshot (ldir_rotate_deg_for_alignment; -90
# historical default).  Kept as a secondary reference; the viewer's Auto
# mode uses ldir_auto_view_rotation() (direct measurement) instead, which
# does not depend on parsing pipeline internals.  Returns NULL when the
# transform is unavailable or reflected (a mirror is not a pure rotation).
ldir_total_rotation_deg <- function(run_dir, manifest = NULL) {
  if (is.null(run_dir)) return(NULL)
  tp <- file.path(run_dir, "04_alignment", "transform_params_ldir_raman.txt")
  if (!file.exists(tp)) return(NULL)
  ln <- tryCatch(readLines(tp), error = function(e) NULL)
  if (is.null(ln)) return(NULL)
  gv <- function(p) suppressWarnings(
    as.numeric(sub(".*:\\s*", "", grep(p, ln, value = TRUE)[1])))
  resid <- gv("^rotation_deg")
  refl_line <- grep("^reflected", ln, value = TRUE)
  refl <- length(refl_line) > 0 && grepl("TRUE", refl_line[1])
  if (!is.finite(resid) || isTRUE(refl)) return(NULL)
  pre <- tryCatch(manifest$config_snapshot$ldir_rotate_deg_for_alignment,
                  error = function(e) NULL)
  if (is.null(pre) || !is.numeric(pre)) pre <- -90
  total   <- ((resid + pre + 180) %% 360) - 180
  snapped <- (round(total / 90) * 90) %% 360
  if (snapped > 180) snapped <- snapped - 360
  as.integer(snapped)
}

# ---------------------------------------------------------------------------
# Compute image bounds that preserve the image's native aspect ratio while
# centering on a set of particles.  The image is expanded (never cropped)
# so that all particles fit inside, plus padding.
#
# img_raster : raster array (h x w x channels)
# x_vals, y_vals : particle coordinate vectors (determines center + extent)
# padding_um : padding in um on each side
#
# Returns: list(xmin, xmax, ymin, ymax) for annotation_raster
# ---------------------------------------------------------------------------
compute_image_bounds <- function(img_raster, x_vals, y_vals, padding_um = 300) {
  img_h <- nrow(img_raster)
  img_w <- ncol(img_raster)
  img_aspect <- img_w / img_h  # width / height

  # Particle extent
  px_min <- min(x_vals, na.rm = TRUE)
  px_max <- max(x_vals, na.rm = TRUE)
  py_min <- min(y_vals, na.rm = TRUE)
  py_max <- max(y_vals, na.rm = TRUE)

  # Center on particles
  cx <- (px_min + px_max) / 2
  cy <- (py_min + py_max) / 2

  # Required span to contain all particles + padding
  span_x <- (px_max - px_min) + 2 * padding_um
  span_y <- (py_max - py_min) + 2 * padding_um

  # Expand the shorter dimension to match the image aspect ratio
  if (span_x / span_y > img_aspect) {
    # Image needs to be taller for this width
    span_y <- span_x / img_aspect
  } else {
    # Image needs to be wider for this height
    span_x <- span_y * img_aspect
  }

  list(xmin = cx - span_x / 2, xmax = cx + span_x / 2,
       ymin = cy - span_y / 2, ymax = cy + span_y / 2)
}

# ---------------------------------------------------------------------------
# Natural/numeric sort for particle IDs with prefixes.
# Extracts the first numeric substring and sorts by it, keeping the full ID.
# E.g. MP_1, MP_2, ..., MP_10 (not MP_1, MP_10, MP_11, ..., MP_2).
# ---------------------------------------------------------------------------
natural_sort_ids <- function(ids) {
  nums <- as.numeric(sub(".*?(\\d+).*", "\\1", ids))
  ids[order(nums, na.last = TRUE)]
}

# ---------------------------------------------------------------------------
# Parse a particle selection string into matching IDs.
#
# Supported syntax:
#   - Numeric range: "1-10" or "MP_1-MP_10" (matches IDs with numeric suffix 1..10)
#   - Comma list:    "MP_1,MP_5,MP_10"  (exact IDs)
#   - Glob pattern:  "MP_*" or "A*"     (wildcard matching)
#
# all_ids: character vector of all available particle IDs
# Returns: character vector of matching IDs (subset of all_ids)
# ---------------------------------------------------------------------------
parse_particle_selection <- function(text, all_ids) {
  text <- trimws(text)
  if (nchar(text) == 0) return(character(0))

  # Try numeric range: "1-10" or "MP_1-MP_10"
  range_match <- regmatches(text, regexec("^(.*)?(\\d+)\\s*-\\s*(.*)?(\\d+)$", text))[[1]]
  if (length(range_match) == 5) {
    lo <- as.integer(range_match[3])
    hi <- as.integer(range_match[5])
    if (!is.na(lo) && !is.na(hi)) {
      nums <- as.numeric(sub(".*?(\\d+).*", "\\1", all_ids))
      return(all_ids[!is.na(nums) & nums >= lo & nums <= hi])
    }
  }

  # Try comma-separated list
  if (grepl(",", text)) {
    parts <- trimws(strsplit(text, ",")[[1]])
    return(intersect(parts, all_ids))
  }

  # Try glob pattern (contains * or ?)
  if (grepl("[*?]", text)) {
    pat <- utils::glob2rx(text)
    return(all_ids[grepl(pat, all_ids)])
  }

  # Exact match
  if (text %in% all_ids) return(text)

  character(0)
}


# ===========================================================================
# PDF report content layer
# ===========================================================================
# Pure builders shared by the Summary tab's HTML tables and the PDF report, so
# the two can never drift apart. Nothing here touches Shiny reactives or
# devices: each function takes plain data and returns a data frame or a grob.
#
# The report is assembled with grDevices::pdf(), matching the pipeline's own
# plots/all_diagnostics.pdf. That keeps it dependency-free -- no pandoc, no
# LaTeX -- so it works wherever the app runs.

# Family x device count table behind "Plastics by Instrument".
#
# `devices` is a named list of particle data frames (name = device label);
# entries that are NULL or empty are dropped. Rows are ordered by material
# category then family name, and a Total row is appended. Returns a zero-row
# data frame when nothing is classifiable, so callers can test nrow() alone.
report_plastics_table <- function(devices) {
  devices <- Filter(function(d) !is.null(d) && nrow(d) > 0, devices)
  empty <- data.frame(Family = character(0), Category = character(0),
                      stringsAsFactors = FALSE)
  if (length(devices) == 0) return(empty)

  per_dev  <- lapply(devices, summarise_plastics)
  all_fams <- unique(unlist(lapply(per_dev, `[[`, "family")))
  if (length(all_fams) == 0) return(empty)

  fam_cats  <- classify_category_vec(all_fams)
  cat_order <- material_category_levels
  fam_ord   <- order(match(fam_cats, cat_order, nomatch = 99), all_fams)
  all_fams  <- all_fams[fam_ord]
  fam_cats  <- fam_cats[fam_ord]

  out <- data.frame(Family = all_fams, Category = fam_cats,
                    stringsAsFactors = FALSE)
  for (dev in names(per_dev)) {
    dt <- per_dev[[dev]]
    idx <- match(all_fams, dt$family)
    out[[dev]] <- ifelse(is.na(idx), 0L, dt$n[idx])
  }
  # Total row: per-device sum over the families shown (same as the HTML footer).
  totals <- data.frame(Family = "Total", Category = "", stringsAsFactors = FALSE)
  for (dev in names(per_dev)) totals[[dev]] <- sum(per_dev[[dev]]$n)
  rbind(out, totals)
}


# Per-instrument size statistics behind "Size Statistics".
#
# `dfs` is a named list with $ftir / $raman / $ldir (as summary_dfs() returns).
# Numbers are pre-formatted for display, matching the HTML table's rounding.
report_size_stats_table <- function(dfs, cutoffs = NULL) {
  labels <- c("FTIR (PerkinElmer)" = "ftir", "FTIR (Bruker)" = "ftir_bruker",
              Raman = "raman", LDIR = "ldir")
  cut_label <- function(k) {
    v <- cutoffs[[k]]
    if (is.null(v) || !is.finite(v)) return("\u2013")
    paste(switch(k, raman = "HQI", ldir = "quality", "AAU"), "\u2265", format(v))
  }
  rows <- list()
  for (nm in names(labels)) {
    df <- dfs[[labels[[nm]]]]
    if (is.null(df) || nrow(df) == 0) next
    fm <- df$feret_max
    rows[[nm]] <- data.frame(
      Instrument = nm,
      Total      = nrow(df),
      `Quality cutoff` = cut_label(labels[[nm]]),
      `Above quality cutoff` = if ("passes_cutoff" %in% names(df)) sum(df$passes_cutoff %in% TRUE) else nrow(df),
      `Below quality cutoff` = if ("passes_cutoff" %in% names(df)) sum(df$passes_cutoff %in% FALSE) else 0L,
      Mean       = paste0(round(mean(fm,   na.rm = TRUE), 1), " \u00b5m"),
      Median     = paste0(round(stats::median(fm, na.rm = TRUE), 1), " \u00b5m"),
      IQR        = paste0(round(stats::quantile(fm, 0.25, na.rm = TRUE), 1), "\u2013",
                          round(stats::quantile(fm, 0.75, na.rm = TRUE), 1), " \u00b5m"),
      Range      = paste0(round(min(fm, na.rm = TRUE), 1), "\u2013",
                          round(max(fm, na.rm = TRUE), 1), " \u00b5m"),
      check.names = FALSE, stringsAsFactors = FALSE)
  }
  if (length(rows) == 0)
    return(data.frame(Instrument = character(0), stringsAsFactors = FALSE))
  do.call(rbind, c(rows, list(make.row.names = FALSE)))
}


#' Matching quality per instrument pair of a run, from its output files.
#'
#' One row per pair: the gate, pairs found, their distances, the pairs a
#' random arrangement would also give (07_diagnostics/chance_pairs.csv), and
#' for pairs with agreement tables the scored pairs and family agreement.
#' @param run_dir Run folder
#' @return data.frame (zero rows when the run has no chance_pairs.csv)
report_matching_table <- function(run_dir) {
  ch_path <- file.path(run_dir, "07_diagnostics", "chance_pairs.csv")
  if (is.null(run_dir) || !file.exists(ch_path)) return(data.frame())
  ch <- utils::read.csv(ch_path, stringsAsFactors = FALSE)
  label <- c(raman = "Raman", ftir_perkin = "FTIR (PE)", ftir_bruker = "FTIR (Bruker)",
             ldir = "LDIR")
  pair_name <- function(stem) {
    for (a in names(label)) if (startsWith(stem, paste0(a, "_")))
      return(paste0(label[[a]], " \u2013 ", label[[sub(paste0("^", a, "_"), "", stem)]] %||% "?"))
    stem
  }
  # The run's high-confidence threshold (config pair_confidence_high)
  hc_min <- suppressWarnings(as.numeric(unlist(tryCatch(
    load_run_manifest(run_dir)$config_snapshot$pair_confidence_high,
    error = function(e) NULL))))
  hc_min <- if (length(hc_min) && is.finite(hc_min[1])) hc_min[1] else 0.9
  rows <- lapply(seq_len(nrow(ch)), function(i) {
    stem <- ch$pair[i]
    m <- file.path(run_dir, "05_matches", paste0("matched_", stem, ".csv"))
    d <- if (file.exists(m)) utils::read.csv(m)$match_distance else numeric(0)
    ag <- file.path(run_dir, "06_agreement", paste0("agreement_pairwise_", stem, ".csv"))
    scored <- NA_integer_; fam <- NA_character_; fam_hc <- "-"
    if (file.exists(ag)) {
      pw <- utils::read.csv(ag, stringsAsFactors = FALSE)
      t <- pw$tier
      scored <- length(t)
      res <- t != "Unresolved"
      agree <- t %in% c("Exact", "Family")
      fam <- format_rate_ci(sum(agree & res), sum(res))
      # Over the pairs that are very likely true partners
      if (!is.null(pw$p_true) && any(!is.na(pw$p_true))) {
        hc <- res & !is.na(pw$p_true) & pw$p_true >= hc_min
        fam_hc <- format_rate_ci(sum(agree & hc), sum(hc))
      }
    } else {
      # Pairs without agreement tables (those without Raman): family
      # agreement from the match file, over pairs where both families are known
      pm <- run_pair_matches(run_dir)[[stem]]
      if (!is.null(pm) && nrow(pm)) {
        fa <- classify_family_vec(pm$material_a); fb <- classify_family_vec(pm$material_b)
        known <- function(f) !is.na(f) & !tolower(f) %in% c("unknown", "")
        res <- known(fa) & known(fb)
        scored <- nrow(pm)
        fam <- format_rate_ci(sum(res & fa == fb), sum(res))
      }
    }
    undetermined <- isFALSE(as.logical(ch$alignment_determined[i] %||% TRUE))
    if (undetermined) fam <- fam_hc <- "not determined"
    sig <- ch$position_sigma_um[i] %||% NA
    data.frame(
      pair = pair_name(stem), gate = round(ch$gate_um[i], 1), n = ch$n_matched[i],
      sigma = if (is.na(sig)) "\u2013" else sprintf("%.1f", sig),
      dist = if (length(d))
        sprintf("%.1f / %.1f", stats::median(d), stats::quantile(d, 0.9)) else "\u2013",
      chance = sprintf("%.1f (%s)", ch$chance_pairs_expected[i],
                       if (is.na(ch$chance_share[i])) "\u2013"
                       else paste0(round(100 * ch$chance_share[i]), "%")),
      scored = if (is.na(scored)) "\u2013" else as.character(scored),
      family = if (is.na(fam)) "\u2013" else fam,
      family_hc = fam_hc,
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  # Short headers: nine columns must fit a landscape page
  names(out) <- c("Pair", "Gate (um)", "Pairs", "Sigma (um)", "Dist. med / p90",
                  "By chance", "Scored", "Family agr. (95% CI)",
                  paste0("Family agr., p_true>=", hc_min))
  out
}

# Detection rates of a run (07_diagnostics/detection_rates.csv, written by
# R/detection_rates.R), read as a data frame; empty when the run has none.
read_detection_rates <- function(run_dir) {
  p <- if (!is.null(run_dir)) file.path(run_dir, "07_diagnostics", "detection_rates.csv")
  if (is.null(p) || !file.exists(p)) return(data.frame())
  utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
}

DETECTION_INSTRUMENT_LABEL <- c(raman = "Raman", ftir_perkin = "FTIR (PE)",
                                ftir_bruker = "FTIR (Bruker)", ldir = "LDIR")

# Detection rates as a report table: one row per direction ("LDIR finds Raman
# particles"), one column per size class of the base particle; each cell
# "rate (95% interval) n". measure "identified": paired with a particle that
# passes the other's quality cutoff; "detected": any particle of the other
# within the gate, with the chance-corrected rate ("corr.").
report_detection_table <- function(run_dir, group = "all", measure = "identified") {
  d <- read_detection_rates(run_dir)
  if (nrow(d) == 0) return(data.frame())
  if (identical(measure, "detected") && !"n_detected" %in% names(d)) return(data.frame())
  d <- d[d$group == group, , drop = FALSE]
  if (nrow(d) == 0) return(data.frame())
  lab <- function(x) unname(ifelse(x %in% names(DETECTION_INSTRUMENT_LABEL),
                                   DETECTION_INSTRUMENT_LABEL[x], x))
  d$direction <- paste(lab(d$found_by), "finds", lab(d$of))
  classes <- unique(d$size_class)
  cell <- function(r) {
    if (r$n_base == 0) return("-")
    if (identical(measure, "detected")) {
      if (is.na(r$n_detected)) return("-")
      return(paste0(format_rate_ci(r$n_detected, r$n_base), " n=", r$n_base,
                    if (!is.na(r$detected_corrected_pct))
                      sprintf(", corr. %.0f%%", r$detected_corrected_pct) else ""))
    }
    paste0(format_rate_ci(r$n_found, r$n_base), " n=", r$n_base)
  }
  dirs <- unique(d$direction)
  out <- data.frame(Direction = dirs, stringsAsFactors = FALSE)
  for (sc in classes)
    out[[paste0(sc, if (sc != "all sizes") " um" else "")]] <- vapply(dirs, function(dd) {
      r <- d[d$direction == dd & d$size_class == sc, , drop = FALSE]
      if (nrow(r)) cell(r[1, ]) else "-"
    }, character(1))
  out
}

# Report pages with the detection rates (identified, detected; all particles
# and plastics), shared by the pipeline report and the viewer's report download.
report_detection_pages <- function(run_dir) {
  base <- paste0(
    "Of the particles one instrument found (passing its quality cutoff, >= 20 um, inside ",
    "the area the other instrument covered), the share the other instrument also has at ",
    "the same place, by size of the particle, with the 95% interval and the number of ",
    "particles. ")
  cap <- c(identified = paste0(base, "Identified = paired with a particle that passes the ",
                               "other's quality cutoff: detected and confidently identified."),
           detected = paste0(base, "Detected = any particle of the other instrument, of any ",
                             "quality and size, within the pair's distance gate; corr. = ",
                             "corrected for the particles found there by chance at the other's ",
                             "density."))
  pages <- list()
  for (g in c("all", "plastics")) for (m in c("identified", "detected")) {
    t <- report_detection_table(run_dir, g, m)
    if (nrow(t) > 0)
      pages <- c(pages, list(report_table_page(
        t, sprintf("%s by Size (%s)", if (m == "identified") "Identification Rates" else "Detection Rates",
                   if (g == "all") "all particles" else "plastics"),
        if (g == "all") cap[[m]] else paste0("As on the previous ", m, " page, for the particles ",
                                             "the base instrument identified as plastic ",
                                             "(synthetic or semi-synthetic)."))))
  }
  pages
}


# --- PDF page primitives ---------------------------------------------------
# Each returns a ggplot/grob that can be printed to one page of the report.

# Wrap long text so it fits the page width instead of running off it.
# Lines already within `width` are passed through VERBATIM: strwrap() collapses
# runs of spaces, which would destroy the column alignment of the monospaced
# "label : value" blocks on the title page.
.report_wrap <- function(txt, width = 100) {
  if (length(txt) == 0) return(character(0))
  unlist(lapply(txt, function(s) {
    if (is.na(s) || !nzchar(s)) return("")
    if (nchar(s) <= width) return(s)
    strwrap(s, width = width)
  }), use.names = FALSE)
}

# A text-only page: bold title, then left-aligned body lines.
# ---------------------------------------------------------------------------
# Input-file provenance for the report title page.
#
# Reads the run manifest's `inputs` block, which records one entry per source
# file (basename, format, size, and pixel dimensions for images). Shared by the
# pipeline report and the viewer's download so both list the same thing.
#
# Each file name is printed in full on its own line(s), cut into pieces when
# longer than the line (report_input_file_lines()).
# ---------------------------------------------------------------------------
.report_fmt_bytes <- function(b) {
  b <- suppressWarnings(as.numeric(b))
  if (length(b) != 1 || is.na(b)) return("")
  if (b >= 1048576) return(sprintf("%.1f MB", b / 1048576))
  if (b >= 1024)    return(sprintf("%.1f KB", b / 1024))
  sprintf("%d B", as.integer(b))
}

# Segment files "<stem>M1.csv" .. "<stem>M6.csv" as "<stem>M1-M6.csv" (the
# full names when they do not share one stem)
.segment_names <- function(f) {
  re <- "^(.*M)([0-9]+)(\\.[A-Za-z]+)$"
  if (length(f) > 1 && all(grepl(re, f))) {
    stem <- unique(sub(re, "\\1", f)); ext <- unique(sub(re, "\\3", f))
    k <- as.integer(sub(re, "\\2", f))
    if (length(stem) == 1 && length(ext) == 1)
      return(sprintf("%d segments: %s%d-M%d%s", length(f), stem, min(k), max(k), ext))
  }
  paste(f, collapse = ", ")
}

report_input_file_lines <- function(manifest, width = 92L) {
  inp <- manifest$inputs
  if (is.null(inp) || length(inp) == 0)
    return(c("Input files:", "  (not recorded in this run's manifest)"))

  friendly <- c(ftir = "FTIR (PerkinElmer)", ftir_perkin = "FTIR (PerkinElmer)",
                ftir_bruker = "FTIR (Bruker)", raman = "Raman", ldir = "LDIR")
  # A stitched PerkinElmer table names its source segments in the config
  segs <- unlist(manifest$config_snapshot$ftir_segment_tables)
  rows <- list()
  for (k in names(inp)) {
    e <- inp[[k]]
    if (!is.list(e)) next
    base <- e$basename %||% basename(e$path %||% "")
    if (!nzchar(base)) next
    is_img <- grepl("_image$", k) ||
      toupper(e$format %||% "") %in% c("PNG", "BMP", "TIF", "TIFF", "JPG", "JPEG")
    inst <- sub("_image$", "", k)
    dims <- if (!is.null(e$width) && !is.null(e$height) &&
                is.finite(suppressWarnings(as.numeric(e$width))))
      sprintf("%dx%d px", as.integer(e$width), as.integer(e$height)) else ""
    names_full <- base
    if (k %in% c("ftir", "ftir_perkin") && length(segs) && grepl("_stitched", base))
      names_full <- c(base, paste0("stitched from ", .segment_names(basename(segs))))
    rows[[length(rows) + 1]] <- list(
      img = is_img, label = friendly[[inst]] %||% inst, names = names_full,
      fmt = e$format %||% "", size = .report_fmt_bytes(e$size_bytes), dims = dims)
  }
  if (length(rows) == 0)
    return(c("Input files:", "  (not recorded in this run's manifest)"))

  # The full file name on its own line(s): names identify the sample, so they
  # are never shortened; a name longer than the line is cut into pieces (not
  # at spaces, which strwrap would use and lose the indent)
  chunk <- function(s, w) {
    out <- character(0)
    while (nchar(s) > w) {
      sp <- max(c(0, gregexpr(" ", substr(s, 1, w + 1), fixed = TRUE)[[1]]))
      cut <- if (sp > w / 2) sp else w          # at a space when there is one late enough
      out <- c(out, trimws(substr(s, 1, cut), "right"))
      s <- substr(s, cut + 1, nchar(s))
    }
    c(out, s)
  }
  fmt_row <- function(r) c(trimws(sprintf("    %-19s %-5s %9s %s", r$label, r$fmt, r$size, r$dims),
                                  which = "right"),
                           paste0("      ", unlist(lapply(r$names, chunk, w = width - 6L))))
  out <- "Input files:"
  data_rows <- Filter(function(r) !r$img, rows)
  img_rows  <- Filter(function(r)  r$img, rows)
  if (length(data_rows)) out <- c(out, "  Data:", unlist(lapply(data_rows, fmt_row)))
  if (length(img_rows))  out <- c(out, "  Images:", unlist(lapply(img_rows, fmt_row)))
  out
}

report_text_page <- function(title, lines = character(0), subtitle = NULL) {
  lines <- .report_wrap(lines)
  body  <- if (length(lines)) paste(lines, collapse = "\n") else ""
  # About 26 lines fit at size 4; longer pages (the title page of a
  # four-instrument run) get smaller text instead of running off the page
  body_size <- if (length(lines) > 26) max(2.4, 4 * 26 / length(lines)) else 4
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 1, label = title, hjust = 0, vjust = 1,
                      size = 7, fontface = "bold") +
    { if (!is.null(subtitle))
        ggplot2::annotate("text", x = 0, y = 0.93,
                          label = paste(.report_wrap(subtitle), collapse = "\n"),
                          hjust = 0, vjust = 1, size = 4.2, colour = "grey35")
      else NULL } +
    ggplot2::annotate("text", x = 0, y = 0.86, label = body, hjust = 0, vjust = 1,
                      size = body_size, family = "mono") +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(24, 24, 24, 24),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}

# A data frame rendered as a table page, anchored top-left under the title.
# Falls back to a text page when gridExtra is unavailable, so the report
# degrades rather than failing.
report_table_page <- function(df, title, caption = NULL) {
  if (is.null(df) || nrow(df) == 0)
    return(report_text_page(title, "No data available.", caption))
  if (!requireNamespace("gridExtra", quietly = TRUE)) {
    txt <- utils::capture.output(print(df, row.names = FALSE))
    return(report_text_page(title, txt, caption))
  }
  chr <- as.data.frame(lapply(df, as.character), stringsAsFactors = FALSE,
                       check.names = FALSE)
  nr <- nrow(chr); nc <- ncol(chr)
  # Shrink the font as the table grows so wide/long tables stay on one page.
  fs <- if (nr > 24 || nc > 9) 7 else if (nr > 14) 8.5 else 10

  # Bold a trailing "Total" row, mirroring the HTML table's bold footer.
  total_row <- if (nr > 0 && identical(as.character(chr[[1]][nr]), "Total")) nr else NA_integer_
  faces <- matrix(1L, nrow = nr, ncol = nc)
  if (!is.na(total_row)) faces[total_row, ] <- 2L

  make_tg <- function(d, fs) gridExtra::tableGrob(
    d, rows = NULL,
    theme = gridExtra::ttheme_minimal(
      base_size = fs,
      core    = list(fg_params = list(hjust = 0, x = 0.03,
                                      fontface = as.vector(faces))),
      colhead = list(fg_params = list(fontface = "bold", hjust = 0, x = 0.03))))
  tg <- make_tg(chr, fs)
  # Keep the table inside the page (10.4 in of the 11 in report width): first
  # put long cells on two lines at their ", " (e.g. "82% (77-86%) n=280,
  # corr. 64%"), then shrink the font
  avail <- 10.2
  width_in <- function(g) {
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE)
  }
  if (width_in(tg) > avail) {
    chr2 <- as.data.frame(lapply(chr, function(v) sub(", ", ",\n", v, fixed = TRUE)),
                          stringsAsFactors = FALSE, check.names = FALSE)
    tg2 <- make_tg(chr2, fs)
    if (width_in(tg2) < width_in(tg)) { chr <- chr2; tg <- tg2 }
    while (width_in(tg) > avail && fs > 5) {
      fs <- fs - 0.5
      tg <- make_tg(chr, fs)
    }
  }

  # Rule above the Total row (the HTML uses a 2px top border).
  if (!is.na(total_row) && requireNamespace("gtable", quietly = TRUE)) {
    tg <- gtable::gtable_add_grob(
      tg, grid::segmentsGrob(x0 = 0, x1 = 1, y0 = 1, y1 = 1,
                             gp = grid::gpar(lwd = 1.6, col = "grey35")),
      t = total_row + 1L, b = total_row + 1L, l = 1L, r = nc, name = "total-rule")
  }
  # Rule under the header, so the column names read as a header.
  if (requireNamespace("gtable", quietly = TRUE)) {
    tg <- gtable::gtable_add_grob(
      tg, grid::segmentsGrob(x0 = 0, x1 = 1, y0 = 0, y1 = 0,
                             gp = grid::gpar(lwd = 1, col = "grey60")),
      t = 1L, b = 1L, l = 1L, r = nc, name = "head-rule")
  }

  # Pin the table to the top-left: pad to the right and below with null space
  # instead of letting arrangeGrob centre it in the page. The caption sits
  # directly under the table, where it still reads as belonging to it.
  row <- gridExtra::arrangeGrob(
    tg, grid::nullGrob(), ncol = 2,
    widths = grid::unit.c(sum(tg$widths), grid::unit(1, "null")))
  cap_g <- if (!is.null(caption) && any(nzchar(caption)))
    grid::textGrob(paste(.report_wrap(caption, 120), collapse = "\n"),
                   x = 0, hjust = 0, vjust = 1,
                   gp = grid::gpar(fontsize = 9, col = "grey35")) else NULL
  parts   <- list(row)
  heights <- list(sum(tg$heights))
  if (!is.null(cap_g)) {
    parts   <- c(parts, list(cap_g))
    heights <- c(heights, list(grid::unit(2.2, "lines")))
  }
  parts   <- c(parts, list(grid::nullGrob()))
  heights <- c(heights, list(grid::unit(1, "null")))
  gridExtra::arrangeGrob(
    grobs = parts, ncol = 1,
    heights = do.call(grid::unit.c, heights),
    top = grid::textGrob(title, x = 0, hjust = 0,
                         gp = grid::gpar(fontsize = 16, fontface = "bold")),
    # Page margins -- without these the title sits flush against the paper edge.
    vp = grid::viewport(width  = grid::unit(1, "npc") - grid::unit(1, "cm"),
                        height = grid::unit(1, "npc") - grid::unit(1, "cm")))
}

# A figure page: an existing ggplot plus a caption recording the filters that
# produced it, so a page lifted out of the PDF still says what it is showing.
report_figure_page <- function(plot, title, caption = NULL) {
  if (is.null(plot)) return(NULL)
  cap <- if (!is.null(caption) && length(caption) && any(nzchar(caption)))
    paste(.report_wrap(caption, 140), collapse = "\n") else NULL
  # Demote the plot's OWN title to a subtitle rather than discarding it: the
  # viewer puts the particle count and the coordinate frame there, and on an
  # empty view it carries the "no particles match the current filters" message.
  # Overwriting it left an unexplained blank figure in the report.
  own <- plot$labels$title
  sub <- if (!is.null(own) && length(own) == 1L && !is.na(own) && nzchar(own) &&
             !identical(own, title)) own else NULL
  plot +
    ggplot2::labs(title = title, subtitle = sub, caption = cap) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(size = 15, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10.5, colour = "grey25"),
      plot.caption  = ggplot2::element_text(size = 8.5, colour = "grey35",
                                            hjust = 0),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}

# A full-bleed figure page: title and optional caption are grobs outside the
# plot area so the ggplot fills the remaining space without title/margin waste.
# Use this for the barplot and any chart that is clipped by report_figure_page.
report_full_figure_page <- function(plot, title, caption = NULL) {
  if (is.null(plot)) return(NULL)
  # Strip the plot's own title so we don't double-render it
  plot <- plot + ggplot2::labs(title = NULL, subtitle = NULL) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   plot.margin = ggplot2::margin(4, 6, 4, 6))

  title_g <- grid::textGrob(title, x = 0, hjust = 0,
                             gp = grid::gpar(fontsize = 15, fontface = "bold"))
  cap_g   <- if (!is.null(caption) && any(nzchar(caption)))
    grid::textGrob(paste(.report_wrap(caption, 140), collapse = "\n"),
                   x = 0, hjust = 0,
                   gp = grid::gpar(fontsize = 8.5, col = "grey35")) else NULL

  parts   <- list(title_g, plot)
  heights <- list(grid::unit(1.6, "lines"), grid::unit(1, "null"))
  if (!is.null(cap_g)) {
    parts   <- c(parts, list(cap_g))
    heights <- c(heights, list(grid::unit(1.8, "lines")))
  }
  gridExtra::arrangeGrob(
    grobs = parts, ncol = 1,
    heights = do.call(grid::unit.c, heights),
    vp = grid::viewport(width  = grid::unit(1, "npc") - grid::unit(1.2, "cm"),
                        height = grid::unit(1, "npc") - grid::unit(1.2, "cm")))
}

# Arrange several plots on one page (used for the pies and size histograms).
report_grid_page <- function(plots, title, caption = NULL, ncol = 2) {
  plots <- Filter(Negate(is.null), plots)
  if (length(plots) == 0) return(NULL)
  if (!requireNamespace("gridExtra", quietly = TRUE)) return(plots[[1]])
  top <- grid::textGrob(title, x = 0.02, hjust = 0,
                        gp = grid::gpar(fontsize = 15, fontface = "bold"))
  bottom <- if (!is.null(caption) && any(nzchar(caption)))
    grid::textGrob(paste(.report_wrap(caption, 140), collapse = "\n"),
                   x = 0.02, hjust = 0,
                   gp = grid::gpar(fontsize = 8.5, col = "grey35")) else NULL
  gridExtra::arrangeGrob(
    grobs = plots, ncol = min(ncol, length(plots)),
    top = top, bottom = bottom,
    # Page margins, so the title is not flush against the paper edge.
    vp = grid::viewport(width  = grid::unit(1, "npc") - grid::unit(1, "cm"),
                        height = grid::unit(1, "npc") - grid::unit(1, "cm")))
}



# ===========================================================================
# Shared plot renderers (hoisted out of app.R's server scope)
# ===========================================================================
# These were defined inside server(), which made them unreachable from
# main.R -- so the pipeline's report could only ever contain tables while the
# viewer's download contained figures. They reference no reactives and no
# input$, so they live here unchanged and BOTH callers now use them. That is
# the point: one renderer, so the two reports cannot drift apart.
# ---------------------------------------------------------------------------

# Degenerate-extent guard, used by sanitize_bounds() below. Lives at top
# level so both the viewer and the pipeline report can reach it.
.MIN_SPAN <- 1e-6

plot_size_distribution <- function(df, inst_name, color_matched = instrument_colour(inst_name),
                                   color_unmatched = UNMATCHED_COLOUR) {

  if (is.null(df) || nrow(df) == 0) {
    return(ggplot() + geom_text(aes(x = 0.5, y = 0.5, label = "No data"),
                                 size = 5, colour = "grey50") +
           theme_void())
  }
  # Show all particles in one histogram with smoothed density overlay (normalized to %)
  ggplot(df, aes(x = feret_max)) +
    geom_histogram(aes(y = after_stat(density) * 100), alpha = 0.8, bins = 20,
                   fill = color_matched, color = "grey40", linewidth = 0.2) +
    geom_density(aes(y = after_stat(density) * 100), fill = NA,
                 color = "grey20", linewidth = 1) +
    labs(title = inst_name, x = "Feret Max (\u00b5m)", y = "Relative Frequency (%)") +
    theme_minimal() + theme(plot.title = element_text(size = 11, face = "bold"))
}

add_image_bg <- function(p, img_info, alpha = 0.4) {
  if (is.null(img_info)) return(p)
  p <- p + annotation_raster(img_info$raster,
        xmin = img_info$xmin, xmax = img_info$xmax,
        ymin = img_info$ymin, ymax = img_info$ymax,
        interpolate = TRUE)
  # A placement without instrument metadata, calibration or registration
  # (fitted to the particles, or centred on them) is marked on the image itself,
  # so a screenshot or report page carries the warning too.
  if (isTRUE(img_info$approximate))
    p <- p + do.call(annotate, c(list("label", x = img_info$xmin, y = img_info$ymin,
                      label = "approximate image placement", hjust = 0, vjust = 0,
                      size = 3, colour = "grey20", fill = "white", alpha = 0.8),
                      # no border: ggplot2 >= 3.5 names it linewidth, older label.size
                      if (utils::packageVersion("ggplot2") >= "3.5.0") list(linewidth = 0)
                      else list(label.size = 0)))
  p
}

breaks_adaptive <- function(rng) {
  if (is.null(rng) || length(rng) < 2 || rng[1] >= rng[2]) return(NULL)

  span <- rng[2] - rng[1]

  # Choose interval to get ~4-8 breaks (target: 6)
  intervals <- c(1, 5, 10, 25, 50, 100, 250, 500, 1000, 2500, 5000, 10000)
  best_int <- 1000
  for (int in intervals) {
    n_breaks <- span / int
    if (n_breaks >= 4 && n_breaks <= 8) {
      best_int <- int
      break
    }
    if (n_breaks < 4) {
      best_int <- int
      break
    }
  }

  seq(floor(rng[1] / best_int) * best_int, ceiling(rng[2] / best_int) * best_int, by = best_int)
}

safe_size_limits <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) == 0) return(NULL)
  r <- range(v)
  if (r[1] == r[2]) r <- c(0, r[2] + 1)
  r
}

add_particle_labels <- function(p, df, bounds, id_col = "particle_id",
                                size = 3) {
  if (is.null(df) || nrow(df) == 0 || !(id_col %in% names(df))) return(p)
  lab <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
  if (nrow(lab) == 0) return(p)
  lab$.lbl <- as.character(lab[[id_col]])
  lab <- lab[!is.na(lab$.lbl) & nzchar(lab$.lbl), , drop = FALSE]
  if (nrow(lab) == 0) return(p)
  size <- if (is.numeric(size) && length(size) == 1 && is.finite(size)) size else 3
  xr <- diff(bounds$x); yr <- diff(bounds$y)
  # Nudge/shadow scale gently with text size so bigger labels stay clear of
  # the marker and keep a proportional shadow.
  lab$.ly  <- lab$y + yr * 0.006 * size     # nudge above the marker
  lab$.sx  <- lab$x + xr * 0.0006 * size    # shadow offset
  lab$.sy  <- lab$.ly - yr * 0.0006 * size
  p +
    geom_text(data = lab, aes(x = .sx, y = .sy, label = .lbl),
              vjust = 0, size = size, colour = "black", alpha = 0.85,
              inherit.aes = FALSE) +
    geom_text(data = lab, aes(x = x, y = .ly, label = .lbl),
              vjust = 0, size = size, colour = "white", fontface = "bold",
              inherit.aes = FALSE)
}

# LDIR particle outlines (from the .sam file, 02_joined/ldir_outlines.csv,
# native LDIR frame) for the particles of `df`, in the frame `df` is shown in.
# Native: the outline as stored. Aligned: each outline is anchored on its
# particle's aligned position and turned / scaled with the linear part of the
# native -> aligned map (fitted over all particles), so local refinements
# (TPS) move the outline with its particle.
# @param outlines data.frame(particle_id, x_um, y_um) (vertices in order)
# @param df particles with particle_id, x_orig / y_orig (native) and x / y
# @param aligned TRUE for the aligned (Raman) frame
# @return data.frame(particle_id, x, y) or NULL
ldir_outline_polygons <- function(outlines, df, aligned = FALSE) {
  if (is.null(outlines) || !nrow(outlines) || is.null(df) || !nrow(df)) return(NULL)
  ol <- outlines[outlines$particle_id %in% df$particle_id, , drop = FALSE]
  if (!nrow(ol)) return(NULL)
  if (!aligned) return(data.frame(particle_id = ol$particle_id, x = ol$x_um, y = ol$y_um,
                                  stringsAsFactors = FALSE))
  ok <- is.finite(df$x_orig) & is.finite(df$y_orig) & is.finite(df$x) & is.finite(df$y)
  if (sum(ok) < 3) return(NULL)
  X <- cbind(df$x_orig[ok] - mean(df$x_orig[ok]), df$y_orig[ok] - mean(df$y_orig[ok]))
  Y <- cbind(df$x[ok] - mean(df$x[ok]), df$y[ok] - mean(df$y[ok]))
  M <- qr.solve(X, Y)                                   # 2 x 2: native offsets -> aligned
  k <- match(ol$particle_id, df$particle_id)
  dx <- ol$x_um - df$x_orig[k]; dy <- ol$y_um - df$y_orig[k]
  data.frame(particle_id = ol$particle_id,
             x = df$x[k] + dx * M[1, 1] + dy * M[2, 1],
             y = df$y[k] + dx * M[1, 2] + dy * M[2, 2], stringsAsFactors = FALSE)
}

# Overlay numbering: each instrument's particle_id in its own corner of the
# marker -- the corners of the symbol view (SYMBOL_SLOTS: PerkinElmer top
# left, Bruker top right, Raman bottom left, LDIR bottom right) -- in the
# instrument's colour, with a dark shadow, so a matched pair's IDs no longer
# print on top of each other. `df$instrument` holds the overlay's names.
add_overlay_labels <- function(p, df, bounds, size = 3) {
  if (is.null(df) || nrow(df) == 0 || !all(c("particle_id", "instrument") %in% names(df)))
    return(p)
  key <- c(FTIR = "ftir_pe", "FTIR (PerkinElmer)" = "ftir_pe", "FTIR (Bruker)" = "ftir_bruker",
           Raman = "raman", LDIR = "ldir")[as.character(df$instrument)]
  lab <- df[!is.na(key) & is.finite(df$x) & is.finite(df$y), , drop = FALSE]
  key <- unname(key[!is.na(key) & is.finite(df$x) & is.finite(df$y)])
  lab$.lbl <- as.character(lab$particle_id)
  # A particle drawn once per pairing (Raman with FTIR and with LDIR) is numbered once
  ok <- !is.na(lab$.lbl) & nzchar(lab$.lbl) & !duplicated(paste(key, lab$.lbl))
  lab <- lab[ok, , drop = FALSE]; key <- key[ok]
  if (nrow(lab) == 0) return(p)
  size <- if (is.numeric(size) && length(size) == 1 && is.finite(size)) size else 3
  slot <- SYMBOL_SLOTS[key]                         # 1 TL, 2 TR, 3 BL, 4 BR
  sx <- c(-1, 1, -1, 1)[slot]; sy <- c(1, 1, -1, -1)[slot]
  d <- max(diff(bounds$x), diff(bounds$y)) * 0.004 * size
  lab$.lx <- lab$x + sx * d; lab$.ly <- lab$y + sy * d
  lab$.hj <- ifelse(sx < 0, 1, 0); lab$.vj <- ifelse(sy > 0, 0, 1)
  lab$.col <- unname(INSTRUMENT_COLOURS[key])
  sh <- d * 0.12
  p +
    geom_text(data = lab, aes(x = .lx + sh, y = .ly - sh, label = .lbl, hjust = .hj, vjust = .vj),
              size = size, colour = "black", alpha = 0.85, fontface = "bold",
              inherit.aes = FALSE) +
    geom_text(data = lab, aes(x = .lx, y = .ly, label = .lbl, hjust = .hj, vjust = .vj),
              size = size, colour = lab$.col, fontface = "bold", inherit.aes = FALSE)
}

# Circle outlines (polygon vertices) of radius r in data units, one group per
# particle; `id` indexes the input rows.
particle_circles <- function(x, y, r, n = 36L) {
  ok <- is.finite(x) & is.finite(y) & is.finite(r) & r > 0
  idx <- which(ok)
  t <- seq(0, 2 * pi, length.out = n + 1L)[-1L]
  data.frame(id = rep(idx, each = n),
             x  = rep(x[idx], each = n) + rep(r[idx], each = n) * cos(t),
             y  = rep(y[idx], each = n) + rep(r[idx], each = n) * sin(t))
}

# Points of one instrument in its own colour. Filled = passes the
# instrument's quality cutoff (column passes_cutoff, as the pipeline matches
# only those), open = below it. Match status is the overlay's business.
make_scatter <- function(df, img_info, bounds, title, colour = NULL,
                          highlight_id = NULL, full_df = NULL,
                          show_labels = FALSE, label_size = 3,
                          subtitle = NULL, true_size = FALSE) {
  col <- colour %||% INSTRUMENT_COLOURS[["raman"]]
  if (!"passes_cutoff" %in% names(df)) df$passes_cutoff <- rep(TRUE, nrow(df))
  df$cutoff <- ifelse(df$passes_cutoff %in% FALSE, "below", "above")
  cut_labels <- c(above = "Above quality cutoff (filled)", below = "Below quality cutoff (open)")

  p <- ggplot(df, aes(x = x, y = y))
  p <- add_image_bg(p, img_info)

  # true_size: each particle is drawn as a circle of diameter Feret Max in
  # DATA units (um), so its size can be checked against the image. The default
  # point markers are sized in screen points by a size scale, which says
  # nothing about the particle's physical size.
  if (isTRUE(true_size) && "feret_max" %in% names(df)) {
    ci <- particle_circles(df$x, df$y, df$feret_max / 2)
    ci$cutoff <- df$cutoff[ci$id]
    p <- p + geom_polygon(data = ci, aes(x = x, y = y, group = id, linetype = cutoff),
                          fill = NA, colour = col, linewidth = 0.5, inherit.aes = FALSE) +
      scale_linetype_manual(name = NULL, values = c(above = "solid", below = "dashed"),
                            labels = c(above = "Above quality cutoff", below = "Below quality cutoff")) +
      geom_point(size = 0.6, colour = "white", alpha = 0.9)
  } else {
    p <- p + geom_point(aes(size = feret_max, shape = cutoff), colour = col, alpha = 0.7, stroke = 1) +
      scale_shape_manual(name = NULL, values = c(above = 19, below = 1), labels = cut_labels)
  }

  if (!isTRUE(true_size))
    p <- p + scale_size_continuous(name = "Feret Max (\u00b5m)", range = c(2, 12),
                                   limits = safe_size_limits(df$feret_max))
  p <- p +
    scale_x_continuous(breaks = breaks_adaptive(bounds$x)) +
    scale_y_continuous(breaks = breaks_adaptive(bounds$y)) +
    coord_fixed(xlim = bounds$x, ylim = bounds$y, expand = FALSE) +
    labs(title = title, subtitle = subtitle,
         x = "X (\u00b5m)", y = "Y (\u00b5m)") +
    theme_minimal(base_size = 15) +
    theme(
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "grey98", colour = NA),
      panel.grid       = element_line(colour = "grey90"),
      plot.subtitle    = element_text(size = 11.5, colour = "#b02a37"),
      legend.position  = "right",
      legend.title     = element_text(size = 13),
      legend.text      = element_text(size = 11)
    )

  # Highlight selected particle(s) -- ALWAYS shown even if filtered out.
  # First try the filtered df, then fall back to full_df (unfiltered).
  # highlight_id can be a character vector (multiple IDs from pattern select)
  # or a single ID (from the selectInput dropdown).
  if (!is.null(highlight_id) && length(highlight_id) > 0 &&
      !identical(highlight_id, "None") && !identical(highlight_id, character(0))) {
    hl <- NULL
    if ("particle_id" %in% names(df))
      hl <- df[df$particle_id %in% highlight_id, ]
    if ((is.null(hl) || nrow(hl) == 0) && !is.null(full_df) &&
        "particle_id" %in% names(full_df))
      hl <- full_df[full_df$particle_id %in% highlight_id, ]
    if (!is.null(hl) && nrow(hl) > 0) {
      # Y-offset scales with plot extent so label doesn't overlap the circle
      y_span <- diff(bounds$y)
      y_nudge <- y_span * 0.03   # 3% of visible y-range
      hl$label_y <- hl$y + y_nudge
      p <- p + geom_point(data = hl, aes(x = x, y = y),
                           shape = 21, size = 10, stroke = 2,
                           fill = NA, colour = "#FFD700") +
               geom_text(data = hl, aes(x = x, y = label_y, label = particle_id),
                          vjust = 0, size = 4.0, fontface = "bold",
                          colour = "#FFD700")
    }
  }

  # Number every displayed particle (opt-in)
  if (isTRUE(show_labels)) p <- add_particle_labels(p, df, bounds, size = label_size)

  p
}

sanitize_bounds <- function(b, fallback = list(x = c(-1000, 1000),
                                               y = c(-1000, 1000))) {
  ok <- function(v) is.numeric(v) && length(v) == 2L && all(is.finite(v))
  if (is.null(b) || !ok(b$x) || !ok(b$y)) return(fallback)
  widen <- function(v) {
    v <- sort(v)
    if (diff(v) > .MIN_SPAN) v else c(mean(v) - 0.5, mean(v) + 0.5)
  }
  list(x = widen(b$x), y = widen(b$y))
}

# --- Report assembly ------------------------------------------------------

# Write `pages` (ggplots / grobs, NULLs skipped) to a multi-page PDF at `path`.
# Returns the number of pages written. A page that fails to draw is replaced by
# an error page rather than aborting the whole report -- a single bad figure
# should not cost the user the other twenty.
write_report_pdf <- function(pages, path, width = 11, height = 8.5) {
  pages <- Filter(Negate(is.null), pages)
  if (length(pages) == 0) pages <- list(report_text_page(
    "Report", "Nothing to report \u2014 no data is loaded in the viewer."))

  # cairo_pdf handles UTF-8 text properly regardless of the R session's locale.
  # The report is full of \u00b5m and en-dashes, and the base pdf() device encodes
  # text using the locale's charset -- under a C locale that mangles them (um
  # became garbage, en-dashes became "..."). Fall back to pdf() with a Latin-1
  # encoding, which still covers u, if cairo is not compiled in.
  if (isTRUE(unname(capabilities("cairo")))) {
    grDevices::cairo_pdf(path, width = width, height = height, onefile = TRUE)
  } else {
    grDevices::pdf(path, width = width, height = height, onefile = TRUE,
                   encoding = "ISOLatin1.enc")
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  n <- 0L
  for (pg in pages) {
    ok <- tryCatch({
      if (inherits(pg, "ggplot")) print(pg) else { grid::grid.newpage(); grid::grid.draw(pg) }
      TRUE
    }, error = function(e) { message("[report] page failed: ", conditionMessage(e)); FALSE })
    if (!ok) {
      tryCatch(print(report_text_page("Figure unavailable",
        "This page could not be rendered. The rest of the report is unaffected.")),
        error = function(e) NULL)
    }
    n <- n + 1L
  }
  n
}

# ---------------------------------------------------------------------------
# Standalone plotly barplot builder (non-reactive; used by write_report_html
# and by main.R so the interactive chart is reproducible outside Shiny).
#
# device_counts : named list, device_label -> named integer table of families
#                 (NULL entries are skipped). Mirrors active_material_counts().
# sel_fam       : "__all_plastics__" or a single family name.
# rel_mode      : if TRUE, show share (%) instead of counts.
# show_all      : if TRUE, include non-plastic families; otherwise only plastics.
# cat_mode      : "synthetic", "semi", or "both" (only used when !show_all).
# ---------------------------------------------------------------------------
build_plotly_barplot <- function(device_counts,
                                 sel_fam  = "__all_plastics__",
                                 rel_mode = FALSE,
                                 show_all = TRUE,
                                 cat_mode = "both") {
  if (!requireNamespace("plotly", quietly = TRUE))
    stop("plotly is required for build_plotly_barplot()")

  device_colors <- c("FTIR (PerkinElmer)" = INSTRUMENT_COLOURS[["ftir_pe"]],
                     "FTIR (Bruker)" = INSTRUMENT_COLOURS[["ftir_bruker"]],
                     "Raman" = INSTRUMENT_COLOURS[["raman"]], "LDIR" = INSTRUMENT_COLOURS[["ldir"]])

  cts <- device_counts
  has_data    <- vapply(names(cts), function(l) !is.null(cts[[l]]), logical(1))
  cts_present <- cts[has_data]
  inst_levels <- names(cts_present)

  if (length(cts_present) == 0)
    return(plotly::plot_ly() |>
             plotly::layout(title = "No data available",
                            xaxis = list(visible = FALSE),
                            yaxis = list(visible = FALSE)))

  plastic_fams       <- c(synthetic_families, semi_synthetic_families)
  if (sel_fam == "__all_plastics__") {
    keep_fams <- if (show_all) NULL
                 else if (identical(cat_mode, "synthetic")) synthetic_families
                 else plastic_fams
  } else {
    keep_fams <- sel_fam
  }

  rows <- do.call(rbind, lapply(inst_levels, function(dev_label) {
    tbl       <- cts_present[[dev_label]]
    fams_here <- names(tbl)
    if (!is.null(keep_fams)) fams_here <- fams_here[fams_here %in% keep_fams]
    if (length(fams_here) == 0) return(NULL)
    data.frame(instrument = dev_label, family = fams_here,
               count = as.integer(tbl[fams_here]), stringsAsFactors = FALSE)
  }))

  if (is.null(rows) || nrow(rows) == 0)
    return(plotly::plot_ly() |>
             plotly::layout(title = "No matching data",
                            xaxis = list(visible = FALSE),
                            yaxis = list(visible = FALSE)))

  inst_totals  <- tapply(rows$count, rows$instrument, sum)
  rows$value   <- if (rel_mode)
    round(rows$count / inst_totals[rows$instrument] * 100, 1)
  else
    rows$count
  rows$tooltip <- if (rel_mode)
    paste0(rows$family, ": ", rows$value, "% (n=", rows$count, ")")
  else
    paste0(rows$family, ": ", rows$value)

  y_label    <- if (rel_mode) "Share (%)" else "Particle Count"
  title_str  <- paste0(if (sel_fam == "__all_plastics__") "All Plastics" else sel_fam,
                       " across instruments")

  fam_totals <- if (sel_fam == "__all_plastics__") {
    fams_present <- unique(rows$family)
    totals       <- vapply(fams_present, function(f) sum(rows$value[rows$family == f]), numeric(1))
    names(totals) <- fams_present
    sort(totals, decreasing = TRUE)
  } else {
    setNames(sum(rows$value), sel_fam)
  }
  fam_order <- names(fam_totals)

  p <- plotly::plot_ly()
  for (fam in fam_order) {
    sub         <- rows[rows$family == fam, ]
    sub_aligned <- data.frame(instrument = inst_levels, stringsAsFactors = FALSE)
    sub_aligned <- merge(sub_aligned, sub, by = "instrument", all.x = TRUE)
    sub_aligned$value[is.na(sub_aligned$value)]     <- 0
    sub_aligned$tooltip[is.na(sub_aligned$tooltip)] <- paste0(fam, ": 0")
    bar_label <- ifelse(sub_aligned$value > 0, as.character(sub_aligned$value), "")

    p <- plotly::add_trace(p,
      x                = sub_aligned$instrument,
      y                = sub_aligned$value,
      type             = "bar",
      name             = fam,
      text             = bar_label,
      textposition     = "inside",
      insidetextanchor = "middle",
      textfont         = list(size = 13, color = "white"),
      hovertext        = sub_aligned$tooltip,
      hoverinfo        = "text",
      marker           = list(color = if (sel_fam == "__all_plastics__")
                                family_colour(fam)
                              else unname(device_colors[sub_aligned$instrument]))
    )
  }

  plotly::layout(p,
    barmode = if (sel_fam == "__all_plastics__") "stack" else "group",
    title   = list(text = title_str, x = 0.5, xanchor = "center",
                   font = list(size = 17)),
    xaxis   = list(title = "", tickfont = list(size = 14)),
    yaxis   = list(title = y_label,
                   titlefont = list(size = 14), tickfont = list(size = 13)),
    legend  = list(title = list(text = "<b>Family</b>", font = list(size = 14)),
                   font  = list(size = 13)),
    margin      = list(t = 65, r = 20, b = 50, l = 65),
    uniformtext = list(minsize = 10, mode = "hide")
  )
}

# ---------------------------------------------------------------------------
# Write a self-contained HTML report from the same `pages` list used by
# write_report_pdf().  Each page is rendered to a PNG and embedded as a
# base64 data URI so the file has no external dependencies except for the
# plotly.js CDN link used by the optional interactive chart.
#
# pages              : list of ggplot / grob objects (NULLs are skipped).
# path               : destination .html file path.
# plotly_fig         : optional plotly object inserted after page
#                      `plotly_insert_after`.
# plotly_insert_after: page index after which to inject the plotly widget
#                      (default 2 = after the static barplot page).
# width / height     : PNG dimensions in inches (matches PDF defaults).
# ---------------------------------------------------------------------------
write_report_html <- function(pages, path,
                              plotly_fig         = NULL,
                              plotly_insert_after = 2L,
                              plotly_figs        = NULL,
                              width = 11, height = 8.5) {

  # The report text uses the micro sign and en/em dashes. Under a non-UTF-8
  # locale R cannot represent them and writes "<U+00B5>" into the page (and
  # into the embedded figure JSON), which renders as garbage. Nothing in the
  # writing path can recover that, so say so plainly rather than shipping a
  # mangled protocol silently. R >= 4.2 on Windows and any modern Linux is
  # UTF-8 by default, so this normally never fires.
  if (!isTRUE(l10n_info()[["UTF-8"]]))
    warning("write_report_html(): locale is not UTF-8 (", Sys.getlocale("LC_CTYPE"),
            "); non-ASCII text will be mangled in the HTML report. ",
            "Set a UTF-8 locale before generating the report.", call. = FALSE)

  pages <- Filter(Negate(is.null), pages)
  if (length(pages) == 0)
    pages <- list(report_text_page("Report",
      "Nothing to report \u2014 no data is loaded in the viewer."))

  # --- Render each page to a base64-encoded PNG ----------------------------
  encode_page <- function(pg, w = width, h = height) {
    tmp <- tempfile(fileext = ".png")
    on.exit(unlink(tmp), add = TRUE)
    grDevices::png(tmp, width = w, height = h, units = "in", res = 144)
    ok <- tryCatch({
      if (inherits(pg, "ggplot")) print(pg)
      else { grid::grid.newpage(); grid::grid.draw(pg) }
      TRUE
    }, error = function(e) FALSE)
    grDevices::dev.off()
    if (!ok) return(NULL)
    paste0("data:image/png;base64,", base64enc::base64encode(tmp))
  }

  page_uris <- lapply(pages, encode_page)

  # --- Build plotly HTML snippets ------------------------------------------
  # `figs` is a list of list(fig=, after=, title=, caption=) so the report can
  # carry more than one interactive chart (absolute and relative share).
  .plotly_snippet <- function(fig, title, caption, idx) {
    if (is.null(fig) || !requireNamespace("plotly", quietly = TRUE) ||
        !requireNamespace("jsonlite", quietly = TRUE)) return("")
    built    <- plotly::plotly_build(fig)
    spec     <- built$x[c("data", "layout")]
    fig_json <- jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null",
                                 na = "null", digits = 6)
    uid <- paste0("plotly-", format(Sys.time(), "%Y%m%d%H%M%S"), "-", idx)
    paste0(
      '<div class="report-section plotly-section">',
      '<h2>', title, '</h2>',
      '<p class="caption">', caption, '</p>',
      '<div id="', uid, '" style="width:100%;height:520px;"></div>',
      '<script>',
      '(function(){',
      'var spec=', fig_json, ';',
      'Plotly.newPlot("', uid, '",spec.data,spec.layout,',
      '{responsive:true,displayModeBar:true});',
      '})();',
      '</script>',
      '</div>'
    )
  }

  # Back-compat: a single plotly_fig/plotly_insert_after still works.
  if (is.null(plotly_figs) && !is.null(plotly_fig))
    plotly_figs <- list(list(fig = plotly_fig, after = plotly_insert_after))
  if (is.null(plotly_figs)) plotly_figs <- list()

  snippets <- list()
  for (i in seq_along(plotly_figs)) {
    spec <- plotly_figs[[i]]
    s <- .plotly_snippet(
      spec$fig,
      spec$title   %||% "Material Comparison \u2014 Interactive Chart",
      spec$caption %||% paste0("Hover over bars for exact values. ",
                               "Use the legend to show/hide families."),
      i)
    if (nzchar(s))
      snippets[[length(snippets) + 1]] <- list(after = spec$after %||% 2L,
                                               html = s)
  }
  has_plotly <- length(snippets) > 0

  # --- Assemble HTML -------------------------------------------------------
  css <- paste0(
    'body{font-family:Arial,sans-serif;background:#f0f2f5;margin:0;padding:20px;}',
    '.report-header{max-width:1200px;margin:0 auto 24px;padding:16px 24px;',
    'background:#1a3a5c;color:#fff;border-radius:6px;}',
    '.report-header h1{margin:0;font-size:1.5em;font-weight:600;}',
    '.report-header p{margin:4px 0 0;opacity:.8;font-size:.9em;}',
    '.report-section{max-width:1200px;margin:0 auto 20px;background:#fff;',
    'border-radius:6px;box-shadow:0 1px 4px rgba(0,0,0,.12);overflow:hidden;}',
    '.report-section img{width:100%;height:auto;display:block;}',
    '.plotly-section{padding:20px;}',
    '.plotly-section h2{margin:0 0 8px;font-size:1.15em;color:#1a3a5c;}',
    '.caption{font-size:.8em;color:#666;margin:0 0 12px;}'
  )

  ts  <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  hdr <- paste0(
    '<div class="report-header">',
    '<h1>Multi-Instrument Particle Matching \u2014 Report</h1>',
    '<p>Generated: ', ts, '</p>',
    '</div>'
  )

  body_parts <- character(0)
  for (i in seq_along(page_uris)) {
    uri <- page_uris[[i]]
    if (!is.null(uri))
      body_parts <- c(body_parts, paste0(
        '<div class="report-section">',
        '<img src="', uri, '" alt="Report page ', i, '">',
        '</div>'
      ))
    for (sn in snippets)
      if (i == sn$after) body_parts <- c(body_parts, sn$html)
  }
  # Any snippet anchored beyond the last page is appended at the end.
  for (sn in snippets)
    if (sn$after > length(page_uris)) body_parts <- c(body_parts, sn$html)

  html <- paste0(
    '<!DOCTYPE html>\n<html lang="en">\n<head>\n',
    '<meta charset="UTF-8">\n',
    '<meta name="viewport" content="width=device-width,initial-scale=1">\n',
    '<title>Particle Analysis Report</title>\n',
    if (has_plotly)
      '<script src="https://cdn.plot.ly/plotly-latest.min.js"></script>\n'
    else "",
    '<style>', css, '</style>\n',
    '</head>\n<body>\n',
    hdr, '\n',
    paste(body_parts, collapse = "\n"),
    '\n</body>\n</html>\n'
  )

  writeLines(html, path, useBytes = FALSE)
  invisible(length(pages))
}

# ===========================================================================
# Shared report assembly (used by the pipeline's automatic report)
# ===========================================================================
# The viewer's download handler builds its pages from Shiny reactives, which
# main.R cannot call -- which is why the automatic report used to contain only
# tables. Everything below takes plain data frames and therefore runs equally
# well inside or outside a Shiny session. It reuses the SAME renderers the
# viewer uses (make_scatter, plot_size_distribution, report_*_page), so the
# two reports show the same figures for the same run.
#
# Fidelity note: the viewer's report reflects whatever filters, zoom, view
# rotation and highlight selections the operator had set. The automatic
# report has no operator, so it renders the DEFAULT view state -- which is
# what the viewer's report shows on a freshly opened session.
# ---------------------------------------------------------------------------

# ggplot twin of build_plotly_barplot(), for the PDF (plotly cannot be printed
# to a PDF device). Same families, same ordering, same palette.
# One colour per material family, for every stacked bar chart (viewer and
# report). Families without an entry get grey: a missing colour used to come
# back as NA, and ggplot / plotly draw an NA fill as nothing, so whole stacks
# (Natural, Chitin, Protein, Mineral) were missing from the bars.
FAMILY_COLOURS <- c(
  PE = "#e41a1c", PP = "#377eb8", PS = "#4daf4a", PET = "#984ea3",
  PVC = "#ff7f00", PA = "#a65628", PU = "#f781bf", PC = "#999999",
  PMMA = "#66c2a5", PTFE = "#fc8d62", ABS = "#e78ac3", Rubber = "#7570b3",
  Cellulose = "#bcbd22", "Regenerated cellulose" = "#8c9a1a", Acrylate = "#17becf", EVA = "#b15928",
  POM = "#6a3d9a", Epoxy = "#b2df8a", "Other polymer" = "#8c8c8c", Mixed = "#c7a0c9",
  Other = "#e5c494",
  Natural = "#d9c89e", Chitin = "#a6d854", Protein = "#1b9e77",
  Mineral = "#525252", Inorganic = "#525252", "Other compound" = "#bdbdbd")

family_colour <- function(fam) {
  col <- unname(FAMILY_COLOURS[as.character(fam)])
  col[is.na(col)] <- "#cccccc"
  col
}

build_material_barplot_gg <- function(device_counts,
                                      sel_fam  = "__all_plastics__",
                                      rel_mode = FALSE,
                                      show_all = TRUE,
                                      cat_mode = "both") {
  cts <- device_counts[!vapply(device_counts, is.null, logical(1))]
  if (length(cts) == 0) return(NULL)

  plastic_fams <- c(synthetic_families, semi_synthetic_families)
  keep_fams <- if (sel_fam == "__all_plastics__") {
    if (show_all) NULL
    else if (identical(cat_mode, "synthetic")) synthetic_families
    else plastic_fams
  } else sel_fam

  inst_levels <- names(cts)
  rows <- do.call(rbind, lapply(inst_levels, function(lbl) {
    tbl <- cts[[lbl]]
    fams <- names(tbl)
    if (!is.null(keep_fams)) fams <- fams[fams %in% keep_fams]
    if (length(fams) == 0) return(NULL)
    data.frame(instrument = lbl, family = fams,
               count = as.integer(tbl[fams]), stringsAsFactors = FALSE)
  }))
  if (is.null(rows) || nrow(rows) == 0) return(NULL)

  inst_totals <- tapply(rows$count, rows$instrument, sum)
  rows$value <- if (rel_mode)
    round(rows$count / inst_totals[rows$instrument] * 100, 1) else rows$count

  # Largest total at the bottom of the stack, mirroring the plotly version.
  fams_present <- unique(rows$family)
  totals <- vapply(fams_present, function(f) sum(rows$value[rows$family == f]),
                   numeric(1))
  fam_order <- names(sort(setNames(totals, fams_present), decreasing = TRUE))
  rows$family     <- factor(rows$family, levels = rev(fam_order))
  rows$instrument <- factor(rows$instrument, levels = inst_levels)

  pal <- stats::setNames(family_colour(levels(rows$family)), levels(rows$family))

  ggplot2::ggplot(rows, ggplot2::aes(x = instrument, y = value, fill = family)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(value > 0, value, "")),
                       position = ggplot2::position_stack(vjust = 0.5),
                       size = 3.2, colour = "white") +
    ggplot2::scale_fill_manual(values = pal, name = "Family",
                               breaks = fam_order) +
    ggplot2::labs(x = NULL,
                  y = if (rel_mode) "Share (%)" else "Particle Count") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}

# Viewport for an instrument page: frame on the image when there is one
# (pad 200), else on the particles (pad 300). Mirrors the viewer's tabs.
.report_view_bounds <- function(img, df) {
  if (!is.null(img)) {
    pad <- 200
    return(sanitize_bounds(list(x = c(img$xmin - pad, img$xmax + pad),
                                y = c(img$ymin - pad, img$ymax + pad))))
  }
  if (!is.null(df) && nrow(df) > 0 && any(is.finite(df$x))) {
    pad <- 300
    return(sanitize_bounds(list(
      x = c(min(df$x, na.rm = TRUE) - pad, max(df$x, na.rm = TRUE) + pad),
      y = c(min(df$y, na.rm = TRUE) - pad, max(df$y, na.rm = TRUE) + pad))))
  }
  sanitize_bounds(list(x = c(-1000, 1000), y = c(-1000, 1000)))
}

# Resolve an instrument's background image + physical extent, running the same
# placement cascade the viewer runs (place_image_multirun), with the viewer's
# P3 fallback (aspect-preserving fit to the particle extent, 300um padding).
#
# FTIR / Bruker images go through place_ftir_image() with the registration the
# pipeline stored for the run (`registration`, from ftir_image_placement.json),
# so the report shows the image exactly where the viewer does. Without one it
# is registered against `place_df` -- the run's FULL particle set when the
# caller has it -- never against the report-filtered `df` alone, which would
# move the image with the report filter.
report_instrument_image <- function(key, df, meta, bg_path, native = TRUE,
                                    registration = NULL, place_df = df) {
  if (is.null(bg_path) || !nzchar(bg_path) || !file.exists(bg_path)) return(NULL)
  raw <- tryCatch(load_image_raster(bg_path, max_dim = RUN_IMAGE_MAX_DIM), error = function(e) NULL)
  if (is.null(raw)) return(NULL)
  if (key %in% c("ftir_perkin", "ftir_bruker")) {
    pd <- if (is.null(place_df) || nrow(place_df) == 0) df else place_df
    px <- if ("x_orig" %in% names(pd)) pd$x_orig else pd$x
    py <- if ("y_orig" %in% names(pd)) pd$y_orig else pd$y
    pl <- tryCatch(place_ftir_image(raw, px, py, pd$feret_max, cfg = meta,
                                    registration = registration,
                                    prefix = if (key == "ftir_bruker") "ftir_bruker_image"
                                             else "ftir_image"),
                   error = function(e) NULL)
    if (!is.null(pl)) return(pl[c("raster", "xmin", "xmax", "ymin", "ymax", "method")])
  }
  xs <- if (native && "x_orig" %in% names(df)) df$x_orig else df$x
  ys <- if (native && "y_orig" %in% names(df)) df$y_orig else df$y
  ext <- tryCatch(place_image_multirun(key, meta, xs, ys, raw, bg_path),
                  error = function(e) NULL)
  if (is.null(ext))
    ext <- tryCatch(compute_image_bounds(raw, xs, ys, padding_um = 300),
                    error = function(e) NULL)
  if (is.null(ext)) return(NULL)
  c(list(raster = raw), ext[c("xmin", "xmax", "ymin", "ymax")])
}

# Assemble the full report page list, matching the viewer's download page for
# page: title, material barplot, plastics table, size distributions, size
# statistics, one page per instrument over its image, and the overlay.
#
# dfs        keyed list (ftir / ftir_bruker / raman / ldir) as returned by
#            build_instrument_dfs(), already quality-filtered by the caller
# meta       manifest config_snapshot (drives image placement)
# img_paths  keyed list of background image paths
# placements keyed list (ftir / ftir_bruker) of stored FTIR registrations
#            (read_ftir_image_placement()); NULL entries are registered here
# place_dfs  keyed list of the UNFILTERED instrument frames, used to place
#            FTIR images when no stored registration exists
build_report_pages <- function(dfs, meta = list(), img_paths = list(),
                               run_label = "unknown", run_id = "unknown",
                               quality_note = NULL, manifest = list(),
                               placements = list(), place_dfs = list(),
                               run_dir = NULL) {

  DEV <- c("FTIR (PerkinElmer)" = "ftir", "FTIR (Bruker)" = "ftir_bruker",
           "Raman" = "raman", "LDIR" = "ldir")
  n_of <- function(k) { d <- dfs[[k]]; if (is.null(d)) 0L else nrow(d) }
  pages <- list()

  # --- 1. Title / provenance ------------------------------------------------
  pages <- c(pages, list(report_text_page(
    "Multi-Instrument Particle Matching \u2014 Report",
    c(paste0("Run                 : ", run_label),
      paste0("Run ID              : ", run_id),
      paste0("Generated           : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      "",
      "Particles included in this report:",
      paste0("  FTIR (PerkinElmer): ", n_of("ftir")),
      paste0("  FTIR (Bruker)     : ", n_of("ftir_bruker")),
      paste0("  Raman             : ", n_of("raman")),
      paste0("  LDIR              : ", n_of("ldir")),
      "",
      report_input_file_lines(manifest),
      if (!is.null(quality_note)) "" else NULL,
      quality_note),
    subtitle = "Generated automatically by the pipeline")))

  # --- 2. Material comparison ----------------------------------------------
  counts <- lapply(setNames(nm = names(DEV)), function(lbl) {
    d <- dfs[[DEV[[lbl]]]]
    if (is.null(d) || nrow(d) == 0 || !"material" %in% names(d)) return(NULL)
    table(classify_family_vec(d$material))
  })
  # Two views of the same data: absolute counts show how much each instrument
  # found, relative share shows composition independent of that. Reporting only
  # one hides half the picture, so the report carries both.
  pages <- c(pages, list(report_full_figure_page(
    build_material_barplot_gg(counts, rel_mode = FALSE),
    "Material Comparison Across Instruments \u2014 All Plastics (stacked, absolute)",
    "Family counts per instrument, stacked. Absolute particle counts.")))
  pages <- c(pages, list(report_full_figure_page(
    build_material_barplot_gg(counts, rel_mode = TRUE),
    "Material Comparison Across Instruments \u2014 All Plastics (stacked, relative)",
    paste0("The same families as a share of each instrument's own total (%), ",
           "so composition can be compared across instruments that found ",
           "different numbers of particles."))))

  # --- 3. Plastics table ----------------------------------------------------
  devices <- Filter(Negate(is.null), lapply(setNames(nm = names(DEV)),
                                            function(lbl) dfs[[DEV[[lbl]]]]))
  pages <- c(pages, list(report_table_page(
    report_plastics_table(devices), "Plastics by Instrument",
    paste0("Material family counts per device. 'Unknown' families are ",
           "excluded; the Total row sums the families shown."))))

  # --- 4. Size distributions ------------------------------------------------
  pages <- c(pages, list(report_full_figure_page(
    plot_size_overlay(dfs), "Particle Sizes",
    "Feret max (um) of every instrument on one axis (log scale); dashed: medians.")))
  pages <- c(pages, list(report_table_page(
    .report_ascii_df(size_median_table(dfs)), "Median Size",
    "Median Feret max per instrument with its 95% interval (order statistics) and the interquartile range.")))

  # --- 5. Size statistics ---------------------------------------------------
  pages <- c(pages, list(report_table_page(
    .report_ascii_df(report_size_stats_table(dfs, quality_cutoffs(tryCatch(
      load_run_manifest(run_dir)$config_snapshot, error = function(e) NULL)))), "Size Statistics",
    paste0("Feret Max summary statistics per instrument; above / below each ",
           "instrument's quality cutoff (the pipeline matches only particles above it)."))))

  # --- Alignment check and agreement (whole run) ---------------------------
  .agr <- tryCatch(report_agreement_pages(run_dir), error = function(e) list())
  pages <- c(pages, .agr$main)
  pages <- c(pages, report_detection_pages(run_dir))

  # --- 6-9. Per-instrument views over the instrument image ------------------
  # Native instrument frame (x_orig/y_orig), as each viewer tab shows it.
  # Filled = above the quality cutoff, open = below.
  inst_spec <- list(
    list(key = "ftir",        pkey = "ftir_perkin", col = INSTRUMENT_COLOURS[["ftir_pe"]],
         title = "FTIR (PerkinElmer) \u2014 particles over instrument image"),
    list(key = "ftir_bruker", pkey = "ftir_bruker", col = INSTRUMENT_COLOURS[["ftir_bruker"]],
         title = "FTIR (Bruker) \u2014 particles over instrument image"),
    list(key = "raman",       pkey = "raman",       col = INSTRUMENT_COLOURS[["raman"]],
         title = "Raman \u2014 particles over instrument image"),
    list(key = "ldir",        pkey = "ldir",        col = INSTRUMENT_COLOURS[["ldir"]],
         title = "LDIR \u2014 particles over instrument image"))

  for (sp in inst_spec) {
    d <- dfs[[sp$key]]
    if (is.null(d) || nrow(d) == 0) next
    dd <- d
    if (all(c("x_orig", "y_orig") %in% names(dd))) {
      dd$x <- dd$x_orig; dd$y <- dd$y_orig
    }
    img <- report_instrument_image(sp$pkey, dd, meta,
                                   img_paths[[sp$key]], native = FALSE,
                                   registration = placements[[sp$key]],
                                   place_df = place_dfs[[sp$key]] %||% dd)
    bounds <- .report_view_bounds(img, dd)
    pg <- tryCatch(
      make_scatter(dd, img, bounds,
                   paste0(sp$title, "  (", nrow(dd), " shown)"), colour = sp$col),
      error = function(e) NULL)
    pages <- c(pages, list(report_figure_page(
      pg, sp$title,
      paste0("Native instrument frame. ", nrow(dd), " particles after the ",
             "report quality filter."))))

  }

  # --- 10. Overlay ----------------------------------------------------------
  pages <- c(pages, list(report_figure_page(
    build_overlay_plot(dfs),
    "Overlay \u2014 all instruments in the shared frame",
    paste0("All instruments in aligned (Raman) coordinates. ",
           "One colour per instrument."))))

  pages <- c(pages, .agr$appendix)
  pages <- Filter(Negate(is.null), pages)

  pages
}

# Overlay: every instrument's aligned coordinates in the run's shared frame
# (Raman, else FTIR PerkinElmer, else FTIR Bruker).
build_overlay_plot <- function(dfs) {
  spec <- list(
    list(key = "ftir",        lbl = "FTIR (PerkinElmer)", col = INSTRUMENT_COLOURS[["ftir_pe"]]),
    list(key = "ftir_bruker", lbl = "FTIR (Bruker)",      col = INSTRUMENT_COLOURS[["ftir_bruker"]]),
    list(key = "raman",       lbl = "Raman",              col = INSTRUMENT_COLOURS[["raman"]]),
    list(key = "ldir",        lbl = "LDIR",               col = INSTRUMENT_COLOURS[["ldir"]]))
  parts <- list()
  for (s in spec) {
    d <- dfs[[s$key]]
    if (is.null(d) || nrow(d) == 0) next
    if (!all(c("x", "y") %in% names(d))) next
    ok <- is.finite(d$x) & is.finite(d$y)
    if (!any(ok)) next
    parts[[length(parts) + 1]] <- data.frame(
      x = d$x[ok], y = d$y[ok],
      feret_max = if ("feret_max" %in% names(d)) d$feret_max[ok] else 50,
      instrument = s$lbl, stringsAsFactors = FALSE)
  }
  if (length(parts) == 0) return(NULL)
  all_pts <- do.call(rbind, parts)
  present <- vapply(spec, function(s) s$lbl, character(1))
  present <- present[present %in% unique(all_pts$instrument)]
  pal <- vapply(spec, function(s) s$col, character(1))
  names(pal) <- vapply(spec, function(s) s$lbl, character(1))
  all_pts$instrument <- factor(all_pts$instrument, levels = present)

  ggplot2::ggplot(all_pts, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_point(ggplot2::aes(colour = instrument, size = feret_max),
                        alpha = 0.6) +
    ggplot2::scale_colour_manual(values = pal[present], name = "Instrument") +
    ggplot2::scale_size_continuous(name = "Feret Max (\u00b5m)",
                                   range = c(2, 10),
                                   limits = safe_size_limits(all_pts$feret_max)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = "X (\u00b5m)", y = "Y (\u00b5m)") +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(plot.background =
                     ggplot2::element_rect(fill = "white", colour = NA))
}

# =============================================================================
# Precision study (R/precision_study.R): plots and report pages, shared by
# the viewer's Precision tab and tools/precision_study.R
# =============================================================================

PRECISION_INST_KEY <- c(ftir = "ftir_pe", ftir_bruker = "ftir_bruker", raman = "raman", ldir = "ldir")
PRECISION_INST_LABEL <- c(ftir = "FTIR (PerkinElmer)", ftir_bruker = "FTIR (Bruker)",
                          raman = "Raman", ldir = "LDIR")
.precision_inst_levels <- function(x) intersect(names(PRECISION_INST_LABEL), unique(x))
.precision_fill <- function() stats::setNames(INSTRUMENT_COLOURS[PRECISION_INST_KEY],
                                              PRECISION_INST_LABEL)

#' Read a precision-study output folder (tools/precision_study.R)
read_precision_results <- function(dir) {
  f <- function(n) file.path(dir, n)
  if (!file.exists(f("precision_iso5725.csv"))) return(NULL)
  rd <- function(n) if (file.exists(f(n))) utils::read.csv(f(n), stringsAsFactors = FALSE,
                                                          check.names = FALSE) else NULL
  res <- list(dir = dir, design = rd("precision_design.csv"), counts = rd("precision_counts.csv"),
              iso = rd("precision_iso5725.csv"), instruments = rd("precision_instruments.csv"),
              critical = rd("precision_critical.csv"))
  precision_add_synthetic(res)
}

#' Studies written before the "Synthetic" total group: add it from the family
#' counts (each quality-passing particle has one family, so the sum over the
#' synthetic families is the same count) and its statistics
precision_add_synthetic <- function(res) {
  cn <- res$counts
  if (is.null(cn) || "Synthetic" %in% cn$group) return(res)
  base <- unique(cn[cn$group == "All particles", c("instrument", "replicate", "size_class")])
  if (nrow(base) == 0) return(res)
  syn <- cn[cn$group %in% synthetic_families, ]
  tot <- if (nrow(syn)) stats::aggregate(count ~ instrument + replicate + size_class, syn, sum) else
    cbind(base[0, ], count = numeric(0))
  add <- merge(base, tot, all.x = TRUE)
  add$count[is.na(add$count)] <- 0
  add$group <- "Synthetic"
  add <- add[, names(cn)]
  eng <- new.env(parent = globalenv())
  eng$`%||%` <- function(a, b) if (is.null(a)) b else a
  eng_file <- file.path(.pipeline_r_dir, "precision_study.R")
  sys.source(eng_file, envir = eng)
  st <- eng$precision_iso5725(add)
  fill <- function(old, new) {
    for (k in setdiff(names(old), names(new))) new[[k]] <- NA
    for (k in setdiff(names(new), names(old))) old[[k]] <- rep(NA, nrow(old))
    out <- rbind(old, new[, names(old)])
    out[order(match(out$group, unique(c(PRECISION_TOTALS, out$group)))), , drop = FALSE]
  }
  res$counts <- rbind(cn, add)
  res$iso <- fill(res$iso, st$iso)
  res$instruments <- fill(res$instruments, st$instruments)
  res
}

#' Reproducibility from pipeline runs (Multi-Run tab): runs
#' tools/reproducibility.R --runs in a separate R process (it loads the whole
#' pipeline), one comparison per instrument found in two or more of the runs.
#' @return list(dirs = the result folders written, newest first, log = the
#'   tool's output lines, status = exit status)
repro_from_runs <- function(run_dirs, out_base, rscript = file.path(R.home("bin"), "Rscript")) {
  root <- dirname(normalizePath(.pipeline_r_dir, winslash = "/", mustWork = FALSE))
  tool <- file.path(root, "tools", "reproducibility.R")
  if (!file.exists(tool)) stop("tools/reproducibility.R not found in ", root)
  dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
  out_base <- normalizePath(out_base, winslash = "/")
  before <- list.dirs(out_base, recursive = FALSE)
  args <- c(shQuote(tool), "--out", shQuote(out_base), "--runs",
            shQuote(normalizePath(run_dirs, winslash = "/", mustWork = FALSE)))
  # From the project folder: the tool's relative paths (output/, the runs'
  # manifests) resolve as in a run from the command line
  wd <- setwd(root); on.exit(setwd(wd), add = TRUE)
  log <- suppressWarnings(system2(rscript, args, stdout = TRUE, stderr = TRUE))
  status <- attr(log, "status"); if (is.null(status)) status <- 0L
  new <- setdiff(list.dirs(out_base, recursive = FALSE), before)
  new <- new[file.exists(file.path(new, "reproducibility_points.csv"))]
  list(dirs = new[order(file.mtime(new), decreasing = TRUE)], log = as.character(log),
       status = status)
}

#' Precision-study output folders under `base`, newest first
list_precision_results <- function(base) {
  if (is.null(base) || !dir.exists(base)) return(character(0))
  d <- c(base, list.dirs(base, recursive = FALSE))
  d <- d[file.exists(file.path(d, "precision_iso5725.csv"))]
  d[order(file.mtime(d), decreasing = TRUE)]
}

#' Labels for the study selector, like the run list's: the study folder, the
#' replicates (run folders, or "n files" for a study from exports) and where
#' their input data came from (run_input_folder()); the folder name alone when
#' the design cannot be read
precision_study_labels <- function(dirs) {
  vapply(dirs, function(d) {
    des <- tryCatch(utils::read.csv(file.path(d, "precision_design.csv"), stringsAsFactors = FALSE),
                    error = function(e) NULL)
    if (is.null(des) || !nrow(des)) return(basename(d))
    reps <- unique(as.character(des$replicate))
    from_runs <- "run_dir" %in% names(des) && any(!is.na(des$run_dir) & nzchar(des$run_dir))
    what <- if (from_runs) {
      paste0(length(reps), " runs: ", if (length(reps) <= 3) paste(reps, collapse = ", ")
             else paste(reps[1], "\u2026", reps[length(reps)]))
    } else sprintf("%d files, %d replicates", nrow(des), length(reps))
    m <- if (from_runs) load_run_manifest(des$run_dir[!is.na(des$run_dir)][1]) else NULL
    where <- if (!is.null(m) && !isTRUE(m$is_missing))
      run_input_folder(m, des$run_dir[!is.na(des$run_dir)][1])
    else run_input_folder(list(inputs = list(list(path = des$file[1]))))
    paste0(basename(d), " \u2014 ", what, if (nzchar(where)) paste0(" \u2014 ", where) else "")
  }, character(1), USE.NAMES = FALSE)
}

# Totals (not polymer families)
PRECISION_TOTALS <- c("All particles", "Plastics", "Synthetic")

# Short explanations of every table and figure, shared by the viewer's
# Precision tab and the PDF report
PRECISION_CAPTIONS <- list(
  iso = paste(
    "Per group: the mean count per filter over all measurements; s_r the repeatability SD",
    "(replicates of one instrument), s_L the between-instrument SD, s_R the reproducibility",
    "SD (s_R^2 = s_r^2 + s_L^2), with 95% intervals; r / R: two counts on one instrument /",
    "on two different instruments differ by at most this in 95% of cases; CV: the SD as % of",
    "the mean. * Reported by one instrument only: an identification difference, not a precision."),
  size = paste(
    "As above, per size class (Feret max, um). The between-instrument spread usually falls",
    "with size: the instruments differ most near their detection and identification limits."),
  instruments = paste(
    "Per instrument: mean and SD of its replicate counts; Mandel's h (mean against the others)",
    "and k (replicate spread against the others), flagged when the 5% or 1% indicator level is",
    "exceeded; Var / mean: replicate variance over the mean count -- 1 for pure counting",
    "(Poisson) noise. Re-measuring the same filter usually gives far less, as the same",
    "particles are found again; it becomes informative for replicate filters."),
  counts = paste(
    "One panel per group. Bars: an instrument's mean count over its replicates, whiskers",
    "+/- 1 SD; dots: the single replicates. Dots close together: good repeatability; bars of",
    "different height: the instruments differ. * Reported by one instrument only."),
  components = paste(
    "Per group, the three SDs as % of the group's mean count: repeatability (within an",
    "instrument, light), between instruments (mid) and reproducibility (both, dark). A dark bar",
    "far above the light one: the instruments disagree more than each scatters on its own.",
    "* Reported by one instrument only: the large values show an identification difference."),
  by_size = paste(
    "The same three components per size class (Feret max). Above the detection limits the",
    "instruments should agree: the mid and dark bars shrink towards large particles."),
  h = paste(
    "Mandel's h: how far an instrument's mean count lies from the others', in SDs of the",
    "instrument means; above 0 more particles, below 0 fewer. Beyond the dashed / solid line:",
    "unusual at the 5% / 1% level (ISO 5725-2). With p instruments |h| cannot exceed",
    "(p - 1) / sqrt(p) (1.5 for four), so the lines are hard to cross; groups reported by one",
    "instrument only would sit at that ceiling and are left out."),
  k = paste(
    "Mandel's k: an instrument's replicate SD over the typical replicate SD of all instruments",
    "(1 = average). Above the dashed / solid line: less repeatable than the others at the 5% /",
    "1% level. k cannot exceed sqrt(p) (2 for four); groups reported by one instrument only",
    "are left out."))

#' Groups reported by fewer than two instruments (mean count 0 on the others)
precision_single_groups <- function(res) {
  d <- res$instruments[res$instruments$size_class == "all sizes", ]
  if (is.null(d) || nrow(d) == 0) return(character(0))
  n <- tapply(d$mean > 0, d$group, sum)
  setdiff(names(n)[n < 2], "All particles")
}
.prec_mark <- function(g, single) ifelse(g %in% single, paste0(g, " *"), g)

#' The groups to show. mode "all": all particles, plastics, then the families
#' by count; "plastics": the plastics total and the plastic families --
#' synthetic and semi-synthetic (category "both") or synthetic only.
precision_groups <- function(res, max_families = 6, mode = "all", category = "both") {
  cnt <- res$counts[res$counts$size_class == "all sizes", ]
  have <- unique(cnt$group)
  fam <- setdiff(have, PRECISION_TOTALS)
  tot <- tapply(cnt$count, cnt$group, sum)
  fam <- fam[order(-tot[fam])]
  fam <- fam[tot[fam] > 0]
  if (identical(mode, "plastics")) {
    keep <- if (identical(category, "synthetic")) synthetic_families
            else c(synthetic_families, semi_synthetic_families)
    total <- if (identical(category, "synthetic")) "Synthetic" else "Plastics"
    return(c(intersect(total, have), head(fam[fam %in% keep], max_families)))
  }
  c(intersect(c("All particles", "Plastics"), have), head(fam, max_families))
}

#' Counts of every replicate (points) with the instrument mean +/- SD, per group
precision_counts_plot <- function(res, groups = precision_groups(res), size_class = "all sizes",
                                  hover = FALSE) {
  d <- res$counts[res$counts$group %in% groups & res$counts$size_class == size_class, ]
  if (nrow(d) == 0) return(NULL)
  single <- precision_single_groups(res)
  lv <- .precision_inst_levels(d$instrument)
  d$Instrument <- factor(PRECISION_INST_LABEL[d$instrument], levels = PRECISION_INST_LABEL[lv])
  d$group <- factor(.prec_mark(d$group, single), levels = .prec_mark(groups, single))
  m <- stats::aggregate(count ~ Instrument + group, d, function(v) c(mean = mean(v), sd = stats::sd(v)))
  m <- data.frame(m[, 1:2], mean = m$count[, "mean"], sd = m$count[, "sd"])
  m$hover <- sprintf("%s<br>%s: mean %.1f, SD %.1f", m$Instrument, m$group, m$mean, m$sd)
  d$hover <- sprintf("%s<br>%s: %d particles<br>replicate %s", d$Instrument, d$group,
                     as.integer(d$count), d$replicate)
  ggplot2::ggplot(d, ggplot2::aes(x = Instrument, y = count)) +
    ggplot2::geom_col(data = m, if (hover) ggplot2::aes(y = mean, fill = Instrument, text = hover)
                                else ggplot2::aes(y = mean, fill = Instrument), width = 0.65,
                      colour = "grey30", linewidth = 0.2, alpha = 0.9) +
    ggplot2::geom_errorbar(data = m, ggplot2::aes(y = mean, ymin = pmax(0, mean - sd),
                                                  ymax = mean + sd), width = 0.25) +
    ggplot2::geom_point(if (hover) ggplot2::aes(text = hover) else NULL,
                        position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1),
                        size = 2, shape = 21, fill = "white", colour = "black") +
    ggplot2::facet_wrap(~ group, scales = "free_y") +
    ggplot2::scale_fill_manual(values = .precision_fill(), guide = "none") +
    ggplot2::labs(title = paste0("Particle counts per replicate (",
                                 if (size_class == "all sizes") "all sizes" else paste(size_class, "um"), ")"),
                  subtitle = "Bars: instrument mean +/- SD; points: the replicates",
                  x = NULL, y = "Particles per filter") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
}

#' The counts plot as an interactive plotly chart (viewer): hover a dot for the
#' replicate, a bar for the instrument mean and SD
precision_counts_plotly <- function(res, groups = precision_groups(res), size_class = "all sizes") {
  p <- suppressWarnings(precision_counts_plot(res, groups, size_class, hover = TRUE))
  if (is.null(p)) return(NULL)
  p <- p + ggplot2::labs(title = NULL, subtitle = NULL)
  plotly::layout(suppressWarnings(plotly::ggplotly(p, tooltip = "text")),
                 margin = list(l = 60, b = 90), hoverlabel = list(align = "left"))
}

#' Relative repeatability (CV_r), between-instrument (CV_L) and
#' reproducibility (CV_R) per group, or per size class for one group
precision_components_plot <- function(res, groups = precision_groups(res), by_size = NULL) {
  iso <- res$iso
  single <- precision_single_groups(res)
  d <- if (is.null(by_size)) iso[iso$group %in% groups & iso$size_class == "all sizes", ]
       else iso[iso$group == by_size & iso$size_class != "all sizes", ]
  if (nrow(d) == 0) return(NULL)
  x <- if (is.null(by_size)) factor(.prec_mark(d$group, single), levels = .prec_mark(groups, single))
       else factor(d$size_class, levels = c("20-50", "50-100", "100-200", ">200"))
  long <- data.frame(x = rep(x, 3),
                     component = factor(rep(c("Repeatability (s_r)", "Between instruments (s_L)",
                                              "Reproducibility (s_R)"), each = nrow(d)),
                                        levels = c("Repeatability (s_r)", "Between instruments (s_L)",
                                                   "Reproducibility (s_R)")),
                     cv = c(d$cv_r_pct, d$cv_L_pct, d$cv_R_pct))
  ggplot2::ggplot(long, ggplot2::aes(x = x, y = cv, fill = component)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75,
                      colour = "grey20", linewidth = 0.2) +
    # neutral greys: these are not instruments
    ggplot2::scale_fill_manual(values = c("#D9D9D9", "#969696", "#404040"), name = NULL) +
    ggplot2::labs(title = if (is.null(by_size)) "Precision per group (all sizes)"
                          else paste0("Precision per size class: ", by_size),
                  x = if (is.null(by_size)) NULL else "Feret max (um)",
                  y = "Relative standard deviation (% of the mean count)") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   axis.text.x = ggplot2::element_text(angle = if (is.null(by_size)) 25 else 0,
                                                       hjust = if (is.null(by_size)) 1 else 0.5))
}

#' Mandel's h (between) or k (within) per instrument and group, with the 5%
#' (dashed) and 1% (solid) indicator levels. Groups reported by one
#' instrument only are left out: they sit at the statistic's ceiling
#' ((p - 1) / sqrt(p) for h, sqrt(p) for k) whatever the counts.
precision_mandel_plot <- function(res, stat = c("h", "k"), groups = precision_groups(res)) {
  stat <- match.arg(stat)
  groups <- setdiff(groups, precision_single_groups(res))
  d <- res$instruments[res$instruments$group %in% groups & res$instruments$size_class == "all sizes", ]
  if (nrow(d) == 0 || all(is.na(d[[stat]]))) return(NULL)
  lv <- .precision_inst_levels(d$instrument)
  p <- length(lv)
  d$Instrument <- factor(PRECISION_INST_LABEL[d$instrument], levels = PRECISION_INST_LABEL[lv])
  d$group <- factor(d$group, levels = groups)
  cr <- res$critical
  c5 <- cr[[paste0(stat, "_5")]]; c1 <- cr[[paste0(stat, "_1")]]
  lines <- if (stat == "h") c(-c1, -c5, c5, c1) else c(c5, c1)
  ltys <- if (stat == "h") c("solid", "dashed", "dashed", "solid") else c("dashed", "solid")
  ceiling_txt <- if (stat == "h") sprintf("|h| <= %.2f", (p - 1) / sqrt(p))
                 else sprintf("k <= %.2f", sqrt(p))
  ggplot2::ggplot(d, ggplot2::aes(x = group, y = .data[[stat]], fill = Instrument)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75,
                      colour = "grey30", linewidth = 0.2) +
    ggplot2::geom_hline(yintercept = lines, linetype = ltys, colour = "grey30") +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::scale_fill_manual(values = .precision_fill(), name = NULL) +
    ggplot2::labs(title = if (stat == "h") "Mandel's h: instrument mean vs the others"
                          else "Mandel's k: instrument replicate spread vs the others",
                  subtitle = sprintf(paste0("Dashed: 5%% indicator level; solid: 1%% (ISO 5725-2). ",
                                            "With %d instruments %s; groups reported by one ",
                                            "instrument only left out"), p, ceiling_txt),
                  x = NULL, y = stat) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
}

#' The ISO 5725 table (one row per group or size class) for display
precision_iso_table <- function(res, size_class = "all sizes", group = NULL) {
  iso <- res$iso
  d <- if (is.null(group)) iso[iso$size_class == size_class, ] else
       iso[iso$group == group & iso$size_class != "all sizes", ]
  if (nrow(d) == 0) return(d)
  f <- function(v, dig = 1) ifelse(is.na(v), "\u2014", formatC(v, format = "f", digits = dig))
  ci <- function(s, lo, hi) ifelse(is.na(s), "\u2014", paste0(f(s), " (", f(lo), "-", f(hi), ")"))
  data.frame(
    check.names = FALSE,
    Group = if (is.null(group)) .prec_mark(d$group, precision_single_groups(res)) else d$size_class,
    Mean = f(d$mean),
    "s_r (95% CI)" = ci(d$s_r, d$s_r_low, d$s_r_high),
    "s_L" = f(d$s_L),
    "s_R (95% CI)" = ci(d$s_R, d$s_R_low, d$s_R_high),
    "r / R" = paste0(f(d$r_limit), " / ", f(d$R_limit)),
    "CV_r %" = f(d$cv_r_pct, 0), "CV_L %" = f(d$cv_L_pct, 0), "CV_R %" = f(d$cv_R_pct, 0))
}

#' Per-instrument table for one stratum: mean, SD, Mandel h / k with flags,
#' and the counting-noise check
precision_instrument_table <- function(res, group = "All particles", size_class = "all sizes") {
  d <- res$instruments[res$instruments$group == group & res$instruments$size_class == size_class, ]
  if (nrow(d) == 0) return(d)
  f <- function(v, dig = 2) ifelse(is.na(v), "\u2014", formatC(v, format = "f", digits = dig))
  fl <- function(x) ifelse(is.na(x) | !nzchar(x), "", paste0(" (", x, ")"))   # "" reads back as NA
  d <- d[order(match(d$instrument, names(PRECISION_INST_LABEL))), ]
  data.frame(check.names = FALSE,
             Instrument = PRECISION_INST_LABEL[d$instrument], n = d$n,
             Mean = f(d$mean, 1), SD = f(d$sd, 1),
             h = paste0(f(d$h), fl(d$h_flag)),
             k = paste0(f(d$k), fl(d$k_flag)),
             "Var / mean" = f(d$dispersion),
             "p (Poisson)" = ifelse(is.na(d$dispersion_p), "\u2014",
                                    formatC(d$dispersion_p, format = "g", digits = 2)))
}

#' Short results paragraph for the report's first page, one group (by
#' default the synthetic polymers), written from the numbers so it always
#' matches the tables
precision_summary_text <- function(res, group = "Synthetic") {
  iso <- res$iso[res$iso$group == group, ]
  a <- iso[iso$size_class == "all sizes", ]
  if (nrow(a) == 0 || is.na(a$mean) || a$mean == 0)
    return(sprintf("No %s particles were counted.", group))
  ins <- res$instruments[res$instruments$group == group & res$instruments$size_class == "all sizes", ]
  lab <- function(k) unname(PRECISION_INST_LABEL[k])
  f1 <- function(v) formatC(v, format = "f", digits = 1)
  pc <- function(v) paste0(formatC(v, format = "f", digits = 0), "%")
  txt <- sprintf("%s particles (all sizes): mean %s per filter over %d instruments.",
                 group, f1(a$mean), nrow(ins))
  if (group %in% precision_single_groups(res))
    return(paste(txt, "Only one instrument reported them, so no between-instrument",
                 "statistics are given."))
  if (!is.na(a$s_r))
    txt <- paste(txt, sprintf("Repeatability CV_r %s (r = %s counts);", pc(a$cv_r_pct), f1(a$r_limit)),
                 sprintf("between-instrument CV_L %s, giving reproducibility CV_R %s (R = %s counts).",
                         pc(a$cv_L_pct), pc(a$cv_R_pct), f1(a$R_limit)))
  if (!is.na(a$s_R) && a$s_R > 0)
    txt <- paste(txt, sprintf("Instrument differences make up %s of the reproducibility variance.",
                              pc(100 * a$s_L^2 / a$s_R^2)))
  if (nrow(ins) >= 2) {
    lo <- ins[which.min(ins$mean), ]; hi <- ins[which.max(ins$mean), ]
    txt <- paste(txt, sprintf("Instrument means range from %s (%s) to %s (%s).",
                              f1(lo$mean), lab(lo$instrument), f1(hi$mean), lab(hi$instrument)))
  }
  fl <- c(if (any(nzchar(ins$h_flag))) sprintf("h for %s", paste(sprintf("%s (%s)",
            lab(ins$instrument[nzchar(ins$h_flag)]), ins$h_flag[nzchar(ins$h_flag)]), collapse = ", ")),
          if (any(nzchar(ins$k_flag))) sprintf("k for %s", paste(sprintf("%s (%s)",
            lab(ins$instrument[nzchar(ins$k_flag)]), ins$k_flag[nzchar(ins$k_flag)]), collapse = ", ")))
  txt <- paste(txt, if (length(fl)) paste0("Mandel flags: ", paste(fl, collapse = "; "), ".")
                    else "No instrument is flagged by Mandel's h or k.")
  over <- ins$instrument[!is.na(ins$dispersion_p) & ins$dispersion_p < 0.05]
  txt <- paste(txt, if (length(over))
    sprintf("Replicate scatter exceeds counting (Poisson) noise for %s.", paste(lab(over), collapse = ", "))
    else "Replicate scatter is consistent with counting (Poisson) noise.")
  sz <- iso[iso$size_class != "all sizes" & !is.na(iso$cv_R_pct) & iso$mean >= 5, ]
  if (nrow(sz) >= 2)
    txt <- paste(txt, sprintf("By size (classes with mean >= 5), CV_R is highest for %s um (%s) and lowest for %s um (%s).",
                              sz$size_class[which.max(sz$cv_R_pct)], pc(max(sz$cv_R_pct)),
                              sz$size_class[which.min(sz$cv_R_pct)], pc(min(sz$cv_R_pct))))
  txt
}

#' Report pages of a precision study (write_report_pdf())
precision_report_pages <- function(res, title = "Precision study") {
  des <- res$design
  des <- des[order(match(des$instrument, names(PRECISION_INST_LABEL)), des$replicate), ]
  reps <- table(factor(des$instrument, levels = names(PRECISION_INST_LABEL)))
  reps <- reps[reps > 0]
  intro <- c(
    "Summary (synthetic polymers):", precision_summary_text(res, "Synthetic"), "",
    sprintf("Instruments: %s", paste(sprintf("%s (%d replicates)", PRECISION_INST_LABEL[names(reps)],
                                             as.integer(reps)), collapse = ", ")),
    "", "Measurand: particle count per filter, per group and size class (Feret max).",
    "Counted: particles >= the pipeline's minimum size; the polymer groups only",
    "those passing the instrument's quality cutoff (FTIR AAU, Raman HQI, LDIR quality).",
    "", "Statistics after ISO 5725-2, the instruments in the role of the laboratories:",
    "  s_r  repeatability SD (replicates of one instrument)",
    "  s_L  between-instrument SD;  s_R  reproducibility SD, s_R^2 = s_L^2 + s_r^2",
    "  r = 2.8 s_r, R = 2.8 s_R: limits for the difference of two counts",
    "  CV: SD as % of the mean count; 95% CI: chi-square (s_r), Satterthwaite (s_R)",
    "  Mandel's h / k: an instrument's mean / spread against the others",
    "  Var / mean: replicate variance over the mean count -- 1 for pure counting",
    "  (Poisson) noise; p < 0.05 means more variation than counting alone gives.",
    "", "Measurements:",
    sprintf("  %-20s %-14s %s", PRECISION_INST_LABEL[des$instrument], des$replicate,
            if ("source" %in% names(des))
              ifelse(des$source %in% "run", paste0("run ", basename(des$run_dir %||% des$file)), basename(des$file))
            else basename(des$file)))
  cap <- PRECISION_CAPTIONS
  pages <- list(report_text_page(title, intro, subtitle = format(Sys.time(), "%Y-%m-%d %H:%M")),
                report_table_page(precision_iso_table(res), "Repeatability and reproducibility (all sizes)",
                                  cap$iso))
  for (g in intersect(c("All particles", "Plastics"), unique(res$iso$group)))
    pages <- c(pages, list(report_table_page(precision_iso_table(res, group = g),
                                             paste0("Per size class: ", g), cap$size)))
  for (g in intersect(c("All particles", "Plastics"), unique(res$iso$group)))
    pages <- c(pages, list(report_table_page(precision_instrument_table(res, g),
                                             paste0("Instruments: ", g, " (all sizes)"),
                                             cap$instruments)))
  plots <- list(list(precision_counts_plot(res), cap$counts),
                list(precision_components_plot(res), cap$components),
                list(precision_components_plot(res, by_size = "All particles"), cap$by_size),
                list(if ("Plastics" %in% res$iso$group) precision_components_plot(res, by_size = "Plastics"),
                     cap$by_size),
                list(precision_mandel_plot(res, "h"), cap$h),
                list(precision_mandel_plot(res, "k"), cap$k))
  for (pc in plots) if (!is.null(pc[[1]]))
    pages <- c(pages, list(report_figure_page(pc[[1]], pc[[1]]$labels$title, pc[[2]])))
  pages
}


# ---- Partner status (05_matches/partner_status.csv) -------------------------
# For every particle and every other instrument: what that instrument has at
# its position, whatever the quality (detection_rates.R partner_status()).
# Pipeline file roles -> overlay instrument keys
PARTNER_ROLE_TO_OV <- c(ftir_perkin = "ftir_pe", ftir_bruker = "ftir_bruker",
                        raman = "raman", ldir = "ldir")
# Classes for colouring an unmatched particle, best first
PARTNER_STATUS_LABELS <- c(
  below_cutoff     = "Partner found, below quality cutoff",
  paired_elsewhere = "Partner nearby, paired with another",
  not_matchable    = "Partner nearby, not matchable (size)",
  not_found        = "Nothing found by the partner",
  outside_area     = "Outside the partner's scanned area")
PARTNER_STATUS_COLOURS <- c(below_cutoff = "#F0A202", paired_elsewhere = "#9B59B6",
                            not_matchable = "#16A085",
                            not_found = "#E74C3C", outside_area = "#95A5A6")

partner_status_class <- function(status) {
  out <- rep(NA_character_, length(status))
  out[status %in% c("partner_below_cutoff", "this_below_cutoff", "both_below_cutoff")] <- "below_cutoff"
  out[status == "paired_elsewhere"] <- "paired_elsewhere"
  out[status == "partner_not_matchable"] <- "not_matchable"
  out[status == "not_found"] <- "not_found"
  out[status == "outside_area"] <- "outside_area"
  out
}

#' Partner-status rows between the shown instruments, with overlay keys.
#' @param ps partner_status.csv table
#' @param shown overlay instrument keys
partner_status_shown <- function(ps, shown) {
  if (is.null(ps) || !nrow(ps) || !all(c("of", "found_by", "status") %in% names(ps)))
    return(NULL)
  ps$of_key <- unname(PARTNER_ROLE_TO_OV[ps$of]); ps$by_key <- unname(PARTNER_ROLE_TO_OV[ps$found_by])
  ps <- ps[ps$of_key %in% shown & ps$by_key %in% shown, , drop = FALSE]
  ps$particle_id <- as.character(ps$particle_id); ps$partner_id <- as.character(ps$partner_id)
  if (nrow(ps)) ps else NULL
}

#' One colour class per particle over the shown partners (the best one: a
#' partner found below the cutoff wins over nothing found). Pipeline-matched
#' rows give no class.
#' @return data.frame(inst, particle_id, class) or NULL
overlay_partner_class <- function(ps, shown) {
  ps <- partner_status_shown(ps, shown)
  if (is.null(ps)) return(NULL)
  ps$class <- partner_status_class(ps$status)
  ps <- ps[!is.na(ps$class), , drop = FALSE]
  if (!nrow(ps)) return(NULL)
  ps$rank <- match(ps$class, names(PARTNER_STATUS_LABELS))
  ps <- ps[order(ps$of_key, ps$particle_id, ps$rank), , drop = FALSE]
  ps <- ps[!duplicated(paste(ps$of_key, ps$particle_id)), , drop = FALSE]
  data.frame(inst = ps$of_key, particle_id = ps$particle_id, class = ps$class,
             stringsAsFactors = FALSE)
}

# ---- Overlay detail table: what every instrument has at a spot --------------
# The overlay's hover and click pick only the particles it draws (the viewer
# filters apply). The detail table then looks at ALL particles of the other
# instruments, whatever their quality, size or the filters: for each, the
# pipeline's partner if there is one, else the nearest particle at that spot
# with a warning saying why it was not paired (below its quality cutoff,
# below the size limit, paired with another particle), else "nothing found".

# Overlay key -> run file role (pair stems in chance_pairs.csv / match files)
OV_TO_ROLE <- c(ftir_pe = "ftir_perkin", ftir_bruker = "ftir_bruker",
                raman = "raman", ldir = "ldir")

#' The area each instrument covered, as the pipeline used it for the detection
#' rates and partner status (07_diagnostics/coverage_areas.csv: its image in the
#' shared frame, else the hull of its particles).
#' @return Named list, run file role -> list(x, y, source); empty for a run
#'   written before the file existed
read_coverage_areas <- function(run_dir) {
  f <- file.path(run_dir %||% "", "07_diagnostics", "coverage_areas.csv")
  if (is.null(run_dir) || !file.exists(f)) return(list())
  d <- tryCatch(utils::read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || !nrow(d) || !all(c("instrument", "source", "x", "y") %in% names(d)))
    return(list())
  d <- d[order(d$instrument, d$vertex %||% seq_len(nrow(d))), , drop = FALSE]
  lapply(split(d, d$instrument), function(a) list(x = a$x, y = a$y, source = a$source[1]))
}

#' Settings of a run the spot lookup needs: the distance gate of every
#' instrument pair (07_diagnostics/chance_pairs.csv, else the configured
#' gate), the minimum size, the gate widening for large particles and the
#' area each instrument covered (read_coverage_areas()).
spot_settings <- function(run_dir) {
  cfg <- tryCatch(load_run_manifest(run_dir)$config_snapshot, error = function(e) NULL)
  num <- function(k, d) {
    v <- suppressWarnings(as.numeric(unlist(cfg[[k]])))
    if (length(v) && is.finite(v[1])) v[1] else d
  }
  ch_path <- file.path(run_dir %||% "", "07_diagnostics", "chance_pairs.csv")
  ch <- if (!is.null(run_dir) && file.exists(ch_path))
    tryCatch(utils::read.csv(ch_path, stringsAsFactors = FALSE), error = function(e) NULL)
  list(gates = if (!is.null(ch) && "gate_um" %in% names(ch)) stats::setNames(ch$gate_um, ch$pair),
       gate_default = num("match_dist_threshold_um", 50),
       min_size = num("min_particle_size_um", 20),
       adapt = num("match_adaptive_dist_factor", 0.15),
       areas = read_coverage_areas(run_dir))
}

#' The distance gate of an instrument pair (either order of the stem)
spot_gate <- function(settings, role_a, role_b) {
  g <- settings$gates
  for (st in c(paste0(role_a, "_", role_b), paste0(role_b, "_", role_a)))
    if (!is.null(g) && st %in% names(g) && is.finite(g[[st]])) return(as.numeric(g[[st]]))
  settings$gate_default
}

.in_hull <- function(x, y, hx, hy) {
  ok <- is.finite(hx) & is.finite(hy); hx <- hx[ok]; hy <- hy[ok]
  if (length(hx) < 3 || !is.finite(x) || !is.finite(y)) return(NA)
  h <- grDevices::chull(hx, hy); px <- hx[h]; py <- hy[h]
  n <- length(px); inside <- FALSE; j <- n
  for (i in seq_len(n)) {
    if (((py[i] > y) != (py[j] > y)) &&
        (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i] + 1e-300) + px[i]))
      inside <- !inside
    j <- i
  }
  inside
}

#' What one instrument has around a position, from all its particles.
#'
#' A particle counts as "at this spot" within the pipeline's gate for the
#' partner status and the detection rates (R/detection_rates.R): the pair's
#' distance gate, widened for a large anchor to match_adaptive_dist_factor
#' (0.15) x its major axis; an anchor without a major axis gets the gate.
#'
#' @param x,y,len Anchor position (overlay frame) and major axis (um; NA = none)
#' @param other Full particle table of the other instrument (x, y,
#'   particle_id, feret_max, major_um, quality, material, passes_cutoff)
#' @param gate Distance gate of the pair (um)
#' @param role Run file role of the other instrument: its area is taken from
#'   settings$areas (its image, as in the pipeline); without one, from the
#'   hull of its particles
#' @return list(found, id, material, quality, feret, distance, radius,
#'   passes_quality, passes_size, n_within, p_chance, inside_area, area_source)
spot_lookup <- function(x, y, len, other, gate, settings, role = NULL) {
  out <- list(found = FALSE, radius = gate, n_within = 0L, p_chance = NA_real_,
              inside_area = NA, area_source = NA_character_)
  if (is.null(other) || !nrow(other) || !is.finite(x) || !is.finite(y)) return(out)
  ox <- other$x; oy <- other$y
  ok <- is.finite(ox) & is.finite(oy)
  if (!any(ok)) return(out)
  L <- if (length(len) && is.finite(len)) len else 0
  out$radius <- max(gate, settings$adapt * L)
  d <- sqrt((ox - x)^2 + (oy - y)^2)
  within <- ok & d <= out$radius
  area <- if (!is.null(role)) settings$areas[[role]]
  if (!is.null(area)) {
    out$inside_area <- .in_hull(x, y, area$x, area$y)      # a convex polygon: its own hull
    out$area_source <- area$source
  } else {
    out$inside_area <- .in_hull(x, y, ox, oy)
    out$area_source <- "hull"
  }
  # Chance of an unrelated particle of this instrument within the radius: the
  # pipeline's own estimate (its density over the hull of all its particles),
  # as in partner_status.csv
  out$p_chance <- chance_partner_rate(ox, oy, out$radius)$p
  if (!any(within)) return(out)
  i <- which(within)[which.min(d[within])]
  q <- suppressWarnings(as.numeric(other$quality[i]))
  fer <- suppressWarnings(as.numeric(other$feret_max[i]))
  c(out[c("radius", "p_chance", "inside_area")],
    list(found = TRUE, id = as.character(other$particle_id[i]),
         material = as.character(other$material[i]), quality = q, feret = fer,
         distance = d[i], n_within = sum(within),
         passes_quality = if ("passes_cutoff" %in% names(other)) !isFALSE(other$passes_cutoff[i]) else NA,
         passes_size = !is.finite(fer) || fer >= settings$min_size))
}

#' The detail table's entries for every instrument: the shown particles, their
#' pipeline partners, and for the rest what spot_lookup() finds.
#'
#' @param ids named list, overlay key -> particle id (the particles the hover
#'   or click picked)
#' @param full named list, overlay key -> full particle table (all particles)
#' @param pairs run_pair_matches() of the run
#' @param settings spot_settings() of the run
#' @return named list per overlay key: list(id, kind = "shown" / "partner" /
#'   "spot" / "none" / "absent", lookup (spot_lookup() result), from (key))
spot_partners <- function(ids, full, pairs, settings) {
  keys <- names(OV_TO_ROLE)
  out <- list()
  for (k in names(ids)) out[[k]] <- list(id = as.character(ids[[k]]), kind = "shown")
  # The pipeline's partners of the shown particles (one step)
  for (m in pairs) {
    if (!nrow(m)) next
    for (k in names(ids)) {
      role <- OV_TO_ROLE[[k]]; id <- as.character(ids[[k]])
      hit_a <- m$role_a == role & m$id_a == id
      hit_b <- m$role_b == role & m$id_b == id
      for (j in which(hit_a | hit_b)) {
        p_role <- if (hit_a[j]) m$role_b[j] else m$role_a[j]
        p_id   <- if (hit_a[j]) m$id_b[j] else m$id_a[j]
        pk <- names(OV_TO_ROLE)[OV_TO_ROLE == p_role]
        if (length(pk) && is.null(out[[pk]]))
          out[[pk]] <- list(id = p_id, kind = "partner", from = k)
      }
    }
  }
  # Everything else: what is at the spot, whatever its quality or size
  for (k in setdiff(keys, names(out))) {
    other <- full[[k]]
    if (is.null(other) || !nrow(other)) { out[[k]] <- list(kind = "absent"); next }
    best <- NULL
    for (a in names(ids)) {
      d <- full[[a]]
      r <- if (!is.null(d)) d[as.character(d$particle_id) == as.character(ids[[a]]), , drop = FALSE]
      if (is.null(r) || !nrow(r)) next
      # the major axis only, as the pipeline's gate (no Feret fallback)
      len <- suppressWarnings(as.numeric(r$major_um[1] %||% NA))
      lk <- spot_lookup(r$x[1], r$y[1], len, other,
                        spot_gate(settings, OV_TO_ROLE[[a]], OV_TO_ROLE[[k]]), settings,
                        role = OV_TO_ROLE[[k]])
      lk$from <- a
      if (is.null(best) || (isTRUE(lk$found) && (!isTRUE(best$found) || lk$distance < best$distance)))
        best <- lk
    }
    if (is.null(best)) { out[[k]] <- list(kind = "none"); next }
    # Paired with another particle by the pipeline?
    if (isTRUE(best$found)) {
      role <- OV_TO_ROLE[[k]]; from_role <- OV_TO_ROLE[[best$from]]
      for (m in pairs) {
        if (!nrow(m)) next
        j <- which((m$role_a == role & m$id_a == best$id & m$role_b == from_role) |
                   (m$role_b == role & m$id_b == best$id & m$role_a == from_role))
        if (length(j)) {
          best$paired_with <- if (m$role_a[j[1]] == role) m$id_b[j[1]] else m$id_a[j[1]]
          break
        }
      }
    }
    out[[k]] <- list(id = if (isTRUE(best$found)) best$id, kind = if (isTRUE(best$found)) "spot" else "none",
                     lookup = best, from = best$from)
  }
  out
}

#' The note under a column of the detail table.
#' @param e spot_partners() entry; @param q_name quality name ("HQI", "AAU", "")
#' @param own_row the particle's row in the full table (for a shown particle)
#' @param min_size the run's size limit
#' @return list(warn, text) or NULL
spot_note <- function(e, q_name = "", own_row = NULL, min_size = 20) {
  qn <- if (nzchar(q_name)) q_name else "quality"
  fmt <- function(v, dig = 1) format(round(v, dig))
  if (is.null(e) || identical(e$kind, "absent"))
    return(list(warn = FALSE, text = "Not measured in this run"))
  if (e$kind %in% c("shown", "partner")) {
    w <- character(0)
    if (!is.null(own_row) && nrow(own_row)) {
      if (isFALSE(own_row$passes_cutoff[1]))
        w <- c(w, paste0("\u26a0 Below the ", qn, " cutoff: not confidently identified"))
      f <- suppressWarnings(as.numeric(own_row$feret_max[1]))
      if (is.finite(f) && f < min_size)
        w <- c(w, paste0("\u26a0 Below the size limit (", fmt(f), " < ", fmt(min_size, 0), " \u00b5m)"))
    }
    if (identical(e$kind, "partner"))
      w <- c(w, "Paired by the pipeline")
    return(if (length(w)) list(warn = any(startsWith(w, "\u26a0")), text = paste(w, collapse = "; ")))
  }
  lk <- e$lookup
  chance <- if (is.finite(lk$p_chance %||% NA))
    sprintf("; %s%% chance of an unrelated particle this close", fmt(100 * lk$p_chance))
  else ""
  if (identical(e$kind, "none")) {
    if (isFALSE(lk$inside_area))
      return(list(warn = FALSE, text = if (identical(lk$area_source, "image"))
        "Outside the area this instrument scanned (its image)"
        else "Outside the area of this instrument's particles (no image of its scan)"))
    return(list(warn = TRUE, text = sprintf("Nothing found within %s \u00b5m (any quality, any size)",
                                            fmt(lk$radius, 0))))
  }
  why <- c(
    if (isFALSE(lk$passes_quality))
      paste0("below the ", qn, " cutoff: detected here but not confidently identified"),
    if (isFALSE(lk$passes_size))
      sprintf("below the size limit (%s < %s \u00b5m)", fmt(lk$feret), fmt(min_size, 0)),
    if (!is.null(lk$paired_with)) paste0("paired with ", lk$paired_with, " instead"))
  if (!length(why)) why <- "not paired by the pipeline (size ratio or distance)"
  list(warn = TRUE, text = paste0("\u26a0 Not matched: ", paste(why, collapse = "; "),
                                  sprintf(" (%s \u00b5m away", fmt(lk$distance)),
                                  if (lk$n_within > 1) sprintf(", %d particles within %s \u00b5m",
                                                               lk$n_within, fmt(lk$radius, 0)),
                                  chance, ")"))
}


# ---- Summary: alignment check and agreement between instruments --------------
# Read from a run folder only (not the viewer filters), so the Summary tab and
# the pipeline's report show the same numbers.
ROLE_LABELS <- c(ftir_perkin = "FTIR (PerkinElmer)", ftir_bruker = "FTIR (Bruker)",
                 raman = "Raman", ldir = "LDIR")
# Match files of a run: stem -> the two instrument roles
MATCH_FILE_ROLES <- list(
  ftir_perkin_raman = c("ftir_perkin", "raman"), ftir_bruker_raman = c("ftir_bruker", "raman"),
  ldir_raman = c("ldir", "raman"), ldir_ftir_perkin = c("ldir", "ftir_perkin"),
  ldir_ftir_bruker = c("ldir", "ftir_bruker"),
  ftir_bruker_ftir_perkin = c("ftir_bruker", "ftir_perkin"),
  ftir_bruker_ldir = c("ftir_bruker", "ldir"))
PARTNER_STATUS_ORDER <- c(
  matched = "Matched", partner_below_cutoff = "Partner below its cutoff",
  this_below_cutoff = "This particle below its cutoff", both_below_cutoff = "Both below cutoff",
  paired_elsewhere = "Partner paired elsewhere",
  partner_not_matchable = "Partner not matchable (size)", not_found = "Nothing found",
  outside_area = "Outside the partner's area")
PARTNER_STATUS_FILL <- c(matched = "#2E86C1", partner_below_cutoff = "#F0A202",
                         this_below_cutoff = "#F7CB6B", both_below_cutoff = "#FBE3A8",
                         paired_elsewhere = "#9B59B6", partner_not_matchable = "#16A085",
                         not_found = "#E74C3C",
                         outside_area = "#BDC3C7")

.role_label <- function(r) unname(ifelse(r %in% names(ROLE_LABELS), ROLE_LABELS[r], r))

# A role's column in a match file: <role>_<what>, else the classic ftir_<what>
.pair_col_name <- function(m, role, what) {
  for (pf in unique(c(role, if (startsWith(role, "ftir")) "ftir"))) {
    k <- paste0(pf, "_", what)
    if (k %in% names(m)) return(k)
  }
  NULL
}

#' The pairs of a run, one table per match file: role_a / id_a / material_a /
#' role_b / ... Only genuine LDIR-Raman pairs, and none through an alignment
#' the pipeline marked as not determined.
run_pair_matches <- function(run_dir) {
  if (is.null(run_dir)) return(list())
  ch_path <- file.path(run_dir, "07_diagnostics", "chance_pairs.csv")
  undet <- character(0)
  if (file.exists(ch_path)) {
    ch <- utils::read.csv(ch_path, stringsAsFactors = FALSE)
    if ("alignment_determined" %in% names(ch))
      undet <- ch$pair[isFALSE_vec(as.logical(ch$alignment_determined))]
  }
  out <- list()
  for (stem in names(MATCH_FILE_ROLES)) {
    f <- file.path(run_dir, "05_matches", paste0("matched_", stem, ".csv"))
    if (!file.exists(f) || stem %in% undet) next
    m <- utils::read.csv(f, stringsAsFactors = FALSE)
    if (identical(stem, "ldir_raman")) m <- ldir_genuine_pairs(m)
    r <- MATCH_FILE_ROLES[[stem]]
    ia <- .pair_col_name(m, r[1], "particle_id"); ib <- .pair_col_name(m, r[2], "particle_id")
    if (is.null(ia) || is.null(ib) || identical(ia, ib) || !nrow(m)) next
    col <- function(role, what) { k <- .pair_col_name(m, role, what); if (is.null(k)) NA else m[[k]] }
    out[[stem]] <- data.frame(role_a = r[1], id_a = as.character(m[[ia]]),
                              material_a = as.character(col(r[1], "material")),
                              role_b = r[2], id_b = as.character(m[[ib]]),
                              material_b = as.character(col(r[2], "material")),
                              stringsAsFactors = FALSE)
  }
  out
}
isFALSE_vec <- function(x) !is.na(x) & !x

#' Alignment check: how each instrument was put into the shared frame
#' (04_alignment/alignment_summary.csv), with the fitted positional error.
summary_alignment_table <- function(run_dir) {
  f <- file.path(run_dir %||% "", "04_alignment", "alignment_summary.csv")
  if (is.null(run_dir) || !file.exists(f)) return(data.frame())
  a <- utils::read.csv(f, stringsAsFactors = FALSE)
  ch_path <- file.path(run_dir, "07_diagnostics", "chance_pairs.csv")
  sig <- rep(NA_real_, nrow(a))
  if (file.exists(ch_path)) {
    ch <- utils::read.csv(ch_path, stringsAsFactors = FALSE)
    # The reference is recorded by its display name ("FTIR (PerkinElmer)");
    # the pair stem uses its file name ("ldir_ftir_perkin")
    ref_file <- names(ROLE_LABELS)[match(a$reference, ROLE_LABELS)]
    stem <- paste0(a$instrument, "_", ifelse(is.na(ref_file), tolower(a$reference), ref_file))
    sig <- ch$position_sigma_um[match(stem, ch$pair)]
  }
  method <- c(landmark = "Landmarks (largest particles)", landmark_ransac = "Landmarks + RANSAC",
              ransac = "RANSAC (point pattern)", global_register = "Global registration",
              "spot_vote+image_spots" = "Spots of its own image")
  out <- data.frame(
    Instrument = .role_label(a$instrument), onto = a$reference,
    Method = unname(ifelse(a$method %in% names(method), method[a$method], a$method)),
    Scale = sprintf("%.3f", a$scale), rot = sprintf("%.1f", a$rotation_deg),
    Mirrored = ifelse(a$reflected %in% TRUE, "yes", "no"),
    res = ifelse(is.na(a$icp_rms_um), "\u2013", sprintf("%.1f", a$icp_rms_um)),
    sig = ifelse(is.na(sig), "\u2013", sprintf("%.1f", sig)),
    p = ifelse(is.na(a$pose_p), "\u2013", format(signif(a$pose_p, 2))),
    # The pipeline's own decision (determined), not a second threshold on p
    Verdict = ifelse(a$determined %in% FALSE, "NOT DETERMINED",
                     ifelse(a$determined %in% TRUE, "fixed by the data", "check")),
    stringsAsFactors = FALSE)
  names(out) <- c("Instrument", "Aligned onto", "Method", "Scale", "Rotation (\u00b0)", "Mirrored",
                  "Residual (\u00b5m)", "Positional error \u03c3 (\u00b5m)", "Pose by chance (p)",
                  "Verdict")
  out
}

#' Pair matrix: of the particles of one instrument (rows, passing its cutoff,
#' inside the other's area), the share the other (columns) identified /
#' detected, from 07_diagnostics/detection_rates.csv (all sizes).
#' @param group "all" or "plastics"
#' @return list(identified, detected): matrices of display strings and
#'   matrices of the rates (for shading), dimnames = instrument labels
summary_pair_matrix <- function(run_dir, group = "all") {
  f <- file.path(run_dir %||% "", "07_diagnostics", "detection_rates.csv")
  if (is.null(run_dir) || !file.exists(f)) return(NULL)
  d <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  d <- d[d$size_class == "all sizes" & d$group == group, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  roles <- intersect(names(ROLE_LABELS), unique(c(d$of, d$found_by)))
  lab <- .role_label(roles)
  mk <- function() matrix(NA, length(roles), length(roles), dimnames = list(lab, lab))
  idt <- mk(); det <- mk(); idv <- mk(); dev <- mk(); n <- mk()
  for (i in seq_len(nrow(d))) {
    r <- match(d$of[i], roles); c <- match(d$found_by[i], roles)
    idv[r, c] <- d$rate_pct[i]; dev[r, c] <- d$detected_pct[i]; n[r, c] <- d$n_base[i]
    idt[r, c] <- sprintf("%.0f%% (%.0f\u2013%.0f)", d$rate_pct[i], d$ci_low_pct[i], d$ci_high_pct[i])
    det[r, c] <- sprintf("%.0f%% (%.0f\u2013%.0f)", d$detected_pct[i], d$det_ci_low_pct[i],
                         d$det_ci_high_pct[i])
  }
  list(identified = idt, detected = det, identified_pct = idv, detected_pct = dev, n = n)
}

#' Why particles are not matched: partner_status.csv counted per instrument
#' and partner (long table: of, found_by, status, n, pct).
summary_partner_status_counts <- function(run_dir, passing_only = FALSE) {
  f <- file.path(run_dir %||% "", "05_matches", "partner_status.csv")
  if (is.null(run_dir) || !file.exists(f)) return(data.frame())
  ps <- utils::read.csv(f, stringsAsFactors = FALSE)
  if (passing_only && "passes" %in% names(ps)) ps <- ps[ps$passes %in% TRUE, , drop = FALSE]
  if (!nrow(ps)) return(data.frame())
  tb <- stats::aggregate(list(n = rep(1L, nrow(ps))), ps[c("of", "found_by", "status")], sum)
  tot <- stats::aggregate(list(total = tb$n), tb[c("of", "found_by")], sum)
  tb <- merge(tb, tot)
  tb$pct <- 100 * tb$n / tb$total
  tb$status <- factor(tb$status, levels = names(PARTNER_STATUS_ORDER))
  tb$pair <- paste0(.role_label(tb$of), " | partner: ", .role_label(tb$found_by))
  tb[order(tb$of, tb$found_by, tb$status), , drop = FALSE]
}

#' Stacked bars: for each instrument and partner, what the partner has at the
#' instrument's particles
plot_partner_status <- function(tb) {
  if (is.null(tb) || !nrow(tb)) return(NULL)
  tb$status <- droplevels(tb$status)
  tb$pair <- factor(tb$pair, levels = rev(unique(tb$pair)))
  ggplot(tb, aes(x = pct, y = pair, fill = status)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
    geom_text(aes(label = ifelse(pct >= 6, n, "")), position = position_stack(vjust = 0.5),
              size = 3.2, colour = "black") +
    scale_fill_manual(values = PARTNER_STATUS_FILL, labels = PARTNER_STATUS_ORDER,
                      name = "What the partner has there", drop = TRUE) +
    scale_x_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
    labs(x = "Share of the instrument's particles (labels: counts)", y = NULL) +
    theme_minimal(base_size = 12) + theme(legend.position = "bottom") +
    guides(fill = guide_legend(nrow = 3))
}

#' Particle groups: every particle above its quality cutoff and the minimum
#' size, linked through the run's pairs (any instrument pair); one row per
#' combination of instruments with its count.
#' @param synthetic_only Keep groups with a synthetic polymer in any member
#' @return data.frame(combo, n_inst, n) sorted by n, or an empty frame
summary_particle_groups <- function(run_dir, synthetic_only = FALSE, by_family = FALSE) {
  if (is.null(run_dir)) return(data.frame())
  cfg <- tryCatch(load_run_manifest(run_dir)$config_snapshot, error = function(e) NULL)
  cut <- quality_cutoffs(cfg)
  min_size <- suppressWarnings(as.numeric(unlist(cfg$min_particle_size_um)))
  min_size <- if (length(min_size) && is.finite(min_size[1])) min_size[1] else 20
  nodes <- list()
  for (r in names(ROLE_LABELS)) {
    f <- file.path(run_dir, "04_alignment", paste0("aligned_", r, ".csv"))
    if (!file.exists(f)) next
    a <- utils::read.csv(f, stringsAsFactors = FALSE)
    c0 <- cut[[if (r == "ftir_perkin") "ftir" else r]] %||% 0
    q <- suppressWarnings(as.numeric(a$quality))
    ok <- (c0 <= 0 | all(is.na(q)) | (!is.na(q) & q >= c0)) &
      !is.na(a$feret_max_um) & a$feret_max_um >= min_size
    if (any(ok)) nodes[[r]] <- data.frame(inst = r, id = as.character(a$particle_id[ok]),
                                          material = as.character(a$material[ok]),
                                          stringsAsFactors = FALSE)
  }
  if (!length(nodes)) return(data.frame())
  nodes <- do.call(rbind, nodes)
  pm <- run_pair_matches(run_dir)
  legs <- lapply(pm, function(m) list(
    df = m, a = list(inst = m$role_a[1], id = "id_a", x = "none", y = "none"),
    b = list(inst = m$role_b[1], id = "id_b", x = "none", y = "none")))
  grp <- if (length(legs)) link_groups(legs) else NULL
  key <- paste(nodes$inst, nodes$id)
  nodes$group <- if (is.null(grp)) NA_integer_ else grp$group[match(key, paste(grp$inst, grp$id))]
  # Pairs can hold particles the filter above drops (below the size): they
  # still link their group, so add them as members
  if (!is.null(grp)) {
    extra <- grp[!paste(grp$inst, grp$id) %in% key, c("inst", "id", "group")]
    if (nrow(extra)) {
      mats <- unlist(lapply(pm, function(m) stats::setNames(c(m$material_a, m$material_b),
                                                            c(paste(m$role_a, m$id_a), paste(m$role_b, m$id_b)))))
      nodes <- rbind(nodes, data.frame(inst = extra$inst, id = extra$id,
                                       material = unname(mats[paste(extra$inst, extra$id)]),
                                       group = extra$group, stringsAsFactors = FALSE))
    }
  }
  na <- is.na(nodes$group)
  nodes$group[na] <- max(c(0L, nodes$group), na.rm = TRUE) + seq_len(sum(na))
  if (synthetic_only) {
    syn <- classify_category_vec(classify_family_vec(nodes$material)) == "Synthetic"
    keep_g <- unique(nodes$group[syn %in% TRUE])
    nodes <- nodes[nodes$group %in% keep_g, , drop = FALSE]
    if (!nrow(nodes)) return(data.frame())
  }
  ord <- names(ROLE_LABELS)
  combo <- tapply(nodes$inst, nodes$group, function(v) {
    v <- ord[ord %in% v]; paste(.role_label(v), collapse = " + ")
  })
  n_inst <- tapply(nodes$inst, nodes$group, function(v) length(unique(v)))
  out <- as.data.frame(table(combo = unname(combo)), stringsAsFactors = FALSE)
  names(out)[2] <- "n"
  out$n_inst <- as.integer(n_inst[match(out$combo, combo)])
  out <- out[order(-out$n_inst, -out$n), c("combo", "n_inst", "n"), drop = FALSE]
  if (!by_family) return(out)
  # The group's polymer family: the most common known family of its members
  fam <- classify_family_vec(nodes$material)
  fam[is.na(fam) | tolower(fam) %in% c("unknown", "")] <- NA
  gfam <- tapply(fam, nodes$group, function(f) {
    f <- f[!is.na(f)]; if (!length(f)) "unknown" else names(sort(table(f), decreasing = TRUE))[1]
  })
  long <- as.data.frame(table(combo = unname(combo), family = unname(gfam[names(combo)])),
                        stringsAsFactors = FALSE)
  names(long)[3] <- "n"
  long <- long[long$n > 0, , drop = FALSE]
  long$n_inst <- out$n_inst[match(long$combo, out$combo)]
  long$combo <- factor(long$combo, levels = out$combo)
  long[order(long$combo, -long$n), c("combo", "n_inst", "family", "n"), drop = FALSE]
}

#' Bar chart of the particle groups (combinations of instruments that found
#' the same particle), coloured by the number of instruments
plot_particle_groups <- function(g) {
  if (is.null(g) || !nrow(g)) return(NULL)
  g$combo <- factor(g$combo, levels = rev(g$combo))
  g$k <- factor(paste(g$n_inst, ifelse(g$n_inst == 1, "instrument", "instruments")))
  ggplot(g, aes(x = n, y = combo, fill = k)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = n), hjust = -0.2, size = 3.5) +
    scale_fill_manual(values = c("1 instrument" = "#BDC3C7", "2 instruments" = "#85C1E9",
                                 "3 instruments" = "#2E86C1", "4 instruments" = "#1B4F72"),
                      name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = "Particles", y = NULL) +
    theme_minimal(base_size = 12) + theme(legend.position = "bottom")
}

#' Material concordance of one pair: material family of the first instrument
#' (rows) against the second (columns), over the run's pairs of that pair.
#' @return table (matrix) of counts, NULL when the pair has no pairs
summary_concordance <- function(run_dir, stem) {
  m <- run_pair_matches(run_dir)[[stem]]
  if (is.null(m) || !nrow(m)) return(NULL)
  fa <- classify_family_vec(m$material_a); fb <- classify_family_vec(m$material_b)
  fa[is.na(fa)] <- "unknown"; fb[is.na(fb)] <- "unknown"
  tb <- table(fa, fb)
  names(dimnames(tb)) <- .role_label(c(m$role_a[1], m$role_b[1]))
  tb
}

#' The pairs a run has for the concordance selector: stem -> label
summary_concordance_choices <- function(run_dir) {
  pm <- run_pair_matches(run_dir)
  if (!length(pm)) return(character(0))
  stats::setNames(names(pm), vapply(pm, function(m)
    paste(.role_label(m$role_a[1]), "vs", .role_label(m$role_b[1])), ""))
}

#' Report pages for the alignment check and the agreement between the
#' instruments (whole run). main: alignment, pair matrices, matching quality,
#' why unmatched, particle groups; appendix: one material-concordance table
#' per instrument pair.
# PDF tables: plain ASCII (the PDF device may lack the glyphs for mu, degree,
# sigma and dashes, as the other report tables already assume)
.report_ascii <- function(x) {
  from <- c("\u2013", "\u2014", "\u00b5", "(\u00b0)", "\u00b0", "\u03c3", "\u2192", "\u2193", "\u2265")
  to   <- c("-", "-", "u", "(deg)", " deg", "sigma", "->", "", ">=")
  for (i in seq_along(from)) x <- gsub(from[i], to[i], x, fixed = TRUE)
  x
}
.report_ascii_df <- function(df) {
  names(df) <- .report_ascii(names(df))
  df[] <- lapply(df, function(v) if (is.character(v)) .report_ascii(v) else v)
  df
}

#' Size agreement of a run (07_diagnostics/size_agreement.csv, written by
#' R/size_agreement.R); empty when the run has none.
read_size_agreement <- function(run_dir) {
  f <- file.path(run_dir %||% "", "07_diagnostics", "size_agreement.csv")
  if (is.null(run_dir) || !file.exists(f)) return(data.frame())
  utils::read.csv(f, stringsAsFactors = FALSE)
}

#' Report pages for the size agreement: a table per pair and metric (all
#' sizes), Feret max by size class, and one Bland-Altman plot per pair.
#' @param tbl_page Table page builder of report_agreement_pages()
#' The size agreement of a run as a display table: one row per pair (and
#' size class with classes = TRUE) for one metric
#' @param sa read_size_agreement() result
#' @param metric "feret_max" or "ce_diameter"
size_agreement_table <- function(sa, metric = "feret_max", classes = FALSE) {
  if (is.null(sa) || !nrow(sa)) return(data.frame())
  k <- sa$metric == metric & (if (classes) sa$size_class != "all sizes" else sa$size_class == "all sizes")
  if (!any(k)) return(data.frame())
  d <- sa[k, , drop = FALSE]
  f2 <- function(x) ifelse(is.finite(x), sprintf("%.2f", x), "-")
  out <- data.frame(
    Pair = paste(.role_label(d$instrument_a), "/", .role_label(d$instrument_b)), n = d$n,
    `GMR (95% CI)` = ifelse(is.finite(d$gmr), sprintf("%s (%s-%s)", f2(d$gmr),
                            f2(d$gmr_ci_low), f2(d$gmr_ci_high)), "-"),
    `95% LoA (ratio)` = ifelse(is.finite(d$gmr), sprintf("%s-%s", f2(d$loa_low_ratio),
                               f2(d$loa_high_ratio)), "-"),
    `Prop. bias slope (95% CI; p)` = ifelse(is.finite(d$prop_slope),
      sprintf("%s (%s to %s; %s)", f2(d$prop_slope), f2(d$prop_slope_ci_low),
              f2(d$prop_slope_ci_high), format.pval(d$prop_slope_p, digits = 2)), "-"),
    `CCC log (95% CI)` = ifelse(is.finite(d$ccc_log), sprintf("%s (%s to %s)", f2(d$ccc_log),
                                f2(d$ccc_ci_low), f2(d$ccc_ci_high)), "-"),
    check.names = FALSE, stringsAsFactors = FALSE)
  if (classes) out <- cbind(out[1], `Size class (um)` = d$size_class, out[-1])
  out
}

#' Bland-Altman plot (Feret max) of one pair of a run, from its match file
size_agreement_pair_plot <- function(run_dir, sa, stem) {
  f <- file.path(run_dir %||% "", "05_matches", paste0("matched_", stem, ".csv"))
  st <- sa[sa$pair == stem & sa$metric == "feret_max" & sa$size_class == "all sizes", , drop = FALSE]
  if (is.null(run_dir) || !file.exists(f) || !nrow(st)) return(NULL)
  tryCatch(plot_size_agreement(
    size_pairs_from_matched(utils::read.csv(f, stringsAsFactors = FALSE)), st,
    .role_label(c(st$instrument_a[1], st$instrument_b[1]))), error = function(e) NULL)
}

report_size_agreement_pages <- function(run_dir, tbl_page) {
  sa <- read_size_agreement(run_dir)
  if (!nrow(sa)) return(list())
  f2 <- function(x) ifelse(is.finite(x), sprintf("%.2f", x), "-")
  pair_lab <- paste(.role_label(sa$instrument_a), "/", .role_label(sa$instrument_b))
  fmt <- function(d, lab) data.frame(
    Pair = lab, n = d$n,
    `GMR (95% CI)` = ifelse(is.finite(d$gmr), sprintf("%s (%s-%s)", f2(d$gmr),
                            f2(d$gmr_ci_low), f2(d$gmr_ci_high)), "-"),
    `95% LoA (ratio)` = ifelse(is.finite(d$gmr), sprintf("%s-%s", f2(d$loa_low_ratio),
                               f2(d$loa_high_ratio)), "-"),
    `Prop. bias slope (95% CI; p)` = ifelse(is.finite(d$prop_slope),
      sprintf("%s (%s to %s; %s)", f2(d$prop_slope), f2(d$prop_slope_ci_low),
              f2(d$prop_slope_ci_high), format.pval(d$prop_slope_p, digits = 2)), "-"),
    `CCC log (95% CI)` = ifelse(is.finite(d$ccc_log), sprintf("%s (%s to %s)", f2(d$ccc_log),
                                f2(d$ccc_ci_low), f2(d$ccc_ci_high)), "-"),
    check.names = FALSE, stringsAsFactors = FALSE)
  lim <- sa$max_size_ratio[1]
  cap <- paste0(
    "Primary pairs only. Bland-Altman on log(size first / size second): geometric mean ",
    "ratio (GMR) with 95% CI, 95% limits of agreement back-transformed to ratios; ",
    "proportional bias: slope of the log ratio on the mean of the log sizes; Lin's ",
    "concordance correlation coefficient on log sizes (bootstrap 95% CI). ",
    if (is.finite(lim)) sprintf(paste0("Pairs whose Feret max differ by more than a factor ",
                                       "%g are not matched, so the limits of agreement are ",
                                       "truncated by that limit."), lim) else "")
  pages <- list()
  for (metric in c("feret_max", "ce_diameter")) {
    k <- sa$metric == metric & sa$size_class == "all sizes"
    if (!any(k)) next
    pages <- c(pages, list(tbl_page(fmt(sa[k, ], pair_lab[k]),
      sprintf("Size Agreement - %s", if (metric == "feret_max") "Feret Max"
              else "Circle-Equivalent Diameter"), cap)))
  }
  k <- sa$metric == "feret_max" & sa$size_class != "all sizes"
  if (any(k)) {
    d <- fmt(sa[k, ], pair_lab[k])
    d <- cbind(d[1], `Size class (um)` = sa$size_class[k], d[-1])
    pages <- c(pages, list(tbl_page(d, "Size Agreement - Feret Max by Size Class",
      paste0("As above, per size class of the geometric mean of the pair's two Feret max. ",
             "Statistics need at least 3 pairs."))))
  }
  for (stem in unique(sa$pair)) {
    f <- file.path(run_dir, "05_matches", paste0("matched_", stem, ".csv"))
    if (!file.exists(f)) next
    st <- sa[sa$pair == stem & sa$metric == "feret_max" & sa$size_class == "all sizes", ,
             drop = FALSE]
    g <- tryCatch(plot_size_agreement(
      size_pairs_from_matched(utils::read.csv(f, stringsAsFactors = FALSE)), st,
      .role_label(c(st$instrument_a[1], st$instrument_b[1]))), error = function(e) NULL)
    if (is.null(g)) next
    g$labels$title <- g$labels$subtitle   # report_figure_page() shows it as the subtitle
    pages <- c(pages, list(report_figure_page(g,
      sprintf("Size Agreement - %s vs %s", .role_label(st$instrument_a[1]),
              .role_label(st$instrument_b[1])), caption = g$labels$caption)))
  }
  pages
}

report_agreement_pages <- function(run_dir) {
  main <- list(); appendix <- list()
  .tbl_page <- function(df, title, caption = NULL)
    report_table_page(.report_ascii_df(df), .report_ascii(title), caption)
  if (is.null(run_dir)) return(list(main = main, appendix = appendix))
  ov <- alignment_overview(run_dir)
  if (nrow(ov)) {
    ovt <- data.frame(Instrument = ov$instrument, `Aligned onto` = ov$reference,
                      Verdict = c(ok = "fixed by the data", check = "check",
                                  `not determined` = "NOT DETERMINED")[ov$verdict],
                      Orientation = ov$orientation,
                      Scale = sprintf("%.3f%s", ov$scale, ifelse(ov$scale_ok, "", " (outside 0.97-1.03)")),
                      check.names = FALSE, stringsAsFactors = FALSE)
    main <- c(main, list(.tbl_page(ovt, "Alignment Check - Overview",
      "Verdict, orientation (nearest quarter turn and the deviation from it) and scale of each instrument's alignment.")))
    th <- tryCatch(plot_alignment_thumbnails(run_dir), error = function(e) NULL)
    if (!is.null(th)) main <- c(main, list(report_full_figure_page(th, "Alignment Check - Particles",
      "Each instrument's particles (its colour) over the reference instrument's (grey rings) in the shared frame.")))
  }
  al <- summary_alignment_table(run_dir)
  if (nrow(al)) main <- c(main, list(.tbl_page(al, "Alignment Check",
    paste0("How each instrument was put into the shared frame. Residual: distance left ",
           "after the fit; positional error sigma: spread of true partners (99% within ",
           "3 sigma); pose by chance: probability that a random arrangement gives as many ",
           "anchor pairs, corrected for the poses searched. A pose NOT DETERMINED makes ",
           "that instrument's pairs meaningless."))))
  for (g in c("all", "plastics")) {
    pm <- summary_pair_matrix(run_dir, g)
    if (is.null(pm)) next
    for (meas in c("identified", "detected")) {
      m <- pm[[meas]]; m[is.na(m)] <- "\u2014"
      df <- data.frame(`Particles of / found by` = rownames(m), m, check.names = FALSE,
                       stringsAsFactors = FALSE)
      main <- c(main, list(.tbl_page(df,
        sprintf("Pair Matrix \u2014 %s (%s)", if (meas == "identified") "Identified" else "Detected",
                if (g == "all") "all particles" else "plastics"),
        paste0("Row instrument's particles (above its quality cutoff, inside the area the ",
               "column instrument covered): the share the column instrument ",
               if (meas == "identified") "paired with a particle above its own cutoff"
               else "has within the distance gate, whatever the quality",
               ". 95% interval in brackets."))))
    }
  }
  mt <- tryCatch(report_matching_table(run_dir), error = function(e) data.frame())
  if (nrow(mt) > 0)
    main <- c(main, list(.tbl_page(
      mt, "Matching Quality per Instrument Pair",
      paste0("Pairs found within the distance gate (particles passing their quality ",
             "cutoff only). By chance: pairs a random arrangement of the particles would ",
             "also give, from the reference density within the gate, and their share of ",
             "the pairs; above ~20% the pairs cannot be told from chance. Sigma: positional ",
             "error fitted to the nearest-neighbour distances (true pairs lie within ~3 sigma). ",
             "Dist.: pair distance (um). Family agreement: over the scored, resolved pairs, ",
             "with the 95% interval; then over the pairs very likely true (p_true); 'not ",
             "determined' when too few anchors fixed the alignment (pairs not scored)."))))
  main <- c(main, report_size_agreement_pages(run_dir, .tbl_page))
  ps <- plot_partner_status(summary_partner_status_counts(run_dir, passing_only = TRUE))
  if (!is.null(ps)) main <- c(main, list(report_full_figure_page(ps, "Why Particles Are Not Matched",
    paste0("For each instrument's particles above its quality cutoff: what the partner ",
           "instrument has at the same place, whatever the quality (05_matches/partner_status.csv)."))))
  gp <- plot_particle_groups(summary_particle_groups(run_dir, by_family = TRUE))
  if (!is.null(gp)) main <- c(main, list(report_full_figure_page(gp, "Particle Groups",
    paste0("Particles above their quality cutoff linked through the pairs of any two ",
           "instruments, counted by the instruments that found them. One instrument alone: ",
           "found by it and matched by none of the others."))))
  co <- summary_concordance_overview(run_dir)
  if (nrow(co)) main <- c(main, list(.tbl_page(co, "Material Concordance",
    "Per instrument pair: pairs, share where both instruments assigned the same polymer family, and the most common disagreement (first instrument's family -> second's). Full tables in the appendix.")))
  for (stem in summary_concordance_choices(run_dir)) {
    tb <- summary_concordance(run_dir, stem)
    if (is.null(tb)) next
    dn <- names(dimnames(tb))
    df <- as.data.frame.matrix(tb)
    df <- data.frame(x = rownames(df), df, check.names = FALSE, stringsAsFactors = FALSE)
    names(df)[1] <- paste(dn[1], "/", dn[2])
    agree <- sum(diag(tb[intersect(rownames(tb), colnames(tb)), intersect(rownames(tb), colnames(tb)), drop = FALSE]))
    appendix <- c(appendix, list(.tbl_page(df,
      paste0("Appendix: Material Concordance \u2014 ", dn[1], " vs ", dn[2]),
      sprintf("Material family of %s (rows) against %s (columns) over their %d pairs; same family: %d (%.0f%%).",
              dn[1], dn[2], sum(tb), agree, 100 * agree / max(1, sum(tb))))))
  }
  list(main = main, appendix = appendix)
}


# ---- Run Info: supporting files ----------------------------------------------
# Side files the pipeline looks for next to each instrument's data, and what
# it does with them. The run records the ones it used in
# 00_manifest/supporting_files.csv (note_supporting_file()).
SUPPORTING_FILES <- data.frame(
  kind = c("ftir_segments", "ftir_image_placement", "ftir_bruker_image_placement",
           "ftir_bruker_opus", "raman_placement", "ldir_analyzed_image", "ldir_sam"),
  instrument = c("ftir", "ftir", "ftir_bruker", "ftir_bruker", "raman", "ldir", "ldir"),
  label = c("Scan segments", "Image placement", "Image placement", "OPUS values (.txt)",
            "Image placement (WITec)",
            "Analyzed image", "Project file (.sam)"),
  expected = c(
    "All segments of one scan: <name>_M1.csv ... _Mn.csv with <name>_M1.bmp ... _Mn.bmp, in one folder",
    "<image name>.txt next to the FTIR image (written by tools/stitch_ftir_segments.R)",
    "<image name>.txt next to the Bruker image (written by the stitching tool)",
    "<Lumos image name>.txt with the scan's OPUS values (template inst/templates/opus_placement.txt)",
    "<image name>.txt next to the Raman image (the WITec export; a _small / _resized suffix is ignored)",
    "<LDIR image name>_analyzed.png next to the LDIR image (Clarity export with coloured particles)",
    "The Clarity project file next to the LDIR table (the only .sam there, or config$ldir_sam_path)"),
  used_for = c(
    "Stitched into one table and one image before the run",
    "Places the FTIR image exactly (width, height, centre in um); without it the image is registered on its particles",
    "Places the Bruker image exactly; without it the image is registered on its particles",
    "Places the Lumos image exactly from the OPUS report (the export writes no placement); without it the image is registered on its particles, which often fails for the Lumos",
    "Places the Raman image exactly (width, height, top-left corner in um); without it the placement is estimated",
    "Without a .sam: the LDIR rows are joined to the particles of this image (with a .sam it is not needed)",
    "LDIR positions: each row placed at its own outline (particle ID), pixel size from the file; also the outlines drawn in the viewer"),
  stringsAsFactors = FALSE)

#' Supporting files of a run: every kind for the run's instruments, with the
#' file the run used (or NA)
#' @param run_dir Run folder
#' @param instruments Manifest input names of the run (ftir, ftir_bruker, raman, ldir)
supporting_files_table <- function(run_dir, instruments) {
  sf <- SUPPORTING_FILES[SUPPORTING_FILES$instrument %in% instruments, , drop = FALSE]
  if (!nrow(sf)) return(sf)
  f <- file.path(run_dir %||% "", "00_manifest", "supporting_files.csv")
  used <- if (!is.null(run_dir) && file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else NULL
  sf$file <- if (is.null(used)) NA_character_ else used$file[match(sf$kind, used$kind)]
  # The OPUS values in the config place the Bruker image without a file:
  # images.json records that placement as "metadata"
  ij <- file.path(run_dir %||% "", "00_manifest", "images.json")
  if (!is.null(run_dir) && file.exists(ij) && requireNamespace("jsonlite", quietly = TRUE)) {
    im <- tryCatch(jsonlite::fromJSON(ij, simplifyVector = FALSE), error = function(e) NULL)
    i <- which(sf$kind == "ftir_bruker_image_placement")
    from_file <- any(!is.na(sf$file[sf$kind == "ftir_bruker_opus"]))
    if (length(i) && is.na(sf$file[i]) && !from_file && identical(im$ftir_bruker$provenance, "metadata"))
      sf$file[i] <- "OPUS values in the config"
  }
  sf
}


# ---- Summary: alignment overview, sizes, groups, concordance -----------------
ROLE_OV_KEY <- c(ftir_perkin = "ftir_pe", ftir_bruker = "ftir_bruker", raman = "raman", ldir = "ldir")
.role_colour <- function(r) unname(INSTRUMENT_COLOURS[ROLE_OV_KEY[r]])

#' An alignment rotation in words: the nearest quarter turn and the deviation
#' from it ("turned 180 deg, 1.3 deg off"); positive angles are counter-clockwise
orientation_label <- function(rot, reflected = FALSE) {
  if (!is.finite(rot)) return("\u2013")
  k <- round(rot / 90); dev <- rot - 90 * k
  base <- c("same orientation", "turned 90\u00b0 counter-clockwise", "turned 180\u00b0",
            "turned 90\u00b0 clockwise")[(k %% 4) + 1]
  paste0(base, if (isTRUE(reflected)) ", mirrored" else "", ", ", sprintf("%.1f", abs(dev)), "\u00b0 off")
}

#' Alignment check in brief: one row per aligned instrument with a verdict
#' (ok / check / not determined), the orientation in words and whether the
#' scale is within 0.97-1.03
alignment_overview <- function(run_dir) {
  f <- file.path(run_dir %||% "", "04_alignment", "alignment_summary.csv")
  if (is.null(run_dir) || !file.exists(f)) return(data.frame())
  a <- utils::read.csv(f, stringsAsFactors = FALSE)
  verdict <- ifelse(a$determined %in% FALSE, "not determined",
                    ifelse(!is.na(a$pose_p) & a$pose_p < 1e-3, "ok", "check"))
  data.frame(role = a$instrument, instrument = .role_label(a$instrument), reference = a$reference,
             verdict = verdict,
             orientation = vapply(seq_len(nrow(a)), function(i)
               orientation_label(a$rotation_deg[i], a$reflected[i] %in% TRUE), ""),
             scale = a$scale, scale_ok = is.finite(a$scale) & abs(a$scale - 1) <= 0.03,
             residual_um = a$icp_rms_um, n_matched = a$n_matched, stringsAsFactors = FALSE)
}

#' Small panels, one per aligned instrument: its particles (its colour) over
#' the reference instrument's (grey) in the shared frame, to check the
#' alignment by eye
plot_alignment_thumbnails <- function(run_dir, max_points = 4000) {
  ov <- alignment_overview(run_dir)
  if (!nrow(ov)) return(NULL)
  ref_role <- names(ROLE_LABELS)[match(ov$reference[1], ROLE_LABELS)]
  rd <- function(r) {
    f <- file.path(run_dir, "04_alignment", paste0("aligned_", r, ".csv"))
    if (!file.exists(f)) return(NULL)
    a <- utils::read.csv(f, stringsAsFactors = FALSE)
    a <- a[is.finite(a$x_aligned) & is.finite(a$y_aligned), c("x_aligned", "y_aligned"), drop = FALSE]
    if (nrow(a) > max_points) a <- a[sort(sample.int(nrow(a), max_points)), , drop = FALSE]
    a
  }
  ref <- rd(ref_role)
  if (is.null(ref)) return(NULL)
  panels <- list()
  for (i in seq_len(nrow(ov))) {
    d <- rd(ov$role[i])
    if (is.null(d) || !nrow(d)) next
    lab <- paste0(ov$instrument[i], " on ", ov$reference[i])
    panels[[length(panels) + 1]] <- rbind(
      data.frame(panel = lab, who = "reference", x = ref$x_aligned, y = ref$y_aligned),
      data.frame(panel = lab, who = ov$role[i], x = d$x_aligned, y = d$y_aligned))
  }
  if (!length(panels)) return(NULL)
  pd <- do.call(rbind, panels)
  pd$panel <- factor(pd$panel, levels = unique(pd$panel))
  cols <- c(reference = "grey70", stats::setNames(.role_colour(ov$role), ov$role))
  ggplot(pd, aes(x = x, y = y, colour = who)) +
    geom_point(data = pd[pd$who == "reference", ], shape = 1, size = 1.4) +
    geom_point(data = pd[pd$who != "reference", ], size = 0.9, alpha = 0.8) +
    scale_colour_manual(values = cols, guide = "none") +
    facet_wrap(~panel, nrow = 1) + coord_equal() +
    labs(x = NULL, y = NULL, subtitle = "Grey rings: the reference instrument's particles") +
    theme_minimal(base_size = 11) +
    theme(axis.text = element_blank(), panel.grid = element_blank(),
          panel.border = element_rect(colour = "grey80", fill = NA),
          strip.text = element_text(face = "bold"))
}

SIZE_DF_KEYS <- c(ftir = "ftir_pe", ftir_bruker = "ftir_bruker", raman = "raman", ldir = "ldir")

#' Size distributions of all instruments on one axis (density of Feret max,
#' log scale), each instrument's median as a dashed line
plot_size_overlay <- function(dfs) {
  parts <- lapply(names(SIZE_DF_KEYS), function(k) {
    d <- dfs[[k]]
    if (is.null(d) || !nrow(d) || !"feret_max" %in% names(d)) return(NULL)
    v <- d$feret_max[is.finite(d$feret_max) & d$feret_max > 0]
    if (length(v) < 2) return(NULL)
    data.frame(inst = SIZE_DF_KEYS[[k]], size = v)
  })
  pd <- do.call(rbind, parts)
  if (is.null(pd) || !nrow(pd)) return(NULL)
  lab <- c(ftir_pe = "FTIR (PerkinElmer)", ftir_bruker = "FTIR (Bruker)", raman = "Raman", ldir = "LDIR")
  lev <- intersect(names(lab), unique(pd$inst))
  pd$inst <- factor(pd$inst, levels = lev)
  med <- stats::aggregate(size ~ inst, pd, stats::median)
  ggplot(pd, aes(x = size, colour = inst)) +
    geom_density(linewidth = 1, adjust = 1, key_glyph = "path") +
    geom_vline(data = med, aes(xintercept = size, colour = inst), linetype = "dashed",
               show.legend = FALSE) +
    scale_x_log10(breaks = c(10, 20, 50, 100, 200, 500, 1000, 2000)) +
    scale_colour_manual(values = INSTRUMENT_COLOURS[lev], labels = lab[lev], name = NULL) +
    labs(x = "Feret max (\u00b5m, log scale)", y = "Density",
         subtitle = "Dashed: each instrument's median") +
    theme_minimal(base_size = 12) + theme(legend.position = "bottom")
}

#' Median size per instrument with its 95% interval (order statistics of the
#' binomial distribution) and the interquartile range
size_median_table <- function(dfs) {
  lab <- c(ftir = "FTIR (PerkinElmer)", ftir_bruker = "FTIR (Bruker)", raman = "Raman", ldir = "LDIR")
  rows <- lapply(names(lab), function(k) {
    d <- dfs[[k]]
    v <- if (!is.null(d) && "feret_max" %in% names(d)) sort(d$feret_max[is.finite(d$feret_max)]) else numeric(0)
    n <- length(v)
    if (n < 2) return(NULL)
    j <- max(1, floor(n / 2 - 1.96 * sqrt(n) / 2)); k2 <- min(n, ceiling(n / 2 + 1 + 1.96 * sqrt(n) / 2))
    out <- data.frame(Instrument = lab[[k]], n = n, median = round(stats::median(v), 1),
                      ci = paste0(sprintf("%.1f", v[j]), "\u2013", sprintf("%.1f", v[k2])),
                      iqr = paste0(sprintf("%.1f", stats::quantile(v, 0.25)), "\u2013",
                                   sprintf("%.1f", stats::quantile(v, 0.75))),
                      stringsAsFactors = FALSE)
    names(out) <- c("Instrument", "n", "Median (\u00b5m)", "95% interval", "IQR (\u00b5m)")
    out
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(data.frame())
  do.call(rbind, rows)
}

#' The pair matrix in one sentence, from its largest row: "Read across: of
#' Raman's 36 particles, LDIR identified 78% (62-88)."
pair_matrix_guide <- function(pm) {
  if (is.null(pm)) return(NULL)
  n <- apply(pm$n, 1, function(r) suppressWarnings(max(r, na.rm = TRUE)))
  i <- which.max(replace(n, !is.finite(n), -1))
  j <- which(!is.na(pm$identified[i, ]))[1]
  if (!length(j) || is.na(j)) return(NULL)
  sprintf("Read across: of %s's %d particles, %s identified %s and detected %s.",
          rownames(pm$identified)[i], as.integer(pm$n[i, j]), colnames(pm$identified)[j],
          pm$identified[i, j], pm$detected[i, j])
}

#' Particle groups as an UpSet-style chart: one bar per combination of
#' instruments (stacked by the group's polymer family when given), and under
#' the instrument names a dot matrix marking which instruments the
#' combination has
plot_particle_groups <- function(g, max_families = 8) {
  if (is.null(g) || !nrow(g)) return(NULL)
  g$combo <- as.character(g$combo)
  combos <- unique(g$combo)
  if (!"family" %in% names(g)) g$family <- "particles"
  ft <- sort(tapply(g$n, g$family, sum), decreasing = TRUE)
  keepf <- names(ft)[seq_len(min(max_families, length(ft)))]
  g$family <- ifelse(g$family %in% keepf, g$family, "other")
  g <- stats::aggregate(n ~ combo + family, g, sum)
  fams <- c(setdiff(names(sort(tapply(g$n, g$family, sum), decreasing = TRUE)), c("unknown", "other")),
            intersect(c("unknown", "other"), unique(g$family)))
  g$family <- factor(g$family, levels = rev(fams))
  g$y <- match(g$combo, rev(combos))
  tot <- tapply(g$n, g$combo, sum)
  insts <- names(ROLE_LABELS)[vapply(ROLE_LABELS, function(l) any(grepl(l, combos, fixed = TRUE)), logical(1))]
  short <- c(ftir_perkin = "PE", ftir_bruker = "Bruker", raman = "Raman", ldir = "LDIR")
  step <- max(tot) * 0.15
  xs <- -step * rev(seq_along(insts)) - step * 0.2
  dots <- do.call(rbind, lapply(seq_along(combos), function(i) {
    has <- vapply(insts, function(r) ROLE_LABELS[[r]] %in% strsplit(combos[i], " + ", fixed = TRUE)[[1]], logical(1))
    data.frame(x = xs, y = length(combos) - i + 1, has = has, inst = insts)
  }))
  segs <- do.call(rbind, lapply(split(dots[dots$has, ], dots$y[dots$has]), function(d)
    if (nrow(d) > 1) data.frame(x = min(d$x), xend = max(d$x), y = d$y[1]) else NULL))
  fill <- stats::setNames(family_colour(levels(g$family)), levels(g$family))
  fill[c("unknown", "other", "particles")] <- c("#BDC3C7", "#7F8C8D", "#2E86C1")
  fill <- fill[levels(g$family)]
  ggplot() +
    geom_col(data = g, aes(x = n, y = y, fill = family), orientation = "y", width = 0.7) +
    geom_text(data = data.frame(x = as.numeric(tot), y = match(names(tot), rev(combos))),
              aes(x = x, y = y, label = x), hjust = -0.25, size = 3.4) +
    { if (!is.null(segs) && nrow(segs)) geom_segment(data = segs, aes(x = x, xend = xend, y = y, yend = y),
                                                     colour = "grey30", linewidth = 0.8) } +
    geom_point(data = dots, aes(x = x, y = y), size = 3.2,
               colour = ifelse(dots$has, "grey15", "grey85")) +
    scale_fill_manual(values = fill, name = if (identical(levels(g$family), "particles")) NULL else "Polymer family",
                      breaks = rev(levels(g$family))) +
    scale_x_continuous(breaks = c(xs, pretty(c(0, max(tot)))[pretty(c(0, max(tot))) >= 0]),
                       labels = c(short[insts], pretty(c(0, max(tot)))[pretty(c(0, max(tot))) >= 0]),
                       expand = expansion(mult = c(0.02, 0.1))) +
    scale_y_continuous(breaks = NULL) +
    labs(x = "Instruments that found the particle (dots)  |  particles", y = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = if (identical(levels(g$family), "particles")) "none" else "right",
          panel.grid.major.y = element_blank())
}

#' Material concordance of every instrument pair in one line each: pairs,
#' share with the same family, and the most common disagreement
summary_concordance_overview <- function(run_dir) {
  ch <- summary_concordance_choices(run_dir)
  if (!length(ch)) return(data.frame())
  rows <- lapply(seq_along(ch), function(i) {
    tb <- summary_concordance(run_dir, ch[[i]])
    if (is.null(tb)) return(NULL)
    rn <- rownames(tb); cn <- colnames(tb)
    same <- outer(rn, cn, "==")
    agree <- sum(tb[same])
    off <- tb; off[same] <- 0
    dis <- if (sum(off) > 0) {
      w <- which(off == max(off), arr.ind = TRUE)[1, ]
      paste0(rn[w[1]], " \u2192 ", cn[w[2]], " (", as.integer(off[w[1], w[2]]), ")")
    } else "none"
    data.frame(Pair = names(ch)[i], Pairs = sum(tb),
               `Same family` = sprintf("%d (%.0f%%)", agree, 100 * agree / max(1, sum(tb))),
               `Most common disagreement` = dis, check.names = FALSE, stringsAsFactors = FALSE)
  })
  do.call(rbind, Filter(Negate(is.null), rows))
}

#' "Why not matched" for one instrument, interactive: one bar per partner
#' instrument, stacked by status, labelled with count and share; each segment
#' carries "of|found_by|status" for the click-through to the overlay
plot_partner_status_plotly <- function(tb, of, source = "partner_status") {
  tb <- tb[tb$of == of, , drop = FALSE]
  if (!nrow(tb)) return(NULL)
  tb$partner <- .role_label(tb$found_by)
  tb$status <- as.character(tb$status)
  p <- plotly::plot_ly(source = source)
  for (st in intersect(names(PARTNER_STATUS_ORDER), unique(tb$status))) {
    d <- tb[tb$status == st, , drop = FALSE]
    p <- plotly::add_trace(p, type = "bar", orientation = "h", x = d$pct, y = d$partner,
                           name = PARTNER_STATUS_ORDER[[st]], marker = list(color = PARTNER_STATUS_FILL[[st]]),
                           text = ifelse(d$pct >= 7, sprintf("%d (%.0f%%)", d$n, d$pct), ""),
                           textposition = "inside", insidetextanchor = "middle",
                           customdata = paste(d$of, d$found_by, d$status, sep = "|"),
                           hovertext = sprintf("%s: %d of %d (%.0f%%)<br>click: show them in the overlay",
                                               PARTNER_STATUS_ORDER[[st]], d$n, d$total, d$pct),
                           hoverinfo = "text")
  }
  plotly::layout(p, barmode = "stack",
                 xaxis = list(title = paste0("Share of ", .role_label(of), "'s particles (%)"), range = c(0, 100)),
                 yaxis = list(title = "", categoryorder = "array",
                              categoryarray = rev(intersect(ROLE_LABELS, unique(tb$partner)))),
                 legend = list(orientation = "h", y = -0.3, traceorder = "normal"),
                 margin = list(l = 130)) |>
    plotly::event_register("plotly_click")
}

#' The particles behind one segment of the "why not matched" chart
partner_status_ids <- function(run_dir, of, found_by, status, passing_only = TRUE) {
  f <- file.path(run_dir %||% "", "05_matches", "partner_status.csv")
  if (is.null(run_dir) || !file.exists(f)) return(character(0))
  ps <- utils::read.csv(f, stringsAsFactors = FALSE)
  keep <- ps$of == of & ps$found_by == found_by & ps$status == status
  if (passing_only && "passes" %in% names(ps)) keep <- keep & ps$passes %in% TRUE
  as.character(ps$particle_id[keep])
}
