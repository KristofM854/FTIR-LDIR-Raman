# =============================================================================
# main.R -- Multi-instrument particle matching pipeline
# =============================================================================
#
# Orchestrates the full pipeline for aligning and matching particles
# detected by FTIR, Raman, and LDIR microspectroscopy on the same filter.
#
# Input modes:
#   Mode "all"       (default): one dialog; select every file of the sample at
#                    once. Each file is recognised by its content
#                    (R/00b_file_input.R); you are asked only where that does
#                    not decide, and confirm the list before the run.
#   Mode "explicit": one labeled file-picker dialog per instrument slot
#   Mode "hardcoded": set ftir_file / raman_file / etc. before sourcing, then
#                     set input_mode <- "hardcoded"
#
# Sample name: names the run folder (output/YYYY-MM-DD_N_<name>) and is
# written to every particle table. The dialog modes ask for it, pre-filled
# with the last two folders the input tables share (".../PET/A" -> "PET_A");
# Enter keeps that. Set sample_id <- "..." before sourcing to skip the
# question (hardcoded mode: else the same folder default is used).
#
# Usage:
#   source("main.R")
#
# =============================================================================

# ---------------------------------------------------------------------------
# 0. Setup: load packages and source modules
# ---------------------------------------------------------------------------

source("R/load.R")
load_pipeline()

# ---------------------------------------------------------------------------
# 1. File input and configuration
# ---------------------------------------------------------------------------

# --- Input mode selection ---
# Default is "all": one dialog for every file of the sample. Set
# input_mode <- "explicit" for one dialog per instrument slot, or
# input_mode <- "hardcoded" before sourcing to supply paths directly.
if (!exists("input_mode")) input_mode <- "all"
# Read once and removed: a value left in the R session by an earlier run (the
# old main.R set input_mode itself on every run) must not choose this run's
# mode. Set input_mode right before each source("main.R") to change it.
.input_mode <- input_mode
rm(input_mode)
if (!.input_mode %in% c("all", "explicit", "hardcoded"))
  stop("input_mode '", .input_mode, "' is not known: use \"all\" (one dialog, the default), ",
       "\"explicit\" (one dialog per instrument file) or \"hardcoded\".", call. = FALSE)
# Side-file settings from the one-dialog input; reset so a second run in the
# same R session cannot inherit the previous run's files
.input_config <- list()
# Sample name: read once and removed, like input_mode, so a name left in the
# session by an earlier run cannot name this run's folder
.sample_id <- if (exists("sample_id", envir = globalenv(), inherits = FALSE)) sample_id else NULL
if (exists("sample_id", envir = globalenv(), inherits = FALSE)) rm(sample_id, envir = globalenv())

if (.input_mode %in% c("all", "explicit")) {
  # ------ Dialog helpers (both interactive modes) ------

  .is_windows <- tolower(.Platform$OS.type) == "windows"

  # Remembers the folder of the most recently selected file, across every
  # dialog in this run (data files and images alike) -- including slots the
  # user cancels, since the folder is captured before the next dialog opens.
  # Without this, choose.files() re-opens in the R working directory every
  # time, forcing a re-navigate for each of the up to 8 per-instrument
  # dialogs when the dataset lives elsewhere.
  .last_dir <- NULL

  # Abort the run cleanly. Raised as a condition rather than a bare stop() so
  # a caller that sources main.R can distinguish "the operator cancelled" from
  # "the pipeline failed"; uncaught it simply halts sourcing, which is what an
  # operator at the console wants.
  .cancel_pipeline <- function(reason = "cancelled at the file chooser") {
    message("\n=== Pipeline cancelled (", reason, ") ===")
    stop(structure(
      class = c("pipeline_cancelled", "error", "condition"),
      list(message = paste0("Pipeline cancelled by the user: ", reason),
           call = NULL)))
  }

  .pick_file <- function(caption, required = FALSE,
                         filter = "All files|*.*") {
    # A required slot used to re-prompt forever on Cancel, so the only way out
    # was to kill the R process. Cancel twice in a row to abort instead.
    cancels <- 0L
    repeat {
      path <- if (.is_windows) {
        tryCatch(
          choose.files(caption = caption,
                       filters = matrix(strsplit(filter, "\\|")[[1]],
                                        ncol = 2, byrow = TRUE),
                       multi = FALSE,
                       default = if (!is.null(.last_dir))
                         file.path(.last_dir, "*.*") else ""),
          error = function(e) character(0)
        )
      } else {
        message(caption, " (Cancel to skip):")
        tryCatch(file.choose(), error = function(e) NULL)
      }
      # Normalize to NULL when nothing was selected
      if (is.null(path) || length(path) == 0 || !nzchar(path)) {
        if (required) {
          cancels <- cancels + 1L
          # A non-interactive session cannot offer a second chance -- there is
          # nobody to press Cancel again, so re-prompting would spin forever.
          if (!interactive() || cancels >= 2L)
            .cancel_pipeline("required file not selected")
          message("  This file is required \u2014 please select it.")
          message("  (Press Cancel again to abort the pipeline.)")
          next
        }
        return(NULL)
      }
      cancels <- 0L
      .last_dir <<- dirname(path)
      return(path)
    }
  }

  # Sample name, pre-filled (Enter keeps it). Cancel or an empty answer keeps
  # the default; the run is not ended. A Tk entry, else the Windows input box,
  # else the console.
  .ask_sample_name <- function(default) {
    q <- "Sample name (names the run folder):"
    tk <- tryCatch({
      if (!isTRUE(capabilities("tcltk")) || !requireNamespace("tcltk", quietly = TRUE)) NULL
      else {
        tt <- tcltk::tktoplevel(); tcltk::tkwm.title(tt, "Sample name")
        v <- tcltk::tclVar(default); done <- tcltk::tclVar(0)
        tcltk::tkgrid(tcltk::tklabel(tt, text = q), sticky = "w", padx = 10, pady = c(10, 4))
        e <- tcltk::tkentry(tt, textvariable = v, width = 40)
        tcltk::tkgrid(e, padx = 10)
        close <- function(k) function() { tcltk::tclvalue(done) <- k; tcltk::tkdestroy(tt) }
        tcltk::tkgrid(tcltk::tkbutton(tt, text = "OK", width = 10, command = close(1)),
                      sticky = "e", padx = 10, pady = 10)
        tcltk::tkbind(tt, "<Return>", close(1)); tcltk::tkbind(tt, "<Escape>", close(0))
        tcltk::tcl("wm", "attributes", tt, "-topmost", 1)
        tcltk::tkfocus(e); tcltk::tkwait.window(tt)
        if (identical(tcltk::tclvalue(done), "1")) tcltk::tclvalue(v) else default
      }
    }, error = function(e) NULL)
    ans <- if (!is.null(tk)) tk
           else if (.is_windows) utils::winDialogString(q, default)
           else readline(paste0(q, " [", default, "] "))
    ans <- trimws(if (is.null(ans) || !length(ans)) "" else ans[1])
    if (nzchar(ans)) ans else default
  }

  # A list question in a Tk window sized to its text: the question is shown in
  # full above the list and wraps, where the Windows select.list() box puts it
  # in its title bar and cuts it after a few words. Returns the chosen
  # entries (character(0) on Cancel), or NULL when Tk is not available (the
  # caller then falls back to select.list()).
  .choose_tk <- function(question, choices, multiple = FALSE) {
    if (!isTRUE(capabilities("tcltk")) || !requireNamespace("tcltk", quietly = TRUE)) return(NULL)
    tt <- tcltk::tktoplevel()
    tcltk::tkwm.title(tt, "FTIR-LDIR-Raman")
    tcltk::tkgrid(tcltk::tklabel(tt, text = question, justify = "left", wraplength = 520),
                  sticky = "w", padx = 12, pady = c(12, 6))
    if (multiple)
      tcltk::tkgrid(tcltk::tklabel(tt, text = "(click to select several)", foreground = "grey40"),
                    sticky = "w", padx = 12)
    lb <- tcltk::tklistbox(tt, selectmode = if (multiple) "multiple" else "browse",
                           height = length(choices), exportselection = FALSE,
                           width = max(24, nchar(choices)) + 2)
    for (ch in choices) tcltk::tkinsert(lb, "end", ch)
    if (!multiple) tcltk::tkselection.set(lb, 0)
    tcltk::tkgrid(lb, sticky = "we", padx = 12, pady = 4)
    chosen <- character(0)
    finish <- function(take) function() {
      if (take) {
        idx <- suppressWarnings(as.integer(strsplit(tcltk::tclvalue(tcltk::tkcurselection(lb)), " ")[[1]]))
        chosen <<- choices[idx[!is.na(idx)] + 1L]
      }
      tcltk::tkdestroy(tt)
    }
    btn <- tcltk::tkframe(tt)
    ok <- tcltk::tkbutton(btn, text = "OK", width = 10, command = finish(TRUE))
    tcltk::tkgrid(ok, tcltk::tkbutton(btn, text = "Cancel", width = 10, command = finish(FALSE)),
                  padx = 6)
    tcltk::tkgrid(btn, sticky = "e", padx = 10, pady = 12)
    tcltk::tkbind(tt, "<Return>", finish(TRUE)); tcltk::tkbind(tt, "<Escape>", finish(FALSE))
    if (!multiple) tcltk::tkbind(lb, "<Double-Button-1>", finish(TRUE))
    tcltk::tcl("wm", "attributes", tt, "-topmost", 1)
    tcltk::tkfocus(lb)
    tcltk::tkwait.window(tt)
    chosen
  }
  .choose <- function(question, choices, multiple = FALSE) {
    tk <- tryCatch(.choose_tk(question, choices, multiple), error = function(e) NULL)
    if (!is.null(tk)) return(tk)
    utils::select.list(choices, multiple = multiple, title = question, graphics = .is_windows)
  }

  # Last check before the run: the chosen files, Yes to run, No to end.
  # A Tk window as wide as the longest file name (the Windows message box
  # wraps long names at a fixed width); the message box, or the console,
  # when Tk is not available.
  .confirm_files <- function(lines) {
    tk <- tryCatch(.confirm_files_tk(lines), error = function(e) NA)
    if (!is.na(tk)) return(tk)
    if (.is_windows)
      return(identical(utils::winDialog("yesno", paste0(
        "Start the run with these files?\n\n", paste(lines, collapse = "\n"))), "YES"))
    ans <- readline("Start the run with these files? [Y/n] ")
    tolower(trimws(ans)) %in% c("", "y", "yes")
  }
  .confirm_files_tk <- function(lines) {
    if (!isTRUE(capabilities("tcltk")) || !requireNamespace("tcltk", quietly = TRUE)) return(NA)
    tt <- tcltk::tktoplevel()
    tcltk::tkwm.title(tt, "Start the run?")
    ok <- tcltk::tclVar(0)
    tcltk::tkgrid(tcltk::tklabel(tt, text = "Start the run with these files?"),
                  sticky = "w", padx = 14, pady = c(12, 6))
    tcltk::tkgrid(tcltk::tklabel(tt, text = paste(lines, collapse = "\n"), justify = "left",
                                 font = "TkFixedFont"), sticky = "w", padx = 14)
    btn <- tcltk::tkframe(tt)
    close <- function(v) function() { tcltk::tclvalue(ok) <- v; tcltk::tkdestroy(tt) }
    yes <- tcltk::tkbutton(btn, text = "Yes", width = 10, command = close(1))
    tcltk::tkgrid(yes, tcltk::tkbutton(btn, text = "No", width = 10, command = close(0)), padx = 6)
    tcltk::tkgrid(btn, sticky = "e", padx = 10, pady = 12)
    tcltk::tkbind(tt, "<Return>", close(1)); tcltk::tkbind(tt, "<Escape>", close(0))
    tcltk::tcl("wm", "attributes", tt, "-topmost", 1)
    tcltk::tkfocus(yes)
    tcltk::tkwait.window(tt)
    identical(tcltk::tclvalue(ok), "1")
  }

  DATA_FILTER  <- "Data files|*.csv;*.xlsx;*.xls|All files|*.*"
  IMAGE_FILTER <- "Image files|*.png;*.jpg;*.jpeg;*.tif;*.tiff;*.bmp|All files|*.*"

  if (.input_mode == "explicit") {
  # ------ Explicit per-slot file picker dialogs ------
  # A list of instruments first, then one single-file picker per slot of the
  # chosen instruments. Image slots return NULL on Cancel (skipped); a data
  # slot re-prompts once, a second Cancel ends the run. A confirmation lists
  # the files before the run starts (No ends it).

  # Which instruments take part: one list up front, so only their dialogs
  # open (Cancel here ends the run at once). A wrong file is caught by the
  # confirmation after the last dialog -- one click instead of cancelling
  # through every remaining slot.
  .INSTRUMENTS <- c(ftir = "FTIR (PerkinElmer)", ftir_bruker = "FTIR Bruker (Lumos)",
                    raman = "Raman", ldir = "LDIR")
  .chosen <- if (interactive())
    names(.INSTRUMENTS)[.INSTRUMENTS %in% .choose(
      "Instruments in this run (Cancel ends the run)", unname(.INSTRUMENTS),
      multiple = TRUE)] else names(.INSTRUMENTS)
  if (length(.chosen) == 0) .cancel_pipeline("no instruments selected")
  if (length(.chosen) < 2) .cancel_pipeline("at least two instruments are needed")

  message("=== File Input: ", paste(.INSTRUMENTS[.chosen], collapse = ", "), " ===")
  message("Data file: Cancel twice ends the run. Image: Cancel skips it.\n")

  .slot <- function(key, what, filter, image = FALSE) {
    if (!key %in% .chosen) return(NULL)
    .pick_file(paste0(.INSTRUMENTS[[key]], " \u2014 ", what), required = !image, filter = filter)
  }
  ftir_file         <- .slot("ftir", "data file (.csv/.xlsx)", DATA_FILTER)
  ftir_image        <- .slot("ftir", "microscope image (optional)", IMAGE_FILTER, image = TRUE)
  ftir_bruker_file  <- .slot("ftir_bruker", "data file (.csv/.xlsx)", DATA_FILTER)
  ftir_bruker_image <- .slot("ftir_bruker", "microscope image (optional)", IMAGE_FILTER, image = TRUE)
  raman_file        <- .slot("raman", "data file (.csv/.xlsx)", DATA_FILTER)
  raman_image       <- .slot("raman", "microscope image, full size is fine (optional)",
                             IMAGE_FILTER, image = TRUE)
  ldir_file         <- .slot("ldir", "data file (.csv/.xlsx)", DATA_FILTER)
  ldir_image        <- .slot("ldir", "companion image (optional)", IMAGE_FILTER, image = TRUE)

  .picked <- c(ftir_file = ftir_file %||% "", ftir_image = ftir_image %||% "",
               ftir_bruker_file = ftir_bruker_file %||% "",
               ftir_bruker_image = ftir_bruker_image %||% "",
               raman_file = raman_file %||% "", raman_image = raman_image %||% "",
               ldir_file = ldir_file %||% "", ldir_image = ldir_image %||% "")
  .summary <- sprintf("  %-18s %s", names(.picked),
                      ifelse(nzchar(.picked), basename(.picked), "(skipped)"))
  message("\n=== Selected files ===")
  message(paste(sprintf("  %-24s %s", names(.picked),
                        ifelse(nzchar(.picked), .picked, "(skipped)")), collapse = "\n"))
  if (interactive() && !.confirm_files(.summary))
    .cancel_pipeline("files not confirmed")
  .n_data <- sum(!vapply(list(ftir_file, ftir_bruker_file, raman_file, ldir_file),
                         is.null, logical(1)))
  if (.n_data < 2)
    .cancel_pipeline(paste0(.n_data, " instrument data file(s) selected; at least two ",
                            "are needed"))

  } else {  # one dialog
  # ------ One dialog for every file of the sample ------
  # Select the tables, images and side files (.sam, placement .txt)
  # together; extra files are listed as not used. Each is
  # recognised by its content (R/00b_file_input.R); a question appears only
  # where the content does not decide (e.g. two Raman tables, or which FTIR
  # table is the Bruker one). The confirmation lists every file, its role and
  # why; No ends the run.
  .select_all_files <- function(caption) {
    if (.is_windows)
      return(tryCatch(choose.files(caption = caption, multi = TRUE,
                                   filters = matrix(c("All files", "*.*"), ncol = 2)),
                      error = function(e) character(0)))
    if (isTRUE(capabilities("tcltk")) && requireNamespace("tcltk", quietly = TRUE))
      return(tryCatch(tcltk::tk_choose.files(caption = caption, multi = TRUE),
                      error = function(e) character(0)))
    message(caption, ": one file per dialog, Cancel when done")
    out <- character(0)
    repeat {
      p <- tryCatch(file.choose(), error = function(e) NULL)
      if (is.null(p) || !nzchar(p)) break
      out <- c(out, p)
    }
    out
  }
  .ask_input <- function(question, choices) {
    message("\n", question)
    a <- .choose(question, choices)
    if (!length(a) || !nzchar(a)) .cancel_pipeline(paste0("no answer to: ", question))
    a
  }

  message("=== File Input: select every file of the sample (Cancel ends the run) ===")
  .files <- .select_all_files("Select all files of this sample (tables, images, .sam, .txt)")
  if (!length(.files)) .cancel_pipeline("no files selected")
  # A segmented PerkinElmer scan in a subfolder (the dialog selects one
  # folder's files only): its segments join the selection
  .segments <- find_segment_scans(.files)
  if (length(.segments)) {
    message("  Segmented PerkinElmer scan found in ",
            paste(unique(basename(dirname(.segments))), collapse = ", "),
            " (", length(.segments), " files)")
    .files <- c(.files, .segments)
  }
  .inputs <- assign_input_roles(.files, .ask_input)
  ftir_file         <- .inputs$paths$ftir_file
  ftir_image        <- .inputs$paths$ftir_image
  ftir_bruker_file  <- .inputs$paths$ftir_bruker_file
  ftir_bruker_image <- .inputs$paths$ftir_bruker_image
  raman_file        <- .inputs$paths$raman_file
  raman_image       <- .inputs$paths$raman_image
  ldir_file         <- .inputs$paths$ldir_file
  ldir_image        <- .inputs$paths$ldir_image
  # Side files chosen in the dialog (.sam, Raman placement, analyzed image):
  # passed to the config below
  .input_config <- .inputs$config

  .summary <- c(.inputs$lines, if (length(.inputs$notes)) paste("Note:", .inputs$notes))
  message("\n=== Files ===")
  message(paste0("  ", .summary, collapse = "\n"))
  if (interactive() && !.confirm_files(.summary))
    .cancel_pipeline("files not confirmed")
  .n_data <- sum(!vapply(list(ftir_file, ftir_bruker_file, raman_file, ldir_file),
                         is.null, logical(1)))
  if (.n_data < 2)
    .cancel_pipeline(paste0(.n_data, " instrument table(s) recognised; at least two ",
                            "are needed"))
  }  # end input modes

} else {
  # ------ Mode: Hardcoded paths ------
  # Set these variables before sourcing main.R, then set input_mode <- "hardcoded".
  if (!exists("ftir_file"))         ftir_file         <- NULL
  if (!exists("raman_file"))        raman_file        <- NULL
  if (!exists("ldir_file"))         ldir_file         <- NULL
  if (!exists("ftir_image"))        ftir_image        <- NULL
  if (!exists("raman_image"))       raman_image       <- NULL
  if (!exists("ldir_image"))        ldir_image        <- NULL
  if (!exists("ftir_bruker_file"))  ftir_bruker_file  <- NULL
  if (!exists("ftir_bruker_image")) ftir_bruker_image <- NULL
}

# Sample name: preset sample_id, else asked in the dialog modes (pre-filled
# with the input folder), else run_pipeline() takes the input folder itself
if (is.null(.sample_id) && .input_mode %in% c("all", "explicit") && interactive()) {
  .sample_id <- .ask_sample_name(default_sample_name(
    list(ftir_file, ftir_bruker_file, raman_file, ldir_file)))
  message("Sample name: ", .sample_id)
}

# output_dir may be preset before sourcing (hardcoded mode, examples, tests).
config <- make_config(
  ftir_path  = ftir_file,
  raman_path = raman_file,
  output_dir = if (exists("output_dir")) output_dir else "output"
)

# Store optional device paths in config
config$ldir_path         <- if (exists("ldir_file"))         ldir_file         else NULL
config$ftir_bruker_path  <- if (exists("ftir_bruker_file"))  ftir_bruker_file  else NULL
config$ftir_image        <- if (exists("ftir_image"))        ftir_image        else NULL
config$raman_image       <- if (exists("raman_image"))       raman_image       else NULL
config$ldir_image        <- if (exists("ldir_image"))        ldir_image        else NULL
config$ftir_bruker_image <- if (exists("ftir_bruker_image")) ftir_bruker_image else NULL

# Parameters to change for this run, e.g.
#   config_overrides <- list(debug = TRUE, match_dist_threshold_um = 80)
# set before sourcing main.R (or build the config yourself and call
# run_pipeline(config) directly; see R/run_pipeline.R).
if (exists(".input_config") && length(.input_config))
  config <- utils::modifyList(config, .input_config)
if (!is.null(.sample_id) && nzchar(trimws(.sample_id))) config$sample_id <- trimws(.sample_id)
if (exists("config_overrides")) config <- utils::modifyList(config, config_overrides)

# ---------------------------------------------------------------------------
# 2-16. Run (R/run_pipeline.R)
# ---------------------------------------------------------------------------
pipeline_result <- run_pipeline(config)
