# =============================================================================
# strip_ldir_sam.R -- strip a Clarity project file (.sam) from within R and
# copy the small file into every run folder that shares it
# =============================================================================
# One LDIR project file often holds every replicate of a filter (A, B, C ...)
# and can be 1 GB. tools/strip_ldir_sam.py keeps only the particle records the
# pipeline reads (a few hundred kB) -- all analyses of the project, so the same
# stripped file serves every replicate: each run uses the analysis whose IDs
# and areas match its own LDIR Excel (log: "analysis k of n").
#
# How to run: open this file in RStudio, edit the three settings below, and
# source it with the working directory at the repository root
# (setwd("C:/.../FTIR-LDIR-Raman") first if needed).
#
# Afterwards move the original .sam out of the run folder: with two .sam files
# next to the Excel the pipeline asks which one to use.
# =============================================================================

# --- Settings: change these -----------------------------------------------------

# The original project file (the large one). Full path, forward slashes "/"
# (not "\"); spaces in the path are fine.
src <- "C:/Users/<you>/.../PP/A/<project>.sam"

# The run folders that share this project file: the stripped copy goes into
# each. One entry per replicate folder; add or remove lines as needed.
dirs <- c(
  "C:/Users/<you>/.../PP/A",
  "C:/Users/<you>/.../PP/B",
  "C:/Users/<you>/.../PP/C"
)

# Name of the stripped file in each folder (any name ending in .sam).
out_name <- "LDIR_data.sam"

# Python: found like the pipeline finds it (RETICULATE_PYTHON, the standard
# Windows install, the PATH). If it is not found, put the full path to
# python.exe here -- the same one that works in PowerShell -- e.g.
# "C:/Users/<you>/AppData/Local/Programs/Python/Python313/python.exe".
python_path <- ""

# --- Nothing to change below ----------------------------------------------------

local({
  script <- file.path("tools", "strip_ldir_sam.py")
  if (!file.exists(script))
    stop("tools/strip_ldir_sam.py not found: set the working directory to the ",
         "repository root first (setwd(\"C:/.../FTIR-LDIR-Raman\"))", call. = FALSE)
  if (!file.exists(src)) stop("The .sam file does not exist: ", src, call. = FALSE)
  missing <- dirs[!dir.exists(dirs)]
  if (length(missing))
    stop("These run folders do not exist: ", paste(missing, collapse = ", "), call. = FALSE)

  py <- python_path
  if (!nzchar(py)) {
    source(file.path("R", "utils_python.R"), local = TRUE)
    py <- configure_python()
  }
  if (!nzchar(py) || !file.exists(py))
    stop("No Python found: set python_path to the full path of python.exe", call. = FALSE)

  # Strip once, into a temporary file (the original may sit in one of the
  # run folders under the same name)
  tmp <- tempfile(fileext = ".sam")
  message("Stripping ", basename(src), " (", round(file.size(src) / 1024^2), " MB) ...")
  out <- suppressWarnings(system2(py, c("-I", shQuote(script), shQuote(src), shQuote(tmp)),
                                  stdout = TRUE, stderr = TRUE))
  cat(out, sep = "\n")
  status <- attr(out, "status")
  if ((!is.null(status) && status != 0) || !file.exists(tmp))
    stop("Stripping failed (output above)", call. = FALSE)
  if (!any(grepl("particle records kept", out)))
    warning("Unexpected output from the strip script: check the lines above", call. = FALSE)

  # The same stripped file into every run folder
  for (d in dirs) {
    dst <- file.path(d, out_name)
    if (normalizePath(dst, mustWork = FALSE) == normalizePath(src, mustWork = FALSE))
      stop("out_name would overwrite the original in ", d, ": choose another name", call. = FALSE)
    ok <- file.copy(tmp, dst, overwrite = TRUE)
    message(if (ok) "  written: " else "  FAILED:  ", dst,
            if (ok) sprintf(" (%.0f kB)", file.size(dst) / 1024) else "")
  }
  unlink(tmp)
  message("Done. Move the original ", basename(src),
          " out of the run folder, so that each folder holds one .sam.")
})
