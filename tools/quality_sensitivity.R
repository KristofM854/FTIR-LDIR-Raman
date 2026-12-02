# =============================================================================
# quality_sensitivity.R -- how much the results depend on the quality cutoffs
# =============================================================================
# Reruns matching, agreement scoring and detection rates of a finished run with
# one instrument's quality cutoff shifted at a time: by -0.05 and +0.05 on the
# 0-1 scales (FTIR AAU, LDIR quality), by -5 and +5 HQI for Raman. The
# alignment is the run's own (04_alignment/aligned_<role>.csv) and so is each
# pair's distance gate (07_diagnostics/chance_pairs.csv), so only the cutoff
# moves. The default run is not changed. Method: a one-at-a-time sensitivity of
# the identification thresholds, after Morera-Gomez et al. (2025), Atmospheric
# Pollution Research, doi:10.1016/j.apr.2025.102715.
#
# One instrument at a time: both FTIRs share one cutoff key
# (ftir_agreement_min_quality), so the shift is applied to the instrument's
# quality values instead (q - d >= c is q >= c + d): only that instrument's
# cutoff moves. LDIR particles below the cutoff are relabelled "unknown" at
# ingest; the tool reapplies that relabel at the shifted cutoff from
# identification_raw.
#
#   Rscript tools/quality_sensitivity.R <run_dir> [out.csv]
#
# Output (default <run_dir>/07_diagnostics/quality_sensitivity.csv), one row
# per scenario and instrument pair: shifted_instrument ("none" = baseline),
# shift, cutoff (the shifted instrument's cutoff), pair, n_matched, n_scored,
# family_pct (Exact + Family, primary agreement), exact_pct, and the
# identified detection rate in both directions (all particles, all sizes):
# a_in_b_n / a_in_b_pct (of the first instrument's particles inside the
# second's area, the share the second identified) and b_in_a_n / b_in_a_pct.
# =============================================================================

.qs_scale_step <- function(role) if (role == "raman") 5 else 0.05

#' The run's configuration (00_manifest/config_full.json over the defaults).
.qs_run_config <- function(run_dir) {
  cfg <- make_config()
  f <- file.path(run_dir, "00_manifest", "config_full.json")
  if (file.exists(f)) {
    full <- jsonlite::fromJSON(f, simplifyVector = TRUE)
    for (k in names(full)) if (!is.null(full[[k]])) cfg[[k]] <- full[[k]]
  }
  cfg
}

#' One scenario's particles: the shifted instrument's quality lowered by d
#' (its cutoff raised by d); LDIR identifications relabelled at the new cutoff.
.qs_shift <- function(aligned, role, d, cfg) {
  if (is.null(role) || d == 0) return(aligned)
  x <- aligned[[role]]
  q <- suppressWarnings(as.numeric(x$quality))
  if (role == "ldir" && "identification_raw" %in% names(x)) {
    cut <- .agreement_quality_cutoff("ldir", cfg) + d
    x$material <- ifelse(!is.na(q) & q < cut, "unknown", x$identification_raw)
  }
  x$quality <- q - d
  aligned[[role]] <- x
  aligned
}

#' The particles matching sees (prefilter: coordinates and minimum size).
.qs_for_match <- function(d, cfg) {
  min_size <- cfg_value(cfg, "min_particle_size_um")
  d[is.finite(d$x_aligned) & is.finite(d$y_aligned) &
      (is.na(d$feret_max_um) | d$feret_max_um >= min_size), , drop = FALSE]
}

#' Rates of one scenario, one row per pair.
.qs_scenario <- function(aligned, pairs, cfg, areas) {
  matches <- list(); rows <- list()
  for (i in seq_len(nrow(pairs))) {
    stem <- pairs$pair[i]; r <- .pair_roles(stem)
    pc <- cfg
    pc$match_dist_threshold_um <- pairs$gate_um[i]
    pc$match_dist_threshold_ldir_um <- pairs$gate_um[i]
    m <- suppressMessages(match_aligned_pair(.qs_for_match(aligned[[r[1]]], cfg),
                                             .qs_for_match(aligned[[r[2]]], cfg),
                                             pc, r[1], r[2]))
    if (is.null(m)) next
    matches[[stem]] <- m$matched
    ag <- suppressMessages(analyze_agreement(m, cfg, r[1], r[2], prefix_a = r[1], prefix_b = r[2]))
    tr <- ag$tiered_rates
    rows[[stem]] <- data.frame(pair = stem, n_matched = m$match_stats$n_matched,
                               n_scored = tr$n_total %||% NA_integer_,
                               family_pct = tr$family_or_better_pct %||% NA_real_,
                               exact_pct = tr$exact_pct %||% NA_real_, stringsAsFactors = FALSE)
  }
  if (!length(rows)) return(data.frame())
  out <- do.call(rbind, rows)
  det <- suppressMessages(detection_rates(aligned, matches, cfg,
                                          gates = setNames(as.list(pairs$gate_um), pairs$pair),
                                          areas = areas))
  pick <- function(stem, of, by, what) {
    if (!nrow(det)) return(NA_real_)
    v <- det[[what]][det$of == of & det$found_by == by & det$group == "all" &
                       det$size_class == "all sizes"]
    if (length(v)) v[1] else NA_real_
  }
  r <- lapply(out$pair, .pair_roles)
  out$a_in_b_n   <- mapply(function(s, x) pick(s, x[1], x[2], "n_base"), out$pair, r)
  out$a_in_b_pct <- mapply(function(s, x) pick(s, x[1], x[2], "rate_pct"), out$pair, r)
  out$b_in_a_n   <- mapply(function(s, x) pick(s, x[2], x[1], "n_base"), out$pair, r)
  out$b_in_a_pct <- mapply(function(s, x) pick(s, x[2], x[1], "rate_pct"), out$pair, r)
  rownames(out) <- NULL
  out
}

#' Quality-cutoff sensitivity of a finished run.
#'
#' @param run_dir Run folder
#' @return data.frame, see the header
quality_sensitivity <- function(run_dir) {
  cfg <- .qs_run_config(run_dir)
  files <- list.files(file.path(run_dir, "04_alignment"), "^aligned_.*\\.csv$", full.names = TRUE)
  aligned <- lapply(files, utils::read.csv, stringsAsFactors = FALSE)
  names(aligned) <- sub("^aligned_(.*)\\.csv$", "\\1", basename(files))
  ch <- utils::read.csv(file.path(run_dir, "07_diagnostics", "chance_pairs.csv"),
                        stringsAsFactors = FALSE)
  pairs <- ch[!ch$alignment_determined %in% FALSE & is.finite(ch$gate_um), , drop = FALSE]
  pairs <- pairs[vapply(pairs$pair, function(s) all(.pair_roles(s) %in% names(aligned)), logical(1)), ]
  img_f <- file.path(run_dir, "00_manifest", "images.json")
  images <- if (file.exists(img_f)) jsonlite::fromJSON(img_f, simplifyVector = TRUE) else list()
  areas <- coverage_areas(aligned, images, ldir_scan_diameter_um = cfg$ldir_scan_diameter_um)

  base <- .qs_scenario(aligned, pairs, cfg, areas)
  chk <- merge(base[c("pair", "n_matched")], ch[c("pair", "n_matched")], by = "pair",
               suffixes = c("", "_run"))
  bad <- chk[chk$n_matched != chk$n_matched_run, ]
  if (nrow(bad))
    log_message("Baseline pairs differ from the run for ", paste(bad$pair, collapse = ", "),
                ": the sensitivity compares against the tool's own baseline", level = "WARN")
  else log_message("Baseline reproduces the run's pairs (", paste(chk$n_matched, collapse = "/"), ")")

  out <- list(cbind(shifted_instrument = "none", shift = 0, cutoff = NA_real_, base,
                    stringsAsFactors = FALSE))
  for (role in names(aligned)) {
    step <- .qs_scale_step(role)
    c0 <- .agreement_quality_cutoff(role, cfg)
    for (d in c(-step, step)) {
      sc <- .qs_scenario(.qs_shift(aligned, role, d, cfg), pairs, cfg, areas)
      if (!nrow(sc)) next
      out[[length(out) + 1]] <- cbind(shifted_instrument = role, shift = d, cutoff = c0 + d, sc,
                                      stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  if (!length(a)) stop("usage: Rscript tools/quality_sensitivity.R <run_dir> [out.csv]")
  source("R/load.R"); load_pipeline()
  out <- if (length(a) >= 2) a[2] else file.path(a[1], "07_diagnostics", "quality_sensitivity.csv")
  res <- quality_sensitivity(a[1])
  utils::write.csv(res, out, row.names = FALSE)
  log_message("Wrote ", out, " (", nrow(res), " rows)")
}
