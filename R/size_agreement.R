# =============================================================================
# size_agreement.R -- how well two instruments agree on a particle's size
# =============================================================================
# Pairs are found by position, so the sizes of a pair were not used to find it
# beyond a coarse limit (match_max_size_ratio): the sizes the two instruments
# report for the same particle can be compared on the matched pairs.
#
# Input: the primary pairs (pair_type "primary") of every matched_<a>_<b> table
# of the run whose alignment is determined. Size metrics: Feret max (um) and,
# where both instruments report an area, the circle-equivalent (CE) diameter
# sqrt(4 * area / pi).
#
# Per instrument pair, metric and size class (DETECTION_SIZE_BREAKS, by the
# geometric mean of the two sizes) plus "all sizes":
#   Bland-Altman on the log ratio d = log(size_a / size_b) (Bland & Altman
#   1999): geometric mean ratio exp(mean d) with its 95% t interval, 95% limits
#   of agreement exp(mean d +/- 1.96 sd d); proportional bias: the slope of d
#   on the mean of the logs, with 95% interval and p;
#   Lin's concordance correlation coefficient (Lin 1989) of the log sizes with
#   a 95% percentile bootstrap interval (fixed seed, size_agreement_boot
#   resamples).
# Pairs whose Feret max differ by more than match_max_size_ratio are never
# matched, so the observed log ratios, and the limits of agreement, are
# truncated at +/- log(match_max_size_ratio).
#
# References:
#   Bland JM, Altman DG (1999) Measuring agreement in method comparison
#     studies. Stat Methods Med Res 8:135-160. doi:10.1177/096228029900800204
#   Lin LI-K (1989) A concordance correlation coefficient to evaluate
#     reproducibility. Biometrics 45:255-268. doi:10.2307/2532051
#
# Depends on R/detection_rates.R (DETECTION_SIZE_BREAKS / _LABELS, .pair_roles).
# =============================================================================

SIZE_AGREEMENT_SEED  <- 20261130L
SIZE_AGREEMENT_BOOT  <- 2000L
SIZE_AGREEMENT_MIN_N <- 3L       # fewer pairs: n only, no statistics

#' Lin's concordance correlation coefficient (moments with denominator n, as
#' in Lin 1989).
lin_ccc <- function(x, y) {
  n <- length(x)
  if (n < 2) return(NA_real_)
  mx <- mean(x); my <- mean(y)
  sxy <- sum((x - mx) * (y - my)) / n
  sx2 <- sum((x - mx)^2) / n; sy2 <- sum((y - my)^2) / n
  den <- sx2 + sy2 + (mx - my)^2
  if (!is.finite(den) || den <= 0) return(NA_real_)
  2 * sxy / den
}

#' Run expr with a fixed seed, leaving the caller's random number stream as it was.
.with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
          else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
            rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

#' Agreement statistics of paired sizes a, b (> 0, finite).
#'
#' @param a,b Sizes of the same particles by instrument a and b (um)
#' @param boot Bootstrap resamples for the CCC interval
#' @param seed Seed of the bootstrap
#' @return One-row data.frame: n, mean_log_ratio, sd_log_ratio, gmr,
#'   gmr_ci_low, gmr_ci_high, loa_low_ratio, loa_high_ratio, prop_slope,
#'   prop_slope_ci_low, prop_slope_ci_high, prop_slope_p, ccc_log,
#'   ccc_ci_low, ccc_ci_high
size_agreement_stats <- function(a, b, boot = SIZE_AGREEMENT_BOOT,
                                 seed = SIZE_AGREEMENT_SEED) {
  n <- length(a)
  out <- data.frame(n = n, mean_log_ratio = NA_real_, sd_log_ratio = NA_real_,
                    gmr = NA_real_, gmr_ci_low = NA_real_, gmr_ci_high = NA_real_,
                    loa_low_ratio = NA_real_, loa_high_ratio = NA_real_,
                    prop_slope = NA_real_, prop_slope_ci_low = NA_real_,
                    prop_slope_ci_high = NA_real_, prop_slope_p = NA_real_,
                    ccc_log = NA_real_, ccc_ci_low = NA_real_, ccc_ci_high = NA_real_)
  if (n < SIZE_AGREEMENT_MIN_N) return(out)
  la <- log(a); lb <- log(b)
  d <- la - lb; m <- (la + lb) / 2
  md <- mean(d); sdd <- stats::sd(d)
  se <- sdd / sqrt(n); tq <- stats::qt(0.975, n - 1)
  out$mean_log_ratio <- md; out$sd_log_ratio <- sdd
  out$gmr <- exp(md)
  out$gmr_ci_low <- exp(md - tq * se); out$gmr_ci_high <- exp(md + tq * se)
  out$loa_low_ratio <- exp(md - 1.96 * sdd); out$loa_high_ratio <- exp(md + 1.96 * sdd)

  # Proportional bias: log difference regressed on the mean of the logs. An
  # exact fit (e.g. every pair with the same ratio) has a slope but no interval.
  if (stats::var(m) > 0) {
    fit <- stats::lm(d ~ m)
    out$prop_slope <- unname(stats::coef(fit)["m"])
    if (sum(stats::residuals(fit)^2) > 1e-20 * max(1, sum(d^2))) {
      co <- summary(fit)$coefficients
      ci <- stats::confint(fit, "m", level = 0.95)
      out$prop_slope_ci_low <- ci[1]; out$prop_slope_ci_high <- ci[2]
      out$prop_slope_p <- co["m", "Pr(>|t|)"]
    }
  }

  # Lin's CCC on the log sizes, percentile bootstrap interval
  out$ccc_log <- lin_ccc(la, lb)
  if (is.finite(out$ccc_log) && boot > 0) {
    bs <- .with_seed(seed, vapply(seq_len(boot), function(i) {
      k <- sample.int(n, n, replace = TRUE)
      lin_ccc(la[k], lb[k])
    }, numeric(1)))
    bs <- bs[is.finite(bs)]
    if (length(bs)) {
      q <- stats::quantile(bs, c(0.025, 0.975), names = FALSE, type = 7)
      out$ccc_ci_low <- q[1]; out$ccc_ci_high <- q[2]
    }
  }
  out
}

#' Paired sizes of one matched table (primary pairs only).
#'
#' The first two *_particle_id columns are the stem's first and second
#' instrument (as in detection_rates()); their prefixes name the size columns.
#' @return data.frame(feret_a, feret_b, ce_a, ce_b), one row per primary pair
size_pairs_from_matched <- function(m) {
  empty <- data.frame(feret_a = numeric(), feret_b = numeric(),
                      ce_a = numeric(), ce_b = numeric())
  if (is.null(m) || !is.data.frame(m) || !nrow(m)) return(empty)
  if ("pair_type" %in% names(m)) m <- m[m$pair_type %in% "primary", , drop = FALSE]
  if ("within_gate" %in% names(m)) m <- m[!is.na(m$within_gate) & m$within_gate, , drop = FALSE]
  id_cols <- grep("_particle_id$", names(m), value = TRUE)
  if (length(id_cols) < 2 || !nrow(m)) return(empty)
  pfx <- sub("_particle_id$", "", id_cols[1:2])
  num <- function(p, what) {
    k <- paste0(p, "_", what)
    if (k %in% names(m)) suppressWarnings(as.numeric(m[[k]])) else rep(NA_real_, nrow(m))
  }
  ce <- function(area) ifelse(is.finite(area) & area > 0, sqrt(4 * area / pi), NA_real_)
  data.frame(feret_a = num(pfx[1], "feret_max_um"), feret_b = num(pfx[2], "feret_max_um"),
             ce_a = ce(num(pfx[1], "area_um2")), ce_b = ce(num(pfx[2], "area_um2")))
}

#' Size agreement of every pair of the run.
#'
#' @param matches Named list, pair stem ("ldir_raman", ...) -> matched table
#' @param config Pipeline config (match_max_size_ratio)
#' @param boot,seed Bootstrap resamples and seed of the CCC interval
#' @return data.frame, one row per pair, metric and size class (size classes by
#'   the geometric mean of the pair's two sizes, then "all sizes"): pair,
#'   instrument_a, instrument_b, metric, size_class, the columns of
#'   size_agreement_stats(), max_size_ratio, note
size_agreement <- function(matches, config, boot = SIZE_AGREEMENT_BOOT,
                           seed = SIZE_AGREEMENT_SEED) {
  max_ratio <- cfg_value(config, "match_max_size_ratio")
  if (is.null(max_ratio)) max_ratio <- Inf
  note <- if (is.finite(max_ratio))
    sprintf(paste0("Pairs whose Feret max differ by more than a factor %g are not matched ",
                   "(match_max_size_ratio): log ratios beyond +/- log(%g) cannot occur, so ",
                   "the limits of agreement are truncated by this limit."), max_ratio, max_ratio)
  else "No size ratio limit in matching (match_max_size_ratio not set)."
  rows <- list()
  for (stem in names(matches)) {
    roles <- .pair_roles(stem)
    if (is.null(roles)) next
    p <- size_pairs_from_matched(matches[[stem]])
    for (metric in c("feret_max", "ce_diameter")) {
      a <- if (metric == "feret_max") p$feret_a else p$ce_a
      b <- if (metric == "feret_max") p$feret_b else p$ce_b
      ok <- is.finite(a) & is.finite(b) & a > 0 & b > 0
      if (metric == "ce_diameter" && !any(ok)) next   # an instrument reports no area
      a <- a[ok]; b <- b[ok]
      cls <- as.character(cut(sqrt(a * b), DETECTION_SIZE_BREAKS, DETECTION_SIZE_LABELS,
                              right = FALSE))
      for (sc in c(DETECTION_SIZE_LABELS, "all sizes")) {
        s <- if (sc == "all sizes") rep(TRUE, length(a)) else (!is.na(cls) & cls == sc)
        st <- size_agreement_stats(a[s], b[s], boot = boot, seed = seed)
        rows[[length(rows) + 1]] <- cbind(
          data.frame(pair = stem, instrument_a = roles[1], instrument_b = roles[2],
                     metric = metric, size_class = sc, stringsAsFactors = FALSE),
          st, max_size_ratio = max_ratio, note = note, stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(rows)) return(data.frame())
  do.call(rbind, rows)
}

#' Bland-Altman plot of one pair's Feret max: log ratio against the mean of the
#' logs (x shown as the geometric mean size), bias and limits of agreement, the
#' y-axis labelled as ratio.
#'
#' @param p size_pairs_from_matched() of the pair
#' @param st The pair's "all sizes" feret_max row of size_agreement()
#' @param labels Display names of the two instruments (a, b)
#' @return ggplot, or NULL with fewer than SIZE_AGREEMENT_MIN_N pairs
plot_size_agreement <- function(p, st, labels) {
  ok <- is.finite(p$feret_a) & is.finite(p$feret_b) & p$feret_a > 0 & p$feret_b > 0
  if (sum(ok) < SIZE_AGREEMENT_MIN_N || is.null(st) || !nrow(st) || !is.finite(st$gmr[1]))
    return(NULL)
  d <- data.frame(gm = sqrt(p$feret_a[ok] * p$feret_b[ok]),
                  lr = log(p$feret_a[ok] / p$feret_b[ok]))
  lim <- st$max_size_ratio[1]
  hl <- data.frame(y = log(c(st$gmr[1], st$loa_low_ratio[1], st$loa_high_ratio[1])),
                   what = c("bias", "loa", "loa"))
  span <- max(abs(c(d$lr, hl$y, if (is.finite(lim)) log(lim))), log(1.25))
  br <- c(1/10, 1/5, 1/3, 1/2, 2/3, 1, 1.5, 2, 3, 5, 10)
  br <- br[abs(log(br)) <= span * 1.05]
  ggplot2::ggplot(d, ggplot2::aes(x = gm, y = lr)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
    { if (is.finite(lim))
        ggplot2::geom_hline(yintercept = c(-1, 1) * log(lim), colour = "grey40",
                            linetype = "dotted", linewidth = 0.5) } +
    ggplot2::geom_point(alpha = 0.6, size = 1.8, colour = "#2E86C1") +
    ggplot2::geom_hline(data = hl[hl$what == "bias", ], ggplot2::aes(yintercept = y),
                        colour = "#C0392B", linewidth = 0.8) +
    ggplot2::geom_hline(data = hl[hl$what == "loa", ], ggplot2::aes(yintercept = y),
                        colour = "#C0392B", linetype = "dashed", linewidth = 0.6) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_continuous(breaks = log(br), labels = format(br, digits = 2,
                                                                   drop0trailing = TRUE),
                                limits = c(-1, 1) * span * 1.05) +
    ggplot2::labs(
      title = sprintf("Size agreement (Feret max): %s vs %s", labels[1], labels[2]),
      subtitle = sprintf(paste0("n = %d primary pairs | GMR %.2f (95%% CI %.2f-%.2f) | ",
                                "95%% LoA %.2f-%.2f | CCC (log) %.2f (%.2f-%.2f)"),
                         st$n[1], st$gmr[1], st$gmr_ci_low[1], st$gmr_ci_high[1],
                         st$loa_low_ratio[1], st$loa_high_ratio[1],
                         st$ccc_log[1], st$ccc_ci_low[1], st$ccc_ci_high[1]),
      x = sprintf("Geometric mean of the two Feret max (um, log scale)"),
      y = sprintf("Size ratio %s / %s (log scale)", labels[1], labels[2]),
      caption = paste0("Solid: geometric mean ratio (bias); dashed: 95% limits of agreement",
                       if (is.finite(lim)) sprintf(paste0("; dotted: matching size limit ",
                                                          "(ratio %g), which truncates the LoA"), lim)
                       else "", ".")) +
    ggplot2::theme_minimal(base_size = 11)
}

#' Display name of a role for the size plots
.size_role_label <- function(role) {
  lab <- c(ftir_perkin = "FTIR (PerkinElmer)", ftir_bruker = "FTIR (Bruker)",
           raman = "Raman", ldir = "LDIR")[role]
  if (is.na(lab)) role else unname(lab)
}

#' Bland-Altman plots of every pair in a size_agreement() table.
#' @return Named list size_agreement_<stem> -> ggplot (pairs without a plot left out)
size_agreement_plots <- function(matches, sa) {
  out <- list()
  if (is.null(sa) || !nrow(sa)) return(out)
  for (stem in unique(sa$pair)) {
    st <- sa[sa$pair == stem & sa$metric == "feret_max" & sa$size_class == "all sizes", ,
             drop = FALSE]
    roles <- c(st$instrument_a[1], st$instrument_b[1])
    g <- plot_size_agreement(size_pairs_from_matched(matches[[stem]]), st,
                             vapply(roles, .size_role_label, character(1)))
    if (!is.null(g)) out[[paste0("size_agreement_", stem)]] <- g
  }
  out
}

#' Log one line per pair (Feret max, all sizes).
log_size_agreement <- function(sa) {
  s <- sa[sa$metric == "feret_max" & sa$size_class == "all sizes", , drop = FALSE]
  for (i in seq_len(nrow(s)))
    log_message(sprintf("    %s: n=%d, GMR %.2f (%.2f-%.2f), LoA %.2f-%.2f, CCC %.2f",
                        s$pair[i], s$n[i], s$gmr[i], s$gmr_ci_low[i], s$gmr_ci_high[i],
                        s$loa_low_ratio[i], s$loa_high_ratio[i], s$ccc_log[i]))
}
