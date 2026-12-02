# =============================================================================
# ldir_sam.R -- LDIR particle positions from the Clarity project file (.sam)
# =============================================================================
# The LDIR Excel export has no coordinates. The Clarity project file (.sam,
# Agilent Clarity 1.7) stores each particle with its ID and outline, so every
# row is placed exactly at its own outline (place_ldir_by_sam()); the LDIR
# image only gives the frame's size. Without a .sam, join_ldir_coords()
# attaches the rows to the particles of the image by size, shape and colour
# class.
#
# Format (decoded from Faanui SW1L R4 A, Clarity 1.7.27): a sequence of
# serialized objects, each introduced by its assembly and class name as
# length-prefixed strings. A particle record, after the class name
# "Agilent.Clarity.Models.Data.Analysis.LDIRParticle":
#   int32   field count
#   16 B    GUID
#   string  particle ID ("A1"; 7-bit length prefix)
#   int32, double, 8 B   (not used)
#   int64   number of outline points n
#   n x (float32 x, float32 y)  outline, in pixels of the IR scan image (the
#           grid of the analyzed image; 0-based column, y counted from the
#           BOTTOM row)
#   double  area (um^2), double width (um), double height (um)
# A1: outline x 337-467, y 1884-1920 px (130 x 36 px = 650 x 180 um at 5
# um/px), area 39300 -- the Excel values; the analyzed image has A1 at the
# same pixels. The file also holds the optical and IR images and each
# particle's image crop and spectrum, which are not read here.
# =============================================================================

LDIR_SAM_PARTICLE_CLASS <- "Agilent.Clarity.Models.Data.Analysis.LDIRParticle"

#' Read the particle records of a Clarity .sam file.
#'
#' Scans the file in chunks for the particle class name and decodes each
#' record. A file may hold more than one particle analysis; a new group starts
#' where the IDs restart (an ID seen before in the current group).
#'
#' @param path .sam file
#' @param chunk_mb Read size; records are re-read in full where they cross a
#'   chunk boundary
#' @return data.frame(group, particle_id, n_points, x_px, y_px (outline
#'   centroid, 0-based, y from the bottom), x_min, x_max, y_min, y_max,
#'   area_um2, width_um, height_um), or NULL when no record is found; attr
#'   "outlines": data.frame(group, particle_id, x_px, y_px), the outline
#'   vertices in the same pixel frame
read_ldir_sam_particles <- function(path, chunk_mb = 64) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  size <- file.info(path)$size
  pat <- charToRaw(LDIR_SAM_PARTICLE_CLASS)
  con <- file(path, "rb"); on.exit(close(con), add = TRUE)
  chunk <- as.integer(chunk_mb * 1024^2); overlap <- length(pat)
  hits <- numeric(0); pos <- 0
  while (pos < size) {
    seek(con, pos)
    b <- readBin(con, "raw", n = min(chunk + overlap, size - pos))
    h <- grepRaw(pat, b, fixed = TRUE, all = TRUE)
    if (length(h)) hits <- c(hits, pos + h - 1)
    pos <- pos + chunk
  }
  hits <- unique(hits)
  if (!length(hits)) return(NULL)
  rd <- function(at, n) { seek(con, at); readBin(con, "raw", n = n) }
  int32 <- function(r, i) readBin(r[i:(i + 3)], "integer", size = 4, endian = "little")
  dbl <- function(r, i) readBin(r[i:(i + 7)], "double", size = 8, endian = "little")
  recs <- vector("list", length(hits)); outl <- vector("list", length(hits))
  for (k in seq_along(hits)) {
    p0 <- hits[k] + length(pat)
    r <- rd(p0, 512)
    i <- 1 + 4 + 16                                   # field count, GUID
    len <- 0L; shift <- 0L                            # 7-bit encoded string length
    repeat { byte <- as.integer(r[i]); i <- i + 1L
             len <- len + bitwAnd(byte, 127L) * 2^shift; shift <- shift + 7L
             if (byte < 128L) break }
    if (len <= 0 || len > 64) next
    pid <- rawToChar(r[i:(i + len - 1)]); i <- i + len
    i <- i + 4 + 8 + 8                                # int32, double, 8 bytes
    n <- int32(r, i) + 2^32 * int32(r, i + 4); i <- i + 8
    if (!is.finite(n) || n < 1 || n > 1e6) next
    rr <- rd(p0 + i - 1, 8 * n + 24)
    if (length(rr) < 8 * n + 24) next
    xy <- readBin(rr[seq_len(8 * n)], "double", size = 4, n = 2 * n, endian = "little")
    x <- xy[c(TRUE, FALSE)]; y <- xy[c(FALSE, TRUE)]
    tail <- rr[(8 * n + 1):(8 * n + 24)]
    # Area-weighted centroid of the outline (shoelace); vertex mean for a line
    x2 <- c(x[-1], x[1]); y2 <- c(y[-1], y[1]); cr <- x * y2 - x2 * y; A <- sum(cr) / 2
    cx <- if (abs(A) > 0.5) sum((x + x2) * cr) / (6 * A) else mean(x)
    cy <- if (abs(A) > 0.5) sum((y + y2) * cr) / (6 * A) else mean(y)
    recs[[k]] <- data.frame(particle_id = pid, n_points = n, x_px = cx, y_px = cy,
                            x_min = min(x), x_max = max(x), y_min = min(y), y_max = max(y),
                            area_um2 = dbl(tail, 1), width_um = dbl(tail, 9),
                            height_um = dbl(tail, 17), stringsAsFactors = FALSE)
    outl[[k]] <- list(x = x, y = y)
  }
  done <- !vapply(recs, is.null, logical(1))
  out <- do.call(rbind, recs)
  outl <- outl[done]
  if (is.null(out) || !nrow(out)) {
    log_message("  ", length(hits), " particle class names found in ", basename(path),
                " but none could be decoded (another Clarity version?)", level = "WARN")
    return(NULL)
  }
  # Groups: a new analysis starts where an ID repeats
  g <- 1L; seen <- character(0); grp <- integer(nrow(out))
  for (k in seq_len(nrow(out))) {
    if (out$particle_id[k] %in% seen) { g <- g + 1L; seen <- character(0) }
    seen <- c(seen, out$particle_id[k]); grp[k] <- g
  }
  out$group <- grp
  # The outlines (vertices, same pixel frame) as a long table
  attr(out, "outlines") <- data.frame(
    group = rep(grp, lengths(lapply(outl, `[[`, "x"))),
    particle_id = rep(out$particle_id, lengths(lapply(outl, `[[`, "x"))),
    x_px = unlist(lapply(outl, `[[`, "x")), y_px = unlist(lapply(outl, `[[`, "y")),
    stringsAsFactors = FALSE)
  out
}


#' The .sam file of an LDIR run: config$ldir_sam_path, else the only .sam
#' file next to the LDIR table. NULL when there is none or several.
find_ldir_sam <- function(config) {
  p <- config$ldir_sam_path
  if (!is.null(p) && nzchar(p)) return(if (file.exists(p)) p else NULL)
  if (is.null(config$ldir_path)) return(NULL)
  f <- list.files(dirname(config$ldir_path), pattern = "\\.sam$", full.names = TRUE,
                  ignore.case = TRUE)
  if (length(f) == 1) f else NULL
}


# The particle analysis of the .sam that describes this table: the group with
# most IDs whose area agrees within 1%; NULL (with a warning) when fewer than
# min_share of the rows fit.
.sam_best_group <- function(excel_df, sam, min_share = 0.95) {
  fit <- vapply(split(sam, sam$group), function(s) {
    k <- match(excel_df$particle_id, s$particle_id)
    sum(!is.na(k) & abs(s$area_um2[k] - excel_df$area_um2) <= 0.01 * pmax(excel_df$area_um2, 1),
        na.rm = TRUE)
  }, numeric(1))
  if (max(fit) < min_share * nrow(excel_df)) {
    log_message(sprintf("  .sam particles do not fit the LDIR table (best group: %d of %d rows with ID and area)",
                        max(fit), nrow(excel_df)), level = "WARN")
    return(NULL)
  }
  list(group = as.integer(names(fit)[which.max(fit)]), n_groups = length(fit))
}

# Shoelace area of a closed outline (pixels^2)
.outline_area_px <- function(x, y) abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y)) / 2

#' LDIR positions straight from the .sam outlines (no analysed image).
#'
#' Picks the particle analysis of the .sam whose IDs and areas match the
#' table and places each row at its own outline's centroid. The scale comes
#' from the file itself: Clarity's area (um^2) of every particle is its
#' outline's area in pixels^2 times the square of the pixel size (dataset A:
#' exactly 5.000 um/px for all 40). The frame is the one the image paths use:
#' (0, 0) at the centre of the LDIR image (the scan centre), x to the right,
#' y up, in 1-based image columns; the outline pixels are those of the LDIR
#' image, which only gives the frame's size.
#'
#' @param excel_df LDIR rows (particle_id, area_um2)
#' @param sam read_ldir_sam_particles() result
#' @param img_w,img_h LDIR image size (px)
#' @param min_share rows that must be positioned for the result to be used
#' @return The table with x_um, y_um, coord_match_cost (0), coord_source
#'   ("sam" / "none"), image_area_um2, image_feret_um, coord_join_warning; or
#'   NULL when the file does not fit. Attributes: "outlines" (particle_id,
#'   x_um, y_um), "particles" (one row per record of the group, the
#'   02_joined/ldir_image_extracted.csv table), "circle_info" (frame and
#'   scale, as the image paths record it), "scale_um_per_px"
place_ldir_by_sam <- function(excel_df, sam, img_w, img_h, min_share = 0.95) {
  if (is.null(sam) || !nrow(sam) || !is.finite(img_w) || !is.finite(img_h)) return(NULL)
  bg <- .sam_best_group(excel_df, sam, min_share)
  if (is.null(bg)) return(NULL)
  s  <- sam[sam$group == bg$group, , drop = FALSE]
  ol <- attr(sam, "outlines")
  ol <- ol[ol$group == bg$group, , drop = FALSE]
  # Pixel size from the file: sqrt(area um^2 / outline area px^2), per particle
  a_px <- vapply(split(ol, factor(ol$particle_id, levels = unique(ol$particle_id))),
                 function(p) .outline_area_px(p$x_px, p$y_px), numeric(1))
  r <- sqrt(s$area_um2 / a_px[s$particle_id])
  r <- r[is.finite(r) & r > 0]
  if (!length(r)) {
    log_message("  .sam: no particle gives a pixel size (outline areas of 0)", level = "WARN")
    return(NULL)
  }
  um_px <- stats::median(r)
  spread <- stats::mad(r) / um_px
  if (spread > 0.01)
    log_message(sprintf("  .sam pixel size varies between particles (median %.4f um/px, MAD %.1f%%)",
                        um_px, 100 * spread), level = "WARN")
  out_px <- mean(ol$x_px < 0 | ol$x_px > img_w | ol$y_px < 0 | ol$y_px > img_h)
  if (out_px > 0)
    log_message(sprintf(paste0("  %.0f%% of the .sam outline points lie outside the %d x %d px LDIR ",
                               "image: is it the image of this scan?"), 100 * out_px, img_w, img_h),
                level = "WARN")
  # 0-based column / y from the bottom -> 1-based column / row from the top ->
  # um about the image centre, y up
  to_um <- function(x_px, y_px) list(x = (x_px + 1 - img_w / 2) * um_px,
                                     y = (img_h / 2 - (img_h - y_px)) * um_px)
  feret <- vapply(split(ol, factor(ol$particle_id, levels = unique(ol$particle_id))), function(p) {
    h <- grDevices::chull(p$x_px, p$y_px)
    if (length(h) < 2) return(0)
    max(stats::dist(cbind(p$x_px[h], p$y_px[h]))) * um_px
  }, numeric(1))
  k <- match(excel_df$particle_id, s$particle_id)
  good <- !is.na(k)
  xy <- to_um(s$x_px[k], s$y_px[k])
  out <- excel_df
  out$x_um <- ifelse(good, xy$x, NA_real_)
  out$y_um <- ifelse(good, xy$y, NA_real_)
  out$coord_match_cost <- ifelse(good, 0, NA_real_)
  out$coord_source <- ifelse(good, "sam", "none")
  out$image_area_um2 <- ifelse(good, s$area_um2[k], NA_real_)
  out$image_feret_um <- ifelse(good, unname(feret[s$particle_id[k]]), NA_real_)
  out$coord_join_warning <- FALSE
  if (sum(good) < min_share * nrow(excel_df)) {
    log_message(sprintf("  .sam has outlines for only %d of %d LDIR rows -- not used",
                        sum(good), nrow(excel_df)), level = "WARN")
    return(NULL)
  }
  olu <- to_um(ol$x_px, ol$y_px)
  keep_ol <- ol$particle_id %in% out$particle_id[good]
  attr(out, "outlines") <- data.frame(particle_id = ol$particle_id[keep_ol],
                                      x_um = olu$x[keep_ol], y_um = olu$y[keep_ol],
                                      stringsAsFactors = FALSE)
  pxy <- to_um(s$x_px, s$y_px)
  attr(out, "particles") <- data.frame(
    particle_id = s$particle_id, centroid_px_x = s$x_px + 1, centroid_px_y = img_h - s$y_px,
    x_um = pxy$x, y_um = pxy$y, area_um2 = s$area_um2,
    feret_max_um = unname(feret[s$particle_id]), coord_source = "sam", stringsAsFactors = FALSE)
  attr(out, "circle_info") <- list(
    cx_px = img_w / 2, cy_px = img_h / 2, radius_px = min(img_w, img_h) / 2,
    width = img_w, height = img_h, edge_gap_px = 0, export_type = "sam",
    detected = TRUE, method = "sam", scale_um_per_px = um_px)
  attr(out, "scale_um_per_px") <- um_px
  log_message(sprintf(paste0("  LDIR positions from the .sam file: %d of %d rows placed by their own ",
                             "outline (analysis %d of %d), %.4f um/px from the file's areas"),
                      sum(good), nrow(excel_df), bg$group, bg$n_groups, um_px))
  out
}
