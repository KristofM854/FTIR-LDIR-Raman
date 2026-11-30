# Size agreement statistics (R/size_agreement.R): Bland-Altman on the log
# ratio, proportional bias, Lin's CCC on log sizes.

sys.source(file.path(REPO_ROOT, "R", "detection_rates.R"), envir = globalenv())
sys.source(file.path(REPO_ROOT, "R", "size_agreement.R"), envir = globalenv())

# Synthetic pairs: true sizes log-uniform 20-400 um, instrument a reads 1.10x
# instrument b, each with independent log-normal noise of sd 0.10 (log scale)
.synthetic_sizes <- function(n = 4000, ratio = 1.10, sd_each = 0.10, seed = 1) {
  set.seed(seed)
  true <- exp(stats::runif(n, log(20), log(400)))
  list(a = true * ratio * exp(stats::rnorm(n, 0, sd_each)),
       b = true * exp(stats::rnorm(n, 0, sd_each)))
}

test_that("a known 1.10 ratio and known log-normal noise are recovered", {
  s <- .synthetic_sizes()
  st <- size_agreement_stats(s$a, s$b, boot = 200)
  sd_d <- sqrt(2) * 0.10                     # sd of the log ratio
  expect_equal(st$n, 4000L)
  expect_equal(st$gmr, 1.10, tolerance = 0.01)
  expect_true(st$gmr_ci_low < 1.10 && st$gmr_ci_high > 1.10)
  expect_equal(st$sd_log_ratio, sd_d, tolerance = 0.03)
  expect_equal(st$loa_low_ratio,  1.10 * exp(-1.96 * sd_d), tolerance = 0.02)
  expect_equal(st$loa_high_ratio, 1.10 * exp( 1.96 * sd_d), tolerance = 0.02)
  # No proportional bias by construction
  expect_true(st$prop_slope_ci_low < 0 && st$prop_slope_ci_high > 0)
  # Lin's CCC on log sizes: 2 cov / (var a + var b + bias^2)
  v_true <- (log(400) - log(20))^2 / 12
  ccc_exp <- 2 * v_true / (2 * (v_true + 0.01) + log(1.10)^2)
  expect_equal(st$ccc_log, ccc_exp, tolerance = 0.01)
  expect_true(st$ccc_ci_low <= st$ccc_log && st$ccc_ci_high >= st$ccc_log)
})

test_that("a size-dependent ratio shows as proportional bias", {
  set.seed(2)
  b <- exp(stats::runif(500, log(20), log(400)))
  a <- b^1.2 * exp(stats::rnorm(500, 0, 0.05))   # d = 0.2 log b + noise
  st <- size_agreement_stats(a, b, boot = 0)
  expect_true(st$prop_slope_p < 1e-6)
  expect_equal(st$prop_slope, 0.2 / 1.1, tolerance = 0.03)  # slope on the mean of the logs
})

test_that("identical sizes give a ratio of 1 without a regression warning", {
  x <- c(25, 60, 120, 300)
  expect_silent(st <- size_agreement_stats(x, x, boot = 20))
  expect_identical(c(st$gmr, st$loa_low_ratio, st$loa_high_ratio), c(1, 1, 1))
  expect_equal(st$prop_slope, 0)
  expect_true(is.na(st$prop_slope_p))
  expect_equal(st$ccc_log, 1)
})

test_that("results are deterministic and leave the caller's random stream alone", {
  s <- .synthetic_sizes(n = 300, seed = 3)
  set.seed(99); before <- stats::runif(1)
  set.seed(99)
  r1 <- size_agreement_stats(s$a, s$b)
  after <- stats::runif(1)
  r2 <- size_agreement_stats(s$a, s$b)
  expect_identical(r1, r2)
  expect_identical(before, after)
})

test_that("primary pairs of a matched table give one row per pair, metric and size class", {
  s <- .synthetic_sizes(n = 60, seed = 4)
  m <- data.frame(match_id = 1:62, pair_type = c(rep("primary", 60), "additional", "additional"),
                  ldir_particle_id = 1:62, ldir_feret_max_um = c(s$a, 1, 1),
                  ldir_area_um2 = c(pi / 4 * (s$a * 0.8)^2, 1, 1),
                  raman_particle_id = 1:62, raman_feret_max_um = c(s$b, 500, 500),
                  raman_area_um2 = NA_real_)
  cfg <- list(match_max_size_ratio = 5)
  sa <- size_agreement(list(ldir_raman = m), cfg, boot = 50)
  # Raman reports no area: no CE rows
  expect_identical(unique(sa$metric), "feret_max")
  expect_identical(sa$size_class, c(DETECTION_SIZE_LABELS, "all sizes"))
  expect_identical(sa$n[sa$size_class == "all sizes"], 60L)   # additional pairs left out
  expect_identical(sum(sa$n[sa$size_class != "all sizes"]),
                   sum(sqrt(s$a * s$b) >= 20))
  expect_true(all(sa$max_size_ratio == 5))
  expect_true(all(grepl("truncated", sa$note)))
  expect_identical(c(sa$instrument_a[1], sa$instrument_b[1]), c("ldir", "raman"))

  # CE diameter where both report an area
  m$raman_area_um2 <- c(pi / 4 * (s$b * 0.8)^2, 1, 1)
  sa2 <- size_agreement(list(ldir_raman = m), cfg, boot = 50)
  ce <- sa2[sa2$metric == "ce_diameter" & sa2$size_class == "all sizes", ]
  fe <- sa2[sa2$metric == "feret_max" & sa2$size_class == "all sizes", ]
  expect_equal(ce$gmr, fe$gmr, tolerance = 1e-12)       # CE = 0.8 x Feret on both sides

  # Fewer than three pairs in a class: n only
  small <- sa[sa$n < 3, ]
  expect_true(all(is.na(small$gmr) & is.na(small$ccc_log)))
})

test_that("the Bland-Altman plot is drawn with ratio labels on the y-axis", {
  s <- .synthetic_sizes(n = 100, seed = 5)
  m <- data.frame(pair_type = "primary",
                  ftir_particle_id = 1:100, ftir_feret_max_um = s$a,
                  raman_particle_id = 1:100, raman_feret_max_um = s$b)
  matches <- list(ftir_perkin_raman = m)
  sa <- size_agreement(matches, list(match_max_size_ratio = 5), boot = 50)
  pl <- size_agreement_plots(matches, sa)
  expect_identical(names(pl), "size_agreement_ftir_perkin_raman")
  g <- pl[[1]]
  expect_s3_class(g, "ggplot")
  expect_match(g$labels$y, "ratio", ignore.case = TRUE)
  b <- ggplot2::ggplot_build(g)
  expect_true(any(b$layout$panel_params[[1]]$y$get_labels() %in% "1"))
  f <- withr::local_tempfile(fileext = ".png")
  expect_silent(ggplot2::ggsave(f, g, width = 7, height = 5, dpi = 50))
})
