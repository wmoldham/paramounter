# zoi_features.R

#' Measure universal parameters for a single zone of interest
#'
#' Converts the mass trace and scan boundaries of one zone of interest (as
#' produced by `collect_zoi_masses()`) into the per-ZOI measurements that feed
#' the universal parameters: relative mass tolerance (ppm), absolute mass
#' tolerance (Da), peak width in seconds and in scans, signal-to-noise ratio,
#' and peak height. The width in seconds is the original's, the span of the mass
#' walk; outside `legacy`, `measure_file()` replaces it with the base width from
#' `zoi_base_width()`. One validity filter is applied first, matching the original
#' Paramounter workflow: the mass vector must contain between `min_masses` and
#' `max_masses` values. The original's second filter, the ppm cutoff, is applied
#' later in `aggregate_files()`, because the cutoff is derived from the pooled
#' ppm values of every zone measured here.
#'
#' The relative mass tolerance is `sd_range * sd(masses) / reference_mz * 1e6`
#' and the absolute tolerance is `sd_range * sd(masses)`. Both describe the mass
#' fluctuation across the peak, scaled by `sd_range` (default `2`). The
#' signal-to-noise ratio is
#' `(apex_intensity - noise_mean) / noise_sd`; when `noise_sd` is zero it is
#' infinite, as in the original.
#'
#' `ppm_step` is the zone's largest step from the running mean, the quantity
#' `CentWave`'s region-of-interest step tests, and outside `legacy` the one the
#' `ppm` estimate is drawn from (`point_estimates()`); `ppm` itself stays the
#' original's 2 SD, which sets the ppm cutoff. `CentWave` (xcms `src/mzROI.c`)
#' adds a centroid to a trace only if it lies within `ppm`, of its own m/z, of
#' the trace's running mean m/z, the mean of the centroids before it, and closes
#' the trace at the first scan without one. So a mass trace stays whole only if
#' every centroid, in scan order, lies that close to the mean of those before
#' it: `max(abs(m[k] - mean(m[1:(k - 1)])) / m[k]) * 1e6` over `k >= 2`. On
#' real traces two standard deviations understate it, and more so the longer
#' the trace. On the fasting study's negative-mode plasma lipids (Orbitrap) the
#' step's 95th percentile was 4.0 ppm at every trace length, while that of 2 SD
#' fell from 3.77 under 10 masses to 2.62 at 30 or more. Drawn from 2 SD, `ppm`
#' was 4 where the traces needed 5, and `CentWave` cut short the traces that
#' wander, keeping under 0.8 of their area in 13% of the pools.
#'
#' The step needs the masses in scan order. `collect_zoi_masses()` returns the
#' apex mass, then the walk leftwards, then rightwards, so they are put back in
#' order from `apex` and `left_edge`, which needs one mass per scan of the walk.
#' That holds outside `legacy_walk`. Under it the mass that stopped the walk is
#' kept beyond its edge, so when the count does not match the span `ppm_step`
#' is `NA`; the pipeline does not read it under `legacy`.
#'
#' @param masses Numeric vector of m/z values gathered across the peak, the
#'   `masses` element from `collect_zoi_masses()`. Must be finite.
#' @param reference_mz Single positive reference m/z used to convert the mass
#'   fluctuation to ppm.
#' @param left_edge,right_edge Single integer scan indices of the leftmost and
#'   rightmost points of the peak (`left_edge <= right_edge`), from
#'   `collect_zoi_masses()`.
#' @param apex Single integer scan index of the apex, satisfying
#'   `left_edge <= apex <= right_edge`.
#' @param rtime Numeric vector of retention times per scan. Must be finite and
#'   long enough to contain `right_edge`.
#' @param apex_intensity Single non-negative intensity at the apex (the value of
#'   the smoothed extracted-ion chromatogram at `apex`).
#' @param noise_mean,noise_sd Single non-negative mean and standard deviation of
#'   the noise floor, from `estimate_noise()`.
#' @param cutoff Single non-negative noise cutoff. When it is zero the
#'   signal-to-noise ratio falls back to `apex_intensity`.
#' @param sd_range Single positive multiplier on the mass standard deviation
#'   (default `2`).
#' @param min_masses,max_masses Single positive integers bounding the number of
#'   collected masses for a zone to be measured (defaults `2` and `199`).
#' @param legacy_scan_count Single `TRUE` or `FALSE`. When `FALSE` (the default)
#'   `width_scans` is the inclusive span `right_edge - left_edge + 1`. When
#'   `TRUE` it reproduces the original, which counts `right_edge - left_edge + 2`
#'   and so overstates the span by one. [paramounter()] sets this from
#'   [pm_config]'s `legacy`.
#'
#' @return A named list with elements `reference_mz`, `apex_rt`, `ppm`,
#'   `ppm_step` (`NA` for a single mass, or when the masses are not one per
#'   scan of the span), `mz_diff` (absolute tolerance, Da), `width_seconds`,
#'   `width_scans`, `sn`, and `height`; or `NULL` if the zone fails the
#'   mass-count filter.
#'
#' @noRd
zoi_features <- function(
    masses,
    reference_mz,
    left_edge,
    right_edge,
    apex,
    rtime,
    apex_intensity,
    noise_mean,
    noise_sd,
    cutoff,
    sd_range = 2,
    min_masses = 2L,
    max_masses = 199L,
    legacy_scan_count = FALSE
) {
  check_numeric_vector(masses, "masses")
  check_numeric_vector(rtime, "rtime", allow_empty = FALSE)
  n_rt <- length(rtime)
  check_index(left_edge, "left_edge", n_rt, "rtime")
  check_index(right_edge, "right_edge", n_rt, "rtime")
  check_index(apex, "apex", n_rt, "rtime")
  if (left_edge > right_edge) {
    stop(
      "`left_edge` must not exceed `right_edge`.",
      call. = FALSE
    )
  }
  if (apex < left_edge || apex > right_edge) {
    stop(
      "`apex` must lie between `left_edge` and `right_edge`.",
      call. = FALSE
    )
  }
  check_positive_number(reference_mz, "reference_mz")
  check_nonneg_number(apex_intensity, "apex_intensity")
  check_nonneg_number(noise_mean, "noise_mean")
  check_nonneg_number(noise_sd, "noise_sd")
  check_nonneg_number(cutoff, "cutoff")
  check_positive_number(sd_range, "sd_range")
  check_count(min_masses, "min_masses")
  check_count(max_masses, "max_masses")
  if (min_masses > max_masses) {
    stop(
      "`min_masses` must not exceed `max_masses`.",
      call. = FALSE
    )
  }
  check_flag(legacy_scan_count, "legacy_scan_count")
  left_edge <- as.integer(left_edge)
  right_edge <- as.integer(right_edge)
  apex <- as.integer(apex)

  n_masses <- length(masses)
  if (n_masses < min_masses || n_masses > max_masses) {
    return(NULL)
  }
  mass_sd <- stats::sd(masses)

  list(
    reference_mz = reference_mz,
    apex_rt = rtime[apex],
    ppm = sd_range * mass_sd / reference_mz * 1e6,
    ppm_step = roi_step(masses, apex - left_edge, right_edge - left_edge + 1L),
    mz_diff = sd_range * mass_sd,
    width_seconds = rtime[right_edge] - rtime[left_edge],
    width_scans = right_edge - left_edge + if (legacy_scan_count) 2L else 1L,
    sn = if (cutoff > 0) (apex_intensity - noise_mean) / noise_sd else apex_intensity,
    height = apex_intensity
  )
}

#' The largest step of a mass trace from its running mean, in ppm
#'
#' See `zoi_features()`, which documents the quantity and why it is measured.
#'
#' @param masses Numeric vector in `collect_zoi_masses()`'s order: the apex
#'   mass, the walk leftwards, then the walk rightwards.
#' @param n_left Single non-negative integer, the number of masses walked
#'   leftwards, `apex - left_edge`.
#' @param n_scans Single positive integer, the scans the walk spans.
#'
#' @return A single number, or `NA` when `masses` holds fewer than two values
#'   or is not one per scan.
#' @noRd
roi_step <- function(masses, n_left, n_scans) {
  n <- length(masses)
  if (n < 2L || n != n_scans) {
    return(NA_real_)
  }
  m <- c(rev(masses[1L + seq_len(n_left)]), masses[1L], masses[-seq_len(1L + n_left)])
  k <- seq_len(n - 1L)
  max(abs(m[-1L] - cumsum(m)[k] / k) / m[-1L]) * 1e6
}
