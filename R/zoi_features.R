# zoi_features.R

#' Measure one zone
#'
#' Step 7 of the method. Reduces the mass trace of one zone to its
#' measurements. A zone whose trace holds fewer than `min_masses` or more than
#' `max_masses` masses returns `NULL`.
#'
#' | measurement | calculation |
#' |---|---|
#' | `ppm` | `sd_range * sd(masses) / reference_mz * 1e6` |
#' | `mz_diff` | `sd_range * sd(masses)` |
#' | `ppm_step` | the largest distance, in ppm, of a mass from the mean of the masses before it in scan order |
#' | `mz_apex` | `max(abs(masses - masses[1]))`, the largest distance from the apex mass |
#' | `ppm_apex` | `mz_apex / reference_mz * 1e6` |
#' | `mz_range` | `max(masses) - min(masses)` |
#' | `width_scans` | `right_edge - left_edge + 1` |
#' | `sn` | `(apex_intensity - noise_mean) / noise_sd` |
#' | `height` | `apex_intensity` |
#'
#' `ppm_step` matches the test of centWave, which adds a centroid to a trace
#' only within `ppm` of the trace's running mean m/z (xcms `src/mzROI.c`).
#' `mz_apex` matches MZmine and MS-DIAL, which compare a centroid with the apex
#' mass (`startNewChromatogramLimitMzRanges()` in MZmine and
#' `GetRecalculatedChromPeakFeaturesByMs1MsTolerance()` in MS-DIAL).
#'
#' @param masses The recorded m/z values from `collect_zoi_masses()`.
#' @param reference_mz The m/z of the most intense centroid at the apex.
#' @param left_edge,right_edge First and last scans of the walk.
#' @param apex Scan index of the apex.
#' @param rtime Retention time of each scan.
#' @param apex_intensity Intensity of the smoothed chromatogram at the apex.
#' @param noise_mean,noise_sd Mean and standard deviation of the noise, from
#'   `estimate_noise()`.
#' @param cutoff The noise cutoff. When it is zero, `sn` is `apex_intensity`.
#' @param sd_range Number of standard deviations in `ppm` and `mz_diff`.
#' @param min_masses,max_masses Fewest and most masses a zone may hold.
#'
#' @return A named list with `reference_mz`, `apex_rt` and the measurements in
#'   the table, or `NULL`.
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
    max_masses = 199L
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
  left_edge <- as.integer(left_edge)
  right_edge <- as.integer(right_edge)
  apex <- as.integer(apex)

  n_masses <- length(masses)
  if (n_masses < min_masses || n_masses > max_masses) {
    return(NULL)
  }
  mass_sd <- stats::sd(masses)
  apex_distance <- max(abs(masses - masses[1L]))

  list(
    reference_mz = reference_mz,
    apex_rt = rtime[apex],
    ppm = sd_range * mass_sd / reference_mz * 1e6,
    ppm_step = roi_step(masses, apex - left_edge, right_edge - left_edge + 1L),
    mz_diff = sd_range * mass_sd,
    ppm_apex = apex_distance / reference_mz * 1e6,
    mz_apex = apex_distance,
    mz_range = max(masses) - min(masses),
    width_scans = right_edge - left_edge + 1L,
    sn = if (cutoff > 0) (apex_intensity - noise_mean) / noise_sd else apex_intensity,
    height = apex_intensity
  )
}

#' The largest step of a mass trace from its running mean, in ppm
#'
#' Puts the masses back in scan order and returns the largest distance of a mass
#' from the mean of the masses before it.
#'
#' @param masses Masses in the order of `collect_zoi_masses()`.
#' @param n_left Number of masses walked leftward, `apex - left_edge`.
#' @param n_scans Number of scans the walk spans.
#'
#' @return A single number, or `NA` when `masses` holds fewer than two values or
#'   not one per scan.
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
