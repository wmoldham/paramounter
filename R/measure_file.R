# measure_file.R

# The columns of the per-zone result, as length-one prototypes. Declared once so
# the empty case matches the assembled case. Each prototype doubles as the
# `vapply` FUN.VALUE that type-checks its column as it is built.
ZOI_COLUMNS <- list(
  ppm = NA_real_,
  ppm_step = NA_real_,
  mz_diff = NA_real_,
  ppm_apex = NA_real_,
  mz_apex = NA_real_,
  mz_range = NA_real_,
  width_seconds = NA_real_,
  width_scans = NA_integer_,
  sn = NA_real_,
  height = NA_real_,
  reference_mz = NA_real_,
  apex_rt = NA_real_,
  isolated = NA
)

#' Assemble the per-zone measurements into a data frame
#'
#' Builds each column once at the end, because a one-row `data.frame()` per zone
#' is slow.
#'
#' @param rows List of per-zone named lists, each holding one value per column
#'   of `ZOI_COLUMNS`.
#'
#' @return A data frame with one row per zone and the columns of `ZOI_COLUMNS`.
#' @noRd
assemble_zoi <- function(rows) {
  columns <- lapply(names(ZOI_COLUMNS), function(column) {
    if (length(rows) == 0L) {
      ZOI_COLUMNS[[column]][0]
    } else {
      vapply(rows, `[[`, ZOI_COLUMNS[[column]], column)
    }
  })
  names(columns) <- names(ZOI_COLUMNS)
  data.frame(columns)
}

#' Measure one file
#'
#' Runs steps 1 to 8 of the method on one file. It bins the centroids, and for
#' each bin it builds the chromatogram, sets the noise cutoff, finds the zones
#' of interest and flags the isolated ones. For each zone it follows the mass
#' trace and measures the zone.
#'
#' A base width is `NA` where 5% of the apex intensity is below
#' `width_noise_margin` times the noise cutoff. The ppm cutoff is not applied
#' here. `aggregate_files()` applies it once to the zones of all files.
#'
#' @param mz List with one numeric vector of m/z values per scan.
#' @param intensity List of intensities parallel to `mz`.
#' @param rtime Retention time of each scan, in seconds.
#' @param config A [pm_config].
#'
#' @return A list with three elements. `noise` holds the noise cutoff of each
#'   bin, `zoi` is a data frame with one row per zone and the columns of
#'   `ZOI_COLUMNS`, and `scan_interval` is the mean interval between scans, in
#'   seconds.
#' @noRd
measure_file <- function(mz, intensity, rtime, config = pm_config()) {
  if (!is.list(mz) || !is.list(intensity)) {
    stop("`mz` and `intensity` must be lists.", call. = FALSE)
  }
  if (length(mz) != length(intensity)) {
    stop("`mz` and `intensity` must have the same length.", call. = FALSE)
  }
  check_numeric_vector(rtime, "rtime")
  if (length(rtime) != length(mz)) {
    stop("`rtime` must have one value per scan (the same length as `mz`).", call. = FALSE)
  }
  check_s7(config, pm_config, "config")

  binned <- bin_peaks(mz, intensity, bin_width = config@bin_width)
  # the walk stops at a centroid too far out to be its ion; see
  # `collect_zoi_masses()`
  max_offset <- resolved_half_gap(mz)
  n_scans <- binned$n_scans
  # both accumulators are filled by index rather than grown with c()/append.
  # There is one noise value per bin and one row per zone, tens of thousands of
  # each, so growing them reallocates on nearly every iteration.
  n_bins <- length(binned$bins)
  noise_values <- numeric(n_bins)
  n_noise <- 0L
  rows <- vector("list", n_bins)
  n_rows <- 0L

  for (bin in binned$bins) {
    traces <- assemble_bin_traces(bin, n_scans)
    if (all(traces$eic == 0)) {
      next
    }
    smoothed <- smooth_intensity(traces$eic, config@smooth_half_window)
    noise <- estimate_noise(smoothed, config@noise_block_size, config@noise_sd_factor)
    n_noise <- n_noise + 1L
    noise_values[n_noise] <- noise$cutoff
    zois <- find_zoi(smoothed, noise$cutoff)
    n_zoi <- length(zois$apex)
    if (n_zoi == 0L) {
      next
    }
    isolated <- flag_isolated_zoi(rtime[zois$apex], min_gap = config@isolation_gap)
    for (z in seq_len(n_zoi)) {
      apex <- zois$apex[z]
      apex_peaks <- traces$int_list[[apex]]
      if (length(apex_peaks) == 0L) {
        next
      }
      reference_mz <- traces$mz_list[[apex]][which.max(apex_peaks)]
      walk <- collect_zoi_masses(
        traces$mz_list,
        traces$int_list,
        smoothed,
        noise$cutoff,
        apex,
        reference_mz,
        max_offset = max_offset
      )
      features <- zoi_features(
        walk$masses,
        reference_mz,
        walk$left_edge,
        walk$right_edge,
        apex,
        rtime,
        smoothed[apex],
        noise$noise_mean,
        noise$noise_sd,
        noise$cutoff,
        sd_range = config@mass_sd_range,
        min_masses = config@min_masses,
        max_masses = config@max_masses
      )
      if (is.null(features)) {
        next
      }
      width_seconds <- if (0.05 * smoothed[apex] < config@width_noise_margin * noise$cutoff) {
        # the 5% level is too close to the noise for the base to be found: the
        # trace would sink into the floor early and give too narrow a width
        NA_real_
      } else {
        zoi_base_width(
          traces$int_list,
          zois$start[z],
          zois$end[z],
          apex,
          rtime,
          half_window = config@smooth_half_window
        )
      }
      n_rows <- n_rows + 1L
      if (n_rows > length(rows)) {
        length(rows) <- 2L * length(rows)
      }
      rows[[n_rows]] <- list(
        ppm = features$ppm,
        ppm_step = features$ppm_step,
        mz_diff = features$mz_diff,
        ppm_apex = features$ppm_apex,
        mz_apex = features$mz_apex,
        mz_range = features$mz_range,
        width_seconds = width_seconds,
        width_scans = features$width_scans,
        sn = features$sn,
        height = features$height,
        reference_mz = reference_mz,
        apex_rt = rtime[apex],
        isolated = isolated[z]
      )
    }
  }

  list(
    noise = noise_values[seq_len(n_noise)],
    zoi = assemble_zoi(rows[seq_len(n_rows)]),
    scan_interval = mean(diff(rtime))
  )
}
