# measure_file.R

# The columns of the per-zone result, as length-one prototypes. Declared once so
# the empty case matches the assembled case. Each prototype doubles as the
# `vapply` FUN.VALUE that type-checks its column as it is built.
ZOI_COLUMNS <- list(
  ppm = NA_real_,
  ppm_step = NA_real_,
  mz_diff = NA_real_,
  width_seconds = NA_real_,
  width_scans = NA_integer_,
  sn = NA_real_,
  height = NA_real_,
  reference_mz = NA_real_,
  apex_rt = NA_real_,
  isolated = NA
)

#' Assemble the collected per-zone measurements into a data frame
#'
#' Zones are collected as bare lists and turned into columns once, at the end.
#' There are tens of thousands of zones per file, and building a one-row
#' `data.frame()` for each is slow: every call deparses its own column names.
#'
#' @param rows List of per-zone named lists, each holding one value per column
#'   of `ZOI_COLUMNS`.
#'
#' @return A data frame with one row per zone and the columns of `ZOI_COLUMNS`,
#'   with zero rows when `rows` is empty.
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

#' Measure universal-parameter contributions from one file
#'
#' Runs the full measurement chain over one file's extracted per-scan peak data.
#' It bins the peaks. Then, for every mass bin with signal, it estimates the
#' noise floor and locates the zones of interest, measuring each zone's mass
#' tolerance, peak width, signal-to-noise, and height.
#'
#' [read_ms_data()] supplies its input; `aggregate_files()` consumes its output.
#'
#' The relative-tolerance (ppm) cutoff is not applied here. Every zone clearing
#' the mass-count bounds is returned, so its ppm value can enter the pooled
#' distribution the cutoff is derived from; the cutoff is applied once, across
#' all files, during aggregation. Each returned zone carries an `isolated` flag
#' from `flag_isolated_zoi()` marking whether it can seed cross-file shift
#' estimation.
#'
#' The two modes measure `width_seconds` differently. Under `legacy` it is the
#' original's, the span of the mass walk, which stops where the bin falls below
#' its noise cutoff. Otherwise it is the peak's base width at 5% of its apex,
#' from `zoi_base_width()`, and `NA` for a zone whose base was not reached.
#' `width_scans` is the span of the walk in both.
#'
#' A base width is also `NA` when 5% of the zone's height is less than
#' `width_noise_margin` times its bin's noise cutoff, both read on the bin's
#' chromatogram, which is what `find_zoi()` sees. Below that the 5% level lies
#' too close to the floor to be found: a small peak's trace drops into the floor
#' before its real base, and its width comes out too narrow. On polar Orbitrap
#' data a compound's M+1 isotope, the same peak shape at a few percent of the
#' height, measured 0.22-0.51 of the main peak's base width when its 5% level
#' was at or under the floor beside it, and 0.92-1.00 from three times above
#' it. The check comes first so the walk is skipped where it would be discarded.
#'
#' It also returns the file's mean MS1 scan interval, `mean(diff(rtime))`, the
#' number `CentWave` divides `peakwidth` by to turn it into wavelet scales.
#' Outside `legacy` its median across files floors [to_xcms()]'s lower bound.
#'
#' The mass-trace outlier settings, `min_points` and `fence` of
#' `collect_zoi_masses()`, are left at their defaults and are not exposed on
#' [pm_config].
#'
#' @param mz List with one numeric vector of m/z values per scan, as in the `mz`
#'   element returned by [read_ms_data()].
#' @param intensity List of intensities parallel to `mz`.
#' @param rtime Numeric vector of scan retention times, one per scan (the same
#'   length as `mz`).
#' @param config A [pm_config] giving the analysis settings (default
#'   `pm_config()`).
#'
#' @return A named list with `noise` (a numeric vector holding the noise cutoff
#'   of each mass bin that contained signal), `zoi` (a data frame with one row
#'   per measured zone and columns `ppm`, `ppm_step`, `mz_diff`,
#'   `width_seconds`, `width_scans`, `sn`, `height`, `reference_mz`, `apex_rt`,
#'   and `isolated`), and `scan_interval` (the mean interval between scans in
#'   seconds, `NaN` for a single scan).
#'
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
  # outside legacy the walk stops at a centroid too far out to be its ion; see
  # `collect_zoi_masses()`
  max_offset <- if (config@legacy) Inf else resolved_half_gap(mz)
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
    isolated <- flag_isolated_zoi(
      rtime[zois$apex],
      min_gap = config@isolation_gap,
      legacy_isolation = config@legacy
    )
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
        legacy_walk = config@legacy,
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
        max_masses = config@max_masses,
        legacy_scan_count = config@legacy
      )
      if (is.null(features)) {
        next
      }
      width_seconds <- if (config@legacy) {
        features$width_seconds
      } else if (0.05 * smoothed[apex] < config@width_noise_margin * noise$cutoff) {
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
