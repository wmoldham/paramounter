# to_msdial.R

#' @noRd
msdial_table <- function(params) {
  est <- point_estimates(params)
  require_estimates(
    est,
    c(
      mz_apex = "max_mz_apex",
      mz_range = "max_mz_range",
      noise = "min_noise",
      width_scans = "min_peak_scan"
    ),
    "MS-DIAL"
  )
  value <- c(
    "mass accuracy: MS1 tolerance (Da)" = round_up(est$max_mz_apex),
    "peak detection: minimum peak height" = est$min_noise,
    # the 1e-9 keeps a value on the grid from being pushed up a step
    "peak detection: mass slice width (Da)" = ceiling(est$max_mz_range * 100 - 1e-9) / 100,
    "peak detection: minimum peak width (scans)" = est$min_peak_scan
  )
  if (!is.na(est$align_mass_shift)) {
    value <- c(
      value,
      "alignment: MS1 tolerance (Da)" = round_up(3 * est$align_mass_shift),
      "alignment: retention time tolerance (min)" = round_up(3 * est$align_rt_shift / 60)
    )
  }
  parameter_table(value)
}

#' Translate universal parameters to MS-DIAL settings
#'
#' Converts a [universal_parameters] object into settings for MS-DIAL 5's
#' data collection, peak detection and alignment. Each setting is drawn from
#' the measurement MS-DIAL compares it with. We checked each in MS-DIAL 5.5 on
#' the shipped urine files and on Orbitrap lipidomics and HILIC data, counting
#' the features that repeat within 30% RSD across replicate injections and how
#' much of each known compound's area its peak holds. The numbers below are
#' from the urine files.
#'
#' The MS1 tolerance is the `tolerance_quantile` of each zone's largest
#' distance from its apex mass, in Da, rounded up to four decimals. MS-DIAL
#' re-extracts each peak at its apex centroid plus or minus this tolerance.
#' It found 3,320 repeatable features where the 0.01 Da of the original's rule
#' found 3,281, and it found more on the Orbitrap data as well.
#'
#' The mass slice width is the `tolerance_quantile` of each zone's full m/z
#' span, rounded up to 0.01 Da. MS-DIAL builds its chromatograms in windows
#' that reach the slice width either side of a centre and are stepped by the
#' width, so an ion lies whole in one window when its span is no wider. The
#' unrounded quantile did no better than 0.01 Da and needs more slices. Widths
#' of 0.005 and 0.02 Da came within 2.5% of 0.01 Da, and MS-DIAL's default of
#' 0.1 Da lost 24%.
#'
#' The minimum peak height is the smallest noise, rounded down. MS-DIAL
#' compares it with the apex minus the higher of the peak's two edges, which
#' is much smaller than the smallest zone's height the original used. The
#' smallest noise found 18% more repeatable features than the smallest height,
#' and three times the noise 36% fewer. On the Orbitrap data known compounds
#' kept their share of area, though more of them were split in two.
#'
#' The minimum peak width is the smallest width in scans, rounded down. It
#' changes little, because MS-DIAL drops peaks of four points or fewer whatever
#' the setting.
#'
#' When the instrument shifts are available, which needs two or more files, the
#' alignment MS1 tolerance is three times the `tolerance_quantile` of the mass
#' shift in Da, and the retention-time tolerance three times that of the
#' retention-time shift in minutes, each rounded up to four decimals. MS-DIAL
#' compares each peak with the reference file's and scores the match with a
#' Gaussian as wide as the tolerance. We measure the shifts on isolated zones
#' matched across files, which spread less than the full set of peaks MS-DIAL
#' aligns. The quantile itself found 3,281 repeatable features, twice it 3,794,
#' three times 3,864 and four times 3,880. We chose three times because at four
#' the retention-time window on HILIC data grew wide enough to merge isomers, a
#' cost these counts cannot show.
#'
#' MS-DIAL also cuts every peak at 20 points either side of its apex, and no
#' setting reaches this limit. On Orbitrap HILIC data, known compounds wider
#' than 41 scans were integrated to less than 80% of their area more often than
#' narrower ones. `to_msdial()` therefore warns when the upper peak-width bound
#' [to_xcms()] uses spans more than 41 median scan intervals.
#'
#' Together these settings found 4,633 repeatable features, against 3,281 from
#' the previous version's settings and 1,910 from MS-DIAL's defaults. On the
#' Orbitrap data they found more than both.
#'
#' @param params A [universal_parameters] object from [paramounter()].
#' @param file Optional path; when given, the table is also written there as CSV.
#'
#' @return A data frame with columns `parameter` and `value`, the MS-DIAL
#'   settings to enter.
#'
#' @examples
#' \dontrun{
#' params <- paramounter(files)
#' to_msdial(params, file = "msdial_parameters.csv")
#' }
#'
#' @export
to_msdial <- function(params, file = NULL) {
  check_s7(params, universal_parameters, "params")
  table <- msdial_table(params)
  wide <- point_estimates(params)$peakwidth[2]
  interval <- params@distributions$scan_interval
  if (!is.na(wide) && length(interval) > 0L && wide / stats::median(interval) > 41) {
    warning(
      sprintf(
        "Peaks here run to %.0f scans, and MS-DIAL cuts every peak at 41 (20 either side of the apex): expect the widest to lose their tails.",
        wide / stats::median(interval)
      ),
      call. = FALSE
    )
  }
  write_table_maybe(table, file)
}
