# to_msdial.R

#' @noRd
msdial_table <- function(params) {
  est <- point_estimates(params)
  require_estimates(
    est,
    c(
      mz_diff = "max_mz_diff",
      height = "min_peak_height",
      width_scans = "min_peak_scan"
    ),
    "MS-DIAL"
  )
  parameter_table(
    parameter = c(
      "mass accuracy: MS1 tolerance (Da)",
      "peak detection: minimum peak height",
      "peak detection: mass slice width (Da)",
      "peak detection: minimum peak width (scans)"
    ),
    value = c(
      est$max_mz_diff, est$min_peak_height, est$max_mz_diff, est$min_peak_scan
    ),
    est = est,
    shift_labels = c(
      "alignment: MS1 tolerance (Da)",
      "alignment: retention time tolerance (min)"
    )
  )
}

#' Translate universal parameters to MS-DIAL settings
#'
#' Converts a [universal_parameters] object into the MS-DIAL parameter values,
#' following the Paramounter method. The MS1 tolerance and mass slice width are
#' the `tolerance_quantile` (0.95) of the absolute mass tolerance, rounded up to
#' the nearest 0.01 Da. The
#' minimum peak height is the rounded-down minimum height, and the minimum peak
#' width is the rounded-down minimum width in scans.
#'
#' When the instrument shifts are available, which needs two or more files, the
#' alignment MS1 tolerance is the `tolerance_quantile` of the mass shift in Da
#' and the alignment retention-time tolerance that of the retention-time shift,
#' in minutes (both `0.95` by default; see [pm_config]), each rounded up to four
#' decimals. A shift is one feature's range across the files, and that range is
#' all the aligner needs: it matches each peak within the tolerance either side
#' of one of the feature's own peaks, so the factor of two that [to_xcms()]'s
#' grouping needs does not apply. A maximum would be set by a single far-off
#' feature. Four decimals keep the urine demo files' alignment mass tolerance
#' of 3.37 mDa as 0.0034 Da, where three would print 0.003 Da.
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
  write_table_maybe(msdial_table(params), file)
}
