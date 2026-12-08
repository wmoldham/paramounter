# to_mzmine.R

#' @noRd
mzmine_table <- function(params) {
  est <- point_estimates(params)
  require_estimates(
    est,
    c(
      noise = "min_noise",
      width_scans = "min_peak_scan",
      height = "min_peak_height",
      ppm = "max_ppm",
      width_seconds = "peakwidth"
    ),
    "MZmine"
  )
  parameter_table(
    parameter = c(
      "mass detection: noise level",
      "ADAP chromatogram builder: min group size (scans)",
      "ADAP chromatogram builder: group intensity threshold",
      "ADAP chromatogram builder: min highest intensity",
      "ADAP chromatogram builder: m/z tolerance (ppm)",
      "chromatogram deconvolution: peak duration min (min)",
      "chromatogram deconvolution: peak duration max (min)"
    ),
    value = c(
      est$min_noise, est$min_peak_scan, est$min_noise, est$min_peak_height,
      est$max_ppm, est$peakwidth[1] / 60, est$peakwidth[2] / 60
    ),
    est = est,
    shift_labels = c(
      "alignment: m/z tolerance (Da)",
      "alignment: RT tolerance (min)"
    )
  )
}

#' Translate universal parameters to MZmine settings
#'
#' Converts a [universal_parameters] object into the MZmine parameter values,
#' following the Paramounter method. The mass-detection noise level and the ADAP
#' group intensity threshold are the rounded-down minimum noise. The minimum
#' group size is the rounded-down minimum width in scans, and the minimum highest
#' intensity the rounded-down minimum height. The m/z tolerance is the `ppm`
#' [to_xcms()] uses, and the peak-duration range is the peak-width bounds in
#' minutes, without the floor of 12 MS1 scans that [to_xcms()] puts under the
#' lower bound.
#'
#' When the instrument shifts are available, which needs two or more files, the
#' alignment m/z tolerance is the `tolerance_quantile` of the mass shift in Da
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
#' @return A data frame with columns `parameter` and `value`, the MZmine
#'   settings to enter.
#'
#' @examples
#' \dontrun{
#' params <- paramounter(files)
#' to_mzmine(params, file = "mzmine_parameters.csv")
#' }
#'
#' @export
to_mzmine <- function(params, file = NULL) {
  check_s7(params, universal_parameters, "params")
  write_table_maybe(mzmine_table(params), file)
}
