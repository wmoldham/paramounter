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
      ppm_apex = "max_ppm_apex",
      width_seconds = "width_range"
    ),
    "MZmine"
  )
  value <- c(
    "Mass detection: noise level" = est$min_noise,
    "Chromatogram builder: minimum consecutive scans" = est$min_peak_scan,
    "Chromatogram builder: minimum intensity for consecutive scans" = est$min_noise,
    "Chromatogram builder: minimum absolute height" = est$min_peak_height,
    # MZmine tests max(abs, ppm): any abs part would override the ppm one
    "Chromatogram builder: m/z tolerance scan-to-scan (Da)" = 0,
    "Chromatogram builder: m/z tolerance scan-to-scan (ppm)" = round_up(4 * est$max_ppm_apex),
    "Local minimum feature resolver: minimum search range RT (min)" = round_up(est$median_width / 2 / 60),
    "Local minimum feature resolver: peak duration min (min)" = round_down(est$width_range[1] / 60),
    "Local minimum feature resolver: peak duration max (min)" = round_up(est$width_range[2] / 60)
  )
  if (!is.na(est$align_mass_shift)) {
    value <- c(
      value,
      "Join aligner: m/z tolerance (Da)" = round_up(2 * est$align_mass_shift),
      "Join aligner: m/z tolerance (ppm)" = 0,
      "Join aligner: retention time tolerance (min)" = round_up(2 * est$align_rt_shift / 60)
    )
  }
  parameter_table(value)
}

#' Translate the measurements into MZmine settings
#'
#' `to_mzmine()` returns settings for the mass detection, chromatogram builder,
#' local minimum feature resolver and join aligner of MZmine 4. Enter the values
#' in MZmine by hand. Settings not in the table stay at MZmine's defaults.
#'
#' | MZmine setting | value |
#' |---|---|
#' | noise level, minimum intensity for consecutive scans | smallest `noise` |
#' | minimum absolute height | smallest `height` |
#' | minimum consecutive scans | smallest `width_scans` |
#' | scan-to-scan m/z tolerance | 4 × `tolerance_quantile` of `ppm_apex`, with 0 Da |
#' | peak duration range | narrowest to widest `width_seconds` |
#' | minimum search range | half the median `width_seconds` |
#' | join aligner m/z tolerance | 2 × `tolerance_quantile` of `mass_shift`, with 0 ppm |
#' | join aligner retention time tolerance | 2 × `tolerance_quantile` of `rt_shift` |
#'
#' Tolerances are rounded up to four decimals, and the lower duration bound
#' down. The join aligner tolerances need two or more files.
#' [From measurements to settings](https://wmoldham.github.io/paramounter/articles/parameters.html#ms-dial-and-mzmine)
#' gives the evidence for each value.
#'
#' @param params A [universal_parameters] object from [paramounter()].
#' @param file Optional path. If given, the table is also written there as CSV.
#'
#' @return A data frame with columns `parameter` and `value`.
#'
#' @examples
#' \donttest{
#' files <- list.files(
#'   system.file("extdata", package = "paramounter"),
#'   pattern = "\\.mzXML$",
#'   full.names = TRUE
#' )
#' params <- paramounter(files[1:2])
#' to_mzmine(params)
#' }
#'
#' @export
to_mzmine <- function(params, file = NULL) {
  check_s7(params, universal_parameters, "params")
  write_table_maybe(mzmine_table(params), file)
}
