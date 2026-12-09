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

#' Translate the measurements into MS-DIAL settings
#'
#' `to_msdial()` returns settings for the data collection, peak detection and
#' alignment of MS-DIAL 5. Enter the values in MS-DIAL by hand.
#'
#' | MS-DIAL setting | value |
#' |---|---|
#' | MS1 tolerance | `tolerance_quantile` of `mz_apex` |
#' | mass slice width | `tolerance_quantile` of `mz_range`, rounded up to 0.01 Da |
#' | minimum peak height | smallest `noise` |
#' | minimum peak width | smallest `width_scans` |
#' | alignment MS1 tolerance | 3 × `tolerance_quantile` of `mass_shift` |
#' | alignment retention time tolerance | 3 × `tolerance_quantile` of `rt_shift` |
#'
#' The tolerances other than the slice width are rounded up to four decimals.
#' The alignment
#' tolerances need two or more files. MS-DIAL cuts every peak at 20 scans on
#' either side of its apex, so `to_msdial()` warns when the upper `peakwidth`
#' bound spans more than 41 scans.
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
#' to_msdial(params)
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
