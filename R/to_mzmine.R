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

#' Translate universal parameters to MZmine settings
#'
#' Converts a [universal_parameters] object into settings for MZmine 4's mass
#' detection, chromatogram builder, local minimum feature resolver and join
#' aligner. Each setting is drawn from the measurement the module compares it
#' with. We checked each in MZmine 4.11 on the shipped urine files and on
#' Orbitrap lipidomics and HILIC data, counting the features that repeat within
#' 30% RSD across replicate injections and how much of each known compound's
#' area its peak holds. The numbers below are from the urine files.
#'
#' The noise level and the minimum intensity for consecutive scans are the
#' smallest noise, the minimum absolute height is the smallest height, and the
#' minimum consecutive scans is the smallest width in scans, each rounded down.
#' They are thresholds, and a third of the noise or a tenth of the height left
#' the count unchanged.
#'
#' The scan-to-scan m/z tolerance is four times the `tolerance_quantile` of
#' each zone's largest distance from its apex mass, in ppm, with the Da part at
#' 0. The chromatogram builder grows a trace around its most intense point and
#' admits a centroid within the tolerance of that point's m/z, where `CentWave`
#' compares a centroid with the running mean of the trace. MZmine applies the
#' larger of the Da and ppm parts, and its default of 0.002 Da outweighs 5 ppm
#' below m/z 400. The factor is calibrated. The isolated zones we measure are
#' clean, while the builder traces every centroid above the noise, whose mass
#' wanders more as intensity falls. Twice the quantile found 2,330 repeatable
#' features, three and four times 2,415 and 2,393, and eight times 2,205. The
#' Orbitrap data also peaked at three to four times.
#'
#' The peak duration range runs from the narrowest to the widest base width
#' measured. The resolver drops a peak outside the range rather than merging
#' it, so both ends act as thresholds. The full range found 1,984 repeatable
#' features where the 5th to 90th percentiles [to_xcms()] uses found 1,817. On
#' the Orbitrap data the 90th-percentile upper bound dropped known lipids
#' outright, and the 5th-percentile lower bound cost the HILIC data a large
#' share of its repeatable features.
#'
#' The minimum search range is half the median base width, about the width of
#' a typical peak at half its height, which is the value MZmine's own batch
#' wizard sets. The resolver splits a peak at a local minimum only if no lower
#' point lies within the range either side. Half the 5th percentile found 3%
#' more repeatable features, but on the Orbitrap data it left more rows holding
#' a piece of a split peak and integrated the known compounds less fully.
#'
#' When the instrument shifts are available, which needs two or more files, the
#' join aligner's m/z tolerance is twice the `tolerance_quantile` of the mass
#' shift in Da, with the ppm part at 0, and its retention-time tolerance twice
#' that of the retention-time shift in minutes. The aligner compares each peak
#' with one base list's. We measure the shifts on isolated zones matched across
#' files, which spread less than the full set of peaks the aligner sees. With
#' the settings above, twice the quantile raised the count from 2,393 to 2,566,
#' and three times came within 1.3% of twice.
#'
#' Settings left out, such as the resolver's chromatographic threshold and its
#' own minimum height, are best left at MZmine's defaults. Tolerances are
#' rounded up to four decimals, the lower duration bound down.
#'
#' Together these settings found 2,504 repeatable features, against 1,817 from
#' the previous version's settings and 883 from MZmine's defaults. On the
#' Orbitrap data they found more than both, and found nearly every known
#' compound where the previous version's duration range had dropped many.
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
