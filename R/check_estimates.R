# check_estimates.R

# Which point estimate each measured quantity turns into, and whether it governs
# how a peak is built or only how many candidates pass. The `kind` tells a user
# whether a distant estimate is a problem or the intended design, and it also
# fixes the end of the distribution the estimate is drawn from, the upper end
# for tolerances and the lower end for thresholds.
ESTIMATE_MAP <- list(
  ppm = list(field = "max_ppm", kind = "tolerance"),
  ppm_apex = list(field = "max_ppm_apex", kind = "tolerance"),
  mz_apex = list(field = "max_mz_apex", kind = "tolerance"),
  mz_range = list(field = "max_mz_range", kind = "tolerance"),
  width_seconds = list(field = "peakwidth", kind = "tolerance"),
  mass_shift = list(field = "align_mass_shift", kind = "tolerance"),
  rt_shift = list(field = "align_rt_shift", kind = "tolerance"),
  noise = list(field = "min_noise", kind = "threshold"),
  width_scans = list(field = "min_peak_scan", kind = "threshold"),
  height = list(field = "min_peak_height", kind = "threshold"),
  sn = list(field = "min_sn", kind = "threshold")
)

#' Compare each estimate with the median of its distribution
#'
#' `check_estimates()` shows how far each setting lies from the bulk of the
#' measurements it is read from.
#'
#' `ratio` is the estimate divided by the median for a tolerance, and the median
#' divided by the estimate for a threshold. A large ratio is expected for a
#' threshold. A large ratio for a tolerance means that a tail of poorly measured
#' zones sets it, and lowering `tolerance_quantile` in [pm_config()] narrows it.
#'
#' The `ppm` row compares the estimate with the median of `ppm_step`, the
#' distribution it is read from. The rows for `ppm_apex`, `mz_apex`,
#' `mz_range`, `mass_shift` and `rt_shift` report the value before the factors
#' and rounding of MS-DIAL and MZmine.
#' [From measurements to settings](https://wmoldham.github.io/paramounter/articles/parameters.html#checking-the-estimates)
#' explains the two kinds.
#'
#' @param params A [universal_parameters] object from [paramounter()].
#'
#' @return A data frame with one row per measured quantity and columns
#'   `quantity`, `kind` (`"tolerance"` or `"threshold"`), `estimate`, `median`
#'   and `ratio`.
#'
#' @examples
#' \donttest{
#' files <- list.files(
#'   system.file("extdata", package = "paramounter"),
#'   pattern = "\\.mzXML$",
#'   full.names = TRUE
#' )
#' params <- paramounter(files[1:2])
#' check_estimates(params)
#' }
#'
#' @export
check_estimates <- function(params) {
  check_s7(params, universal_parameters, "params")
  est <- point_estimates(params)
  d <- params@distributions
  # the ppm estimate is drawn from the step, so it is read against the step's
  # median
  d$ppm <- d$ppm_step
  quantity <- names(ESTIMATE_MAP)[lengths(d[names(ESTIMATE_MAP)]) > 0L]
  spec <- ESTIMATE_MAP[quantity]
  kind <- vapply(spec, `[[`, character(1), "kind", USE.NAMES = FALSE)
  # peakwidth is the only two-element estimate; its upper bound, the last
  # element, is the tolerance end, the one compared with the median here
  estimate <- vapply(
    spec,
    function(s) {
      value <- est[[s$field]]
      value[length(value)]
    },
    numeric(1),
    USE.NAMES = FALSE
  )
  middle <- vapply(d[quantity], stats::median, numeric(1), USE.NAMES = FALSE)
  ratio <- estimate / middle
  lower <- kind == "threshold"
  ratio[lower] <- middle[lower] / estimate[lower]
  out <- data.frame(
    quantity = quantity,
    kind = kind,
    estimate = estimate,
    median = middle,
    ratio = ratio
  )
  out[order(out$kind, -out$ratio), , drop = FALSE]
}
