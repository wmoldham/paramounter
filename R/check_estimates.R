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

#' Check how far each point estimate sits from its distribution
#'
#' Every processing parameter is drawn from one end of a measured distribution.
#' When that distribution is tight the estimate sits close to the bulk and the
#' parameter is representative. When it has a heavy tail the estimate is set by
#' the worst-measured zones in the file rather than by what the instrument can
#' do, and the resulting parameter can be far too permissive.
#'
#' This reports the gap, so you can see it before spending an hour in a peak
#' picker. `ratio` is how many times further from the median the estimate sits:
#' `estimate / median` for parameters taken from the upper end, `median /
#' estimate` for the lower end. A ratio near 1 means the estimate is typical of
#' the data. A large ratio means it is not.
#'
#' The `ppm` row reads `ppm_step`, each zone's largest step from its running
#' mean m/z, because the `ppm` estimate is drawn from `ppm_step`; its `median`
#' is the step's, not the 2 SD's.
#'
#' MZmine's and MS-DIAL's mass tolerances are drawn from `ppm_apex`, `mz_apex`
#' and `mz_range`, and their alignment tolerances from `mass_shift` and
#' `rt_shift`. Each row reports the quantile the setting starts from. The two
#' translators round some of these and widen others by a factor calibrated in
#' each program, which their help pages give.
#'
#' Read the `kind` column before acting on a large ratio, because the two kinds
#' fail differently.
#'
#' * A **tolerance** governs how a peak is built. A loose tolerance cannot be
#'   corrected later, because it widens features and splits peaks that should
#'   have merged. On Orbitrap lipidomics data a `ppm` far above the median
#'   found more chromatographic peaks and produced *fewer* features than a
#'   tighter `ppm`. When a tolerance shows a large ratio, lower [pm_config]'s
#'   `tolerance_quantile` (`width_quantile` for the peak width).
#' * A **threshold** governs how many candidates pass. A loose threshold only
#'   adds candidates, and downstream filtering removes what does not reproduce.
#'   A large ratio for a threshold is the method working as intended, and
#'   tightening a threshold lost real features when we measured it. Leave the
#'   thresholds alone unless you have evidence from your own data.
#'
#' @param params A [universal_parameters] object from [paramounter()].
#'
#' @return A data frame with one row per measured quantity and columns
#'   `quantity`, `kind` (`"tolerance"` or `"threshold"`), `estimate` (the value
#'   the settings are drawn from), `median` (of the measured distribution), and
#'   `ratio`. Quantities with no measurements are omitted.
#'
#' @examples
#' \dontrun{
#' params <- paramounter(files)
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
