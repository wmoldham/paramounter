# check_estimates.R

# Which point estimate each measured quantity turns into, and whether it governs
# how a peak is built or only how many candidates pass. The `kind` tells a user
# whether a distant estimate is a problem or the intended design, and it also
# fixes the end of the distribution the estimate is drawn from, the upper end
# for tolerances and the lower end for thresholds.
ESTIMATE_MAP <- list(
  ppm = list(field = "max_ppm", kind = "tolerance"),
  mz_diff = list(field = "max_mz_diff", kind = "tolerance"),
  width_seconds = list(field = "peakwidth", kind = "tolerance"),
  mass_shift = list(field = "max_mass_shift", kind = "tolerance"),
  rt_shift = list(field = "max_rt_shift", kind = "tolerance"),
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
#' `mz_diff` is the one exception. Its estimate is rounded up to 0.01 Da for
#' MS-DIAL, and that rounding alone puts it far above the median. On the urine
#' demo files 0.01 Da is 6.8 times the median of 1.47 mDa, and on an Orbitrap,
#' whose masses scatter less, the rounding puts it further above. Its ratio is
#' therefore computed from the value before rounding, the `tolerance_quantile`,
#' while `estimate` still shows the rounded value MS-DIAL receives. Lowering
#' `tolerance_quantile` lowers that ratio but rarely the rounded estimate.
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
#'   the translators will use), `median` (of the measured distribution), and
#'   `ratio` (for `mz_diff`, of the estimate before rounding). Quantities with
#'   no measurements are omitted.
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
  # mz_diff's estimate is rounded up to 0.01 Da, which alone puts it several
  # times above the median, so its ratio reads the value before rounding
  mz <- quantity == "mz_diff"
  if (any(mz)) {
    ratio[mz] <- tolerance_upper(d$mz_diff, params@config) / middle[mz]
  }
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
