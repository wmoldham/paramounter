# pm_config.R

#' Build a property validator from a `check_*` function
#'
#' Every `pm_config` property validates the same way: run a `check_*` helper and
#' return the `NULL`-or-string form S7 expects. Without this, every property
#' carried its own copy of that closure.
#'
#' The property name is still passed as a string, because an S7 validator
#' receives only the value and has no way to learn which property it guards.
#'
#' @param check A `check_*` function taking `(value, name)`.
#' @param name The property name, used in the error message.
#'
#' @return A validator function suitable for `new_property()`.
#' @noRd
# Must stay above the pm_config roxygen block. A helper placed between that block
# and new_class() merges the two, and this @noRd then suppresses the class's own
# help page.
checked <- function(check, name) {
  force(check)
  force(name)
  function(value) as_message(check(value, name))
}

#' Configuration for a Paramounter analysis
#'
#' Bundles every setting that controls parameter estimation into one validated
#' object, which the analysis threads through to each step. The measurement
#' settings default to the published Paramounter values. The settings that
#' choose which zones a tolerance is measured on, and where in each distribution
#' a parameter is drawn from, were set on Orbitrap lipidomics and HILIC data and
#' on Q-TOF data; each argument below gives the evidence.
#'
#' @param bin_width Single positive number. The width of the mass bins, in Da
#'   (default `0.05`).
#' @param smooth_half_window Single non-negative integer. The half-window of the
#'   moving average applied to each chromatogram (default `0`, no smoothing).
#' @param noise_block_size Single positive integer. The noise estimate walks the
#'   sorted intensities this many at a time (default `10`).
#' @param noise_sd_factor Single non-negative number. How many standard
#'   deviations above the running mean an intensity must sit to count as signal
#'   rather than noise (default `3`).
#' @param mass_sd_range Single positive number. The mass tolerance reported for a
#'   zone, `ppm` and `mz_diff`, is this many standard deviations of its
#'   collected masses (default `2`). The zone's `ppm` sets the ppm cutoff. The
#'   `ppm` estimate is drawn instead from `ppm_step`, each zone's largest
#'   distance from the mean m/z of the centroids before it, because `CentWave`
#'   adds a centroid to a mass trace only within `ppm` of that mean. This
#'   setting does not scale `ppm_step`.
#' @param ppm_cutoff Single positive number. Zones whose relative mass tolerance
#'   reaches this value are discarded as noise. `NULL`, the default, takes the
#'   cutoff from the data at `ppm_quantile` instead.
#' @param ppm_quantile Single number in `(0, 1]`. The quantile of the pooled ppm
#'   distribution used as the cutoff when `ppm_cutoff` is `NULL` (default
#'   `0.95`).
#' @param min_masses,max_masses Single positive integers bounding how many masses
#'   a zone must contain to be measured (defaults `2` and `199`).
#' @param isolation_gap Single non-negative number. The retention-time
#'   separation, in seconds, a zone needs from its neighbours to count as
#'   isolated (default `300`, five minutes). It also caps the peak widths
#'   `peakwidth` is drawn from, because on Orbitrap lipidomics and HILIC data
#'   the zones wider than the gap were mostly baseline plateaus rather than
#'   peaks.
#' @param match_mz_tol,match_rt_tol Single positive numbers. The half-windows for
#'   matching zones across files: m/z in Da, retention time in seconds (defaults
#'   `0.015` and `30`).
#' @param trim Single number in `(0, 1]`. The fraction kept of each *threshold*
#'   distribution, `noise`, `width_scans`, `sn` and `height`. The rest is
#'   dropped from one end, whichever is opposite the statistic that quantity is
#'   summarised by (default `0.97`). The tolerance distributions are not
#'   trimmed, because their quantile already sets the tail aside.
#' @param tolerance_quantile Single number in `(0, 1]`. The position taken from
#'   each *tolerance* distribution, `ppm_step` and `mz_diff` (default `0.95`).
#'   The lower peak-width bound is taken at `1 - tolerance_quantile`, the upper
#'   at `width_quantile`.
#'
#'   The split matters because the two kinds of parameter fail differently. A
#'   loose threshold only lets more candidates through, and downstream filtering
#'   removes what does not reproduce. A loose tolerance changes how peaks are
#'   built, which cannot be undone later. On Orbitrap lipidomics data an
#'   over-wide `ppm` found many more chromatographic peaks and returned *fewer*
#'   features. Lower `tolerance_quantile` when [check_estimates()] shows a
#'   tolerance estimate sitting far above the bulk of its distribution.
#'
#'   The quantile is taken directly from the untrimmed distribution rather than
#'   stacked on `trim`. Stacked, the two would compose, and trimming to `0.97`
#'   and then taking `0.95` of what remains lands at `0.9215`, not `0.95`.
#' @param tolerance_isolated Single `TRUE` or `FALSE`. When `TRUE`, the
#'   *tolerance* distributions `ppm`, `ppm_step` and `mz_diff` are measured only
#'   on isolated zones, those with no neighbour in the same mass bin within
#'   `isolation_gap` (default `TRUE`; `FALSE` measures every zone). Peak widths
#'   do not use it; see `width_noise_margin`.
#' @param tolerance_min_scans Single positive integer. The *tolerance*
#'   distributions are measured only on zones at least this many scans wide
#'   (default `5L`; `1L` measures every zone). The same minimum applies to the zones matched
#'   across files for the instrument shifts (`mass_shift`, `rt_shift`), which
#'   are tolerances too and are always measured on isolated zones.
#'
#'   `tolerance_isolated` and `tolerance_min_scans` answer the same problem and
#'   are meant to be used together. On some data most measured zones are not
#'   chromatographic peaks at all. On an Orbitrap HILIC run the median zone was
#'   only a couple of scans wide, few zones were isolated, and these blips set
#'   the tolerances. Their 95th-percentile `ppm` was high in every intensity
#'   decile, so no quantile rescued it. The upper peak-width bound sat barely
#'   above the median width of a real peak, so nearly half the real peaks were
#'   wider than the bound and `CentWave` split them. Restricted to isolated
#'   zones at least 5 scans wide, the same file gave a far lower `ppm` and a
#'   width range that spanned the real peaks (by the width rule of the time,
#'   before the base width). Isolation alone was not enough, because an
#'   isolated blip of two scans is still a blip.
#'
#'   Both settings are therefore on by default. On Orbitrap lipidomics data the
#'   zones measured without either setting were also mostly blips. They gave a
#'   `ppm` well above the scatter of the known compounds, and a `peakwidth` far
#'   narrower than most known compounds' base widths. The isolated zones of at
#'   least 5 scans gave a `ppm` that kept nearly all of every known compound's
#'   area.
#'
#'   Only tolerances are restricted. The *threshold* distributions (`noise`,
#'   `sn`, `height`, `width_scans`) keep every zone, because a loose threshold is
#'   recoverable downstream and a loose tolerance is not; see
#'   `tolerance_quantile`. Use [check_estimates()] to see whether a tolerance is
#'   being set by the bulk of its distribution or by its tail.
#'
#'   Peak widths no longer use isolation (see `width_noise_margin`) but keep
#'   the scan minimum.
#' @param width_noise_margin Single non-negative number. A zone's base width, at
#'   5% of its apex, is measured only where that 5% level is at least this many
#'   times its bin's noise cutoff (default `3`; `0` measures every zone whose
#'   base is reached). Every zone of at least `tolerance_min_scans` scans whose
#'   width was measured, isolated or not, then enters the distribution
#'   `peakwidth` is drawn from.
#'
#'   Too near the noise, a small peak's trace drops into the floor before its
#'   real base, and its width comes out too narrow. On Orbitrap HILIC data a
#'   compound's M+1 isotope, which has the compound's peak shape at a few
#'   percent of its height, measured well short of the main peak's base width
#'   when the isotope's 5% level was at or under the floor, and close to the
#'   full width when that level stood three times above the floor. Isolation,
#'   which chose these zones before, fails on a crowded run. On a HILIC run
#'   nearly every real peak has a neighbour within `isolation_gap`, so the
#'   isolated zones were the void and the column wash, and they set too high a
#'   lower bound. With the margin at 3, the lower bound came close to the 5th
#'   percentile of the known compounds' base widths on Orbitrap lipidomics and
#'   HILIC data in both polarities.
#' @param width_quantile Single number in `(0, 1]`. The quantile of the base
#'   widths the upper peak-width bound is drawn at (default `0.9`).
#'
#'   It sits below `tolerance_quantile` because the top of the width
#'   distribution is not the widest peaks. Some measured zones hold two
#'   resolved peaks at one mass, spanned as one, and on Orbitrap lipidomics
#'   data many of the zones wider than the widest known compound were of this
#'   kind. No threshold on the valley between the two peaks separated these
#'   zones cleanly. `CentWave` also needs less than the widest peak. On
#'   Orbitrap lipidomics and HILIC data the area integrated for the known
#'   compounds rarely changed between the 75th, 90th and 95th percentiles. A
#'   few compounds needed the 90th, and at the 95th a few were integrated past
#'   their own base. The bound does set the runtime, because the higher it is,
#'   the more wavelet scales `CentWave` transforms every mass trace at, and the
#'   further it pads the trace. The 95th percentile ran longer than the 90th
#'   and found more duplicate peaks.
#'
#' @return A `pm_config` object.
#'
#' @include validate.R
#'
#' @examples
#' pm_config()
#' pm_config(bin_width = 0.02, smooth_half_window = 4L)
#' pm_config(ppm_cutoff = 20) # fixed ppm cutoff instead of automatic
#'
#' @export
pm_config <- new_class(
  "pm_config",
  # class_any throughout: the check_* helpers do the type work and give better
  # messages than S7's own class dispatch would
  properties = list(
    bin_width = new_property(
      class_any,
      default = 0.05,
      validator = checked(check_positive_number, "bin_width")
    ),
    smooth_half_window = new_property(
      class_any,
      default = 0L,
      validator = checked(check_nonneg_integer, "smooth_half_window")
    ),
    noise_block_size = new_property(
      class_any,
      default = 10L,
      validator = checked(check_count, "noise_block_size")
    ),
    noise_sd_factor = new_property(
      class_any,
      default = 3,
      validator = checked(check_nonneg_number, "noise_sd_factor")
    ),
    mass_sd_range = new_property(
      class_any,
      default = 2,
      validator = checked(check_positive_number, "mass_sd_range")
    ),
    # the only optional setting: NULL means "derive the cutoff from the data"
    ppm_cutoff = new_property(
      class_any,
      default = NULL,
      validator = checked(
        function(value, name) {
          if (!is.null(value)) check_positive_number(value, name)
        },
        "ppm_cutoff"
      )
    ),
    ppm_quantile = new_property(
      class_any,
      default = 0.95,
      validator = checked(check_unit_fraction, "ppm_quantile")
    ),
    min_masses = new_property(
      class_any,
      default = 2L,
      validator = checked(check_count, "min_masses")
    ),
    max_masses = new_property(
      class_any,
      default = 199L,
      validator = checked(check_count, "max_masses")
    ),
    isolation_gap = new_property(
      class_any,
      default = 300,
      validator = checked(check_nonneg_number, "isolation_gap")
    ),
    match_mz_tol = new_property(
      class_any,
      default = 0.015,
      validator = checked(check_positive_number, "match_mz_tol")
    ),
    match_rt_tol = new_property(
      class_any,
      default = 30,
      validator = checked(check_positive_number, "match_rt_tol")
    ),
    trim = new_property(
      class_any,
      default = 0.97,
      validator = checked(check_unit_fraction, "trim")
    ),
    tolerance_quantile = new_property(
      class_any,
      default = 0.95,
      validator = checked(check_unit_fraction, "tolerance_quantile")
    ),
    tolerance_isolated = new_property(
      class_any,
      default = TRUE,
      validator = checked(check_flag, "tolerance_isolated")
    ),
    tolerance_min_scans = new_property(
      class_any,
      default = 5L,
      validator = checked(check_count, "tolerance_min_scans")
    ),
    width_noise_margin = new_property(
      class_any,
      default = 3,
      validator = checked(check_nonneg_number, "width_noise_margin")
    ),
    width_quantile = new_property(
      class_any,
      default = 0.9,
      validator = checked(check_unit_fraction, "width_quantile")
    )
  ),
  validator = function(self) {
    if (is.numeric(self@min_masses) &&
        is.numeric(self@max_masses) &&
        length(self@min_masses) == 1L &&
        length(self@max_masses) == 1L &&
        isTRUE(self@min_masses > self@max_masses)) {
      "`min_masses` must not exceed `max_masses`."
    } else {
      NULL
    }
  }
)

#' @importFrom S7 method
method(print, pm_config) <- function(x, ...) {
  cat("<pm_config>\n")
  for (name in names(S7::props(x))) {
    value <- S7::prop(x, name)
    cat(sprintf("  %-20s %s\n", name, if (is.null(value)) "auto" else format(value)))
  }
  invisible(x)
}
