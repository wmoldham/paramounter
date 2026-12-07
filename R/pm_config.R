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
#' object, which the analysis threads through to each step. The numeric settings
#' default to the published Paramounter values, so `pm_config()` returns the
#' standard configuration. The exception is `legacy`, which defaults to `FALSE`:
#' the package applies its corrections to the original method unless you ask it
#' not to.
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
#'   collected masses (default `2`). `ppm` sets the ppm cutoff, and under
#'   `legacy = TRUE` the `ppm` estimate; otherwise that estimate is drawn from
#'   each zone's largest step from its running mean m/z (`ppm_step`), the
#'   quantity `CentWave` tests, which this setting does not scale.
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
#'   isolated (default `300`, five minutes). Outside `legacy` it also caps the
#'   peak widths `peakwidth` is drawn from: on real data, zones wider than this
#'   were mostly baseline plateaus of 5-30 minutes rather than peaks.
#' @param match_mz_tol,match_rt_tol Single positive numbers. The half-windows for
#'   matching zones across files: m/z in Da, retention time in seconds (defaults
#'   `0.015` and `30`).
#' @param trim Single number in `(0, 1]`. The fraction of each *threshold*
#'   distribution kept — `noise`, `width_scans`, `sn` and `height`. The rest is
#'   dropped from one end, whichever is opposite the statistic that quantity is
#'   summarised by (default `0.97`). Under `legacy = TRUE` this applies to every
#'   distribution, as in the original.
#' @param tolerance_quantile Single number in `(0, 1]`. The position taken from
#'   each *tolerance* distribution, `ppm_step` and `mz_diff` (default `0.95`).
#'   The lower peak-width bound is taken at `1 - tolerance_quantile`, the upper
#'   at `width_quantile`. Ignored under `legacy = TRUE`.
#'
#'   The split matters because the two kinds of parameter fail differently. A
#'   loose threshold only lets more candidates through, and downstream filtering
#'   removes what does not reproduce. A loose tolerance changes how peaks are
#'   built, which cannot be undone later: on a high-dynamic-range Orbitrap
#'   dataset an over-wide `ppm` doubled the chromatographic peaks and returned
#'   *fewer* features. Lower this when [check_estimates()] shows a tolerance
#'   estimate sitting far above the bulk of its distribution.
#'
#'   This is taken directly from the untrimmed distribution rather than stacked
#'   on `trim`. The two would otherwise compose: trimming to `0.97` and then
#'   taking `0.95` of what remains lands at `0.9215`, not `0.95`.
#' @param tolerance_isolated Single `TRUE` or `FALSE`. When `TRUE`, the
#'   *tolerance* distributions `ppm`, `ppm_step` and `mz_diff` are measured only
#'   on isolated zones, those with no neighbour in the same mass bin within
#'   `isolation_gap` (default `TRUE`; `FALSE` measures every zone). Peak widths
#'   do not use it; see `width_noise_margin`. Ignored under `legacy = TRUE`.
#' @param tolerance_min_scans Single positive integer. The *tolerance*
#'   distributions are measured only on zones at least this many scans wide
#'   (default `5L`; `1L` measures every zone). The same minimum applies to the zones matched
#'   across files for the instrument shifts (`mass_shift`, `rt_shift`), which
#'   are tolerances too and are always measured on isolated zones. Ignored under
#'   `legacy = TRUE`.
#'
#'   The two settings answer the same problem and are meant to be used together.
#'   On some data most measured zones are not chromatographic peaks at all: on a
#'   polarity-switching HILIC run the median zone was 2 scans (1.2 s) wide, and
#'   only 230 of 27,654 were isolated. Those zones set the tolerances. `ppm` came
#'   out at 45 at the 95th percentile in every intensity decile, so no quantile
#'   rescues it, and the upper peak-width bound (27 s) fell below the median width
#'   of a real peak (~25 s), which made `CentWave` split broad peaks. Restricted to
#'   isolated zones at least 5 scans wide, the same file gave a 95th-percentile
#'   `ppm` of 2.7 and peak widths of 5-104 s. Isolation alone was not enough - the
#'   isolated set still had a 95th-percentile `ppm` of 30 - because an isolated
#'   2-scan blip is still a blip.
#'
#'   That is why both are on by default since 0.3.0. On a reversed-phase Orbitrap
#'   lipidomics run the default zones were also blips (median 3 scans), giving
#'   `ppm` 8-10 where known plasma lipids scatter at most about 3 ppm, and a
#'   negative-mode `peakwidth` of 5-13 s against real base widths of 24-64 s. The
#'   isolated zones of at least 5 scans gave 5 ppm in both polarities, which keeps
#'   at least 99.2% of every known lipid's area.
#'
#'   Only tolerances are restricted. The *threshold* distributions (`noise`,
#'   `sn`, `height`, `width_scans`) keep every zone, because a loose threshold is
#'   recoverable downstream and a loose tolerance is not; see
#'   `tolerance_quantile`. Use [check_estimates()] to see whether a tolerance is
#'   being set by the bulk of its distribution or by its tail.
#'
#'   Peak widths have since left isolation behind (see `width_noise_margin`) but
#'   keep this minimum.
#' @param width_noise_margin Single non-negative number. A zone's base width, at
#'   5% of its apex, is measured only where that 5% level is at least this many
#'   times its bin's noise cutoff (default `3`; `0` measures every zone whose
#'   base is reached). Every zone of at least `tolerance_min_scans` scans whose
#'   width was measured, isolated or not, then enters the distribution
#'   `peakwidth` is drawn from. Ignored under `legacy = TRUE`.
#'
#'   Too near the noise, a small peak's trace drops into the floor before its
#'   real base and its width comes out too narrow. On polar Orbitrap data a
#'   compound's M+1 isotope, its own peak shape at a few percent of the height,
#'   measured 0.22-0.51 of the main peak's base width with its 5% level at or
#'   under the floor, and 0.92-1.00 from three times above it. Isolation, which
#'   chose these zones before, fails on a crowded run: on HILIC nearly every real
#'   peak has a neighbour within `isolation_gap`, so the isolated zones were the
#'   void and the column wash and set a lower bound of 9-14 s. With the margin
#'   at 3 the lower bound came within 2 s of the narrowest known compounds' (5th
#'   percentile of their base widths) on reversed-phase lipids and HILIC polar
#'   metabolites, both polarities: 6, 4, 27 and 18 s against 5, 4, 29 and 20.
#' @param width_quantile Single number in `(0, 1]`. The quantile of the base
#'   widths the upper peak-width bound is drawn at (default `0.9`). Ignored under
#'   `legacy = TRUE`.
#'
#'   It sits below `tolerance_quantile` because the top of the width
#'   distribution is not the widest peaks. A fifth of the measured zones hold
#'   two resolved peaks at one mass, spanned as one, and on the fasting lipids
#'   they were half the zones wider than the widest known compounds; no
#'   threshold on the valley between them separated them cleanly. And
#'   `CentWave` needs less than the widest peak: of 329 known lipid and polar
#'   compound-files, the area integrated changed for 7 between the 75th, 90th
#'   and 95th percentiles. Three needed the 90th; two were integrated past
#'   their own base only at the 95th. What the bound does set is runtime:
#'   `CentWave` transforms every mass trace at more wavelet scales, and pads it
#'   further, the higher it is. The 95th percentile ran 1.4-1.7 times as long
#'   as the 90th and found more duplicate peaks.
#' @param legacy Single `TRUE` or `FALSE`. When `FALSE` (the default) the
#'   pipeline applies its corrections to the original method. When `TRUE` it
#'   reproduces the original end to end, setting the scan-count, isolation,
#'   first-match, and grouping-bandwidth behaviour together. Use it to compare
#'   against published values. The README tabulates what each one changes.
#'
#' @return A `pm_config` object.
#'
#' @include validate.R
#'
#' @examples
#' pm_config()
#' pm_config(bin_width = 0.02, smooth_half_window = 4L, legacy = TRUE)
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
    ),
    legacy = new_property(
      class_any,
      default = FALSE,
      validator = checked(check_flag, "legacy")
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
