# pm_config.R

#' Build a property validator from a `check_*` function
#'
#' The validator runs `check(value, name)` and returns the `NULL` or string that
#' S7 expects.
#'
#' @param check A `check_*` function taking `(value, name)`.
#' @param name The property name, used in the error message.
#'
#' @return A validator function for `new_property()`.
#' @noRd
# Must stay above the pm_config roxygen block. A helper placed between that block
# and new_class() merges the two, and this @noRd then suppresses the class's own
# help page.
checked <- function(check, name) {
  force(check)
  force(name)
  function(value) as_message(check(value, name))
}

#' Settings for a paramounter measurement
#'
#' `pm_config()` holds every setting of the measurement. Pass it to
#' [paramounter()] as `config`. Most defaults are those of the published method.
#'
#' [The method step by step](https://wmoldham.github.io/paramounter/articles/method.html)
#' describes the step each setting controls.
#' [From measurements to settings](https://wmoldham.github.io/paramounter/articles/parameters.html)
#' gives the evidence for the settings that choose where each parameter is
#' drawn from.
#'
#' @param bin_width Width of the m/z bins, in Da.
#' @param smooth_half_window Half-window, in scans, of the weighted moving
#'   average applied to each chromatogram. `0` turns smoothing off.
#' @param noise_block_size Number of intensities in each block of the noise
#'   search.
#' @param noise_sd_factor Number of standard deviations above the mean at which
#'   an intensity ends the noise.
#' @param mass_sd_range Number of standard deviations in each zone's mass
#'   spread, `ppm` and `mz_diff`.
#' @param ppm_cutoff Zones whose `ppm` reaches this value are discarded. `NULL`
#'   derives the cutoff from the data.
#' @param ppm_quantile Quantile of the pooled `ppm` values that sets the cutoff
#'   when `ppm_cutoff` is `NULL`.
#' @param min_masses,max_masses Fewest and most masses a zone's mass trace may
#'   hold. Zones outside these bounds are discarded.
#' @param isolation_gap Seconds that must separate a zone's apex from every other
#'   apex in its bin for the zone to count as isolated. Base widths longer than
#'   this are discarded.
#' @param match_mz_tol,match_rt_tol Half-widths of the window, in Da and in
#'   seconds, for matching zones across files.
#' @param trim Fraction of a distribution kept before a value is read from it.
#'   It applies to the `ppm` values behind the ppm cutoff, to the threshold
#'   distributions, and to the drift behind the anchor grouping of [to_xcms()].
#' @param tolerance_quantile Quantile at which a tolerance is read. The lower
#'   `peakwidth` bound is read at `1 - tolerance_quantile`, and the upper bound
#'   at `width_quantile`. Lower it when [check_estimates()] shows a tolerance far
#'   above its median.
#' @param tolerance_isolated If `TRUE`, the mass tolerances are measured only on
#'   isolated zones.
#' @param tolerance_min_scans Fewest scans a zone must span to enter the mass
#'   tolerances, the base widths, and the drift between files.
#' @param width_noise_margin A base width is measured only where 5% of the apex
#'   intensity is at least this many times the noise cutoff of the bin.
#' @param width_quantile Quantile of the base widths at which the upper
#'   `peakwidth` bound is read.
#'
#' @return A `pm_config` object.
#'
#' @include validate.R
#'
#' @examples
#' pm_config()
#' pm_config(ppm_cutoff = 20)
#' pm_config(tolerance_isolated = FALSE, tolerance_min_scans = 1)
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
