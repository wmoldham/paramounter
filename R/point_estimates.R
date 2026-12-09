# point_estimates.R

#' Point estimates shared by the translators
#'
#' Reduces each distribution to the values the translators read. An empty
#' distribution gives `NA`.
#'
#' | estimate | value |
#' |---|---|
#' | `max_ppm` | `tolerance_quantile` of `ppm_step`, rounded up |
#' | `max_ppm_apex`, `max_mz_apex`, `max_mz_range` | `tolerance_quantile` of `ppm_apex`, `mz_apex` and `mz_range` |
#' | `min_noise`, `min_peak_scan`, `min_peak_height` | minimum of `noise`, `width_scans` and `height`, rounded down |
#' | `min_sn` | minimum of `sn`, and at least 3 |
#' | `peakwidth` | `1 - tolerance_quantile` and `width_quantile` of `width_seconds`, rounded outward |
#' | `width_range`, `median_width` | range and median of `width_seconds` |
#' | `max_mass_shift`, `max_rt_shift` | maximum drift after `trim`, for the anchor grouping of xcms |
#' | `align_mass_shift`, `align_rt_shift` | `tolerance_quantile` of the drift, for MS-DIAL and MZmine |
#'
#' @param params A [universal_parameters] object.
#' @return A named list of estimates.
#' @noRd
point_estimates <- function(params) {
  d <- params@distributions
  present <- function(x) length(x) > 0L
  upper <- function(x, p = params@config@tolerance_quantile) {
    tolerance_upper(x, params@config, p)
  }
  peakwidth <- if (present(d$width_seconds)) {
    c(
      floor(width_lower(d$width_seconds, params@config)),
      ceiling(upper(d$width_seconds, params@config@width_quantile))
    )
  } else {
    c(NA_real_, NA_real_)
  }
  # each zone's largest distance from its running mean m/z, which centWave's
  # ROI step holds within ppm, rather than 2 SD; see zoi_features()
  ppm <- d$ppm_step
  width <- d$width_seconds
  list(
    max_ppm = if (present(ppm)) ceiling(upper(ppm)) else NA_real_,
    max_ppm_apex = if (present(d$ppm_apex)) upper(d$ppm_apex) else NA_real_,
    max_mz_apex = if (present(d$mz_apex)) upper(d$mz_apex) else NA_real_,
    max_mz_range = if (present(d$mz_range)) upper(d$mz_range) else NA_real_,
    min_noise = if (present(d$noise)) floor(min(d$noise)) else NA_real_,
    min_peak_scan = if (present(d$width_scans)) floor(min(d$width_scans)) else NA_real_,
    min_peak_height = if (present(d$height)) floor(min(d$height)) else NA_real_,
    min_sn = if (present(d$sn)) max(3, min(d$sn)) else NA_real_,
    peakwidth = peakwidth,
    width_range = if (present(width)) range(width) else c(NA_real_, NA_real_),
    median_width = if (present(width)) stats::median(width) else NA_real_,
    max_mass_shift = if (present(d$mass_shift)) shift_anchor(d$mass_shift, params@config) else NA_real_,
    max_rt_shift = if (present(d$rt_shift)) shift_anchor(d$rt_shift, params@config) else NA_real_,
    align_mass_shift = if (present(d$mass_shift)) upper(d$mass_shift) else NA_real_,
    align_rt_shift = if (present(d$rt_shift)) upper(d$rt_shift) else NA_real_
  )
}

#' The drift the anchor grouping reads
#'
#' Returns the maximum of a drift distribution after its top `1 - trim` is
#' dropped, so that one mismatched ion cannot set the anchor grouping.
#'
#' @param x Non-empty numeric vector of drift values.
#' @param config A [pm_config].
#'
#' @return A single number.
#' @noRd
shift_anchor <- function(x, config) {
  max(trim_distribution(x, config@trim, "high"))
}

#' The upper end of a tolerance distribution
#'
#' Returns the `p` quantile of `x`. `point_estimates()` and `plot_marks()` share
#' it, so the plot marks the value each estimate is read from.
#'
#' @param x Non-empty numeric vector.
#' @param config A [pm_config].
#' @param p The quantile, by default `tolerance_quantile`.
#'
#' @return A single number.
#' @noRd
tolerance_upper <- function(x, config, p = config@tolerance_quantile) {
  stats::quantile(x, p, names = FALSE)
}

#' The lower end of the peak-width distribution
#'
#' Returns the `1 - tolerance_quantile` quantile of `x`. `point_estimates()` and
#' `plot_marks()` share it.
#'
#' @param x Non-empty numeric vector.
#' @param config A [pm_config].
#'
#' @return A single number.
#' @noRd
width_lower <- function(x, config) {
  stats::quantile(x, 1 - config@tolerance_quantile, names = FALSE)
}

#' Require that the estimates a translator needs were measured
#'
#' Stops with one error that names every missing estimate.
#'
#' @param est The list returned by `point_estimates()`.
#' @param required Named character vector. The names are the labels to report,
#'   and the values are the estimates they come from.
#' @param software Software name, used in the error message.
#'
#' @return `est`, invisibly.
#' @noRd
require_estimates <- function(est, required, software) {
  absent <- vapply(required, function(field) anyNA(est[[field]]), logical(1))
  if (any(absent)) {
    stop(
      sprintf(
        "Cannot derive %s parameters: no measurements for %s.",
        software,
        paste(names(required)[absent], collapse = ", ")
      ),
      call. = FALSE
    )
  }
  invisible(est)
}

#' Round a tolerance up, or a lower bound down, to four decimals
#'
#' Rounding away from the measured value never narrows a setting. The 1e-9
#' keeps a value already on the grid, such as 0.1 min, from moving a step.
#'
#' @param x Numeric vector.
#'
#' @return `x`, rounded.
#' @noRd
round_up <- function(x) {
  ceiling(x * 1e4 - 1e-9) / 1e4
}

#' @rdname round_up
#' @noRd
round_down <- function(x) {
  floor(x * 1e4 + 1e-9) / 1e4
}

#' A translator's parameter/value table
#'
#' @param value Named numeric vector, the names the labels to enter.
#'
#' @return A data frame with columns `parameter` and `value`.
#' @noRd
parameter_table <- function(value) {
  data.frame(
    parameter = names(value),
    value = unname(value)
  )
}

#' Write a table to CSV when a path is given
#'
#' @param table A data frame.
#' @param file Optional path to write to. `NULL` writes nothing.
#'
#' @return `table`.
#' @noRd
write_table_maybe <- function(table, file) {
  if (!is.null(file)) {
    utils::write.csv(table, file, row.names = FALSE)
  }
  table
}
