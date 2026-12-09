# point_estimates.R

#' Shared point estimates from the parameter distributions
#'
#' Computes the summary values the software translators share, guarding empty
#' distributions with `NA`.
#'
#' The peak-width bounds are the `1 - tolerance_quantile` and `width_quantile`
#' quantiles of the base widths at 5% of the apex (`zoi_base_width()`; 0.05 and
#' 0.9 by default), rounded outwards.
#'
#' A quantile is robust to a few unusually wide zones and to the single narrowest
#' zone, so no single zone sets a bound. We checked both ends with `CentWave` on
#' Orbitrap lipidomics data in both polarities.
#'
#' * The upper bound does not need to reach the widest peak, and raising it
#'   past the widest peak gains nothing. When we raised the bound well past the
#'   widest known compounds, the share of each known compound's area in its
#'   largest peak did not change, while the number of peaks and the runtime
#'   both rose. `CentWave` detects a peak with the wavelet whose scale best
#'   matches it and finds the peak's edges separately, so the bound need only
#'   reach a scale near the peak's own spread. The 95th
#'   percentile of the base widths, taken from every peak whose base is
#'   measurable (see [pm_config]'s `width_noise_margin`), fell among the
#'   costly bounds we tried, so we draw the upper bound lower, at
#'   `width_quantile`; [pm_config] gives the evidence.
#' * The lower bound matters more, and we let it err low. Lowering the lower
#'   bound integrated more of the narrowest peaks' area. The cost was that wide
#'   peaks split into pieces, which between them kept nearly all of each peak's
#'   area. Merging neighbouring peaks recovers a split, while
#'   nothing recovers the area missed on an under-integrated narrow peak. The
#'   lower bound therefore behaves like a threshold, and we take it from far
#'   enough down the distribution to keep the narrowest real peaks.
#'
#' We summarise the mass tolerances at `tolerance_quantile`, and the upper
#' peak-width bound at `width_quantile`, rather than at their maximum. A
#' maximum would be set by the single worst-measured zone, and a tolerance that
#' wide degrades every peak built with it. The tolerance distributions arrive
#' untrimmed, so each quantile is taken from the measured values rather than
#' from values already cut once.
#'
#' `CentWave`'s region-of-interest step adds a centroid to a mass trace only if
#' the centroid lies within `ppm` of the mean m/z of the centroids already in
#' the trace (see `zoi_features()`). We therefore draw `max_ppm` from
#' `ppm_step`, the largest such distance measured on each zone. Two standard
#' deviations of the zones' masses (`ppm`) fall short of `ppm_step`. On the
#' urine demo files the 95th percentile of the 2 SD is 11.0 ppm and that of
#' the step is 12.2 ppm. On Orbitrap lipidomics data a `ppm` drawn from the
#' 2 SD made `CentWave` cut
#' short the traces that wander, and fewer features repeated across pooled QC
#' injections, while the known compounds did not change.
#'
#' MS-DIAL and MZmine compare masses differently from `CentWave`, so each
#' quantity they test has its own estimate at `tolerance_quantile`.
#' `max_ppm_apex` and `max_mz_apex` are each zone's largest distance from its
#' apex mass, which MZmine's chromatogram builder and MS-DIAL's centroid
#' tolerance compare with. `max_mz_range` is each zone's full m/z span, which
#' must fit in one of MS-DIAL's mass slices. MZmine's peak duration range is a
#' filter at both ends, so `width_range` gives the narrowest and widest base
#' widths, and `median_width` sets its minimum search range.
#'
#' The instrument shifts give two estimates each. `max_mass_shift` and
#' `max_rt_shift` are the maximum, which [to_xcms()] uses only for the grouping
#' its `PeakGroupsParam` alignment anchors on. `align_mass_shift` and
#' `align_rt_shift` are the `tolerance_quantile` of the shift, which
#' [to_msdial()] and [to_mzmine()] widen by a factor of their own. A maximum
#' moves with the number of features matched, so a single far-off feature can
#' set it. Neither program corrects retention times before aligning by default,
#' so they need the raw, pre-alignment shift.
#'
#' The shift distributions arrive untrimmed, so the alignment tolerances are the
#' `tolerance_quantile` of the full spread; trimming first would pull the 0.95
#' quantile toward the 0.92. Only the anchor grouping reads them trimmed
#' (`shift_anchor()`).
#'
#' @param params A [universal_parameters] object. Its `config` supplies
#'   `tolerance_quantile`, `width_quantile` and `trim`.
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

#' The shift the anchor grouping reads
#'
#' The maximum of an instrument-shift distribution after dropping its top
#' `1 - trim`, so that a single mismatched feature cannot set the grouping
#' alignment anchors on. The distribution arrives whole, for the alignment
#' tolerances, and is trimmed here.
#'
#' @param x Numeric vector, a non-empty shift distribution.
#' @param config A [pm_config].
#'
#' @return A single number.
#' @noRd
shift_anchor <- function(x, config) {
  max(trim_distribution(x, config@trim, "high"))
}

#' The upper end of a tolerance distribution
#'
#' Its `p` quantile. Shared by
#' `point_estimates()` and the `plot()` method, so the line the plot draws is
#' the value the estimate is drawn from.
#'
#' @param x Non-empty numeric vector.
#' @param config A [pm_config].
#' @param p The quantile, `tolerance_quantile` unless given; the peak width
#'   passes `width_quantile`.
#'
#' @return A single number.
#' @noRd
tolerance_upper <- function(x, config, p = config@tolerance_quantile) {
  stats::quantile(x, p, names = FALSE)
}

#' The lower end of the peak-width distribution
#'
#' Its `1 - tolerance_quantile` quantile, the mirror of `tolerance_upper()`.
#' Shared by `point_estimates()` and the `plot()` method, so the line the plot
#' draws is the value the lower bound is drawn from.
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
#' Each translator needs a different subset of `point_estimates()`, and any of
#' them is `NA` when the underlying distribution was never measured. Report all
#' the missing ones rather than failing on the first, so a user with an empty run
#' sees everything at once.
#'
#' @param est The list returned by `point_estimates()`.
#' @param required Named character vector. Names are the labels to report,
#'   values the estimates they come from. Order is preserved in the message.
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
#' The translators' tolerances are small numbers in Da and minutes. Three
#' decimals would print the urine files' mass shift of 3.37 mDa as 0.003 Da. Four
#' decimals, rounded away from the peaks the setting must admit, keep every
#' value at or beyond the measured one. The 1e-9 keeps a value already on the
#' grid, such as 0.1 min, from being pushed a step by floating-point error.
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
