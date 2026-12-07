# point_estimates.R

#' Shared point estimates from the parameter distributions
#'
#' Computes the summary values the software translators share, guarding empty
#' distributions with `NA`.
#'
#' The peak-width bounds differ between the two modes, because the two measure a
#' different width. Under `legacy` the width is the span of the mass walk, the
#' part of the peak above noise; outside it, the base width at 5% of the apex
#' (`zoi_base_width()`).
#'
#' The original takes the narrowest span plus 4 seconds and the widest plus 5,
#' then guards against the widest being an outlier with a branch: when it
#' exceeds 35 seconds *and* a height-to-width ratio exceeds 515, it halves the
#' upper bound and drops the lower bound to zero. Both halves of that are
#' trouble. The zero is degenerate — `CentWave` turns `peakwidth` into wavelet
#' scales as roughly `peakwidth / mean(diff(scantime)) / 2`, so it asks for peaks
#' of no width, which cannot be told from a spike. And `515` compares an
#' intensity-per-second quantity against a constant calibrated on Bruker Q-TOF
#' counts, so on an instrument with much larger intensities it is always true,
#' leaving the branch resting on `hi > 35` alone. On the shipped demo data the
#' ratio is 505 against a threshold of 515 — close enough that an unrelated
#' change to how the distribution is stored flipped the branch. `legacy = TRUE`
#' keeps all of it, constants and all, because Table S-7 was computed with it.
#'
#' Under `legacy = FALSE` the bounds are the `1 - tolerance_quantile` and
#' `width_quantile` quantiles of the base widths (0.05 and 0.9 by default),
#' rounded outwards, with no padding and no branch. A quantile is
#' already robust to a few unusually wide peaks, which is all the branch
#' defended against, and to the single narrowest zone, which set the original's
#' lower bound. Both ends were checked with `CentWave` on fasting-study plasma
#' lipids (reversed-phase Orbitrap, both polarities):
#'
#' * The upper bound does not need to reach the widest peak, and past it gains
#'   nothing. From 33-35 s to 64 or 90 s, past the widest known lipids (fatty
#'   acids 77-81 s wide at the base), the share of every known lipid's area in
#'   its largest peak was unchanged, while peaks rose 10-80% and runtime up to
#'   2.7 times. `CentWave` places a peak's edges by descending its wavelet
#'   coefficients, so a scale near the peak's own spread suffices. Taken from
#'   every peak whose base is measurable (see [pm_config]'s
#'   `width_noise_margin`), the 95th percentile on those lipids is 73 and 94 s,
#'   at the costly end of that range, so the bound is drawn lower, at
#'   `width_quantile`; [pm_config] gives the evidence.
#' * The lower bound is the one that matters, and it errs low. At 4 s rather
#'   than the 6 s of 0.3.1, the narrowest negative-mode lipids (4-5 s at the
#'   base) were integrated to 83-95% of their area instead of 54-60%. The cost was that
#'   wide negative-mode peaks split into 2-4 pieces, which kept 93-97% of their
#'   area between them; merging neighbouring peaks recovers a split, while an
#'   under-integrated narrow peak cannot be recovered at all. So the lower bound
#'   behaves like a threshold, and is taken from far enough down the
#'   distribution to keep the narrowest real peaks.
#'
#' The tolerance quantities — `ppm`, `mz_diff`, and the upper peak-width bound —
#' are summarised at a quantile rather than at their maximum: `tolerance_quantile`,
#' and `width_quantile` for the peak width. Their
#' distributions arrive untrimmed for exactly this reason, so the quantile is
#' taken from the measured values. Under `legacy` they arrive trimmed and the
#' maximum is taken, which is what the original does.
#'
#' `max_ppm` is drawn from `ppm_step` outside `legacy`, each zone's largest step
#' from its running mean m/z, which is what `CentWave`'s region-of-interest step
#' tests (see `zoi_features()`). Under `legacy` it is drawn from `ppm`, the
#' zones' 2 SD, as the original does. On the fasting study's negative-mode
#' plasma lipids the 2 SD gave 4 where the step gave 5, and at 4 `CentWave` cut
#' short the traces that wander: 5% fewer features repeated within 30% RSD
#' across batches, with the known lipids unchanged.
#'
#' The instrument shifts give two estimates each. `max_mass_shift` and
#' `max_rt_shift` are the maximum, which [to_xcms()] uses only for the grouping
#' its `PeakGroupsParam` alignment anchors on. `align_mass_shift` and
#' `align_rt_shift` are the alignment tolerances of MS-DIAL and MZmine, drawn
#' like the other tolerances: the `tolerance_quantile` of the shift, its maximum
#' under `legacy`. A maximum moves with the number of features matched: on the
#' fasting lipid pools one feature of 73 set a 4.58 mDa `binSize` alone. The
#' shift is each feature's range across the files, max minus min, and both
#' tools need no more than that range. Each matches a peak within plus or minus
#' its tolerance of one anchor value, itself one of the feature's peaks
#' (MS-DIAL: normally the reference file's; MZmine's join aligner: the base
#' list's), and every member of a feature lies within its range of any other.
#' So unlike xcms's half-stepped slices, there is no factor of two. Neither
#' corrects retention times before aligning by default, so the raw,
#' pre-alignment shift is the right one.
#'
#' The shift distributions arrive untrimmed outside `legacy`, so the alignment
#' tolerances are the `tolerance_quantile` of the full spread. Until 0.4.0 they
#' arrived trimmed of their top `1 - trim`, which with 17 or more matched
#' features put the 0.95 quantile nearer the 0.92. The anchor grouping still
#' reads the maximum after that trim (`shift_anchor()`), so this moves the
#' alignment tolerances alone.
#'
#' @param params A [universal_parameters] object. Its `config` supplies `legacy`
#'   (the wide-peak branch and maximum-based tolerances of the original),
#'   `tolerance_quantile` and `width_quantile` (both ignored under `legacy`).
#' @return A named list of estimates.
#' @noRd
point_estimates <- function(params) {
  d <- params@distributions
  legacy <- params@config@legacy
  present <- function(x) length(x) > 0L
  upper <- function(x) tolerance_upper(x, params@config)
  if (present(d$width_seconds) && present(d$height)) {
    peakwidth <- if (legacy) {
      lo <- ceiling(min(d$width_seconds)) + 4
      ratio <- mean(d$height, trim = 0.05) / mean(d$width_seconds, trim = 0.05)
      hi <- max(d$width_seconds)
      if (hi > 35 && ratio > 515) {
        c(0, (ceiling(hi) + 7) / 2)
      } else {
        c(lo, ceiling(hi) + 5)
      }
    } else {
      c(
        floor(width_lower(d$width_seconds, params@config)),
        ceiling(tolerance_upper(d$width_seconds, params@config, params@config@width_quantile))
      )
    }
  } else {
    peakwidth <- c(NA_real_, NA_real_)
  }
  # outside legacy, what centWave's ROI tests rather than 2 SD; see zoi_features()
  ppm <- if (legacy) d$ppm else d$ppm_step
  list(
    max_ppm = if (present(ppm)) ceiling(upper(ppm)) else NA_real_,
    max_mz_diff = if (present(d$mz_diff)) ceiling(upper(d$mz_diff) * 100) / 100 else NA_real_,
    min_noise = if (present(d$noise)) floor(min(d$noise)) else NA_real_,
    min_peak_scan = if (present(d$width_scans)) floor(min(d$width_scans)) else NA_real_,
    min_peak_height = if (present(d$height)) floor(min(d$height)) else NA_real_,
    min_sn = if (present(d$sn)) max(3, min(d$sn)) else NA_real_,
    peakwidth = peakwidth,
    max_mass_shift = if (present(d$mass_shift)) shift_anchor(d$mass_shift, params@config) else NA_real_,
    max_rt_shift = if (present(d$rt_shift)) shift_anchor(d$rt_shift, params@config) else NA_real_,
    align_mass_shift = if (present(d$mass_shift)) upper(d$mass_shift) else NA_real_,
    align_rt_shift = if (present(d$rt_shift)) upper(d$rt_shift) else NA_real_
  )
}

#' The shift the anchor grouping reads
#'
#' The maximum of an instrument-shift distribution after dropping its top
#' `1 - trim`, as the original reads it. Under `legacy` the distribution
#' arrives trimmed already, so this is its maximum; outside it the distribution
#' arrives whole and is trimmed here. Either way the value is the one 0.4.0 and
#' earlier gave, so the xcms grouping before alignment does not move.
#'
#' @param x Numeric vector, a non-empty shift distribution.
#' @param config A [pm_config].
#'
#' @return A single number.
#' @noRd
shift_anchor <- function(x, config) {
  if (config@legacy) {
    max(x)
  } else {
    max(trim_distribution(x, config@trim, "high"))
  }
}

#' The upper end of a tolerance distribution
#'
#' Its maximum under `legacy`, which is what the original takes, otherwise its
#' `p` quantile. Shared by `point_estimates()` and the `plot()`
#' method, so the line the plot draws is the value the estimate is drawn from.
#'
#' @param x Non-empty numeric vector.
#' @param config A [pm_config].
#' @param p The quantile, `tolerance_quantile` unless given; the peak width
#'   passes `width_quantile`.
#'
#' @return A single number.
#' @noRd
tolerance_upper <- function(x, config, p = config@tolerance_quantile) {
  if (config@legacy) {
    max(x)
  } else {
    stats::quantile(x, p, names = FALSE)
  }
}

#' The lower end of the peak-width distribution
#'
#' Its minimum under `legacy`, which the original pads by 4 seconds, otherwise
#' its `1 - tolerance_quantile` quantile, the mirror of `tolerance_upper()`.
#' Shared by `point_estimates()` and the `plot()` method, so the line the plot
#' draws is the value the lower bound is drawn from.
#'
#' @param x Non-empty numeric vector.
#' @param config A [pm_config].
#'
#' @return A single number.
#' @noRd
width_lower <- function(x, config) {
  if (config@legacy) {
    min(x)
  } else {
    stats::quantile(x, 1 - config@tolerance_quantile, names = FALSE)
  }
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

#' Assemble a translator's parameter/value table
#'
#' Shared by [to_msdial()] and [to_mzmine()], which differ only in their labels
#' and the values they compute. The alignment tolerances, `align_mass_shift` and
#' `align_rt_shift`, are appended only when the instrument shifts were measured,
#' which needs two or more files.
#'
#' Values are rounded to three decimals, as the original rounds its tables. That
#' suits every value but the alignment tolerances: a mass tolerance of 1.29 mDa
#' rounds to 0.001 Da, losing a quarter of itself. So outside `legacy` the two
#' are rounded up to four decimals instead (0.0013 Da), which keeps them at or
#' above the measured value, the direction every other tolerance is rounded in.
#' `legacy = TRUE` keeps the original's three decimals.
#'
#' @param parameter,value Parallel vectors: `parameter` character, `value`
#'   numeric.
#' @param est The list returned by `point_estimates()`.
#' @param shift_labels Length-two character vector naming the mass- and
#'   retention-time alignment tolerances.
#' @param legacy Single logical, the config's `legacy`.
#'
#' @return A data frame with columns `parameter` and `value`.
#' @noRd
parameter_table <- function(
    parameter,
    value,
    est,
    shift_labels,
    legacy
) {
  value <- round(value, 3)
  if (!is.na(est$align_mass_shift)) {
    shifts <- c(est$align_mass_shift, est$align_rt_shift / 60)
    parameter <- c(parameter, shift_labels)
    value <- c(
      value,
      # the 1e-9 keeps a value already on the grid, such as 0.1 min, from being
      # pushed up a step by floating-point error
      if (legacy) round(shifts, 3) else ceiling(shifts * 1e4 - 1e-9) / 1e4
    )
  }
  data.frame(
    parameter = parameter,
    value = value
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
