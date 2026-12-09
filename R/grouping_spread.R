# grouping_spread.R

#' Measure the spread of single ions across aligned injections
#'
#' Grouping (`groupChromPeaks()` with a `PeakDensityParam`) runs on peaks that have
#' already been detected and aligned, so its tolerances must cover the spread one
#' ion's peaks still have *after* alignment, in m/z across injections and in
#' retention time once the drift has been corrected. No measurement on raw files
#' can see that spread. The raw-file shifts `paramounter()` reports (`mass_shift`,
#' `rt_shift`) describe the run as acquired. On Orbitrap lipidomics and HILIC
#' data they put grouping `bw` well above the value that grouped best, and
#' `binSize` well short of it.
#'
#' This step measures the spread on the user's own aligned peaks, in one pass. The
#' peaks of the chosen injections are grouped once at a wide window
#' (`seed_ppm` on a 0.5 mDa floor, `seed_bw`). We keep the features that hold
#' one ion, those found in at least `min_found` of the injections and never with
#' two peaks in the same injection. A feature with two peaks in one injection holds
#' either two ions or two isomers, and its spread would describe the window rather
#' than the ion. For each kept feature it reports the m/z range, that range in ppm
#' of the feature's mean m/z, and the standard deviation of its aligned retention
#' times.
#'
#' The seed window only has to be wide enough to hold one ion whole; the spread is
#' read from the peaks, not from the window. `grouping_values()` warns when the
#' measured spread comes close enough to the seed that it may have been truncated.
#'
#' Injections are renumbered internally, so `samples` may be any subset of the
#' sample indices in `peaks` (pooled QCs scattered through a run, for instance).
#'
#' @param peaks Numeric matrix with columns `mz`, `rt` and `sample`, one row per
#'   chromatographic peak, as returned by `xcms::chromPeaks()` on an aligned
#'   object (so `rt` is the adjusted retention time).
#' @param samples Integer vector of the sample indices to measure on, at least 3.
#' @param seed_ppm Single positive number, the ppm part of the seed window.
#' @param seed_bw Single positive number, the seed density bandwidth in seconds.
#' @param min_found Single number in `(0, 1]`, the share of `samples` a feature
#'   must be found in to be kept (default `0.7`).
#'
#' @return A data frame with one row per kept feature and columns `mz` (mean m/z),
#'   `mz_range` (Da), `ppm_range`, and `rt_sd` (seconds). Attributes `n_samples`,
#'   `seed_ppm` and `seed_bw` record how it was measured.
#' @noRd
grouping_spread <- function(
    peaks,
    samples,
    seed_ppm = 20,
    seed_bw = 30,
    min_found = 0.7
) {
  if (!is.matrix(peaks) || !is.numeric(peaks) ||
      !all(c("mz", "rt", "sample") %in% colnames(peaks))) {
    stop(
      "`peaks` must be a numeric matrix with `mz`, `rt` and `sample` columns.",
      call. = FALSE
    )
  }
  check_numeric_vector(samples, "samples")
  samples <- unique(samples)
  if (length(samples) < 3L) {
    stop(
      "`samples` must name at least 3 injections.",
      call. = FALSE
    )
  }
  check_positive_number(seed_ppm, "seed_ppm")
  check_positive_number(seed_bw, "seed_bw")
  check_unit_fraction(min_found, "min_found")

  pk <- peaks[peaks[, "sample"] %in% samples, c("mz", "rt", "sample"), drop = FALSE]
  if (nrow(pk) == 0L) {
    stop(
      "None of `samples` has any chromatographic peaks.",
      call. = FALSE
    )
  }
  pk[, "sample"] <- match(pk[, "sample"], samples)
  n_samples <- length(samples)

  # ponytail: fixed 0.5 mDa floor under the seed's ppm window; only its width
  # relative to one ion's spread matters, and the truncation check guards that
  features <- xcms::do_groupChromPeaks_density(
    pk,
    sampleGroups = rep(1L, n_samples),
    bw = seed_bw,
    binSize = 0.0005,
    ppm = seed_ppm,
    minFraction = 0,
    maxFeatures = 100
  )$peakidx

  # one row per (feature, peak), vectorised: the feature loop in R is the slow part
  fid <- rep(seq_along(features), lengths(features))
  idx <- unlist(features, use.names = FALSE)
  s <- pk[idx, "sample"]
  repeat_in_sample <- duplicated(fid * (n_samples + 1) + s)
  found <- tabulate(fid[!repeat_in_sample], nbins = length(features)) / n_samples
  doubled <- tabulate(fid[repeat_in_sample], nbins = length(features)) > 0
  keep <- found >= min_found & !doubled

  in_kept <- keep[fid]
  f <- factor(fid[in_kept])
  mz <- pk[idx[in_kept], "mz"]
  rt <- pk[idx[in_kept], "rt"]
  mz_mean <- as.numeric(tapply(mz, f, mean))
  mz_range <- as.numeric(tapply(mz, f, max) - tapply(mz, f, min))
  out <- data.frame(
    mz = mz_mean,
    mz_range = mz_range,
    ppm_range = mz_range / mz_mean * 1e6,
    rt_sd = as.numeric(tapply(rt, f, stats::sd))
  )
  attr(out, "n_samples") <- n_samples
  attr(out, "seed_ppm") <- seed_ppm
  attr(out, "seed_bw") <- seed_bw
  out
}

#' Turn measured single-ion spread into grouping values
#'
#' Collapses the spread from `grouping_spread()` into the three numbers a
#' `PeakDensityParam` needs. The m/z window is a tolerance drawn at
#' `tolerance_quantile`, like `ppm`. The bandwidth is drawn at the median
#' instead, for the reason given below.
#'
#' The m/z window is twice the spread, because `do_groupChromPeaks_density()`
#' slices m/z into windows `binSize + ppm x m/z` wide, stepped by half a window.
#' A feature is certain to fall whole inside one window only when its range is
#' at most half the window. A window equal to the range leaves an ion at that
#' range no chance of landing whole.
#'
#' On an Orbitrap an ion's m/z spread grows with m/z, so a fixed `binSize` is
#' too wide at low m/z and too narrow at high m/z. On Orbitrap lipidomics and
#' HILIC data the spread in ppm was nearly flat across the m/z range, while the
#' spread in Da grew several-fold. When the `tolerance_quantile` of the Da range
#' in the top third of m/z is at least 1.5 times that of the bottom third, the
#' window is a ppm window, with `ppm` twice the ppm-range quantile and `binSize`
#' a 0.5 mDa floor. Otherwise the spread is constant in Da, and `binSize` is
#' twice the Da-range quantile, with `ppm = 0`.
#'
#' `bw` is `bw_factor` times the *median* aligned retention-time SD of one ion
#' across injections. xcms smooths each m/z slice's retention times with a
#' kernel whose standard deviation is `bw`, and a feature ends where that
#' density dips. `bw` therefore has to be wide enough to keep a typical ion's
#' peaks in one mode and narrow enough to keep apart two compounds eluting
#' close together. We use the median rather than an upper quantile, because the
#' tail of the SD distribution is not a property of the instrument. On the five
#' urine injections the 95th percentile of the SD followed the seed bandwidth
#' (4.3 s at a 4.9 s seed, 2.6 s at a 2 s seed), because with few injections
#' the never-twice filter lets more mixed features through, while the median
#' held at 1.1 s. On Orbitrap lipidomics and HILIC data the 95th percentile
#' also grew as fewer pooled QC injections were measured, while the median
#' moved little with the number of injections or with the seed bandwidth.
#'
#' We chose the factor empirically, once, on Orbitrap lipidomics and HILIC data
#' in both polarities, against the bandwidths found there by sweeping. Six
#' times the median was the only multiple we tried that kept every data set
#' close to the swept count of well-found features without joining two ions.
#' Smaller multiples lost features.
#'
#' @param spread Data frame from `grouping_spread()`.
#' @param tolerance_quantile Single number in `(0, 1]`, for the m/z window.
#' @param bw_factor Single positive number (default `6`).
#'
#' @return A named list: `binSize`, `ppm`, `bw`, `form` (`"ppm"` or `"Da"`), and
#'   `n_features`.
#' @noRd
grouping_values <- function(
    spread,
    tolerance_quantile = 0.95,
    bw_factor = 6
) {
  if (!is.data.frame(spread) ||
      !all(c("mz", "mz_range", "ppm_range", "rt_sd") %in% names(spread))) {
    stop(
      "`spread` must be a data frame from `grouping_spread()`.",
      call. = FALSE
    )
  }
  check_unit_fraction(tolerance_quantile, "tolerance_quantile")
  check_positive_number(bw_factor, "bw_factor")
  n <- nrow(spread)
  if (n < 10L) {
    stop(
      "Only ", n, " single-ion features to measure grouping on; need at least 10. ",
      "Pass more injections in `samples`, or check that the data are aligned.",
      call. = FALSE
    )
  }
  if (n < 100L) {
    warning(
      "Grouping measured on only ", n, " single-ion features; treat the values as rough.",
      call. = FALSE
    )
  }
  q <- function(x) stats::quantile(x, tolerance_quantile, names = FALSE, na.rm = TRUE)

  thirds <- cut(
    spread$mz,
    stats::quantile(spread$mz, c(0, 1 / 3, 2 / 3, 1)),
    include.lowest = TRUE,
    labels = FALSE
  )
  low <- q(spread$mz_range[thirds == 1L])
  high <- q(spread$mz_range[thirds == 3L])
  ppm_form <- high >= 1.5 * low

  floor_da <- 0.0005
  binSize <- if (ppm_form) floor_da else ceiling(2 * q(spread$mz_range) * 1e4) / 1e4
  ppm <- if (ppm_form) ceiling(2 * q(spread$ppm_range) * 10) / 10 else 0
  bw <- ceiling(bw_factor * stats::median(spread$rt_sd, na.rm = TRUE) * 10) / 10

  # The seed window must have held each ion whole for its spread to be read off;
  # past half of it, the widest ions may have been cut off and the estimate is low.
  seed_ppm <- attr(spread, "seed_ppm")
  seed_bw <- attr(spread, "seed_bw")
  if (!is.null(seed_ppm) && !is.null(seed_bw)) {
    seed_window <- floor_da + seed_ppm * 1e-6 * spread$mz
    if (q(spread$mz_range / seed_window) > 0.5 ||
        stats::median(spread$rt_sd, na.rm = TRUE) > seed_bw / 2) {
      warning(
        "The measured spread reaches half the seed window, so the grouping values ",
        "may be underestimated.",
        call. = FALSE
      )
    }
  }

  list(
    binSize = binSize,
    ppm = ppm,
    bw = bw,
    form = if (ppm_form) "ppm" else "Da",
    n_features = n
  )
}
