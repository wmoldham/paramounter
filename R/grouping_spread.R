# grouping_spread.R

#' Measure the spread of single ions across aligned injections
#'
#' Groups the peaks of `samples` once at a wide seed window, `seed_ppm` on a
#' 0.5 mDa floor and `seed_bw`. It keeps the features found in at least
#' `min_found` of the injections and never twice in one injection, because such
#' features hold one ion. The final grouping is read from their spread. See
#' "Grouping is measured after alignment" in the xcms article.
#'
#' @param peaks Matrix with columns `mz`, `rt` and `sample`, from
#'   `xcms::chromPeaks()` on an aligned object.
#' @param samples Indices of at least 3 injections to measure on.
#' @param seed_ppm The ppm part of the seed window.
#' @param seed_bw The seed bandwidth, in seconds.
#' @param min_found Fraction of `samples` a feature must be found in.
#'
#' @return A data frame with one row per kept feature and columns `mz`, the mean
#'   m/z, `mz_range` in Da, `ppm_range`, and `rt_sd` in seconds. The attributes
#'   `n_samples`, `seed_ppm` and `seed_bw` record the measurement.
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

#' Turn the spread of single ions into grouping values
#'
#' The m/z window is twice the `tolerance_quantile` of the m/z range, because
#' xcms slices the m/z axis in half-steps of the window. It is a ppm window on a
#' 0.5 mDa floor when the range in the top third of the m/z axis is at least 1.5
#' times that in the bottom third, and a fixed `binSize` otherwise. `bw` is
#' `bw_factor` times the median retention time standard deviation. It warns
#' when the spread comes close to the seed window.
#'
#' @param spread Data frame from `grouping_spread()`.
#' @param tolerance_quantile Quantile of the m/z range.
#' @param bw_factor Multiple of the median retention time standard deviation.
#'
#' @return A list with `binSize`, `ppm`, `bw`, `form` (`"ppm"` or `"Da"`) and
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
