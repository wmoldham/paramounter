# to_xcms.R

#' Derive xcms parameter values from universal parameters
#'
#' The numbers behind [to_xcms()], kept apart so that they can be tested
#' without building xcms objects.
#'
#' @param params A [universal_parameters] object.
#' @param sample_groups Optional sample group of each injection.
#' @param grouping Optional list from `grouping_values()`. If given, the
#'   grouping `binSize`, `ppm` and `bw` come from it instead of from the drift.
#'
#' @return A named list of values.
#' @noRd
xcms_values <- function(params, sample_groups = NULL, grouping = NULL) {
  est <- point_estimates(params)
  require_estimates(
    est,
    c(
      ppm = "max_ppm",
      noise = "min_noise",
      width_scans = "min_peak_scan",
      sn = "min_sn",
      width_seconds = "peakwidth"
    ),
    "xcms"
  )
  peakwidth <- est$peakwidth
  interval <- params@distributions$scan_interval
  if (length(interval) > 0L) {
    # CentWave's smallest wavelet scale is round(lower / scan interval / 2), and
    # below 6 it splits peaks; 12 scans, rounded up to 0.1 s (the 1e-9 keeps a
    # value on the grid from being pushed up a step by floating-point error)
    lower <- ceiling(120 * stats::median(interval) - 1e-9) / 10
    if (lower >= peakwidth[2]) {
      stop(
        sprintf(
          "The `peakwidth` floor of 12 MS1 scans, %g s, reaches its upper bound, %g s: the peaks span too few scans for `CentWave`.",
          lower,
          peakwidth[2]
        ),
        call. = FALSE
      )
    }
    peakwidth[1] <- max(peakwidth[1], lower)
  }
  bw <- if (!is.na(est$max_rt_shift)) est$max_rt_shift else 5
  binSize <- if (!is.na(est$max_mass_shift)) est$max_mass_shift else 0.012
  ppm <- 0
  if (!is.null(grouping)) {
    bw <- grouping$bw
    binSize <- grouping$binSize
    ppm <- grouping$ppm
  }
  if (is.null(sample_groups)) {
    sample_groups <- rep(1L, length(params@files))
  }
  list(
    ppm = est$max_ppm,
    peakwidth = peakwidth,
    snthresh = est$min_sn,
    prefilter = c(est$min_peak_scan, est$min_noise),
    mzdiff = -0.01,
    noise = est$min_noise,
    integrate = 2L,
    bw = bw,
    binSize = binSize,
    group_ppm = ppm,
    minFraction = 0.5,
    minSamples = 1L,
    maxFeatures = 100L,
    sample_groups = sample_groups
  )
}

#' Translate the measurements into xcms settings
#'
#' `to_xcms()` returns the parameter objects for peak detection, merging of
#' split peaks, grouping and retention time alignment in xcms.
#'
#' | setting | value |
#' |---|---|
#' | `ppm` | `tolerance_quantile` of `ppm_step`, rounded up |
#' | `peakwidth` | `1 - tolerance_quantile` and `width_quantile` of `width_seconds`, with a lower bound of at least 12 MS1 scans |
#' | `noise` and the intensity of `prefilter` | smallest `noise` |
#' | the scan count of `prefilter` | smallest `width_scans` |
#' | `snthresh` | smallest `sn`, and at least 3 |
#' | `integrate` | `2` |
#' | `merge` | `expandRt = 4`, `minProp = 0.75` and the detection `ppm` |
#' | `retention` | `minFraction = 0.9`, `span = 0.4`, and `samples` as the subset |
#'
#' Without `data`, the `binSize` and `bw` of `group` are the largest
#' `mass_shift` and `rt_shift` after `trim`. They describe the drift between
#' files before alignment and suit only the grouping that anchors alignment.
#' When the drift was not measured, as with one file, they fall back to a
#' `binSize` of 0.012 Da and a `bw` of 5 s, with a warning. With an aligned `XcmsExperiment` as `data`, `to_xcms()`
#' measures `group` on its peaks for the final grouping.
#'
#' [Processing a study with xcms](https://wmoldham.github.io/paramounter/articles/xcms.html)
#' gives the workflow.
#' [From measurements to settings](https://wmoldham.github.io/paramounter/articles/parameters.html)
#' gives the evidence for each value.
#'
#' @param params A [universal_parameters] object from [paramounter()].
#' @param data Optional aligned `XcmsExperiment`, after `findChromPeaks()` and
#'   `adjustRtime()`. If given, `group` is measured on its peaks.
#' @param samples Optional indices of at least 3 replicate injections, such as
#'   the pooled QCs. Alignment and the grouping measurement use them. Pass the
#'   same indices with and without `data`. Without `samples`, alignment uses
#'   every injection, and the grouping is measured on up to 30 injections spread
#'   through `data`.
#' @param sample_groups The sample group of each injection to be processed. The
#'   default puts every injection in one group, in which xcms keeps a feature
#'   only if it is found in half of all injections. Without `data`, it is
#'   required when `samples` reaches past the measured files.
#'
#' @return A list of four xcms parameter objects. `chrom_peaks` is a
#'   `CentWaveParam` for `findChromPeaks()`, `merge` a
#'   `MergeNeighboringPeaksParam` for `refineChromPeaks()`, `group` a
#'   `PeakDensityParam` for `groupChromPeaks()`, and `retention` a
#'   `PeakGroupsParam` for `adjustRtime()`.
#'
#' @examples
#' \donttest{
#' files <- list.files(
#'   system.file("extdata", package = "paramounter"),
#'   pattern = "\\.mzXML$",
#'   full.names = TRUE
#' )
#' params <- paramounter(files[1:2])
#' to_xcms(params)$chrom_peaks
#' }
#'
#' \dontrun{
#' # `data` is an XcmsExperiment, `qc` the indices of its pooled QC injections,
#' # and `groups` the sample group of each injection
#' xp <- to_xcms(params, samples = qc, sample_groups = groups)
#' data <- xcms::findChromPeaks(data, xp$chrom_peaks)
#' data <- xcms::refineChromPeaks(data, xp$merge)
#' data <- xcms::groupChromPeaks(data, xp$group)
#' data <- xcms::adjustRtime(data, xp$retention)
#' xp <- to_xcms(params, data, samples = qc, sample_groups = groups)
#' data <- xcms::groupChromPeaks(data, xp$group)
#' }
#'
#' @export
to_xcms <- function(params, data = NULL, samples = NULL, sample_groups = NULL) {
  check_s7(params, universal_parameters, "params")
  # not checked against length(params@files), because the files measured are a
  # few representative injections and the files processed are usually many more
  if (!is.null(sample_groups) && length(sample_groups) == 0L) {
    stop("`sample_groups` must have at least one entry.", call. = FALSE)
  }
  if (!is.null(samples)) {
    check_numeric_vector(samples, "samples")
    if (length(unique(samples)) < 3L || any(samples < 1 | samples != round(samples))) {
      stop("`samples` must be at least 3 distinct injection indices.", call. = FALSE)
    }
    # the default sampleGroups has one entry per measured file, which xcms's
    # groupChromPeaks() rejects on a larger experiment, after peak detection
    if (is.null(data) && is.null(sample_groups) && max(samples) > length(params@files)) {
      stop(
        "`samples` reaches injection ", max(samples), " but only ",
        length(params@files), " files were measured: set `sample_groups`, ",
        "one entry per injection to be processed.",
        call. = FALSE
      )
    }
  }

  grouping <- NULL
  if (!is.null(data)) {
    grouping <- measure_grouping(params, data, samples)
    if (is.null(sample_groups)) {
      sample_groups <- rep(1L, length(data))
    }
  } else if (length(params@distributions$mass_shift) == 0L) {
    warning(
      "Instrument shifts unavailable (fewer than two files); grouping `bw` and `binSize` fall back to 5 and 0.012.",
      call. = FALSE
    )
  }

  v <- xcms_values(params, sample_groups, grouping)
  list(
    chrom_peaks = xcms::CentWaveParam(
      ppm = v$ppm,
      peakwidth = v$peakwidth,
      snthresh = v$snthresh,
      prefilter = v$prefilter,
      mzdiff = v$mzdiff,
      noise = v$noise,
      integrate = v$integrate
    ),
    group = xcms::PeakDensityParam(
      sampleGroups = v$sample_groups,
      bw = v$bw,
      binSize = v$binSize,
      ppm = v$group_ppm,
      minFraction = v$minFraction,
      minSamples = v$minSamples,
      maxFeatures = v$maxFeatures
    ),
    retention = xcms::PeakGroupsParam(
      minFraction = 0.9,
      extraPeaks = 1L,
      smooth = "loess",
      span = 0.4,
      family = "gaussian",
      subset = if (is.null(samples)) integer() else as.integer(unique(samples)),
      subsetAdjust = "average"
    ),
    merge = xcms::MergeNeighboringPeaksParam(expandRt = 4, ppm = v$ppm, minProp = 0.75)
  )
}

#' Measure the final grouping on an aligned xcms object
#'
#' Checks `data`, chooses the injections, and runs `grouping_spread()` and
#' `grouping_values()`. The seed window is four times the detection `ppm`, at
#' least 10 ppm, and the largest retention time drift, or 30 s without it. A
#' message reports the values measured.
#'
#' @param params A [universal_parameters] object.
#' @param data An aligned `XcmsExperiment`.
#' @param samples Optional injection indices, as in [to_xcms()].
#'
#' @return The list from `grouping_values()`.
#' @noRd
measure_grouping <- function(params, data, samples = NULL) {
  config <- params@config
  if (!inherits(data, "XcmsExperiment") || !xcms::hasChromPeaks(data)) {
    stop(
      "`data` must be an `XcmsExperiment` with chromatographic peaks ",
      "(after `findChromPeaks()` and `adjustRtime()`).",
      call. = FALSE
    )
  }
  if (!xcms::hasAdjustedRtime(data)) {
    warning(
      "`data` has no adjusted retention times; grouping is measured on the ",
      "unaligned peaks. Run `adjustRtime()` first.",
      call. = FALSE
    )
  }
  n <- length(data)
  if (is.null(samples)) {
    samples <- unique(round(seq(1, n, length.out = min(n, 30L))))
  }
  if (any(samples > n)) {
    stop(
      sprintf("`samples` must be injection indices between 1 and %d.", n),
      call. = FALSE
    )
  }

  est <- point_estimates(params)
  # ponytail: seed = 4x detection ppm and the raw drift; the truncation warning in
  # grouping_values() says when a run needs a wider one
  seed_ppm <- if (is.na(est$max_ppm)) 20 else max(10, 4 * est$max_ppm)
  seed_bw <- if (is.na(est$max_rt_shift)) 30 else est$max_rt_shift

  spread <- grouping_spread(
    xcms::chromPeaks(data),
    samples,
    seed_ppm = seed_ppm,
    seed_bw = seed_bw
  )
  g <- grouping_values(spread, config@tolerance_quantile)
  message(
    sprintf(
      "Grouping measured on %d single-ion features in %d injections: %s, bw %.1f s.",
      g$n_features,
      length(unique(samples)),
      if (g$form == "ppm") {
        sprintf("binSize %.4f + ppm %.1f", g$binSize, g$ppm)
      } else {
        sprintf("binSize %.4f", g$binSize)
      },
      g$bw
    )
  )
  g
}
