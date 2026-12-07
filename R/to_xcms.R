# to_xcms.R

#' Derive xcms parameter values from universal parameters
#'
#' The numeric core of [to_xcms()], separated so it can be tested without xcms
#' installed. Reads the trimmed distributions from a [universal_parameters]
#' object and applies the Paramounter conversions.
#'
#' @param params A [universal_parameters] object.
#' @param sample_groups Optional sample-group vector, one per file.
#' @param grouping Optional list from `grouping_values()`. When given, grouping
#'   `binSize`, `ppm` and `bw` come from it rather than from the raw-file shifts.
#'
#' @return A named list of the computed values.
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
      "width_seconds/height" = "peakwidth"
    ),
    "xcms"
  )
  legacy <- params@config@legacy
  peakwidth <- est$peakwidth
  interval <- params@distributions$scan_interval
  if (!legacy && length(interval) > 0L) {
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
  bw <- if (!legacy && !is.na(est$max_rt_shift)) est$max_rt_shift else 5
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
    integrate = if (legacy) 1L else 2L,
    bw = bw,
    binSize = binSize,
    group_ppm = ppm,
    minFraction = 0.5,
    minSamples = 1L,
    maxFeatures = 100L,
    obiwarp_binSize = 1,
    sample_groups = sample_groups
  )
}

#' Translate universal parameters to xcms settings
#'
#' Converts a [universal_parameters] object into the parameter objects for an
#' xcms workflow: a `CentWaveParam` for chromatographic peak detection, a
#' `MergeNeighboringPeaksParam` that joins the pieces it splits a peak into, a
#' `PeakDensityParam` for correspondence (grouping), and a `PeakGroupsParam` for
#' retention-time alignment. The conversions follow the Paramounter method:
#' `ppm` is the rounded-up 0.95 quantile of each zone's largest step from its
#' running mean m/z, which is what `CentWave`'s region-of-interest step tests
#' (under `legacy = TRUE`, the maximum of the zones' 2 SD); `noise` and the
#' prefilter intensity are the rounded-down minimum noise; the prefilter peak count is the
#' rounded-down minimum peak width in scans; `snthresh` is the minimum
#' signal-to-noise floored at 3; and the peak-width range is the 0.05 and 0.9
#' quantiles of the peaks' base widths, at 5% of the apex (by default; see
#' [pm_config]'s `tolerance_quantile` and `width_quantile`), with the lower
#' bound raised to at least 12 MS1 scans (below). Under `legacy = TRUE` the range comes
#' from the original's width, the span above noise, with its padding and its
#' wide-peak adjustment.
#'
#' The lower bound is at least 12 MS1 scans: twelve times the median across
#' files of each file's mean scan interval, rounded up to 0.1 s. `CentWave`
#' works in scans, not seconds. It turns the lower bound into its smallest
#' wavelet scale, `round(lower / mean(diff(rtime)) / 2)`, and asks every
#' region of interest for `max(4, scale - 2)` points. Below scale 6 that
#' minimum is already at 4, so a smaller bound only adds smaller wavelets,
#' which split peaks. Twelve scans is the middle of the band that rounds to 6.
#' Across 0.4-2.8 s per scan, in both chromatographies, every data set checked
#' found fewer features repeating within 30% RSD below scale 6: 9% fewer on
#' reversed-phase plasma lipids in negative mode (Orbitrap, 4 s against
#' 4.5 s), 11% in positive mode (6 s against 9-10 s), 22-24% on HILIC polar
#' metabolites (9 s against 14-17 s), and 35% on the shipped urine Q-TOF data,
#' whose 2.8 s cycle puts its 5th percentile at 3.4 scans (9 s against 34 s).
#' Known lipids were integrated as well as before: the 10th percentile of the
#' share of their area in one peak went from 0.69 to 0.70 in negative mode and
#' did not move in positive. Where the 5th percentile already lies above the
#' floor it is kept. On HILIC it does (20-28 s), and lower bounds of 12-15 s,
#' 10-13 scans, cut the tail off 17-29% of negative-mode known metabolites,
#' against 9% at 19 s. The floor is `CentWave`'s, so MS-DIAL and MZmine keep
#' the percentile. It is not applied under `legacy = TRUE`.
#'
#' `integrate` is `2`: `CentWave` places each peak's edges on the raw trace,
#' where `1` places them by descending the wavelet coefficients. With `1`, a
#' tailing peak loses its tail. On HILIC polar metabolites (Orbitrap, merged
#' peaks) the largest piece of a known compound covered a median 62-67% of its
#' tail under `1` and all of it under `2`; on reversed-phase plasma lipids,
#' 0.89 and 1.00 in negative mode, with no more splits and the area RSD across
#' pooled QCs within 1.5 points. The cost is that the edges of a tall peak run
#' down to the baseline, adding a few percent of it to the area. Under
#' `legacy = TRUE` it is `1`, as in part 2 of the original's printed output;
#' its demo `XCMS.R` used `2`.
#'
#' @section Merging split peaks:
#' `merge` is for `refineChromPeaks()`, straight after `findChromPeaks()`. At the
#' `peakwidth` emitted here, `CentWave` finds many peaks in pieces, which
#' overlap or sit within a few seconds of each other, a fraction of a ppm apart.
#' On reversed-phase plasma lipids (Orbitrap, 216-225 injections), unmerged,
#' 25% (positive) and 62% (negative) of known lipids came out in more than one
#' piece, and 1,440 and 5,711 features held two peaks from one injection,
#' against 275 and 83 for the study's own hand-tuned processing. The pieces
#' also starve the second call: grouping is measured only on features never
#' twice in one injection, which left 311 of 9,753 on negative-mode lipids.
#' Merging peaks within 4 s at the detection `ppm`, when the signal between
#' them stays above 75% of the smaller apex, brought positive mode level with
#' the hand-tuned result in features found (17,029 against 17,037) and doubled
#' (240 against 275), and gave the grouping 2,524 features to measure in
#' negative mode. `expandRt = 4` and `minProp = 0.75` are that study's
#' settings, not measured. The merge is slow: about an hour for 220 lipid
#' injections on six cores. Under `config@legacy` there is no `merge`, since
#' the original has no such step.
#'
#' @section Two calls, one per stage:
#' Detection works on each raw file alone, so its settings come from the raw
#' files `paramounter()` measured. Grouping does not: the final
#' `groupChromPeaks()` acts on peaks that are already detected and aligned, and
#' what it needs is the spread one ion's peaks still have after alignment. So call
#' `to_xcms()` twice:
#'
#' * `to_xcms(params)`, before processing. `group` holds `binSize` and `bw` from the
#'   raw-file shifts (`mass_shift`, `rt_shift`): the run *before* alignment. That is
#'   the right input for the initial grouping that `PeakGroupsParam` alignment
#'   anchors on, and no more. Under `config@legacy` it reproduces the original
#'   (`binSize` the maximum mass shift, `bw = 5`).
#' * `to_xcms(params, data)`, after `adjustRtime()`. `group` is then measured on
#'   the aligned peaks of `data`: one density grouping of the `samples` injections
#'   at a wide window, keeping the features that are plainly one ion (in at least
#'   70% of injections, never twice in one). The m/z window is twice the
#'   `tolerance_quantile` of their m/z range, as a ppm window when the range grows
#'   with m/z (Orbitrap) and a fixed `binSize` when it does not; `bw` is six times
#'   their median aligned retention-time SD. On four fasting-study arms (HILIC and
#'   reversed-phase Orbitrap, both polarities) and the shipped urine Q-TOF data,
#'   these landed on the plateau of the windows found by sweeping, at the cost of
#'   one grouping pass. A message reports what was measured.
#'
#' When the instrument shifts were never measured, the first call's `bw` and
#' `binSize` fall back to `5` and `0.012` and a warning is issued. That happens
#' with a single file, and also when several files share no zone that matched
#' across all of them.
#'
#' @section Alignment:
#' `retention` is a `PeakGroupsParam`: alignment on peak groups found in nearly
#' every injection (`minFraction = 0.9`), with a loess fit (`span = 0.4`). When
#' `samples` is given it becomes the alignment subset, and every other injection
#' takes the average adjustment of the subset injections either side of it
#' (`subsetAdjust = "average"`), the pattern for pooled QCs. These are the settings
#' the fasting study aligned with. Obiwarp, which warps the whole profile rather
#' than anchoring on peaks, made the shipped urine data worse: the median
#' retention-time SD of one ion across the five injections went from 1.13 s
#' unaligned to 2.01 s, where peak-group alignment brought it to 1.04 s.
#' Under `config@legacy` it is the original's Obiwarp with `binSize = 1`.
#'
#' @param params A [universal_parameters] object from [paramounter()].
#' @param data Optional aligned `XcmsExperiment`, after `findChromPeaks()` and
#'   `adjustRtime()`. When given, `group` is measured on its peaks (see the
#'   section below). Not available under `config@legacy`, since the original has
#'   no such step.
#' @param samples Optional integer indices of the pooled QC (or other replicate)
#'   injections in the experiment, at least 3. Pass the same indices to both calls.
#'   In the first they become the `PeakGroupsParam` alignment subset; in the second
#'   (with `data`) grouping is measured on them. Without them, alignment uses every
#'   injection, and grouping is measured on up to 30 injections evenly spaced
#'   through `data`, which spans the run (assuming acquisition order) and bounds the
#'   time taken.
#' @param sample_groups Optional vector assigning each file of the **experiment
#'   you are about to process** to a sample group, one entry per file, passed to
#'   the `PeakDensityParam`. This is normally longer than `params@files`, because
#'   the point of measuring a handful of representative injections is that you do
#'   not have to measure all of them; its length is not checked against them.
#'
#'   The default puts every *measured* file in one group, which is only right
#'   when you are processing exactly the files you measured. Set it explicitly
#'   otherwise, to the study's injection classes: with one group, a feature must
#'   be found in half of all injections, so one carried only by the pooled QCs
#'   or by one arm of the study is dropped. Without `data`, a `samples` index
#'   past the measured files shows that more injections are being processed, so
#'   leaving `sample_groups` out then is an error. With `data`, the default is
#'   one group over every injection in `data`.
#'
#' @return A named list with `chrom_peaks` (a `CentWaveParam`), `group` (a
#'   `PeakDensityParam`), and `retention` (a `PeakGroupsParam`, or an
#'   `ObiwarpParam` under `config@legacy`), ready for `findChromPeaks()`,
#'   `groupChromPeaks()`, and `adjustRtime()`; and, outside `config@legacy`,
#'   `merge` (a `MergeNeighboringPeaksParam`) for `refineChromPeaks()`.
#'
#' @examples
#' \dontrun{
#' params <- paramounter(files)
#' groups <- sampleData(data)$type # one sample group per injection in data
#' xp <- to_xcms(params, samples = qc, sample_groups = groups)
#' data <- findChromPeaks(data, xp$chrom_peaks)
#' data <- refineChromPeaks(data, xp$merge) # join split peaks
#' data <- groupChromPeaks(data, xp$group) # anchors for alignment
#' data <- adjustRtime(data, xp$retention)
#' # grouping measured on the aligned peaks
#' xp <- to_xcms(params, data, samples = qc, sample_groups = groups)
#' data <- groupChromPeaks(data, xp$group)
#' }
#'
#' @export
to_xcms <- function(params, data = NULL, samples = NULL, sample_groups = NULL) {
  check_s7(params, universal_parameters, "params")
  # deliberately not checked against length(params@files): the files measured and
  # the files to be processed are different sets, which is the point of measuring
  # a few representative injections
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
  xp <- list(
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
    retention = if (params@config@legacy) {
      xcms::ObiwarpParam(binSize = v$obiwarp_binSize)
    } else {
      xcms::PeakGroupsParam(
        minFraction = 0.9,
        extraPeaks = 1L,
        smooth = "loess",
        span = 0.4,
        family = "gaussian",
        subset = if (is.null(samples)) integer() else as.integer(unique(samples)),
        subsetAdjust = "average"
      )
    }
  )
  # the original has no merge
  if (!params@config@legacy) {
    xp$merge <- xcms::MergeNeighboringPeaksParam(expandRt = 4, ppm = v$ppm, minProp = 0.75)
  }
  xp
}

#' Measure grouping values on an aligned xcms object
#'
#' The `data` branch of [to_xcms()]: validates the object, picks the injections,
#' seeds the measurement from the raw-file estimates, and reports the result.
#'
#' The seed window only has to hold one ion whole. Its ppm is four times the
#' detection `ppm` (at least 10), because one ion's spread across injections sits
#' close to its within-peak scatter (on fasting lipid both were about 5 ppm); its
#' bandwidth is the raw retention-time drift, which alignment can only shrink.
#' Without the raw shifts it falls back to 30 s.
#'
#' @param params A [universal_parameters] object.
#' @param data An aligned `XcmsExperiment`.
#' @param samples Optional injection indices, as in [to_xcms()].
#'
#' @return The list from `grouping_values()`.
#' @noRd
measure_grouping <- function(params, data, samples = NULL) {
  config <- params@config
  if (config@legacy) {
    stop(
      "`data` is not available under `legacy = TRUE`: the original has no ",
      "post-alignment step.",
      call. = FALSE
    )
  }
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
