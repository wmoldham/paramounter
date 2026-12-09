# aggregate_files.R

#' Trim outliers from one tail of a distribution
#'
#' Keeps the given fraction of the values, dropping the outliers from whichever
#' tail is not wanted: `remove = "high"` keeps the lowest `keep` fraction (for
#' quantities summarised by their maximum), `remove = "low"` keeps the highest
#' `keep` fraction (for quantities summarised by their minimum). Non-finite
#' values are dropped first. The kept count is `round(n * keep)`.
#'
#' @param x Numeric vector.
#' @param keep Fraction to keep in `(0, 1]`.
#' @param remove Which tail to drop, `"high"` or `"low"`.
#'
#' @return The kept values as a numeric vector.
#' @noRd
trim_distribution <- function(x, keep = 0.97, remove = c("high", "low")) {
  remove <- match.arg(remove)
  x <- x[is.finite(x)]
  sort(x, decreasing = (remove == "low"))[seq_len(round(length(x) * keep))]
}

#' Determine the ppm cutoff from the pooled ppm distribution
#'
#' A zone whose mass trace scatters past this cutoff is noise rather than
#' signal. Sorts the pooled ppm values, keeps the lowest `trim` fraction, and
#' takes the value at the `quantile` position of that trimmed set. Returns `Inf`
#' (no filtering) when there are no values.
#'
#' @param ppm Numeric vector of pooled ppm values.
#' @param trim Fraction kept when trimming outliers before the quantile.
#' @param quantile Quantile position within the trimmed set.
#'
#' @return A single cutoff value.
#' @noRd
compute_ppm_cutoff <- function(ppm, trim, quantile) {
  s <- sort(ppm[is.finite(ppm)])
  n <- length(s)
  if (n == 0L) {
    return(Inf)
  }
  trimmed <- s[seq_len(max(round(n * trim), 1L))]
  trimmed[max(round(length(trimmed) * quantile), 1L)]
}

#' Aggregate per-file measurements into universal parameters
#'
#' Combines the per-file outputs of the measurement step into the final
#' [universal_parameters].
#'
#' It pools the per-bin noise and stacks the per-zone tables across files. It
#' then determines the relative-tolerance cutoff, either from `config@ppm_cutoff`
#' or from the pooled ppm at `config@ppm_quantile`, and drops the zones that fail
#' it. The thresholds are then trimmed, dropping the tail opposite the statistic
#' each is summarised by. The tolerances, the instrument shifts among them, are
#' kept whole so that their quantile is taken from the measured values, not
#' from values already cut once.
#'
#' It also collects each file's mean MS1 scan interval into `scan_interval`.
#'
#' Given two or more files it also derives each file's clean zones, meaning those
#' that survived the cutoff, were flagged isolated and are at least
#' `tolerance_min_scans` wide, and runs `match_zoi_across_files()` then
#' `estimate_instrument_shift()` to obtain the mass- and retention-time-shift
#' distributions.
#'
#' @param per_file List with one element per file, each the list returned by the
#'   per-file measurement step (with numeric `noise` and a data frame `zoi`,
#'   and optionally `scan_interval`).
#' @param files Character vector of the file paths, one per element of
#'   `per_file`.
#' @param config The [pm_config] giving the analysis settings.
#'
#' @return A [universal_parameters] object.
#' @noRd
aggregate_files <- function(per_file, files, config = pm_config()) {
  if (!is.list(per_file) || length(per_file) == 0L) {
    stop("`per_file` must be a non-empty list.", call. = FALSE)
  }
  for (i in seq_along(per_file)) {
    pf <- per_file[[i]]
    if (!is.list(pf) ||
        !all(c("noise", "zoi") %in% names(pf)) ||
        !is.numeric(pf$noise) ||
        !is.data.frame(pf$zoi)) {
      stop(
        sprintf("`per_file[[%d]]` must be a list with numeric `noise` and a data frame `zoi`.", i),
        call. = FALSE
      )
    }
  }
  if (!is.character(files) || length(files) != length(per_file)) {
    stop("`files` must be a character vector, one per file.", call. = FALSE)
  }
  check_s7(config, pm_config, "config")

  noise_pooled <- unlist(lapply(per_file, `[[`, "noise"))
  zoi_pooled <- do.call(rbind, lapply(per_file, `[[`, "zoi"))

  cutoff <- if (is.null(config@ppm_cutoff)) {
    compute_ppm_cutoff(zoi_pooled$ppm, config@trim, config@ppm_quantile)
  } else {
    config@ppm_cutoff
  }
  kept <- zoi_pooled[zoi_pooled$ppm < cutoff, , drop = FALSE]
  trim <- config@trim

  # The tolerances are measured on the zones that are chromatographic peaks,
  # those isolated and wide enough to be more than a blip. See pm_config()'s
  # `tolerance_isolated` and `tolerance_min_scans` for the evidence.
  use <- kept$width_scans >= config@tolerance_min_scans
  if (config@tolerance_isolated) {
    use <- use & kept$isolated
  }
  tol <- kept[use, , drop = FALSE]
  if (nrow(tol) == 0L && nrow(kept) > 0L) {
    stop(
      "No zones left to measure tolerances on: none of the ", nrow(kept),
      " zones is ", if (config@tolerance_isolated) "isolated and ",
      "at least ", config@tolerance_min_scans, " scans wide. ",
      "Relax `tolerance_isolated` or `tolerance_min_scans` in pm_config(), ",
      "or lower `isolation_gap`.",
      call. = FALSE
    )
  }

  # The tolerance distributions are kept whole, so that `tolerance_quantile` is
  # taken from the measured values rather than from an already-trimmed prefix
  # of them. Trimming first would compose with the quantile, and 0.97 then 0.95
  # lands at 0.9215. Kept whole, `summary` and `plot()` also show the real
  # tail, which check_estimates() needs to be useful.
  distributions <- empty_distributions()
  distributions$ppm <- as.numeric(tol$ppm)
  # the ppm estimate is drawn from the step; see zoi_features()
  distributions$ppm_step <- as.numeric(tol$ppm_step)
  distributions$mz_diff <- as.numeric(tol$mz_diff)
  # what the MS-DIAL and mzmine mass tolerances test; see zoi_features()
  distributions$ppm_apex <- as.numeric(tol$ppm_apex)
  distributions$mz_apex <- as.numeric(tol$mz_apex)
  distributions$mz_range <- as.numeric(tol$mz_range)
  distributions$noise <- trim_distribution(noise_pooled, trim, "high")
  # Every zone wide enough enters, isolated or not. The base width is NA where
  # it could not be measured (base not reached, or too near the noise; see
  # measure_file()), and the NA, not isolation, picks the peaks. On a HILIC run
  # nearly every real peak has a neighbour within `isolation_gap`, so the
  # isolated zones were the void and the column wash. A zone wider than
  # `isolation_gap` is taken as a baseline plateau rather than a peak; on
  # Orbitrap lipidomics and HILIC data such zones were a small share of the
  # measured widths. Only the upper bound, which centWave was found
  # insensitive to, can feel the cap.
  w <- kept$width_seconds[kept$width_scans >= config@tolerance_min_scans]
  distributions$width_seconds <- w[!is.na(w) & w <= config@isolation_gap]
  distributions$width_scans <- as.numeric(trim_distribution(kept$width_scans, trim, "high"))
  distributions$sn <- trim_distribution(kept$sn, trim, "low")
  distributions$height <- trim_distribution(kept$height, trim, "low")
  # one per file, for the 12-scan floor on xcms's lower peakwidth bound; see
  # xcms_values()
  interval <- as.numeric(unlist(lapply(per_file, `[[`, "scan_interval")))
  distributions$scan_interval <- interval[is.finite(interval)]

  if (length(per_file) > 1L) {
    # The shifts are tolerances too (they set grouping `binSize` and `bw` from
    # their largest value), so the scan minimum applies to the zones matched
    # across files as well. Those zones are already isolated. Without it, one
    # isolated 2-scan blip matched in every file can set `binSize` alone.
    clean <- lapply(per_file, function(pf) {
      z <- pf$zoi
      keep_clean <- z$ppm < cutoff & z$isolated & z$width_scans >= config@tolerance_min_scans
      data.frame(mz = z$reference_mz[keep_clean], rt = z$apex_rt[keep_clean])
    })
    matched <- match_zoi_across_files(
      clean,
      mz_tol = config@match_mz_tol,
      rt_tol = config@match_rt_tol
    )
    shifts <- estimate_instrument_shift(matched)
    # untrimmed, like the other tolerances, so that the alignment tolerances'
    # quantile is taken from the whole spread. The anchor grouping still reads
    # the trimmed maximum: `shift_anchor()` trims where it reads.
    distributions$mass_shift <- sort(shifts$mass_shift)
    distributions$rt_shift <- sort(shifts$rt_shift)
  }

  universal_parameters(distributions = distributions, files = files, config = config)
}
