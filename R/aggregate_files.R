# aggregate_files.R

#' Trim one tail of a distribution
#'
#' Drops the non-finite values, then keeps `round(n * keep)` of the rest.
#' `remove = "high"` drops the largest values, and `remove = "low"` drops the
#' smallest.
#'
#' @param x Numeric vector.
#' @param keep Fraction to keep, in `(0, 1]`.
#' @param remove The tail to drop, `"high"` or `"low"`.
#'
#' @return The kept values.
#' @noRd
trim_distribution <- function(x, keep = 0.97, remove = c("high", "low")) {
  remove <- match.arg(remove)
  x <- x[is.finite(x)]
  sort(x, decreasing = (remove == "low"))[seq_len(round(length(x) * keep))]
}

#' Derive the ppm cutoff from the pooled ppm values
#'
#' Keeps the lowest `trim` fraction of the sorted values and returns the value
#' at `quantile` of those. With no values, it returns `Inf`.
#'
#' @param ppm Numeric vector of pooled ppm values.
#' @param trim Fraction kept before the quantile is read.
#' @param quantile Quantile within the kept values.
#'
#' @return A single number.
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

#' Pool the measurements of all files
#'
#' Pools the noise cutoffs and zones of every file, discards the zones at or
#' above the ppm cutoff, and fills each distribution from its own subset of the
#' zones that remain. With two or more files, it also matches isolated zones
#' across files and measures the drift. The method article describes these as
#' steps 9 to 11.
#'
#' @param per_file List with one element per file, each the list that
#'   `measure_file()` returns.
#' @param files Paths of the files, one per element of `per_file`.
#' @param config A [pm_config].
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

  # The mass tolerances come from isolated zones at least `tolerance_min_scans`
  # wide. The parameters article gives the evidence.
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

  # The tolerances are not trimmed, so that `tolerance_quantile` is read from the
  # measured values. Trimming 3% first would move the 0.95 quantile to 0.92.
  distributions <- empty_distributions()
  distributions$ppm <- as.numeric(tol$ppm)
  # xcms's ppm is read from the step
  distributions$ppm_step <- as.numeric(tol$ppm_step)
  distributions$mz_diff <- as.numeric(tol$mz_diff)
  # MS-DIAL's and MZmine's mass tolerances are read from these
  distributions$ppm_apex <- as.numeric(tol$ppm_apex)
  distributions$mz_apex <- as.numeric(tol$mz_apex)
  distributions$mz_range <- as.numeric(tol$mz_range)
  distributions$noise <- trim_distribution(noise_pooled, trim, "high")
  # Every zone wide enough enters, isolated or not. The base width is NA where
  # it could not be measured. A width longer than `isolation_gap` is a plateau
  # of the baseline rather than a peak.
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
    # The drift is a tolerance too, so the zones matched across files are
    # isolated and at least `tolerance_min_scans` wide.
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
