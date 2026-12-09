# assemble_bin_traces.R

#' Build the chromatogram of one bin
#'
#' Step 2 of the method. Expands one bin from `bin_peaks()` to one entry per
#' scan. The chromatogram is the mean intensity of the bin's centroids at each
#' scan, and zero at a scan without one.
#'
#' @param bin One element of the `bins` list from `bin_peaks()`.
#' @param n_scans Number of scans in the file.
#'
#' @return A list with `mz_list` and `int_list`, the bin's m/z values and
#'   intensities at each scan, and `eic`, the chromatogram. All three have
#'   length `n_scans`.
#' @noRd
assemble_bin_traces <- function(bin, n_scans) {
  if (!is.list(bin) || !all(c("scan", "mz", "intensity") %in% names(bin))) {
    stop(
      "`bin` must be a list with `scan`, `mz`, and `intensity` elements.",
      call. = FALSE
    )
  }
  check_count(n_scans, "n_scans")
  scan <- bin$scan
  mz <- bin$mz
  intensity <- bin$intensity
  if (!is.numeric(scan) || !is.numeric(mz) || !is.numeric(intensity)) {
    stop(
      "`scan`, `mz`, and `intensity` must be numeric.",
      call. = FALSE
    )
  }
  if (length(scan) != length(mz) || length(scan) != length(intensity)) {
    stop(
      "`scan`, `mz`, and `intensity` must have the same length.",
      call. = FALSE
    )
  }
  if (length(scan) > 0L) {
    if (any(!is.finite(scan)) ||
        any(scan != as.integer(scan)) ||
        any(scan < 1) ||
        any(scan > n_scans)) {
      stop(
        "`scan` must contain integer indices within [1, n_scans].",
        call. = FALSE
      )
    }
    if (any(!is.finite(mz)) || any(!is.finite(intensity))) {
      stop(
        "`mz` and `intensity` must be finite.",
        call. = FALSE
      )
    }
  }

  mz_list <- rep(list(numeric(0)), n_scans)
  int_list <- rep(list(numeric(0)), n_scans)
  eic <- numeric(n_scans)
  if (length(scan) > 0L) {
    by_mz <- split(mz, scan)
    by_int <- split(intensity, scan)
    present <- as.integer(names(by_mz))
    mz_list[present] <- by_mz
    int_list[present] <- by_int
    eic[present] <- vapply(by_int, mean, numeric(1))
  }
  list(mz_list = mz_list, int_list = int_list, eic = eic)
}
