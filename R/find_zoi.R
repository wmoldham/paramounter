# find_zoi.R

#' Detect zones of interest in an intensity trace
#'
#' Identifies the zones of interest (ZOIs) in a smoothed extracted-ion
#' chromatogram: each maximal run of consecutive scans whose intensity exceeds
#' the noise cutoff, together with the index of the apex (highest-intensity
#' point, the first on a tie) within the run. ZOIs are the starting points for
#' measuring mass tolerance, peak height, and peak width.
#'
#' A run of length one, an isolated point above the cutoff, is returned as a
#' single-point ZOI. The minimum number of collected masses is applied later,
#' during feature measurement, because following even a single-point ZOI's mass
#' trace into the neighbouring scans can still gather enough values to measure.
#'
#' The measurement loop calls this once per mass bin, tens of thousands of times
#' per file, and only ever reads the index vectors. So it returns bare vectors
#' rather than a data frame the loop would immediately take apart again, and it
#' skips the argument checks, `smooth_intensity()` and `estimate_noise()` having
#' already validated the trace.
#'
#' @param intensity Numeric vector of finite intensities ordered by scan,
#'   typically the smoothed extracted-ion chromatogram from `smooth_intensity()`.
#' @param cutoff Single non-negative noise cutoff, typically the `cutoff` element
#'   returned by `estimate_noise()`. A scan is included when its intensity is
#'   strictly greater than this value.
#'
#' @return A list of three integer vectors: `start` and `end` (first and last
#'   scan index of each run) and `apex` (scan index of its highest point). A
#'   trace with no points above the cutoff gives three empty vectors.
#' @noRd
find_zoi <- function(intensity, cutoff) {
  above <- which(intensity > cutoff)
  if (length(above) == 0L) {
    return(list(start = integer(0), end = integer(0), apex = integer(0)))
  }

  gaps <- which(diff(above) != 1L)
  run_start <- c(1L, gaps + 1L)
  run_end <- c(gaps, length(above))
  start <- above[run_start]
  end <- above[run_end]
  apex <- start + vapply(
    seq_along(start),
    function(j) which.max(intensity[start[j]:end[j]]) - 1L,
    integer(1)
  )

  list(start = start, end = end, apex = apex)
}
