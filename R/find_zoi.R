# find_zoi.R

#' Find the zones of interest in a chromatogram
#'
#' Step 5 of the method. A zone of interest is a run of consecutive scans whose
#' intensity exceeds `cutoff`. Its apex is its most intense scan, the first on
#' a tie. A single scan above the cutoff is a zone too.
#'
#' The function skips argument checks, because the pipeline calls it once per
#' bin and its input is already checked.
#'
#' @param intensity Numeric vector of finite intensities in scan order.
#' @param cutoff The noise cutoff of the bin.
#'
#' @return A list of three integer vectors, `start`, `end` and `apex`, with one
#'   entry per zone. They are empty when no scan exceeds the cutoff.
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
