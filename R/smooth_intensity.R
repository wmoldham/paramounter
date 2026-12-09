# smooth_intensity.R

#' Smooth a chromatogram
#'
#' Step 3 of the method. Replaces each intensity with a weighted mean of the
#' intensities within `half_window` scans on either side. The weights fall
#' linearly from the centre, `1, 2, ..., half_window + 1, ..., 2, 1`, and are
#' renormalised at the ends of the trace. A `half_window` of `0` returns the
#' input unchanged.
#'
#' @param intensity Numeric vector of finite intensities in scan order.
#' @param half_window Number of scans on each side of the centre.
#'
#' @return A numeric vector the same length as `intensity`.
#' @noRd
smooth_intensity <- function(intensity, half_window = 0L) {
  check_numeric_vector(intensity, "intensity")
  check_nonneg_integer(half_window, "half_window")
  half_window <- as.integer(half_window)

  if (length(intensity) <= 1L || half_window == 0L) {
    return(intensity)
  }

  n <- half_window
  kernel <- c(seq_len(n), n + 1L, rev(seq_len(n)))
  padded <- c(rep(0, n), intensity, rep(0, n))
  mask <- c(rep(0, n), rep(1, length(intensity)), rep(0, n))
  numerator <- stats::filter(
    padded,
    kernel,
    sides = 2
  )
  denominator <- stats::filter(
    mask,
    kernel,
    sides = 2
  )
  keep <- (n + 1L):(n + length(intensity))
  as.numeric(numerator[keep] / denominator[keep])
}
