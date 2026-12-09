# zoi_base_width.R

#' Measure the base width of a zone
#'
#' Part of step 7 of the method. The trace is the most intense centroid in the
#' bin at each scan, smoothed as the chromatogram is. From the apex, the walk
#' goes out on each side to the first scan below `fraction` of the apex and
#' places the edge by linear interpolation. The walk may go one scan beyond the
#' zone. If the trace has not fallen to `fraction` of the apex by then, on
#' either side, the width is `NA`.
#'
#' At the default `fraction` of 0.05, a Gaussian peak measures about 4.9
#' standard deviations at every height. The function skips argument checks,
#' because `measure_file()` builds its input.
#'
#' @param int_list The bin's intensities at each scan, from
#'   `assemble_bin_traces()`.
#' @param start,end First and last scans of the zone, from `find_zoi()`.
#' @param apex Scan index of the apex.
#' @param rtime Retention time of each scan.
#' @param half_window The half-window of `smooth_intensity()`.
#' @param fraction Fraction of the apex at which the width is measured.
#'
#' @return The width in seconds, or `NA`.
#' @noRd
zoi_base_width <- function(
    int_list,
    start,
    end,
    apex,
    rtime,
    half_window = 0L,
    fraction = 0.05
) {
  # one scan either side of the zone, so an edge can fall between the zone's
  # last scan and the one beyond it, but no further out
  scans <- max(1L, start - 1L):min(length(rtime), end + 1L)
  trace <- vapply(
    scans,
    function(s) {
      v <- int_list[[s]]
      if (length(v) == 0L) 0 else max(v)
    },
    numeric(1)
  )
  if (half_window > 0L) {
    trace <- smooth_intensity(trace, half_window)
  }
  t <- rtime[scans]
  i <- apex - scans[1L] + 1L
  level <- fraction * trace[i]
  below <- which(trace < level)
  left <- below[below < i]
  right <- below[below > i]
  if (length(left) == 0L || length(right) == 0L) {
    return(NA_real_)
  }
  # interpolate each edge between the first scan below `level` and the one
  # inside it
  a <- left[length(left)]
  b <- right[1L]
  lo <- t[a] + (level - trace[a]) / (trace[a + 1L] - trace[a]) * (t[a + 1L] - t[a])
  hi <- t[b] - (level - trace[b]) / (trace[b - 1L] - trace[b]) * (t[b] - t[b - 1L])
  hi - lo
}
