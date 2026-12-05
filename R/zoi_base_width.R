# zoi_base_width.R

#' Measure a zone's peak width at a fraction of its apex
#'
#' The width `centWave` wants in its `peakwidth` is the whole chromatographic
#' peak, base to base. The width the original measures is not that: it is the
#' span of the mass walk out from the apex (`collect_zoi_masses()`), which stops
#' where the bin falls below its noise cutoff. That is the part of the peak above
#' noise, so it grows with the peak's height, and on a reversed-phase Orbitrap
#' run it left the upper `peakwidth` bound (30-33 s) below the widest real peaks
#' (55-64 s at the base). This measures the peak itself.
#'
#' The trace is the zone's target ion: at each scan of the zone, the most
#' intense centroid in the bin, which is the target wherever it stands above the
#' rest of the bin. Its apex value is the intensity of the centroid that gave the
#' zone its `reference_mz`. Two other traces were rejected. The bin's mean
#' intensity, which zone detection uses, is pulled down at every scan where a
#' noise centroid shares the bin, so it jumps from scan to scan. The centroid
#' nearest `reference_mz` is a noise centroid wherever one falls closer than the
#' ion's own mass scatter, about one scan in ten on a synthetic peak with one
#' noise centroid per scan, and the walk stops there. The trace is smoothed as
#' the bin's chromatogram is, then walked out from the apex on each side to the
#' first scan below `fraction` of the apex's value. The edge is placed by linear
#' interpolation between that scan and the one inside it, so the width does not
#' jump by whole scans. At the default `fraction`, `0.05`, a Gaussian peak of
#' standard deviation `sigma` measures `2 * sqrt(2 * log(20)) * sigma`, about
#' `4.90 * sigma`, at every height.
#'
#' The walk is bounded by the zone's own indices, from `find_zoi()`. An edge may
#' fall between the zone's last scan and the one beyond it, since the zone ends
#' where the bin crosses its noise cutoff, not where the peak crosses `fraction`
#' of its apex; without that, a peak whose first scan below `fraction` lies just
#' outside its zone would lose the interpolation and measure a whole scan short.
#' Where the trace has still not fallen to `fraction` of the apex one scan beyond
#' the zone, on either side, the base was not reached and the width is `NA`. That
#' happens for a peak less than `1 / fraction` times its noise cutoff, whose base
#' lies in the noise, and for a peak abutting a neighbour in the same bin. Cut at
#' the zone's edge instead, either would measure the span above noise again,
#' which is the fault this replaces: on the fasting lipid pool3 files three in
#' four peak-like zones were of this kind, and with them in, the 95th percentile
#' of the widths stayed at the old span's 26-36 s. Left to run on, the walk would
#' cross the noise or climb into the neighbour. A second ion in the bin that
#' coelutes inside the zone, above `fraction` of the apex, is not separated: the
#' width runs on through it, as the zone itself does.
#'
#' Used outside `legacy` only. The original's width, the span of the mass walk,
#' still feeds `width_scans`, which sets the scan count of `centWave`'s prefilter
#' and MS-DIAL's minimum peak width.
#'
#' Reaching the base is not enough on its own: a small peak's trace can fall to
#' `fraction` of its apex early by sinking into the noise. So `measure_file()`
#' calls this only where `fraction` of the zone's height clears the bin's noise
#' cutoff by [pm_config]'s `width_noise_margin`.
#'
#' Called once per measured zone, so like `find_zoi()` it does not re-check what
#' `measure_file()` has already built: the traces from `assemble_bin_traces()`,
#' and `start <= apex <= end` from `find_zoi()`.
#'
#' @param int_list The bin's per-scan intensities, the `int_list` of
#'   `assemble_bin_traces()`.
#' @param start,end Single integer scan indices of the zone's first and last
#'   scan, from `find_zoi()`.
#' @param apex Single integer scan index of the zone's apex, between `start`
#'   and `end`.
#' @param rtime Numeric vector of scan retention times.
#' @param half_window Single non-negative integer, the half-window of
#'   `smooth_intensity()` (default `0`, no smoothing).
#' @param fraction Single number in `(0, 1]`, the fraction of the apex at which
#'   the width is measured (default `0.05`; `0.5` gives the FWHM).
#'
#' @return A single non-negative number, the width in seconds; `NA` when the
#'   trace does not fall to `fraction` of the apex within one scan of the zone
#'   on both sides.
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
