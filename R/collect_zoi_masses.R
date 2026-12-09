# collect_zoi_masses.R

#' Follow a mass trace outward from a zone-of-interest apex
#'
#' Starting at the apex of a zone of interest, walks left and then right across
#' adjacent scans, collecting at each scan the m/z value nearest the reference
#' m/z. The walk in a given direction stops at the end of the trace, at a scan
#' with no signal in the mass bin, or at a scan whose intensity falls below the
#' noise cutoff.
#'
#' It also stops when the m/z it collects is a Tukey-fence outlier against the
#' values gathered so far, which marks an adjacent coeluting peak. That test
#' applies only once more than `min_points` values have been collected and the
#' smoothed intensity has begun rising again.
#'
#' Three rules keep the walk on one ion, and all concern what it lets into the
#' mass tolerance.
#'
#' * The walk drops the outlier that ends it. That mass belongs to the
#'   neighbouring peak by the walk's own test, and as the most extreme value in
#'   the set it would widen the standard deviation that `ppm` and `mz_diff` are
#'   measured from.
#' * The intensity test reads the centroid the walk takes. A bin is
#'   `bin_width` wide (0.05 Da), so on a crowded Orbitrap run it often holds a
#'   second ion. Read on the bin's mean intensity, that ion would move the edge,
#'   because a strong neighbour holds the walk open past the end of the peak and
#'   a weak one closes it early. The test reads the intensity of the centroid
#'   the walk collects, the one nearest `reference_mz`, so the edge belongs to
#'   the ion measured. With one centroid in the bin, the usual case, the two
#'   intensities are the same.
#' * A scan without the ion ends the walk. Where the ion has no centroid at a
#'   scan but another ion in the bin does, the nearest centroid belongs to the
#'   other ion, and taking it would walk on along that ion. A centroid farther
#'   from `reference_mz` than `max_offset` is taken as a scan without the ion,
#'   and the walk stops there as it does at an empty bin. `measure_file()` sets
#'   `max_offset` per file with `resolved_half_gap()`, as half the narrowest
#'   separation at which that file resolves two ions. A centroid that far out
#'   is nearer any neighbour so spaced than the ion. On the urine demo files
#'   (Q-TOF) `max_offset` is 23 ppm. On those files 90% of the walk's
#'   centroids lie within 10 ppm of the reference, and the nearest other ion in
#'   the bin lies no closer than 54 ppm (1st percentile). On Orbitrap data
#'   `max_offset` and both distances are smaller.
#'
#' The rise test still reads `eic`, the bin's smoothed chromatogram, because the
#' noise cutoff and the zones themselves come from that trace.
#'
#' The collected m/z values are used downstream to measure mass tolerance, and
#' the scan boundaries to measure peak width.
#'
#' @param mz_list List with one element per scan; each element is the numeric
#'   vector of m/z values falling in the mass bin at that scan (possibly empty).
#' @param int_list List parallel to `mz_list` giving the corresponding
#'   intensities; element `i` must have the same length as `mz_list[[i]]`.
#' @param eic Numeric vector of per-scan intensities for the bin (the smoothed
#'   extracted-ion chromatogram). Must be finite and the same length as
#'   `mz_list`. Used to detect the rise into an adjacent peak.
#' @param cutoff Single non-negative noise cutoff. A scan is included while the
#'   intensity of the centroid taken is at or above this value.
#' @param apex Single integer scan index of the ZOI apex (the starting point),
#'   typically an `apex` element from `find_zoi()`.
#' @param reference_mz Single finite reference m/z, typically the m/z of the most
#'   intense point at the apex. The nearest value to this is taken at each scan.
#' @param min_points Single non-negative integer. The outlier test is applied
#'   only once more than this many values have been collected (default `5`).
#' @param fence Single non-negative multiplier for the inter-quartile range in
#'   the Tukey outlier test (default `1.5`).
#' @param max_offset Single positive number or `Inf` (the default), the largest
#'   distance from `reference_mz`, as a fraction of it, at which a centroid is
#'   still taken for the ion.
#'
#' @return A named list with elements `masses` (the collected m/z values, one
#'   per included scan: `reference_mz`, then the walk leftwards, then
#'   rightwards), `left_edge` and `right_edge` (the leftmost
#'   and rightmost included scan indices; both equal `apex` when no neighbouring
#'   scans are included).
#'
#' @noRd
collect_zoi_masses <- function(
    mz_list,
    int_list,
    eic,
    cutoff,
    apex,
    reference_mz,
    min_points = 5L,
    fence = 1.5,
    max_offset = Inf
) {
  check_list(mz_list, "mz_list")
  check_list(int_list, "int_list")
  check_numeric_vector(eic, "eic")
  n <- length(eic)
  if (length(mz_list) != n || length(int_list) != n) {
    stop(
      "`mz_list` and `int_list` must have the same length as `eic`.",
      call. = FALSE
    )
  }
  check_matching_lengths(mz_list, int_list)
  check_nonneg_number(cutoff, "cutoff")
  check_index(apex, "apex", n, "eic")
  check_finite_number(reference_mz, "reference_mz")
  check_nonneg_integer(min_points, "min_points")
  check_nonneg_number(fence, "fence")
  if (!identical(max_offset, Inf)) {
    check_positive_number(max_offset, "max_offset")
  }
  apex <- as.integer(apex)
  max_distance <- max_offset * reference_mz

  walk <- function(masses, dir) {
    ind <- apex + dir
    repeat {
      if (ind < 1L || ind > n) break
      candidates <- mz_list[[ind]]
      if (length(candidates) == 0L) break
      taken <- if (length(candidates) == 1L) {
        1L
      } else {
        which.min(abs(candidates - reference_mz))
      }
      if (abs(candidates[taken] - reference_mz) > max_distance) break
      if (int_list[[ind]][taken] < cutoff) break
      masses <- c(masses, candidates[taken])
      if (eic[ind] > eic[ind - dir] && length(masses) > min_points) {
        quart <- stats::quantile(
          masses,
          c(0.25, 0.75),
          names = FALSE,
          type = 7
        )
        spread <- quart[2] - quart[1]
        latest <- masses[length(masses)]
        if (latest < quart[1] - fence * spread ||
            latest > quart[2] + fence * spread) {
          masses <- masses[-length(masses)]
          break
        }
      }
      ind <- ind + dir
    }
    list(masses = masses, edge = ind - dir)
  }

  left <- walk(reference_mz, -1L)
  right <- walk(left$masses, 1L)
  list(
    masses = right$masses,
    left_edge = left$edge,
    right_edge = right$edge
  )
}

#' Half the narrowest separation at which a file resolves two ions
#'
#' Sets `collect_zoi_masses()`'s `max_offset` for one file. Two centroids in
#' one scan are two ions, so the gaps between neighbouring centroids show how
#' close two ions can come and still be told apart. Their 1st percentile is
#' taken as the narrowest such separation, as a fraction of m/z, and half of it
#' is returned, because a centroid farther than that from an ion is nearer a
#' neighbour at that separation than the ion itself.
#'
#' On every data set we measured, the 1st percentile of all gaps came within
#' half of the 1st percentile of the distance to the nearest other ion at the
#' walk's own steps (46 against 54 ppm on the urine demo files), so the
#' separation can be read from the scans without walking first. Zero gaps, from
#' duplicated m/z, are dropped.
#'
#' @param mz List with one numeric vector of m/z values per scan.
#'
#' @return A single positive number, or `Inf` when no scan holds two distinct
#'   m/z values.
#' @noRd
resolved_half_gap <- function(mz) {
  gaps <- unlist(lapply(mz, function(m) {
    m <- sort(m)
    diff(m) / m[-1L]
  }))
  gaps <- gaps[gaps > 0]
  if (length(gaps) == 0L) {
    return(Inf)
  }
  # ponytail: fixed 1st percentile, read once per file; a pm_config setting if
  # some instrument's centroiding leaves spurious close pairs below it
  stats::quantile(gaps, 0.01, names = FALSE) / 2
}
