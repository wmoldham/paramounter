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
#' Three details of the original's walk are corrected outside `legacy_walk`,
#' and all concern what the walk lets into the mass tolerance.
#'
#' * **The outlier is not kept.** The original appends the scan's m/z, tests it,
#'   and breaks, so the mass that ended the walk stays among the collected
#'   values even though the edge stops short of its scan. It belongs to the
#'   neighbouring peak by the walk's own test, and it is the most extreme value
#'   in the set, so it widens the standard deviation that `ppm` and `mz_diff`
#'   are measured from. Here it is dropped before the walk stops.
#' * **The intensity test reads the centroid taken.** The original stops on the
#'   *mean* intensity of every centroid in the bin at that scan. A bin is
#'   `bin_width` wide (0.05 Da), so on a crowded Orbitrap run it often holds a
#'   second ion, and that ion's intensity moves the edge: a strong neighbour
#'   holds the walk open past the end of the peak, and a weak one closes it
#'   early. Here the test reads the intensity of the centroid the walk collects,
#'   the one nearest `reference_mz`, so the edge belongs to the ion measured.
#'   With one centroid in the bin, the usual case, the two are the same.
#' * **A scan without the ion ends the walk.** The original takes the nearest
#'   centroid however far it lies, so where the ion has no centroid at a scan
#'   but another ion in the bin does, it walks on along the other ion. Here a
#'   centroid farther from `reference_mz` than `max_offset` is taken as a scan
#'   without the ion, and the walk stops there as it does at an empty bin.
#'   `measure_file()` sets `max_offset` per file with `resolved_half_gap()`:
#'   half the narrowest separation at which that file resolves two ions. A
#'   centroid that far out is nearer any neighbour so spaced than the ion. On the
#'   fasting files that is 7-14 ppm (Orbitrap) and on the urine demo 23 ppm
#'   (Q-TOF). There 90% of the walk's centroids lie within 1-3 and 10 ppm of the
#'   reference, and the nearest other ion in the bin no closer than 12-22 and
#'   54 ppm (1st percentile).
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
#'   intensity of the centroid taken (under `legacy_walk`, the mean intensity of
#'   the bin) is at or above this value.
#' @param apex Single integer scan index of the ZOI apex (the starting point),
#'   typically an `apex` element from `find_zoi()`.
#' @param reference_mz Single finite reference m/z, typically the m/z of the most
#'   intense point at the apex. The nearest value to this is taken at each scan.
#' @param min_points Single non-negative integer. The outlier test is applied
#'   only once more than this many values have been collected (default `5`).
#' @param fence Single non-negative multiplier for the inter-quartile range in
#'   the Tukey outlier test (default `1.5`).
#' @param legacy_walk Single `TRUE` or `FALSE`. When `TRUE`, walk exactly as the
#'   original does: the mass that fails the outlier test is kept, the intensity
#'   test reads the bin's mean, and `max_offset` is ignored. The default,
#'   `FALSE`, drops that mass, reads the intensity of the centroid taken, and
#'   stops at a centroid farther out than `max_offset`. Kept in step with
#'   [pm_config]'s `legacy`, which sets it in the pipeline.
#' @param max_offset Single positive number or `Inf` (the default), the largest
#'   distance from `reference_mz`, as a fraction of it, at which a centroid is
#'   still taken for the ion. Read only when `legacy_walk` is `FALSE`.
#'
#' @return A named list with elements `masses` (the collected m/z values,
#'   beginning with `reference_mz`; under `legacy_walk` it ends with the outlier
#'   when one stopped the walk), `left_edge` and `right_edge` (the leftmost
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
    legacy_walk = FALSE,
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
  check_flag(legacy_walk, "legacy_walk")
  if (!identical(max_offset, Inf)) {
    check_positive_number(max_offset, "max_offset")
  }
  apex <- as.integer(apex)
  max_distance <- if (legacy_walk) Inf else max_offset * reference_mz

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
      level <- if (legacy_walk) mean(int_list[[ind]]) else int_list[[ind]][taken]
      if (level < cutoff) break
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
          if (!legacy_walk) {
            masses <- masses[-length(masses)]
          }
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
#' returned: a centroid farther than that from an ion is nearer a neighbour at
#' that separation than the ion itself.
#'
#' The 1st percentile of all gaps came within half of that of the nearest other
#' ion at the walk's own steps on the five datasets measured (urine 46 against
#' 54 ppm, fasting 14-28 against 12-22 ppm), so it can be read from the scans
#' without walking first. Zero gaps, duplicated m/z, are dropped.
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
