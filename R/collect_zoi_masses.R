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
#' Two details of the original's walk are corrected outside `legacy_walk`, and
#' both concern what the walk lets into the mass tolerance.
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
#'   original does: the mass that fails the outlier test is kept, and the
#'   intensity test reads the bin's mean. The default, `FALSE`, drops that mass
#'   and reads the intensity of the centroid taken. Kept in step with
#'   [pm_config]'s `legacy`, which sets it in the pipeline.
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
    legacy_walk = FALSE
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
  apex <- as.integer(apex)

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
