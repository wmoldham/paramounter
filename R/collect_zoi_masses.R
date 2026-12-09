# collect_zoi_masses.R

#' Follow the mass trace of a zone
#'
#' Step 6 of the method. Walks from the apex one scan at a time to the left, then
#' to the right, and takes at each scan the centroid closest to `reference_mz`.
#' The walk in each direction stops at the first scan that meets any of these
#' conditions, and records nothing there.
#'
#' * The bin holds no centroid at the scan, or the closest centroid lies more
#'   than `max_offset` from `reference_mz`.
#' * The intensity of the closest centroid is below `cutoff`.
#' * `eic` rises again, more than `min_points` masses are recorded, and the new
#'   mass lies outside Tukey's fences of the masses with `fence` times the
#'   interquartile range.
#'
#' @param mz_list,int_list The bin's m/z values and intensities at each scan,
#'   from `assemble_bin_traces()`.
#' @param eic The bin's smoothed chromatogram.
#' @param cutoff The noise cutoff of the bin.
#' @param apex Scan index of the zone's apex.
#' @param reference_mz The m/z of the most intense centroid at the apex.
#' @param min_points The outlier test applies once more than this many masses
#'   are recorded.
#' @param fence Multiple of the interquartile range in the outlier test.
#' @param max_offset Largest distance from `reference_mz`, as a fraction of it,
#'   at which a centroid is taken for the ion.
#'
#' @return A list with `masses`, the recorded m/z values in the order apex, then
#'   leftward, then rightward, and `left_edge` and `right_edge`, the first and
#'   last scans of the walk.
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
#' Sets `max_offset` of `collect_zoi_masses()` for one file. It returns half the
#' 1st percentile of the gaps between neighbouring centroids within a scan, as
#' a fraction of m/z. Zero gaps are dropped.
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
