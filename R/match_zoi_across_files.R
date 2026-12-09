# match_zoi_across_files.R

#' Match isolated zones across files
#'
#' Part of step 11 of the method. The first file is the anchor. For each anchor
#' zone, it takes in each other file the zone within `mz_tol` and `rt_tol` that
#' is closest, by `sqrt((dmz / mz_tol)^2 + (drt / rt_tol)^2)`. A zone is kept
#' only if it is matched in every file.
#'
#' @param zoi_list List of at least two data frames, one per file, each with
#'   columns `mz` and `rt` for that file's isolated zones. Names label the
#'   output columns.
#' @param mz_tol Half-width of the m/z window, inclusive.
#' @param rt_tol Half-width of the retention time window, inclusive.
#'
#' @return A list of two matrices, `mz` and `rt`, with one row per matched ion
#'   and one column per file. Both have zero rows when nothing is matched in
#'   every file.
#' @noRd
match_zoi_across_files <- function(
    zoi_list,
    mz_tol = 0.015,
    rt_tol = 30
) {
  if (!is.list(zoi_list) || is.data.frame(zoi_list)) {
    stop(
      "`zoi_list` must be a list of data frames.",
      call. = FALSE
    )
  }
  if (length(zoi_list) < 2L) {
    stop(
      "`zoi_list` must contain at least two files.",
      call. = FALSE
    )
  }
  for (i in seq_along(zoi_list)) {
    element <- zoi_list[[i]]
    if (!is.data.frame(element) || !all(c("mz", "rt") %in% names(element))) {
      stop(
        sprintf("`zoi_list[[%d]]` must be a data frame with `mz` and `rt` columns.", i),
        call. = FALSE
      )
    }
    check_numeric_vector(element$mz, sprintf("zoi_list[[%d]]$mz", i))
    check_numeric_vector(element$rt, sprintf("zoi_list[[%d]]$rt", i))
  }
  check_positive_number(mz_tol, "mz_tol")
  check_positive_number(rt_tol, "rt_tol")

  n_files <- length(zoi_list)
  anchor <- zoi_list[[1]]
  n_anchor <- nrow(anchor)
  matched_mz <- matrix(NA_real_, nrow = n_anchor, ncol = n_files)
  matched_rt <- matrix(NA_real_, nrow = n_anchor, ncol = n_files)
  matched_mz[, 1] <- anchor$mz
  matched_rt[, 1] <- anchor$rt
  alive <- rep(TRUE, n_anchor)

  if (n_anchor > 0L) {
    for (k in 2:n_files) {
      fk <- zoi_list[[k]]
      for (i in which(alive)) {
        anchor_mz <- anchor$mz[i]
        anchor_rt <- anchor$rt[i]
        in_window <- which(
          abs(fk$mz - anchor_mz) <= mz_tol &
            abs(fk$rt - anchor_rt) <= rt_tol
        )
        if (length(in_window) == 0L) {
          alive[i] <- FALSE
        } else {
          distance <- sqrt(
            (abs(fk$mz[in_window] - anchor_mz) / mz_tol)^2 +
              (abs(fk$rt[in_window] - anchor_rt) / rt_tol)^2
          )
          pick <- in_window[which.min(distance)]
          matched_mz[i, k] <- fk$mz[pick]
          matched_rt[i, k] <- fk$rt[pick]
        }
      }
    }
  }

  file_names <- names(zoi_list)
  matched_mz <- matched_mz[alive, , drop = FALSE]
  matched_rt <- matched_rt[alive, , drop = FALSE]
  colnames(matched_mz) <- file_names
  colnames(matched_rt) <- file_names
  list(mz = matched_mz, rt = matched_rt)
}
