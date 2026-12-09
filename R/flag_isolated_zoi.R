# flag_isolated_zoi.R

#' Flag isolated zones
#'
#' Step 8 of the method. A zone is isolated when the apexes of the zones before
#' and after it in the same bin both lie more than `min_gap` away. The lone zone
#' of a bin is isolated. Pass every zone of the bin, including those that later
#' fail a filter, because each can be confused with its neighbours when zones
#' are matched across files.
#'
#' @param apex_rt Apex retention times of the zones in one bin, in
#'   non-decreasing order.
#' @param min_gap Separation, in the units of `apex_rt`, that makes a zone
#'   isolated.
#'
#' @return A logical vector the same length as `apex_rt`.
#' @noRd
flag_isolated_zoi <- function(apex_rt, min_gap = 300) {
  check_numeric_vector(apex_rt, "apex_rt")
  check_nonneg_number(min_gap, "min_gap")

  n <- length(apex_rt)
  if (n == 0L) {
    return(logical(0))
  }
  if (n > 1L && any(diff(apex_rt) < 0)) {
    stop(
      "`apex_rt` must be in non-decreasing order.",
      call. = FALSE
    )
  }

  gaps <- diff(apex_rt) > min_gap
  c(gaps, TRUE) & c(TRUE, gaps)
}
