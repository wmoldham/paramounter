# estimate_instrument_shift.R

#' Measure the drift of each matched ion
#'
#' Part of step 11 of the method. For each ion matched by
#' `match_zoi_across_files()`, the drift is the range of its m/z and of its
#' retention time across files. The values are returned untrimmed.
#'
#' @param matched The list of `mz` and `rt` matrices from
#'   `match_zoi_across_files()`.
#'
#' @return A list with `mass_shift` and `rt_shift`, each with one value per
#'   matched ion.
#' @noRd
estimate_instrument_shift <- function(matched) {
  if (!is.list(matched) || !all(c("mz", "rt") %in% names(matched))) {
    stop(
      "`matched` must be a list with `mz` and `rt` elements.",
      call. = FALSE
    )
  }
  mz <- matched$mz
  rt <- matched$rt
  if (!is.matrix(mz) || !is.numeric(mz)) {
    stop(
      "`matched$mz` must be a numeric matrix.",
      call. = FALSE
    )
  }
  if (!is.matrix(rt) || !is.numeric(rt)) {
    stop(
      "`matched$rt` must be a numeric matrix.",
      call. = FALSE
    )
  }
  if (!identical(dim(mz), dim(rt))) {
    stop(
      "`matched$mz` and `matched$rt` must have the same dimensions.",
      call. = FALSE
    )
  }
  if (ncol(mz) < 2L) {
    stop(
      "`matched` must contain at least two files (columns).",
      call. = FALSE
    )
  }
  if (nrow(mz) > 0L && (any(!is.finite(mz)) || any(!is.finite(rt)))) {
    stop(
      "`matched$mz` and `matched$rt` must not contain NA, NaN, or infinite values.",
      call. = FALSE
    )
  }

  # apply() over zero rows already gives numeric(0)
  row_span <- function(m) apply(m, 1, function(row) diff(range(row)))
  list(
    mass_shift = row_span(mz),
    rt_shift = row_span(rt)
  )
}
