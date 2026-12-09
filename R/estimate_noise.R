# estimate_noise.R

#' Set the noise cutoff of a chromatogram
#'
#' Step 4 of the method. Sorts the positive intensities and examines them in
#' blocks of `block_size`. At the end of each block, it computes the mean and
#' standard deviation of the intensities so far. The search stops at the first
#' block whose next intensity reaches the mean plus `sd_factor` standard
#' deviations, and the last intensity of that block is the cutoff. Without such
#' a block, the cutoff is the last intensity of the last full block. With
#' `block_size` or fewer positive intensities, it is the largest of them.
#'
#' @param intensity Numeric vector of finite intensities.
#' @param block_size Number of intensities in each block.
#' @param sd_factor Number of standard deviations above the mean that ends the
#'   noise.
#'
#' @return A list with `cutoff`, the noise cutoff, and `noise_mean` and
#'   `noise_sd`, the mean and standard deviation of the intensities up to it.
#'   All three are zero for a trace without positive intensities.
#' @noRd
estimate_noise <- function(intensity, block_size = 10L, sd_factor = 3) {
  check_numeric_vector(intensity, "intensity")
  check_count(block_size, "block_size")
  check_nonneg_number(sd_factor, "sd_factor")
  block_size <- as.integer(block_size)

  s <- sort(intensity[intensity > 0])
  n_signal <- length(s)
  if (n_signal == 0L) {
    return(list(cutoff = 0, noise_mean = 0, noise_sd = 0))
  }
  if (n_signal <= block_size) {
    return(list(
      cutoff = s[n_signal],
      noise_mean = mean(s),
      noise_sd = if (n_signal >= 2L) stats::sd(s) else 0
    ))
  }

  checkpoints <- seq.int(block_size, n_signal, by = block_size)
  cumulative_sum <- cumsum(s)[checkpoints]
  cumulative_sq <- cumsum(s^2)[checkpoints]
  means <- cumulative_sum / checkpoints
  variances <- (cumulative_sq - cumulative_sum^2 / checkpoints) / (checkpoints - 1)
  sds <- sqrt(pmax(variances, 0))
  thresholds <- means + sd_factor * sds

  has_next <- checkpoints < n_signal
  next_value <- ifelse(has_next, s[checkpoints + 1L], NA_real_)
  exceeded <- has_next & (next_value >= thresholds)

  first_break <- which(exceeded)[1]
  position <- if (is.na(first_break)) length(checkpoints) else first_break
  cutoff_index <- checkpoints[position]

  list(
    cutoff = s[cutoff_index],
    noise_mean = means[position],
    noise_sd = sds[position]
  )
}
