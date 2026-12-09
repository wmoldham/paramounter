# paramounter.R

#' Measure LC-MS parameters from data files
#'
#' `paramounter()` reads each centroided data file, measures its chromatographic
#' peaks, and pools the measurements across files. With two or more files, it
#' also measures how far the m/z and retention time of each ion drift between
#' files.
#'
#' Pass the result to [to_xcms()], [to_msdial()] or [to_mzmine()] to get
#' settings. [The method step by step](https://wmoldham.github.io/paramounter/articles/method.html)
#' describes each measurement.
#'
#' @param files Paths to centroided mzML, mzXML or netCDF files.
#' @param config A [pm_config] object with the measurement settings.
#' @param reader A function that reads one file. It takes a path and returns a
#'   list like the one [read_ms_data()] returns. For one polarity of a
#'   polarity-switching file, use `function(f) read_ms_data(f, polarity = 1)`.
#'
#' @return A [universal_parameters] object.
#'
#' @examples
#' \donttest{
#' files <- list.files(
#'   system.file("extdata", package = "paramounter"),
#'   pattern = "\\.mzXML$",
#'   full.names = TRUE
#' )
#' params <- paramounter(files[1:2])
#' params
#' }
#'
#' @export
paramounter <- function(files, config = pm_config(), reader = read_ms_data) {
  if (!is.character(files) || length(files) == 0L || any(is.na(files))) {
    stop("`files` must be a non-empty character vector of file paths.", call. = FALSE)
  }
  missing <- !file.exists(files)
  if (any(missing)) {
    stop(
      sprintf("File(s) not found: %s", paste(files[missing], collapse = ", ")),
      call. = FALSE
    )
  }
  check_s7(config, pm_config, "config")
  if (!is.function(reader)) {
    stop("`reader` must be a function.", call. = FALSE)
  }

  per_file <- lapply(files, function(file) {
    traces <- reader(file)
    measure_file(traces$mz, traces$intensity, traces$rtime, config)
  })
  aggregate_files(per_file, files, config)
}
