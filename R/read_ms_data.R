# read_ms_data.R

#' Read one LC-MS data file
#'
#' `read_ms_data()` reads the centroids of every scan at one MS level, using
#' Spectra with the mzR backend. [paramounter()] calls it for each file.
#'
#' The data must be centroided. A file acquired with polarity switching must be
#' read one polarity at a time, and reading it whole is an error.
#'
#' @param file Path to an mzML, mzXML or netCDF file.
#' @param ms_level The MS level to read.
#' @param polarity `1` for positive scans, `0` for negative scans, or `NULL` for
#'   every scan.
#'
#' @return A list with one entry per scan in each of three elements. `mz` and
#'   `intensity` are lists of numeric vectors, and `rtime` is a numeric vector of
#'   retention times in seconds.
#'
#' @examples
#' \donttest{
#' file <- system.file("extdata", "UrineOriginal1.mzXML", package = "paramounter")
#' scans <- read_ms_data(file)
#' length(scans$rtime)
#' }
#'
#' @export
read_ms_data <- function(file, ms_level = 1L, polarity = NULL) {
  if (!is.character(file) || length(file) != 1L || is.na(file)) {
    stop(
      "`file` must be a single file path.",
      call. = FALSE
    )
  }
  if (!file.exists(file)) {
    stop(
      sprintf("File not found: %s", file),
      call. = FALSE
    )
  }
  check_count(ms_level, "ms_level")
  ms_level <- as.integer(ms_level)
  if (!is.null(polarity)) {
    check_scalar(
      polarity,
      "polarity",
      "`NULL`, `1` (positive) or `0` (negative)",
      min = 0,
      max = 1,
      integer = TRUE
    )
  }

  spectra <- Spectra::Spectra(file, source = Spectra::MsBackendMzR())
  spectra <- Spectra::filterMsLevel(spectra, ms_level)
  if (is.null(polarity)) {
    found <- unique(stats::na.omit(Spectra::polarity(spectra)))
    if (length(found) > 1L) {
      stop(
        sprintf(
          "%s holds both polarities at MS level %d. Measure one at a time with `polarity = 1` (positive) or `polarity = 0` (negative).",
          file,
          ms_level
        ),
        call. = FALSE
      )
    }
  } else {
    spectra <- Spectra::filterPolarity(spectra, as.integer(polarity))
  }
  if (length(spectra) == 0L) {
    stop(
      sprintf(
        "No MS level %d spectra%s found in %s",
        ms_level,
        if (is.null(polarity)) "" else sprintf(" of polarity %d", as.integer(polarity)),
        file
      ),
      call. = FALSE
    )
  }

  list(
    mz = as.list(Spectra::mz(spectra)),
    intensity = as.list(Spectra::intensity(spectra)),
    rtime = Spectra::rtime(spectra)
  )
}
