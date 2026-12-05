# read_ms_data.R

#' Read one LC-MS data file
#'
#' Reads a single mass-spectrometry data file and extracts the per-scan peak
#' data the analysis works from: for each scan at the requested MS level, the m/z
#' values and their intensities, together with the scan retention times. Reading
#' uses the Spectra package with its mzR backend, so any format mzR supports
#' (mzML, mzXML, CDF) can be read.
#'
#' The analysis expects centroided spectra. Profile data can be read, but
#' centroid it first or the measurements will not mean anything.
#'
#' A file acquired with polarity switching holds two runs interleaved scan by
#' scan, and must be measured one polarity at a time: read whole, every ion is
#' missing from every other scan, so no mass trace survives more than one scan
#' and nothing is measured. `polarity` selects one. Left at `NULL` on such a
#' file, reading stops with an error rather than return the interleaved scans.
#' To measure a polarity-switching run, pass a reader to [paramounter()] that
#' selects one, and run it once per polarity.
#'
#' @param file Single path to an existing mass-spectrometry data file.
#' @param ms_level Single positive integer giving the MS level to extract
#'   (default `1`).
#' @param polarity The polarity to extract, in the coding Spectra and xcms use:
#'   `1` for positive, `0` for negative. `NULL`, the default, reads every scan,
#'   and is an error when the file holds both polarities at `ms_level`.
#'
#' @return A named list with `mz` and `intensity` (each a list holding one
#'   numeric vector per scan, parallel to one another) and `rtime` (a numeric
#'   vector of scan retention times). All three have one entry per scan at the
#'   requested MS level.
#'
#' @examples
#' \dontrun{
#' f <- system.file("microtofq/MM14.mzML", package = "msdata")
#' traces <- read_ms_data(f)
#' length(traces$rtime)
#'
#' # one polarity of a polarity-switching file, then both through paramounter()
#' traces <- read_ms_data("switching.mzML", polarity = 1)
#' positive <- paramounter(
#'   files,
#'   reader = function(file) read_ms_data(file, polarity = 1)
#' )
#' negative <- paramounter(
#'   files,
#'   reader = function(file) read_ms_data(file, polarity = 0)
#' )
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
