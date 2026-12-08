# Read one LC-MS data file

Reads a single mass-spectrometry data file and extracts the per-scan
peak data the analysis works from: for each scan at the requested MS
level, the m/z values and their intensities, together with the scan
retention times. Reading uses the Spectra package with its mzR backend,
so any format mzR supports (mzML, mzXML, CDF) can be read.

## Usage

``` r
read_ms_data(file, ms_level = 1L, polarity = NULL)
```

## Arguments

- file:

  Single path to an existing mass-spectrometry data file.

- ms_level:

  Single positive integer giving the MS level to extract (default `1`).

- polarity:

  The polarity to extract, in the coding Spectra and xcms use: `1` for
  positive, `0` for negative. `NULL`, the default, reads every scan, and
  is an error when the file holds both polarities at `ms_level`.

## Value

A named list with `mz` and `intensity` (each a list holding one numeric
vector per scan, parallel to one another) and `rtime` (a numeric vector
of scan retention times). All three have one entry per scan at the
requested MS level.

## Details

The analysis expects centroided spectra. Profile data can be read, but
centroid it first or the measurements will not mean anything.

A file acquired with polarity switching holds two runs interleaved scan
by scan, and must be measured one polarity at a time: read whole, every
ion is missing from every other scan, so no mass trace survives more
than one scan and nothing is measured. `polarity` selects one. Left at
`NULL` on such a file, reading stops with an error rather than return
the interleaved scans. To measure a polarity-switching run, pass a
reader to
[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
that selects one, and run it once per polarity.

## Examples

``` r
if (FALSE) { # \dontrun{
f <- system.file("microtofq/MM14.mzML", package = "msdata")
traces <- read_ms_data(f)
length(traces$rtime)

# one polarity of a polarity-switching file, then both through paramounter()
traces <- read_ms_data("switching.mzML", polarity = 1)
positive <- paramounter(
  files,
  reader = function(file) read_ms_data(file, polarity = 1)
)
negative <- paramounter(
  files,
  reader = function(file) read_ms_data(file, polarity = 0)
)
} # }
```
