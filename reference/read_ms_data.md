# Read one LC-MS data file

`read_ms_data()` reads the centroids of every scan at one MS level,
using Spectra with the mzR backend.
[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
calls it for each file.

## Usage

``` r
read_ms_data(file, ms_level = 1L, polarity = NULL)
```

## Arguments

- file:

  Path to an mzML, mzXML or netCDF file.

- ms_level:

  The MS level to read.

- polarity:

  `1` for positive scans, `0` for negative scans, or `NULL` for every
  scan.

## Value

A list with one entry per scan in each of three elements. `mz` and
`intensity` are lists of numeric vectors, and `rtime` is a numeric
vector of retention times in seconds.

## Details

The data must be centroided. A file acquired with polarity switching
must be read one polarity at a time, and reading it whole is an error.

## Examples

``` r
# \donttest{
file <- system.file("extdata", "UrineOriginal1.mzXML", package = "paramounter")
scans <- read_ms_data(file)
length(scans$rtime)
#> [1] 633
# }
```
