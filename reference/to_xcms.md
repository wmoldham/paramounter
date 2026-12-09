# Translate the measurements into xcms settings

`to_xcms()` returns the parameter objects for peak detection, merging of
split peaks, grouping and retention time alignment in xcms.

## Usage

``` r
to_xcms(params, data = NULL, samples = NULL, sample_groups = NULL)
```

## Arguments

- params:

  A
  [universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
  object from
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md).

- data:

  Optional aligned `XcmsExperiment`, after `findChromPeaks()` and
  `adjustRtime()`. If given, `group` is measured on its peaks.

- samples:

  Optional indices of at least 3 replicate injections, such as the
  pooled QCs. Alignment and the grouping measurement use them. Pass the
  same indices with and without `data`. Without `samples`, alignment
  uses every injection, and the grouping is measured on up to 30
  injections spread through `data`.

- sample_groups:

  The sample group of each injection to be processed. The default puts
  every injection in one group, in which xcms keeps a feature only if it
  is found in half of all injections. Without `data`, it is required
  when `samples` reaches past the measured files.

## Value

A list of four xcms parameter objects. `chrom_peaks` is a
`CentWaveParam` for `findChromPeaks()`, `merge` a
`MergeNeighboringPeaksParam` for `refineChromPeaks()`, `group` a
`PeakDensityParam` for `groupChromPeaks()`, and `retention` a
`PeakGroupsParam` for `adjustRtime()`.

## Details

|  |  |
|----|----|
| setting | value |
| `ppm` | `tolerance_quantile` of `ppm_step`, rounded up |
| `peakwidth` | `1 - tolerance_quantile` and `width_quantile` of `width_seconds`, with a lower bound of at least 12 MS1 scans |
| `noise` and the intensity of `prefilter` | smallest `noise` |
| the scan count of `prefilter` | smallest `width_scans` |
| `snthresh` | smallest `sn`, and at least 3 |
| `integrate` | `2` |
| `merge` | `expandRt = 4`, `minProp = 0.75` and the detection `ppm` |
| `retention` | `minFraction = 0.9`, `span = 0.4`, and `samples` as the subset |

Without `data`, the `binSize` and `bw` of `group` are the largest
`mass_shift` and `rt_shift` after `trim`. They describe the drift
between files before alignment and suit only the grouping that anchors
alignment. When the drift was not measured, as with one file, they fall
back to a `binSize` of 0.012 Da and a `bw` of 5 s, with a warning. With
an aligned `XcmsExperiment` as `data`, `to_xcms()` measures `group` on
its peaks for the final grouping.

[Processing a study with
xcms](https://wmoldham.github.io/paramounter/articles/xcms.html) gives
the workflow. [From measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html)
gives the evidence for each value.

## Examples

``` r
# \donttest{
files <- list.files(
  system.file("extdata", package = "paramounter"),
  pattern = "\\.mzXML$",
  full.names = TRUE
)
params <- paramounter(files[1:2])
to_xcms(params)$chrom_peaks
#> Object of class:  CentWaveParam 
#>  Parameters:
#>  - ppm: [1] 12
#>  - peakwidth: [1] 34.1 79.0
#>  - snthresh: [1] 3
#>  - prefilter: [1]   2 298
#>  - mzCenterFun: [1] "wMean"
#>  - integrate: [1] 2
#>  - mzdiff: [1] -0.01
#>  - fitgauss: [1] FALSE
#>  - noise: [1] 298
#>  - verboseColumns: [1] FALSE
#>  - roiList: list()
#>  - firstBaselineCheck: [1] TRUE
#>  - roiScales: numeric(0)
#>  - extendLengthMSW: [1] FALSE
#>  - verboseBetaColumns: [1] FALSE
# }

if (FALSE) { # \dontrun{
# `data` is an XcmsExperiment, `qc` the indices of its pooled QC injections,
# and `groups` the sample group of each injection
xp <- to_xcms(params, samples = qc, sample_groups = groups)
data <- xcms::findChromPeaks(data, xp$chrom_peaks)
data <- xcms::refineChromPeaks(data, xp$merge)
data <- xcms::groupChromPeaks(data, xp$group)
data <- xcms::adjustRtime(data, xp$retention)
xp <- to_xcms(params, data, samples = qc, sample_groups = groups)
data <- xcms::groupChromPeaks(data, xp$group)
} # }
```
