# Universal LC-MS parameters measured from the data

The result of a Paramounter analysis: the software-agnostic parameter
distributions measured across the input files, together with the
settings and the files they came from. Software-specific parameter sets
(for xcms, MS-DIAL, and MZmine) are produced from this object by the
translation functions, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws its
distributions. Normally created by the analysis rather than by hand.

## Usage

``` r
universal_parameters(
  distributions = empty_distributions(),
  files = character(0),
  config = pm_config()
)
```

## Arguments

- distributions:

  Named list holding one finite numeric vector per universal quantity.
  Must contain exactly `ppm` and `mz_diff` (relative mass tolerance in
  ppm and absolute in Da, each zone's 2 SD), `ppm_step` (each zone's
  largest step from its running mean m/z, in ppm, which sets the `ppm`
  estimate), `ppm_apex` and `mz_apex` (each zone's largest distance from
  its apex mass, in ppm and Da) and `mz_range` (its full m/z span, Da),
  which MS-DIAL's and mzmine's mass tolerances test, `noise`,
  `width_seconds` and `width_scans` (peak width in seconds and in
  scans), `sn`, `height`, `mass_shift` (Da), `rt_shift` (seconds), and
  `scan_interval` (each file's mean MS1 scan interval in seconds, which
  floors
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)'s
  lower `peakwidth` bound). A quantity with no measurements, such as the
  shifts when only one file was analysed, is an empty vector.

- files:

  Character vector of the files the parameters were measured from.

- config:

  The
  [pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  used for the analysis.

## Value

A `universal_parameters` object. Its `summary` property is a data frame
with columns `quantity`, `n`, `min`, `max`, `mean`, and `median`.

## Details

The `summary` property is computed on access from `distributions`, so it
always reflects them: one row per quantity giving the count and the
minimum, maximum, mean, and median. The translation layer reads
whichever statistic a given software parameter requires.

## Examples

``` r
# normally produced by the analysis; an empty instance shows the structure
universal_parameters()@summary
#>         quantity n min max mean median
#> 1            ppm 0  NA  NA   NA     NA
#> 2       ppm_step 0  NA  NA   NA     NA
#> 3        mz_diff 0  NA  NA   NA     NA
#> 4       ppm_apex 0  NA  NA   NA     NA
#> 5        mz_apex 0  NA  NA   NA     NA
#> 6       mz_range 0  NA  NA   NA     NA
#> 7          noise 0  NA  NA   NA     NA
#> 8  width_seconds 0  NA  NA   NA     NA
#> 9    width_scans 0  NA  NA   NA     NA
#> 10            sn 0  NA  NA   NA     NA
#> 11        height 0  NA  NA   NA     NA
#> 12    mass_shift 0  NA  NA   NA     NA
#> 13      rt_shift 0  NA  NA   NA     NA
#> 14 scan_interval 0  NA  NA   NA     NA
```
