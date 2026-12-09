# Translate the measurements into MS-DIAL settings

`to_msdial()` returns settings for the data collection, peak detection
and alignment of MS-DIAL 5. Enter the values in MS-DIAL by hand.

## Usage

``` r
to_msdial(params, file = NULL)
```

## Arguments

- params:

  A
  [universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
  object from
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md).

- file:

  Optional path. If given, the table is also written there as CSV.

## Value

A data frame with columns `parameter` and `value`.

## Details

|  |  |
|----|----|
| MS-DIAL setting | value |
| MS1 tolerance | `tolerance_quantile` of `mz_apex` |
| mass slice width | `tolerance_quantile` of `mz_range`, rounded up to 0.01 Da |
| minimum peak height | smallest `noise` |
| minimum peak width | smallest `width_scans` |
| alignment MS1 tolerance | 3 × `tolerance_quantile` of `mass_shift` |
| alignment retention time tolerance | 3 × `tolerance_quantile` of `rt_shift` |

The tolerances other than the slice width are rounded up to four
decimals. The alignment tolerances need two or more files. MS-DIAL cuts
every peak at 20 scans on either side of its apex, so `to_msdial()`
warns when the upper `peakwidth` bound spans more than 41 scans. [From
measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html#ms-dial-and-mzmine)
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
to_msdial(params)
#>                                    parameter    value
#> 1          mass accuracy: MS1 tolerance (Da)   0.0076
#> 2        peak detection: minimum peak height 298.0000
#> 3      peak detection: mass slice width (Da)   0.0100
#> 4 peak detection: minimum peak width (scans)   2.0000
#> 5              alignment: MS1 tolerance (Da)   0.0085
#> 6  alignment: retention time tolerance (min)   0.3378
# }
```
