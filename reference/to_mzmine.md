# Translate the measurements into MZmine settings

`to_mzmine()` returns settings for the mass detection, chromatogram
builder, local minimum feature resolver and join aligner of MZmine 4.
Enter the values in MZmine by hand. Settings not in the table stay at
MZmine's defaults.

## Usage

``` r
to_mzmine(params, file = NULL)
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
| MZmine setting | value |
| noise level, minimum intensity for consecutive scans | smallest `noise` |
| minimum absolute height | smallest `height` |
| minimum consecutive scans | smallest `width_scans` |
| scan-to-scan m/z tolerance | 4 × `tolerance_quantile` of `ppm_apex`, with 0 Da |
| peak duration range | narrowest to widest `width_seconds` |
| minimum search range | half the median `width_seconds` |
| join aligner m/z tolerance | 2 × `tolerance_quantile` of `mass_shift`, with 0 ppm |
| join aligner retention time tolerance | 2 × `tolerance_quantile` of `rt_shift` |

Tolerances are rounded up to four decimals, and the lower duration bound
down. The join aligner tolerances need two or more files. [From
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
to_mzmine(params)
#>                                                        parameter    value
#> 1                                    Mass detection: noise level 298.0000
#> 2                Chromatogram builder: minimum consecutive scans   2.0000
#> 3  Chromatogram builder: minimum intensity for consecutive scans 298.0000
#> 4                  Chromatogram builder: minimum absolute height 464.0000
#> 5          Chromatogram builder: m/z tolerance scan-to-scan (Da)   0.0000
#> 6         Chromatogram builder: m/z tolerance scan-to-scan (ppm)  49.2866
#> 7  Local minimum feature resolver: minimum search range RT (min)   0.1821
#> 8        Local minimum feature resolver: peak duration min (min)   0.1108
#> 9        Local minimum feature resolver: peak duration max (min)   4.5602
#> 10                              Join aligner: m/z tolerance (Da)   0.0057
#> 11                             Join aligner: m/z tolerance (ppm)   0.0000
#> 12                  Join aligner: retention time tolerance (min)   0.2252
# }
```
