# Distributions measured by paramounter()

[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
returns a `universal_parameters` object. It holds one distribution for
each measured quantity, the files measured, and the
[pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)
used. Pass it to
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md),
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md),
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md),
[`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
or [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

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

  A named list with one numeric vector for each quantity in the table.

- files:

  Paths of the files measured.

- config:

  The
  [pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  used.

## Value

A `universal_parameters` object.

## Details

|  |  |
|----|----|
| quantity | description |
| `ppm`, `mz_diff` | twice the standard deviation of a zone's masses, in ppm and in Da |
| `ppm_step` | the largest step of a zone's masses from their running mean, in ppm |
| `ppm_apex`, `mz_apex` | the largest distance of a zone's masses from its apex mass, in ppm and in Da |
| `mz_range` | the full m/z span of a zone's masses, in Da |
| `noise` | the noise cutoff of each bin |
| `width_seconds` | the base width of a zone, in seconds |
| `width_scans` | the number of scans a zone's mass trace spans |
| `sn` | the signal-to-noise ratio of a zone |
| `height` | the apex intensity of a zone |
| `mass_shift`, `rt_shift` | the range of an ion's apex m/z, in Da, and of its apex retention time, in seconds, across files |
| `scan_interval` | the mean MS1 scan interval of each file, in seconds |

A quantity that was not measured is an empty vector. `mass_shift` and
`rt_shift` need two or more files. The `summary` property gives the
count, minimum, maximum, mean and median of each distribution.

## Examples

``` r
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
