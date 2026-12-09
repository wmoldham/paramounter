# Compare each estimate with the median of its distribution

`check_estimates()` shows how far each setting lies from the bulk of the
measurements it is read from.

## Usage

``` r
check_estimates(params)
```

## Arguments

- params:

  A
  [universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
  object from
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md).

## Value

A data frame with one row per measured quantity and columns `quantity`,
`kind` (`"tolerance"` or `"threshold"`), `estimate`, `median` and
`ratio`.

## Details

`ratio` is the estimate divided by the median for a tolerance, and the
median divided by the estimate for a threshold. A large ratio is
expected for a threshold. A large ratio for a tolerance means that a
tail of poorly measured zones sets it, and lowering `tolerance_quantile`
in
[`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
narrows it.

The `ppm` row compares the estimate with the median of `ppm_step`, the
distribution it is read from. The rows for `ppm_apex`, `mz_apex`,
`mz_range`, `mass_shift` and `rt_shift` report the value before the
factors and rounding of MS-DIAL and MZmine. [From measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html#checking-the-estimates)
explains the two kinds.

## Examples

``` r
# \donttest{
files <- list.files(
  system.file("extdata", package = "paramounter"),
  pattern = "\\.mzXML$",
  full.names = TRUE
)
params <- paramounter(files[1:2])
check_estimates(params)
#>         quantity      kind     estimate       median    ratio
#> 10        height threshold 4.640000e+02 2.182000e+03 4.702586
#> 11            sn threshold 3.000000e+00 1.199909e+01 3.999695
#> 8          noise threshold 2.980000e+02 4.660000e+02 1.563758
#> 9    width_scans threshold 2.000000e+00 3.000000e+00 1.500000
#> 7       rt_shift tolerance 6.754300e+00 1.258000e+00 5.369078
#> 6     mass_shift tolerance 2.814901e-03 5.277889e-04 5.333385
#> 4       mz_range tolerance 9.589720e-03 2.136730e-03 4.488036
#> 3        mz_apex tolerance 7.525387e-03 1.719377e-03 4.376810
#> 5  width_seconds tolerance 7.900000e+01 2.184666e+01 3.616114
#> 2       ppm_apex tolerance 1.232164e+01 5.025522e+00 2.451812
#> 1            ppm tolerance 1.200000e+01 5.031107e+00 2.385161
# }
```
