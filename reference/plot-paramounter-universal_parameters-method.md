# Plot the measured distributions

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a
histogram of each measured distribution. A dashed line marks each value
a setting is read from.

## Arguments

- x:

  A
  [universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
  object.

- y:

  Unused. The [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  generic requires it.

- ...:

  Unused.

## Value

`x`, invisibly.

## Details

|  |  |
|----|----|
| quantity | marked at |
| the thresholds `noise`, `width_scans`, `sn` and `height` | the minimum |
| the mass tolerances `ppm_step`, `ppm_apex`, `mz_apex` and `mz_range` | `tolerance_quantile` |
| `width_seconds` | `1 - tolerance_quantile` and `width_quantile` |
| `mass_shift`, `rt_shift` | `tolerance_quantile`, and the maximum after `trim` |
| `scan_interval` | the median |

`ppm` and `mz_diff` are not drawn, because no software setting is read
from them.

## Examples

``` r
# \donttest{
files <- list.files(
  system.file("extdata", package = "paramounter"),
  pattern = "\\.mzXML$",
  full.names = TRUE
)
params <- paramounter(files[1:2])
plot(params)

# }
```
