# Plot the universal-parameter distributions

Draws a diagnostic panel of histograms, one per measured quantity, each
marked at the value its software parameter is drawn from:

## Arguments

- x:

  A
  [universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
  object.

- y:

  Ignored, and present only because the `plot` generic it specialises
  takes it. The panel is drawn entirely from `x`.

- ...:

  Ignored.

## Value

`x`, invisibly.

## Details

- the minimum, for the thresholds (`noise`, `width_scans`, `sn`,
  `height`);

- [pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)'s
  `tolerance_quantile` (`q95` by default), for the tolerances
  `ppm_step`, `ppm_apex`, `mz_apex` and `mz_range`, and its
  `width_quantile` (`q90`) for the upper bound of `width_seconds`;

- the maximum after dropping the top `1 - trim` (`q97`), for the
  instrument shifts (`mass_shift`, `rt_shift`), which sets
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)'s
  anchor grouping, and also their `tolerance_quantile`, which
  [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  widen into their alignment tolerances.

The `ppm` estimate is drawn from `ppm_step`, each zone's largest step
from its running mean m/z, so the panel shows `ppm_step` in place of
`ppm`, the zones' 2 SD, which sets only the ppm cutoff. No setting reads
`mz_diff`, the same 2 SD in Da, so `mz_apex` takes its panel.

Peak width in seconds sets both `peakwidth` bounds, so it is also marked
at its lower end, at `1 - tolerance_quantile` (`q5` by default). The MS1
scan interval is marked at its median, the value
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)'s
floor on the lower bound is drawn from. Quantities with no measurements,
such as the instrument shifts when only one file was analysed, are
omitted. The parameters themselves are derived from the marked values,
rounded; the exact per-software values come from
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md),
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md),
and
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md).

## Examples

``` r
if (FALSE) { # \dontrun{
params <- paramounter(files)
plot(params)
} # }
```
