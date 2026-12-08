# Check how far each point estimate sits from its distribution

Every processing parameter is drawn from one end of a measured
distribution. When that distribution is tight the estimate sits close to
the bulk and the parameter is representative. When it has a heavy tail
the estimate is set by the worst-measured zones in the file rather than
by what the instrument can do, and the resulting parameter can be far
too permissive.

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
`kind` (`"tolerance"` or `"threshold"`), `estimate` (the value the
translators will use), `median` (of the measured distribution), and
`ratio` (for `mz_diff`, of the estimate before rounding). Quantities
with no measurements are omitted.

## Details

This reports the gap, so you can see it before spending an hour in a
peak picker. `ratio` is how many times further from the median the
estimate sits: `estimate / median` for parameters taken from the upper
end, `median / estimate` for the lower end. A ratio near 1 means the
estimate is typical of the data. A large ratio means it is not.

The `ppm` row reads `ppm_step`, each zone's largest step from its
running mean m/z, because that is what the estimate is drawn from; its
`median` is the step's, not the 2 SD's.

`mz_diff` is the one exception. Its estimate is rounded up to 0.01 Da
for MS-DIAL, and on an Orbitrap that rounding alone puts it 10-34 times
above the median, whatever the data. So its ratio is computed from the
value before rounding, the `tolerance_quantile`, while `estimate` still
shows the rounded value MS-DIAL receives. Lowering `tolerance_quantile`
lowers that ratio but rarely the rounded estimate.

Read the `kind` column before acting on a large ratio, because the two
kinds fail differently:

- A **tolerance** governs how a peak is built. A loose one is not
  recoverable later — it widens features and splits peaks that should
  have merged. On a high-dynamic-range Orbitrap dataset a `ppm` of 46
  against a median of 2 found twice the chromatographic peaks and
  produced *fewer* features than a `ppm` of 10. Lower
  [pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)'s
  `tolerance_quantile` (`width_quantile` for the peak width) when you
  see this.

- A **threshold** governs how many candidates pass. A loose one only
  adds candidates, and downstream filtering removes what does not
  reproduce. A large ratio here is the method working as intended, and
  tightening it has been measured to destroy real features. Leave these
  alone unless you have evidence from your own data.

## Examples

``` r
if (FALSE) { # \dontrun{
params <- paramounter(files)
check_estimates(params)
} # }
```
