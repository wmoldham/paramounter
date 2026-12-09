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
running mean m/z, because the `ppm` estimate is drawn from `ppm_step`;
its `median` is the step's, not the 2 SD's.

`mz_diff` is the one exception. Its estimate is rounded up to 0.01 Da
for MS-DIAL, and that rounding alone puts it far above the median. On
the urine demo files 0.01 Da is 6.8 times the median of 1.47 mDa, and on
an Orbitrap, whose masses scatter less, the rounding puts it further
above. Its ratio is therefore computed from the value before rounding,
the `tolerance_quantile`, while `estimate` still shows the rounded value
MS-DIAL receives. Lowering `tolerance_quantile` lowers that ratio but
rarely the rounded estimate.

Read the `kind` column before acting on a large ratio, because the two
kinds fail differently.

- A **tolerance** governs how a peak is built. A loose tolerance cannot
  be corrected later, because it widens features and splits peaks that
  should have merged. On Orbitrap lipidomics data a `ppm` far above the
  median found more chromatographic peaks and produced *fewer* features
  than a tighter `ppm`. When a tolerance shows a large ratio, lower
  [pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)'s
  `tolerance_quantile` (`width_quantile` for the peak width).

- A **threshold** governs how many candidates pass. A loose threshold
  only adds candidates, and downstream filtering removes what does not
  reproduce. A large ratio for a threshold is the method working as
  intended, and tightening a threshold lost real features when we
  measured it. Leave the thresholds alone unless you have evidence from
  your own data.

## Examples

``` r
if (FALSE) { # \dontrun{
params <- paramounter(files)
check_estimates(params)
} # }
```
