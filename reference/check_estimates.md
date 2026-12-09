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
settings are drawn from), `median` (of the measured distribution), and
`ratio`. Quantities with no measurements are omitted.

## Details

This reports the gap, so you can see it before spending an hour in a
peak picker. `ratio` is how many times further from the median the
estimate sits: `estimate / median` for parameters taken from the upper
end, `median / estimate` for the lower end. A ratio near 1 means the
estimate is typical of the data. A large ratio means it is not.

The `ppm` row reads `ppm_step`, each zone's largest step from its
running mean m/z, because the `ppm` estimate is drawn from `ppm_step`;
its `median` is the step's, not the 2 SD's.

MZmine's and MS-DIAL's mass tolerances are drawn from `ppm_apex`,
`mz_apex` and `mz_range`, and their alignment tolerances from
`mass_shift` and `rt_shift`. Each row reports the quantile the setting
starts from. The two translators round some of these and widen others by
a factor calibrated in each program, which their help pages give.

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
