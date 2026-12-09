# Settings for a paramounter measurement

`pm_config()` holds every setting of the measurement. Pass it to
[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
as `config`. Most defaults are those of the published method.

## Usage

``` r
pm_config(
  bin_width = 0.05,
  smooth_half_window = 0L,
  noise_block_size = 10L,
  noise_sd_factor = 3,
  mass_sd_range = 2,
  ppm_cutoff = NULL,
  ppm_quantile = 0.95,
  min_masses = 2L,
  max_masses = 199L,
  isolation_gap = 300,
  match_mz_tol = 0.015,
  match_rt_tol = 30,
  trim = 0.97,
  tolerance_quantile = 0.95,
  tolerance_isolated = TRUE,
  tolerance_min_scans = 5L,
  width_noise_margin = 3,
  width_quantile = 0.9
)
```

## Arguments

- bin_width:

  Width of the m/z bins, in Da.

- smooth_half_window:

  Half-window, in scans, of the weighted moving average applied to each
  chromatogram. `0` turns smoothing off.

- noise_block_size:

  Number of intensities in each block of the noise search.

- noise_sd_factor:

  Number of standard deviations above the mean at which an intensity
  ends the noise.

- mass_sd_range:

  Number of standard deviations in each zone's mass spread, `ppm` and
  `mz_diff`.

- ppm_cutoff:

  Zones whose `ppm` reaches this value are discarded. `NULL` derives the
  cutoff from the data.

- ppm_quantile:

  Quantile of the pooled `ppm` values that sets the cutoff when
  `ppm_cutoff` is `NULL`.

- min_masses, max_masses:

  Fewest and most masses a zone's mass trace may hold. Zones outside
  these bounds are discarded.

- isolation_gap:

  Seconds that must separate a zone's apex from every other apex in its
  bin for the zone to count as isolated. Base widths longer than this
  are discarded.

- match_mz_tol, match_rt_tol:

  Half-widths of the window, in Da and in seconds, for matching zones
  across files.

- trim:

  Fraction of a distribution kept before a value is read from it. It
  applies to the `ppm` values behind the ppm cutoff, to the threshold
  distributions, and to the drift behind the anchor grouping of
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md).

- tolerance_quantile:

  Quantile at which a tolerance is read. The lower `peakwidth` bound is
  read at `1 - tolerance_quantile`, and the upper bound at
  `width_quantile`. Lower it when
  [`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
  shows a tolerance far above its median.

- tolerance_isolated:

  If `TRUE`, the mass tolerances are measured only on isolated zones.

- tolerance_min_scans:

  Fewest scans a zone must span to enter the mass tolerances, the base
  widths, and the drift between files.

- width_noise_margin:

  A base width is measured only where 5% of the apex intensity is at
  least this many times the noise cutoff of the bin.

- width_quantile:

  Quantile of the base widths at which the upper `peakwidth` bound is
  read.

## Value

A `pm_config` object.

## Details

[The method step by
step](https://wmoldham.github.io/paramounter/articles/method.html)
describes the step each setting controls. [From measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html)
gives the evidence for the settings that choose where each parameter is
drawn from.

## Examples

``` r
pm_config()
#> <pm_config>
#>   bin_width            0.05
#>   smooth_half_window   0
#>   noise_block_size     10
#>   noise_sd_factor      3
#>   mass_sd_range        2
#>   ppm_cutoff           auto
#>   ppm_quantile         0.95
#>   min_masses           2
#>   max_masses           199
#>   isolation_gap        300
#>   match_mz_tol         0.015
#>   match_rt_tol         30
#>   trim                 0.97
#>   tolerance_quantile   0.95
#>   tolerance_isolated   TRUE
#>   tolerance_min_scans  5
#>   width_noise_margin   3
#>   width_quantile       0.9
pm_config(ppm_cutoff = 20)
#> <pm_config>
#>   bin_width            0.05
#>   smooth_half_window   0
#>   noise_block_size     10
#>   noise_sd_factor      3
#>   mass_sd_range        2
#>   ppm_cutoff           20
#>   ppm_quantile         0.95
#>   min_masses           2
#>   max_masses           199
#>   isolation_gap        300
#>   match_mz_tol         0.015
#>   match_rt_tol         30
#>   trim                 0.97
#>   tolerance_quantile   0.95
#>   tolerance_isolated   TRUE
#>   tolerance_min_scans  5
#>   width_noise_margin   3
#>   width_quantile       0.9
pm_config(tolerance_isolated = FALSE, tolerance_min_scans = 1)
#> <pm_config>
#>   bin_width            0.05
#>   smooth_half_window   0
#>   noise_block_size     10
#>   noise_sd_factor      3
#>   mass_sd_range        2
#>   ppm_cutoff           auto
#>   ppm_quantile         0.95
#>   min_masses           2
#>   max_masses           199
#>   isolation_gap        300
#>   match_mz_tol         0.015
#>   match_rt_tol         30
#>   trim                 0.97
#>   tolerance_quantile   0.95
#>   tolerance_isolated   FALSE
#>   tolerance_min_scans  1
#>   width_noise_margin   3
#>   width_quantile       0.9
```
