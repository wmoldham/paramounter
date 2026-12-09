# Translate universal parameters to MS-DIAL settings

Converts a
[universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
object into the MS-DIAL parameter values, following the Paramounter
method. The MS1 tolerance and mass slice width are the
`tolerance_quantile` (0.95) of the absolute mass tolerance, rounded up
to the nearest 0.01 Da. The minimum peak height is the rounded-down
minimum height, and the minimum peak width is the rounded-down minimum
width in scans.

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

  Optional path; when given, the table is also written there as CSV.

## Value

A data frame with columns `parameter` and `value`, the MS-DIAL settings
to enter.

## Details

When the instrument shifts are available, which needs two or more files,
the alignment MS1 tolerance is the `tolerance_quantile` of the mass
shift in Da and the alignment retention-time tolerance that of the
retention-time shift, in minutes (both `0.95` by default; see
[pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)),
each rounded up to four decimals. A shift is one feature's range across
the files, and that range is all the aligner needs: it matches each peak
within the tolerance either side of one of the feature's own peaks, so
the factor of two that
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)'s
grouping needs does not apply. A maximum would be set by a single
far-off feature. Four decimals keep the urine demo files' alignment mass
tolerance of 3.37 mDa as 0.0034 Da, where three would print 0.003 Da.

## Examples

``` r
if (FALSE) { # \dontrun{
params <- paramounter(files)
to_msdial(params, file = "msdial_parameters.csv")
} # }
```
