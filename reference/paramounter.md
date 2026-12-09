# Measure LC-MS parameters from data files

`paramounter()` reads each centroided data file, measures its
chromatographic peaks, and pools the measurements across files. With two
or more files, it also measures how far the m/z and retention time of
each ion drift between files.

## Usage

``` r
paramounter(files, config = pm_config(), reader = read_ms_data)
```

## Arguments

- files:

  Paths to centroided mzML, mzXML or netCDF files.

- config:

  A
  [pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  object with the measurement settings.

- reader:

  A function that reads one file. It takes a path and returns a list
  like the one
  [`read_ms_data()`](https://wmoldham.github.io/paramounter/reference/read_ms_data.md)
  returns. For one polarity of a polarity-switching file, use
  `function(f) read_ms_data(f, polarity = 1)`.

## Value

A
[universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
object.

## Details

Pass the result to
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md),
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
or
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
to get settings. [The method step by
step](https://wmoldham.github.io/paramounter/articles/method.html)
describes each measurement.

## Examples

``` r
# \donttest{
files <- list.files(
  system.file("extdata", package = "paramounter"),
  pattern = "\\.mzXML$",
  full.names = TRUE
)
params <- paramounter(files[1:2])
params
#> <universal_parameters>
#>   files: 2
#>   parameters (from trimmed distributions):
#>       quantity     n        min        max       mean     median
#>            ppm   255 6.7475e-01 1.4861e+01 5.3519e+00 4.7116e+00
#>       ppm_step   255 9.0614e-01 1.9758e+01 5.7059e+00 5.0311e+00
#>        mz_diff   255 9.7882e-05 1.2868e-02 2.1978e-03 1.5472e-03
#>       ppm_apex   255 5.4087e-01 2.0088e+01 6.0171e+00 5.0255e+00
#>        mz_apex   255 7.8462e-05 1.4132e-02 2.4374e-03 1.7194e-03
#>       mz_range   255 1.3145e-04 2.1827e-02 3.1606e-03 2.1367e-03
#>          noise 27779 2.9800e+02 3.3460e+03 6.3398e+02 4.6600e+02
#>  width_seconds   169 6.6485e+00 2.7361e+02 3.7084e+01 2.1847e+01
#>    width_scans 12503 2.0000e+00 2.6000e+01 4.2977e+00 3.0000e+00
#>             sn 12503 2.9469e+00 5.9050e+04 9.2950e+01 1.1999e+01
#>         height 12503 4.6400e+02 1.2035e+06 8.2215e+03 2.1820e+03
#>     mass_shift    47 1.5193e-05 5.4426e-03 1.0161e-03 5.2779e-04
#>       rt_shift    47 6.5000e-02 1.0001e+01 2.0114e+00 1.2580e+00
#>  scan_interval     2 2.8350e+00 2.8471e+00 2.8410e+00 2.8410e+00
# }
```
