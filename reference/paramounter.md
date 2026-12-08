# Measure universal LC-MS parameters from data files

Runs the complete Paramounter analysis over a set of centroided
mass-spectrometry data files.

## Usage

``` r
paramounter(files, config = pm_config(), reader = read_ms_data)
```

## Arguments

- files:

  Character vector of paths to the data files to analyse (mzML, mzXML,
  or CDF). At least two files are needed to estimate instrument shifts;
  with a single file the shift distributions are empty.

- config:

  A
  [pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  giving the analysis settings (default
  [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)).

- reader:

  Function used to read one file into per-scan traces, called as
  `reader(file)` and returning a list with `mz`, `intensity`, and
  `rtime`. Defaults to
  [`read_ms_data()`](https://wmoldham.github.io/paramounter/reference/read_ms_data.md);
  override it to read a format the default reader does not handle, or to
  supply pre-processed data. For one polarity of a polarity-switching
  run, pass `function(file) read_ms_data(file, polarity = 1)` (or `0`
  for negative).

## Value

A
[universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
object holding the measured parameter distributions, their summary, and
the files and configuration used.

## Details

Each file is read and measured in turn. Its peaks are binned, and every
mass bin's noise, zones of interest, mass tolerance, peak width,
signal-to-noise, and height are determined. The per-file results are
then pooled and trimmed into a single
[universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
object. Given two or more files, the estimated instrument mass and
retention-time shifts are included too.

Translate that object to software-specific settings with
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md),
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md),
or
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md).

## Examples

``` r
if (FALSE) { # \dontrun{
files <- list.files("demo_data", pattern = "\\.mzXML$", full.names = TRUE)
params <- paramounter(files)
params@summary
} # }
```
