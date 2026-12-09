# paramounter

Software for untargeted LC-MS, such as xcms, MS-DIAL, and MZmine, needs
settings at every stage of processing. Peak detection needs a mass
tolerance, an expected peak width, a noise level, and a signal-to-noise
threshold. Retention time alignment and the grouping of peaks into
features need tolerances for how far the m/z and retention time of one
ion vary between injections. The features a study reports depend heavily
on these settings, and the default values rarely suit a particular
instrument and chromatographic method.

paramounter measures these settings from the data files of a study. It
follows individual chromatographic peaks through the centroided data,
records the mass precision, width, and intensity of each peak and how
far each ion drifts between injections, and converts the pooled
measurements into settings for xcms, MS-DIAL, and MZmine. For xcms, it
also measures the tolerances for grouping on the aligned peaks, because
the retention time spread that remains after alignment cannot be
measured from the raw files. The measurement takes about 4 seconds for
each of the urine files included with the package.

paramounter is an R implementation of the Paramounter method of [Guo and
Huan (2022)](https://doi.org/10.1021/acs.analchem.1c04758). Jian Guo and
Tao Huan wrote the [original
code](https://github.com/HuanLab/Paramounter), which HuanLab released
under the MIT license. The urine data files included with this package
come from that repository, so the package carries HuanLab’s copyright
notice in `inst/COPYRIGHTS`. We have since refined the method on
lipidomics and HILIC data from Orbitrap instruments and on Q-TOF data,
as described in [Improvements on the published
method](https://wmoldham.github.io/paramounter/articles/improvements.html).

## Installation

``` r

# install.packages("pak")
pak::pak("wmoldham/paramounter")
```

paramounter reads centroided mzML, mzXML, and netCDF files.

## Usage

The package includes five urine data files. These files are technical
replicates acquired by reversed-phase chromatography with positive-mode
electrospray on a Bruker maXis impact Q-TOF, with 633 MS1 scans in each
file.

``` r

library(paramounter)

files <- list.files(
  system.file("extdata", package = "paramounter"),
  pattern = "\\.mzXML$",
  full.names = TRUE
)

params <- paramounter(files)
to_xcms(params)$chrom_peaks
#> Object of class:  CentWaveParam 
#>  Parameters:
#>  - ppm: [1] 13
#>  - peakwidth: [1] 33.9 78.0
#>  - snthresh: [1] 3.003043
#>  - prefilter: [1]   2 298
#>  - mzCenterFun: [1] "wMean"
#>  - integrate: [1] 2
#>  - mzdiff: [1] -0.01
#>  - fitgauss: [1] FALSE
#>  - noise: [1] 298
#>  - verboseColumns: [1] FALSE
#>  - roiList: list()
#>  - firstBaselineCheck: [1] TRUE
#>  - roiScales: numeric(0)
#>  - extendLengthMSW: [1] FALSE
#>  - verboseBetaColumns: [1] FALSE
```

[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
returns one parameter object for each step of an xcms workflow. From the
measurements alone, it supplies the settings for peak detection, for
merging peaks that centWave splits, and for retention time alignment.
Given the aligned `XcmsExperiment` as well, it measures the tolerances
for the final grouping of peaks into features on the aligned peaks
themselves. In the code below, `data` is an `XcmsExperiment` holding
every injection of the study, `qc` holds the indices of the pooled QC
injections, and `groups` holds the sample group of each injection.

``` r

xp <- to_xcms(params, samples = qc, sample_groups = groups)

data <- xcms::findChromPeaks(data, xp$chrom_peaks)
data <- xcms::refineChromPeaks(data, xp$merge)  # merge split peaks
data <- xcms::groupChromPeaks(data, xp$group)   # anchors for alignment
data <- xcms::adjustRtime(data, xp$retention)

xp <- to_xcms(params, data, samples = qc, sample_groups = groups)
data <- xcms::groupChromPeaks(data, xp$group)   # final grouping
```

[Processing a study with
xcms](https://wmoldham.github.io/paramounter/articles/xcms.html)
explains each of these steps.
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
and
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
return tables of parameter values, which the user enters into MS-DIAL
and MZmine. A file acquired with polarity switching is measured one
polarity at a time, with
`paramounter(files, reader = function(f) read_ms_data(f, polarity = 1))`
for positive mode and `polarity = 0` for negative mode.

## How it works

We measure each parameter on individual chromatographic peaks, which we
find without running a peak picker. We divide the m/z axis into bins
0.05 Da wide and set a noise cutoff for each bin from the distribution
of its own intensities. Each run of scans above the noise cutoff is a
candidate peak. From the apex of each candidate, we follow the ion’s
mass trace outward scan by scan and record the spread of its masses, its
width at the base, its height, and its signal-to-noise ratio. We pool
these measurements across files, discard candidates whose masses scatter
too widely to come from one ion, and match ions across files to measure
how far the instrument drifts between injections. [The method step by
step](https://wmoldham.github.io/paramounter/articles/method.html)
illustrates each step with a figure from the urine data.

## From measurements to settings

[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md),
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md),
and
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
reduce each distribution to one value. Which end of the distribution
supplies the value depends on the role of the parameter.

A tolerance, such as the mass tolerance or the peak width, determines
how a peak or a feature is built. A tolerance set too wide merges
distinct ions or adjacent peaks, and later filtering cannot separate
them again. We therefore take each tolerance from a high percentile of
its distribution rather than from the maximum, so that a small tail of
poorly measured zones does not widen the tolerance for every peak.

A threshold, such as the noise level or the signal-to-noise ratio,
determines how many candidate peaks pass. A permissive threshold admits
extra candidates, which quality control and blank filtering later
remove, whereas a strict threshold discards real features. We therefore
take each threshold from the minimum of its distribution.

| xcms parameter | measurement | value taken |
|----|----|----|
| `ppm` | largest step from the running mean | 95th percentile |
| `peakwidth` | base width | 5th and 90th percentiles; the lower bound is at least 12 MS1 scans |
| `noise` and the intensity of `prefilter` | noise cutoff | minimum |
| the scan count of `prefilter` | width in scans | minimum |
| `snthresh` | signal-to-noise ratio | minimum, and at least 3 |
| `binSize` and `bw` for the anchor grouping | mass and retention time shifts | maximum after the top 3% is discarded |
| `binSize` or `ppm`, and `bw`, for the final grouping | m/z range and retention time standard deviation of each feature after alignment | twice the 95th percentile of the m/z range; 6 times the median standard deviation |

MS-DIAL and MZmine compare a peak’s masses with its apex mass rather
than with a running mean, so
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
and
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
draw their mass tolerances from each peak’s largest distance from its
apex mass and from its full m/z span. Several of their settings are
multiples of the measured value, calibrated in each program. On the
urine files, MS-DIAL’s settings found 41% more features repeating within
30% RSD than the previous version’s, and MZmine’s 38% more.

`check_estimates(params)` reports, for each parameter, the estimate
divided by the median of its distribution, or the median divided by the
estimate for a threshold. A large ratio is expected for a threshold. For
a tolerance, a large ratio means that a tail of poorly measured zones
sets the value, and lowering `tolerance_quantile` in
[`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
narrows that tolerance. [From measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html)
gives the evidence for each of these choices.

## Further reading

- [The method step by
  step](https://wmoldham.github.io/paramounter/articles/method.html):
  each rule of the measurement, illustrated with the urine data.
- [From measurements to
  settings](https://wmoldham.github.io/paramounter/articles/parameters.html):
  how each distribution becomes a software parameter, and the evidence
  for each choice.
- [Processing a study with
  xcms](https://wmoldham.github.io/paramounter/articles/xcms.html): the
  complete xcms workflow, including merging of split peaks, alignment,
  and grouping measured after alignment.
- [Improvements on the published
  method](https://wmoldham.github.io/paramounter/articles/improvements.html):
  each change from Guo and Huan (2022), with the evidence for it.

## Citation

Please cite the original method.

> Guo J, Huan T. Mechanistic Understanding of the Discrepancies between
> Common Peak Picking Algorithms in Liquid Chromatography–Mass
> Spectrometry-Based Metabolomics. *Analytical Chemistry* 2022, 94(13),
> 4260–4268.
