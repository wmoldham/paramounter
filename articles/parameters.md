# From measurements to settings

[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
returns a distribution of measurements for each quantity.
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md),
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md),
and
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
reduce each distribution to one value, the setting each program needs.
This article describes how each value is chosen and the evidence for
each choice. The evidence comes from the urine files included with the
package (five technical replicates of urine on a Bruker maXis impact
Q-TOF in reversed-phase positive mode, 2.8 seconds per MS1 scan) and
from unpublished reversed-phase lipidomics and HILIC data acquired on
Orbitrap instruments.

## Tolerances and thresholds

The parameters of LC-MS processing software fall into two kinds, which
fail in different ways when set badly, and we draw each kind from a
different end of its distribution.

A tolerance, such as `ppm` or the upper `peakwidth` bound, determines
how a peak is built. A tolerance set too wide degrades the peaks
themselves, and downstream filtering cannot repair them. On Orbitrap
lipidomics data, centWave with a wider `ppm` found more chromatographic
peaks but fewer features, and the m/z span of each feature widened, with
no change in the relative standard deviation of the pooled QC samples.
We therefore draw each tolerance from a quantile of its distribution
rather than from its maximum, so that a small tail of poorly measured
zones does not widen the tolerance for every peak. The mass tolerance is
drawn at `tolerance_quantile` (0.95 by default), and the upper
`peakwidth` bound at `width_quantile` (0.9 by default).

A threshold, such as `noise`, `snthresh`, the minimum peak height, or
the scan count of `prefilter`, determines how many candidate peaks pass.
A permissive threshold admits extra candidates, and quality control and
blank filtering later remove those that do not reproduce. A strict
threshold discards real features. On the same data, raising `snthresh`
above its measured value sharply reduced the number of features that
repeated within 30% relative standard deviation across the pooled QC
samples. We therefore draw each threshold from the minimum of its
distribution. Guo and Huan made the same choice in the published method,
which favors finding every true feature over excluding false ones and
leaves the user to raise a threshold by hand.

## The conversion tables

Tolerances are drawn from the upper end of their distributions. The
lower `peakwidth` bound, which acts as a threshold, is drawn from the
lower end ([The bounds of the peak
width](#the-bounds-of-the-peak-width)).

| measurement | xcms parameter | value taken |
|----|----|----|
| `ppm_step` | `ppm` | `tolerance_quantile` |
| `width_seconds` | `peakwidth` | `1 - tolerance_quantile` for the lower bound, `width_quantile` for the upper bound |
| `scan_interval` | the floor of the lower `peakwidth` bound | 12 times the median |
| `mass_shift` | `binSize` for the anchor grouping | the largest value after the top 3% is discarded |
| `rt_shift` | `bw` for the anchor grouping | the largest value after the top 3% is discarded |

Thresholds are drawn from the minimum.

| measurement   | parameter                                     |
|---------------|-----------------------------------------------|
| `noise`       | xcms `noise` and the intensity of `prefilter` |
| `width_scans` | the scan count of xcms `prefilter`            |
| `sn`          | xcms `snthresh`, with a floor of 3            |

MS-DIAL and MZmine take settings of their own, described in [MS-DIAL and
MZmine](#ms-dial-and-mzmine).

The drift between injections serves only the grouping that anchors
retention time alignment in xcms. The final grouping is measured on the
aligned peaks instead, as described in [Processing a study with
xcms](https://wmoldham.github.io/paramounter/articles/xcms.html#grouping-is-measured-after-alignment).

## The bounds of the peak width

The `peakwidth` bounds are the 5th and 90th percentiles of the base
widths, rounded outward. The upper bound acts as a tolerance, but it
need not reach the widest peak. We draw it at the 90th percentile
(`width_quantile`) rather than the 95th, because the top of the width
distribution holds zones that span two resolved peaks at one mass. On
Orbitrap lipidomics and HILIC data, a longer upper bound, at the 95th
percentile or beyond, integrated no known compound better and slowed
centWave.

The lower bound acts as a threshold, so we draw it from the other end of
the distribution. On Orbitrap lipidomics data, lowering the bound
integrated more of the area of the narrowest peaks. A low bound also
splits some wide peaks into pieces, which together keep their area and
which merging neighboring peaks repairs.

For xcms, the lower bound is also at least 12 MS1 scans, twelve times
the median of each file’s mean scan interval, rounded up to 0.1 seconds.
centWave converts the lower bound into its smallest wavelet scale, the
bound divided by the scan interval, halved and rounded. Below a scale of
6, the additional small wavelets only split peaks. On the Orbitrap
lipidomics and HILIC data and on the urine files, a lower bound below 12
scans cost features that repeated within 30% relative standard
deviation. On the urine files, a lower bound of 9 seconds, the 5th
percentile of their base widths, found 35% fewer such features than a
lower bound of 34 seconds. Where the 5th percentile already lies above
the floor, the percentile is kept. On the Orbitrap HILIC data, the 5th
percentile lay above the floor, and lower bounds near the floor cut the
tails off more known compounds than the percentile did. The floor
follows from how centWave works, so MS-DIAL and MZmine do not use it.

## centWave extends a trace within `ppm` of its running mean

centWave adds a centroid to a mass trace only if the centroid lies
within `ppm` of the running mean m/z of the trace, the mean of the
centroids before it, and closes the trace at the first scan without such
a centroid. We therefore draw the xcms `ppm` setting from `ppm_step`,
the largest step of each zone’s mass trace from its running mean, and
not from the `ppm` measurement, twice the standard deviation of the
zone’s masses. The `ppm` measurement sets only the ppm cutoff of [step
9](https://wmoldham.github.io/paramounter/articles/method.html#step-9).

On real mass traces, twice the standard deviation falls short of the
largest step, and falls further short the longer the trace. On Orbitrap
lipidomics data, a `ppm` set from twice the standard deviation made
centWave cut wandering traces short, and fewer features repeated across
batches, with the known compounds integrated as before.

We measure the largest step along the walk of [step
6](https://wmoldham.github.io/paramounter/articles/method.html#step-6),
which stops at the noise cutoff, whereas a centWave trace continues down
to `noise`. The measured step is therefore a lower bound on the steps a
centWave trace takes at its low-intensity edges, where the m/z scatters
most.

## Tolerances are measured on peak-like zones

Lowering `tolerance_quantile` helps when a tail of poorly measured zones
sets a tolerance. It cannot help when the bulk of the distribution is
poor, which happens when most zones are not chromatographic peaks. On
Orbitrap lipidomics and HILIC data, most zones were noise spikes a few
scans wide. Measured on every zone, `ppm` came out wider than the m/z
scatter of real peaks, and the upper `peakwidth` bound fell below the
width of many real peaks, so centWave split those peaks and integrated
many known compounds at a fraction of their area. On one HILIC file, the
95th percentile of `ppm` was as wide among the most intense zones as
among the weakest, so no quantile could recover a usable value.

By default, we therefore measure the mass tolerances only on zones that
are chromatographic peaks. `tolerance_isolated` keeps the zones with no
neighbor in the same bin within `isolation_gap`, and
`tolerance_min_scans` keeps the zones at least 5 scans wide. Both
conditions are needed, because an isolated zone of 2 scans is still a
noise spike. On the HILIC file, the isolated zones alone gave an
unusable `ppm`, and the zones that met both conditions gave a usable
one. On the lipidomics data, a `ppm` from these zones kept nearly all
the area of abundant known compounds.

`tolerance_min_scans` also applies to the zones matched across files for
`mass_shift` and `rt_shift`, because the anchor grouping takes its
`binSize` and `bw` from their largest values. On one HILIC run, a single
isolated zone of 2 scans, matched in every file, set `binSize` several
times wider than the spread of any other matched ion, and the scan
minimum removed that zone.

Peak widths are the exception. On a crowded HILIC run, nearly every real
peak has a neighbor within `isolation_gap`, so the isolated zones are
the void and the column wash. On the Orbitrap HILIC data, these zones
set the lower `peakwidth` bound well below the widths of the narrowest
known compounds. We therefore take peak widths from every zone at least
5 scans wide whose base can be measured, as described in [step
7](https://wmoldham.github.io/paramounter/articles/method.html#step-7).
With this rule, the lower bound came close to the 5th percentile of the
known compounds’ base widths on both the lipidomics and the HILIC data.

The thresholds use every zone below the ppm cutoff, isolated or not. To
measure the tolerances on every zone:

``` r

params <- paramounter(
  files,
  pm_config(tolerance_isolated = FALSE, tolerance_min_scans = 1)
)
```

## MS-DIAL and MZmine

MS-DIAL and MZmine compare masses and widths differently from centWave,
so
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
and
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
draw on measurements of their own. We checked each setting in MS-DIAL
5.5 and MZmine 4.11 on the urine files and on the Orbitrap lipidomics
and HILIC data, counting the features that repeated within 30% relative
standard deviation across replicate injections and how much of each
known compound’s area its peak held. The counts below are from the urine
files.

| measurement | MS-DIAL | MZmine | value taken |
|----|----|----|----|
| `mz_apex`, `ppm_apex`, the largest distance from the apex mass | MS1 tolerance (Da) | scan-to-scan m/z tolerance (ppm, with 0 Da), four times the value | `tolerance_quantile` |
| `mz_range`, the full m/z span | mass slice width, rounded up to 0.01 Da |  | `tolerance_quantile` |
| `width_seconds` |  | peak duration range | the narrowest and the widest |
| `width_seconds` |  | minimum search range, half the value | the median |
| `mass_shift`, `rt_shift` | alignment tolerances, three times the value | join aligner tolerances (with 0 ppm), twice the value | `tolerance_quantile` |
| `noise` | minimum peak height | noise level, minimum intensity for consecutive scans | the minimum |
| `height` |  | minimum absolute height | the minimum |
| `width_scans` | minimum peak width | minimum consecutive scans | the minimum |

The translators round each tolerance up to four decimals and each lower
bound down, so rounding never narrows a tolerance. The settings of
MZmine’s resolver not in this table, such as its chromatographic
threshold and its own minimum height, stay at MZmine’s defaults, because
changing them did not help.

### Mass

MZmine’s chromatogram builder grows a trace around its most intense
point and admits a centroid within the tolerance of that point’s m/z.
MS-DIAL re-extracts each peak at its apex m/z plus or minus its MS1
tolerance. Both therefore compare a mass with the apex, where centWave
compares it with the running mean of the trace, and
[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
measures the largest distance of each zone’s masses from its apex mass
as `mz_apex`, in Da, and `ppm_apex`. Against the 0.01 Da of the
published method, an MS1 tolerance at the 95th percentile of `mz_apex`
found 3,320 repeatable features instead of 3,281.

MS-DIAL builds its chromatograms in m/z slices that reach the slice
width on either side of a centre and are stepped by that width, so an
ion lies whole in one slice when its full m/z span, `mz_range`, is no
wider than the width. We round the 95th percentile of `mz_range` up to
0.01 Da, because the unrounded value did no better and needs more
slices. Slice widths of 0.005 and 0.02 Da came within 2.5% of 0.01 Da,
and MS-DIAL’s default of 0.1 Da found 24% fewer repeatable features.

Both programs apply the larger of a Da and a ppm part of each mass
tolerance, so the translators set the unused part to 0. MZmine’s default
of 0.002 Da would otherwise outweigh 5 ppm below m/z 400.

### Calibrated factors

The zones we measure are clean and isolated, while the programs build a
trace from every centroid above the noise and align every peak, and
these wander further in mass and retention time. Several settings are
therefore a multiple of the measured quantile, calibrated in each
program like the factor of six for `bw` in xcms.

MZmine’s scan-to-scan tolerance is four times the 95th percentile of
`ppm_apex`. On the urine files, twice the quantile found 2,330
repeatable features, three and four times 2,415 and 2,393, and eight
times 2,205, and the Orbitrap data also peaked at three to four times.
MZmine’s join aligner takes twice the 95th percentile of the drift
between injections, which raised the urine count from 2,393 to 2,566.
Three times came within 1.3% of twice.

MS-DIAL’s alignment takes three times the 95th percentile of the drift.
On the urine files the quantile itself found 3,281 repeatable features,
twice it 3,794, three times 3,864 and four times 3,880. We chose three
because at four times the retention time window on the HILIC data grew
wide enough to merge isomers, a cost these counts cannot show.

### Widths and thresholds

MZmine’s local minimum resolver drops a peak whose duration lies outside
its peak duration range rather than merging it, so both ends of the
range act as thresholds, and the range runs from the narrowest base
width measured to the widest. On the urine files this range found 1,984
repeatable features where the 5th to 90th percentiles that xcms uses
found 1,817. On the Orbitrap data the 90th-percentile upper bound
dropped known lipids outright, and the 5th-percentile lower bound cost
the HILIC data a large share of its repeatable features.

The resolver’s minimum search range is half the median base width, about
the width of a typical peak at half its height, which is the value
MZmine’s own batch wizard sets. Half the 5th percentile found 3% more
repeatable features on the urine files, but on the Orbitrap data it left
more rows holding a piece of a split peak and integrated the known
compounds less fully.

MS-DIAL compares its minimum peak height with the apex minus the higher
of the peak’s two edges, which is much less than a zone’s height, so the
setting is drawn from the smallest noise. It found 18% more repeatable
features than the smallest height, and three times the noise found 36%
fewer. MZmine’s noise levels and heights stay at the minimum, and a
third of the noise or a tenth of the height left its count unchanged.

MS-DIAL also cuts every peak at 20 points on either side of its apex,
and no setting reaches this limit. On the Orbitrap HILIC data, known
compounds wider than 41 scans were integrated to less than 80% of their
area more often than narrower ones, so
[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
warns when the upper `peakwidth` bound spans more than 41 scans.

### Together

On the urine files, MS-DIAL’s settings found 4,633 features repeating
within 30% relative standard deviation across the five injections,
against 3,281 with the previous version’s settings and 1,910 with
MS-DIAL’s defaults. MZmine’s found 2,504, against 1,817 and 883. xcms
found 2,858. On the Orbitrap data both programs found more than with the
previous settings or their own defaults, and both stayed short of xcms.

## Checking the estimates

Every parameter is drawn from one end of a measured distribution. When
the distribution is tight, the value represents the instrument. When the
distribution has a long tail, the value reflects the worst-measured
zones rather than the instrument.
[`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
reports how far each estimate lies from the median of its distribution.
On the urine files included with the package:

``` r

library(paramounter)

files <- list.files(
  system.file("extdata", package = "paramounter"),
  pattern = "\\.mzXML$",
  full.names = TRUE
)
params <- paramounter(files)
check_estimates(params)
#>         quantity      kind     estimate       median    ratio
#> 10        height threshold 4.580000e+02 2.194000e+03 4.790393
#> 11            sn threshold 3.003043e+00 1.248790e+01 4.158415
#> 8          noise threshold 2.980000e+02 4.640000e+02 1.557047
#> 9    width_scans threshold 2.000000e+00 3.000000e+00 1.500000
#> 4       mz_range tolerance 9.038901e-03 2.063962e-03 4.379392
#> 3        mz_apex tolerance 6.879700e-03 1.589454e-03 4.328342
#> 5  width_seconds tolerance 7.800000e+01 2.038481e+01 3.826379
#> 2       ppm_apex tolerance 1.383405e+01 5.034549e+00 2.747823
#> 1            ppm tolerance 1.300000e+01 4.993149e+00 2.603567
#> 7       rt_shift tolerance 4.630200e+00 2.358000e+00 1.963613
#> 6     mass_shift tolerance 3.373538e-03 1.970977e-03 1.711606
```

`ratio` is the estimate divided by the median, or the median divided by
the estimate for a threshold. Read the `kind` column before acting on a
large ratio. For a threshold, a large ratio is the method working as
intended, and tightening the threshold has been measured to discard real
features. For a tolerance, a large ratio means that a tail of poorly
measured zones sets the value, and lowering `tolerance_quantile` narrows
that tolerance.

For `ppm`, the ratio compares the estimate with the median of
`ppm_step`, the distribution from which the estimate is drawn. The rows
for `ppm_apex`, `mz_apex`, `mz_range`, `mass_shift` and `rt_shift`
report the 95th percentile from which the MS-DIAL and MZmine settings
start, before each program’s factor and rounding.

## The settings

Every setting is held in a `pm_config` object, which is passed to
[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md).
The defaults are:

``` r

pm_config(
  bin_width = 0.05,          # width of the m/z bins, in Da
  smooth_half_window = 0,    # smoothing of each chromatogram
  noise_block_size = 10,     # block size of the noise search
  noise_sd_factor = 3,       # standard deviations that end the noise
  mass_sd_range = 2,         # standard deviations in the mass spread
  ppm_cutoff = NULL,         # NULL derives the ppm cutoff from the data
  ppm_quantile = 0.95,       # ...at this quantile
  min_masses = 2,            # fewest masses a walk may record
  max_masses = 199,          # most masses a walk may record
  isolation_gap = 300,       # seconds without a neighbor for an isolated zone
  match_mz_tol = 0.015,      # matching window across files, in Da
  match_rt_tol = 30,         # ...and in seconds
  trim = 0.97,               # fraction kept of each threshold distribution
  tolerance_quantile = 0.95, # quantile of each tolerance distribution
  width_quantile = 0.9,      # quantile of the upper peakwidth bound
  tolerance_isolated = TRUE, # mass tolerances on isolated zones only
  tolerance_min_scans = 5,   # ...and only on zones at least this many scans wide
  width_noise_margin = 3     # widths only where 5% of the apex is at least 3 x the noise cutoff
)
```
