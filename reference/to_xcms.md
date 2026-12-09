# Translate universal parameters to xcms settings

Converts a
[universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
object into the parameter objects for an xcms workflow. A
`CentWaveParam` sets chromatographic peak detection, a
`MergeNeighboringPeaksParam` joins the pieces `CentWave` splits a peak
into, a `PeakDensityParam` sets correspondence (grouping), and a
`PeakGroupsParam` sets retention-time alignment.

## Usage

``` r
to_xcms(params, data = NULL, samples = NULL, sample_groups = NULL)
```

## Arguments

- params:

  A
  [universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
  object from
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md).

- data:

  Optional aligned `XcmsExperiment`, after `findChromPeaks()` and
  `adjustRtime()`. When given, `group` is measured on its peaks (see the
  section below).

- samples:

  Optional integer indices of the pooled QC (or other replicate)
  injections in the experiment, at least 3. Without `data` they become
  the `PeakGroupsParam` alignment subset; with `data`, grouping is
  measured on them, so pass the same indices with and without `data`.
  Without `samples`, alignment uses every injection, and grouping is
  measured on up to 30 injections evenly spaced through `data`, which
  spans the run (assuming acquisition order) and bounds the time taken.

- sample_groups:

  Optional vector assigning each file of the **experiment you are about
  to process** to a sample group, one entry per file, passed to the
  `PeakDensityParam`. This vector is normally longer than
  `params@files`, because measuring a handful of representative
  injections spares you measuring all of them; its length is not checked
  against them.

  The default puts every *measured* file in one group, which is only
  right when you are processing exactly the files you measured.
  Otherwise set it to the study's injection classes. With one group, a
  feature must be found in half of all injections, so a feature carried
  only by the pooled QCs or by one sample group is dropped. Without
  `data`, a `samples` index past the measured files shows that more
  injections are being processed, so leaving `sample_groups` out then is
  an error. With `data`, the default is one group over every injection
  in `data`.

## Value

A named list with `chrom_peaks` (a `CentWaveParam`), `group` (a
`PeakDensityParam`), and `retention` (a `PeakGroupsParam`), ready for
`findChromPeaks()`, `groupChromPeaks()`, and `adjustRtime()`; and
`merge` (a `MergeNeighboringPeaksParam`) for `refineChromPeaks()`.

## Details

The conversions follow the Paramounter method. `CentWave`'s
region-of-interest step adds a centroid to a mass trace only if the
centroid lies within `ppm` of the mean m/z of the centroids already in
the trace, so `ppm` is the rounded-up 0.95 quantile of the largest such
distance measured on each zone (`ppm_step`). `noise` and the prefilter
intensity are the rounded-down minimum noise, and the prefilter peak
count is the rounded-down minimum peak width in scans. `snthresh` is the
minimum signal-to-noise floored at 3. The peak-width range is the 0.05
and 0.9 quantiles of the peaks' base widths, at 5% of the apex (by
default; see
[pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)'s
`tolerance_quantile` and `width_quantile`), with the lower bound raised
to at least 12 MS1 scans.

The 12-scan floor is twelve times the median across files of each file's
mean scan interval, rounded up to 0.1 s. `CentWave` works in scans, not
seconds. It turns the lower bound into its smallest wavelet scale,
`round(lower / mean(diff(rtime)) / 2)`, and asks every region of
interest for `max(4, scale - 2)` points. Below scale 6 that minimum is
already at 4, so a smaller bound only adds smaller wavelets, which split
peaks. Twelve scans is the middle of the band that rounds to scale 6. On
every data set we checked, Orbitrap lipidomics and HILIC data in both
polarities and the shipped urine Q-TOF data, fewer features repeated
within 30% RSD when the lower bound fell below scale 6. On the urine
data, whose 2.8 s scan interval puts the 5th percentile of the base
widths at 3.4 scans, a lower bound of 9 s rather than 34 s found 35%
fewer such features. On the lipidomics data the floor integrated the
known compounds as well as the percentile did. Where the 5th percentile
already lies above the floor, the lower bound stays at the 5th
percentile. On HILIC data the 5th percentile lies above the floor, and
lower bounds between the two cut the tails off more of the known
compounds than the percentile did. The floor belongs to `CentWave`, so
MS-DIAL and MZmine keep the percentile.

`integrate` is `2`. Under `2`, `CentWave` places each peak's edges on
the raw trace; under `1` it places them by descending the wavelet
coefficients, and a tailing peak loses its tail. On Orbitrap HILIC and
lipidomics data, the largest piece of a known compound kept more of its
tail under `2` than under `1`, with no more split peaks and about the
same area RSD across pooled QC injections. The cost is that the edges of
a tall peak run down to the baseline, which adds a little baseline to
the peak's area.

## Merging split peaks

`merge` is for `refineChromPeaks()`, run directly after
`findChromPeaks()`. At the `peakwidth` that `to_xcms()` returns,
`CentWave` finds many peaks in pieces, which overlap or sit within a few
seconds of each other, a fraction of a ppm apart. On Orbitrap lipidomics
data without merging, many known compounds came out in more than one
piece, and far more features held two peaks from one injection than
under hand-tuned processing of the same data. The pieces also leave few
features to measure grouping on, because `to_xcms(params, data)`
measures grouping only on features that never hold two peaks from one
injection. Merging peaks within 4 s at the detection `ppm`, when the
signal between them stays above 75% of the smaller apex, brought the
features found, and the features holding two peaks from one injection,
level with the hand-tuned processing, and left many more features to
measure grouping on. We took `expandRt = 4` and `minProp = 0.75` from
that hand-tuned processing and did not measure them. The merge is slow
on a large study.

## Settings for detection and for grouping

Detection works on each raw file alone, so its settings come from the
raw files
[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
measured. The final `groupChromPeaks()` acts on peaks that are already
detected and aligned, and it needs the spread that one ion's peaks still
have after alignment, which the raw files cannot show.

- `to_xcms(params)`, used before processing, returns a `group` whose
  `binSize` and `bw` come from the raw-file shifts (`mass_shift`,
  `rt_shift`), which describe the run *before* alignment. These values
  suit the initial grouping that `PeakGroupsParam` alignment anchors on,
  and no later grouping.

- `to_xcms(params, data)`, used after `adjustRtime()`, measures `group`
  on the aligned peaks of `data`. It groups the peaks of the `samples`
  injections once at a wide window and keeps the features that hold one
  ion, found in at least 70% of the injections and never twice in one.
  The m/z window is twice the `tolerance_quantile` of their m/z range.
  It is a ppm window when the range grows with m/z, as it does on an
  Orbitrap, and a fixed `binSize` when it does not. `bw` is six times
  their median aligned retention-time SD. On Orbitrap lipidomics and
  HILIC data in both polarities, and on the shipped urine Q-TOF data,
  these values fell on the plateau of the windows we found by sweeping,
  at the cost of one grouping pass. A message reports what was measured.

When the instrument shifts were never measured, `to_xcms(params)` falls
back to a `bw` of `5` and a `binSize` of `0.012` and issues a warning.
The shifts go unmeasured with a single file, and also when several files
share no zone that matched across all of them.

## Alignment

`retention` is a `PeakGroupsParam`, which aligns on peak groups found in
nearly every injection (`minFraction = 0.9`) with a loess fit
(`span = 0.4`). When `samples` is given it becomes the alignment subset,
and every other injection takes the average adjustment of the subset
injections either side of it (`subsetAdjust = "average"`), which suits
pooled QC injections spread through the run. We took these settings from
our own processing of Orbitrap lipidomics and HILIC data. Obiwarp, which
warps the whole profile rather than anchoring on peaks, made the shipped
urine data worse. Across the five injections, the median retention-time
SD of one ion rose from 1.13 s unaligned to 2.01 s after Obiwarp, while
peak-group alignment lowered it to 1.04 s.

## Examples

``` r
if (FALSE) { # \dontrun{
params <- paramounter(files)
groups <- sampleData(data)$type # one sample group per injection in data
xp <- to_xcms(params, samples = qc, sample_groups = groups)
data <- findChromPeaks(data, xp$chrom_peaks)
data <- refineChromPeaks(data, xp$merge) # join split peaks
data <- groupChromPeaks(data, xp$group) # anchors for alignment
data <- adjustRtime(data, xp$retention)
# grouping measured on the aligned peaks
xp <- to_xcms(params, data, samples = qc, sample_groups = groups)
data <- groupChromPeaks(data, xp$group)
} # }
```
