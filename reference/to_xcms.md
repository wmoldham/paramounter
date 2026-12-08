# Translate universal parameters to xcms settings

Converts a
[universal_parameters](https://wmoldham.github.io/paramounter/reference/universal_parameters.md)
object into the parameter objects for an xcms workflow: a
`CentWaveParam` for chromatographic peak detection, a
`MergeNeighboringPeaksParam` that joins the pieces it splits a peak
into, a `PeakDensityParam` for correspondence (grouping), and a
`PeakGroupsParam` for retention-time alignment. The conversions follow
the Paramounter method: `ppm` is the rounded-up 0.95 quantile of each
zone's largest step from its running mean m/z, which is what
`CentWave`'s region-of-interest step tests; `noise` and the prefilter
intensity are the rounded-down minimum noise; the prefilter peak count
is the rounded-down minimum peak width in scans; `snthresh` is the
minimum signal-to-noise floored at 3; and the peak-width range is the
0.05 and 0.9 quantiles of the peaks' base widths, at 5% of the apex (by
default; see
[pm_config](https://wmoldham.github.io/paramounter/reference/pm_config.md)'s
`tolerance_quantile` and `width_quantile`), with the lower bound raised
to at least 12 MS1 scans (below).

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
  injections in the experiment, at least 3. Pass the same indices to
  both calls. In the first they become the `PeakGroupsParam` alignment
  subset; in the second (with `data`) grouping is measured on them.
  Without them, alignment uses every injection, and grouping is measured
  on up to 30 injections evenly spaced through `data`, which spans the
  run (assuming acquisition order) and bounds the time taken.

- sample_groups:

  Optional vector assigning each file of the **experiment you are about
  to process** to a sample group, one entry per file, passed to the
  `PeakDensityParam`. This is normally longer than `params@files`,
  because the point of measuring a handful of representative injections
  is that you do not have to measure all of them; its length is not
  checked against them.

  The default puts every *measured* file in one group, which is only
  right when you are processing exactly the files you measured. Set it
  explicitly otherwise, to the study's injection classes: with one
  group, a feature must be found in half of all injections, so one
  carried only by the pooled QCs or by one arm of the study is dropped.
  Without `data`, a `samples` index past the measured files shows that
  more injections are being processed, so leaving `sample_groups` out
  then is an error. With `data`, the default is one group over every
  injection in `data`.

## Value

A named list with `chrom_peaks` (a `CentWaveParam`), `group` (a
`PeakDensityParam`), and `retention` (a `PeakGroupsParam`), ready for
`findChromPeaks()`, `groupChromPeaks()`, and `adjustRtime()`; and
`merge` (a `MergeNeighboringPeaksParam`) for `refineChromPeaks()`.

## Details

The lower bound is at least 12 MS1 scans: twelve times the median across
files of each file's mean scan interval, rounded up to 0.1 s. `CentWave`
works in scans, not seconds. It turns the lower bound into its smallest
wavelet scale, `round(lower / mean(diff(rtime)) / 2)`, and asks every
region of interest for `max(4, scale - 2)` points. Below scale 6 that
minimum is already at 4, so a smaller bound only adds smaller wavelets,
which split peaks. Twelve scans is the middle of the band that rounds to
6. Across 0.4-2.8 s per scan, in both chromatographies, every data set
checked found fewer features repeating within 30% RSD below scale 6: 9%
fewer on reversed-phase plasma lipids in negative mode (Orbitrap, 4 s
against 4.5 s), 11% in positive mode (6 s against 9-10 s), 22-24% on
HILIC polar metabolites (9 s against 14-17 s), and 35% on the shipped
urine Q-TOF data, whose 2.8 s cycle puts its 5th percentile at 3.4 scans
(9 s against 34 s). Known lipids were integrated as well as before: the
10th percentile of the share of their area in one peak went from 0.69 to
0.70 in negative mode and did not move in positive. Where the 5th
percentile already lies above the floor it is kept. On HILIC it does
(20-28 s), and lower bounds of 12-15 s, 10-13 scans, cut the tail off
17-29% of negative-mode known metabolites, against 9% at 19 s. The floor
is `CentWave`'s, so MS-DIAL and MZmine keep the percentile.

`integrate` is `2`: `CentWave` places each peak's edges on the raw
trace, where `1` places them by descending the wavelet coefficients.
With `1`, a tailing peak loses its tail. On HILIC polar metabolites
(Orbitrap, merged peaks) the largest piece of a known compound covered a
median 62-67% of its tail under `1` and all of it under `2`; on
reversed-phase plasma lipids, 0.89 and 1.00 in negative mode, with no
more splits and the area RSD across pooled QCs within 1.5 points. The
cost is that the edges of a tall peak run down to the baseline, adding a
few percent of it to the area.

## Merging split peaks

`merge` is for `refineChromPeaks()`, straight after `findChromPeaks()`.
At the `peakwidth` emitted here, `CentWave` finds many peaks in pieces,
which overlap or sit within a few seconds of each other, a fraction of a
ppm apart. On reversed-phase plasma lipids (Orbitrap, 216-225
injections), unmerged, 25% (positive) and 62% (negative) of known lipids
came out in more than one piece, and 1,440 and 5,711 features held two
peaks from one injection, against 275 and 83 for the study's own
hand-tuned processing. The pieces also starve the second call: grouping
is measured only on features never twice in one injection, which left
311 of 9,753 on negative-mode lipids. Merging peaks within 4 s at the
detection `ppm`, when the signal between them stays above 75% of the
smaller apex, brought positive mode level with the hand-tuned result in
features found (17,029 against 17,037) and doubled (240 against 275),
and gave the grouping 2,524 features to measure in negative mode.
`expandRt = 4` and `minProp = 0.75` are that study's settings, not
measured. The merge is slow: about an hour for 220 lipid injections on
six cores.

## Two calls, one per stage

Detection works on each raw file alone, so its settings come from the
raw files
[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
measured. Grouping does not: the final `groupChromPeaks()` acts on peaks
that are already detected and aligned, and what it needs is the spread
one ion's peaks still have after alignment. So call `to_xcms()` twice:

- `to_xcms(params)`, before processing. `group` holds `binSize` and `bw`
  from the raw-file shifts (`mass_shift`, `rt_shift`): the run *before*
  alignment. That is the right input for the initial grouping that
  `PeakGroupsParam` alignment anchors on, and no more.

- `to_xcms(params, data)`, after `adjustRtime()`. `group` is then
  measured on the aligned peaks of `data`: one density grouping of the
  `samples` injections at a wide window, keeping the features that are
  plainly one ion (in at least 70% of injections, never twice in one).
  The m/z window is twice the `tolerance_quantile` of their m/z range,
  as a ppm window when the range grows with m/z (Orbitrap) and a fixed
  `binSize` when it does not; `bw` is six times their median aligned
  retention-time SD. On four fasting-study arms (HILIC and
  reversed-phase Orbitrap, both polarities) and the shipped urine Q-TOF
  data, these landed on the plateau of the windows found by sweeping, at
  the cost of one grouping pass. A message reports what was measured.

When the instrument shifts were never measured, the first call's `bw`
and `binSize` fall back to `5` and `0.012` and a warning is issued. That
happens with a single file, and also when several files share no zone
that matched across all of them.

## Alignment

`retention` is a `PeakGroupsParam`: alignment on peak groups found in
nearly every injection (`minFraction = 0.9`), with a loess fit
(`span = 0.4`). When `samples` is given it becomes the alignment subset,
and every other injection takes the average adjustment of the subset
injections either side of it (`subsetAdjust = "average"`), the pattern
for pooled QCs. These are the settings the fasting study aligned with.
Obiwarp, which warps the whole profile rather than anchoring on peaks,
made the shipped urine data worse: the median retention-time SD of one
ion across the five injections went from 1.13 s unaligned to 2.01 s,
where peak-group alignment brought it to 1.04 s.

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
