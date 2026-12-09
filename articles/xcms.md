# Processing a study with xcms

This article describes the xcms workflow that the parameters from
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
serve. Where the parameters of a stage can be measured, we measure them
on the data that the stage operates on; merging and alignment use fixed
settings. The evidence comes from the urine files included with the
package and from unpublished reversed-phase lipidomics and HILIC data
acquired on Orbitrap instruments.

| stage | parameters measured from | parameters |
|----|----|----|
| peak detection | the raw files, by [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md) | `ppm`, `peakwidth`, `noise`, `snthresh`, `prefilter` |
| merging split peaks | fixed settings and the detection `ppm` | `MergeNeighboringPeaksParam(expandRt = 4, minProp = 0.75)` |
| anchor grouping | the raw files, by [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md) | `binSize` and `bw` from the drift between injections |
| alignment | fixed settings | `PeakGroupsParam` |
| final grouping | the aligned peaks, by `to_xcms(params, data)` | `binSize` or `ppm`, and `bw` |

## The workflow

In the code below, `data` is an `XcmsExperiment` holding every injection
of the study, `qc` holds the indices of its pooled QC injections, and
`groups` holds the sample group of each injection, such as
`sampleData(data)$type`.

``` r

params <- paramounter(files)
xp <- to_xcms(params, samples = qc, sample_groups = groups)

data <- xcms::findChromPeaks(data, xp$chrom_peaks)
data <- xcms::refineChromPeaks(data, xp$merge)  # merge split peaks
data <- xcms::groupChromPeaks(data, xp$group)   # anchors for alignment
data <- xcms::adjustRtime(data, xp$retention)

xp <- to_xcms(params, data, samples = qc, sample_groups = groups)
data <- xcms::groupChromPeaks(data, xp$group)   # final grouping
```

`to_xcms(params)` converts the measurements from the raw files into
settings for peak detection, merging, the anchor grouping, and
alignment. `to_xcms(params, data)` measures the settings for the final
grouping on the aligned `XcmsExperiment`.

`samples` names the injections on which alignment and the grouping
measurement are based. Without `samples`, alignment uses every
injection, and the grouping measurement uses up to 30 injections spread
evenly through `data`. `sample_groups` gives xcms the sample group of
each injection. With a single sample group, xcms keeps a feature only if
it is found in half of all injections, so a feature present only in the
pooled samples, or only in one group of the study, would be dropped.

## Merging split peaks

At the `peakwidth` that paramounter measures, centWave finds many peaks
in pieces, which overlap or lie a few seconds apart at nearly the same
m/z. `xp$merge` joins these pieces. Without merging, many known
compounds in the Orbitrap lipidomics data were reported in more than one
piece. A split peak also appears as a feature found twice in one
injection, which the grouping measurement excludes, so the measurement
would rest on fewer features.

The merge settings, `expandRt = 4` seconds and `minProp = 0.75`, are
fixed. We chose them by hand on the Orbitrap lipidomics data, where the
workflow with them came close to hand-tuned processing in the number of
features found, with fewer features holding two peaks from one
injection. Merging is slow on a large study.

## Alignment

We align retention times on peak groups (`PeakGroupsParam`), anchored on
the features found in 90% of the injections, or of `samples` when given,
with a loess fit (`span = 0.4`). When `samples` is given, every other
injection takes the average correction of the `samples` injections on
either side of it (`subsetAdjust = "average"`), which suits pooled QC
injections spread through the run. The anchor features come from a
grouping at the drift that paramounter measured between the raw files,
`binSize` and `bw` from the largest mass and retention time shifts.
`adjustRtime()` with peak groups discards these anchor features, so the
peaks are grouped again after alignment.

On the urine data included with the package, Obiwarp worsened the
alignment. Across the ions found in all five injections, the median
standard deviation of an ion’s retention time was 1.13 seconds before
alignment, 2.01 seconds after Obiwarp, and 1.04 seconds after alignment
on peak groups. Obiwarp neither uses nor discards existing features, so
grouping before Obiwarp, as an earlier version of this package
recommended, leaves features built on unaligned retention times.

## Grouping is measured after alignment

The final `groupChromPeaks()` runs after alignment, so its `bw` and
`binSize` must match the spread that the peaks of one ion retain after
alignment. The raw files cannot show this spread. The drift that
paramounter measures between raw files is the spread before alignment,
and grouping at this drift merges co-eluting compounds. On the Orbitrap
lipidomics data, the drift gave a `bw` wider than the spread left after
alignment, and many features held peaks spread far wider than one ion’s.

`to_xcms(params, data)` therefore measures the grouping on the aligned
peaks in three steps.

1.  It groups up to 30 injections, or the injections in `samples`, once,
    with an m/z window of 0.5 mDa plus four times the detection `ppm`
    (at least 10 ppm) and a bandwidth equal to the anchor `bw`, or 30
    seconds when the drift was not measured. Both are wider than the
    spread expected after alignment. It keeps the features found in at
    least 70% of these injections and never twice in one injection,
    which are the features most likely to hold one ion.
2.  The m/z window is twice the `tolerance_quantile` of the m/z range of
    these features. The factor of two follows from how xcms groups. xcms
    slices the m/z axis in half-steps of the window, so an ion needs a
    window twice its range to fall in one slice. When the m/z range of
    these features grows with m/z, so that the range in the top third of
    the m/z axis is at least 1.5 times that in the bottom third, the
    window is 0.5 mDa plus a ppm term; otherwise it is a fixed `binSize`
    in Da. On the Orbitrap lipidomics and HILIC data, the range grew
    with m/z.
3.  `bw` is six times the median retention time standard deviation of
    these features. We use the median because the upper tail of the
    standard deviation follows the bandwidth of the grouping in step 1.
    On the five urine injections, the 95th percentile of the standard
    deviation was 4.3 seconds when step 1 grouped at a bandwidth of 4.9
    seconds, and 2.6 seconds when it grouped at 2 seconds, while the
    median held at 1.1 seconds.

The measurement takes one grouping pass, and a message reports the
values measured.

We tested the measured grouping on the pooled QC injections of the
Orbitrap lipidomics and HILIC data, against windows chosen by sweeping.
The measured grouping found about as many features present in most
pooled QC injections as the swept windows, and fewer features holding
two peaks from one injection overall. We chose the factor of six for
`bw` on the same data, so this comparison is not an independent test.
Six was the only multiple we tried that kept the measured grouping close
to the swept windows on every data set.

## A single file

Measuring the drift between injections requires two or more files. With
a single file, the `mass_shift` and `rt_shift` distributions are empty,
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
issues a warning, and the anchor grouping falls back to a `bw` of 5
seconds and a `binSize` of 0.012 Da. The same happens with several files
when no isolated zone is matched in all of them.

## MS-DIAL and MZmine

[`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
and
[`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
return tables of parameter names and values, which the user enters into
each program. Both programs align peaks on their own, so neither needs
the anchor grouping or the measurement on aligned peaks above. [MS-DIAL
and
MZmine](https://wmoldham.github.io/paramounter/articles/parameters.html#ms-dial-and-mzmine)
describes how each of their values is chosen.
