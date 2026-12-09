# Improvements on the published method

We tested the measurements of Guo and Huan (2022), and the rules that
convert them into settings, on unpublished reversed-phase lipidomics and
HILIC data acquired on Orbitrap instruments and on the Q-TOF urine files
included with the package. We judged each rule by how completely it
integrated known compounds and by how many features repeated across
pooled QC injections. Where the testing showed a better choice, we
changed the method. This article lists each change and the reason for
it.

## Each mass trace follows one ion

The published walk read the mean intensity of the bin, continued past
scans without the ion, and kept the outlying mass that ended the walk.
Our walk reads the intensity of the centroid it takes, stops at the
first scan without the ion, and drops the outlying mass. The walk
therefore stops where a second ion in the same bin takes over, so the
masses it records belong to the ion on which it started, unless the two
ions lie closer than the instrument resolves. [Step
6](https://wmoldham.github.io/paramounter/articles/method.html#step-6)
describes the walk.

## Peak width is measured at the base

The published method took the peak width from the span of the walk above
the noise cutoff. This span grows with the height of the peak. The width
at 5% of the apex intensity does not, and it covers the part of the peak
that a peak picker must integrate. On known compounds in the Orbitrap
lipidomics data, the width at 5% of the apex agreed with the base width
measured independently, whereas the span of the walk was far wider.
[Step
7](https://wmoldham.github.io/paramounter/articles/method.html#step-7)
describes the measurement.

## Three bookkeeping errors are corrected

The published method counted a zone as isolated when the next zone after
it lay more than 300 seconds away, without checking the zone before it;
we require both neighbors to lie that far away. It matched each zone to
the first candidate within the matching window; we match each zone to
the closest. It counted one scan more than the walk spans; we count the
scans from the first to the last scan of the walk.

## Tolerances are measured on chromatographic peaks

On the Orbitrap lipidomics and HILIC data, most zones of interest were
noise spikes a few scans wide, which set the mass tolerance at any
quantile. We measure the mass tolerances on isolated zones at least five
scans wide, and the peak widths on zones at least five scans wide where
5% of the apex intensity is at least three times the noise cutoff. [From
measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html#tolerances-are-measured-on-peak-like-zones)
gives the evidence.

## Tolerances are read at a quantile and thresholds at the minimum

The published method took each tolerance from the largest value
measured, after discarding the top 3% of its distribution. A tolerance
set by the worst-measured zone widens the tolerance for every peak, and
a peak built too wide cannot be repaired later. A threshold set low
admits extra candidates, which quality control removes. We take `ppm`,
the upper `peakwidth` bound, and the mass and alignment tolerances of
MS-DIAL and MZmine from a quantile of their untrimmed distributions, and
the anchor grouping of xcms reads the largest drift after the top 3% is
discarded. [From measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html#tolerances-and-thresholds)
describes the rule and the evidence for it.

## centWave extends a trace within `ppm` of its running mean

centWave adds a centroid to a mass trace only if the centroid lies
within `ppm` of the running mean m/z of the trace. We therefore draw
`ppm` from the largest step of each zone’s mass trace from its running
mean, rather than from twice the standard deviation of its masses, which
falls short on long traces. On the Orbitrap lipidomics data, the smaller
value cut wandering traces short and cost features that repeated across
batches. See [centWave extends a trace within `ppm` of its running
mean](https://wmoldham.github.io/paramounter/articles/parameters.html#running-mean).

## `peakwidth` runs from the 5th to the 90th percentile of the base widths

The upper bound sits at the 90th percentile because the top of the width
distribution holds zones that span two resolved peaks. For xcms, the
lower bound is at least 12 MS1 scans, below which the additional small
wavelets of centWave only split peaks. See [The bounds of the peak
width](https://wmoldham.github.io/paramounter/articles/parameters.html#the-bounds-of-the-peak-width).

## xcms finds peak edges on the raw trace

The published method set `integrate = 1`, under which centWave places
the edges of each peak by descending the wavelet coefficients.
[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
sets `integrate = 2`, so that centWave finds the edges on the raw trace.
On the Orbitrap HILIC data, centWave cut the tails off tailing peaks
when it placed the edges on the wavelet, and kept the whole tail when it
placed them on the raw trace. The raw trace produced no more split peaks
and left the relative standard deviation of the pooled QC areas nearly
unchanged. The edges of a tall peak now reach the baseline, which adds a
little baseline to its area.

## Split peaks are merged

[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
returns `merge`, which joins the pieces of a peak that centWave splits,
before grouping. See [Merging split
peaks](https://wmoldham.github.io/paramounter/articles/xcms.html#merging-split-peaks).

## Retention times are aligned on peak groups

The anchors for alignment come from a grouping at the measured drift
between injections. On the urine data, alignment with Obiwarp increased
the spread of an ion’s retention time across injections, and alignment
on peak groups reduced it. See
[Alignment](https://wmoldham.github.io/paramounter/articles/xcms.html#alignment).

## The final grouping is measured on the aligned peaks

The tolerances of the final grouping must match the spread that remains
after alignment, which the raw files cannot show.
`to_xcms(params, data)` measures them on the aligned peaks. See
[Grouping is measured after
alignment](https://wmoldham.github.io/paramounter/articles/xcms.html#grouping-is-measured-after-alignment).

## MS-DIAL and MZmine receive the quantities they compare

The published method gave MZmine the mass tolerance and peak-width
bounds of xcms, and gave MS-DIAL twice the standard deviation of a
zone’s masses, rounded up to 0.01 Da. MS-DIAL and MZmine compare a mass
with the apex of its peak, so
[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
now measures each zone’s largest distance from its apex mass and its
full m/z span. MZmine’s peak duration range runs from the narrowest
measured peak to the widest, because the resolver drops any peak outside
it. MS-DIAL’s minimum peak height comes from the noise, because MS-DIAL
compares it with the apex minus the higher edge of the peak. The
alignment tolerances of both programs are widened by factors calibrated
in each. On the urine files MS-DIAL found 41% more features repeating
within 30% relative standard deviation, and MZmine 38% more. See
[MS-DIAL and
MZmine](https://wmoldham.github.io/paramounter/articles/parameters.html#ms-dial-and-mzmine).
