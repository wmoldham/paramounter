# The method step by step

paramounter measures each parameter on individual chromatographic peaks,
which it finds without running a peak picker. For each step of the
measurement, this article gives the rule the step applies, the reason
for the rule, and the settings in
[`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
that control it. Most figures follow one ion through the steps, the ion
at m/z 536.1588 and 20.5 minutes in the first of the five urine files
included with the package. Where that ion cannot show a rule, the figure
takes another zone of the urine files. These files are technical
replicates of one urine sample, acquired by reversed-phase
chromatography with positive-mode electrospray on a Bruker maXis impact
Q-TOF. The step functions are internal to the package, and we name each
one in code font so that the reader can find its rule in the source
code.

## Reading the data

A mass spectrometer records a series of scans, and each scan is a mass
spectrum. paramounter reads centroided data, in which each peak of a
mass spectrum is reduced to a single point, its centroid. A centroid
carries the m/z at the centre of the mass spectral peak and the
intensity of that peak. An ion that elutes over several seconds
therefore leaves one centroid in each scan, all at nearly the same m/z.

[`read_ms_data()`](https://wmoldham.github.io/paramounter/reference/read_ms_data.md)
reads one data file and returns the m/z values and intensities of the
centroids of every MS1 scan, together with the retention time of each
scan.
[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
reads each file in turn. A file acquired with polarity switching holds
two runs interleaved scan by scan, and
[`read_ms_data()`](https://wmoldham.github.io/paramounter/reference/read_ms_data.md)
stops with an error when it reads such a file whole. We measure each
polarity separately.

``` r

pos <- paramounter(files, reader = function(f) read_ms_data(f, polarity = 1))
neg <- paramounter(files, reader = function(f) read_ms_data(f, polarity = 0))
```

## Step 1. Divide the m/z axis into bins

`bin_peaks()` divides the m/z axis into bins 0.05 Da wide (`bin_width`),
starting from the lowest m/z in the file, and assigns every centroid of
every scan to its bin. Bins without centroids are dropped. Each bin then
holds the centroids of one or more ions together with scattered noise
(Figure 1). Every later step operates on one bin at a time, because
within a narrow bin the intensities of noise and of signal separate
cleanly.

![Scatter plots of centroid m/z against retention time, showing narrow
bands of ions and the 0.05 Da bins around the example
ion.](method_files/figure-html/fig-bins-1.png)

**Figure 1. Binning the m/z axis.** (A) Centroids between m/z 530 and
541 in the first urine file, shaded from light to dark by intensity.
Most centroids fall in narrow bands 0.1 to 0.3 Da above each integer
mass. The rectangle marks the region enlarged in B. (B) Centroids
between m/z 535.976 and 536.326. Dashed lines mark the bin boundaries,
which start at the lowest m/z in the file. The shaded bin, m/z 536.126
to 536.176, holds the example ion at 20.5 minutes.

## Step 2. Build the chromatogram of the bin

`assemble_bin_traces()` computes, at each scan, the mean intensity of
the centroids in the bin. This series is the extracted-ion chromatogram
of the bin (Figure 2). Its intensity is zero at every scan without a
centroid in the bin. The function also keeps every centroid of the bin
at each scan, which step 6 needs to follow one ion through the bin.

![The chromatogram of the example bin across the whole run on a
logarithmic scale, with the example peak near 20.5
minutes.](method_files/figure-html/fig-eic-1.png)

**Figure 2. The chromatogram of the example bin.** At each scan of the
first urine file, the mean intensity of the centroids in the bin, on a
logarithmic scale. The bin holds at least one centroid at 62 of the 633
scans. Scans without a centroid have an intensity of zero and are not
drawn.

## Step 3. Smooth the chromatogram

`smooth_intensity()` replaces each intensity of the chromatogram with a
weighted mean of the intensities within a half-window of scans on either
side (`smooth_half_window`). The weights fall linearly from the centre,
so that a half-window of 2 weights five scans 1, 2, 3, 2 and 1.
Smoothing lowers and widens each peak, and it spreads each noise spike
over the empty scans around it (Figure 3). The noise cutoff of step 4 is
read from the smoothed chromatogram, so smoothing moves the noise cutoff
as well. The noise centroids of the example bin are sparse, and
smoothing spread each of them into several small intensities. The noise
cutoff of the bin therefore fell from 986 without smoothing to 44 at a
half-window of 2, and the zone of the example ion reached much further
into the tail of its peak. As in the published method, the default
half-window is 0, which leaves the chromatogram unchanged. A larger
half-window suits data whose chromatograms hold noise at every scan.

![The chromatogram around the example peak at three smoothing
half-windows, each with its noise
cutoff.](method_files/figure-html/fig-smooth-1.png)

**Figure 3. Smoothing the chromatogram.** The chromatogram of the
example bin around the example peak, on a logarithmic scale, smoothed
with a half-window of 0 (top, the default), 2 and 5 scans. The dashed
line in each panel is the noise cutoff that step 4 reads from that
chromatogram. Smoothing lowered the apex of the peak from 71,444 to
49,091 at a half-window of 5.

## Step 4. Set the noise cutoff of the bin

`estimate_noise()` sorts the non-zero intensities of the chromatogram
from lowest to highest and examines them in blocks of ten
(`noise_block_size`). At the end of each block, it computes the mean and
standard deviation of all intensities up to that point. The search stops
at the first block whose next intensity exceeds the mean by more than
three standard deviations (`noise_sd_factor`). The last intensity of
that block is the noise cutoff of the bin (Figure 4). When no block
meets this condition, the noise cutoff is the last intensity of the last
full block, and when a bin holds ten or fewer non-zero intensities, the
noise cutoff is the largest of them. The function also returns the mean
and standard deviation of the intensities up to the noise cutoff, from
which step 7 computes the signal-to-noise ratio.

Each bin receives its own noise cutoff, so a noisy region of the mass
range does not raise the noise cutoff of other bins.

![Sorted intensities of the example bin with the mean plus three
standard deviations at every tenth value and the noise
cutoff.](method_files/figure-html/fig-noise-1.png)

**Figure 4. Setting the noise cutoff of the example bin.** The 62
non-zero intensities of the chromatogram in Figure 2, in ascending
order. At every tenth intensity, the orange line marks the mean plus
three standard deviations of the intensities up to that point. The next
intensity first rises above this line at rank 41, so the intensity at
rank 40, 986, becomes the noise cutoff (dashed line). Grey points are
noise and blue points are signal.

## Step 5. Find the zones of interest

`find_zoi()` finds every run of consecutive scans whose intensity
exceeds the noise cutoff, and the highest scan of each run. Each run is
a candidate chromatographic peak, which we call a zone of interest, and
its highest scan is its apex (Figure 5).

![The chromatogram of the example bin with the noise cutoff and the two
zones of interest above it.](method_files/figure-html/fig-zones-1.png)

**Figure 5. The zones of interest of the example bin.** The chromatogram
of Figure 2 with its noise cutoff (dashed line). Two zones of interest
(blue) rise above the noise cutoff, a narrow zone at 9.9 minutes and the
example ion at 20.5 minutes.

## Step 6. Follow the mass trace of each zone

A zone of interest is a run of scans in the chromatogram of a bin, and
the bin may hold the centroids of several ions and of noise.
`collect_zoi_masses()` follows one ion through the zone, walking from
scan to scan and recording the m/z of the ion’s centroid at each scan.
We call the centroids it takes the mass trace of the zone.

The walk starts at the apex of the zone. There it takes the most intense
centroid in the bin as the ion, and the m/z of that centroid becomes the
reference m/z. The walk then moves one scan at a time to the left of the
apex, and then one scan at a time to the right. At each scan it takes
the centroid closest to the reference m/z and records its m/z (Figure
6).

![The m/z of each centroid in the example bin around the example peak,
in ppm from the reference m/z, with the centroids the walk took in
blue.](method_files/figure-html/fig-walk-1.png)

**Figure 6. The mass trace of the example ion.** The m/z of each
centroid in the bin around the example peak, in parts per million (ppm)
from the reference m/z, 536.1588, the m/z of the most intense centroid
at the apex (circled). The walk took one centroid at each of 19 scans
(blue). Grey centroids lie outside the walk.

The walk stops at the first scan that meets any of three conditions, and
it records nothing at that scan. The function returns the recorded
masses together with the first and last scan of the walk.

### The ion has no centroid in the scan

The walk stops when the bin holds no centroid at the scan, or when the
closest centroid lies so far from the reference m/z that it must belong
to another ion (Figure 7). An instrument records two ions as two
centroids only when their m/z values lie far enough apart for it to
resolve them. Within one scan, neighboring centroids are therefore
rarely closer than a minimum spacing, which we take as the 1st
percentile of the gaps between neighboring centroids within a scan of
the file, 46 ppm in the first urine file. A centroid more than half that
spacing, 23 ppm, from the reference m/z lies closer to a possible
neighboring ion than to the ion followed, so the walk treats it as
another ion.

![A mass trace whose walk stops at an empty scan on the left and at a
distant centroid of another ion on the
right.](method_files/figure-html/fig-absent-1.png)

**Figure 7. A walk that ends where its ion has no centroid.** The mass
trace of the zone at m/z 182.0753 and 130 s in the first urine file,
drawn as in Figure 6. The shaded band spans 23 ppm either side of the
reference m/z. On the left, the walk stopped at 97 s, where the bin
holds no centroid (dotted line). On the right, it stopped at 139 s,
where the closest centroid (circled) lies 55 ppm below the reference
m/z. The centroids that follow at that m/z belong to a second ion in the
bin.

### The ion falls below the noise cutoff

The walk stops when the intensity of the centroid it would take falls
below the noise cutoff of the bin (Figure 8). The test reads the
intensity of that centroid rather than the mean intensity of the bin, so
that a second ion in the bin cannot hold the walk open past the end of
the peak or close it early.

![The intensity of each centroid of the example ion's mass trace, with
the noise cutoff and the two scans where the walk
stopped.](method_files/figure-html/fig-cutoff-1.png)

**Figure 8. A walk that ends below the noise cutoff.** The intensity of
each centroid of the example ion’s mass trace, on a logarithmic scale.
On each side, the walk stopped at the first scan whose closest centroid
(circled) lies below the noise cutoff of the bin, 986 (dashed line).

### A neighboring peak begins

As the walk moves away from the apex, the chromatogram normally falls.
When it rises again, the walk may be entering a neighboring peak,
possibly of another ion with a nearby m/z. The walk then tests the new
mass against the masses recorded so far, provided that at least five
have been recorded. The new mass is an outlier when it lies outside
Tukey’s fences, more than 1.5 times the interquartile range below the
first quartile or above the third quartile of the masses, the new one
included. At an outlier the walk stops (Figure 9). It does not record
the outlying mass, because that mass belongs to the neighboring peak and
would widen the spread measured in step 7.

![A mass trace and its chromatogram, where the walk stops as the
chromatogram rises into an earlier peak and the mass moves outside
Tukey's fences.](method_files/figure-html/fig-outlier-1.png)

**Figure 9. A walk that ends where a neighboring peak begins.** The zone
at m/z 293.1369 and 479 s in the fifth urine file. (A) The mass trace,
drawn as in Figure 6. The shaded band spans Tukey’s fences of the masses
recorded on the left of the apex. (B) The chromatogram of the bin, with
the scans of the walk in blue. Walking left from the apex, the
chromatogram falls to 1,089 at 446 s and rises again at 443 s into an
earlier peak, whose centroids lie about 27 ppm above the reference m/z.
The centroid at 443 s (circled) lies 16.3 ppm above the reference m/z,
outside the fences, and the walk stopped there.

## Step 7. Measure the zone

The masses recorded in step 6 are repeated measurements of one ion, and
their spread measures the mass precision of the instrument for that ion,
the scan-to-scan variation in the m/z it reports. `zoi_features()`
reduces the output of step 6 to ten measurements.

| measurement | calculation |
|----|----|
| `ppm`, mass spread in ppm | twice the standard deviation of the masses, divided by the reference m/z, × 10⁶ |
| `mz_diff`, mass spread in Da | twice the standard deviation of the masses |
| `ppm_step`, largest step from the running mean | in scan order, the largest distance of a mass from the mean of the masses before it, in ppm |
| `mz_apex`, largest distance from the apex mass | the largest distance of a mass from the mass at the apex, in Da |
| `ppm_apex`, the same in ppm | `mz_apex` divided by the reference m/z, × 10⁶ |
| `mz_range`, full m/z span | the largest mass less the smallest, in Da |
| `width_seconds`, base width | the width at 5% of the apex intensity (below) |
| `width_scans`, width in scans | the number of scans the walk spans |
| `sn`, signal-to-noise ratio | the apex intensity less the noise mean, divided by the noise standard deviation |
| `height`, peak height | the intensity at the apex |

A zone is discarded if its walk recorded fewer than 2 or more than 199
masses (`min_masses`, `max_masses`). This filter removes single-scan
spikes and runs that have merged with a neighboring peak.

The two measures of mass spread serve different purposes (Figure 10).
`ppm` sets the ppm cutoff of step 9, as in the published method.
`ppm_step` sets the xcms `ppm`. centWave adds a centroid to a mass trace
only if the centroid lies within `ppm` of the mean m/z of the centroids
already in the trace, and `ppm_step` measures that same distance on each
zone. [From measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html#running-mean)
explains the choice.

![The masses of the example ion in scan order with their running mean,
two standard deviations, and the largest step from the running
mean.](method_files/figure-html/fig-spread-1.png)

**Figure 10. The mass spread of the example ion.** The 19 masses of the
mass trace in Figure 6, in scan order (blue). The shaded band spans two
standard deviations either side of their mean, so `ppm` is half its
width, 3.8 ppm. The orange line is the running mean, the mean of the
masses up to each scan. The black bar marks the largest distance of a
mass from the running mean of the masses before it, which is `ppm_step`,
4.5 ppm.

`zoi_base_width()` measures the width on the most intense centroid in
the bin at each scan. It walks out from the apex to the first scan below
5% of the apex intensity on each side and interpolates each edge between
that scan and the scan inside it (Figure 11). A Gaussian peak measures
4.9 standard deviations at this level, regardless of its height. The
walk stays within the zone of interest plus one scan on either side. A
peak that has not fallen to 5% of its apex by then, because its base
lies in the noise or runs into a neighboring peak, receives no width.

A peak also receives no width when 5% of its apex intensity is less than
three times the noise cutoff of its bin (`width_noise_margin`). The
chromatogram of such a peak sinks into the noise before it reaches the
true base, so the measured width would be too narrow. We checked this
margin on the M+1 isotope peaks of compounds in Orbitrap HILIC data. An
isotope peak has the shape of its monoisotopic peak at a fraction of the
height. Where 5% of the isotope’s apex fell below three times the noise
cutoff, its base width was much narrower than the monoisotopic peak’s,
and where 5% of the apex lay above that margin, the two base widths
agreed.

We take the width from the base of the peak rather than from the walk of
step 6. The walk stops at the noise cutoff, so its span grows with the
height of the peak. The walk of the example ion spanned 53 seconds,
whereas its base width was 37.0 seconds. On known compounds in Orbitrap
lipidomics data, the base width measured here agreed closely with base
widths measured independently on the same peaks, whereas the span of the
walk ran much longer.

![The chromatogram of the example peak with its base width at 5 percent
of the height and the longer span above the noise
cutoff.](method_files/figure-html/fig-width-1.png)

**Figure 11. The width, height and signal-to-noise ratio of the example
peak.** The intensity of the most intense centroid in the bin at each
scan. At 5% of the peak height (dashed line), the base width is 37.0 s
(orange). The walk of step 6 ends at the noise cutoff (dotted line) and
spans 53 s. The peak height is 71,444, and the signal-to-noise ratio is
(71,444 − 410) / 153 = 464.

## Step 8. Flag isolated zones

`flag_isolated_zoi()` marks a zone as isolated when no other zone in the
same bin has its apex within 300 seconds (`isolation_gap`) on either
side (Figure 12). The test counts every zone in the bin, whichever ion
it belongs to. Only isolated zones are matched across files in step 11,
because a zone with neighbors cannot be matched reliably. By default,
the mass tolerances are also measured on isolated zones only
(`tolerance_isolated`), as described in [From measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html#tolerances-are-measured-on-peak-like-zones).

![The chromatogram of a bin with four zones of interest, each with a bar
spanning 300 seconds either side of its apex; one zone is
isolated.](method_files/figure-html/fig-isolated-1.png)

**Figure 12. Isolated and non-isolated zones.** The chromatogram of the
bin at m/z 332.276 to 332.326 in the first urine file, with its noise
cutoff (dashed line) and the apexes of its four zones of interest. Each
bar spans 300 s either side of an apex. The zone at 5.9 minutes has no
other apex within its bar and is isolated (blue). The three zones
between 16.2 and 19.4 minutes each lie within 300 s of another and are
not isolated (orange). Their reference m/z values, 332.3216, 332.3134,
332.2847, 332.2895, show that the bin holds several ions.

## Step 9. Pool the zones and discard scattered mass traces

Steps 2 to 8 repeat for every bin in every file. They yielded 7,052
zones in the first urine file and 35,212 in the five files together.
These counts already exclude the zones that step 7 discarded because
their walk recorded fewer than 2 or more than 199 masses.
`aggregate_files()` pools the zones of all files and then discards every
zone whose mass trace is too scattered to come from one ion.

The scatter of a mass trace is its `ppm`, twice the standard deviation
of its masses relative to its reference m/z (step 7). The masses of one
ion lie within a few ppm of each other, and the `ppm` of the example ion
is 3.8. The walk accepts any centroid within 23 ppm of the reference
m/z, so a zone whose centroids come from noise or from several ions
records masses spread across much of that range, and its `ppm` is large
(Figure 13). Such zones would inflate the mass tolerances.

![The mass traces of the example ion and of a zone discarded for
scatter, in ppm from each reference
m/z.](method_files/figure-html/fig-scatter-1.png)

**Figure 13. A scattered mass trace.** The masses of the example ion
(blue) and of the zone at m/z 132.9724 and 24.5 minutes in the first
urine file (orange), each in ppm from its own reference m/z and plotted
against the number of scans from its apex. The `ppm` of the orange zone,
24.8, lies above the ppm cutoff, and the zone was discarded.

`aggregate_files()` derives the ppm cutoff from the pooled `ppm` values,
as the published method does. It sorts them, keeps the lowest 97%
(`trim`), and takes the 95th percentile of those (`ppm_quantile`), which
is the 92nd percentile of all pooled values. On the five urine files the
ppm cutoff is 16.4 ppm. Every zone whose `ppm` equals or exceeds the
cutoff is discarded, 2,765 of the 35,212 zones (Figure 14). `ppm_cutoff`
sets the cutoff directly instead.

![Histogram of the ppm of every zone from the five urine files, with the
zones at or above the ppm cutoff in
grey.](method_files/figure-html/fig-cutoff-ppm-1.png)

**Figure 14. The ppm cutoff on the five urine files.** The `ppm` of
every zone of the five files. Zones below the ppm cutoff (blue) are
kept, and zones at or above it (grey) are discarded.

Each distribution then draws on its own subset of the zones that remain.

- The mass tolerances, `ppm`, `ppm_step`, `mz_diff`, `mz_apex`,
  `ppm_apex` and `mz_range`, come from the isolated zones (step 8) at
  least five scans wide (`tolerance_min_scans`), 617 zones on the urine
  files. Most zones are noise spikes a few scans wide, and those spikes
  would otherwise set the mass tolerances.
- The base widths come from every zone at least five scans wide whose
  base width was measured in step 7, isolated or not. A width longer
  than `isolation_gap` is discarded, because a zone that long is a
  plateau of the baseline rather than a peak.
- The thresholds `sn`, `height` and `width_scans` come from every zone
  that remains, 32,447 on the urine files.
- The `noise` distribution holds the noise cutoff of every bin of every
  file.

## Step 10. Trim the threshold distributions

Each threshold is read from the minimum of its distribution, so a single
unusual zone could set it. `aggregate_files()` therefore discards 3%
(`1 - trim`) of each threshold distribution. For `sn` and `height`, it
discards the lowest 3%, the end from which the minimum is read (Figure
15). For `noise` and `width_scans`, it discards the highest 3%, as the
original method did, so their minimum is the lowest value measured.
Reading the untrimmed minimum of `noise` matters little in xcms, where
raising the `noise` setting well above this minimum removed few
chromatographic peaks and fewer features.

The tolerance distributions are stored untrimmed. They are read at a
quantile, and trimming them first would compound with that quantile,
because keeping 97% and then taking the 95th percentile lands at the
92nd. The exception is the anchor grouping of xcms, which reads the
largest drift between injections after discarding the top 3%.

![Histogram of the signal-to-noise ratios of the zones on a logarithmic
axis, with the lowest 3 percent
discarded.](method_files/figure-html/fig-trim-1.png)

**Figure 15. Trimming the signal-to-noise ratios.** The signal-to-noise
ratios of the zones kept in step 9, on a logarithmic axis. The lowest 3%
(grey), between 1.3 and 3.0, are discarded, and the minimum of the rest,
3.0 (dashed line), is the value from which the threshold is read.

## Step 11. Measure drift between injections

With two or more files, `match_zoi_across_files()` pairs across files
the isolated zones that are at least five scans wide and lie below the
ppm cutoff. For each such zone in the first file, it takes, in each
other file, the zone within 0.015 Da (`match_mz_tol`) and 30 seconds
(`match_rt_tol`) that is closest when each difference is divided by its
window. `estimate_instrument_shift()` then computes, for each ion
matched in every file, the range of its apex m/z across files
(`mass_shift`) and the range of its apex retention time (`rt_shift`)
(Figure 16). These ranges describe how far the instrument drifts between
injections, and they set the tolerances for the grouping that anchors
retention time alignment.

![Chromatograms of the example ion in five injections with their apexes,
and the apex m/z in each
injection.](method_files/figure-html/fig-drift-1.png)

**Figure 16. Drift of the example ion across the five injections.** (A)
The chromatogram of the example ion in each injection, with its apex
marked. The five apexes span 2.9 s. (B) The m/z at the apex in each
injection, relative to the mean of the five. The five values span 1.2
mDa.

## The output

[`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
runs these steps and returns a `universal_parameters` object, which
holds one distribution per quantity together with the files and settings
used. The `summary` property tabulates the distributions, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a
histogram of each and marks the value from which each parameter is taken
(Figure 17).

| quantity | description |
|----|----|
| `ppm`, `mz_diff` | mass spread, relative and absolute |
| `ppm_step` | the largest step of a mass trace from its running mean |
| `ppm_apex`, `mz_apex` | the largest distance from the apex mass, relative and absolute |
| `mz_range` | the full m/z span |
| `noise` | the noise cutoff of each bin |
| `width_seconds`, `width_scans` | the chromatographic peak width |
| `sn` | the signal-to-noise ratio |
| `height` | the peak height |
| `mass_shift`, `rt_shift` | the drift between injections |
| `scan_interval` | the mean MS1 scan interval of each file |

![Histograms of each pooled measurement from the five urine files, with
the value each parameter is drawn from marked by a dashed
line.](method_files/figure-html/fig-pool-1.png)

**Figure 17. Pooled measurements from the five urine files.** Each panel
shows the distribution of one quantity, as drawn by `plot(params)`.
Dashed lines mark the value from which each parameter is taken. For a
tolerance this value is the 95th percentile (q95), for a threshold the
minimum, for the two bounds of the peak width the 5th and 90th
percentiles of the base width, and for the scan interval the median. The
drift panels carry two marks. MS-DIAL and MZmine start their alignment
tolerances from the 95th percentile, and xcms takes the tolerances of
its anchor grouping from the largest value after the top 3% is discarded
(q97).
