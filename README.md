
<!-- README.md is generated from README.Rmd. Please edit that file -->

# paramounter

<!-- badges: start -->

<!-- badges: end -->

Peak picking software such as **xcms**, **MS-DIAL**, and **MZmine**
requires the user to supply processing parameters. Mass tolerance, noise
threshold, expected peak width, and minimum signal-to-noise ratio all
have to be set before peak detection can run, and the results depend
heavily on the values chosen.

**paramounter** determines these values by measuring them from the raw
data. It examines individual chromatographic peaks in your files,
records how each one behaves, and summarises those measurements into
processing parameters. It does not repeatedly run a peak picker and
score the results, so a single pass over the files is sufficient. One
file takes roughly twenty seconds.

The method was published by [Guo and Huan
(2022)](https://doi.org/10.1021/acs.analchem.1c04758), *Analytical
Chemistry* 94:4260. This package is an independent implementation. The
original code is at
[HuanLab/Paramounter](https://github.com/HuanLab/Paramounter), and Jian
Guo and Tao Huan are credited as copyright holders.

## Installation

``` r
# install.packages("pak")
pak::pak("wmoldham/paramounter")
```

Input files must be centroided. mzML, mzXML, and CDF are all supported.

## The method

The algorithm works on one narrow mass range at a time. Within such a
range the data are simple enough to separate noise from signal directly,
which is what makes the measurements possible.

```mermaid
flowchart TD
    RAW[/"centroided mzML · mzXML · CDF"/] --> READ["read_ms_data()"]
    READ --> BIN["bin_peaks()<br/>slice m/z into 0.05 Da bins"]

    subgraph PERBIN ["for each mass bin containing signal"]
        direction LR
        EIC["assemble_bin_traces()<br/>build the chromatogram"]
        SM["smooth_intensity()"]
        NOISE["estimate_noise()<br/>find this bin's noise floor"]
        ZOI["find_zoi()<br/>find peaks above the floor"]
        EIC --> SM --> NOISE --> ZOI
    end

    BIN --> EIC

    subgraph PERZOI ["for each peak found"]
        direction LR
        WALK["collect_zoi_masses()<br/>follow the mass trace"]
        FEAT["zoi_features()<br/>measure the peak"]
        WALK --> FEAT
    end

    ZOI --> WALK
    FEAT --> AGG["aggregate_files()<br/>pool, filter, and summarise"]
    AGG --> UP(["universal_parameters"])

    classDef io fill:#4a5568,stroke:#2d3748,color:#ffffff
    classDef step fill:#3182ce,stroke:#2c5282,color:#ffffff
    classDef out fill:#2f855a,stroke:#22543d,color:#ffffff
    class RAW io
    class READ,BIN,EIC,SM,NOISE,ZOI,WALK,FEAT,AGG step
    class UP out
    style PERBIN fill:#8888881a,stroke:#888888
    style PERZOI fill:#8888881a,stroke:#888888
```

### Step 1. Read the file

`read_ms_data()` reads one data file and returns the m/z values and
intensities of every MS1 scan, together with the retention time of each
scan. A polarity-switching file holds two runs interleaved scan by scan,
and is measured one polarity at a time:
`paramounter(files, reader = function(f) read_ms_data(f, polarity = 1))`,
then again with `polarity = 0`. Read whole, it stops with an error.

### Step 2. Divide the mass range into bins

`bin_peaks()` cuts the m/z axis into slices 0.05 Da wide and assigns
every peak from every scan to a slice. Bins containing no peaks are
dropped. All later steps operate on one bin at a time.

### Step 3. Build a chromatogram for the bin

`assemble_bin_traces()` takes one bin and returns the mean intensity
within that bin at each scan. This is an extracted-ion chromatogram.
Scans with no peak in the bin have an intensity of zero.

### Step 4. Smooth the chromatogram

`smooth_intensity()` applies a weighted moving average. The default
half-window is zero, which leaves the chromatogram unchanged. Increase
it for noisy data.

### Step 5. Find the noise floor of the bin

`estimate_noise()` sorts the non-zero intensities from lowest to highest
and steps through them in blocks of ten. At each step it calculates the
mean and standard deviation of all intensities below that point. The
scan stops as soon as the next intensity is greater than the mean plus
three standard deviations, which is taken as the boundary between noise
and signal. The intensity at that boundary is the noise cutoff for the
bin. The function returns the cutoff along with the mean and standard
deviation of the noise, both of which are needed later.

Each mass bin receives its own cutoff rather than one global threshold.

### Step 6. Find the peaks

`find_zoi()` locates every run of consecutive scans whose intensity
exceeds the noise cutoff, and identifies the highest point in each run.
Each run is a candidate chromatographic peak, referred to as a zone of
interest.

### Step 7. Follow the mass trace of each peak

`collect_zoi_masses()` starts at the top of the peak and moves outward
one scan at a time in both directions. At each scan it records the m/z
value closest to the m/z at the top of the peak. It stops when the
intensity falls below the noise cutoff, when a scan contains no signal
in the bin, or when the recorded m/z becomes an outlier by the Tukey
fence test, which indicates that a neighbouring peak has been reached.
The function returns the recorded m/z values and the first and last scan
of the peak.

The recorded m/z values are repeated measurements of the same ion. Their
spread is the mass accuracy of the instrument for that ion.

### Step 8. Measure the peak

`zoi_features()` converts the output of step 7 into seven numbers.

| measurement | how it is calculated |
|----|----|
| mass tolerance in ppm | `2 × sd(m/z values) / reference m/z × 1e6` |
| mass tolerance in Da | `2 × sd(m/z values)` |
| largest step from the running mean, in ppm | in scan order, the largest `abs(m[k] - mean(m[1:(k - 1)])) / m[k] × 1e6` |
| peak width in seconds | the base width, at 5% of the peak’s top (below) |
| peak width in scans | number of scans spanned |
| signal-to-noise ratio | apex intensity minus noise mean, divided by noise sd |
| peak height | intensity at the top of the peak |

A peak is discarded if its mass trace contains fewer than 2 or more than
199 values, which removes single-point spikes and runs that have merged
with a neighbour.

The width in seconds is measured by `zoi_base_width()`, on the most
intense centroid in the bin at each scan of the peak. It walks out from
the top to the first scan below 5% of it on each side, and interpolates
the edge between that scan and the one inside it. A Gaussian peak
measures 4.9 standard deviations at every height. The walk stays within
the zone found in step 6, plus one scan either side. A peak that has not
fallen to 5% by then, because its base lies in the noise or runs into a
neighbour, gets no width. Nor does a peak whose 5% level is less than
three times its bin’s noise cutoff (`width_noise_margin`): its trace
sinks into the noise before its real base, so it would measure too
narrow. The scan count is still the span of step 7.

The original took the width in seconds from step 7, which stops at the
noise cutoff. That is the part of the peak above noise, so it grows with
the peak’s height and leaves out the base. On 74 known plasma lipids it
was a median 2.2 times their base width; the base width measured here
was 1.03 times. `legacy = TRUE` keeps the original’s width.

### Step 9. Mark peaks suitable for measuring drift

`flag_isolated_zoi()` marks peaks that have no neighbouring peak within
300 seconds in the same mass bin. Only these are used in step 12,
because a crowded peak cannot be matched reliably between files. They
can optionally be the only peaks the mass tolerances are measured on,
which is the default; see [Tolerances are measured on peak-like
zones](#tolerances-are-measured-on-peak-like-zones).

### Step 10. Discard unreliable peaks

Steps 3 to 9 repeat for every bin in every file, which typically yields
several thousand measured peaks per file. `aggregate_files()` pools them
and applies a threshold to the ppm measurements. Peaks whose mass trace
is too scattered are noise rather than signal, and would otherwise
inflate the mass tolerance.

The threshold is taken from the pooled ppm values, at the 95th
percentile of the lowest 97 percent. It can also be set directly with
`ppm_cutoff`.

### Step 11. Trim the threshold measurements

A threshold is summarised by its minimum, so a single unusual peak could
determine it. `aggregate_files()` discards the most extreme 3 percent
from that end of each threshold distribution (`noise`, `width_scans`,
`sn`, `height`). The tolerance distributions (`ppm`, `ppm_step`,
`mz_diff`, `width_seconds`) are left whole, because they are summarised
at a quantile rather than at an extreme, and trimming first would
compose with it. Under `legacy = TRUE` every distribution is trimmed, as
in the original.

`width_seconds` keeps every peak of at least 5 scans whose base width
was measured, isolated or not, and drops any wider than `isolation_gap`
(300 seconds). Those are baseline plateaus lasting many minutes, not
peaks, about 1% of the measured widths on lipidomics and HILIC runs.

### Step 12. Measure instrument drift

Given two or more files, `match_zoi_across_files()` pairs the isolated
peaks from step 9 across files, using a window of 0.015 Da and 30
seconds around each peak in the first file.
`estimate_instrument_shift()` then calculates, for each matched peak,
the range of its m/z and the range of its retention time across the
files. These describe how far the instrument drifts between injections.

### Output

`paramounter()` runs all of the above and returns a
`universal_parameters` object. It holds one distribution of measurements
per quantity, together with the files and settings used. The `summary`
property tabulates them, and `plot()` draws a histogram of each.

| quantity | what it describes |
|----|----|
| `ppm`, `mz_diff` | mass accuracy, relative and absolute |
| `ppm_step` | the largest step of a mass trace from its running mean, what `CentWave` tests |
| `noise` | noise floor across mass bins |
| `width_seconds`, `width_scans` | chromatographic peak width |
| `sn` | signal-to-noise ratio |
| `height` | peak intensity |
| `mass_shift`, `rt_shift` | instrument drift between files |
| `scan_interval` | each file’s mean MS1 scan interval |

## Converting to software parameters

`to_xcms()`, `to_msdial()`, and `to_mzmine()` convert the measurements
into settings. Each distribution collapses to a single value taken from
one end of it, according to the role the parameter plays.

A tolerance is set from the upper end, so that it is wide enough to
accommodate the worst-behaved genuine peak. Those that govern how a peak
is built are drawn from `tolerance_quantile` rather than from the
maximum, because a single noise-limited measurement should not widen the
tolerance for every peak in the file. The drift between files is drawn
from the maximum, and serves only the grouping that comes before
alignment; the final grouping is measured on the aligned peaks instead
(see below).

| measurement | xcms parameter | taken from |
|----|----|----|
| `ppm_step` | `ppm` | `tolerance_quantile` |
| `width_seconds` | `peakwidth` | `1 - tolerance_quantile` and `width_quantile` |
| `scan_interval` | the floor of `peakwidth`’s lower bound, 12 scans | the median |
| `mass_shift` | `binSize` for grouping before alignment | the largest value |
| `rt_shift` | `bw` for grouping before alignment | the largest value |

Under `legacy = TRUE` every tolerance is the maximum, as in the original
method.

A threshold is set from the minimum, so that it is low enough to retain
the weakest genuine peak.

| measurement            | xcms parameter                                |
|------------------------|-----------------------------------------------|
| smallest `noise`       | `noise` and the intensity part of `prefilter` |
| smallest `width_scans` | the scan-count part of `prefilter`            |
| smallest `sn`          | `snthresh`, with a floor of 3                 |
| smallest `height`      | minimum peak height for MS-DIAL and MZmine    |

The peak-width bounds are the 5th and 90th percentiles of the base
widths, rounded outwards. On plasma lipids they came out at 6-57 seconds
(positive mode) and 4-63 (negative), and both ends were checked in
`CentWave`. The upper bound does not need to reach the widest peak:
anywhere from 33 to 90 seconds, past the widest lipid’s base, it changed
no known lipid’s integration, but runtime grew with it, to 2.7 times at
90 seconds. It is drawn at the 90th percentile rather than the
tolerances’ 95th, because the top of the distribution holds zones that
span two peaks: on lipids and HILIC metabolites the 95th ran 1.4-1.7
times as long as the 90th and integrated no known compound better. The
lower bound does matter. At 4 seconds instead of 6, the narrowest
negative-mode lipids were integrated to 83-95% of their area instead of
54-60%, while wide peaks split into pieces that kept their area between
them, which merging neighbouring peaks repairs.

For xcms the lower bound is also at least 12 MS1 scans: twelve times the
median of each file’s mean scan interval, rounded up to 0.1 seconds.
`CentWave` works in scans. It turns the lower bound into its smallest
wavelet scale, the bound over the scan interval, halved and rounded, and
below a scale of 6 the extra small wavelets only split peaks. Every data
set checked lost repeatable features there, whatever its scan rate:
plasma lipids at 0.4 and 0.8 seconds per MS1 scan lost 9% and 11% of the
features repeating within 30% RSD, HILIC metabolites at 1.2 seconds
22-24%, and the urine Q-TOF data at 2.8 seconds 35%. On those lipids the
floor raises the bound from 4 to 4.6 seconds and from 6 to 9.5, and on
the urine data from 9 to 33.9. The HILIC percentiles, 20 and 27 seconds,
already lie above it, which keeps their tailing peaks whole. MS-DIAL and
MZmine keep the percentile.

Under `legacy = TRUE` the bounds are the original’s: the smallest width
rounded up plus 4 and the largest rounded up plus 5. Its special case
for broad peaks applies too: when the largest width exceeds 35 seconds
and peaks are tall relative to their width, the range becomes 0 to the
largest width rounded up plus 7, halved. It is not applied by default,
because a lower bound of zero asks `CentWave` for peaks of no width and
the height-to-width constant it tests was calibrated on Bruker Q-TOF
counts.

### Grouping is measured after alignment

`bw` and `binSize` for the final grouping are not taken from the raw
files. They are consumed by `groupChromPeaks()`, which runs after
detection *and* after retention time alignment, and what they have to
match is the spread one ion’s peaks still have once alignment is done.
No raw file can show that. The drift paramounter measures between raw
files is the spread *before* alignment, and grouping at it merges
co-eluting species: on a plasma lipidomics study of 216 injections it
gave `bw` 7.2 seconds where the residual drift after alignment was 4.8,
and 32% of features held peaks spread over more than 20 seconds.

So `to_xcms()` is called a second time, on the aligned `XcmsExperiment`,
and measures the grouping from its peaks:

- It groups up to 30 injections (or `samples`) once, at a deliberately
  wide window, and keeps the features that are plainly one ion: found in
  at least 70% of the injections, and never twice in one. This is one
  reason to merge split peaks first: a peak found in two pieces counts
  as twice.
- The m/z window is twice the `tolerance_quantile` of those features’
  m/z range. The factor of two is not a fit: xcms slices the m/z axis in
  half-steps of the window, so an ion needs a window twice its range to
  land in one slice. When the range grows with m/z, as on an Orbitrap or
  a Q-TOF, the window is set in ppm on a 0.5 mDa floor; otherwise it is
  a fixed `binSize`.
- `bw` is six times the median retention time SD of those features. The
  median is used because the upper tail of the SD grows with the number
  of injections measured.

This takes one grouping pass. A message reports what was measured. The
drift-based `group` from the first call is still used, but only for the
grouping that peak-group alignment anchors on, before any alignment has
happened.

On the four arms of a fasting study (HILIC and reversed-phase Orbitrap,
both polarities), the grouping measured on each arm’s 23-28 pooled QC
injections was scored on those injections against the windows the study
had found by sweeping, and against what 0.2.0 gave. *Well-found* counts
features present in at least 70% of the pools; *doubled*, features
holding two peaks from one pool in at least half the pools they appear
in; *two ions*, doubled features whose two peaks differ consistently in
m/z.

| arm | measured | swept | well-found, measured / swept / 0.2.0 | doubled | two ions |
|----|----|----|----|----|----|
| HILIC pos | 0.5 mDa + 8.2 ppm, 11.9 s | 3 mDa, 15 s | 3,301 / 3,258 / 3,055 | 154 / 263 | 1 / 3 |
| HILIC neg | 0.5 mDa + 7.2 ppm, 12.1 s | 3 mDa, 15 s | 3,831 / 3,832 / 3,560 | 252 / 358 | 0 / 4 |
| lipid pos | 0.5 mDa + 9.5 ppm, 3.8 s | 0.5 mDa + 12 ppm, 4 s | 17,035 / 17,100 / 16,620 | 342 / 397 | 3 / 6 |
| lipid neg | 0.5 mDa + 9.7 ppm, 4.6 s | 0.5 mDa + 12 ppm, 4 s | 8,234 / 8,222 / 5,696 | 221 / 148 | 3 / 1 |

The measured grouping was never more than 0.4% below the swept
well-found count, and above it in two arms, with fewer doubled features
over the four together; 0.2.0 lost 3-31%. The factor of six for `bw` was
calibrated on these arms; it is the only multiple tried that held all
four within 0.5%. Measuring took one grouping pass: 35 seconds for a
HILIC arm (about 160,000 peaks), 1.5 and 4 minutes for the lipid arms
(440,000 and 720,000).

Alignment itself uses peak groups (`PeakGroupsParam`), anchored on
features found in 90% of the injections or of `samples`. On the shipped
urine data Obiwarp made the alignment worse: the median retention time
SD of one ion across the five injections went from 1.13 seconds
unaligned to 2.01 seconds, where peak groups brought it to 1.04.

## Usage

The package ships five urine data files, which the examples below use.
Point `list.files()` at your own directory to analyse your own data.

``` r
library(paramounter)

files <- list.files(
  system.file("extdata", package = "paramounter"),
  pattern = "\\.mzXML$",
  full.names = TRUE
)

params <- paramounter(files)

params@summary
plot(params)
```

`to_xcms()` returns the parameter objects an xcms workflow needs, ready
to pass to the corresponding functions. It is called twice: once before
processing, and again on the aligned data, where it measures the final
grouping (see [Grouping is measured after
alignment](#grouping-is-measured-after-alignment)). Here `data` is an
`XcmsExperiment` of every injection in the study, `qc` the indices of
its pooled QC injections, and `groups` its injection classes, one per
injection (such as `sampleData(data)$type`). Both calls take `groups`
because with one sample group a feature must be found in half of all
injections, so one carried only by the pools or by one arm of the study
is dropped.

``` r
xp <- to_xcms(params, samples = qc, sample_groups = groups)

data <- xcms::findChromPeaks(data, xp$chrom_peaks)
data <- xcms::refineChromPeaks(data, xp$merge) # join split peaks
data <- xcms::groupChromPeaks(data, xp$group) # anchors for alignment
data <- xcms::adjustRtime(data, xp$retention)

# grouping measured on the aligned peaks
xp <- to_xcms(params, data, samples = qc, sample_groups = groups)
data <- xcms::groupChromPeaks(data, xp$group)
```

`xp$merge` joins the pieces `CentWave` splits a peak into, which overlap
or sit within a few seconds of each other: without it, 62% of the known
lipids of a negative-mode plasma lipidomics study came out in more than
one piece. A split peak also counts as a feature found twice in one
injection, which the grouping measurement leaves out. Its `expandRt` (4
seconds) and `minProp` (0.75) are that study’s settings, not measured.
Merging takes time: about an hour for 220 lipid injections on six cores.

`samples` is optional. Without it, alignment uses every injection and
grouping is measured on up to 30 injections spread evenly through
`data`.

Two or more files are required to measure instrument drift. With a
single file the `mass_shift` and `rt_shift` distributions are empty,
`to_xcms()` issues a warning, and the grouping before alignment falls
back to defaults.

`to_msdial()` and `to_mzmine()` return a table of parameter names and
values, which are entered into those programs manually. Their alignment
tolerances are the `tolerance_quantile` of the drift between files, not
its largest value, and are not doubled as `binSize` is: both programs
match a peak within the tolerance either side of one of the feature’s
own peaks, so a window as wide as the feature’s spread is enough.

### Settings

Every setting is held in a `pm_config` object, which is passed to
`paramounter()`. The numeric settings follow the published method.

``` r
pm_config(
  bin_width = 0.05,          # width of the mass bins, in Da
  smooth_half_window = 0,    # smoothing applied to each chromatogram
  ppm_cutoff = NULL,         # NULL determines the cutoff from the data
  isolation_gap = 300,       # seconds of separation required by step 9
  match_mz_tol = 0.015,      # matching window used by step 12
  match_rt_tol = 30,
  trim = 0.97,               # kept from each threshold distribution
  tolerance_quantile = 0.95, # taken from each tolerance distribution
  width_quantile = 0.9,      # ...but the upper peakwidth bound from this one
  tolerance_isolated = TRUE, # measure tolerances on isolated zones only
  tolerance_min_scans = 5,   # ...and only on zones at least this many scans wide
  width_noise_margin = 3,    # widths only where 5% of the top clears 3x the noise
  legacy = FALSE
)
```

### Checking the parameters before you use them

Every parameter is drawn from one end of a measured distribution. When
the distribution is tight, that value is representative. When it has a
long tail, the value is set by the worst-measured peaks in the file
rather than by what the instrument can do.

`check_estimates()` shows the gap:

``` r
check_estimates(params)
#>        quantity      kind     estimate       median    ratio
#> 8        height threshold 4.580000e+02 2.194000e+03 4.790393
#> 9            sn threshold 3.003043e+00 1.248790e+01 4.158415
#> 6         noise threshold 2.980000e+02 4.640000e+02 1.557047
#> 7   width_scans threshold 2.000000e+00 3.000000e+00 1.500000
#> 2       mz_diff tolerance 1.000000e-02 1.470259e-03 4.147916
#> 3 width_seconds tolerance 7.800000e+01 2.038481e+01 3.826379
#> 1           ppm tolerance 1.300000e+01 4.993149e+00 2.603567
#> 5      rt_shift tolerance 4.944000e+00 2.358000e+00 2.096692
#> 4    mass_shift tolerance 3.484821e-03 1.970977e-03 1.768067
```

`ratio` is how many times further from the median the parameter sits.
Read the `kind` column before acting on a large one, because the two
kinds fail differently.

A **tolerance** decides how a peak is built. Setting it too loosely
cannot be undone later. On an Orbitrap dataset, a `ppm` of 46 instead of
10 found twice as many chromatographic peaks and ended up with *fewer*
features, because the extra detections did not survive grouping. Lower
`tolerance_quantile` if you see a large ratio here.

For `mz_diff` the ratio is taken before the estimate is rounded up to
0.01 Da. That rounding, kept from the original, would on its own put an
Orbitrap’s estimate 10-34 times above the median. The rounded value is
the one MS-DIAL and MZmine receive.

A **threshold** decides how many candidates pass. Setting it loosely
only adds candidates, and your own quality control removes the ones that
do not reproduce. A large ratio here is the method working as intended.
Tightening these has been measured to discard real features, so leave
them alone unless your own data says otherwise.

### Tolerances are measured on peak-like zones

Lowering `tolerance_quantile` helps when a tolerance is set by a tail of
poorly measured peaks. It cannot help when the bulk of the distribution
is poor, which happens when most measured zones are not chromatographic
peaks at all. On both Orbitrap studies behind this package that was the
case, so by default the tolerances are measured only on zones that look
like peaks.

On a polarity-switching HILIC Orbitrap run, with 1.2 seconds between
scans of one polarity, the median zone was 2 scans wide and only 230 of
27,654 zones were isolated. The 95th-percentile `ppm` was 45 in every
intensity decile, so no quantile rescued it. The upper peak-width bound
came out at 27 seconds, below the median width of a real peak on that
column (about 25 seconds), so `CentWave` split broad peaks. A third of
the integrations of known metabolites came out at a fraction of their
true area.

`tolerance_isolated` and `tolerance_min_scans` restrict the tolerance
distributions to zones that are chromatographic peaks: no neighbour in
the mass bin within `isolation_gap`, and at least that many scans wide
(5 by default). On the same file, isolated zones of 5 or more scans gave
a 95th-percentile `ppm` of 2.7 and peak widths from 5 to 104 seconds.
Both conditions are needed there: the isolated zones alone still had a
95th-percentile `ppm` of 30, because an isolated 2-scan blip is still a
blip.

`tolerance_min_scans` also applies to the zones matched across files for
`mass_shift` and `rt_shift`, since grouping `binSize` and `bw` come from
their largest values. On a four-pool HILIC run of culture medium, one
isolated 2-scan blip matched in every pool set `binSize` to 0.0026 when
the other 12 matches spanned at most 0.0005; with the scan minimum it
was 0.0005.

On a reversed-phase Orbitrap lipidomics study of human plasma (216
positive and 225 negative injections) the unrestricted zones were blips
too, with a median of 3 scans. They gave `ppm` 8 and 10 and, in negative
mode, a `peakwidth` of 5-13 seconds, which would cut every real
negative-mode peak (24-64 seconds at the base). The peak-like zones gave
5 ppm in both polarities. Measured on 22 abundant plasma lipids, a 5 ppm
window kept at least 99.2% of every peak’s area.

Peak widths are the exception, because isolation picks the wrong peaks
on a crowded run. On the HILIC column nearly every real peak has a
neighbour within five minutes, so the isolated zones were the void and
the column wash, and the lower `peakwidth` bound came out at 9-14
seconds against 20-29 for the narrowest known metabolites. Peak widths
are taken instead from every zone of at least 5 scans whose base can be
measured: 5% of its height at least `width_noise_margin` (3) times its
bin’s noise cutoff. Below that a small peak sinks into the noise before
its real base. A compound’s M+1 isotope, its own peak shape at a few
percent of the height, measured a quarter to a half of the main peak’s
base width there, and all of it from three times above. With this rule
the lower bound came within 2 seconds of the narrowest known compounds’
on both columns in both polarities.

The thresholds still use every zone, following the rule above. To
measure on every zone, as 0.2.0 did:

``` r
params <- paramounter(files, pm_config(tolerance_isolated = FALSE, tolerance_min_scans = 1))
```

### `ppm` is what `CentWave` tests

`CentWave` adds a centroid to a mass trace only if it lies within `ppm`
of the trace’s running mean m/z, the mean of the centroids before it,
and closes the trace at the first scan without one. So `ppm` is drawn
from each zone’s largest step from its running mean (`ppm_step`), not
from two standard deviations of its masses, which the original measures
and which still sets the ppm cutoff in step 10. On real traces two
standard deviations fall short of the step, and more the longer the
trace. On the lipid study’s negative mode they gave 4 ppm where the step
gave 5, and at 4 the traces that wander were cut short: 5% fewer
features repeated within 30% RSD across batches, with the known lipids
unchanged. `check_estimates()` reads the `ppm` row against the step’s
median.

The step is measured along the walk of step 7, which stops at the noise
cutoff, while a `CentWave` trace runs on down to `noise`. It is a lower
bound on what a trace meets at its weak edges, so check
`check_estimates()` when the value comes out very small.

### Reproducing the original exactly

`legacy` controls whether the package applies its corrections to the
original implementation or reproduces it exactly.

| behaviour | `legacy = FALSE` (default) | `legacy = TRUE` |
|----|----|----|
| peak width in seconds | the base width, at 5% of the top | the span above noise |
| peak width in scans | counts the scans spanned | counts one scan too many |
| a peak counts as isolated when | both neighbours are distant | only the following peak is distant |
| matching peaks across files | takes the closest candidate | takes the first candidate in the window |
| mass tolerances | a quantile of the distribution | the largest value measured |
| `ppm` drawn from | the largest step from the running mean | two standard deviations |
| `peakwidth` | the 5th and 90th percentiles, and for xcms at least 12 MS1 scans | smallest + 4 to largest + 5 seconds |
| zones the tolerances are measured on | isolated zones of at least 5 scans, unless `tolerance_isolated` or `tolerance_min_scans` is changed; peak widths on every zone of at least 5 scans whose 5% level clears 3 times the noise | every zone |
| very wide peaks | no special case | halves the upper bound, drops the lower bound to zero |
| peak edges for xcms (`integrate`) | `2`, on the raw trace, which keeps tails | `1`, on the wavelet |
| merging split peaks for xcms | `to_xcms()$merge`, for `refineChromPeaks()` | no merge |
| grouping bandwidth for xcms, before alignment | taken from the measured drift | fixed at 5 |
| retention time alignment for xcms | peak groups (`PeakGroupsParam`) | Obiwarp, `binSize = 1` |
| grouping after alignment, `to_xcms(params, data)` | measured on the aligned peaks | not available |

The default is `FALSE`: the corrections are applied unless you ask for
the original. Set `legacy = TRUE` when you want to compare against
published results, as the next section does.

## Reproducing the published results

The five files shipped with the package are the urine samples
distributed with the original tool. They were acquired on a Bruker maXis
impact Q-TOF in positive mode with reversed-phase chromatography, and
each contains 633 MS1 scans.

The call below sets `legacy = TRUE`, since the point here is to match
the original. For a real analysis leave it at its default.

``` r
library(paramounter)

files <- list.files(
  system.file("extdata", package = "paramounter"),
  pattern = "\\.mzXML$",
  full.names = TRUE
)

params <- paramounter(files, pm_config(ppm_cutoff = 30, legacy = TRUE))
params@summary
#>         quantity     n          min          max         mean       median
#> 1            ppm 31562 9.240483e-04 2.998456e+01 7.281215e+00 5.664132e+00
#> 2       ppm_step     0           NA           NA           NA           NA
#> 3        mz_diff 30615 1.186609e-07 1.006612e-02 2.160142e-03 1.466130e-03
#> 4          noise 69643 2.980000e+02 3.306000e+03 6.319643e+02 4.640000e+02
#> 5  width_seconds 30615 3.030000e-01 4.924200e+01 7.948537e+00 5.831000e+00
#> 6    width_scans 30615 3.000000e+00 1.900000e+01 4.685416e+00 4.000000e+00
#> 7             sn 30589 2.931752e+00 1.256760e+05 8.544820e+01 1.329299e+01
#> 8         height 30615 4.320000e+02 1.206633e+06 7.956341e+03 2.072000e+03
#> 9     mass_shift    92 3.570680e-04 7.080611e-03 2.020099e-03 1.661789e-03
#> 10      rt_shift    92 7.790000e-01 1.814500e+01 3.548435e+00 2.839000e+00
#> 11 scan_interval     0           NA           NA           NA           NA
```

``` r
to_xcms(params)$chrom_peaks
#> Object of class:  CentWaveParam 
#>  Parameters:
#>  - ppm: [1] 30
#>  - peakwidth: [1]  0.0 28.5
#>  - snthresh: [1] 3
#>  - prefilter: [1]   3 298
#>  - mzCenterFun: [1] "wMean"
#>  - integrate: [1] 1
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

Eleven of the twelve values published for this dataset are reproduced
exactly.

| parameter   | published | paramounter |
|-------------|-----------|-------------|
| `ppm`       | 30        | 30          |
| `peakwidth` | 0, 28.5   | 0, 28.5     |
| `mzdiff`    | −0.01     | −0.01       |
| `snthresh`  | 3         | 3           |
| `integrate` | 1         | 1           |
| `prefilter` | 3, 298    | 3, 298      |
| `noise`     | 298       | 298         |
| `bw`        | 5         | 5           |
| `minfrac`   | 0.5       | 0.5         |
| `minsamp`   | 1         | 1           |
| `max`       | 100       | 100         |
| `mzwid`     | 0.006     | 0.007       |

The ppm cutoff is supplied directly in the call above rather than
determined from the data. The original implementation requires the user
to read this number from a plot and type it into the second half of the
analysis. The published value of 30 was obtained that way. Left to
determine the cutoff itself, this package calculates 32.4 and reports a
`ppm` of 33.

The remaining difference concerns `mzwid`, the mass window used to group
peaks between samples. It is set from the largest instrument mass drift
measured in step 12. One of the 95 matched peaks is paired incorrectly.
A peak at m/z 481.12942 in the first file is matched to a peak at
481.118316 in the fifth, 11 mDa away, although a peak at 481.128420 lies
1 mDa away in the same window. The original takes the first candidate
found in the matching window rather than the closest, which is what
`legacy = TRUE` reproduces here. The incorrect pairing raises the
measured drift from 0.0058 to 0.0071.

Correcting the matching rule on its own would give exactly the published
0.006, but the default `legacy = FALSE` does not recover it: that
setting also changes which peaks qualify as isolated in step 9, which
rebuilds the set of measured peaks and lands back at 0.0071. So no
single setting reproduces all twelve values at once. Eleven of twelve
under `legacy = TRUE` is the honest ceiling, and the reason for the
twelfth is understood. Why the original authors’ own run avoided the
mis-pairing is not recoverable: it depends on the order of peaks within
the matching window, which their published output does not record.

## Citation

Please cite the original method.

> Guo J, Huan T. Mechanistic Understanding of the Discrepancies between
> Common Peak Picking Algorithms in Liquid Chromatography–Mass
> Spectrometry-Based Metabolomics. *Analytical Chemistry* 2022, 94(13),
> 4260–4268.
