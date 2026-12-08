# Changelog

## paramounter (development version)

### Breaking changes

- **`legacy` is gone.**
  [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  no longer takes it, and the internal step functions no longer take
  `legacy_scan_count`, `legacy_isolation`, `legacy_first_match` or
  `legacy_walk`. The corrected behaviour, the default since 0.1.0, is
  now the only one, and its output is unchanged: on the shipped urine
  files and three fasting-study files, every per-zone measurement,
  distribution and translated parameter is identical to 0.5.0’s default.
  To reproduce the original end to end, as for Table S-7 of the paper,
  install 0.5.0 (`pak::pak("wmoldham/paramounter@v0.5.0")`) and pass
  `pm_config(legacy = TRUE)`. A `universal_parameters` saved by an
  earlier version carries a `pm_config` with `legacy`: run
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  again.

- The README’s table of differences from the original is replaced by a
  list of the improvements on the published method and the reason for
  each.

- The tests no longer carry copies of the original’s code. Each step is
  tested against answers known by construction: hand-worked cases,
  synthetic peaks of known m/z, width and spread, and distributions with
  worked-out quantiles. Each behaviour of the original that the package
  replaced was restored in a scratch copy and failed them. A new test
  pins the output on two of the shipped urine files.

- [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  no longer need a `height` distribution to report `peakwidth`, which
  only the original’s wide-peak branch read. Their missing-measurement
  error names `width_seconds` rather than `width_seconds/height`.

## paramounter 0.5.0

### Changed

- **[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)’s
  lower `peakwidth` bound is at least 12 MS1 scans.** `CentWave` works
  in scans: it turns the lower bound into its smallest wavelet scale,
  `round(lower / mean(diff(rtime)) / 2)` in each file, and below a scale
  of 6 the extra small wavelets only split peaks. Set by the 5th
  percentile of base widths alone, the bound landed below 6 on the
  fasting plasma lipids (scale 5 in negative mode at 0.37 s per MS1
  scan, 4 in positive at 0.78 s) and on the urine Q-TOF data (2, at 2.8
  s), and each found fewer features repeating within 30% RSD than at
  scale 6: 9%, 11% and 35% fewer. The bound is now the larger of that
  percentile and twelve times the median of each file’s mean MS1 scan
  interval, rounded up to 0.1 s: lipid negative mode 4 to 4.6 s,
  positive 6 to 9.5 s, urine 9 to 33.9 s, each at scale 6. Tested at
  4.5-5 s and 9-10 s, the lipids found 8-13% more repeatable features
  with the known lipids integrated as well as before, and urine at 34 s
  53% more, not by joining peaks: features holding two peaks found apart
  at 9 s are 7% of its repeatable features. The HILIC polar arms, at 1.2
  s per scan, keep their percentile (20 and 27 s), which lies above the
  floor and keeps their tailing peaks whole. The intervals are a new
  per-file distribution, `scan_interval`, marked at its median by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). MS-DIAL and
  MZmine keep the percentile, and `legacy = TRUE` measures no interval
  and applies no floor. A `universal_parameters` saved by an earlier
  version has no `scan_interval` and gets no floor: run
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  again.

- **`ppm` is drawn from what `CentWave` tests: each zone’s largest step
  from its running mean.** `CentWave` adds a centroid to a trace only if
  it lies within `ppm` of the mean m/z of the centroids before it, and
  closes the trace at the first scan without one. The estimate was drawn
  from 2 SD of each zone’s masses, which on real traces falls short of
  that step, and more the longer the trace. On the fasting negative-mode
  lipids the 95th percentile of 2 SD was 3.51 ppm (emitted 4) and that
  of the step 4.00 (5); at 4, `CentWave` cut the traces that wander
  short, and on the 28 pools 5,188 features repeated within 30% batch
  RSD against 5,483 at 5, with the known lipids unchanged. The step is a
  new distribution, `ppm_step`, measured on the same tolerance zones,
  and `max_ppm` is its `tolerance_quantile`, rounded up: the `ppm` of
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)’s
  detection and merge, the grouping measurement’s seed window (four
  times it), and MZmine’s chromatogram builder. `ppm` stays 2 SD and
  still sets the ppm cutoff.
  [`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
  reads the `ppm` row against the step’s median. `legacy = TRUE`
  measures no step and draws `ppm` from 2 SD as before. Across the five
  data sets checked, `ppm` went from 11 to 13 on the urine Q-TOF and
  from 4 to 5 on both fasting lipid polarities, and stayed at 3 on both
  polar HILIC polarities. Where it moved, more features repeated at an
  unchanged or lower median RSD: on the lipid positive-mode pools 12,154
  within 30% batch RSD against 11,782, and on the urine replicates 1,860
  within 30% RSD against 1,711. A `universal_parameters` saved by an
  earlier version has no `ppm_step`: run
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  again.

- **[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  returns `merge`, and the README merges split peaks.** At the emitted
  `peakwidth`, `CentWave` finds many peaks in pieces, overlapping or
  within a few seconds, a fraction of a ppm apart, and nothing in the
  workflow joined them. On the fasting lipids, 25% (positive) and 62%
  (negative) of known lipids came out in pieces, and the features
  holding two peaks from one injection numbered 1,440 and 5,711, against
  the hand-tuned arms’ 275 and 83. The pieces also starved the grouping
  measurement, which keeps only features never twice in one injection:
  negative mode’s window rested on 311 of 9,753. `merge` is a
  `MergeNeighboringPeaksParam(expandRt = 4, ppm = <the detection ppm>, minProp = 0.75)`,
  the arms’ settings, and the README runs
  `refineChromPeaks(data, xp$merge)` after `findChromPeaks()`. With it,
  positive mode matched its arm (17,029 features well found in the pools
  against 17,037; 240 doubled against 275), and negative mode’s window
  was measured on 2,524 features. The merge is slow: about an hour per
  lipid arm on six cores. `legacy = TRUE` returns no `merge`: the
  original has none.

- **A zone’s walk stops at a scan without its ion.** Where the ion had
  no centroid at a scan but another ion in its 0.05 Da bin did, the walk
  took the other ion’s centroid and walked on along it. It now stops
  there, as it does at an empty bin, at a centroid farther from the ion
  than half the narrowest separation at which the file resolves two ions
  (the 1st percentile of the gaps between neighbouring centroids in a
  scan: 23 ppm on the urine Q-TOF, 7-14 ppm on the fasting Orbitraps).
  No fixed ppm would do: a Q-TOF ion’s own scatter reaches past where an
  Orbitrap’s neighbours begin. On the five datasets checked, 2-35% fewer
  zones were measured, nearly all of them 2-4 scans wide, and the
  tolerance zones lost at most 3%. The `ppm` estimate fell 2-18%: urine
  14 to 11, the fasting lipids 5 to 4, polar unchanged at 3. On the
  fasting lipids (positive mode) the feature that had set the
  pre-alignment `binSize` to 4.58 mDa is gone, giving 2.14 mDa.
  `legacy = TRUE` walks as before.

- **The shift distributions are kept whole outside `legacy`.** They were
  trimmed of their top 3%, so the alignment tolerances of
  [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  sat near the 0.92 quantile rather than the 0.95. The anchor grouping
  before alignment still reads the trimmed maximum, so
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  is unchanged by this. Only a run matching 17 or more features across
  files sees a difference.

- **[`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
  reads the `mz_diff` ratio before rounding.** The estimate is rounded
  up to 0.01 Da, the original’s MS-DIAL rule, so on the fasting
  Orbitraps the ratio came out at 10-34, the largest of any tolerance,
  and no `tolerance_quantile` could lower it. It is now the unrounded
  `tolerance_quantile` (the maximum under `legacy`) over the median: 6.8
  to 4.1 on the urine demo. The `estimate` column and what
  [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  emit are unchanged.

### Fixes

- **[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  stops early when `sample_groups` is needed and missing.** Its default
  `sampleGroups` has one entry per measured file, so on a study with
  more injections xcms’s first `groupChromPeaks()` stopped (“Sample
  indices in ‘peaks’ are larger than there are sample groups”), after
  peak detection had already run on every injection. This happened on
  all four fasting arms. Without `data`,
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  now errors, naming `sample_groups`, when `samples` reaches past the
  measured files and `sample_groups` is not given. The README and the
  examples pass `sample_groups` to both calls: with one group a feature
  must be found in half of all injections, and on the fasting arms
  grouping by injection type kept 8-18% more features well found in the
  pools, with the study samples unchanged.

## paramounter 0.4.0

### Changed

- **[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  emits `integrate = 2`.** `CentWave` then places each peak’s edges on
  the raw trace rather than by descending the wavelet coefficients,
  which cut the tails off tailing peaks. On HILIC polar metabolites the
  largest merged piece of a known compound covered a median 62-67% of
  its tail under `1` and all of it under `2`; on reversed-phase plasma
  lipids, 0.89 and 1.00 in negative mode, with no more splits and the
  area RSD across pooled QCs within 1.5 points. The cost is a few
  percent of baseline in the area of tall peaks, whose edges now run
  down to it. `legacy = TRUE` keeps `1`, which part 2 of the original
  printed and Table S-7 lists; the original’s demo `XCMS.R` used `2`.

- **`peakwidth` is measured on the peak, not on the part of it above
  noise.** A zone’s width was the span of the walk out from its apex,
  which stops where the bin falls below its noise cutoff, so it grew
  with the peak’s height and left out the base. It is now the base width
  at 5% of the apex, on the most intense centroid in the bin at each
  scan, with each edge interpolated between scans. A Gaussian peak
  measures 4.9 sigma at every height. On 74 known plasma lipids
  (reversed-phase Orbitrap) the new width was a median 1.03 times their
  measured base width; the old one was 2.21 times. A zone whose base is
  not reached within one scan of it, because the base lies in the noise
  or against a neighbour, is not measured, and a zone wider than
  `isolation_gap` is taken for a baseline plateau and left out.

- **The `peakwidth` bounds are the 0.05 and 0.9 quantiles of the base
  widths** (`1 - tolerance_quantile` and `width_quantile`, new in
  [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)),
  rounded outwards, in place of the narrowest width plus 4 s and the
  95th percentile plus 5 s. The single narrowest zone no longer sets the
  lower bound. On the plasma lipids this gave 6-57 s (positive mode) and
  4-63 s (negative) where 0.3.1 gave 6-30 and 6-33, on HILIC polar
  metabolites 27-121 s and 18-93 s, and on the shipped urine data 9-78 s
  where 0.3.1 gave 13-53. In `CentWave` a lower 4 s rather than 6 s took
  the narrowest negative-mode lipids from 54-60% of their area
  integrated to 83-95%.

  The upper bound sits below the tolerances’ 0.95 for two reasons. The
  top of the width distribution is not the widest peaks: a fifth of the
  measured zones hold two resolved peaks at one mass, spanned as one.
  And `CentWave` needs less than the widest peak: of 329 known lipid and
  polar compound-files, the area integrated changed for 7 between the
  75th, 90th and 95th percentiles, three of which needed the 90th. The
  95th ran 1.4-1.7 times as long as the 90th, as `CentWave` transforms
  every mass trace at more wavelet scales the higher the bound, and
  found more duplicate peaks.

  `width_scans`, which sets `prefilter`’s scan count and MS-DIAL’s
  minimum peak width, is unchanged. `legacy = TRUE` still uses the
  original’s width and bounds and reproduces Table S-7 as before.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) marks the
  peak-width distribution at both quantiles.

- **Peak widths come from every peak whose base can be measured, not
  from the isolated ones.** A base width is measured only where 5% of
  the peak’s height is at least `width_noise_margin` (new in
  [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md),
  default 3) times its bin’s noise cutoff. Below that a small peak’s
  trace sinks into the noise before its real base and measures too
  narrow: on polar Orbitrap data a compound’s M+1 isotope measured
  0.22-0.51 of its main peak’s base width there, and 0.92-1.00 from
  three times above. Isolation no longer picks the widths. On HILIC
  nearly every real peak has a neighbour within `isolation_gap`, so the
  isolated zones were the void and the column wash, and the lower bound
  came out at 9-14 s where the narrowest known metabolites were 20-29 s
  wide at the base. With the margin, the lower bound came within 2 s of
  the 5th percentile of the known compounds’ base widths in all four
  fasting arms (reversed-phase lipids and HILIC polar metabolites, both
  polarities): 6, 4, 27 and 18 s against 5, 4, 29 and 20.
  `tolerance_isolated` now applies to `ppm` and `mz_diff` only. On HILIC
  `CentWave` still misses 12-18% of reproducible small peaks at these
  lower bounds, because it sees a small peak’s width above the noise,
  not its real width; on the lipids nothing measurable is lost.

- **The mass that ends a zone’s walk no longer counts toward its
  tolerance.** The walk out from a zone’s apex stops when the m/z it
  collects fails a Tukey test, which marks a neighbouring peak, but the
  original kept that mass among the zone’s masses, where it is the most
  extreme value and widens `ppm` and `mz_diff`. It is now dropped.
  `legacy = TRUE` keeps it.

- **The walk’s noise test reads the ion being measured, not its whole
  bin.** It stopped where the *mean* of every centroid in the 0.05 Da
  bin fell below the noise cutoff, so a second ion in the bin moved the
  edge: weak ones closed the walk early, strong ones held it open. It
  now reads the intensity of the centroid it collects. `legacy = TRUE`
  keeps the mean.

  Together, on the shipped urine data and the fasting pooled QCs, 3-11%
  more zones are measured, mostly 2-3 scans wide, whose walk the bin’s
  mean had stopped at the apex, and 6-22% of the rest change `ppm`,
  58-70% of them downwards. The tolerance zones barely move: their
  95th-percentile `ppm` fell 1.5-10% (urine 13.6 to 13.1; polar negative
  3.27 to 2.96, so `ppm` 4 to 3 there). `peakwidth` moved by at most a
  second, `snthresh` by at most 0.23 (lipid negative 3.70 to 3.47), and
  `noise` and `prefilter` not at all.

- **MS-DIAL’s and MZmine’s alignment tolerances are the shifts’
  `tolerance_quantile`, not their maximum.** A maximum moves with the
  number of features matched: on the fasting lipid pools (positive mode)
  one feature of 75 set 4.58 mDa, where the 95th percentile is 1.29 mDa.
  Unlike xcms’s `binSize` they are not doubled. Both tools match a peak
  within the tolerance either side of one of the feature’s own peaks
  (MS-DIAL: normally the reference file’s; MZmine’s join aligner: the
  base list’s), so the feature’s spread is enough, where xcms’s
  half-stepped slices need twice it.
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)’s
  grouping before alignment keeps the maximum, and `legacy = TRUE` keeps
  it for all three.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) marks both.

- **The alignment tolerances are rounded up to four decimals.** The
  tables rounded every value to three, as the original does, so a 1.29
  mDa tolerance printed as 0.001 Da. They now print 0.0013, rounded up
  like every other tolerance. `legacy = TRUE` keeps three decimals.

### New

- **`read_ms_data(polarity = )` reads one polarity of a
  polarity-switching file**: `1` positive, `0` negative, as Spectra and
  xcms code it. Pass it through
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)’s
  reader, `reader = function(f) read_ms_data(f, polarity = 1)`, once per
  polarity. Such files had to be split before measuring. Read whole,
  every ion is missing from every other scan and nothing is measured, so
  a file holding both polarities is now an error unless `polarity` is
  given.

## paramounter 0.3.1

### Fixes

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) marks each
  distribution where its estimate is drawn from. The tolerances (`ppm`,
  `mz_diff`, the upper peak width) are marked at `tolerance_quantile`,
  labelled `q95` by default; since 0.2.0 they had been marked at their
  maximum, which only `legacy = TRUE` uses.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and the
  estimates now share one function, so the two cannot drift apart again.
  When peak width has two marks close together, their labels no longer
  overlap.

### Changed

- [`print()`](https://rdrr.io/r/base/print.html) of a `pm_config` lists
  every setting in one column, without the section headings, so a
  setting added later cannot be left out.

## paramounter 0.3.0

Each parameter is now measured where it is used. Detection settings
still come from the raw files. The final grouping acts on peaks that are
already detected and aligned, which no raw file can show, so it is
measured on those peaks. `legacy = TRUE` still reproduces the original
exactly.

### Changed

- **The final grouping is measured on the aligned data.**
  `to_xcms(params, data)`, given an aligned `XcmsExperiment`, returns a
  `group` measured on its peaks: one density grouping of up to 30
  injections (or `samples`) at a wide window, keeping the features that
  are plainly one ion (found in at least 70% of injections, never twice
  in one). The m/z window is twice the `tolerance_quantile` of their m/z
  range, as a ppm window when the range grows with m/z and a fixed
  `binSize` when it does not; `bw` is six times their median
  retention-time SD. This replaces the README’s advice to sweep `bw`
  downwards after alignment. Not available under `legacy = TRUE`, which
  has no such step.

  On a fasting study’s four arms (HILIC and reversed-phase Orbitrap,
  both polarities) the measured windows landed on the plateau that
  sweeping found, at the cost of one grouping pass instead of 15-25.
  0.2.0’s grouping values, taken from the raw drift, were wrong for
  every arm.

- **Alignment is by peak groups.** `to_xcms()$retention` is now a
  `PeakGroupsParam` (`minFraction = 0.9`, loess, `span = 0.4`), with
  `samples` as the alignment subset. On the shipped urine data Obiwarp
  raised the median retention-time SD of one ion across injections from
  1.13 s unaligned to 2.01 s; peak groups brought it to 1.04 s.
  `legacy = TRUE` keeps the original’s Obiwarp with `binSize = 1`.

- **The order the README teaches is xcms’s own**: detect, group (anchors
  only), align, then group again with `to_xcms(params, data)`. 0.2.0
  grouped before Obiwarp, which neither uses nor drops features, so the
  features were built on unaligned times.

- **[`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)’s
  arguments are `params, data, samples, sample_groups`.**
  `sample_groups` moved from second to fourth, so pass it by name.

- **Tolerances are measured on peak-like zones by default**:
  `tolerance_isolated = TRUE` and `tolerance_min_scans = 5L` (below). On
  a reversed-phase Orbitrap lipidomics run the default zones were blips
  (median 3 scans), giving `ppm` 8-10 where known plasma lipids scatter
  at most about 3 ppm, and a negative-mode `peakwidth` of 5-13 s against
  real base widths of 24-64 s. The peak-like zones gave 5 ppm in both
  polarities.
  `pm_config(tolerance_isolated = FALSE, tolerance_min_scans = 1)`
  restores 0.2.0’s behaviour.

### New

- `pm_config(tolerance_isolated = , tolerance_min_scans = )` restrict
  the zones the *tolerance* distributions (`ppm`, `mz_diff`,
  `width_seconds`) are measured on to isolated zones and to zones at
  least that many scans wide. Both are ignored under `legacy = TRUE`.
  They are on by default (`TRUE`, `5L`); see “Changed” above.

  They act on a field report from a polarity-switching HILIC Orbitrap
  run (1.2 s per scan per polarity), where most zones were not
  chromatographic peaks: the median zone was 2 scans wide and 230 of
  27,654 were isolated. There the 95th-percentile `ppm` was 45 in every
  intensity decile, so `tolerance_quantile` could not rescue it, and the
  upper peak-width bound (27 s) fell below the median real peak (~25 s),
  which made `CentWave` split broad peaks. Restricted to isolated zones
  of 5 or more scans, `ppm` was 2.7 at the 95th percentile and peak
  widths ran 5-104 s. Isolation alone was not enough (95th-percentile
  `ppm` 30): an isolated 2-scan blip is still a blip.

  Threshold distributions keep every zone, following the
  tolerance/threshold rule.

- `tolerance_min_scans` also applies to the zones matched across files
  for the instrument shifts, `mass_shift` and `rt_shift`. Those set
  grouping `binSize` and `bw` from their largest value, so they are
  tolerances too, and the zones they are matched on were already
  required to be isolated but not to be peaks. `legacy = TRUE` ignores
  it.

  Found on the extracellular (culture medium) run of a
  polarity-switching HILIC Orbitrap study, negative mode, four pools,
  with `tolerance_isolated = TRUE` and `tolerance_min_scans = 5L`.
  Twelve of the 13 features matched across the pools spanned at most
  0.52 mDa. The thirteenth, at m/z 625.825, was an isolated zone of 2-3
  scans in three of the pools and read 2.5 mDa high in one, which set
  `binSize` to 0.0026 on its own - 4 ppm at m/z 625, but 26 ppm at m/z
  100, where `binSize` applies just the same. Dropping any one pool
  never helped (2.5-13 mDa). Matching only zones of 5 or more scans left
  11 features and a `binSize` of 0.0005, in line with the run’s other
  three measured sets (0.0005-0.0009).

## paramounter 0.2.0

Acts on a field report from an untargeted Orbitrap lipidomics study (438
injections), which found that the parameters measured on
high-dynamic-range data were far more permissive than the instrument
warranted. `legacy = TRUE` still reproduces the original method exactly.

### The distinction behind these changes

The report separated the parameters by what they control, and tested
both halves against xcms with everything else held constant.

- A **tolerance** — `ppm`, `mz_diff`, `peakwidth` — decides how a peak
  is built. Setting it from the largest value measured cannot be undone
  downstream: a `ppm` of 46 rather than 10 found 1.97× the
  chromatographic peaks and produced ~6% *fewer* features, with QC RSD
  unchanged and per-feature m/z spans nearly doubled.
- A **threshold** — `noise`, `snthresh`, `min_peak_height`,
  `width_scans` — decides how many candidates pass, and downstream
  filtering removes what does not reproduce. Tightening these was
  measured to be harmful: features with QC RSD below 30% fell from 5,880
  to 3,944.

**Only the tolerances changed.** The thresholds are left on their
extremes, on the report’s evidence rather than on principle.

### Behaviour changes

- **Tolerances are drawn at a quantile rather than a maximum.** The new
  `pm_config(tolerance_quantile = )`, default `0.95`, sets `ppm`,
  `mz_diff` and the upper peak-width bound. It is taken from the
  untrimmed distribution rather than applied on top of `trim`, because
  the two compose: 0.97 then 0.95 gives 0.9215, not 0.95.

- **The wide-peak branch no longer applies by default.** It halved the
  upper peak-width bound and dropped the lower bound to *zero* when the
  widest peak exceeded 35 seconds and a height-to-width ratio
  exceeded 515. Both parts caused trouble. A lower bound of zero asks
  `CentWave` for peaks of no width, which it cannot distinguish from a
  spike. And 515 compares an intensity-per-second quantity against a
  constant calibrated on Bruker Q-TOF counts, so on instruments with
  larger intensities it is always true. Once the upper bound is a
  quantile it is already robust to a few unusually wide peaks, which is
  all the branch was defending against.

- On the shipped demo data the default now gives `ppm` 20 rather than 30
  and `peakwidth` `c(5, 41)` rather than `c(0, 28.5)`. Under
  `legacy = TRUE` both are unchanged, and 11 of the 12 published values
  still reproduce exactly.

### New

- [`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
  reports, for each measured quantity, the parameter that will be used,
  the median of its distribution, and the ratio between them — labelled
  `tolerance` or `threshold` so you can tell a problem from the intended
  design. Worth running before committing to a long peak-picking run.

### Fixes

- `to_xcms(params, sample_groups = )` no longer requires one entry per
  *measured* file. Measuring a few representative injections and
  processing a much larger experiment is the intended workflow, and the
  check made the argument unusable for it. Nothing downstream needed it:
  `PeakDensityParam` accepts a vector of any length.

## paramounter 0.1.0

First release. The package installs from GitHub only.

The measurement and translation layers are complete and verified against
the original implementation. The version is `0.1.0` rather than `1.0.0`
because the interface is new and may still move; the numbers it produces
are the part that is settled.

### Behaviour change

- **The corrections to the original method are now applied by default.**
  [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)’s
  `legacy` argument defaults to `FALSE` rather than `TRUE`, and the
  `legacy_scan_count`, `legacy_isolation` and `legacy_first_match`
  arguments of `zoi_features()`, `flag_isolated_zoi()` and
  `match_zoi_across_files()` follow it.

  This changes results. Peak width in scans is one lower, a peak counts
  as isolated only when both its neighbours are distant, cross-file
  matching takes the nearest candidate rather than the first in the
  window, and the xcms grouping bandwidth comes from the measured drift
  instead of being fixed at 5. On the shipped demo data the visible
  effect on
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  is `prefilter` 3 to 2 and `bw` 5 to 7.3.

  Pass `pm_config(legacy = TRUE)` for the previous behaviour.
  Reproducing published values needs it, and the README’s reproduction
  section sets it explicitly.

### Packaging

- `R CMD check` is clean: 0 errors, 0 warnings, 0 notes. The fixes were
  all to documentation and packaging metadata, not to behaviour — the
  class-valued property defaults of `universal_parameters` are now
  deferred with [`quote()`](https://rdrr.io/r/base/substitute.html),
  which is what produced a valid `\usage` section for it.

### Performance

- The measurement loop is about twice as fast: the five shipped demo
  files went from 44 s to 21 s end to end, roughly 8.9 s to 4.2 s per
  file. The measured values are bit-for-bit identical, not merely close.

  The gains came from grouping peaks by bin without a factor round-trip,
  filling the per-zone results by index instead of growing them with
  [`c()`](https://rdrr.io/r/base/c.html) and
  [`rbind()`](https://rdrr.io/r/base/cbind.html), checking for
  non-finite values with a single
  [`range()`](https://rdrr.io/r/base/range.html) pass, and skipping the
  per-bin [`data.frame()`](https://rdrr.io/r/base/data.frame.html) that
  the loop immediately took apart again.

### Measuring parameters

- [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  measures universal LC-MS parameters directly from centroided data
  files and returns a `universal_parameters` object. It takes a list of
  files, a
  [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  of settings, and a reader, and does a single pass over the data — no
  search over a parameter space against an objective function.

- The quantities measured are mass tolerance (ppm and absolute), noise
  level, peak width (in seconds and in scans), signal-to-noise ratio,
  peak height, and — given two or more files — instrument mass and
  retention-time shift.

- The public interface is deliberately small:
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md),
  the
  [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  and `universal_parameters` classes,
  [`read_ms_data()`](https://wmoldham.github.io/paramounter/reference/read_ms_data.md),
  and the three `to_*()` translators. Every step of the measurement
  chain is internal. They are documented and separately tested, but they
  are implementation, not interface — most take intermediate structures
  that only another internal function produces, and they do not compose
  into the pipeline without reimplementing the two orchestrators around
  them.

- [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  collects every tunable setting in one validated object, defaulting to
  the published Paramounter values. `universal_parameters` carries the
  measured distributions, with `summary`, `print` and `plot` methods.

- [`read_ms_data()`](https://wmoldham.github.io/paramounter/reference/read_ms_data.md)
  reads centroided files through `Spectra`, so the package sits on the
  modern xcms/`Spectra` stack rather than legacy MSnbase/xcmsSet.

### Converting to software settings

- [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  returns ready-to-use `CentWaveParam`, `PeakDensityParam` and
  `ObiwarpParam` objects.

- [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  return parameter-value tables, optionally written to CSV. These are
  values to enter into those tools yourself; the package does not
  generate importable configuration files, which would tie it to
  particular tool versions.

- All three translators derive from a single `point_estimates()` step,
  so a change to a conversion rule follows through to every one of them.

### Reproducing the original

- This is a port of the method of Guo and Huan (2022,
  [doi:10.1021/acs.analchem.1c04758](https://doi.org/10.1021/acs.analchem.1c04758)).
  Original authors Jian Guo and Tao Huan are credited as copyright
  holders.

- Each computational function was verified against a verbatim port of
  the corresponding original script across thousands of synthetic
  inputs. Those comparisons live in the test suite and are the
  correctness contract.

- On the shipped demo data,
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  followed by
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  reproduces 11 of the 12 values published in Table S-7 of the paper’s
  supporting information. The twelfth, the grouping bin width, differs
  for a diagnosed reason: a single mis-paired feature under the
  original’s first-match rule. See the README.

- `pm_config(legacy = TRUE)` reproduces the original end-to-end,
  including its known quirks. It is the setting to use when comparing
  against published values.
