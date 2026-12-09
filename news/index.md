# Changelog

## paramounter 0.6.0

### Breaking changes

- [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  draw each setting from the measurement the program compares it with.
  We checked each setting in MS-DIAL 5.5 and MZmine 4.11 on the shipped
  urine files and on Orbitrap lipidomics and HILIC data. On the urine
  files MS-DIAL’s settings found 4,633 features repeating within 30% RSD
  across the five injections, against 3,281 before, and MZmine’s found
  2,504, against 1,817. Both found more on the Orbitrap data as well.

- [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  measures three more quantities per zone. `ppm_apex` and `mz_apex` are
  the zone’s largest distance from its apex mass, which MZmine’s
  chromatogram builder and MS-DIAL’s centroid tolerance compare with,
  and `mz_range` is its full m/z span, which must fit in one of
  MS-DIAL’s mass slices.

- In
  [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md),
  the MS1 tolerance is the 95th percentile of `mz_apex`, rounded up to
  four decimals rather than to 0.01 Da. The slice width is the 95th
  percentile of `mz_range`, rounded up to 0.01 Da. The minimum peak
  height is the smallest noise rather than the smallest height, because
  MS-DIAL compares it with the apex minus the higher edge. The alignment
  tolerances are three times the 95th percentile of the drift between
  files.
  [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  warns when the upper peak-width bound spans more than the 41 points
  MS-DIAL cuts each peak to.

- [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  uses MZmine 4’s labels. The scan-to-scan tolerance is four times the
  95th percentile of `ppm_apex`, and a new row sets its Da part to 0,
  because MZmine applies the larger part and its default of 0.002 Da
  outweighs 5 ppm below m/z 400. The peak duration range runs from the
  narrowest to the widest base width, because the resolver drops any
  peak outside it. A new row sets the minimum search range to half the
  median base width. The join aligner’s tolerances are twice the 95th
  percentile of the drift, with a new 0 ppm row.

- The factors of two, three and four were calibrated in each program,
  not derived. The isolated zones paramounter measures wander less than
  the full set of traces and peaks the programs build.

- [`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
  reports `ppm_apex`, `mz_apex` and `mz_range`. Its `mass_shift` and
  `rt_shift` rows show the 95th percentile the alignment tolerances
  start from, rather than the maximum the anchor grouping uses. The
  `mz_diff` row is gone, because no setting is drawn from it any more,
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
  `mz_apex` in place of `mz_diff` for the same reason.

- The pinned MS-DIAL and MZmine output on two urine files moves with
  these rules. The xcms output is unchanged.

- [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  no longer takes `legacy`, and the internal step functions no longer
  take their `legacy_*` arguments. The corrected method, the default
  since 0.1.0, is now the only one, and every measurement and setting it
  gives on the shipped urine files matches the default of 0.5.0. To
  reproduce the original, install 0.5.0 with
  `pak::pak("wmoldham/paramounter@v0.5.0")` and pass
  `pm_config(legacy = TRUE)`. With
  `pm_config(ppm_cutoff = 30, legacy = TRUE)`, 0.5.0 reproduces Table
  S-7 of the paper.

- A `universal_parameters` saved by an earlier version carries a
  `pm_config` with a `legacy` property. Run
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  again to rebuild it.

### Changed

- [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  no longer need a `height` distribution to report `peakwidth`. Only the
  original’s wide-peak branch read `height`, and the branch went with
  `legacy`. Their error for a missing measurement now names
  `width_seconds` instead of `width_seconds/height`.

### Fixes

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) keeps each
  mark’s label inside its panel. A mark at the end of the axis, such as
  the trimmed maximum of `rt_shift` on the urine files, used to push its
  label off the figure.

### Packaging

- `DESCRIPTION` names William Oldham as copyright holder of this
  package’s code and HuanLab, in place of Jian Guo and Tao Huan, as
  copyright holder of the original code, because the original
  repository’s MIT license names HuanLab. The package ships the urine
  demo files from that repository, and that license requires its notice
  to accompany copies, so the new file `inst/COPYRIGHTS` reproduces it.

### Documentation

- The README covers the main points only. It describes what the package
  does for detection, alignment and grouping, how to install and use it,
  the method in one paragraph, and how the measured distributions become
  settings. The mermaid flowchart is gone.

- The detail the README dropped moves to four articles on the pkgdown
  site, [The method step by
  step](https://wmoldham.github.io/paramounter/articles/method.html),
  [From measurements to
  settings](https://wmoldham.github.io/paramounter/articles/parameters.html),
  [Processing a study with
  xcms](https://wmoldham.github.io/paramounter/articles/xcms.html) and
  [Improvements on the published
  method](https://wmoldham.github.io/paramounter/articles/improvements.html).
  The step-by-step article illustrates each step with a figure drawn
  from the urine files, following one ion through the method. The
  improvements article replaces the README’s table of differences from
  the original and gives the reason for each change.

- [From measurements to
  settings](https://wmoldham.github.io/paramounter/articles/parameters.html#ms-dial-and-mzmine)
  gains a section on the MS-DIAL and MZmine settings and the evidence
  for each.

- The help pages are rewritten in short sentences and tables. Each says
  what the function does, what its arguments mean and what it returns,
  and links to the article that holds the evidence. The evidence they
  carried was already in the articles, apart from a few facts that move
  there. The examples now run on the urine files.

- The help for
  [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  listed `mz_diff` among the distributions read at `tolerance_quantile`
  and left out `ppm_apex`, `mz_apex` and `mz_range`, which
  `tolerance_isolated` also restricts. Both are corrected.

### Testing

- The tests no longer carry copies of the original’s code. Each step is
  tested on inputs whose right answer is known by construction, such as
  hand-worked cases, synthetic peaks of known m/z, width and spread, and
  distributions whose quantiles can be worked out by hand. Each behavior
  of the original that the package replaced was restored in a scratch
  copy and failed these tests. A new test pins the output of
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  on two of the shipped urine files.

## paramounter 0.5.0

### Changed

- [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  raises the lower `peakwidth` bound to at least 12 MS1 scans.
  `CentWave` turns the lower bound into its smallest wavelet scale,
  `round(lower / mean(diff(rtime)) / 2)`, and below a scale of 6 the
  extra small wavelets only split peaks. The bound is now the larger of
  the 5th percentile of the base widths and twelve times the median of
  the files’ mean MS1 scan intervals, rounded up to 0.1 s. On the urine
  files, at 2.8 s per scan, the bound rose from 9 s to 33.9 s, and 53%
  more features repeated within 30% RSD across the five injections. On
  Orbitrap lipidomics data a lower bound below 12 scans also cost
  repeatable features. MS-DIAL and MZmine keep the percentile. The mean
  scan interval of each file is a new distribution, `scan_interval`,
  which [`plot()`](https://rdrr.io/r/graphics/plot.default.html) marks
  at its median. A `universal_parameters` saved by an earlier version
  has no `scan_interval` and gets no floor, so run
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  again.

- The `ppm` estimate is drawn from a new distribution, `ppm_step`.
  `CentWave` adds a centroid to a mass trace only if the centroid lies
  within `ppm` of the mean m/z of the centroids already in the trace.
  `ppm_step` records, for each tolerance zone, the largest distance in
  scan order between a centroid and the mean m/z of the centroids before
  it. The estimate used to come from twice the standard deviation of
  each zone’s masses, which falls short of that distance on long traces,
  so `CentWave` cut wandering traces short. The standard deviation still
  sets the ppm cutoff, and
  [`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
  reads the `ppm` row against the median of `ppm_step`. On the urine
  files `ppm` rose from 11 to 13, and 1,860 features repeated within 30%
  RSD across the five injections, against 1,711. A
  `universal_parameters` saved by an earlier version has no `ppm_step`,
  so run
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  again.

- [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  returns `merge`, a
  `MergeNeighboringPeaksParam(expandRt = 4, ppm = <detection ppm>, minProp = 0.75)`,
  and the README runs `refineChromPeaks(data, xp$merge)` after
  `findChromPeaks()`. At the emitted `peakwidth`, `CentWave` finds many
  peaks in pieces. The pieces left the grouping measurement few
  features, because it keeps only features found at most once in each
  injection. The values of `expandRt` and `minProp` were chosen on
  Orbitrap lipidomics data.

- The walk that follows a zone’s ion from scan to scan now stops at the
  first scan without a centroid of that ion. The walk used to take the
  centroid of another ion in the same 0.05 Da bin at such a scan and
  follow that ion. A centroid now belongs to the ion only if it lies
  within half the narrowest separation at which the file resolves two
  ions, read from each file as the 1st percentile of the gaps between
  neighboring centroids in a scan (23 ppm on the urine files). Fewer
  zones are measured, nearly all of the lost ones 2 to 4 scans wide, and
  on the urine files `ppm` fell from 14 to 11.

- `mass_shift` and `rt_shift` are no longer trimmed of their top 3%. The
  trim put the alignment tolerances of
  [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  near the 0.92 quantile instead of the 0.95. The tolerances change only
  when 17 or more features are matched across files.
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  still reads the trimmed maximum and is unchanged.

- [`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
  computes the `mz_diff` ratio from the estimate before it is rounded up
  to 0.01 Da, the original’s MS-DIAL rule. On Orbitrap data the rounding
  alone gave `mz_diff` the largest ratio of any tolerance. On the urine
  files the ratio fell from 6.8 to 4.1. The `estimate` column and the
  values
  [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  emit are unchanged.

### Fixes

- [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  without `data` now stops with an error naming `sample_groups` when
  `samples` reaches past the measured files and `sample_groups` is not
  given. The default `sampleGroups` has one entry per measured file, so
  on a study with more injections than were measured, the first
  `groupChromPeaks()` failed with “Sample indices in ‘peaks’ are larger
  than there are sample groups” after peak detection had run on every
  injection. The README and the examples pass `sample_groups` to both
  calls. With a single group, xcms keeps a feature only if it is found
  in half of all injections.

## paramounter 0.4.0

### Changed

- [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  sets `integrate = 2`, so `CentWave` places each peak’s edges on the
  raw trace. Under `integrate = 1` it placed them by descending the
  wavelet coefficients, which cut the tails off tailing peaks. Tall
  peaks now take in a little baseline, because their edges run down to
  it. Part 2 of the original printed `integrate = 1`, the value Table
  S-7 lists, while the original’s demo `XCMS.R` used `2`.

- Peak width is measured at the base of the peak, as the width at 5% of
  the apex intensity. The trace measured is the most intense centroid in
  the bin at each scan, and each edge is interpolated between scans. A
  Gaussian peak measures 4.9 standard deviations wide at every height.
  The width used to be the span of the walk above the noise cutoff,
  which grew with the peak’s height. A zone whose trace does not fall to
  5% of its apex within one scan beyond the zone is not measured, and
  neither is a zone wider than `isolation_gap`, which is taken for a
  baseline plateau.

- The `peakwidth` bounds are the 0.05 and 0.9 quantiles of the base
  widths, set by `1 - tolerance_quantile` and the new
  `pm_config(width_quantile = )`. They used to be the narrowest width
  plus 4 s and the 95th percentile plus 5 s, so a single zone set the
  lower bound. On the urine files `peakwidth` went from `c(13, 53)` to
  `c(9, 78)`. The upper bound sits below the tolerances’ 0.95 because
  some zones span two resolved peaks at one mass, and because a higher
  bound made `CentWave` find more duplicate peaks without integrating
  known compounds better. `width_scans`, which sets `prefilter` and the
  minimum peak width of MS-DIAL, is unchanged.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) marks the
  peak-width distribution at both quantiles.

- Peak widths come from every zone whose base can be measured, isolated
  or not, and `tolerance_isolated` now applies to `ppm` and `mz_diff`
  only. A base width is measured only where 5% of the peak’s height is
  at least `width_noise_margin` (new in
  [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md),
  default 3) times the bin’s noise cutoff. Below that margin a small
  peak’s trace sinks into the noise and measures too narrow. On crowded
  HILIC runs nearly every real peak has a neighbor within
  `isolation_gap`, so the isolated zones were mostly the void and the
  column wash, and they put the lower bound well below the narrowest
  real peaks. At the new lower bounds `CentWave` still misses some small
  peaks on HILIC data, because it sees only the part of a small peak
  above the noise.

- The mass that ends a zone’s walk no longer counts among the zone’s
  masses. The walk stops at a mass that fails a Tukey test, a sign of a
  neighboring peak, and the original counted that mass, which widened
  `ppm` and `mz_diff`.

- The walk’s noise test reads the intensity of the centroid it collects.
  The test used to read the mean of every centroid in the 0.05 Da bin,
  so a second ion in the bin moved the edge of the zone. With this
  change and the previous one, more zones are measured, mostly 2 or 3
  scans wide, and on the urine files the 95th percentile of `ppm` fell
  from 13.6 to 13.1 ppm.

- [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  set their alignment tolerances at the `tolerance_quantile` of
  `mass_shift` and `rt_shift` instead of the maximum, which moves with
  the number of features matched. Unlike the `binSize` of xcms, these
  tolerances are not doubled, because MS-DIAL and MZmine match a peak
  within the tolerance on either side of one of the feature’s own peaks.
  The grouping before alignment in
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  keeps the maximum.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) marks the
  shift distributions at both the quantile and the maximum.

- The alignment tolerances in the MS-DIAL and MZmine tables are rounded
  up to four decimals. The tables used to round every value to three
  decimals, as the original does, which left a tolerance near 1 mDa with
  one significant figure.

### New

- `read_ms_data(polarity = )` reads one polarity of a polarity-switching
  file, `1` for positive and `0` for negative. Measure each polarity
  with
  `paramounter(files, reader = function(f) read_ms_data(f, polarity = 1))`
  and again with `polarity = 0`. A file holding both polarities is now
  an error unless `polarity` is given, because read whole, every ion is
  missing from every other scan and nothing is measured.

## paramounter 0.3.1

### Fixes

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) marks the
  tolerances (`ppm`, `mz_diff` and the upper peak width) at
  `tolerance_quantile`, where their estimates are drawn, with the label
  `q95` by default. Since 0.2.0 it had marked them at their maximum.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and the
  estimates now share one function. When two peak-width marks lie close
  together, their labels no longer overlap.

### Changed

- [`print()`](https://rdrr.io/r/base/print.html) of a `pm_config` lists
  every setting in one column without section headings, so a setting
  added later cannot be left out.

## paramounter 0.3.0

Each parameter is now measured where it is used. Detection settings
still come from the raw files. The final grouping acts on peaks that are
already detected and aligned, so it is measured on those peaks.

### Changed

- `to_xcms(params, data)`, given an aligned `XcmsExperiment`, returns a
  `group` measured on its peaks. It groups up to 30 injections, or
  `samples`, at a wide window and keeps the features found in at least
  70% of injections and never twice in one. The m/z window is twice the
  `tolerance_quantile` of their m/z range, in ppm when the range grows
  with m/z, and `bw` is six times their median retention-time SD. This
  measurement replaces the README’s advice to sweep `bw` downwards after
  alignment. [Processing a study with
  xcms](https://wmoldham.github.io/paramounter/articles/xcms.html) gives
  the evidence.

- `to_xcms()$retention` is a `PeakGroupsParam` (`minFraction = 0.9`,
  loess, `span = 0.4`) that aligns on `samples`. On the urine files
  Obiwarp raised the median retention-time SD of one ion across
  injections from 1.13 s unaligned to 2.01 s, and peak groups lowered it
  to 1.04 s.

- The README follows the order of xcms, which detects peaks, groups them
  for alignment anchors, aligns, and groups again with
  `to_xcms(params, data)`. 0.2.0 grouped before Obiwarp, which neither
  uses nor drops features, so the features were built on unaligned
  times.

- The arguments of
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  are `params, data, samples, sample_groups`. `sample_groups` moved from
  second to fourth, so pass it by name.

- The tolerance distributions are measured on peak-like zones by default
  (see New). On Orbitrap data most zones were noise spikes a few scans
  wide, which gave a `ppm` well above the instrument’s scatter and a
  `peakwidth` far narrower than real peaks.
  `pm_config(tolerance_isolated = FALSE, tolerance_min_scans = 1)`
  restores the behavior of 0.2.0.

### New

- `pm_config(tolerance_isolated = , tolerance_min_scans = )` restrict
  the zones that the tolerance distributions (`ppm`, `mz_diff`,
  `width_seconds`) are measured on to isolated zones and to zones at
  least that many scans wide. Both are on by default, at `TRUE` and
  `5L`. The threshold distributions keep every zone.

- `tolerance_min_scans` also applies to the zones matched across files
  for `mass_shift` and `rt_shift`, whose largest values set the grouping
  `binSize` and `bw`. On Orbitrap HILIC data a single feature matched on
  short zones set `binSize` on its own.

## paramounter 0.2.0

This release changed how the tolerances are drawn. On Orbitrap
lipidomics data the parameters the original measured were far more
permissive than the instrument warranted.

### The distinction behind these changes

The parameters fall into two kinds by what they control, and controlled
xcms runs on Orbitrap lipidomics data tested each kind with everything
else held constant.

- A tolerance, such as `ppm`, `mz_diff` or `peakwidth`, decides how a
  peak is built. A tolerance set from the largest value measured harms
  the peaks in a way that downstream filtering cannot undo. A larger
  `ppm` found more chromatographic peaks but fewer features.
- A threshold, such as `noise`, `snthresh`, `min_peak_height` or
  `width_scans`, decides how many candidates pass, and downstream
  filtering removes the candidates that do not reproduce. Tightening the
  thresholds cost features that repeated within 30% QC RSD.

The release changed the tolerances only and left the thresholds at their
extremes. [From measurements to
settings](https://wmoldham.github.io/paramounter/articles/parameters.html)
explains the two kinds.

### Behavior changes

- Tolerances are drawn at a quantile instead of the maximum. The new
  `pm_config(tolerance_quantile = )`, default `0.95`, sets `ppm`,
  `mz_diff` and the upper peak-width bound. The quantile is read from
  the untrimmed distribution, because `trim` and the quantile compound
  when applied in turn.

- The original’s wide-peak branch no longer applies by default. When the
  widest peak exceeded 35 s and a height-to-width ratio exceeded 515,
  the branch halved the upper peak-width bound and set the lower bound
  to zero. A lower bound of zero asks `CentWave` for peaks of no width,
  which it cannot tell from a spike. The limit of 515 was calibrated on
  Bruker Q-TOF counts, so on instruments that report larger intensities
  the branch always applied.

- On the shipped urine files the default now gives `ppm` 20 instead of
  30 and `peakwidth` `c(5, 41)` instead of `c(0, 28.5)`.

### New

- [`check_estimates()`](https://wmoldham.github.io/paramounter/reference/check_estimates.md)
  reports, for each measured quantity, the estimate the translators will
  use, the median of its distribution, and the ratio of the two, labeled
  `tolerance` or `threshold`. Run it before a long peak-picking run.

### Fixes

- `to_xcms(params, sample_groups = )` no longer requires one entry per
  measured file, so a few measured injections can set the parameters for
  a larger study.

## paramounter 0.1.0

This is the first release. The package installs from GitHub only.

### Behavior change

- [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)’s
  `legacy` argument defaulted to `FALSE` from this release, so the
  corrections to the original method applied by default. The corrected
  method counts one scan fewer in a peak’s width in scans, counts a peak
  as isolated only when both its neighbors are distant, matches each
  zone across files to the nearest candidate instead of the first, and
  takes the xcms grouping bandwidth from the measured drift instead of
  fixing it at 5. On the shipped urine files
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  changed `prefilter` from 3 to 2 and `bw` from 5 to 7.3.
  `pm_config(legacy = TRUE)` gave the original’s behavior.

### Packaging

- `R CMD check` is clean, with 0 errors, 0 warnings and 0 notes.

### Performance

- The measurement loop is about twice as fast. The five shipped urine
  files took 21 s instead of 44 s, with identical results.

### Measuring parameters

- [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  measures universal LC-MS parameters directly from centroided data
  files in a single pass, with no search over a parameter space, and
  returns a `universal_parameters` object. It measures mass tolerance in
  ppm and in Da, noise level, peak width in seconds and in scans,
  signal-to-noise ratio, peak height, and, given two or more files, the
  mass and retention-time shift between files.

- [`pm_config()`](https://wmoldham.github.io/paramounter/reference/pm_config.md)
  collects every setting in one validated object, defaulting to the
  published values. `universal_parameters` carries the measured
  distributions, with `summary`, `print` and `plot` methods.
  [`read_ms_data()`](https://wmoldham.github.io/paramounter/reference/read_ms_data.md)
  reads centroided files through `Spectra`. Every step of the
  measurement is internal.

### Converting to software settings

- [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  returns `CentWaveParam`, `PeakDensityParam` and `ObiwarpParam`
  objects.
  [`to_msdial()`](https://wmoldham.github.io/paramounter/reference/to_msdial.md)
  and
  [`to_mzmine()`](https://wmoldham.github.io/paramounter/reference/to_mzmine.md)
  return tables of parameter values, optionally written to CSV, to enter
  into those programs by hand. Importable configuration files would tie
  the package to particular versions of each program.

### Reproducing the original

- The package ports the method of Guo and Huan (2022,
  [doi:10.1021/acs.analchem.1c04758](https://doi.org/10.1021/acs.analchem.1c04758)).
  The original authors, Jian Guo and Tao Huan, are credited as copyright
  holders.

- Each step was tested against a verbatim port of the original script
  across thousands of synthetic inputs. With `pm_config(legacy = TRUE)`,
  [`paramounter()`](https://wmoldham.github.io/paramounter/reference/paramounter.md)
  and
  [`to_xcms()`](https://wmoldham.github.io/paramounter/reference/to_xcms.md)
  reproduced 11 of the 12 values that Table S-7 of the paper’s
  supporting information publishes for the urine files. The twelfth, the
  grouping bin width, differed because the original’s first-match rule
  paired one feature wrongly.
