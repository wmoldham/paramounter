# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A port of HuanLab/Paramounter (Guo et al. 2022, *Anal. Chem.* 94:4260) into a clean,
tested, modern R package. It measures universal LC-MS parameters (mass tolerance, noise,
peak width, S/N, peak height, instrument mass/RT shift) directly from centroided MS data
files, then translates them into settings for xcms (primary), MS-DIAL, and MZmine.
Original authors Jian Guo and Tao Huan are credited as copyright holders in
`DESCRIPTION`.

Distribution is GitHub-only. Object system is S7. The MS stack is modern
xcms/`Spectra`, not legacy MSnbase/xcmsSet.

### Reference material

The verbatim original scripts are the ground truth for reproduction and live in
`reference/` — gitignored and `.Rbuildignore`d, so they are local-only:

- `Paramounter_part1 (V2).R` — ppm-cutoff determination
- `Paramounter_part2 (V2).R` — the measurement loop, aggregation, and point estimates
- `XCMS.R` — a hardcoded demo of the xcms workflow
- `Paramounter User Manual Version 3.0.pdf`

Refetch them from `https://raw.githubusercontent.com/HuanLab-backup/Paramounter/main/`.
The paper PDF is in Zotero storage
(`~/Zotero/storage/I3PYUUUS/2022_guo_paramounter.pdf`); its supporting information
carries the published parameter tables.

### Demo data

`inst/extdata/UrineOriginal1-5.mzXML` (committed, 61 MB) are the upstream demo files
from the same repository's `Demo Data.zip`: five technical replicates of a urine sample
on a **Bruker maXis impact Q-TOF, ESI RP(+), centroided, 7473 scans per file**. Reach
them with `system.file("extdata", package = "paramounter")`.

They are the reproduction target. Table S-7 of the SI publishes the Paramounter → xcms
values for exactly this dataset (its "Urine in Bruker Q-TOF RP(+) DDA mode" row):

| ppm | peakwidth | mzdiff | snthresh | integrate | prefilter | noise | bw | minfrac | mzwid | minsamp | max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 30 | 0, 28.5 | -0.01 | 3 | 1 | 3, 298 | 298 | 5 | 0.5 | 0.006 | 1 | 100 |

### Reproduction status (2026-07-26)

`paramounter(files, pm_config(ppm_cutoff = 30))` then `to_xcms()` reproduces **11 of 12**
published values exactly: `peakwidth 0, 28.5`, `snthresh 3`, `prefilter 3, 298`,
`noise 298`, `bw 5`, `mzdiff -0.01`, `integrate 1`, `minfrac 0.5`, `minsamp 1`,
`max 100`, and `ppm 30`. Note this now needs `legacy = TRUE` passed explicitly, since
the default flipped to the corrected behaviour.

Runtime is ~4.2 s per file, ~21 s for all five, measured end to end through
`paramounter()`. (It was ~8.9 s per file before the measurement loop was optimised; an
earlier note here claiming ~19 s per file was stale.) The base width costs little: on
2026-12-04, a slow day on this machine, the five files took 50 s by default against
45 s under legacy, and one lipid pool file 86 s against 85 s. With the noise margin, which skips
the width walk for zones too near the noise, the five files took 44 s by default
against 46 s under legacy the same day.

The one gap is grouping `mzwid`/`binSize`: 0.00708 vs the published 0.006.

**Diagnosed.** A verbatim port of part 2's matching block (lines 259–332) run on the same
clean-ZOI input returns results *bit-identical* to
`match_zoi_across_files(legacy_first_match = TRUE)` — 95 features, `mass_shift`
differences exactly 0. The port is faithful; there is no bug to fix. The ppm cutoff is
not the lever either: sweeping it over 29–30.5 leaves the clean set unchanged at 95
features and `mzwid` at 0.00708.

The cause is the first-match rule itself. Exactly **one feature of 95** is mis-paired:
anchor m/z 481.12942 matches file 5's 481.118316 (11 mDa away) when 481.128420 (1 mDa)
sat in the same ±0.015 Da window. That inflated value changes which values survive the
97% trim, lifting the trimmed maximum from 0.00579 to 0.00708. Correcting the matching
rule *alone* gives 0.00579 → 0.006, exactly the published value.

Note this is **not** what `legacy = FALSE` does: that flag also switches isolation to
both-sides, which rebuilds the clean set and lands back at 0.00708 (with `prefilter` 2
and `bw` 7.3). So no supported setting reproduces all 12 values at once — 11 of 12 under
`legacy = TRUE` is the honest ceiling, and why the twelfth differs is now understood.
Why the authors' own run avoided the mis-pairing is not recoverable: it depends on their
within-window zone ordering, which their published output does not record.

**Why `ppm_cutoff` must be passed explicitly to reproduce.** In the original this is a
*human-entered* number: part 1 plots the ppm distribution with a dashed line at the
`ppm_quantile` position and prints "find the cutoff line ... and run part 2 using the ppm
cutoff"; part 2 then hardcodes it (`ppmCut <- 40`). The published 30 is that dashline
rounded down by eye. Our automatic path computes the dashline faithfully — here ~32.4 —
so `ppm_cutoff = NULL` yields `ppm 33`, not 30. Neither is wrong; the original just has a
human in the loop that the port cannot reproduce.

## Commands

Everything runs through `Rscript -e` from the package root.

```r
devtools::test()                                   # full suite (~13k assertions, a few minutes)
devtools::test(filter = "zoi_features")            # one test file (matches tests/testthat/test-<filter>.R)
devtools::load_all()                               # attach for interactive poking
devtools::document()                               # regenerate NAMESPACE, man/, and DESCRIPTION Collate
devtools::check()                                  # full R CMD check
```

`man/` and `NAMESPACE` are roxygen2 output — never hand-edit them; edit the roxygen
block above the function and re-run `document()`.

`README.md` is knitted from `README.Rmd` — never hand-edit it either. Regenerating it
needs pandoc, which is not installed standalone on this machine; point R at the copy
bundled with quarto first, or `build_readme()` fails with "pandoc version 1.12.3 or
higher is required". The machine is an Intel i9, so use the `x86_64` build (the
`aarch64` one fails with "bad CPU type"):

```sh
export RSTUDIO_PANDOC=/Applications/quarto/bin/tools/x86_64
Rscript -e 'devtools::build_readme()'
```

`knitr::knit()` alone runs without pandoc but is **not** a substitute: pandoc rewraps
prose, pads table cells, and emits ` ``` r ` fences, so a knitr-only pass rewrites most
of the file. The README's two live chunks run the real pipeline, so a knit takes a
couple of minutes.

Neither `faahKO` nor `msdata` (both Suggests) is installed locally, so a clean run
reports one skip at `test-read_ms_data.R:22`. Suggested packages are used behind
`skip_if_not_installed()` guards. A green baseline is currently
**16,293 passing, 0 failures, 1 skip**. Bioconductor dependencies
(S7, Spectra, xcms) install via BiocManager; when bioconductor.org returns 504s, the
reliable mirror is `https://ftp.gwdg.de/pub/misc/bioconductor`.

## The verification convention

**This is how work gets done here.** Every non-trivial computational function was
verified by running the new implementation against a **verbatim port of the original
code** across thousands of synthetic inputs, *before* being accepted. When adding or
changing computational code, keep this up: write a verbatim port of the relevant
original, generate synthetic inputs, compare, and only then finalize.

Reproduction is **tolerance-based, not bit-identical** — the new code should land within
per-parameter tolerances. **Intentional divergence is allowed** where the original is
wrong or suboptimal, and is documented each time (in the roxygen block, and behind
`legacy = FALSE` when it changes numbers).

This covers pure logic. The two Bioconductor-facing pieces — reading files via `Spectra`
and constructing xcms S4 objects — cannot be verified this way and are checked by
actually running them.

In practice the verbatim ports live at the top of the corresponding test file (typically
`orig_*` functions); `tests/testthat/test-measure_file.R` is the fullest example. That
comparison, not the assertion count, is the correctness contract.

## Architecture

### The pipeline

`paramounter(files, config, reader)` (`R/paramounter.R`) is the only entry point and is
thin: it validates, calls `reader` once per file, calls `measure_file()` per file, and
hands the results to `aggregate_files()`.

- **`measure_file()`** (`R/measure_file.R`, not exported) is the per-file chain and the
  best single file to read to understand the method. For each file it runs
  `bin_peaks()` → per bin `assemble_bin_traces()` → `smooth_intensity()` →
  `estimate_noise()` → `find_zoi()` → `flag_isolated_zoi()` → per zone
  `collect_zoi_masses()` → `zoi_features()`, then, outside legacy,
  `zoi_base_width()` for the zone's width in seconds, where 5% of the height clears
  `width_noise_margin` times the noise cutoff. Returns per-bin noise values,
  a data frame with one row per measured zone, and the file's mean scan interval.
- **`aggregate_files()`** (`R/aggregate_files.R`, not exported) pools across files:
  derives the ppm cutoff, filters zones, trims each distribution's outlier tail, and —
  with two or more files — runs `match_zoi_across_files()` → `estimate_instrument_shift()`
  to get the mass- and RT-shift distributions. Returns a `universal_parameters`.

Each step function is separately documented and unit-tested, but **none of them is
exported**. They do not compose into the pipeline by hand: reproducing `measure_file()`
needs its double loop, its two skip conditions and the `reference_mz` recipe, and
reproducing `aggregate_files()` needs `compute_ppm_cutoff()` and `trim_distribution()`
as well. The package used to claim
otherwise; it was never true.

Deliberate division of labour: `measure_file()` does **not** apply the ppm cutoff, and
`zoi_features()` has no argument for it — every zone clearing the mass-count bounds is
returned so its ppm value can enter the pooled distribution the cutoff is derived from.
The cutoff is applied once, in `aggregate_files()`.

### Two S7 classes

`S7::new_class()`, registered in `.onLoad` via `S7::methods_register()` (`R/zzz.R`).

- **`pm_config`** (`R/pm_config.R`) — every tunable setting in one validated object,
  defaulting to the published Paramounter values. Threaded through the whole pipeline;
  each step function also takes its own bare arguments so it stays testable without a
  config. Properties are declared `class_any` with a `validator` that wraps a `check_*`
  call in `as_message()`.
- **`universal_parameters`** (`R/universal_parameters.R`) — the result: the
  `distributions` list (one finite numeric vector per quantity in `PM_QUANTITIES`,
  empty when unmeasured), plus `files` and `config`. `summary` is a computed getter, so
  it always tracks `distributions`. `print` and `plot` methods live in the same file.

### Translation layer

`to_xcms()`, `to_msdial()`, `to_mzmine()` all read from `point_estimates()`
(`R/point_estimates.R`), the single place where distributions collapse to point values
(max ppm, min noise, the peak-width bounds and, under legacy, their wide-peak
adjustment, …). Change a
conversion rule there and all three translators follow.

Each translator splits into a `*_values()` / `*_table()` internal that is pure numerics
(testable without xcms installed) and a thin exported wrapper that builds the
software-specific objects. Missing distributions produce a named error listing which
quantities are absent.

### Each parameter is measured where it is used (0.3.0)

Raw files can only tell you about stages that work on raw data. Grouping in xcms runs
after detection *and alignment*, so its tolerances are measured on the user's aligned
peaks instead, through a second call to the same translator:

| stage | measured from | parameters |
|---|---|---|
| detection | raw files, `paramounter()` | ppm, peakwidth, noise, snthresh, prefilter |
| merging split peaks | fixed settings, detection `ppm` | `merge`: `MergeNeighboringPeaksParam(expandRt = 4, minProp = 0.75)` |
| alignment anchors | raw files, `paramounter()` | `group` from `to_xcms(params)`: raw `mass_shift`, `rt_shift` |
| alignment | fixed settings | `retention`: `PeakGroupsParam` (Obiwarp under legacy), `samples` as subset |
| final grouping | aligned peaks, `to_xcms(params, data)` | `group`: `binSize`/`ppm`, `bw` |

`to_xcms(params, data)` calls `measure_grouping()` (same file), which runs
`grouping_spread()` (`R/grouping_spread.R`: one `do_groupChromPeaks_density()` pass at a
wide seed window over up to 30 injections, keeping features found in >= 70% and never
twice in one) and `grouping_values()` (m/z window = 2 x quantile of the range, ppm form
when the range grows with m/z; `bw` = `bw_factor` x *median* aligned RT SD). The factor
of two in the m/z window is xcms's half-stepped slicing (`breaks_ppm(by = binSize/2,
ppm = ppm/2)`), not a fit. `bw` uses the median because the 95th percentile of the RT SD
followed the seed bandwidth on the 5-injection urine data, while the median did not. The
`bw` factor was calibrated once on the fasting study's four arms; that data and the
calibration live in `reference/fasting/` (local only). This is new method rather than a
port, so `test-grouping_spread.R` checks it against synthetic peaks with known spread.

xcms's own order is `findChromPeaks` -> `adjustRtime` -> `groupChromPeaks`.
`adjustRtime(PeakGroupsParam)` drops the anchor features, so grouping runs again
afterwards. Obiwarp neither uses nor drops existing features, so grouping *before*
Obiwarp (what the 0.2.0 README taught) leaves features built on unaligned times. Peak
groups are the default alignment: on the urine demo Obiwarp raised the median RT SD of
one ion from 1.13 s to 2.01 s, peak groups lowered it to 1.04 s, and Will's experience
on other studies matches.

The README runs `refineChromPeaks(data, xp$merge)` straight after `findChromPeaks`
(proposal 8, 2026-12-06). At the emitted `peakwidth` centWave finds most lipid peaks
in pieces; unmerged, the fasting lipid arms held 1,440 / 5,711 doubled features against
the hand-tuned arms' 275 / 83, and `grouping_spread()`, which drops any feature twice
in one injection, measured lipid neg's window on 311 of 9,753 seed features. With the
arms' merge, lipid pos matched its arm. `expandRt` and `minProp` are the arms' values,
not measured. `grouping_spread()` was deliberately left as is.

### Validation

`R/validate.R` holds internal `check_*` helpers that `stop()` on failure
(`check_positive_number`, `check_count`, `check_flag`, `check_scalar`, …). All are
`@noRd`. `as_message()` converts a `check_*` call into the `NULL`-or-string form S7
validators expect — that's the bridge between the two validation styles.

Functions validate their arguments up front and error rather than silently coercing.

## Key design decisions

### The `legacy` flag

There is **one master flag**, `pm_config@legacy` (default `FALSE`), and setting it `TRUE`
reproduces the original end-to-end rather than switching a single behaviour. It drives
these, most reached through their own named parameter at the call site:

| Effect | Where | `legacy = TRUE` | `legacy = FALSE` |
|---|---|---|---|
| `width_scans` off-by-one | `zoi_features(legacy_scan_count=)` | `+2` | `+1` |
| Clean-ZOI isolation rule | `flag_isolated_zoi(legacy_isolation=)` | forward-only | both-sides |
| Cross-file matching | `match_zoi_across_files(legacy_first_match=)` | first match | nearest match |
| Mass that ends the walk (Tukey outlier) | `collect_zoi_masses(legacy_walk=)` | kept in `masses` | dropped |
| Walk's intensity test | `collect_zoi_masses(legacy_walk=)` | mean of the bin's centroids | the centroid taken (nearest `reference_mz`) |
| Walk at a scan without its ion | `collect_zoi_masses(legacy_walk=, max_offset=)`, `resolved_half_gap()` | takes the nearest centroid however far | stops beyond half the file's narrowest resolved gap (1st percentile of in-scan centroid gaps / 2) |
| xcms grouping `bw` | `to_xcms()` | hardcoded `5` | data-driven `max(rt_shift)` |
| Tolerance estimates | `point_estimates()` | trim then `max()` | quantile of untrimmed |
| Wide-peak branch | `point_estimates()` | `hi > 35 && ratio > 515` | no branch |
| Peak width in seconds | `measure_file()` | span of the mass walk, above noise | `zoi_base_width()`: base width at 5% of the apex, `NA` where the base is not reached |
| `peakwidth` bounds | `point_estimates()`, `width_lower()` | `ceiling(min) + 4`, `ceiling(max) + 5` | quantiles at `1 - tolerance_quantile` and `width_quantile` (0.9), rounded outwards |
| xcms lower `peakwidth` floor | `xcms_values()`, `measure_file()`'s `scan_interval` | none; `scan_interval` empty | at least 12 × the median per-file mean MS1 scan interval, rounded up to 0.1 s |
| Tolerance zones | `aggregate_files()` | every zone | `ppm`, `ppm_step`, `mz_diff`: isolated, >= `tolerance_min_scans` (default 5). Widths: >= `tolerance_min_scans`, isolated or not, measured and <= `isolation_gap` |
| Width measurability | `measure_file()` | no such rule | base width `NA` where 5% of height < `width_noise_margin` (default 3) × the bin's noise cutoff |
| centWave `integrate` | `xcms_values()` | `1`, edges on the wavelet | `2`, edges on the raw trace (keeps tails) |
| Retention alignment | `to_xcms()$retention` | `ObiwarpParam(binSize = 1)` | `PeakGroupsParam` |
| Post-alignment grouping | `to_xcms(params, data)` | error: no such step in the original | measured on aligned peaks |
| Split-peak merge | `to_xcms()$merge` | none: the original has no merge | `MergeNeighboringPeaksParam`, detection `ppm` |
| MS-DIAL / MZmine alignment tolerances | `point_estimates()` `align_*_shift`, `parameter_table()` | `max()` of the shifts, 3 decimals | `tolerance_quantile` of the whole shifts, no factor of two, rounded up to 4 decimals |
| Shift distributions | `aggregate_files()`, `shift_anchor()` | trimmed top 3% | whole; the anchor grouping trims where it reads, so its `max` is unchanged |
| What the `ppm` estimate is drawn from | `zoi_features()`'s `ppm_step`, `aggregate_files()`, `point_estimates()`, `check_estimates()` | `ppm`, each zone's 2 SD; `ppm_step` empty | `ppm_step`, each zone's largest step from its running mean m/z, what centWave's ROI tests. `ppm` stays 2 SD and sets the cutoff |

`legacy = FALSE` gives the corrected/improved behaviour throughout. When touching any of
these paths, keep the legacy branch intact — it is what the verbatim-port comparisons
are checked against. New intentional divergences belong behind this flag, not in the
shared path.

Two asymmetries in that table worth knowing:

- The first six rows have their own **exported sub-parameter** (the three walk rows
  share `legacy_walk`), so each can be toggled independently of `pm_config`. The
  rest do not — `xcms_values()` reads `params@config@legacy` directly, so `bw` can
  only be switched through the config, and `measure_file()` picks the width the
  same way: `zoi_base_width()` takes no legacy argument, it is simply not called
  under legacy.
- Because the sub-parameters carry their own defaults, they must be kept **in step with**
  `pm_config@legacy`'s default. A mismatch would mean `zoi_features()` called directly
  behaves differently from the same function reached through `paramounter()`.

### Other decisions

- **ppm cutoff**: `ppm_cutoff = NULL` means auto — computed from the pooled ppm
  distribution at `ppm_quantile` (default `0.95`), reproducing part 1 of the original.
  A number sets it manually. Note this is the one place the original has a human in the
  loop, so reproducing published values needs the number passed explicitly — see
  **Reproduction status**.
- **Point estimates live in the translation layer**, not in `universal_parameters`,
  which stays software-agnostic. The ceiling/floor rounding, the peak-width
  quantiles (and under legacy the `+4`/`+5`/`+7` conditional with its 5%-trimmed-mean
  height:width ratio), the
  `max(3, ·)` S/N floor, and unit conversions are all in `point_estimates()`, shared by
  the three translators.
- **Tolerances and thresholds are not the same kind of parameter.** This is the rule
  for when drawing an estimate from the end of a distribution is safe, and it came out
  of a field report on Orbitrap lipidomics (438 injections) with controlled xcms runs.

  A **tolerance** — `ppm`, `mz_diff`, `peakwidth` — governs how a peak is *built*.
  Setting it from an extreme degrades the peaks themselves and downstream filtering
  cannot undo it: `ppm 46` versus `ppm 10` found 1.97× the chromatographic peaks and
  produced ~6% *fewer* features, with QC RSD identical and per-feature m/z spans nearly
  doubled. These are drawn at `tolerance_quantile`.

  A tolerance must also be the quantity the software tests. centWave's ROI step adds
  a centroid to a trace only if it lies within `ppm` of the mean m/z of those before
  it, so outside legacy `ppm` is drawn from `ppm_step`, each zone's largest step from
  its running mean, not from its 2 SD (proposal 10 (a1), 2026-12-06). 2 SD falls
  short, and more the longer the trace: on fasting lipid neg it gave 4 where the
  step gave 5, and at 4 centWave cut the wandering traces short, 295 fewer features
  repeating within 30% batch RSD on the 28 pools, known lipids unchanged. The zone's
  2 SD is still measured: it sets the ppm cutoff, which is part 1 of the original.

  `peakwidth` has one bound of each kind. Its upper bound acts as a tolerance: on
  fasting plasma lipids, raising it from 33-35 s (the 95th percentile of the
  isolated zones' base widths) to 64 or 90 s left every known lipid's integration unchanged and added
  10-80% more peaks. It is drawn at `width_quantile` (0.9), not `tolerance_quantile`:
  a fifth of measured zones span two resolved peaks at one mass, so the top of the
  width distribution is not the widest peaks, and in `CentWave` the 95th percentile
  ran 1.4-1.7× as long as the 90th with no known compound integrated better (fasting
  lipids and HILIC, 2026-12-05). A rule dropping the two-peak zones by the valley
  between them was tried and rejected: the bound tracked the valley threshold, with
  no natural cut. Its lower bound acts as a threshold: 4 s instead of 6 s took the
  narrowest lipids from 54-60% of their area integrated to 83-95%, at the price of
  splits that merging repairs. So it is drawn from the other end, at
  `1 - tolerance_quantile`. For xcms it has a floor as well, 12 MS1 scans
  (proposal 10 (b3), 2026-12-07): `CentWave` turns the bound into a wavelet scale
  per file, `round(lower / mean scan interval / 2)`, and below 6 the extra
  wavelets only split peaks. Every data set lost 9-47% of its repeatable features
  below 6, at 0.4-2.8 s per scan. The floor lives in `xcms_values()` because it
  is `CentWave`'s; MS-DIAL and MZmine keep the quantile.

  A **threshold** — `noise`, `snthresh`, `min_peak_height`, `width_scans` — governs how
  many candidates *pass*. A permissive one only adds candidates, and QC and blank
  filtering remove what does not reproduce. Tightening them was measured to be actively
  harmful: the count of features with QC RSD < 30% fell from 5,880 to 3,944. **Leave
  these on the extremes.** The authors' manual says the same thing in their own words —
  Paramounter "maximize[s] the number of true positive features", accepts "a higher rate
  of false positive features", and tells users to raise thresholds by hand.

  `check_estimates()` reports the estimate-to-median ratio per quantity with this label
  attached, so a user can tell a problem from the design. `mz_diff` is the exception:
  `point_estimates()` rounds it up to 0.01 Da (the original's MS-DIAL rule), which
  alone put it 10-34× the median on the fasting Orbitraps, so its ratio reads the value
  before rounding while `estimate` keeps the rounded one. The `ppm` row reads its median
  from `ppm_step` outside legacy, the distribution the estimate is drawn from.

  Note two quirks that are faithful to the original and deliberately kept: `noise` and
  `width_scans` are trimmed on the tail that is never read, so their `min()` is a raw
  global extreme; and the `ratio > 515` guard compares intensity-per-second against a
  constant calibrated on Bruker Q-TOF counts, so it does not transfer between instrument
  classes. The first is inert in practice (an 11-fold `noise` increase cost 8% of peaks
  and 3% of features). The second is why the wide-peak branch is gone from the default
  path rather than re-tuned.
- **Resolved original inconsistencies**: the demo `XCMS.R` used `integrate = 2` and
  `snthresh = 1.065`, but part 2's computed output uses `integrate = 1` and floors S/N
  at 3. We follow part 2 — the tool's actual output — not the demo script, except
  that `integrate` is `2` outside legacy (2026-12-05): under `1` `CentWave` cut the
  tails off tailing peaks (HILIC known compounds kept a median 62-67% of the tail,
  against 100% under `2`; negative-mode lipids 0.89 against 1.00), with no more splits
  and pooled-QC area RSD within 1.5 points.
- **Export policy**: exactly eight things are `@export`ed — `paramounter()`, the
  `pm_config` and `universal_parameters` classes, `read_ms_data()`, `check_estimates()`,
  and `to_xcms()`, `to_msdial()`, `to_mzmine()`. That is precisely what the README
  teaches. Everything else, the eleven measurement steps and the post-alignment grouping
  measurement included, is `@noRd`. New capability goes behind an existing export
  where it fits (as the grouping measurement went behind `to_xcms(params, data)`):
  the user's ask is plug and play, without more functions to learn.

  Two consequences to keep in mind when editing. First, an internal function has no Rd
  topic, so **`[fn()]` links to one break `document()`** even from another `@noRd` block
  — write `` `fn()` `` instead, and reserve `[fn()]` for the eight. Second, internals
  carry no `@examples`, because an example that `R CMD check` never runs goes stale
  silently; their coverage lives in `tests/` instead.

  Widening the surface again has a cost worth remembering: `find_zoi()` used to return
  a `data.frame` on the hot path, and while it was exported the only way forward was a
  second, bare-vector function beside it. Unexported, the two were folded back into one.

## S7 gotchas (already handled — don't regress)

**Load order.** Referring to another S7 class at the top level creates a load-order
dependency. `universal_parameters` declares `new_property(pm_config, ...)`, which
evaluates the `pm_config` class object as its file is sourced. So `pm_config.R` carries
`@include validate.R` and `universal_parameters.R` carries `@include pm_config.R` to
force the `Collate` order. Default function *arguments* like `config = pm_config()` are
lazy and therefore safe — only top-level evaluation needs `@include`.

**Quote class-valued property defaults.** Write
`new_property(pm_config, default = quote(pm_config()))`, not `default = pm_config()`.
An unquoted default is built once when the class is defined and stored as a *value*,
which breaks documentation two ways: roxygen deparses the stored S7 object into
`config = <object>`, which is not valid R and yields a malformed `\usage`; and an
evaluated `list(...)` default never compares equal to the `list(...)` *call* parsed back
out of the `\usage`, which `R CMD check` reports as a codoc mismatch whose two sides
print identically. `quote()` defers construction to object creation and fixes both.
S7 evaluates the quoted expression in the class's own environment, so an internal helper
such as `empty_distributions()` is safe to call there.

**S7 methods on S4 generics carry no `\usage`.** `plot` is an S4 generic here (via
BiocGenerics), and roxygen renders the method as a bare `plot(x, y, ...)`, which
`R CMD check` reads as documenting `plot` itself and demands an `\alias{plot}` for. The
`\S4method{}` form it would accept cannot express the `paramounter::universal_parameters`
signature — the `::` breaks its `\usage` parser. So that block carries `@usage NULL`.
The method must also take `y`, because the generic it specialises does.

A clean run is **`0 errors, 0 warnings, 0 notes`**; keep it that way.

Default function *arguments* like `config = pm_config()` are lazy and therefore safe —
only top-level construction needs `@include`.

## Style

- snake_case throughout; roxygen2 >= 7.3.0 (required for S7); testthat 3e;
  `test-<file>.R` mirrors `R/<file>.R`.
- Base-R-leaning implementation — `stats`, `graphics`, `S7`, plus `Spectra`/`xcms` at
  the I/O and translation edges. No tidyverse.
- Multi-argument **calls** get one argument per line (trivial constructors stay inline);
  multi-line function **definitions** get one argument per line.
- `stop()` uses `call. = FALSE` with backtick-quoted argument names. Functions validate
  up front and error rather than silently coercing.
- Roxygen blocks are prose-heavy: they explain *why* a step exists, how it relates to its
  neighbours, and where behaviour matches or deviates from the original. Match that
  depth on new functions.
- Every R file opens with a `# <filename>.R` comment.

## Roadmap

The measurement and translation layers are complete and verified, `DESCRIPTION` and the
README are written, and `README.Rmd` knits the demo-data workflow end to end. What
remains:

1. **pkgdown site + CI** (GitHub Actions), if wanted. Note the constraint before
   starting: `README.Rmd` has two live chunks that run the real pipeline, so any job
   that knits it pulls the 61 MB committed data and the full Bioconductor stack.

**Decided against — do not revisit without new information:**

- **Importable-file templates** for MS-DIAL / MZmine. `to_msdial()` and `to_mzmine()`
  return parameter-value tables (plus optional CSV) and that is the intended output;
  users enter the values themselves. Producing drop-in configs would need the full
  format template for a specific named version of each tool, which is an acquisition
  problem rather than a coding one, and the payoff does not justify pinning the package
  to particular tool versions.
- **A vignette.** The README already walks the demo-data workflow step by step with live
  output; a vignette would duplicate it and double the maintenance surface. If long-form
  docs are wanted, write an article on something the README does *not* cover — the
  `legacy` flag's effects, or the `mzwid` diagnosis as a methods note.
- **Dropping the argument checks from the internal step functions.** An
  over-engineering audit (2026-12-04) counted ~300 lines of checks in functions only
  the pipeline calls, each fed by the step before. They stay: they are the house rule
  ("functions validate their arguments up front"), and they let each step be tested
  on its own.
- **Dropping `file =` from `to_msdial()` and `to_mzmine()`.** The same audit noted that
  `write.csv()` does it in one line. It stays: it is public API, and the CSV is the
  intended output.
