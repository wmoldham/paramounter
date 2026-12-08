# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A modern R implementation of the Paramounter method (HuanLab/Paramounter; Guo et al.
2022, *Anal. Chem.* 94:4260), refined since on lipidomics, HILIC and Q-TOF data. It
measures universal LC-MS parameters (mass tolerance, noise, peak width, S/N, peak
height, instrument mass/RT shift) directly from centroided MS data files, then translates them into settings for xcms (primary), MS-DIAL, and MZmine.
Original authors Jian Guo and Tao Huan are credited as copyright holders in
`DESCRIPTION`.

Distribution is GitHub-only. Object system is S7. The MS stack is modern
xcms/`Spectra`, not legacy MSnbase/xcmsSet.

### Reference material

The original scripts are kept for reference in `reference/` — gitignored and
`.Rbuildignore`d, so they are local-only:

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

Runtime is ~4.2 s per file, ~21 s for all five urine files, measured end to end
through `paramounter()`; a lipid pool file takes ~85 s.

### The original's behaviour

The package does not reproduce the original and does not aim to. The `v0.5.0` tag
does, with `pm_config(ppm_cutoff = 30, legacy = TRUE)`: 11 of the 12 xcms values
Table S-7 of the SI publishes for the urine files. That is history; do not bring it
back into the package, its tests, or the README.

## Commands

Everything runs through `Rscript -e` from the package root.

```r
devtools::test()                                   # full suite (~4.5k assertions, a few minutes)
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
**4,488 passing, 0 failures, 1 skip**. Bioconductor dependencies
(S7, Spectra, xcms) install via BiocManager; when bioconductor.org returns 504s, the
reliable mirror is `https://ftp.gwdg.de/pub/misc/bioconductor`.

## Testing

**The tests show the method works on its own terms.** Each step is tested on inputs
whose right answer is known by construction: hand-worked cases, synthetic peaks of
known m/z, width and spread, and distributions whose quantiles the comment works out.
Where a step has many interacting conditions, as the mass-trace walk does, a
randomised test states the rule as properties every input must satisfy (each scan
walked passes the stop conditions; the scan past each edge fails one) and counts that
the fixture reaches every case.

No test compares the package against a second implementation, the original
included. Agreement with another implementation shows the two are consistent, not
that the rule is right, and it makes every change twice. The original's code was
removed from the tests on 2026-12-07; each of its replaced behaviours (the walk on
the bin mean, the kept outlier, forward-only isolation, first-match pairing, the
extra scan, tolerances at the maximum) was put back in a scratch copy and failed
the new tests.

When a rule changes, change the known answer and show in the comment where the new
number comes from. To check a new test guards a rule, break the rule in a scratch
copy and watch the test fail.

What the tests cannot show is that a rule is *better*: that comes from known
compounds and repeatable features on real studies, data that cannot ship and runs
that take hours. That evidence lives in the roxygen block, NEWS, and the README's
"Improvements on the published method" list.

`test-paramounter.R` pins the output on two shipped urine files, read through
`Spectra`: a regression guard, not a claim of correctness. When a change is meant to
move those numbers, update them and say why in NEWS. The other Bioconductor-facing
piece, building xcms objects, is checked by running it.

## Architecture

### The pipeline

`paramounter(files, config, reader)` (`R/paramounter.R`) is the only entry point and is
thin: it validates, calls `reader` once per file, calls `measure_file()` per file, and
hands the results to `aggregate_files()`.

- **`measure_file()`** (`R/measure_file.R`, not exported) is the per-file chain and the
  best single file to read to understand the method. For each file it runs
  `bin_peaks()` → per bin `assemble_bin_traces()` → `smooth_intensity()` →
  `estimate_noise()` → `find_zoi()` → `flag_isolated_zoi()` → per zone
  `collect_zoi_masses()` → `zoi_features()`, then `zoi_base_width()` for the
  zone's width in seconds, where 5% of the height clears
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
(max ppm, min noise, the peak-width bounds, …). Change a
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
| alignment | fixed settings | `retention`: `PeakGroupsParam`, `samples` as subset |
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
calibration live in `reference/fasting/` (local only). `test-grouping_spread.R` checks
it against synthetic peaks with known spread.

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

### No `legacy` flag

Until 0.5.0 a master flag, `pm_config@legacy`, reproduced the original end to end,
and the step functions carried their own `legacy_*` switches. It was removed on
2026-12-07: the corrected path had been the default since 0.1.0, every legacy
branch doubled the code a change had to keep in step, and its one remaining use,
reproducing Table S-7, is served by the `v0.5.0` tag. The removal was checked to
leave the default output identical on the urine files and three fasting files.

Do not reintroduce a flag for a new change. Make the change, record the evidence in
the roxygen block and NEWS, add an entry to the README's improvements list, and update
the tests' known answers.

### Other decisions

- **ppm cutoff**: `ppm_cutoff = NULL` means auto — computed from the pooled ppm
  distribution at `ppm_quantile` (default `0.95`), reproducing part 1 of the original.
  A number sets it manually.
- **Point estimates live in the translation layer**, not in `universal_parameters`,
  which stays software-agnostic. The ceiling/floor rounding, the peak-width
  quantiles, the `max(3, ·)` S/N floor, and unit conversions are all in `point_estimates()`, shared by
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
  it, so `ppm` is drawn from `ppm_step`, each zone's largest step from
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
  from `ppm_step`, the distribution the estimate is drawn from.

  Note one quirk that is faithful to the original and deliberately kept: `noise` and
  `width_scans` are trimmed on the tail that is never read, so their `min()` is a raw
  global extreme. It is inert in practice (an 11-fold `noise` increase cost 8% of peaks
  and 3% of features). The original's wide-peak branch is gone rather than re-tuned:
  its `ratio > 515` guard compares intensity-per-second against a constant calibrated
  on Bruker Q-TOF counts, so it does not transfer between instrument classes.
- **Resolved original inconsistencies**: the demo `XCMS.R` used `integrate = 2` and
  `snthresh = 1.065`, but part 2's computed output uses `integrate = 1` and floors S/N
  at 3. We follow part 2 — the tool's actual output — not the demo script, except
  that `integrate` is `2` (2026-12-05): under `1` `CentWave` cut the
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
remains: field-validating the MS-DIAL and MZmine exports in the programs themselves,
and checking that each of their tolerances is the quantity that program tests.

### CI and the site (2026-12-07)

- `.github/workflows/R-CMD-check.yaml` runs `R CMD check` on Ubuntu, R release, on
  every push to `main`, every pull request, and on the 1st of each month. The monthly
  run is the point: it catches a Bioconductor, `xcms` or `Spectra` release that breaks
  the package with no change here. GitHub disables scheduled runs after 60 days
  without a commit; re-enable them on the Actions tab.
- `.github/workflows/pkgdown.yaml` builds the site on every push and pull request and
  deploys it from `main` to the `gh-pages` branch, served at
  <https://wmoldham.github.io/paramounter/>. Neither workflow knits `README.Rmd`: the
  site uses the committed `README.md`, so re-knit and commit it when the output moves.
- pkgdown renders every `.md` in the package root as a public page, with no setting to
  exclude one. That is why this file lives at `.claude/CLAUDE.md`, not the root; do
  not move it back.
- `_pkgdown.yml` loads mermaid from a CDN in the page header to draw the README's
  flowchart, which GitHub draws natively and pkgdown shows as code.
- Preview the site locally with `pkgdown::build_site()` (pandoc as for the README)
  and serve `docs/` over http; a `file://` preview cannot load mermaid.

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
  evidence behind each difference from the original, or the `mzwid` diagnosis as a
  methods note.
- **Dropping the argument checks from the internal step functions.** An
  over-engineering audit (2026-12-04) counted ~300 lines of checks in functions only
  the pipeline calls, each fed by the step before. They stay: they are the house rule
  ("functions validate their arguments up front"), and they let each step be tested
  on its own.
- **Dropping `file =` from `to_msdial()` and `to_mzmine()`.** The same audit noted that
  `write.csv()` does it in one line. It stays: it is public API, and the CSV is the
  intended output.
