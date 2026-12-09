# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A modern R implementation of the Paramounter method (HuanLab/Paramounter; Guo et al.
2022, *Anal. Chem.* 94:4260), refined since on lipidomics, HILIC and Q-TOF data. It
measures universal LC-MS parameters (mass tolerance, noise, peak width, S/N, peak
height, instrument mass/RT shift) directly from centroided MS data files, then translates them into settings for xcms (primary), MS-DIAL, and MZmine.
The original repository is MIT-licensed, "Copyright (c) 2021 HuanLab", and the
package ships its urine demo files, so `DESCRIPTION` names HuanLab as `cph` beside
Will, who holds the copyright on this package's code, and `inst/COPYRIGHTS`
reproduces their notice (2026-12-08). Jian Guo and Tao Huan are
credited as the method's authors in the README.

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
through `paramounter()`; high-resolution Orbitrap files take much longer.

### The original's behaviour

The package does not reproduce the original and does not aim to. The `v0.5.0` tag
does, with `pm_config(ppm_cutoff = 30, legacy = TRUE)`: 11 of the 12 xcms values
Table S-7 of the SI publishes for the urine files. That is history; do not bring it
back into the package, its tests, or the README.

### Unpublished data (2026-12-08)

The rules were tuned on Will's unpublished Orbitrap lipidomics and HILIC data. Naming
those data sets as Orbitrap HILIC, polar or lipid analyses is fine, and so is calling
them plasma data sets, though that is rarely needed. The repository is public, and
nothing more specific about that data may appear in any committed file, commit
message, or pull request: no study design, injection or pool counts, instrument
model, scan interval, compound names, or any number measured on it. State the direction of a finding ("on Orbitrap lipidomics and HILIC data, a
lower bound below 12 scans cost repeatable features") and quote numbers only from
the urine demo files, which are published. The numbers live in the local-only
notes under `reference/`, which also hold a copy of this file from before
2026-12-08 with the evidence it used to carry. Do not name those notes' folders in a
committed file.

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
of the file. The README's live chunk runs the real pipeline on the urine files.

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
that take hours. That evidence lives in NEWS and the pkgdown
articles, chiefly "Improvements on the published method"
(`vignettes/articles/improvements.Rmd`).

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
conversion rule there and all three translators follow. The factors MS-DIAL and
MZmine apply on top (below) live in `msdial_table()` and `mzmine_table()`, because
they were calibrated in each program.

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
`bw` factor was calibrated once on unpublished Orbitrap data; the calibration lives in
the local notes under `reference/`. `test-grouping_spread.R` checks it against
synthetic peaks with known spread.

xcms's own order is `findChromPeaks` -> `adjustRtime` -> `groupChromPeaks`.
`adjustRtime(PeakGroupsParam)` drops the anchor features, so grouping runs again
afterwards. Obiwarp neither uses nor drops existing features, so grouping *before*
Obiwarp (what the 0.2.0 README taught) leaves features built on unaligned times. Peak
groups are the default alignment: on the urine demo Obiwarp raised the median RT SD of
one ion from 1.13 s to 2.01 s, peak groups lowered it to 1.04 s, and Will's experience
on other studies matches.

The README runs `refineChromPeaks(data, xp$merge)` straight after `findChromPeaks`
(proposal 8, 2026-12-06). At the emitted `peakwidth` centWave finds many lipid peaks
in pieces. Unmerged, Orbitrap lipidomics data held many times the doubled features of
hand-tuned processing, and `grouping_spread()`, which drops any feature found twice
in one injection, measured its window on a small fraction of the seed features.
`expandRt` and `minProp` were chosen by hand, not measured. `grouping_spread()` was
left as is.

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
leave the default output identical on the urine files and three Orbitrap files.

Do not reintroduce a flag for a new change. Make the change, record the evidence in
NEWS and the articles, add an entry to the improvements article, and update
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
  of controlled xcms runs on unpublished Orbitrap lipidomics data.

  A **tolerance** (`ppm`, the apex distance, `peakwidth`) governs how a peak is *built*.
  Setting it from an extreme degrades the peaks themselves and downstream filtering
  cannot undo it: a `ppm` at the distribution's maximum found far more chromatographic
  peaks than one near its bulk, produced *fewer* features, and widened each
  feature's m/z span, with QC RSD unchanged. Tolerances are drawn at
  `tolerance_quantile`.

  A tolerance must also match the test the software applies. centWave's ROI step adds
  a centroid to a trace only if it lies within `ppm` of the mean m/z of the centroids
  already in the trace, so `ppm` comes from `ppm_step`, each zone's largest distance
  from that running mean, not from its 2 SD (proposal 10 (a1), 2026-12-06). 2 SD falls
  short, and more the longer the trace; at the 2 SD value centWave cut wandering
  traces short and fewer features repeated across pooled QCs. The zone's 2 SD is
  still measured, because it sets the ppm cutoff, which is part 1 of the original.

  `peakwidth` has one bound of each kind. Its upper bound acts as a tolerance: raising
  it well past the 95th percentile of the base widths left every known compound's
  integration unchanged and added many peaks. It is drawn at `width_quantile` (0.9),
  not `tolerance_quantile`, because a share of measured zones span two resolved peaks
  at one mass, so the top of the width distribution is not the widest peaks, and the
  95th percentile ran well past the 90th with no known compound integrated better
  (2026-12-05). A rule dropping the two-peak zones by the valley between them was
  tried and rejected: the bound tracked the valley threshold, with no natural cut. Its
  lower bound acts as a threshold: a lower value integrated the narrowest peaks far
  more completely, at the price of splits that merging repairs. So it is drawn from
  the other end, at `1 - tolerance_quantile`. For xcms it has a floor as well, 12 MS1
  scans (proposal 10 (b3), 2026-12-07): `CentWave` turns the bound into a wavelet
  scale per file, `round(lower / mean scan interval / 2)`, and below 6 the extra
  wavelets only split peaks. Every data set tested, the urine files included, lost
  repeatable features below scale 6. The floor lives in `xcms_values()` because it is
  `CentWave`'s.

  MS-DIAL and MZmine test other quantities (2026-12-08, checked in MS-DIAL 5.5 and
  MZmine 4.11 on the urine files and on Orbitrap lipidomics and HILIC data; the
  numbers live in the local-only notes). MZmine's chromatogram builder and MS-DIAL's
  centroid tolerance compare a centroid with the trace's apex mass, so each zone's
  `ppm_apex` and `mz_apex` are measured, and MS-DIAL's mass slice must hold an ion's
  full span, `mz_range`. Both apply `max(abs, ppm)`, so the unused part is emitted as
  0. The factors over the q95 are calibrated, like `bw`'s. MZmine's scan-to-scan
  tolerance is 4× `ppm_apex` (the count peaked at 3-4× and fell past 6× on both
  instrument classes), its join aligner 2× the shifts, and MS-DIAL's alignment 3×
  (4× was little better and opened the HILIC RT window wide enough to merge
  isomers). The clean isolated zones wander less than every trace the programs build.
  MZmine's peak duration range is a post-filter at both ends, so it is a threshold at
  both and runs from the narrowest to the widest `width_seconds`; the q05-q90 range
  dropped known lipids outright. Its minimum search range is ½ the median width, the
  FWHM MZmine's own wizard sets. MS-DIAL compares its minimum peak height with the
  apex minus the higher edge, so it takes the smallest *noise*, not the smallest
  height. MS-DIAL cuts every peak at apex ± 20 points, which no setting reaches, so
  `to_msdial()` warns. The resolver's own height, chromatographic threshold and min
  ratio stay at MZmine's defaults, because changing them did not help.

  A **threshold** (`noise`, `snthresh`, `min_peak_height`, `width_scans`) governs how
  many candidates *pass*. A permissive one only adds candidates, and QC and blank
  filtering remove what does not reproduce. Tightening them was measured to be
  harmful: raising `snthresh` cost many of the features that repeated across pooled
  QCs. **Leave these on the extremes.** The authors' manual says the same thing in their own words —
  Paramounter "maximize[s] the number of true positive features", accepts "a higher rate
  of false positive features", and tells users to raise thresholds by hand.

  `check_estimates()` reports the estimate-to-median ratio per quantity with this label
  attached, so a user can tell a problem from the design. Its rows report the quantile
  each setting starts from, before the MS-DIAL and MZmine factors. The `ppm` row reads
  its median from `ppm_step`, the distribution the estimate is drawn from. `mz_diff`
  (the zones' 2 SD in Da) is still measured and plotted, but no setting reads it.

  Note one quirk that is faithful to the original and deliberately kept: `noise` and
  `width_scans` are trimmed on the tail that is never read, so their `min()` is a raw
  global extreme. It is inert in practice: raising `noise` far above it cost few peaks
  and fewer features. The original's wide-peak branch is gone rather than re-tuned:
  its `ratio > 515` guard compares intensity-per-second against a constant calibrated
  on Bruker Q-TOF counts, so it does not transfer between instrument classes.
- **Resolved original inconsistencies**: the demo `XCMS.R` used `integrate = 2` and
  `snthresh = 1.065`, but part 2's computed output uses `integrate = 1` and floors S/N
  at 3. We follow part 2 — the tool's actual output — not the demo script, except
  that `integrate` is `2` (2026-12-05): under `1` `CentWave` cut the
  tails off tailing peaks of known compounds, which `2` kept whole, with no more
  splits and pooled-QC area RSD essentially unchanged.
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
- Roxygen is short and declarative (Will, 2026-12-08). A block says what the function
  does, what each argument means, and what it returns, in short sentences or a table,
  and an exported block ends with a link to the article that holds the detail. An
  internal step names its step in the method article ("Step 6 of the method").
  Evidence, data sets, counts, comparisons with the original and caveats go in the
  articles and NEWS, never in roxygen. Before then the blocks repeated the articles'
  evidence at length, and the reference pages were unreadable. Exported examples run
  on two urine files inside `\donttest{}`.
- Every R file opens with a `# <filename>.R` comment.

## Roadmap

The measurement and translation layers are complete and verified, `DESCRIPTION` and the
README are written, and `README.Rmd` knits the demo-data workflow end to end. The
MS-DIAL and MZmine exports were checked in the programs themselves (2026-12-08). On
the Orbitrap data both stay short of xcms in repeatable features; on the urine files
MS-DIAL is ahead of it.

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
- Preview the site locally with `pkgdown::build_site()` (pandoc as for the README)
  and serve `docs/` over http.

### Documentation layout (2026-12-07)

The README carries the main points only: what the package does across detection,
alignment and grouping, usage, a one-paragraph summary of the method, and the
tolerance/threshold rule. It summarizes and links; it does not repeat an article.
Everything else is a pkgdown article in `vignettes/articles/` (`.Rbuildignore`d, so
`R CMD check` never builds them; `_pkgdown.yml` orders them):

- `method.Rmd`: every rule of the eleven steps, with at least one figure per step
  (17 in all), each placed beside the text it illustrates and numbered in reading
  order (Will, 2026-12-08). Most follow one ion of the urine files (m/z 536.1588 at
  1232 s). Where that ion cannot show a rule, a figure uses another zone, chosen by
  m/z and retention time: each of the walk's three stop rules has its own example,
  and steps 8 and 9 have theirs. A `stopifnot()` in the hidden data chunk checks
  that each example still shows its rule, so a method change that breaks one fails
  the knit instead of mislabelling a figure. Panels only where they show the same
  thing two ways. Hidden chunks call the internal steps through `paramounter:::`,
  and the captions carry their numbers as inline R; re-read the captions' prose
  after a method change all the same. The article measures the five urine files,
  so it takes about a minute to knit. It names the internal functions
  in code font (never as links: they have no Rd topic). Its step headings carry
  explicit ids (`{#step-6}`), because pandoc turns "Step 6." into a double-hyphen
  anchor; link to `method.html#step-6`.
- `parameters.Rmd`: how distributions become settings, with the evidence. Its one
  live chunk runs `paramounter()` on the urine files for `check_estimates()`.
- `xcms.Rmd`: the xcms workflow, merging, alignment, and the grouping measurement.
- `improvements.Rmd`: each change from the published method.

The README and articles are written in Will's voice: first person plural, present
tense for the method and past tense for experiments, complete sentences, each term
defined once, every number with its unit, and numbers only from the urine files
(see "Unpublished data"). He rejects "X is what Y tests", narration of the API's
shape ("and we call it twice"), colon reveals, em-dash asides, fragments, filler
modifiers and bold lead-ins. The README names only the eight exports. Links from
the README to an article use the absolute site URL, so they work on GitHub as well
as on the site.

**Decided against — do not revisit without new information:**

- **Importable-file templates** for MS-DIAL / MZmine. `to_msdial()` and `to_mzmine()`
  return parameter-value tables (plus optional CSV) and that is the intended output;
  users enter the values themselves. Producing drop-in configs would need the full
  format template for a specific named version of each tool, which is an acquisition
  problem rather than a coding one, and the payoff does not justify pinning the package
  to particular tool versions.
- **A vignette** built by `R CMD check`. Long-form documentation lives in the pkgdown
  articles above instead, which need no `VignetteBuilder` and do not slow the check.
- **Dropping the argument checks from the internal step functions.** An
  over-engineering audit (2026-12-04) counted ~300 lines of checks in functions only
  the pipeline calls, each fed by the step before. They stay: they are the house rule
  ("functions validate their arguments up front"), and they let each step be tested
  on its own.
- **Dropping `file =` from `to_msdial()` and `to_mzmine()`.** The same audit noted that
  `write.csv()` does it in one line. It stays: it is public API, and the CSV is the
  intended output.
