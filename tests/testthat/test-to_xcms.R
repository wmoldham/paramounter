# test-to_xcms.R

# a measured run has the step beside 2 SD outside legacy; tests that need the
# two apart set `ppm_step` themselves
full_dists <- function(...) {
  d <- utils::modifyList(empty_distributions(), list(...))
  if (length(d$ppm_step) == 0L) d$ppm_step <- d$ppm
  d
}

test_that("xcms_values reproduces the original point estimates", {
  orig_xcms_values <- function(d, legacy = TRUE) {
    # tolerance quantities: the maximum under legacy, otherwise the 0.95 quantile
    up <- function(x) if (legacy) max(x) else stats::quantile(x, 0.95, names = FALSE)
    # outside legacy ppm is drawn from the step from the running mean, not 2 SD
    maxppm <- ceiling(up(if (legacy) d$ppm else d$ppm_step)); minnoise <- floor(min(d$noise))
    W <- mean(d$width_seconds, trim = 0.05, na.rm = TRUE); H <- mean(d$height, trim = 0.05, na.rm = TRUE); ratio <- H / W
    # the wide-peak branch exists only under legacy; otherwise the bounds are
    # the 0.05 and 0.9 quantiles of the base widths, rounded outwards
    if (legacy) {
      lo <- ceiling(min(d$width_seconds)) + 4
      hi <- max(d$width_seconds)
      if (hi > 35 & ratio > 515) {
        minpeakwidth <- 0; maxpeakwidth <- (ceiling(hi) + 7) / 2
      } else {
        minpeakwidth <- lo; maxpeakwidth <- ceiling(hi) + 5
      }
    } else {
      minpeakwidth <- floor(stats::quantile(d$width_seconds, 0.05, names = FALSE))
      maxpeakwidth <- ceiling(stats::quantile(d$width_seconds, 0.9, names = FALSE))
    }
    minpeakscan <- floor(min(d$width_scans)); minSN <- min(d$sn); if (minSN < 3) minSN <- 3
    # the shifts arrive trimmed under legacy; outside it they arrive whole and
    # the anchor grouping trims them where it reads them, as part 2 does
    anchor <- function(x) if (legacy) max(x) else max(x[order(x)][1:round(length(x) * 0.97)])
    bw <- 5; if (!legacy && length(d$rt_shift) > 0) bw <- anchor(d$rt_shift)
    list(ppm = maxppm, min_pw = minpeakwidth, max_pw = maxpeakwidth, snthresh = minSN,
         pf_k = minpeakscan, pf_I = minnoise, noise = minnoise, bw = bw, binSize = anchor(d$mass_shift))
  }
  gen <- function(branch) {
    n <- sample(50:150, 1)
    ws <- if (branch == "wide") runif(n, 5, 60) else runif(n, 3, 28)
    ht <- if (branch == "lowratio") runif(n, 5, 40) else runif(n, 1e4, 1e6)
    full_dists(ppm = runif(n, 1, 8), ppm_step = runif(n, 1, 12), noise = runif(n, 100, 5000), width_seconds = ws,
               width_scans = sample(3:40, n, TRUE), sn = runif(n, 3, 50), height = ht,
               mass_shift = runif(sample(5:30, 1), 0.001, 0.01), rt_shift = runif(sample(5:30, 1), 1, 30))
  }
  set.seed(505)
  for (rep in 1:300) {
    d <- gen(sample(c("wide", "narrow", "lowratio"), 1)); legacy <- sample(c(TRUE, FALSE), 1)
    up <- universal_parameters(distributions = d, files = c("a", "b"), config = pm_config(legacy = legacy))
    v <- xcms_values(up); a <- orig_xcms_values(d, legacy)
    expect_equal(v$ppm, a$ppm)
    expect_equal(v$peakwidth, c(a$min_pw, a$max_pw))
    expect_equal(v$snthresh, a$snthresh)
    expect_equal(v$prefilter, c(a$pf_k, a$pf_I))
    expect_equal(v$noise, a$noise)
    expect_equal(v$bw, a$bw)
    expect_equal(v$binSize, a$binSize)
  }
})

test_that("the wide-peak branch and its magic constants apply only under legacy", {
  # widths past 35 s with large heights: the legacy branch fires here
  d <- full_dists(
    ppm = runif(80, 1, 8), noise = runif(80, 100, 5000),
    width_seconds = runif(80, 5, 60), width_scans = sample(3:40, 80, TRUE),
    sn = runif(80, 3, 50), height = runif(80, 1e4, 1e6),
    mass_shift = runif(10, 0.001, 0.01), rt_shift = runif(10, 1, 30)
  )
  make <- function(legacy) {
    universal_parameters(
      distributions = d, files = c("a", "b"), config = pm_config(legacy = legacy)
    )
  }
  legacy <- xcms_values(make(TRUE))$peakwidth
  corrected <- xcms_values(make(FALSE))$peakwidth

  # legacy: the branch fires, zeroing the lower bound and halving the upper
  expect_identical(legacy[1], 0)
  expect_identical(legacy[2], (ceiling(max(d$width_seconds)) + 7) / 2)

  # corrected: no branch, the lower and upper quantiles of the base width
  expect_identical(corrected[1], floor(stats::quantile(d$width_seconds, 0.05, names = FALSE)))
  expect_gt(corrected[1], 0)
  expect_identical(
    corrected[2],
    ceiling(stats::quantile(d$width_seconds, 0.9, names = FALSE))
  )
})

test_that("xcms's lower peak width is at least 12 MS1 scans", {
  set.seed(21)
  # base widths whose 5th percentile is about 4 s
  d <- full_dists(
    ppm = runif(80, 1, 8), noise = runif(80, 100, 5000), width_seconds = c(rep(4.2, 10), runif(70, 6, 60)),
    width_scans = sample(3:40, 80, TRUE), sn = runif(80, 3, 50), height = runif(80, 1e4, 1e6)
  )
  make <- function(interval, legacy = FALSE) {
    universal_parameters(
      distributions = utils::modifyList(d, list(scan_interval = interval)),
      files = paste0("f", seq_along(interval)),
      config = pm_config(legacy = legacy)
    )
  }
  q05 <- point_estimates(make(numeric(0)))$peakwidth[1]
  expect_identical(q05, 4)
  # the median file's interval, 12 scans, rounded up to 0.1 s: lipid neg's 0.374 s
  expect_identical(xcms_values(make(c(0.35, 0.374, 0.39)))$peakwidth[1], 4.5)
  # on the grid already, not pushed a step up by floating-point error
  expect_identical(xcms_values(make(rep(0.5, 3)))$peakwidth[1], 6)
  # above the floor the percentile stands: 12 x 0.25 s is 3 s
  expect_identical(xcms_values(make(rep(0.25, 3)))$peakwidth[1], q05)
  # the upper bound does not move
  expect_identical(xcms_values(make(rep(0.5, 3)))$peakwidth[2], point_estimates(make(numeric(0)))$peakwidth[2])
  # the floor is CentWave's: MS-DIAL and MZmine keep the percentile
  expect_identical(point_estimates(make(rep(0.5, 3)))$peakwidth[1], q05)
  # the original has no floor, even given an interval
  legacy <- point_estimates(make(numeric(0), legacy = TRUE))$peakwidth
  expect_identical(xcms_values(make(rep(0.5, 3), legacy = TRUE))$peakwidth, legacy)
  # a floor at or over the upper bound is an error naming both
  expect_error(xcms_values(make(rep(6, 3))), "72 s, reaches its upper bound")
})

test_that("the upper peak width follows width_quantile, the lower tolerance_quantile", {
  set.seed(12)
  d <- full_dists(
    ppm = runif(80, 1, 8), noise = runif(80, 100, 5000), width_seconds = runif(80, 5, 60),
    width_scans = sample(3:40, 80, TRUE), sn = runif(80, 3, 50), height = runif(80, 1e4, 1e6)
  )
  pw <- function(...) point_estimates(universal_parameters(distributions = d, files = "a", config = pm_config(...)))
  q <- function(p) stats::quantile(d$width_seconds, p, names = FALSE)
  expect_identical(pw(width_quantile = 0.95)$peakwidth, c(floor(q(0.05)), ceiling(q(0.95))))
  expect_identical(pw(tolerance_quantile = 0.9)$peakwidth, c(floor(q(0.1)), ceiling(q(0.9))))
  # ppm does not follow width_quantile
  expect_identical(pw(width_quantile = 0.5)$max_ppm, pw()$max_ppm)
})

test_that("one 2-scan zone among 200 peaks does not set the lower peak width", {
  # under 35 s, so the original's wide-peak branch stays out of it
  peaks <- seq(15, 34, length.out = 200)
  make <- function(w, legacy) {
    universal_parameters(
      distributions = full_dists(
        ppm = runif(50, 1, 8), noise = runif(50, 100, 5000), width_seconds = w,
        width_scans = sample(3:40, 50, TRUE), sn = runif(50, 3, 50), height = runif(50, 1e4, 1e6)
      ),
      files = "a",
      config = pm_config(legacy = legacy)
    )
  }
  pw <- function(w, legacy) point_estimates(make(w, legacy))$peakwidth
  set.seed(8)
  expect_identical(pw(c(peaks, 0.6), FALSE)[1], pw(peaks, FALSE)[1])
  expect_identical(pw(c(peaks, 0.6), FALSE)[1], 15)
  # the original's minimum is set by it
  expect_identical(pw(c(peaks, 0.6), TRUE)[1], ceiling(0.6) + 4)
})

test_that("the corrected peak width does not depend on the 515 ratio constant", {
  # the ratio is height-over-width, so scaling every height moves it by the same
  # factor -- crossing 515 in either direction. Under legacy that flips the
  # branch; the corrected path must not notice at all.
  base <- full_dists(
    ppm = runif(60, 1, 8), noise = runif(60, 100, 5000),
    width_seconds = runif(60, 5, 60), width_scans = sample(3:40, 60, TRUE),
    sn = runif(60, 3, 50), height = runif(60, 1e4, 1e6),
    mass_shift = runif(10, 0.001, 0.01), rt_shift = runif(10, 1, 30)
  )
  scaled <- base
  scaled$height <- base$height / 1e4 # ratio now far below 515

  pw <- function(d, legacy) {
    xcms_values(universal_parameters(
      distributions = d, files = c("a", "b"), config = pm_config(legacy = legacy)
    ))$peakwidth
  }
  expect_false(identical(pw(base, TRUE), pw(scaled, TRUE)))
  expect_identical(pw(base, FALSE), pw(scaled, FALSE))
})

test_that("xcms_values validates, floors bw under legacy, and honours sample_groups", {
  d <- full_dists(ppm = runif(50, 1, 8), noise = runif(50, 100, 5000), width_seconds = runif(50, 5, 45),
                  width_scans = sample(3:40, 50, TRUE), sn = runif(50, 3, 50), height = runif(50, 1e4, 1e6),
                  mass_shift = runif(10, 0.001, 0.01), rt_shift = runif(10, 1, 30))
  expect_equal(xcms_values(universal_parameters(distributions = d, files = c("a", "b"), config = pm_config(legacy = TRUE)))$bw, 5)
  # integrate: the original's 1 under legacy, edges on the raw trace otherwise
  expect_identical(xcms_values(universal_parameters(distributions = d, files = c("a", "b"), config = pm_config(legacy = TRUE)))$integrate, 1L)
  expect_identical(xcms_values(universal_parameters(distributions = d, files = c("a", "b")))$integrate, 2L)
  expect_gt(xcms_values(universal_parameters(distributions = d, files = c("a", "b"), config = pm_config(legacy = FALSE)))$bw, 0)
  up <- universal_parameters(distributions = d, files = c("a", "b"))
  expect_identical(xcms_values(up, sample_groups = c("A", "B"))$sample_groups, c("A", "B"))

  d_empty <- full_dists(noise = runif(5, 1, 10), width_seconds = runif(5, 1, 10),
                        width_scans = sample(3:9, 5, TRUE), sn = runif(5, 3, 10), height = runif(5, 1e3, 1e4))
  up_empty <- universal_parameters(distributions = d_empty, files = "a")
  expect_error(xcms_values(up_empty), "no measurements for ppm")
})

test_that("to_xcms validates its inputs", {
  d <- full_dists(ppm = runif(20, 1, 8), noise = runif(20, 100, 5000), width_seconds = runif(20, 5, 30),
                  width_scans = sample(3:20, 20, TRUE), sn = runif(20, 3, 50), height = runif(20, 1e4, 1e6),
                  mass_shift = runif(5, 0.001, 0.01), rt_shift = runif(5, 1, 30))
  up <- universal_parameters(distributions = d, files = c("a", "b"))
  expect_error(to_xcms("x"), "universal_parameters object")
  expect_error(to_xcms(up, sample_groups = character(0)), "at least one entry")
})

test_that("sample_groups may describe more files than were measured", {
  skip_if_not_installed("xcms")
  # the intended workflow: measure a few representative injections, process many
  d <- full_dists(ppm = runif(20, 1, 8), noise = runif(20, 100, 5000), width_seconds = runif(20, 5, 30),
                  width_scans = sample(3:20, 20, TRUE), sn = runif(20, 3, 50), height = runif(20, 1e4, 1e6),
                  mass_shift = runif(5, 0.001, 0.01), rt_shift = runif(5, 1, 30))
  up <- universal_parameters(distributions = d, files = c("a", "b"))
  groups <- rep(c("QC", "sample"), length.out = 216)
  xp <- to_xcms(up, sample_groups = groups)
  expect_identical(xp$group@sampleGroups, groups)
  expect_length(xp$group@sampleGroups, 216L)
})

test_that("to_xcms stops when samples reach past the measured files without sample_groups", {
  d <- full_dists(ppm = runif(20, 1, 8), noise = runif(20, 100, 5000), width_seconds = runif(20, 5, 30),
                  width_scans = sample(3:20, 20, TRUE), sn = runif(20, 3, 50), height = runif(20, 1e4, 1e6),
                  mass_shift = runif(5, 0.001, 0.01), rt_shift = runif(5, 1, 30))
  up <- universal_parameters(distributions = d, files = letters[1:5])
  expect_error(to_xcms(up, samples = c(1, 3, 40)), "set `sample_groups`")
  skip_if_not_installed("xcms")
  xp <- to_xcms(up, samples = c(1, 3, 40), sample_groups = rep(1L, 40))
  expect_length(xp$group@sampleGroups, 40L)
  xp <- to_xcms(up, samples = c(1, 3, 5))
  expect_length(xp$group@sampleGroups, 5L)
})

test_that("to_xcms builds the xcms parameter objects", {
  skip_if_not_installed("xcms")
  d <- full_dists(ppm = runif(40, 1, 8), noise = runif(40, 100, 5000), width_seconds = runif(40, 5, 30),
                  width_scans = sample(3:20, 40, TRUE), sn = runif(40, 3, 50), height = runif(40, 1e4, 1e6),
                  mass_shift = runif(10, 0.001, 0.01), rt_shift = runif(10, 1, 30))
  up <- universal_parameters(distributions = d, files = c("a", "b"), config = pm_config(legacy = FALSE))
  xp <- to_xcms(up)
  expect_named(xp, c("chrom_peaks", "group", "retention", "merge"))
  expect_s4_class(xp$chrom_peaks, "CentWaveParam")
  expect_s4_class(xp$group, "PeakDensityParam")
  # peak-group alignment, as the fasting study aligned; no subset without samples
  expect_s4_class(xp$retention, "PeakGroupsParam")
  expect_identical(xp$retention@minFraction, 0.9)
  expect_identical(xp$retention@span, 0.4)
  expect_length(xp$retention@subset, 0L)
  # legacy = FALSE, so ppm is the tolerance quantile rather than the maximum
  expect_equal(xp$chrom_peaks@ppm, ceiling(stats::quantile(d$ppm, 0.95, names = FALSE)))
  # the merge joins split peaks at the detection ppm, with the fasting arms' settings
  expect_s4_class(xp$merge, "MergeNeighboringPeaksParam")
  expect_identical(xp$merge@ppm, xp$chrom_peaks@ppm)
  expect_identical(xp$merge@expandRt, 4)
  expect_identical(xp$merge@minProp, 0.75)

  # samples become the alignment subset
  qc <- c(3L, 10L, 17L, 24L)
  expect_identical(to_xcms(up, samples = qc, sample_groups = rep(1L, 24))$retention@subset, qc)
  expect_error(to_xcms(up, samples = 1:2), "at least 3 distinct")

  # legacy keeps the original's Obiwarp
  leg <- universal_parameters(distributions = d, files = c("a", "b"), config = pm_config(legacy = TRUE))
  expect_s4_class(to_xcms(leg)$retention, "ObiwarpParam")
  expect_identical(to_xcms(leg)$retention@binSize, 1)
  # and has no merge
  expect_named(to_xcms(leg), c("chrom_peaks", "group", "retention"))
})

test_that("to_xcms warns and falls back when shifts are unavailable", {
  skip_if_not_installed("xcms")
  d <- full_dists(ppm = runif(20, 1, 8), noise = runif(20, 100, 5000), width_seconds = runif(20, 5, 30),
                  width_scans = sample(3:20, 20, TRUE), sn = runif(20, 3, 50), height = runif(20, 1e4, 1e6))
  up <- universal_parameters(distributions = d, files = "a")
  expect_warning(to_xcms(up), "shifts unavailable")
})
