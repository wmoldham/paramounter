# test-to_xcms.R

# a measured run has the step beside 2 SD; tests that need the two apart set
# `ppm_step` themselves
full_dists <- function(...) {
  d <- utils::modifyList(empty_distributions(), list(...))
  if (length(d$ppm_step) == 0L) d$ppm_step <- d$ppm
  d
}

test_that("xcms_values turns known distributions into known settings", {
  d <- full_dists(
    ppm = rep(1, 101), ppm_step = (0:100 + 0.5) / 10,
    noise = c(250.7, 300, 1000), width_seconds = 0:100 + 0.5,
    width_scans = c(3, 5, 9), sn = c(2, 10, 50), height = c(1234.5, 5000),
    mass_shift = (1:100) * 1e-5, rt_shift = (1:100) / 10
  )
  v <- xcms_values(universal_parameters(distributions = d, files = c("a", "b")))
  # ppm: the 95th percentile of the step, 9.55, rounded up; 2 SD is not read
  expect_identical(v$ppm, 10)
  # peakwidth: the 5th and 90th percentiles of the base width, 5.5 and 90.5,
  # rounded outwards
  expect_identical(v$peakwidth, c(5, 91))
  # thresholds: the minimum, rounded down, and S/N no lower than 3
  expect_identical(v$noise, 250)
  expect_identical(v$prefilter, c(3, 250))
  expect_identical(v$snthresh, 3)
  # the grouping alignment anchors on: the largest shift after a 3% trim
  expect_equal(v$bw, 9.7)
  expect_equal(v$binSize, 97e-5)
  # S/N above the floor is kept as measured
  d$sn <- c(4.5, 10)
  expect_identical(xcms_values(universal_parameters(distributions = d, files = c("a", "b")))$snthresh, 4.5)
})

test_that("xcms's lower peak width is at least 12 MS1 scans", {
  set.seed(21)
  # base widths whose 5th percentile is about 4 s
  d <- full_dists(
    ppm = runif(80, 1, 8), noise = runif(80, 100, 5000), width_seconds = c(rep(4.2, 10), runif(70, 6, 60)),
    width_scans = sample(3:40, 80, TRUE), sn = runif(80, 3, 50), height = runif(80, 1e4, 1e6)
  )
  make <- function(interval) {
    universal_parameters(
      distributions = utils::modifyList(d, list(scan_interval = interval)),
      files = paste0("f", seq_along(interval))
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
  # without an interval there is no floor
  expect_identical(xcms_values(make(numeric(0)))$peakwidth[1], q05)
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
  # a minimum would be set by it
  peaks <- seq(15, 34, length.out = 200)
  pw <- function(w) {
    point_estimates(universal_parameters(
      distributions = full_dists(
        ppm = runif(50, 1, 8), noise = runif(50, 100, 5000), width_seconds = w,
        width_scans = sample(3:40, 50, TRUE), sn = runif(50, 3, 50), height = runif(50, 1e4, 1e6)
      ),
      files = "a"
    ))$peakwidth
  }
  set.seed(8)
  expect_identical(pw(c(peaks, 0.6))[1], pw(peaks)[1])
  expect_identical(pw(c(peaks, 0.6))[1], 15)
})

test_that("xcms_values validates, edges on the raw trace, and honours sample_groups", {
  d <- full_dists(ppm = runif(50, 1, 8), noise = runif(50, 100, 5000), width_seconds = runif(50, 5, 45),
                  width_scans = sample(3:40, 50, TRUE), sn = runif(50, 3, 50), height = runif(50, 1e4, 1e6),
                  mass_shift = runif(10, 0.001, 0.01), rt_shift = runif(10, 1, 30))
  up <- universal_parameters(distributions = d, files = c("a", "b"))
  # integrate = 2 finds peak edges on the raw trace, which keeps the tails of
  # tailing peaks
  expect_identical(xcms_values(up)$integrate, 2L)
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
  up <- universal_parameters(distributions = d, files = c("a", "b"))
  xp <- to_xcms(up)
  expect_named(xp, c("chrom_peaks", "group", "retention", "merge"))
  expect_s4_class(xp$chrom_peaks, "CentWaveParam")
  expect_s4_class(xp$group, "PeakDensityParam")
  # peak-group alignment, as the fasting study aligned; no subset without samples
  expect_s4_class(xp$retention, "PeakGroupsParam")
  expect_identical(xp$retention@minFraction, 0.9)
  expect_identical(xp$retention@span, 0.4)
  expect_length(xp$retention@subset, 0L)
  # ppm is the tolerance quantile rather than the maximum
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
})

test_that("to_xcms warns and falls back when shifts are unavailable", {
  skip_if_not_installed("xcms")
  d <- full_dists(ppm = runif(20, 1, 8), noise = runif(20, 100, 5000), width_seconds = runif(20, 5, 30),
                  width_scans = sample(3:20, 20, TRUE), sn = runif(20, 3, 50), height = runif(20, 1e4, 1e6))
  up <- universal_parameters(distributions = d, files = "a")
  expect_warning(to_xcms(up), "shifts unavailable")
})
