# test-grouping_spread.R

# This is new method rather than a port of the original, so the ground truth is
# synthetic: ions with a known m/z and retention-time scatter across injections.

# One peak per ion per injection. `sd_ppm` scales with m/z (Orbitrap-like);
# `sd_da` is constant in Da (the alternative form). Ions are kept far apart in m/z,
# so any doubling in a feature is one that a test planted.
simulate_peaks <- function(
    n_ions = 400,
    n_inj = 20,
    sd_ppm = 2,
    sd_da = 0,
    sd_rt = 2,
    found = 1,
    extra = NULL
) {
  mz0 <- seq(150, 950, length.out = n_ions)
  rt0 <- stats::runif(n_ions, 60, 1200)
  rows <- lapply(seq_len(n_inj), function(j) {
    keep <- stats::runif(n_ions) < found
    m <- mz0[keep]
    cbind(
      mz = m + m * stats::rnorm(length(m), 0, sd_ppm * 1e-6) + stats::rnorm(length(m), 0, sd_da),
      rt = rt0[keep] + stats::rnorm(length(m), 0, sd_rt),
      sample = j
    )
  })
  peaks <- do.call(rbind, c(rows, list(extra)))
  peaks[order(peaks[, "sample"], peaks[, "mz"]), , drop = FALSE]
}

# the q95 of the range of n draws from N(0, 1), by simulation
range_q95 <- function(n) {
  stats::quantile(replicate(20000, diff(range(stats::rnorm(n)))), 0.95, names = FALSE)
}

test_that("ppm is twice the 95th-percentile ppm range of one ion across injections", {
  skip_if_not_installed("xcms")
  set.seed(11)
  for (sd_ppm in c(1, 2, 4)) {
    peaks <- simulate_peaks(sd_ppm = sd_ppm, n_inj = 20)
    s <- grouping_spread(peaks, 1:20, seed_ppm = 40, seed_bw = 30)
    g <- grouping_values(s)
    expect_identical(g$form, "ppm")
    expect_equal(g$ppm, 2 * sd_ppm * range_q95(20), tolerance = 0.12)
    expect_identical(g$binSize, 0.0005)
    expect_gt(nrow(s), 350)
  }
})

test_that("a spread constant in Da gives a fixed binSize and no ppm", {
  skip_if_not_installed("xcms")
  set.seed(12)
  peaks <- simulate_peaks(sd_ppm = 0, sd_da = 0.0004, n_inj = 15)
  s <- grouping_spread(peaks, 1:15, seed_ppm = 20, seed_bw = 30)
  g <- grouping_values(s)
  expect_identical(g$form, "Da")
  expect_identical(g$ppm, 0)
  expect_equal(g$binSize, 2 * 0.0004 * range_q95(15), tolerance = 0.15)
})

test_that("bw is bw_factor times the median aligned retention-time SD", {
  skip_if_not_installed("xcms")
  set.seed(13)
  peaks <- simulate_peaks(sd_rt = 3, n_inj = 20)
  s <- grouping_spread(peaks, 1:20, seed_ppm = 20, seed_bw = 30)
  expect_equal(stats::median(s$rt_sd), 3, tolerance = 0.1)
  med <- stats::median(s$rt_sd)
  expect_identical(grouping_values(s)$bw, ceiling(6 * med * 10) / 10)
  expect_identical(grouping_values(s, bw_factor = 4)$bw, ceiling(4 * med * 10) / 10)
  # the SD does not grow with the number of injections the way a range does
  few <- grouping_spread(peaks, 1:6, seed_ppm = 20, seed_bw = 30)
  expect_equal(stats::median(few$rt_sd), stats::median(s$rt_sd), tolerance = 0.15)
  # and the median barely moves with the seed bandwidth
  narrow <- grouping_spread(peaks, 1:20, seed_ppm = 20, seed_bw = 10)
  expect_equal(stats::median(narrow$rt_sd), med, tolerance = 0.1)
})

test_that("isomers and neighbouring ions are not measured as one ion", {
  skip_if_not_installed("xcms")
  set.seed(14)
  n_inj <- 12
  # an isomer pair (one m/z, 4 s apart) and a neighbour pair (3 ppm apart, same
  # time), in every injection; each lands in one seed window as a doubled feature
  planted <- do.call(rbind, lapply(seq_len(n_inj), function(j) {
    rbind(
      c(mz = 512.3, rt = 300, sample = j),
      c(mz = 512.3, rt = 304, sample = j),
      c(mz = 733.1, rt = 900, sample = j),
      c(mz = 733.1 * (1 + 3e-6), rt = 900, sample = j)
    )
  }))
  peaks <- simulate_peaks(n_ions = 200, n_inj = n_inj, extra = planted)
  s <- grouping_spread(peaks, seq_len(n_inj), seed_ppm = 20, seed_bw = 30)
  # isomers share an m/z, so no slice separates them: always doubled, never kept
  expect_false(any(abs(s$mz - 512.3) < 0.01))
  # neighbours may be split into slices of their own, where each is one clean ion;
  # what must not happen is a kept feature mixing them (their m/z are exact, so
  # one ion alone has zero range and a mix has 2.2 mDa)
  near <- abs(s$mz - 733.1) < 0.01
  expect_true(all(s$mz_range[near] < 1e-6))
  expect_gt(nrow(s), 180)
})

test_that("features found in too few injections are left out", {
  skip_if_not_installed("xcms")
  set.seed(15)
  peaks <- simulate_peaks(n_ions = 300, n_inj = 20, found = 0.5)
  s <- grouping_spread(peaks, 1:20, seed_ppm = 20, seed_bw = 30)
  # found in about half the injections, so few clear the 70% default
  expect_lt(nrow(s), 30)
  expect_gt(nrow(grouping_spread(peaks, 1:20, seed_ppm = 20, seed_bw = 30, min_found = 0.3)), 250)
})

test_that("samples may be scattered indices, and other injections are ignored", {
  skip_if_not_installed("xcms")
  set.seed(16)
  peaks <- simulate_peaks(n_ions = 200, n_inj = 30)
  pools <- c(3, 9, 14, 20, 27, 30)
  s <- grouping_spread(peaks, pools, seed_ppm = 20, seed_bw = 30)
  expect_identical(attr(s, "n_samples"), 6L)
  expect_gt(nrow(s), 180)
})

test_that("a seed too narrow for the spread is reported", {
  skip_if_not_installed("xcms")
  set.seed(17)
  peaks <- simulate_peaks(sd_ppm = 4, n_inj = 20)
  s <- grouping_spread(peaks, 1:20, seed_ppm = 10, seed_bw = 30)
  expect_warning(grouping_values(s), "underestimated")
})

test_that("grouping_spread and grouping_values validate their inputs", {
  skip_if_not_installed("xcms")
  peaks <- cbind(mz = c(100, 200), rt = c(10, 20), sample = c(1, 2))
  expect_error(grouping_spread(peaks[, 1:2], 1:3), "`mz`, `rt` and `sample`")
  expect_error(grouping_spread(peaks, 1:2), "at least 3")
  expect_error(grouping_spread(peaks, 5:7), "has any chromatographic peaks")
  expect_error(grouping_spread(peaks, 1:3, min_found = 0), "min_found")

  tiny <- data.frame(mz = 1:5, mz_range = 0.001, ppm_range = 1, rt_sd = 1)
  expect_error(grouping_values(tiny), "need at least 10")
  expect_error(grouping_values(data.frame(mz = 1)), "grouping_spread")
  few <- data.frame(mz = seq(100, 900, length.out = 50), mz_range = 0.001, ppm_range = 2, rt_sd = 1)
  expect_warning(grouping_values(few), "only 50")
})

test_that("to_xcms refuses data under legacy and anything but an XcmsExperiment", {
  d <- stats::setNames(rep(list(numeric(0)), 9), c(
    "ppm", "mz_diff", "noise", "width_seconds", "width_scans", "sn", "height",
    "mass_shift", "rt_shift"
  ))
  d <- utils::modifyList(d, list(
    ppm = runif(20, 1, 8), noise = runif(20, 100, 5000), width_seconds = runif(20, 5, 30),
    width_scans = sample(3:20, 20, TRUE), sn = runif(20, 3, 50), height = runif(20, 1e4, 1e6),
    mass_shift = runif(5, 0.001, 0.01), rt_shift = runif(5, 1, 30)
  ))
  legacy <- universal_parameters(distributions = d, files = c("a", "b"), config = pm_config(legacy = TRUE))
  expect_error(to_xcms(legacy, data = list()), "not available under `legacy = TRUE`")
  corrected <- universal_parameters(distributions = d, files = c("a", "b"))
  expect_error(to_xcms(corrected, data = list()), "must be an `XcmsExperiment`")
})
