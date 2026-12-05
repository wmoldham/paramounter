# test-zoi_base_width.R

# one centroid per scan; an intensity of 0 leaves the scan empty
one_ion <- function(int) lapply(int, function(v) if (v > 0) v else numeric(0))

test_that("the edges are interpolated between scans", {
  # a triangle is linear, so interpolation is exact: apex 100 at scan 11,
  # 10 per scan either side, crossing 5 at scans 1.5 and 20.5, 50 at 6 and 16
  int <- c(seq(0, 100, 10), seq(90, 0, -10))
  rtime <- seq(0, by = 0.5, length.out = 21)
  w <- function(fraction) {
    zoi_base_width(one_ion(int), 1L, 21L, 11L, rtime, fraction = fraction)
  }
  expect_equal(w(0.05), 19 * 0.5)
  expect_equal(w(0.5), 10 * 0.5)
  expect_equal(w(1), 0)
})

test_that("the trace is the target ion, not the bin's mean", {
  # noise centroids under the ion at every other scan pull the bin's mean down
  # there, which moves its 5% edges; the most intense centroid is still the ion
  int <- c(seq(0, 100, 10), seq(90, 0, -10)) + 1
  set.seed(7)
  noise <- runif(21, 0, 1)
  with_noise <- lapply(seq_along(int), function(s) if (s %% 2 == 0) c(noise[s], int[s]) else int[s])
  rtime <- seq_len(21)
  clean <- zoi_base_width(one_ion(int), 1L, 21L, 11L, rtime)
  expect_equal(zoi_base_width(with_noise, 1L, 21L, 11L, rtime), clean)
  bin_mean <- vapply(with_noise, mean, numeric(1))
  expect_false(isTRUE(all.equal(zoi_base_width(one_ion(bin_mean), 1L, 21L, 11L, rtime), clean)))
})

test_that("a peak abutting a neighbour is measured up to it, never into it", {
  # peak A (apex 1000, sigma 3 scans) and a larger B 20 scans later, in one bin,
  # split by find_zoi() where the trace falls under the cutoff
  a <- 1000 * exp(-0.5 * ((1:40 - 10) / 3)^2)
  b <- 5000 * exp(-0.5 * ((1:40 - 30) / 3)^2)
  rtime <- seq(0, by = 2, length.out = 40)
  width_a <- function(int, cutoff) {
    zones <- find_zoi(int, cutoff)
    expect_length(zones$apex, 2L)
    zoi_base_width(one_ion(int), zones$start[1], zones$end[1], zones$apex[1], rtime)
  }
  # a valley under 5% of A's apex: A's base is reached before B, and its width
  # is its own, 2 * sqrt(2 * log(20)) * sigma (to 1.3%: interpolating a sigma of
  # three scans)
  expect_equal(width_a(pmax(a + b, 10), 40), 2 * sqrt(2 * log(20)) * 3 * 2, tolerance = 0.02)
  # a valley of 80, under a cutoff of 100 but above 5% of A: A's left base is
  # reached, its right one only by climbing into B, so A has no base width
  int <- pmax(a + b, 80)
  int[1:3] <- 10
  expect_true(is.na(width_a(int, 100)))
  # left to run on, the walk would have climbed through B
  int[40] <- 10
  expect_gt(zoi_base_width(one_ion(int), 1L, 40L, 10L, rtime), 60)
})

test_that("a peak whose base is in the noise has no base width", {
  # 5% of 600 is 30, under a cutoff of 100 and under the noise of 50 on each
  # side of the zone (scans 6-10): the base is never reached
  int <- c(rep(50, 5), 200, 400, 600, 400, 200, rep(50, 5))
  expect_true(is.na(zoi_base_width(one_ion(int), 6L, 10L, 8L, seq_along(int))))
  # one side is enough to leave it unmeasured
  int[1:5] <- 10
  expect_true(is.na(zoi_base_width(one_ion(int), 6L, 10L, 8L, seq_along(int))))
  # with the noise at 10 on both sides, the 5% crossing lies one scan outside
  # the zone, and the edge is interpolated there
  int[11:15] <- 10
  expect_equal(
    zoi_base_width(one_ion(int), 6L, 10L, 8L, seq_along(int)),
    (10 + 170 / 190) - (5 + 20 / 190)
  )
})

test_that("the trace is smoothed as the bin's chromatogram is", {
  int <- c(0, 5, 40, 20, 100, 30, 60, 10, 0)
  rtime <- seq_along(int)
  expect_equal(
    zoi_base_width(one_ion(int), 1L, 9L, 5L, rtime, half_window = 2L, fraction = 0.5),
    zoi_base_width(one_ion(smooth_intensity(int, 2L)), 1L, 9L, 5L, rtime, fraction = 0.5)
  )
})

# one Gaussian ion of sd `sigma` scans and apex `h`, on a floor of noise
# centroids in its bin, as the per-scan lists measure_file() takes. The noise
# centroids lie at least 0.008 Da (27 ppm) below the ion, a separation picked by
# hand to keep them in its bin and apart from it. Anywhere in the bin, some
# would sit within a ppm of the ion, and the walk, which stops beyond half the
# file's narrowest in-scan gap, would end at the apex.
gaussian_ion <- function(h, sigma = 4, dt = 0.5, n = 120) {
  mz <- vector("list", n)
  int <- vector("list", n)
  for (s in seq_len(n)) {
    g <- h * exp(-0.5 * ((s - n / 2) / sigma)^2)
    pm <- c(runif(1, 300.101, 300.112), if (g > 1) 300.12 + rnorm(1, 0, 300.12 * 3e-6))
    pv <- c(runif(1, 50, 150), if (g > 1) g)
    o <- order(pm)
    mz[[s]] <- pm[o]
    int[[s]] <- pv[o]
  }
  # bin edges run from the lowest m/z, and the last partial bin is dropped:
  # anchor them so the ion's bin is [300.10, 300.15)
  mz[[1]] <- c(300.05, mz[[1]], 300.30)
  int[[1]] <- c(100, int[[1]], 100)
  list(mz = mz, int = int, rtime = seq(0, by = dt, length.out = n))
}

# the width measured for the tallest zone
tallest_width <- function(d, config) {
  z <- measure_file(d$mz, d$int, d$rtime, config)$zoi
  z$width_seconds[which.max(z$height)]
}

test_that("the base width does not grow with height, where the old width did", {
  # five heights, each clearing the noise at its base. The margin is off here,
  # so every base that is reached is measured; the next test covers it.
  sigma <- 4
  dt <- 0.5
  heights <- c(1e4, 3e4, 1e5, 1e6, 1e7)
  set.seed(31)
  widths <- vapply(heights, function(h) {
    d <- gaussian_ion(h, sigma, dt)
    c(
      old = tallest_width(d, pm_config(legacy = TRUE)),
      new = tallest_width(d, pm_config(width_noise_margin = 0))
    )
  }, numeric(2))
  # the same at every height, and 2 * sqrt(2 * log(20)) * sigma to within the
  # interpolation between samples (0.4% here)
  expect_equal(unname(widths["new", ]), rep(widths[["new", 1]], 5))
  expect_equal(widths[["new", 1]], 2 * sqrt(2 * log(20)) * sigma * dt, tolerance = 0.01)
  # the old width is the span above noise, so it widens as the peak rises (in
  # steps here: the noise cutoff takes in the peak's flanks and rises too)
  expect_true(all(diff(widths["old", ]) >= 0))
  expect_gt(widths[["old", 5]], widths[["old", 1]] + 4 * dt)
})

test_that("a base width is measured only where its 5% level clears the noise", {
  set.seed(31)
  low <- gaussian_ion(1e4)
  high <- gaussian_ion(1e6)
  # at 1e4 the 5% level sits about level with the bin's noise cutoff, under
  # the default margin of 3: not measured, though the base is reached
  expect_true(is.na(tallest_width(low, pm_config())))
  expect_equal(tallest_width(low, pm_config(width_noise_margin = 0)), 2 * sqrt(2 * log(20)) * 2, tolerance = 0.01)
  # at 1e6 it is about 50 times the cutoff
  expect_equal(tallest_width(high, pm_config()), tallest_width(high, pm_config(width_noise_margin = 0)))
  expect_false(is.na(tallest_width(high, pm_config())))
  # legacy keeps its own width and ignores the margin
  expect_equal(
    tallest_width(low, pm_config(legacy = TRUE, width_noise_margin = 100)),
    tallest_width(low, pm_config(legacy = TRUE))
  )
})
