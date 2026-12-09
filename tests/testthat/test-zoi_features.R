# test-zoi_features.R

test_that("a valid zone of interest produces the expected measurements", {
  rt <- seq(10, 28, by = 2)
  masses <- c(220.0098, 220.0100, 220.0102, 220.0101, 220.0099)
  r <- zoi_features(masses, 220.0100, 2, 6, 4, rt, 5000, 100, 30, 120)
  mass_sd <- sd(masses)
  expect_equal(r$reference_mz, 220.0100)
  expect_equal(r$apex_rt, 16)
  expect_equal(r$ppm, 2 * mass_sd / 220.0100 * 1e6)
  expect_equal(r$mz_diff, 2 * mass_sd)
  # scans 2 to 6, inclusive
  expect_identical(r$width_scans, 5L)
  expect_null(r$width_seconds)
  expect_equal(r$sn, (5000 - 100) / 30)
  expect_equal(r$height, 5000)
})

test_that("the apex distance and the m/z range are read from the apex mass", {
  rt <- seq(10, 28, by = 2)
  # as the walk returns them: the apex mass 500.0010 first, then the others.
  # Their distances from it are 0, 2, 1, 1.5 and 3 mDa, so the largest is the
  # last, 3 mDa below the apex; the span runs from 499.9980 to 500.0030, 5 mDa.
  # Neither is the 2 SD, 4.0 mDa, nor depends on the order after the apex.
  masses <- c(500.0010, 500.0030, 500.0000, 500.0025, 499.9980)
  r <- zoi_features(masses, 500.0010, 2, 6, 4, rt, 5000, 100, 30, 120)
  expect_equal(r$mz_apex, 0.003)
  expect_equal(r$ppm_apex, 0.003 / 500.001 * 1e6)
  expect_equal(r$mz_range, 0.005)
  # the apex at the edge of the span: the distance reaches the whole range
  edge <- zoi_features(c(499.998, 500.001, 500.0025), 499.998, 2, 4, 2, rt, 5000, 100, 30, 120)
  expect_equal(edge$mz_apex, 0.0045)
  expect_equal(edge$mz_range, 0.0045)
})

test_that("too few or too many masses are filtered to NULL", {
  rt <- seq_len(400)
  expect_null(zoi_features(220.01, 220.01, 2, 6, 4, seq(10, 28, by = 2), 5000, 100, 30, 120))
  expect_false(is.null(
    zoi_features(c(220.010, 220.011), 220.01, 2, 6, 4, seq(10, 28, by = 2), 5000, 100, 30, 120)
  ))
  set.seed(1)
  expect_false(is.null(
    zoi_features(220 + rnorm(199, 0, 1e-4), 220, 2, 250, 100, rt, 5000, 100, 30, 120)
  ))
  expect_null(
    zoi_features(220 + rnorm(200, 0, 1e-4), 220, 2, 250, 100, rt, 5000, 100, 30, 120)
  )
})

test_that("signal-to-noise falls back to the apex intensity when cutoff is zero", {
  rt <- seq(10, 28, by = 2)
  masses <- c(220.0098, 220.0100, 220.0102, 220.0101, 220.0099)
  expect_equal(zoi_features(masses, 220.0100, 2, 6, 4, rt, 5000, 100, 30, 0)$sn, 5000)
})

test_that("signal-to-noise is infinite when the noise standard deviation is zero", {
  rt <- seq(10, 28, by = 2)
  masses <- c(220.0098, 220.0100, 220.0102, 220.0101, 220.0099)
  expect_true(is.infinite(zoi_features(masses, 220.0100, 2, 6, 4, rt, 5000, 100, 0, 120)$sn))
})

test_that("vector and index inputs are validated", {
  rt <- seq(10, 28, by = 2)
  m <- c(220.0098, 220.0100, 220.0102)
  expect_error(zoi_features("x", 220, 2, 6, 4, rt, 5000, 100, 30, 120), "masses")
  expect_error(zoi_features(c(220, NA), 220, 2, 6, 4, rt, 5000, 100, 30, 120), "NA")
  expect_error(zoi_features(m, 220, 2, 6, 4, "x", 5000, 100, 30, 120), "rtime")
  expect_error(zoi_features(m, 220, 2, 6, 4, c(1, NA, 3), 5000, 100, 30, 120), "NA")
  expect_error(zoi_features(m, 220, 0, 6, 4, rt, 5000, 100, 30, 120), "within")
  expect_error(zoi_features(m, 220, 2, 99, 4, rt, 5000, 100, 30, 120), "within")
  expect_error(zoi_features(m, 220, 6, 2, 4, rt, 5000, 100, 30, 120), "exceed")
  expect_error(zoi_features(m, 220, 2, 6, 8, rt, 5000, 100, 30, 120), "between")
  expect_error(zoi_features(m, 220, 2.5, 6, 4, rt, 5000, 100, 30, 120), "integer")
})

test_that("scalar inputs are validated", {
  rt <- seq(10, 28, by = 2)
  m <- c(220.0098, 220.0100, 220.0102)
  expect_error(zoi_features(m, 0, 2, 6, 4, rt, 5000, 100, 30, 120), "positive")
  expect_error(zoi_features(m, c(220, 221), 2, 6, 4, rt, 5000, 100, 30, 120), "single")
  expect_error(zoi_features(m, 220, 2, 6, 4, rt, -5, 100, 30, 120), "non-negative")
  expect_error(zoi_features(m, 220, 2, 6, 4, rt, 5000, -1, 30, 120), "non-negative")
  expect_error(zoi_features(m, 220, 2, 6, 4, rt, 5000, 100, -1, 120), "non-negative")
  expect_error(zoi_features(m, 220, 2, 6, 4, rt, 5000, 100, 30, -1), "non-negative")
  expect_error(zoi_features(m, 220, 2, 6, 4, rt, 5000, 100, 30, 120, sd_range = 0), "positive")
  expect_error(zoi_features(m, 220, 2, 6, 4, rt, 5000, 100, 30, 120, min_masses = 0), "positive")
  expect_error(zoi_features(m, 220, 2, 6, 4, rt, 5000, 100, 30, 120, min_masses = 10, max_masses = 5), "exceed")
})

# Each ppm_step case below is checked against a value computed by hand from
# the definition, the largest
# abs(m[k] - mean(m[1:(k - 1)])) / m[k] * 1e6 over the masses in scan order.

# zoi_features() reached as from collect_zoi_masses(): `m` in scan order over
# scans 3-7, its apex at scan `apex`, handed over as the walk returns it (the
# apex mass, then leftwards, then rightwards)
step_of <- function(m, apex, ...) {
  a <- apex - 2L
  walked <- c(m[a], m[rev(seq_len(a - 1L))], m[-seq_len(a)])
  zoi_features(walked, m[a], 3L, 7L, apex, seq(0, 18, by = 2), 5000, 100, 30, 120, ...)$ppm_step
}

test_that("a monotone drift steps furthest at its end, wherever the apex is", {
  m <- 500 + (0:4) * 0.001
  # running means 500, 500.0005, 500.001, 500.0015: the last step is 2.5 mDa
  for (apex in 3:7) {
    expect_equal(step_of(m, apex), 0.0025 / 500.004 * 1e6, info = apex)
  }
})

test_that("a lone outlier at the start sets the step against one mass", {
  m <- c(500.003, 500, 500, 500, 500)
  # steps 3, 1.5, 1 and 0.75 mDa, each against 500
  expect_equal(step_of(m, 5L), 0.003 / 500 * 1e6)
  # 2 SD of the same masses is less: the outlier is diluted by the four others
  expect_lt(zoi_features(m, 500, 3L, 7L, 4L, seq(0, 18, by = 2), 5000, 100, 30, 120)$ppm, 6)
})

test_that("an outlier at the apex is stepped to from the masses before it", {
  m <- c(500, 500, 500.003, 500, 500)
  # steps 0, 3 mDa (to the apex), then 1 and 0.75 mDa back from it
  expect_equal(step_of(m, 5L), 0.003 / 500.003 * 1e6)
})

test_that("the step is NA where the masses are not one per scan", {
  rt <- seq(0, 18, by = 2)
  m <- c(500, 500.001, 500.002, 500.001, 500, 500.004)
  # six masses over five scans: scan order cannot be restored
  expect_true(is.na(zoi_features(m, 500, 3L, 7L, 5L, rt, 5000, 100, 30, 120)$ppm_step))
  expect_true(is.na(
    zoi_features(500, 500, 5L, 5L, 5L, rt, 5000, 100, 30, 120, min_masses = 1L)$ppm_step
  ))
})

test_that("the step reads the real walk's masses in scan order", {
  # one centroid per scan, so the mass the walk takes at each scan is known; a
  # wandering trace with an occasional jump, read back by its own scans
  set.seed(11)
  for (rep in 1:200) {
    n <- 40L
    apex <- sample(12:28, 1)
    int <- 1e5 * exp(-0.5 * ((seq_len(n) - apex) / runif(1, 2, 6))^2)
    mz <- 300 + cumsum(rnorm(n, 0, 3e-4)) + rbinom(n, 1, 0.1) * rnorm(n, 0, 2e-3)
    mz_list <- as.list(mz)
    walk <- collect_zoi_masses(mz_list, as.list(int), int, 2e3, apex, mz[apex])
    z <- zoi_features(
      walk$masses, mz[apex], walk$left_edge, walk$right_edge, apex,
      seq(0, by = 2, length.out = n), int[apex], 100, 30, 2e3
    )
    if (is.null(z)) next
    s <- mz[walk$left_edge:walk$right_edge]
    hand <- max(vapply(
      2:length(s),
      function(k) abs(s[k] - mean(s[1:(k - 1)])) / s[k],
      numeric(1)
    )) * 1e6
    expect_equal(z$ppm_step, hand)
  }
})
