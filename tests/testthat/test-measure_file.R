# test-measure_file.R

test_that("measure_file finds each ion once, at its m/z and apex", {
  # four Gaussian ions with no mass error, sigma 3 scans: one alone in its bin,
  # two sharing a bin 120 s apart, and one more alone. Single centroids at m/z
  # 100 and 600 stretch the m/z axis so every ion falls inside a full bin.
  ions <- data.frame(mz = c(150.0123, 300.0200, 300.0400, 450.0333), apex = c(30, 40, 60, 90))
  n <- 120
  mz <- vector("list", n)
  intn <- vector("list", n)
  for (s in seq_len(n)) {
    g <- 1e5 * exp(-0.5 * ((s - ions$apex) / 3)^2)
    on <- g > 1e3
    mz[[s]] <- ions$mz[on]
    intn[[s]] <- g[on]
  }
  mz[[1]] <- c(100, mz[[1]])
  intn[[1]] <- c(100, intn[[1]])
  mz[[2]] <- c(mz[[2]], 600)
  intn[[2]] <- c(intn[[2]], 100)
  rtime <- seq(0, by = 6, length.out = n)
  z <- measure_file(mz, intn, rtime)$zoi
  expect_equal(nrow(z), 4L)
  expect_equal(z$reference_mz, ions$mz)
  expect_equal(z$apex_rt, rtime[ions$apex])
  expect_equal(z$height, rep(1e5, 4))
  # every scan holds the same mass, so there is no spread to measure
  expect_equal(z$ppm, rep(0, 4))
  expect_equal(z$ppm_step, rep(0, 4))
  expect_equal(z$mz_diff, rep(0, 4))
  # one peak shape, one span
  expect_length(unique(z$width_scans), 1L)
  # the two ions sharing a bin are 120 s apart, inside the 300 s isolation gap
  expect_identical(z$isolated, c(TRUE, FALSE, FALSE, TRUE))
})

test_that("every zone measured on a random file is well formed", {
  # Gaussian ions with a few ppm of mass error, a fifth of them sharing their
  # m/z with a later ion, over a scatter of noise centroids
  make_lcms <- function(n_scans, n_feat, mz_lo = 100, mz_hi = 105) {
    fmz <- runif(n_feat, mz_lo, mz_hi); frt <- runif(n_feat, 1, n_scans); fw <- runif(n_feat, 2, 7); fh <- runif(n_feat, 5e3, 1e6)
    nc <- max(1, n_feat %/% 5)
    fmz <- c(fmz, fmz[seq_len(nc)] + 0.001); frt <- c(frt, (frt[seq_len(nc)] + n_scans / 2) %% n_scans + 1)
    fw <- c(fw, runif(nc, 2, 7)); fh <- c(fh, runif(nc, 5e3, 1e6)); K <- length(fmz)
    mzD <- vector("list", n_scans); intD <- vector("list", n_scans)
    for (s in seq_len(n_scans)) {
      pm <- numeric(0); pv <- numeric(0)
      for (f in seq_len(K)) { g <- fh[f] * exp(-0.5 * ((s - frt[f]) / fw[f])^2)
      if (g > fh[f] * 0.02) { pm <- c(pm, fmz[f] + rnorm(1, 0, fmz[f] * 3e-6)); pv <- c(pv, g) } }
      nn <- rpois(1, 3); pm <- c(pm, runif(nn, mz_lo, mz_hi)); pv <- c(pv, runif(nn, 1e2, 2e3))
      o <- order(pm); mzD[[s]] <- pm[o]; intD[[s]] <- pv[o]
    }
    list(mz = mzD, int = intD, rtime = seq(0, by = 6, length.out = n_scans))
  }
  set.seed(101)
  zones <- 0L
  for (rep in 1:15) {
    sp <- make_lcms(sample(50:90, 1), sample(8:20, 1))
    r <- measure_file(sp$mz, sp$int, sp$rtime)
    z <- r$zoi
    zones <- zones + nrow(z)
    expect_true(all(r$noise >= 0))
    expect_false(anyNA(z[setdiff(names(z), c("ppm_step", "width_seconds"))]))
    expect_true(all(z$ppm >= 0 & z$mz_diff >= 0))
    expect_true(all(is.na(z$ppm_step) | z$ppm_step >= 0))
    expect_true(all(is.na(z$width_seconds) | z$width_seconds > 0))
    expect_true(all(z$width_scans >= 2L))
    expect_true(all(z$height > 0 & z$sn > 0))
    expect_true(all(z$apex_rt %in% sp$rtime))
    expect_true(all(z$reference_mz >= 100 & z$reference_mz <= 105))
  }
  expect_gt(zones, 100L)
})

test_that("the walk reads its own ion through a bin holding several", {
  # an ion at 200.010, a weaker one eluting after it and a low background ion,
  # all in one bin: the first ion's edges follow its own intensity
  set.seed(3)
  n <- 60
  mz <- vector("list", n)
  intn <- vector("list", n)
  for (s in seq_len(n)) {
    g1 <- 1e5 * exp(-0.5 * ((s - 25) / 3)^2)
    g2 <- 2e4 * exp(-0.5 * ((s - 31) / 3)^2)
    mz[[s]] <- c(200.010 + rnorm(1, 0, 4e-4), 200.030, 200.040)
    intn[[s]] <- c(g1, g2, runif(1, 100, 300))
  }
  # a second bin, so the m/z axis spans more than one
  mz[[1]] <- c(mz[[1]], 201)
  intn[[1]] <- c(intn[[1]], 100)
  rtime <- seq(0, by = 6, length.out = n)
  new <- measure_file(mz, intn, rtime)
  expect_equal(nrow(new$zoi), 1L)
  # 19 scans, where its own centroid stays above the noise cutoff
  expect_equal(new$zoi$width_scans, 19L)
})

test_that("measure_file returns the documented structure", {
  n <- 20; mz <- vector("list", n); intn <- vector("list", n)
  set.seed(5)
  for (s in seq_len(n)) {
    pm <- numeric(0); pv <- numeric(0)
    for (fc in c(200.123, 200.377)) { g <- 1e5 * exp(-0.5 * ((s - 10) / 3)^2)
    if (g > 1e3) { pm <- c(pm, fc + rnorm(1, 0, fc * 2e-6)); pv <- c(pv, g) } }
    mz[[s]] <- pm; intn[[s]] <- pv
  }
  mz[[1]] <- c(mz[[1]], 200.001); intn[[1]] <- c(intn[[1]], 500)
  mz[[2]] <- c(mz[[2]], 200.548); intn[[2]] <- c(intn[[2]], 500)
  for (s in seq_len(n)) { o <- order(mz[[s]]); mz[[s]] <- mz[[s]][o]; intn[[s]] <- intn[[s]][o] }
  rt <- cumsum(c(0, rep(c(5.5, 6.5), length.out = n - 1)))
  res <- measure_file(mz, intn, rt)
  expect_named(res, c("noise", "zoi", "scan_interval"))
  # the mean interval CentWave divides peakwidth by
  expect_identical(res$scan_interval, mean(diff(rt)))
  expect_type(res$noise, "double")
  expect_s3_class(res$zoi, "data.frame")
  expect_named(res$zoi, c("ppm", "ppm_step", "mz_diff", "ppm_apex", "mz_apex", "mz_range", "width_seconds", "width_scans", "sn", "height", "reference_mz", "apex_rt", "isolated"))
  expect_equal(nrow(res$zoi), 2L)
  expect_true(all(res$zoi$isolated))
})

test_that("empty input gives empty results", {
  res <- measure_file(list(numeric(0), numeric(0)), list(numeric(0), numeric(0)), c(0, 6))
  expect_length(res$noise, 0L)
  expect_equal(nrow(res$zoi), 0L)
})

test_that("inputs are validated", {
  expect_error(measure_file(42, list(), 1), "must be lists")
  expect_error(measure_file(list(1), list(1, 2), 1), "same length")
  expect_error(measure_file(list(1), list(1), c(1, NA)), "NA")
  expect_error(measure_file(list(1), list(1), "x"), "numeric")
  expect_error(measure_file(list(1, 2), list(1, 2), 1), "one value per scan")
  expect_error(measure_file(list(1), list(1), 1, config = "nope"), "pm_config object")
})
