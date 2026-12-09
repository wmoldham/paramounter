# test-to_mzmine.R

full_dists <- function(...) utils::modifyList(
  empty_distributions(),
  list(...))

# the overrides replace these
known <- function(...) utils::modifyList(full_dists(
  ppm = rep(1, 101), ppm_step = (0:100 + 0.5) / 10, ppm_apex = (0:100 + 0.5) / 20,
  noise = c(250.7, 300, 1000), width_seconds = 0:100 + 0.5,
  width_scans = c(3, 5, 9), height = c(1234.5, 5000),
  mass_shift = (1:100) * 1e-5, rt_shift = (1:100) / 10
), list(...))

test_that("to_mzmine turns known distributions into known settings", {
  tbl <- to_mzmine(universal_parameters(distributions = known(), files = c("a", "b")))
  # noise, scans and height: the minimum, rounded down.
  # Scan-to-scan: 0 Da, and four times the 95th percentile of ppm_apex, the 96th
  # of its 101 values, 4 x 4.775 = 19.1 ppm; not the step, whose 9.55 xcms
  # reads.
  # Search range: half the median base width, 50.5 / 2 = 25.25 s = 0.420833
  # min, rounded up to four decimals. Duration: the narrowest and widest base
  # widths, 0.5 and 100.5 s, 0.008333 min rounded down and 1.675 min.
  # Join aligner: twice the 95th percentiles of the shifts, 2 x 0.0009505 Da =
  # 0.001901 Da and 2 x 9.505 s = 19.01 s = 0.316833 min, rounded up to four
  # decimals, and 0 ppm.
  expect_equal(tbl$value, c(250, 3, 250, 1234, 0, 19.1, 0.4209, 0.0083, 1.675, 0.002, 0, 0.3169))
  expect_match(tbl$parameter[6], "scan-to-scan \\(ppm\\)")
  expect_match(tbl$parameter[11], "Join aligner: m/z tolerance \\(ppm\\)")
  one <- universal_parameters(distributions = known(mass_shift = numeric(0), rt_shift = numeric(0)), files = "a")
  expect_equal(to_mzmine(one)$value, c(250, 3, 250, 1234, 0, 19.1, 0.4209, 0.0083, 1.675))
})

test_that("the join aligner tolerances are twice the shift quantile, not the maximum", {
  set.seed(13)
  d <- known(
    mass_shift = c(runif(30, 0.0005, 0.002), 0.009),
    rt_shift = c(runif(30, 2, 6), 40)
  )
  align <- function(config) {
    tbl <- to_mzmine(universal_parameters(distributions = d, files = c("a", "b"), config = config))
    tbl$value[c(10, 12)]
  }
  q <- function(x) stats::quantile(x, 0.95, names = FALSE)
  # rounded up, by less than one step of 1e-4
  near <- function(got, want) all(got >= want & got - want < 1e-4)
  expect_true(near(align(pm_config()), 2 * c(q(d$mass_shift), q(d$rt_shift) / 60)))
  expect_true(near(align(pm_config(tolerance_quantile = 0.5)), 2 * c(stats::median(d$mass_shift), stats::median(d$rt_shift) / 60)))
  # a maximum would be set by the one far-off feature alone
  expect_true(all(align(pm_config()) < 2 * c(0.009, 40 / 60)))
})

test_that("to_mzmine validates and can write a file", {
  expect_error(to_mzmine("x"), "universal_parameters object")
  d <- full_dists(noise = runif(20, 100, 5000), width_seconds = runif(20, 5, 30),
                  width_scans = sample(3:20, 20, TRUE), height = runif(20, 1e4, 1e6))
  expect_error(to_mzmine(universal_parameters(distributions = d, files = "a")), "no measurements for ppm_apex")
  up <- universal_parameters(distributions = known(mass_shift = numeric(0), rt_shift = numeric(0)), files = "a")
  f <- tempfile(fileext = ".csv")
  to_mzmine(up, file = f)
  expect_true(file.exists(f))
  expect_equal(nrow(utils::read.csv(f)), 9L)
})
