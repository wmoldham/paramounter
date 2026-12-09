# test-to_msdial.R

full_dists <- function(...) utils::modifyList(
  empty_distributions(),
  list(...))

# the overrides replace these
known <- function(...) utils::modifyList(full_dists(
  mz_apex = (0:100 + 0.5) * 1e-4, mz_range = (0:100 + 0.5) * 2e-4,
  noise = c(250.7, 300, 1000), height = c(1234.5, 5000), width_scans = c(3, 5, 9),
  mass_shift = (1:100) * 1e-5, rt_shift = (1:100) / 10
), list(...))

test_that("to_msdial turns known distributions into known settings", {
  # mz_diff, the zones' 2 SD, is no longer read: a value far from the others
  # changes nothing
  d <- known(mz_diff = rep(0.5, 10))
  tbl <- to_msdial(universal_parameters(distributions = d, files = c("a", "b")))
  # MS1 tolerance: the 95th percentile of mz_apex, the 96th of its 101 values,
  # 0.00955 Da, rounded up to four decimals. Slice width: the 95th percentile
  # of mz_range, 0.0191 Da, rounded up to 0.01 Da. Height: the smallest noise,
  # rounded down, not the smallest height. Scans: the minimum.
  # Alignment: three times the 95th percentiles of the shifts, 3 x 0.0009505
  # Da = 0.0028515 and 3 x 9.505 s = 28.515 s = 0.47525 min, rounded up to four
  # decimals.
  expect_equal(tbl$value, c(0.0096, 250, 0.02, 3, 0.0029, 0.4753))
  expect_match(tbl$parameter[2], "minimum peak height")
  # without shifts, which take two files, there are no alignment rows
  one <- utils::modifyList(d, list(mass_shift = numeric(0), rt_shift = numeric(0)))
  expect_equal(to_msdial(universal_parameters(distributions = one, files = "a"))$value, c(0.0096, 250, 0.02, 3))
})

test_that("the alignment tolerances are three times the shift quantile, not the maximum", {
  set.seed(13)
  d <- known(
    mass_shift = c(runif(30, 0.0005, 0.002), 0.009),
    rt_shift = c(runif(30, 2, 6), 40)
  )
  align <- function(config) {
    tbl <- to_msdial(universal_parameters(distributions = d, files = c("a", "b"), config = config))
    tbl$value[5:6]
  }
  q <- function(x) stats::quantile(x, 0.95, names = FALSE)
  # rounded up, by less than one step of 1e-4
  near <- function(got, want) all(got >= want & got - want < 1e-4)
  expect_true(near(align(pm_config()), 3 * c(q(d$mass_shift), q(d$rt_shift) / 60)))
  expect_true(near(align(pm_config(tolerance_quantile = 0.5)), 3 * c(stats::median(d$mass_shift), stats::median(d$rt_shift) / 60)))
  # xcms's anchor grouping reads the maximum after a 3% trim, which
  # here drops the far-off feature: 31 values, 30 kept
  expect_equal(
    point_estimates(universal_parameters(distributions = d, files = c("a", "b")))$max_mass_shift,
    max(d$mass_shift[1:30])
  )
})

test_that("a slice width already on the 0.01 Da grid stays there", {
  # 0.07 x 100 is 7.000000000000001 in floating point, which a bare ceiling()
  # would push to 0.08
  d <- known(mz_range = rep(0.07, 10))
  expect_equal(to_msdial(universal_parameters(distributions = d, files = "a"))$value[3], 0.07)
})

test_that("small tolerances keep their value", {
  d <- known(mz_apex = rep(0.00117, 10), mass_shift = rep(0.00039, 10), rt_shift = rep(2, 10))
  # 1.17 mDa would print as 0.001 at three decimals; three times 0.39 mDa is
  # 1.17 mDa again, and three times 2 s is 0.1 min, already on the grid
  expect_equal(to_msdial(universal_parameters(distributions = d, files = c("a", "b")))$value[c(1, 5, 6)], c(0.0012, 0.0012, 0.1))
})

test_that("to_msdial warns when peaks run past MS-DIAL's 41 points", {
  # the upper peak-width bound is the 90th percentile of 0.5-100.5 s, 90.5 s,
  # rounded up to 91 s: 45.5 scans at 2 s, 30.3 at 3 s
  wide <- function(interval) universal_parameters(
    distributions = known(width_seconds = 0:100 + 0.5, scan_interval = interval),
    files = c("a", "b")
  )
  expect_warning(to_msdial(wide(c(2, 2))), "cuts every peak at 41")
  expect_silent(to_msdial(wide(c(3, 3))))
  # no scan interval, as in an object saved by an earlier version: no warning
  expect_silent(to_msdial(wide(numeric(0))))
})

test_that("to_msdial validates and can write a file", {
  expect_error(to_msdial("x"), "universal_parameters object")
  d <- full_dists(height = 1:5 * 1000, width_scans = sample(3:9, 5, TRUE))
  expect_error(to_msdial(universal_parameters(distributions = d, files = "a")), "no measurements for mz_apex, mz_range, noise")
  up <- universal_parameters(distributions = known(), files = "a")
  f <- tempfile(fileext = ".csv")
  to_msdial(up, file = f)
  expect_true(file.exists(f))
  expect_equal(nrow(utils::read.csv(f)), 6L)
})
