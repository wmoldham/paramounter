# test-to_msdial.R

full_dists <- function(...) utils::modifyList(
  empty_distributions(),
  list(...))

test_that("to_msdial turns known distributions into known settings", {
  d <- full_dists(
    mz_diff = (0:100 + 0.5) * 2e-4, height = c(1234.5, 5000), width_scans = c(3, 5, 9),
    mass_shift = (1:100) * 1e-5, rt_shift = (1:100) / 10
  )
  tbl <- to_msdial(universal_parameters(distributions = d, files = c("a", "b")))
  # MS1 tolerance and slice width: the 95th percentile of mz_diff, 0.0191 Da,
  # rounded up to 0.01 Da. Height and scans: the minimum, rounded down.
  # Alignment: the 95th percentiles of the shifts, 0.0009505 Da and 9.505 s
  # (0.1584 min), rounded up to four decimals.
  expect_equal(tbl$value, c(0.02, 1234, 0.02, 3, 0.001, 0.1585))
  # without shifts, which take two files, there are no alignment rows
  one <- utils::modifyList(d, list(mass_shift = numeric(0), rt_shift = numeric(0)))
  expect_equal(to_msdial(universal_parameters(distributions = one, files = "a"))$value, c(0.02, 1234, 0.02, 3))
})

test_that("the alignment tolerances are the shift quantile, not the maximum", {
  set.seed(13)
  d <- full_dists(
    mz_diff = runif(50, 0.001, 0.01),
    height = runif(50, 1e4, 1e6),
    width_scans = sample(3:40, 50, TRUE),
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
  expect_true(near(align(pm_config()), c(q(d$mass_shift), q(d$rt_shift) / 60)))
  expect_true(near(align(pm_config(tolerance_quantile = 0.5)), c(stats::median(d$mass_shift), stats::median(d$rt_shift) / 60)))
  # a maximum would be set by the one far-off feature alone
  expect_true(all(align(pm_config()) < c(0.009, 40 / 60)))
  # xcms's anchor grouping reads the maximum after a 3% trim, which
  # here drops the far-off feature: 31 values, 30 kept
  expect_equal(
    point_estimates(universal_parameters(distributions = d, files = c("a", "b")))$max_mass_shift,
    max(d$mass_shift[1:30])
  )
})

test_that("to_msdial validates and can write a file", {
  expect_error(to_msdial("x"), "universal_parameters object")
  d <- full_dists(height = 1:5 * 1000, width_scans = sample(3:9, 5, TRUE))
  expect_error(to_msdial(universal_parameters(distributions = d, files = "a")), "no measurements for mz_diff")
  d2 <- full_dists(mz_diff = runif(20, 0.001, 0.01), height = runif(20, 1e4, 1e6), width_scans = sample(3:20, 20, TRUE))
  up <- universal_parameters(distributions = d2, files = "a")
  f <- tempfile(fileext = ".csv")
  to_msdial(up, file = f)
  expect_true(file.exists(f))
  expect_equal(nrow(utils::read.csv(f)), 4L)
})

test_that("small alignment tolerances keep their value", {
  d <- full_dists(
    mz_diff = rep(0.005, 10),
    height = rep(1e5, 10),
    width_scans = rep(10, 10),
    mass_shift = rep(0.00129, 10),
    rt_shift = rep(6, 10)
  )
  align <- function(config) {
    to_msdial(universal_parameters(distributions = d, files = c("a", "b"), config = config))$value[5:6]
  }
  # 1.29 mDa used to print as 0.001; 0.1 min, already on the grid, stays put
  expect_equal(align(pm_config()), c(0.0013, 0.1))
})
