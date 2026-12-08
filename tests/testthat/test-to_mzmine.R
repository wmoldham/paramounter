# test-to_mzmine.R

# a measured run has the step beside 2 SD; tests that need the two apart set
# `ppm_step` themselves
full_dists <- function(...) {
  d <- utils::modifyList(empty_distributions(), list(...))
  if (length(d$ppm_step) == 0L) d$ppm_step <- d$ppm
  d
}

test_that("to_mzmine turns known distributions into known settings", {
  d <- full_dists(
    ppm = rep(1, 101), ppm_step = (0:100 + 0.5) / 10,
    noise = c(250.7, 300, 1000), width_seconds = 0:100 + 0.5,
    width_scans = c(3, 5, 9), height = c(1234.5, 5000),
    mass_shift = (1:100) * 1e-5, rt_shift = (1:100) / 10
  )
  tbl <- to_mzmine(universal_parameters(distributions = d, files = c("a", "b")))
  # noise, scans and height: the minimum, rounded down. ppm: the 95th
  # percentile of the step, 9.55, rounded up. Peak duration: the 5th and 90th
  # percentiles of the base width, 5.5 and 90.5 s, rounded outwards, in
  # minutes. Alignment: the 95th percentiles of the shifts, rounded up to four
  # decimals.
  expect_equal(tbl$value, c(250, 3, 250, 1234, 10, 0.083, 1.517, 0.001, 0.1585))
  one <- utils::modifyList(d, list(mass_shift = numeric(0), rt_shift = numeric(0)))
  expect_equal(nrow(to_mzmine(universal_parameters(distributions = one, files = "a"))), 7L)
})

test_that("to_mzmine validates and can write a file", {
  expect_error(to_mzmine("x"), "universal_parameters object")
  d <- full_dists(ppm = runif(20, 1, 8), noise = runif(20, 100, 5000), width_seconds = runif(20, 5, 30),
                  width_scans = sample(3:20, 20, TRUE), height = runif(20, 1e4, 1e6))
  up <- universal_parameters(distributions = d, files = "a")
  f <- tempfile(fileext = ".csv")
  to_mzmine(up, file = f)
  expect_true(file.exists(f))
  expect_equal(nrow(utils::read.csv(f)), 7L)
})
