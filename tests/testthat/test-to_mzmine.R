# test-to_mzmine.R

# a measured run has the step beside 2 SD outside legacy; tests that need the
# two apart set `ppm_step` themselves
full_dists <- function(...) {
  d <- utils::modifyList(empty_distributions(), list(...))
  if (length(d$ppm_step) == 0L) d$ppm_step <- d$ppm
  d
}

test_that("to_mzmine reproduces the original MZmine values", {
  orig <- function(d, multi) {
    # these tests build universal_parameters with the default config, so legacy is
    # FALSE: tolerance quantities take the 0.95 quantile, thresholds take extremes,
    # and the peak-width bounds are the 0.05 and 0.9 quantiles of the base width
    tq <- function(x) stats::quantile(x, 0.95, names = FALSE)
    mn <- floor(min(d$noise)); ps <- floor(min(d$width_scans)); ph <- floor(min(d$height)); mp <- ceiling(tq(d$ppm))
    lo <- floor(stats::quantile(d$width_seconds, 0.05, names = FALSE))
    hi <- ceiling(stats::quantile(d$width_seconds, 0.9, names = FALSE))
    # outside legacy the alignment tolerances are rounded up to four decimals
    up4 <- function(x) ceiling(x * 1e4 - 1e-9) / 1e4
    if (multi) c(round(c(mn, ps, mn, ph, mp, lo / 60, hi / 60), 3), up4(c(tq(d$mass_shift), tq(d$rt_shift) / 60)))
    else round(c(mn, ps, mn, ph, mp, lo / 60, hi / 60), 3)
  }
  gen <- function(branch, multi) {
    n <- sample(40:120, 1)
    ws <- if (branch == "wide") runif(n, 5, 60) else runif(n, 3, 28)
    ht <- if (branch == "lowratio") runif(n, 5, 40) else runif(n, 1e4, 1e6)
    full_dists(ppm = runif(n, 1, 8), noise = runif(n, 100, 5000), width_seconds = ws, width_scans = sample(3:40, n, TRUE),
               height = ht, mass_shift = if (multi) runif(sample(5:30, 1), 0.001, 0.01) else numeric(0),
               rt_shift = if (multi) runif(sample(5:30, 1), 1, 30) else numeric(0))
  }
  set.seed(12)
  for (rep in 1:200) {
    multi <- sample(c(TRUE, FALSE), 1); d <- gen(sample(c("wide", "narrow", "lowratio"), 1), multi)
    up <- universal_parameters(distributions = d, files = if (multi) c("a", "b") else "a")
    tbl <- to_mzmine(up)
    expect_equal(tbl$value, orig(d, multi))
    expect_equal(nrow(tbl), if (multi) 9L else 7L)
  }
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
