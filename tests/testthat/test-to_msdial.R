# test-to_msdial.R

full_dists <- function(...) utils::modifyList(
  stats::setNames(rep(list(numeric(0)), 9),
                  c("ppm", "mz_diff", "noise", "width_seconds", "width_scans", "sn", "height", "mass_shift", "rt_shift")),
  list(...))

test_that("to_msdial reproduces the original MS-DIAL values", {
  orig <- function(d, multi) {
    # default config, so mz_diff and the shifts are tolerances and take the 0.95
    # quantile
    tq <- function(x) stats::quantile(x, 0.95, names = FALSE)
    mzd <- ceiling(tq(d$mz_diff) * 100) / 100
    ph <- floor(min(d$height)); ps <- floor(min(d$width_scans))
    # outside legacy the alignment tolerances are rounded up to four decimals
    up4 <- function(x) ceiling(x * 1e4 - 1e-9) / 1e4
    if (multi) c(round(c(mzd, ph, mzd, ps), 3), up4(c(tq(d$mass_shift), tq(d$rt_shift) / 60))) else round(c(mzd, ph, mzd, ps), 3)
  }
  set.seed(11)
  for (rep in 1:200) {
    multi <- sample(c(TRUE, FALSE), 1); n <- sample(40:120, 1)
    d <- full_dists(mz_diff = runif(n, 0.001, 0.01), height = runif(n, 1e4, 1e6), width_scans = sample(3:40, n, TRUE),
                    mass_shift = if (multi) runif(sample(5:30, 1), 0.001, 0.01) else numeric(0),
                    rt_shift = if (multi) runif(sample(5:30, 1), 1, 30) else numeric(0))
    up <- universal_parameters(distributions = d, files = if (multi) c("a", "b") else "a")
    tbl <- to_msdial(up)
    expect_equal(tbl$value, orig(d, multi))
    expect_equal(nrow(tbl), if (multi) 6L else 4L)
  }
})

test_that("the alignment tolerances are the shift quantile, the maximum under legacy", {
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
  # one far-off feature sets the legacy tolerance alone
  expect_equal(align(pm_config(legacy = TRUE)), round(c(0.009, 40 / 60), 3))
  # xcms's anchor grouping reads the maximum after the original's 3% trim, which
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

test_that("small alignment tolerances keep their value outside legacy", {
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
  expect_equal(align(pm_config(legacy = TRUE)), c(0.001, 0.1))
})
