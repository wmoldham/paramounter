# test-plot.R

# a measured run has the step beside 2 SD outside legacy; tests that need the
# two apart set `ppm_step` themselves
full_dists <- function(...) {
  d <- utils::modifyList(empty_distributions(), list(...))
  if (length(d$ppm_step) == 0L) d$ppm_step <- d$ppm
  d
}

test_that("plot runs on measured distributions", {
  set.seed(9)
  d <- full_dists(
    ppm = runif(100, 1, 8), mz_diff = runif(100, 0.001, 0.01), noise = runif(100, 100, 5000),
    width_seconds = runif(100, 4, 30), width_scans = sample(3:20, 100, TRUE), sn = runif(100, 3, 40),
    height = 10^runif(100, 3, 6), mass_shift = runif(10, 0.001, 0.01), rt_shift = runif(10, 1, 30)
  )
  up <- universal_parameters(distributions = d, files = c("a", "b"))
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off())
  expect_no_error(plot(up))
})

test_that("plot omits empty quantities and handles constant values", {
  set.seed(1)
  up_one <- universal_parameters(distributions = full_dists(ppm = runif(50, 1, 8)), files = "a")
  up_const <- universal_parameters(
    distributions = full_dists(ppm = rep(4, 30), noise = rep(100, 30), width_seconds = rep(10, 30),
                               width_scans = rep(5L, 30), sn = rep(6, 30), height = rep(1e4, 30)),
    files = "a")
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off())
  expect_no_error(plot(up_one))
  expect_no_error(plot(up_const))
})

test_that("plot errors when there is nothing to show", {
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off())
  expect_error(plot(universal_parameters()), "No non-empty")
})

test_that("the marks are the values the estimates are drawn from", {
  set.seed(3)
  d <- full_dists(
    ppm = runif(200, 1, 8), ppm_step = runif(200, 1, 12), width_seconds = runif(200, 4, 30),
    noise = runif(200, 100, 5000), mass_shift = runif(10, 0.001, 0.01), scan_interval = c(0.4, 0.5, 0.9)
  )
  up <- universal_parameters(distributions = d, files = c("a", "b"))
  m <- plot_marks(up)
  # outside legacy the step, which the ppm estimate is drawn from, takes the
  # panel of 2 SD
  expect_named(m, c("ppm_step", "noise", "width_seconds", "mass_shift", "scan_interval"))
  # the median, which xcms's floor on the lower peak width is drawn from
  expect_identical(m$scan_interval, c(median = 0.5))
  q95 <- function(v) stats::quantile(v, 0.95, names = FALSE)
  expect_equal(m$ppm_step, c(q95 = q95(d$ppm_step)))
  expect_equal(
    m$width_seconds,
    c(q5 = stats::quantile(d$width_seconds, 0.05, names = FALSE), q90 = stats::quantile(d$width_seconds, 0.9, names = FALSE))
  )
  # and the peak-width estimate is those two marks rounded outwards
  up_h <- universal_parameters(
    distributions = utils::modifyList(d, list(height = runif(200, 1e4, 1e6))),
    files = c("a", "b")
  )
  expect_equal(point_estimates(up_h)$peakwidth, c(floor(m$width_seconds[[1]]), ceiling(m$width_seconds[[2]])))
  expect_equal(m$noise, c(min = min(d$noise)))
  # the shift's trimmed maximum sets xcms's anchor grouping, its q95 the
  # MS-DIAL and MZmine alignment tolerances (10 values: the trim keeps all)
  expect_equal(m$mass_shift, c(q95 = q95(d$mass_shift), q97 = max(d$mass_shift)))
  expect_equal(point_estimates(up)$max_mass_shift, m$mass_shift[[2]])
  expect_equal(point_estimates(up)$align_mass_shift, m$mass_shift[[1]])
  # the ppm estimate is the marked value rounded up, not the maximum
  expect_equal(point_estimates(up)$max_ppm, ceiling(m$ppm_step[[1]]))

  leg <- universal_parameters(
    distributions = d,
    files = c("a", "b"),
    config = pm_config(legacy = TRUE)
  )
  # under legacy the step is never measured; here, given, it is still not drawn
  expect_named(plot_marks(leg), c("ppm", "ppm_step", "noise", "width_seconds", "mass_shift", "scan_interval"))
  expect_equal(plot_marks(leg)$ppm, c(max = max(d$ppm)))
  expect_equal(point_estimates(leg)$max_ppm, ceiling(max(d$ppm)))
  expect_equal(plot_marks(leg)$mass_shift, c(max = max(d$mass_shift)))
  expect_equal(plot_marks(leg)$width_seconds, c(min = min(d$width_seconds), max = max(d$width_seconds)))
})
