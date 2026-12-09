# test-plot.R

# a measured run has the step beside 2 SD; tests that need the two apart set
# `ppm_step` themselves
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
  # the step, which the ppm estimate is drawn from, takes the panel of 2 SD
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
  # without the step, 2 SD keeps its panel
  no_step <- universal_parameters(distributions = utils::modifyList(d, list(ppm_step = numeric(0))), files = c("a", "b"))
  expect_equal(plot_marks(no_step)$ppm, c(q95 = q95(d$ppm)))
})

test_that("the apex distance takes the panel of mz_diff, which no setting reads", {
  d <- full_dists(mz_diff = c(0.001, 0.002), mz_apex = c(0.001, 0.003), mz_range = c(0.002, 0.004))
  expect_named(plot_marks(universal_parameters(distributions = d, files = "a")), c("mz_apex", "mz_range"))
  # an object measured before mz_apex existed keeps its mz_diff panel
  old <- universal_parameters(distributions = full_dists(mz_diff = c(0.001, 0.002)), files = "a")
  expect_named(plot_marks(old), "mz_diff")
})

test_that("mark labels slide back inside the panel", {
  # a pair ending and starting at their lines: the upper label starts at 9.5
  # and is 2 wide, so it ends at 11.5, 1.5 past the panel's edge at 10, and
  # both move left by 1.5 so they keep their spacing
  expect_equal(fit_labels(c(8, 9.5), c(1, 0), c(2, 2), c(0, 10)), c(6.5, 8))
  # the lower label of a pair, ending at 1 and 2 wide, starts 1 before the
  # left edge: both move right by 1
  expect_equal(fit_labels(c(1, 3), c(1, 0), c(2, 2), c(0, 10)), c(2, 4))
  # a centred label at the left edge moves right by half its width
  expect_equal(fit_labels(0, 0.5, 2, c(0, 10)), 1)
  # labels inside the panel stay where they are
  expect_equal(fit_labels(c(4, 5), c(1, 0), c(2, 2), c(0, 10)), c(4, 5))
})
