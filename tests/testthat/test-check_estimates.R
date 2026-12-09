# test-check_estimates.R

# a measured run has the step beside 2 SD; tests that need the two apart set
# `ppm_step` themselves
full_dists <- function(...) {
  d <- utils::modifyList(empty_distributions(), list(...))
  if (length(d$ppm_step) == 0L) d$ppm_step <- d$ppm
  d
}

make_params <- function(d, ...) {
  universal_parameters(
    distributions = d, files = c("a", "b"), config = pm_config(...)
  )
}

test_that("the reported estimate is the one the translators will use", {
  set.seed(1)
  d <- full_dists(
    ppm = runif(200, 1, 8), mz_diff = runif(200, 0.001, 0.01),
    noise = runif(200, 100, 5000), width_seconds = runif(200, 3, 25),
    width_scans = sample(3:40, 200, TRUE), sn = runif(200, 3, 50),
    height = runif(200, 1e4, 1e6), mass_shift = runif(30, 0.001, 0.01),
    rt_shift = runif(30, 1, 30)
  )
  p <- make_params(d)
  chk <- check_estimates(p)
  v <- xcms_values(p)

  expect_s3_class(chk, "data.frame")
  expect_named(chk, c("quantity", "kind", "estimate", "median", "ratio"))

  pick <- function(q) chk$estimate[chk$quantity == q]
  expect_equal(pick("ppm"), v$ppm)
  expect_equal(pick("noise"), v$noise)
  expect_equal(pick("sn"), v$snthresh)
  expect_equal(pick("width_scans"), v$prefilter[1])
  # width_seconds reports the upper peak-width bound, not the lower
  expect_equal(pick("width_seconds"), v$peakwidth[2])
})

test_that("ratio measures distance from the bulk in the right direction", {
  set.seed(2)
  d <- full_dists(
    ppm = runif(200, 1, 8), noise = runif(200, 100, 5000),
    width_seconds = runif(200, 3, 25), width_scans = sample(3:40, 200, TRUE),
    sn = runif(200, 3, 50), height = runif(200, 1e4, 1e6)
  )
  chk <- check_estimates(make_params(d))
  # upper-end quantities: estimate above the median, so ratio > 1
  expect_gt(chk$ratio[chk$quantity == "ppm"], 1)
  # lower-end quantities: estimate below the median, and ratio is inverted so it
  # still reads as "how many times away from the bulk"
  expect_gt(chk$ratio[chk$quantity == "noise"], 1)
  expect_lt(chk$estimate[chk$quantity == "noise"], chk$median[chk$quantity == "noise"])

  for (q in c("ppm", "noise", "sn", "height", "width_scans", "width_seconds")) {
    expect_equal(
      chk$median[chk$quantity == q], stats::median(d[[q]]),
      info = q
    )
  }
})

test_that("the ppm row reads the step, not 2 SD", {
  set.seed(7)
  d <- full_dists(
    ppm = runif(200, 1, 4), ppm_step = runif(200, 2, 9),
    noise = runif(200, 100, 5000), width_seconds = runif(200, 3, 25),
    width_scans = sample(3:40, 200, TRUE), sn = runif(200, 3, 50),
    height = runif(200, 1e4, 1e6)
  )
  chk <- check_estimates(make_params(d))
  step <- chk[chk$quantity == "ppm", ]
  expect_equal(step$estimate, ceiling(stats::quantile(d$ppm_step, 0.95, names = FALSE)))
  expect_equal(step$median, stats::median(d$ppm_step))
  expect_equal(step$ratio, step$estimate / step$median)
  # the step is reported in the ppm row, never in a row of its own
  expect_false("ppm_step" %in% check_estimates(make_params(d))$quantity)
})

test_that("a heavy tail shows up as a large ratio, and the maximum makes it worse", {
  set.seed(3)
  rest <- list(
    noise = runif(500, 100, 5000), width_seconds = runif(500, 3, 25),
    width_scans = sample(3:40, 500, TRUE), sn = runif(500, 3, 50),
    height = runif(500, 1e4, 1e6)
  )
  tight <- do.call(full_dists, c(list(ppm = runif(500, 1.8, 2.2)), rest))
  # a tight bulk around 2 ppm with a long upper tail
  heavy <- do.call(full_dists, c(list(ppm = stats::rlnorm(500, log(2), 1.2)), rest))

  r <- function(d, ...) {
    chk <- check_estimates(make_params(d, ...))
    chk$ratio[chk$quantity == "ppm"]
  }

  # a tight distribution puts the estimate right next to the bulk
  expect_lt(r(tight), 2)

  # a heavy tail pushes it away, which is the signal the user needs to see
  expect_gt(r(heavy), 3)

  # and the maximum is pushed much further -- the reason tolerance_quantile
  # exists
  expect_gt(r(heavy, tolerance_quantile = 1), r(heavy))
})

test_that("the MS-DIAL and MZmine rows report the quantiles their settings start from", {
  set.seed(6)
  d <- full_dists(
    ppm_apex = runif(300, 1, 9), mz_apex = runif(300, 1e-4, 4e-3),
    mz_range = runif(300, 2e-4, 6e-3),
    noise = runif(300, 100, 5000), width_scans = sample(3:40, 300, TRUE),
    # one far-off feature, which a maximum would follow
    mass_shift = c(runif(30, 0.0005, 0.002), 0.009),
    rt_shift = c(runif(30, 2, 6), 40)
  )
  chk <- check_estimates(make_params(d))
  for (q in c("ppm_apex", "mz_apex", "mz_range", "mass_shift", "rt_shift")) {
    row <- chk[chk$quantity == q, ]
    expect_equal(row$kind, "tolerance", info = q)
    expect_equal(row$estimate, stats::quantile(d[[q]], 0.95, names = FALSE), info = q)
    expect_equal(row$ratio, row$estimate / stats::median(d[[q]]), info = q)
  }
  # the shift rows are the alignment tolerances, not xcms's anchor maximum
  expect_lt(chk$estimate[chk$quantity == "mass_shift"], max(d$mass_shift[1:30]))
  # mz_diff, which no setting is drawn from any more, has no row
  expect_false("mz_diff" %in% check_estimates(make_params(full_dists(mz_diff = runif(9))))$quantity)
})

test_that("tolerances and thresholds are labelled", {
  set.seed(4)
  d <- full_dists(
    ppm = runif(50, 1, 8), mz_apex = runif(50, 0.001, 0.01),
    noise = runif(50, 100, 5000), width_seconds = runif(50, 3, 25),
    width_scans = sample(3:40, 50, TRUE), sn = runif(50, 3, 50),
    height = runif(50, 1e4, 1e6)
  )
  chk <- check_estimates(make_params(d))
  kind <- function(q) chk$kind[chk$quantity == q]
  expect_identical(kind("ppm"), "tolerance")
  expect_identical(kind("mz_apex"), "tolerance")
  expect_identical(kind("width_seconds"), "tolerance")
  expect_identical(kind("noise"), "threshold")
  expect_identical(kind("sn"), "threshold")
  expect_identical(kind("height"), "threshold")
  expect_identical(kind("width_scans"), "threshold")
})

test_that("unmeasured quantities are omitted and inputs are validated", {
  set.seed(5)
  # no mass_shift or rt_shift, as with a single file
  d <- full_dists(
    ppm = runif(50, 1, 8), noise = runif(50, 100, 5000),
    width_seconds = runif(50, 3, 25), width_scans = sample(3:40, 50, TRUE),
    sn = runif(50, 3, 50), height = runif(50, 1e4, 1e6)
  )
  chk <- check_estimates(make_params(d))
  expect_false(any(c("mass_shift", "rt_shift", "mz_apex") %in% chk$quantity))
  expect_equal(nrow(chk), 6L)

  expect_equal(nrow(check_estimates(make_params(full_dists()))), 0L)
  expect_error(check_estimates("x"), "universal_parameters object")
})
