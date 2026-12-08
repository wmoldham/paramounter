# test-flag_isolated_zoi.R

test_that("empty and single-zone bins are handled", {
  expect_identical(flag_isolated_zoi(numeric(0)), logical(0))
  expect_identical(flag_isolated_zoi(100), TRUE)
})

test_that("well-separated zones are isolated and close zones are not", {
  expect_identical(flag_isolated_zoi(c(100, 800)), c(TRUE, TRUE))
  expect_identical(flag_isolated_zoi(c(100, 200)), c(FALSE, FALSE))
})

test_that("the separation must be strictly greater than min_gap", {
  expect_identical(flag_isolated_zoi(c(100, 400)), c(FALSE, FALSE))
  expect_identical(flag_isolated_zoi(c(100, 400.001)), c(TRUE, TRUE))
})

test_that("a zone must be isolated on both sides", {
  # zone 2 is 690 s before zone 3 but only 10 s after zone 1
  expect_identical(flag_isolated_zoi(c(100, 110, 800)), c(FALSE, FALSE, TRUE))
  expect_identical(flag_isolated_zoi(c(100, 800, 1600)), c(TRUE, TRUE, TRUE))
})

test_that("min_gap is honoured", {
  expect_identical(
    flag_isolated_zoi(c(0, 50, 200), min_gap = 60),
    c(FALSE, FALSE, TRUE)
  )
  expect_identical(
    flag_isolated_zoi(c(100, 101, 102), min_gap = 0),
    c(TRUE, TRUE, TRUE)
  )
})

test_that("tied retention times are never isolated", {
  expect_identical(flag_isolated_zoi(c(100, 100), min_gap = 0), c(FALSE, FALSE))
  expect_silent(flag_isolated_zoi(c(100, 100, 900)))
})

test_that("a zone is isolated exactly when no other zone lies within min_gap", {
  set.seed(13)
  for (rep in 1:1000) {
    n <- sample(1:12, 1)
    rt <- cumsum(c(runif(1, 0, 100), runif(n - 1, 5, 900)))
    alone <- vapply(seq_len(n), function(i) all(abs(rt[-i] - rt[i]) > 300), logical(1))
    expect_identical(flag_isolated_zoi(rt), alone)
  }
})

test_that("invalid apex_rt errors", {
  expect_error(flag_isolated_zoi("a"), "numeric")
  expect_error(flag_isolated_zoi(list(1)), "numeric")
  expect_error(flag_isolated_zoi(c(1, NA)), "NA")
  expect_error(flag_isolated_zoi(c(1, Inf)), "NA")
  expect_error(flag_isolated_zoi(c(300, 100)), "non-decreasing")
})

test_that("invalid min_gap errors", {
  expect_error(flag_isolated_zoi(c(1, 2), min_gap = -1), "non-negative")
  expect_error(flag_isolated_zoi(c(1, 2), min_gap = c(1, 2)), "single")
  expect_error(flag_isolated_zoi(c(1, 2), min_gap = NA_real_), "non-negative")
  expect_error(flag_isolated_zoi(c(1, 2), min_gap = Inf), "non-negative")
})
