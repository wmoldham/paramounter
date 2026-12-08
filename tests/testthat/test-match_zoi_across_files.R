# test-match_zoi_across_files.R

df <- function(mz, rt) data.frame(mz = mz, rt = rt)

test_that("features shared by two files are matched", {
  r <- match_zoi_across_files(list(df(c(200, 300), c(500, 800)), df(c(200.003, 300.002), c(505, 803))))
  expect_equal(r$mz, rbind(c(200, 200.003), c(300, 300.002)))
  expect_equal(r$rt, rbind(c(500, 505), c(800, 803)))
})

test_that("a feature absent from any file is dropped", {
  r <- match_zoi_across_files(list(df(c(200, 300), c(500, 800)), df(200.003, 505)))
  expect_equal(nrow(r$mz), 1L)
  expect_equal(r$mz, matrix(c(200, 200.003), 1))
  expect_equal(r$rt, matrix(c(500, 505), 1))
})

test_that("a crowded window takes the nearest candidate, not the first", {
  f1 <- df(200.000, 500)
  f2 <- df(c(200.010, 200.002), c(520, 505)) # far candidate listed before near candidate
  nearest <- match_zoi_across_files(list(f1, f2))
  expect_equal(nearest$mz, matrix(c(200.000, 200.002), 1))
})

test_that("matching extends across three files", {
  r <- match_zoi_across_files(list(df(200, 500), df(200.003, 505), df(200.005, 510)))
  expect_equal(r$mz, matrix(c(200, 200.003, 200.005), 1))
  expect_equal(r$rt, matrix(c(500, 505, 510), 1))
})

test_that("a feature must be present in every file", {
  r <- match_zoi_across_files(list(df(200, 500), df(200.003, 505), df(400, 900)))
  expect_equal(nrow(r$mz), 0L)
  expect_equal(ncol(r$mz), 3L)
})

test_that("an empty anchor yields no features", {
  r <- match_zoi_across_files(list(df(numeric(0), numeric(0)), df(200, 500)))
  expect_equal(nrow(r$mz), 0L)
  expect_equal(ncol(r$mz), 2L)
})

test_that("the tolerance windows are inclusive at the edge", {
  expect_equal(nrow(match_zoi_across_files(list(df(200.000, 500), df(200.015, 500)))$mz), 1L)
  expect_equal(nrow(match_zoi_across_files(list(df(200.000, 500), df(200.016, 500)))$mz), 0L)
})

test_that("one file's zone may match several anchor zones", {
  r <- match_zoi_across_files(list(df(c(200.000, 200.005), c(500, 500)), df(200.003, 500)))
  expect_equal(nrow(r$mz), 2L)
})

test_that("column names are taken from the list names", {
  r <- match_zoi_across_files(list(a = df(200, 500), b = df(200.003, 505)))
  expect_identical(colnames(r$mz), c("a", "b"))
  expect_identical(colnames(r$rt), c("a", "b"))
})

test_that("the list structure is validated", {
  expect_error(match_zoi_across_files(df(1, 1)), "list of data frames")
  expect_error(match_zoi_across_files(list(df(1, 1))), "at least two")
  expect_error(match_zoi_across_files(list(df(1, 1), 42)), "data frame with")
  expect_error(match_zoi_across_files(list(df(1, 1), data.frame(mz = 1))), "data frame with")
  expect_error(match_zoi_across_files(list(data.frame(mz = "a", rt = 1), df(1, 1))), "numeric")
  expect_error(
    match_zoi_across_files(list(data.frame(mz = c(1, 2), rt = c(1, NA_real_)), df(1, 1))),
    "NA"
  )
})

test_that("scalar arguments are validated", {
  ok <- list(df(1, 1), df(1, 1))
  expect_error(match_zoi_across_files(ok, mz_tol = 0), "positive")
  expect_error(match_zoi_across_files(ok, mz_tol = -1), "positive")
  expect_error(match_zoi_across_files(ok, rt_tol = c(1, 2)), "single")
})
