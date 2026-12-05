# test-read_ms_data.R

test_that("the file path is validated", {
  expect_error(read_ms_data(42), "single file path")
  expect_error(read_ms_data(c("a", "b")), "single file path")
  expect_error(read_ms_data(NA_character_), "single file path")
  expect_error(read_ms_data(character(0)), "single file path")
  expect_error(read_ms_data("/no/such/file.mzML"), "File not found")
})

test_that("ms_level is validated before any file is read", {
  tmp <- tempfile(fileext = ".mzML")
  file.create(tmp)
  expect_error(read_ms_data(tmp, ms_level = 0), "positive integer")
  expect_error(read_ms_data(tmp, ms_level = 2.5), "positive integer")
  expect_error(read_ms_data(tmp, ms_level = c(1, 2)), "single")
  expect_error(read_ms_data(tmp, ms_level = NA_integer_), "positive integer")
})

test_that("a real file is read into parallel per-scan traces", {
  skip_if_not_installed("Spectra")
  skip_if_not_installed("msdata")
  f <- system.file("microtofq/MM14.mzML", package = "msdata")
  skip_if(f == "", "msdata example file not found")
  d <- read_ms_data(f)
  expect_named(d, c("mz", "intensity", "rtime"))
  expect_type(d$mz, "list")
  expect_type(d$intensity, "list")
  expect_type(d$rtime, "double")
  expect_equal(length(d$mz), length(d$rtime))
  expect_equal(length(d$intensity), length(d$rtime))
  expect_true(all(lengths(d$mz) == lengths(d$intensity)))
})

test_that("polarity is validated before any file is read", {
  tmp <- tempfile(fileext = ".mzML")
  file.create(tmp)
  expect_error(read_ms_data(tmp, polarity = 2), "`polarity`")
  expect_error(read_ms_data(tmp, polarity = -1), "`polarity`")
  expect_error(read_ms_data(tmp, polarity = "positive"), "`polarity`")
  expect_error(read_ms_data(tmp, polarity = c(0, 1)), "`polarity`")
  expect_error(read_ms_data(tmp, polarity = NA_integer_), "`polarity`")
})

# Six MS1 scans alternating positive and negative, as a polarity-switching run
# records them, plus one MS2 scan. Each polarity's ions sit at their own m/z.
write_switching_file <- function() {
  n <- 6
  pol <- rep(c(1L, 0L), n / 2)
  df <- data.frame(
    msLevel = c(rep(1L, n), 2L),
    rtime = seq(0, by = 0.5, length.out = n + 1),
    polarity = c(pol, 1L),
    centroided = TRUE
  )
  df$mz <- c(lapply(seq_len(n), function(i) if (pol[i] == 1L) c(150, 250) else c(140, 240)), list(75))
  df$intensity <- c(lapply(seq_len(n), function(i) c(10, 20) * i), list(5))
  f <- tempfile(fileext = ".mzML")
  suppressMessages(Spectra::export(
    Spectra::Spectra(df, source = Spectra::MsBackendMemory()),
    Spectra::MsBackendMzR(),
    file = f
  ))
  f
}

test_that("one polarity is read from a polarity-switching file", {
  skip_if_not_installed("Spectra")
  f <- write_switching_file()
  pos <- read_ms_data(f, polarity = 1)
  neg <- read_ms_data(f, polarity = 0L)
  expect_equal(pos$rtime, c(0, 1, 2))
  expect_equal(neg$rtime, c(0.5, 1.5, 2.5))
  expect_true(all(vapply(pos$mz, identical, logical(1), c(150, 250))))
  expect_true(all(vapply(neg$mz, identical, logical(1), c(140, 240))))
  expect_equal(pos$intensity[[2]], c(30, 60))
  # the MS2 scan of the same polarity stays out
  expect_length(pos$rtime, 3L)
})

test_that("a polarity-switching file read whole is an error", {
  skip_if_not_installed("Spectra")
  f <- write_switching_file()
  expect_error(read_ms_data(f), "both polarities")
  # a single-polarity selection that finds nothing says which
  expect_error(read_ms_data(f, ms_level = 2, polarity = 0), "polarity 0")
  # one polarity at MS2 is not mixed
  expect_equal(read_ms_data(f, ms_level = 2)$rtime, 3)
})

test_that("paramounter() measures one polarity through its reader", {
  skip_if_not_installed("Spectra")
  f <- write_switching_file()
  seen <- NULL
  reader <- function(file) {
    traces <- read_ms_data(file, polarity = 0)
    seen <<- traces$rtime
    traces
  }
  params <- paramounter(f, reader = reader)
  expect_equal(seen, c(0.5, 1.5, 2.5))
  expect_s3_class(params, "paramounter::universal_parameters")
  expect_error(paramounter(f), "both polarities")
})
