# test-collect_zoi_masses.R

empty_lists <- function(n) replicate(n, numeric(0), simplify = FALSE)

test_that("an apex with no valid neighbours returns only the reference", {
  mz <- empty_lists(5)
  int <- empty_lists(5)
  mz[[3]] <- 220.01
  int[[3]] <- 5000
  r <- collect_zoi_masses(mz, int, c(0, 0, 5000, 0, 0), cutoff = 100, apex = 3, reference_mz = 220.01)
  expect_identical(r$masses, 220.01)
  expect_equal(r$left_edge, 3L)
  expect_equal(r$right_edge, 3L)
})

test_that("a symmetric single peak collects masses apex-out and spans the peak", {
  mz <- empty_lists(7)
  int <- empty_lists(7)
  mzv <- c(NA, 220.0102, 220.0098, 220.0100, 220.0101, 220.0103, NA)
  intv <- c(0, 1000, 3000, 5000, 3000, 1000, 0)
  for (s in 2:6) {
    mz[[s]] <- mzv[s]
    int[[s]] <- intv[s]
  }
  r <- collect_zoi_masses(mz, int, intv, cutoff = 500, apex = 4, reference_mz = 220.0100)
  # order is reference, then left-going, then right-going
  expect_identical(r$masses, c(220.0100, 220.0098, 220.0102, 220.0101, 220.0103))
  expect_equal(r$left_edge, 2L)
  expect_equal(r$right_edge, 6L)
})

test_that("the nearest m/z to the reference is taken when a scan has several", {
  mz <- empty_lists(5)
  int <- empty_lists(5)
  mz[[2]] <- c(220.0500, 220.0099)
  int[[2]] <- c(800, 900)
  mz[[3]] <- 220.0100
  int[[3]] <- 5000
  r <- collect_zoi_masses(mz, int, c(0, 850, 5000, 0, 0), cutoff = 100, apex = 3, reference_mz = 220.0100)
  expect_identical(r$masses, c(220.0100, 220.0099))
})

test_that("the walk stops where mean intensity drops below the cutoff", {
  mz <- empty_lists(5)
  int <- empty_lists(5)
  mz[[2]] <- 220.0102
  int[[2]] <- 300 # below cutoff 500
  mz[[3]] <- 220.0099
  int[[3]] <- 4000
  mz[[4]] <- 220.0100
  int[[4]] <- 5000
  r <- collect_zoi_masses(mz, int, c(0, 300, 4000, 5000, 0), cutoff = 500, apex = 4, reference_mz = 220.0100)
  expect_identical(r$masses, c(220.0100, 220.0099))
  expect_equal(r$left_edge, 3L)
  expect_equal(r$right_edge, 4L)
})

test_that("an apex at the first scan does not read out of bounds", {
  mz <- empty_lists(4)
  int <- empty_lists(4)
  mz[[1]] <- 220.0100
  int[[1]] <- 5000
  mz[[2]] <- 220.0101
  int[[2]] <- 2000
  r <- collect_zoi_masses(mz, int, c(5000, 2000, 0, 0), cutoff = 500, apex = 1, reference_mz = 220.0100)
  expect_identical(r$masses, c(220.0100, 220.0101))
  expect_equal(r$left_edge, 1L)
  expect_equal(r$right_edge, 2L)
})

# A peak at 220.01, then a mass-shifted second peak rising after it. Shared by
# the two outlier tests below.
two_peak_bin <- function() {
  n <- 12
  mz <- empty_lists(n)
  int <- empty_lists(n)
  mz_first <- c(220.0098, 220.0099, 220.0100, 220.0101, 220.0102, 220.0103, 220.0104)
  int_first <- c(1000, 2000, 4000, 8000, 4000, 2000, 1000) # apex at scan 5
  for (i in 1:7) {
    mz[[i + 1]] <- mz_first[i]
    int[[i + 1]] <- int_first[i]
  }
  mz_second <- c(220.0500, 220.0501, 220.0502, 220.0503)
  int_second <- c(1500, 3000, 5000, 3000) # rising second peak
  for (i in 1:4) {
    mz[[i + 8]] <- mz_second[i]
    int[[i + 8]] <- int_second[i]
  }
  eic <- vapply(int, function(v) if (length(v)) mean(v) else 0, numeric(1))
  list(mz = mz, int = int, eic = eic)
}

test_that("under legacy the mass that fails the outlier test is kept", {
  b <- two_peak_bin()
  r <- collect_zoi_masses(
    b$mz,
    b$int,
    b$eic,
    cutoff = 500,
    apex = 5,
    reference_mz = 220.0102,
    legacy_walk = TRUE
  )
  expect_length(r$masses, 8L)
  expect_equal(r$masses[8], 220.0500) # outlier appended, then the walk breaks
  expect_equal(r$left_edge, 2L)
  expect_equal(r$right_edge, 8L)
  expect_false(any(r$masses > 220.0501)) # later scans never reached
})

test_that("a walk ending on an outlier returns its masses without it", {
  b <- two_peak_bin()
  r <- collect_zoi_masses(b$mz, b$int, b$eic, cutoff = 500, apex = 5, reference_mz = 220.0102)
  legacy <- collect_zoi_masses(
    b$mz,
    b$int,
    b$eic,
    cutoff = 500,
    apex = 5,
    reference_mz = 220.0102,
    legacy_walk = TRUE
  )
  expect_identical(r$masses, legacy$masses[-8])
  expect_false(any(r$masses > 220.04))
  # the edges never included the outlier's scan, in either mode
  expect_equal(r$left_edge, legacy$left_edge)
  expect_equal(r$right_edge, legacy$right_edge)
})

# One ion at 220.0100 whose tail falls below the cutoff of 500 at scans 2 and 8,
# with an optional second ion 0.02 Da away in the same bin at every scan.
crowded_bin <- function(neighbour = NULL) {
  intv <- c(0, 300, 600, 3000, 5000, 3000, 600, 300, 0)
  mz <- empty_lists(9)
  int <- empty_lists(9)
  for (s in 2:8) {
    mz[[s]] <- 220.0100 + (s - 5) * 1e-5
    int[[s]] <- intv[s]
    if (!is.null(neighbour)) {
      mz[[s]] <- c(mz[[s]], 220.0300)
      int[[s]] <- c(int[[s]], neighbour)
    }
  }
  eic <- vapply(int, function(v) if (length(v)) mean(v) else 0, numeric(1))
  list(mz = mz, int = int, eic = eic)
}

test_that("adding a second ion to the bin does not move the edge", {
  walk <- function(b, legacy_walk) {
    collect_zoi_masses(
      b$mz,
      b$int,
      b$eic,
      cutoff = 500,
      apex = 5,
      reference_mz = 220.0100,
      legacy_walk = legacy_walk
    )
  }
  alone <- walk(crowded_bin(), FALSE)
  expect_equal(c(alone$left_edge, alone$right_edge), c(3L, 7L))
  # a strong neighbour (bin mean 1650 at the tail scans) and a weak one (bin
  # mean 325 at the shoulders)
  for (neighbour in c(3000, 50)) {
    b <- crowded_bin(neighbour)
    r <- walk(b, FALSE)
    expect_identical(r, alone)
    old <- walk(b, TRUE)
    expect_false(identical(c(old$left_edge, old$right_edge), c(3L, 7L)))
  }
  # the original's mean: the strong neighbour holds the walk open to the trace's
  # end, the weak one closes it a scan early
  expect_equal(walk(crowded_bin(3000), TRUE)[c("left_edge", "right_edge")], list(left_edge = 2L, right_edge = 8L))
  expect_equal(walk(crowded_bin(50), TRUE)[c("left_edge", "right_edge")], list(left_edge = 4L, right_edge = 6L))
})

test_that("a scan without the ion ends the walk outside legacy", {
  # the ion (220.0100) is missing at scan 7, where a neighbour 30 ppm off is not
  ion <- 220.0100
  other <- ion * (1 + 30e-6)
  mz <- list(numeric(0), ion, ion, ion, ion, ion, other, ion, numeric(0))
  int <- list(numeric(0), 600, 2000, 6000, 9000, 6000, 4000, 1000, numeric(0))
  eic <- vapply(int, function(v) if (length(v)) mean(v) else 0, numeric(1))
  walk <- function(...) collect_zoi_masses(mz, int, eic, 500, 5L, ion, ...)
  cut <- walk(max_offset = 10e-6)
  expect_equal(cut$right_edge, 6L)
  expect_false(other %in% cut$masses)
  # within the offset, with no offset, or under legacy, the neighbour is taken
  for (r in list(walk(max_offset = 50e-6), walk(), walk(max_offset = 10e-6, legacy_walk = TRUE))) {
    expect_equal(r$right_edge, 8L)
    expect_true(other %in% r$masses)
  }
  expect_error(walk(max_offset = 0), "max_offset")
  expect_error(walk(max_offset = -1e-6), "max_offset")
})

test_that("resolved_half_gap is half the 1st percentile of the gaps in a scan", {
  set.seed(7)
  mz <- lapply(1:200, function(i) sort(runif(30, 100, 1000)))
  gaps <- unlist(lapply(mz, function(m) diff(m) / m[-1]))
  expect_equal(resolved_half_gap(mz), stats::quantile(gaps, 0.01, names = FALSE) / 2)
  # order within a scan does not matter; duplicated m/z are not a gap
  expect_equal(resolved_half_gap(lapply(mz, rev)), resolved_half_gap(mz))
  expect_equal(resolved_half_gap(c(mz, list(c(500, 500)))), resolved_half_gap(mz))
  expect_equal(resolved_half_gap(list(100, numeric(0), c(200, 200))), Inf)
})

test_that("the rewrite matches the original walk across random bins", {
  orig_walk <- function(mzL, intL, eic, cut, apex, ref) {
    m <- ref
    L <- apex - 1
    R <- apex + 1
    n <- length(mzL)
    tk <- function(v) {
      q1 <- as.numeric(summary(v)[2])
      q3 <- as.numeric(summary(v)[5])
      last <- v[length(v)]
      last < q1 - 1.5 * (q3 - q1) || last > q3 + 1.5 * (q3 - q1)
    }
    if (L > 0) {
      while (length(mzL[[L]]) > 0 & mean(intL[[L]]) >= cut) {
        if (length(mzL[[L]]) == 1) {
          m <- c(m, mzL[[L]])
        } else {
          ab <- abs(mzL[[L]] - ref)
          m <- c(m, mzL[[L]][which(ab == min(ab))[1]])
        }
        if (eic[L] > eic[L + 1] & length(m) > 5 && tk(m)) break
        L <- L - 1
        if (L <= 0) break
      }
    }
    if (R <= n) {
      while (length(mzL[[R]]) > 0 & mean(intL[[R]]) >= cut) {
        if (length(mzL[[R]]) == 1) {
          m <- c(m, mzL[[R]])
        } else {
          ab <- abs(mzL[[R]] - ref)
          m <- c(m, mzL[[R]][which(ab == min(ab))[1]])
        }
        if (eic[R] > eic[R - 1] & length(m) > 5 && tk(m)) break
        R <- R + 1
        if (R > n) break
      }
    }
    list(masses = m, left_edge = L + 1, right_edge = R - 1)
  }
  # The original walk with exactly the corrections of `legacy_walk = FALSE`: the
  # intensity test reads the centroid taken, not the bin's mean, the mass that
  # fails the outlier test is dropped before the walk stops, and a centroid
  # farther than `off` (a fraction of `ref`) from the reference ends the walk.
  fixed_walk <- function(mzL, intL, eic, cut, apex, ref, off = Inf) {
    m <- ref
    L <- apex - 1
    R <- apex + 1
    n <- length(mzL)
    tk <- function(v) {
      q1 <- as.numeric(summary(v)[2])
      q3 <- as.numeric(summary(v)[5])
      last <- v[length(v)]
      last < q1 - 1.5 * (q3 - q1) || last > q3 + 1.5 * (q3 - q1)
    }
    near <- function(i) {
      ab <- abs(mzL[[i]] - ref)
      which(ab == min(ab))[1]
    }
    if (L > 0) {
      while (length(mzL[[L]]) > 0 && abs(mzL[[L]][near(L)] - ref) <= off * ref && intL[[L]][near(L)] >= cut) {
        m <- c(m, mzL[[L]][near(L)])
        if (eic[L] > eic[L + 1] & length(m) > 5 && tk(m)) {
          m <- m[-length(m)]
          break
        }
        L <- L - 1
        if (L <= 0) break
      }
    }
    if (R <= n) {
      while (length(mzL[[R]]) > 0 && abs(mzL[[R]][near(R)] - ref) <= off * ref && intL[[R]][near(R)] >= cut) {
        m <- c(m, mzL[[R]][near(R)])
        if (eic[R] > eic[R - 1] & length(m) > 5 && tk(m)) {
          m <- m[-length(m)]
          break
        }
        R <- R + 1
        if (R > n) break
      }
    }
    list(masses = m, left_edge = L + 1, right_edge = R - 1)
  }
  make_bin <- function(n, peaks, center) {
    mzL <- replicate(n, numeric(0), simplify = FALSE)
    intL <- replicate(n, numeric(0), simplify = FALSE)
    for (pk in peaks) {
      for (s in 1:n) {
        g <- pk$h * exp(-0.5 * ((s - pk$a) / pk$s)^2)
        if (g > pk$h * 0.02) {
          mzL[[s]] <- c(mzL[[s]], center + pk$off + rnorm(1, 0, center * 2e-6))
          intL[[s]] <- c(intL[[s]], g)
        }
      }
    }
    for (s in 1:n) {
      if (length(intL[[s]]) > 0 && runif(1) < 0.12) {
        mzL[[s]] <- c(mzL[[s]], center + rnorm(1, 0, center * 8e-6))
        intL[[s]] <- c(intL[[s]], runif(1, 0, max(intL[[s]])))
      }
    }
    eic <- vapply(intL, function(v) if (length(v)) mean(v) else 0, numeric(1))
    list(mzL = mzL, intL = intL, eic = eic)
  }
  set.seed(21)
  differ <- 0L
  offset_differ <- 0L
  for (rep in 1:400) {
    n <- sample(20:120, 1)
    center <- sample(c(120, 220, 450, 800), 1)
    two <- runif(1) < 0.5
    peaks <- if (two) {
      a1 <- sample(8:(n %/% 2), 1)
      a2 <- a1 + sample(4:12, 1)
      if (a2 > n - 8) next
      list(
        list(a = a1, s = runif(1, 2, 5), h = runif(1, 1e4, 1e5), off = 0),
        list(a = a2, s = runif(1, 2, 5), h = runif(1, 1e4, 1e5), off = runif(1, 5e-3, 2e-2))
      )
    } else {
      list(list(a = sample(8:(n - 8), 1), s = runif(1, 2, 6), h = runif(1, 1e3, 1e5), off = 0))
    }
    b <- make_bin(n, peaks, center)
    if (max(b$eic) == 0) next
    apex <- which.max(b$eic)
    ref <- b$mzL[[apex]][which.max(b$intL[[apex]])]
    cut <- max(b$eic) * runif(1, 0.02, 0.4)
    a <- orig_walk(b$mzL, b$intL, b$eic, cut, apex, ref)
    z <- collect_zoi_masses(b$mzL, b$intL, b$eic, cut, apex, ref, legacy_walk = TRUE)
    expect_equal(z$masses, a$masses)
    expect_equal(z$left_edge, a$left_edge)
    expect_equal(z$right_edge, a$right_edge)
    f <- fixed_walk(b$mzL, b$intL, b$eic, cut, apex, ref)
    y <- collect_zoi_masses(b$mzL, b$intL, b$eic, cut, apex, ref)
    expect_equal(y$masses, f$masses)
    expect_equal(y$left_edge, f$left_edge)
    expect_equal(y$right_edge, f$right_edge)
    differ <- differ + !identical(y, z)
    # the case the offset is for: the ion's own centroid missing at a scan that
    # holds another, here one in six such scans away from the apex. The extra
    # centroids scatter 8 ppm (SD) and the second ion lies 6-170 ppm off, so a
    # 10 ppm offset ends some of these walks and not others.
    d <- b
    for (s in setdiff(seq_along(d$mzL), apex)) {
      if (length(d$mzL[[s]]) > 1 && runif(1) < 1 / 6) {
        k <- which.min(abs(d$mzL[[s]] - ref))
        d$mzL[[s]] <- d$mzL[[s]][-k]
        d$intL[[s]] <- d$intL[[s]][-k]
      }
    }
    g <- fixed_walk(d$mzL, d$intL, d$eic, cut, apex, ref, off = 10e-6)
    x <- collect_zoi_masses(d$mzL, d$intL, d$eic, cut, apex, ref, max_offset = 10e-6)
    expect_equal(x$masses, g$masses)
    expect_equal(x$left_edge, g$left_edge)
    expect_equal(x$right_edge, g$right_edge)
    offset_differ <- offset_differ + !identical(x, collect_zoi_masses(d$mzL, d$intL, d$eic, cut, apex, ref))
  }
  # the fixture reaches every correction often enough to tell the modes apart
  expect_gt(differ, 40L)
  expect_gt(offset_differ, 40L)
})

test_that("structural inputs are validated", {
  mz <- empty_lists(3)
  int <- empty_lists(3)
  eic <- c(1, 2, 3)
  expect_error(collect_zoi_masses("x", int, eic, 1, 2, 220), "mz_list")
  expect_error(collect_zoi_masses(mz, "x", eic, 1, 2, 220), "int_list")
  expect_error(collect_zoi_masses(mz, int, "x", 1, 2, 220), "numeric")
  expect_error(collect_zoi_masses(mz, int, c(1, NA, 3), 1, 2, 220), "NA")
  expect_error(collect_zoi_masses(mz, int, c(1, 2), 1, 2, 220), "same length")
  expect_error(collect_zoi_masses(empty_lists(2), int, eic, 1, 2, 220), "same length")
  expect_error(
    collect_zoi_masses(list(1, c(1, 2), 3), list(1, 1, 1), eic, 1, 2, 220),
    "matching length"
  )
})

test_that("scalar inputs are validated", {
  mz <- empty_lists(3)
  int <- empty_lists(3)
  eic <- c(1, 2, 3)
  expect_error(collect_zoi_masses(mz, int, eic, -1, 2, 220), "non-negative")
  expect_error(collect_zoi_masses(mz, int, eic, c(1, 2), 2, 220), "single")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 0, 220), "within")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 4, 220), "within")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 2.5, 220), "integer")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 2, NA_real_), "finite")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 2, c(220, 221)), "single")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 2, 220, min_points = -1), "non-negative")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 2, 220, min_points = 2.5), "integer")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 2, 220, fence = -1), "non-negative")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 2, 220, fence = Inf), "non-negative")
  expect_error(collect_zoi_masses(mz, int, eic, 1, 2, 220, legacy_walk = NA), "legacy_walk")
})
