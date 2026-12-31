gaussian <- function(mz, center, height, sd = 0.004) {
  height * exp(-0.5 * ((mz - center) / sd)^2)
}

test_that("centroids sit at the center of simulated peaks", {
  mz <- seq(100, 101, by = 0.0017)
  centers <- c(100.1234, 100.5, 100.9001)
  heights <- c(1000, 50, 2e6)
  signal <- Reduce(
    `+`,
    Map(gaussian, centers, heights, MoreArgs = list(mz = mz))
  )
  signal[signal < 1e-6] <- 0
  x <- measure_ms_centroid(
    fragment_run(list(peaks(mz, signal)), 200, spectrum_type = "profile")
  )
  out <- x$scans$.measures[[1]]
  expect_s3_class(out, "measure_tbl")
  # Within 0.00005, a small part of the 0.0017 between points.
  expect_lt(max(abs(out$location - centers)), 5e-5)
  expect_equal(out$value, heights, tolerance = 0.03)
  expect_equal(x$scans$spectrum_type, "centroid")
})

test_that("two peaks need a deep enough valley between them", {
  mz <- seq(100, 100.1, by = 0.001)
  pair <- function(distance) {
    gaussian(mz, 100.05 - distance / 2, 100) +
      gaussian(mz, 100.05 + distance / 2, 100)
  }
  pick <- function(distance, valley) {
    .pick_peaks(mz, pair(distance), 0.01, valley)$mz
  }
  # At 3.5 standard deviations apart, the dip is 43% of the height.
  # The overlap pulls both centroids inward by 0.0004.
  expect_equal(pick(0.014, 0.5), c(100.043, 100.057), tolerance = 5e-6)
  expect_length(pick(0.014, 0.4), 1L)
  expect_equal(pick(0.014, 0.4), 100.05, tolerance = 1e-6)
  # At 2.6, it is 85%.
  expect_length(pick(0.0104, 0.5), 1L)
  expect_length(pick(0.0104, 0.95), 2L)
})

test_that("noise on top of a peak does not split it", {
  mz <- 100 + 0:8 * 0.001
  signal <- c(0, 20, 60, 95, 90, 100, 55, 25, 0)
  out <- .pick_peaks(mz, signal, 0, 0.5)
  expect_equal(out$intensity, 100)
  expect_equal(out$apex, 6L)
  # Points of at least 25: positions 3 to 8.
  expect_equal(out$mz, weighted.mean(mz[3:8], signal[3:8] - 25))
  expect_equal(c(out$first, out$last), c(3L, 8L))
})

test_that("many shallow dips in a row are resolved from the shallowest", {
  signal <- c(0, 50, 45, 60, 20, 80, 75, 82, 70, 81, 0, 5, 0)
  out <- .pick_peaks(seq_along(signal), signal, 0, 0.5)
  expect_equal(out$intensity, c(60, 82, 5))
  expect_equal(
    .pick_peaks(seq_along(signal), signal, 10, 0.5)$intensity,
    c(60, 82)
  )
})

test_that("leaving out weak peaks doesn't change the others", {
  pick <- function(signal, least) {
    as.data.frame(.pick_peaks(seq_along(signal), signal, least, 0.5))
  }
  # The second peak must not lend its points to the first.
  expect_equal(pick(c(0, 40, 10, 30, 0), 35)$mz, 2)

  signal <- withr::with_seed(1, stats::rpois(2000, 20) * stats::rexp(2000))
  all <- pick(signal, 0)
  for (least in c(10, 40, 80)) {
    kept <- all[all$intensity >= least, ]
    expect_gt(nrow(all), nrow(kept))
    expect_gt(nrow(kept), 0)
    expect_equal(pick(signal, least), kept, ignore_attr = "row.names")
  }
  expect_length(.pick_peaks(1:3, c(0, 5, 0), 10, 0.5)$mz, 0L)
})

test_that("one narrow step doesn't make its neighbors look like gaps", {
  mz <- c(100, 100.001, 100.0011, 100.0021, 100.0031)
  expect_length(.pick_peaks(mz, c(0, 8, 10, 8, 0), 0, 0.5)$mz, 1L)
  even <- seq(200, 200.02, by = 0.001)
  extra <- sort(c(even, 200.0101))
  signal <- gaussian(extra, 200.01, 100)
  expect_length(.pick_peaks(extra, signal, 0.01, 0.5)$mz, 1L)
})

test_that("a point alone between two gaps is a peak of its own", {
  left <- seq(100, 100.02, by = 0.001)
  mz <- c(left, 100.04, left + 0.06)
  signal <- c(gaussian(left, 100.01, 100), 50, gaussian(left, 100.01, 100))
  expect_equal(
    .pick_peaks(mz, signal, 0.01, 0.5)$mz,
    c(100.01, 100.04, 100.07),
    tolerance = 1e-7
  )
})

test_that("a gap in the sampling ends a peak", {
  mz <- c(100, 100.001, 100.002, 100.02, 100.021, 100.022)
  out <- .pick_peaks(mz, c(5, 10, 9, 9, 10, 5), 0, 0.5)
  expect_equal(out$apex, c(2L, 5L))
  expect_equal(out$last[[1]], 3L)
  # Slowly widening steps are not gaps.
  mz <- 100 + cumsum(0.001 * 1.2^(0:6))
  expect_length(.pick_peaks(mz, c(1, 4, 8, 10, 8, 4, 1), 0, 0.5)$mz, 1L)
})

test_that("flat tops, single points and edges are handled", {
  flat <- .pick_peaks(1:7, c(0, 5, 10, 10, 10, 5, 0), 0, 0.5)
  expect_equal(flat$mz, 4)
  expect_equal(flat$apex, 4L)
  expect_equal(.pick_peaks(100, 7, 0, 0.5)$mz, 100)
  expect_equal(.pick_peaks(1:3, c(9, 3, 0), 0, 0.5)$apex, 1L)
  expect_equal(.pick_peaks(1:3, c(0, 3, 9), 0, 0.5)$apex, 3L)
  expect_length(.pick_peaks(numeric(), numeric(), 0, 0.5)$mz, 0L)
  expect_length(.pick_peaks(1:3, c(0, NA, -1), 0, 0.5)$mz, 0L)
})

test_that("the original is kept and each centroid points back to it", {
  mz <- seq(100, 100.05, by = 0.002)
  spectrum <- peaks(mz, round(gaussian(mz, 100.021, 1000)))
  x <- fragment_run(
    list(spectrum, peaks(c(50, 60), c(1, 2))),
    200,
    spectrum_type = c("profile", "centroid")
  )
  x$scans$.source_rows[[1]] <- 1000L + seq_along(mz)
  x$scans$.saturated[[1]] <- mz == 100.020
  out <- measure_ms_centroid(x)

  expect_equal(x$scans$spectrum_type, c("profile", "centroid"))
  expect_equal(nrow(x$scans$.measures[[1]]), length(mz))
  expect_equal(out$scans[2, ], x$scans[2, ])
  tallest <- which.max(spectrum$intensity)
  expect_equal(out$scans$.source_rows[[1]], 1000L + tallest)
  expect_true(out$scans$.saturated[[1]])

  x$scans$.saturated[[1]] <- rep(NA, length(mz))
  expect_equal(measure_ms_centroid(x)$scans$.saturated[[1]], NA)
  x$scans$.saturated[[1]] <- rep(FALSE, length(mz))
  expect_false(measure_ms_centroid(x)$scans$.saturated[[1]])

  declaration <- measure::measure_parser(out)
  expect_equal(declaration$parser_name, "measure_ms_centroid")
  expect_match(
    declaration$assumptions,
    "in 1 scans .* min_intensity 0, valley 0.5 and height fraction 0.25",
    all = FALSE
  )
})

test_that("the calculation is declared and survives saving", {
  skip_without_mzr()
  run <- example_run("scans.mzXML")
  x <- collect(run)
  before <- measure::measure_parser(x)$assumptions
  out <- measure_ms_centroid(x)
  added <- setdiff(measure::measure_parser(out)$assumptions, before)
  expect_match(added, "Centroids calculated from profile points", all = FALSE)

  path <- withr::local_tempdir()
  measure::write_measure_acquisition(out, file.path(path, "run"))
  back <- measure::read_measure_acquisition(file.path(path, "run"))
  expect_equal(measure::measure_parser(back)$assumptions, c(before, added))
  expect_equal(back$scans$.measures, out$scans$.measures)
})

test_that("input that cannot be centroided is refused", {
  spectrum <- peaks(c(50, 60), c(1, 1))
  x <- fragment_run(list(spectrum), 100)
  profile <- fragment_run(list(spectrum), 100, spectrum_type = "profile")
  reversed <- fragment_run(
    list(spectrum[2:1, ]),
    100,
    spectrum_type = "profile"
  )
  expect_snapshot(error = TRUE, {
    measure_ms_centroid(spectrum)
    measure_ms_centroid(x)
    measure_ms_centroid(x, scans = "scan-1")
    measure_ms_centroid(profile, scans = "scan-9")
    measure_ms_centroid(profile, valley = 2)
    measure_ms_centroid(profile, min_intensity = NA)
    measure_ms_centroid(reversed)
  })
})
