time <- seq(0, 120, by = 0.5)
ions <- data.frame(
  mz = c(150.1, 300.2, 450.3, 450.3, 700.4),
  time = c(30, 60, 80, 90, 60),
  sd = c(2, 3, 2, 2, 1.5),
  height = c(1000, 50000, 8000, 5000, 3000)
)

test_that("centWave finds each simulated ion and nothing else", {
  skip_without("xcms")
  withr::local_seed(1)
  x <- survey_run(elute(ions, time), time)
  found <- measure_ms_features(x, peak_width = c(4, 16))$features

  expect_equal(nrow(found), 5L)
  expect_identical(found$feature_id, sprintf("F%04d", 1:5))
  expect_false(is.unsorted(round(found$mz, 6)))
  # Two ions have the same m/z, so noise decides which comes first.
  found <- found[order(round(found$mz, 1), found$location), ]
  expect_lt(max(abs(found$mz / ions$mz - 1)), 3e-6)
  expect_lt(max(abs(found$location - ions$time)), 1)
  expect_equal(found$height, ions$height, tolerance = 0.1)
  expect_equal(
    found$area,
    ions$height * ions$sd * sqrt(2 * pi),
    tolerance = 0.05
  )
  expect_true(all(found$start < found$location & found$location < found$end))
  expect_equal(found$width, found$end - found$start)
})

test_that("heights are right when each scan holds only one ion", {
  skip_without("xcms")
  trace <- function(center) 5000 * exp(-((time - center) / 2)^2) + 20
  alone <- survey_run(lapply(trace(60), function(i) peaks(200, i)), time)
  pair <- survey_run(
    Map(function(a, b) peaks(c(200, 300), c(a, b)), trace(60), trace(60)),
    time
  )
  for (x in list(alone, pair)) {
    found <- measure_ms_features(x, c(4, 12))$features
    expect_equal(found$height, rep(5020, nrow(found)))
    expect_equal(
      found$area,
      rep(5000 * 2 * sqrt(pi) + 20 * found$width[[1]], nrow(found)),
      tolerance = 0.01
    )
  }
  expect_equal(nrow(found), 2L)
})

test_that("peaks that fill a short run need a lower ratio", {
  skip_without("xcms")
  short <- seq(0, 60, by = 0.5)
  trace <- 5000 *
    exp(-((short - 25) / 2)^2) +
    3000 * exp(-((short - 31) / 2)^2) +
    20
  x <- survey_run(lapply(trace, function(i) peaks(132.1019, i)), short)
  expect_equal(nrow(measure_ms_features(x, c(4, 12))$features), 0L)
  found <- measure_ms_features(x, c(4, 12), min_snr = 3)$features
  expect_equal(found$location, c(25, 31), tolerance = 0.05)
})

test_that("each feature points back to its run", {
  skip_without("xcms")
  withr::local_seed(1)
  x <- survey_run(elute(ions, time), time, polarity = "negative")
  result <- measure_ms_features(x, peak_width = c(4, 16), min_height = 2000)
  found <- result$features

  expect_equal(nrow(found), 4L)
  expect_identical(unique(found$run_id), "inj")
  expect_identical(unique(found$polarity), "negative")
  expect_identical(unique(found$record_level), "ion_feature")
  expect_identical(unique(found$source_id), "file")
  expect_identical(unique(found$source_sha256), strrep("a", 64))
  apex <- match(found$apex_scan_id, x$scans$scan_id)
  expect_equal(x$scans$retention_time[apex], found$location)
  expect_identical(
    found$ms_spectrum[[2]],
    data.frame(mz = found$mz[[2]], intensity = found$height[[2]])
  )
  expect_identical(result$processing$method, "centwave")
  expect_identical(result$processing$backend_settings$prefilter, c(3, 2000))
  expect_identical(result$processing$backend_settings$snthresh, 10)
  expect_identical(result$processing$scan_count, length(time))
})

test_that("a run without peaks gives an empty table of the same shape", {
  skip_without("xcms")
  withr::local_seed(1)
  noise <- survey_run(elute(ions[0, ], time), time)
  empty <- survey_run(rep(list(peaks(numeric(), numeric())), 20), 1:20)
  full <- survey_run(elute(ions, time), time)
  shape <- measure_ms_features(full, c(4, 16))$features[0, ]

  expect_no_warning(none <- measure_ms_features(noise, c(4, 16))$features)
  expect_equal(none, shape, ignore_attr = TRUE)
  expect_equal(measure_ms_features(empty, c(4, 16))$features, shape)
  expect_equal(
    measure_ms_features(empty, 6, "matched_filter")$features,
    shape
  )
})

test_that("neither the time unit nor the order of points changes the result", {
  skip_without("xcms")
  withr::local_seed(1)
  spectra <- elute(ions, time)
  in_seconds <- measure_ms_features(survey_run(spectra, time), c(4, 16))
  in_minutes <- measure_ms_features(
    survey_run(spectra, time / 60, time_unit = "min"),
    c(4, 16) / 60
  )
  expect_equal(
    in_minutes$features$location * 60,
    in_seconds$features$location
  )
  expect_equal(in_minutes$features$area * 60, in_seconds$features$area)
  expect_identical(in_minutes$processing$time_unit, "min")

  mixed <- lapply(spectra, function(s) {
    s <- rbind(s, peaks(c(200, 210), c(0, NA)))
    s[sample(nrow(s)), ]
  })
  shuffled <- survey_run(mixed, time)
  shuffled$scans <- shuffled$scans[sample(nrow(shuffled$scans)), ]
  expect_equal(
    measure_ms_features(shuffled, c(4, 16))$features,
    in_seconds$features
  )
})

test_that("matched filtering finds small peaks beside much taller ones", {
  skip_without("xcms")
  withr::local_seed(1)
  # More peaks of one ion than the five that xcms returns by default.
  low_resolution <- data.frame(
    mz = c(rep(73, 8), 147),
    time = c(seq(15, 105, length.out = 8), 60),
    sd = 1.5,
    height = c(1e6, 5000, 8000, 1e6, 6000, 9000, 20000, 1e6, 7000)
  )
  spectra <- elute(low_resolution, time, noise = 0, scatter = 500)
  x <- survey_run(spectra, time)
  find <- function(...) {
    measure_ms_features(x, 6, "matched_filter", min_height = 1000, ...)
  }

  found <- find()$features
  expect_equal(nrow(found), 9L)
  found <- found[order(round(found$mz), found$location), ]
  expect_lt(max(abs(found$location - low_resolution$time)), 1)
  expect_equal(found$height, low_resolution$height, tolerance = 0.1)
  true_area <- low_resolution$height * 1.5 * sqrt(2 * pi)
  expect_equal(found$area / true_area, rep(0.86, 9), tolerance = 0.05)
  # The ratio compares a peak with the average of its slice.
  expect_lt(nrow(find(min_snr = 10)$features), 9L)
})

test_that("empty scans don't disturb the search", {
  skip_without("xcms")
  withr::local_seed(1)
  spectra <- elute(ions, time, noise = 0)
  expect_gt(sum(vapply(spectra, nrow, integer(1)) == 0L), 50L)
  x <- survey_run(spectra, time)
  wavelet <- measure_ms_features(x, c(4, 16))$features
  matched <- measure_ms_features(
    x,
    8,
    "matched_filter",
    min_height = 100
  )$features
  for (found in list(wavelet, matched)) {
    expect_equal(nrow(found), 5L)
    found <- found[order(round(found$mz, 1), found$location), ]
    expect_lt(max(abs(found$location - ions$time)), 1)
    expect_lt(max(abs(found$mz_max / ions$mz - 1)), 3e-5)
  }
})

test_that("features from two runs can be tracked with measure", {
  skip_without("xcms")
  withr::local_seed(1)
  runs <- lapply(c("a", "b"), function(id) {
    later <- transform(ions, time = time + if (id == "b") 1.5 else 0)
    measure_ms_features(
      survey_run(elute(later, time), time, injection_id = id),
      peak_width = c(4, 16)
    )$features
  })
  tracked <- measure::measure_correspondence(
    do.call(rbind, runs),
    rt_sigma = 3,
    rt_max_diff = 5,
    min_ms_cosine = 0.9,
    mz_tol = 0.005
  )
  expect_equal(nrow(tracked$tracks), 5L)
  expect_identical(unique(tracked$tracks$n_runs), 2L)
  expect_identical(
    tracked$assignments$track_id[1:5],
    tracked$assignments$track_id[6:10]
  )
})

test_that("the scans to search must be clear", {
  withr::local_seed(1)
  x <- survey_run(elute(ions, time), time)
  both <- x
  both$scans$polarity <- rep_len(c("positive", "negative"), length(time))
  profile <- x
  profile$scans$spectrum_type <- "profile"
  fragments <- x
  fragments$scans$ms_level <- 2L
  repeated <- x
  repeated$scans$retention_time[[2]] <- repeated$scans$retention_time[[1]]

  expect_snapshot(error = TRUE, {
    measure_ms_features(x$scans, c(4, 16))
    measure_ms_features(both, c(4, 16))
    measure_ms_features(x, c(4, 16), polarity = "negative")
    measure_ms_features(x, c(4, 16), stream_id = "ms2")
    measure_ms_features(profile, c(4, 16))
    measure_ms_features(fragments, c(4, 16))
    measure_ms_features(repeated, c(4, 16))
  })

  skip_without("xcms")
  both <- measure_ms_features(both, c(4, 16), polarity = "negative")
  expect_identical(both$processing$scan_count, length(time) %/% 2L)
})

test_that("settings are checked", {
  withr::local_seed(1)
  x <- survey_run(elute(ions, time), time)
  expect_snapshot(error = TRUE, {
    measure_ms_features(x, 6)
    measure_ms_features(x, c(16, 4))
    measure_ms_features(x, c(4, 16), "matched_filter")
    measure_ms_features(x, c(4, 16), bin_width = 0.1)
    measure_ms_features(x, 6, "matched_filter", ppm = 10, min_points = 4)
    measure_ms_features(x, c(4, 16), "centwave", 10)
    measure_ms_features(x, c(4, 16), ppm = 0)
    measure_ms_features(x, c(4, 16), min_height = -1)
  })

  skip_without("xcms")
  expect_snapshot(error = TRUE, measure_ms_features(x, c(0.1, 0.4)))
})

test_that("a missing xcms is reported with the way to install it", {
  withr::local_seed(1)
  x <- survey_run(elute(ions, time), time)
  local_mocked_bindings(.has_package = function(package) FALSE)
  expect_snapshot(error = TRUE, measure_ms_features(x, c(4, 16)))
})
