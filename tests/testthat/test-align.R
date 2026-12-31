# Feature tables for the same ions in several runs. `drift` holds one function
# per run that returns the shift of an ion at a given time.
drifting <- function(ions, drift, scatter = 0.2) {
  tables <- lapply(names(drift), function(id) {
    time <- ions$time + drift[[id]](ions$time)
    data.frame(
      run_id = id,
      feature_id = sprintf("F%04d", seq_len(nrow(ions))),
      mz = ions$mz + stats::rnorm(nrow(ions), sd = 0.0005),
      location = time + stats::rnorm(nrow(ions), sd = scatter)
    )
  })
  do.call(rbind, tables)
}
many <- function(n = 150) {
  data.frame(mz = stats::runif(n, 100, 900), time = stats::runif(n, 20, 580))
}
none <- function(time) 0 * time
bend <- function(time) 8 * sin(time / 200)

test_that("a known drift is recovered in every run", {
  withr::local_seed(1)
  ions <- many()
  x <- drifting(
    ions,
    list(a = none, b = bend, c = function(time) -3 - time / 100)
  )
  # Each run misses some ions, and has ions of its own.
  x <- x[-sample(nrow(x), 60), ]
  own <- data.frame(
    run_id = sample(c("a", "b", "c"), 90, replace = TRUE),
    feature_id = sprintf("X%04d", 1:90),
    mz = stats::runif(90, 100, 900),
    location = stats::runif(90, 20, 580)
  )
  result <- measure_ms_align(
    rbind(x, own),
    reference = "a",
    tolerance = 0.01,
    max_shift = 20
  )

  aligned <- result$features[grepl("^F", result$features$feature_id), ]
  truth <- ions$time[as.integer(sub("F", "", aligned$feature_id))]
  before <- abs(aligned$location - truth)[aligned$run_id != "a"]
  after <- abs(aligned$predicted_location - truth)[aligned$run_id != "a"]
  expect_gt(stats::median(before), 4)
  # The scatter of 0.2 s alone gives a median error of 0.13 s.
  expect_lt(stats::median(after), 0.25)
  expect_lt(max(after), 1.5)

  expect_identical(result$features$location, rbind(x, own)$location)
  expect_identical(result$runs$run_id, c("a", "b", "c"))
  expect_identical(result$runs$reference, c(TRUE, FALSE, FALSE))
  expect_identical(is.na(result$runs$pairs), c(TRUE, FALSE, FALSE))
  expect_true(all(result$runs$after[-1] < 0.3))
  expect_true(all(result$runs$before[-1] > 3))
  expect_true(all(result$runs$close[-1] > 10 * result$runs$close_by_chance[-1]))
})

test_that("the reference run keeps its times and defaults to the largest run", {
  withr::local_seed(2)
  x <- drifting(many(), list(a = none, b = bend))
  x <- x[-(1:20), ]
  result <- measure_ms_align(x, tolerance = 0.01, max_shift = 20)
  expect_identical(result$processing$reference, "b")
  kept <- result$features[result$features$run_id == "b", ]
  expect_identical(kept$predicted_location, kept$location)
  expect_identical(result$runs$largest_shift[result$runs$reference], 0)
})

test_that("run identifiers can be numbers or factors", {
  withr::local_seed(14)
  x <- drifting(many(), list("20" = none, "3" = bend, "1" = bend))
  align <- function(x, reference) {
    measure_ms_align(x, reference, tolerance = 0.01, max_shift = 20)
  }
  named <- align(x, "20")
  for (convert in list(as.numeric, factor)) {
    y <- transform(x, run_id = convert(run_id))
    result <- align(y, y$run_id[[1]])
    expect_equal(result$runs, named$runs)
    expect_equal(
      result$features$predicted_location,
      named$features$predicted_location
    )
    expect_identical(result$features$run_id, y$run_id)
    expect_equal(align(y, NULL)$runs, named$runs)
  }
})

test_that("pairs that disagree with the others are left out", {
  withr::local_seed(3)
  x <- drifting(many(), list(a = none, b = bend))
  odd <- which(x$run_id == "b")[1:15]
  x$location[odd] <- x$location[odd] + 12
  result <- measure_ms_align(
    x,
    reference = "a",
    tolerance = 0.01,
    max_shift = 25
  )
  expect_false(any(
    result$pairs$used[result$pairs$feature_id %in% x$feature_id[odd]]
  ))
  expect_equal(
    result$pairs$residual,
    result$pairs$reference_location -
      result$pairs$location -
      result$pairs$shift
  )
  used <- result$pairs[result$pairs$used, ]
  expect_lt(stats::median(abs(used$residual)), 0.4)
})

test_that("features that could pair in two ways don't count", {
  withr::local_seed(4)
  ions <- many()
  # Ions 1 and 2 are isomers 5 s apart. Ion 3 is alone.
  ions$mz[1:3] <- c(200, 200, 950)
  ions$time[1:3] <- c(300, 305, 300)
  x <- drifting(ions, list(a = none, b = bend))
  paired <- measure_ms_align(
    x,
    reference = "a",
    tolerance = 0.01,
    max_shift = 20
  )$pairs$feature_id
  expect_false(any(c("F0001", "F0002") %in% paired))
  expect_true("F0003" %in% paired)
})

test_that("alignment never reverses the order of elution", {
  withr::local_seed(5)
  ions <- many()
  # Two groups of ions swap places, which no change in speed can do.
  ions$time[1:20] <- seq(290, 298, length.out = 20)
  ions$time[21:40] <- seq(312, 320, length.out = 20)
  swap <- function(time) {
    ifelse(time >= 312 & time <= 320, -12, 0) +
      ifelse(time >= 290 & time <= 298, 20, 0)
  }
  x <- drifting(ions, list(a = none, b = swap), scatter = 0.01)
  result <- measure_ms_align(
    x,
    reference = "a",
    tolerance = 0.01,
    max_shift = 50,
    span = 0.05
  )
  moved <- result$features[result$features$run_id == "b", ]
  moved <- moved[order(moved$location), ]
  expect_false(is.unsorted(moved$predicted_location))
})

test_that("the shift stays constant beyond the outermost pairs", {
  withr::local_seed(6)
  ions <- many()
  x <- drifting(ions, list(a = none, b = function(time) time / 50))
  ends <- data.frame(
    run_id = "b",
    feature_id = c("early", "late"),
    mz = c(50, 51),
    location = c(1, 640)
  )
  result <- measure_ms_align(
    rbind(x, ends),
    reference = "a",
    tolerance = 0.01,
    max_shift = 20
  )
  shift <- with(result$features, predicted_location - location)
  names(shift) <- result$features$feature_id
  expect_equal(shift[["early"]], result$pairs$shift[[1]])
  expect_equal(shift[["late"]], result$pairs$shift[[nrow(result$pairs)]])
})

test_that("runs with identical times keep them", {
  withr::local_seed(7)
  x <- drifting(many(), list(a = none, b = none), scatter = 0)
  result <- measure_ms_align(x, tolerance = 0.01, max_shift = 20)
  expect_equal(result$features$predicted_location, x$location)
  expect_true(all(result$pairs$used))
})

test_that("the tolerance can be given in ppm of the reference m/z", {
  withr::local_seed(8)
  ions <- many()
  x <- drifting(ions, list(a = none, b = bend))
  x$mz <- rep(ions$mz, 2)
  high <- ions$mz > 500
  x$mz[x$run_id == "b"] <- ions$mz * ifelse(high, 1 + 4e-6, 1 + 6e-6)
  paired <- measure_ms_align(
    x,
    reference = "a",
    tolerance = 5,
    tolerance_unit = "ppm",
    max_shift = 20
  )$pairs$feature_id
  expect_setequal(paired, sprintf("F%04d", which(high)))
})

test_that("features of opposite polarity are not paired", {
  withr::local_seed(9)
  x <- drifting(many(), list(a = none, b = bend))
  x$polarity <- "positive"
  other <- x$run_id == "b" & x$feature_id %in% sprintf("F%04d", 1:30)
  x$polarity[other] <- "negative"
  x$polarity[x$feature_id == "F0050"] <- NA
  paired <- measure_ms_align(
    x,
    reference = "a",
    tolerance = 0.01,
    max_shift = 20
  )$pairs$feature_id
  expect_setequal(paired, sprintf("F%04d", 31:150))
})

test_that("unrelated runs are refused", {
  withr::local_seed(10)
  # Whole m/z values, so that many features match by chance.
  whole <- function(n) {
    data.frame(mz = sample(50:400, n), time = stats::runif(n, 20, 580))
  }
  refused <- vapply(
    1:20,
    function(i) {
      x <- rbind(
        cbind(run_id = "a", drifting(whole(250), list(a = none))[-1]),
        cbind(run_id = "b", drifting(whole(250), list(b = none))[-1])
      )
      inherits(
        try(
          measure_ms_align(x, tolerance = 0.2, max_shift = 60),
          silent = TRUE
        ),
        "try-error"
      )
    },
    logical(1)
  )
  expect_true(all(refused))

  x <- drifting(many(), list(a = none, b = bend))
  back <- x$run_id == "b"
  x$location[back] <- 600 - x$location[back]
  x$mz <- round(x$mz)
  expect_error(
    measure_ms_align(x, tolerance = 0.2, max_shift = 60),
    "don't agree on a drift"
  )
})

test_that("alignment lets correspondence tell drifting isomers apart", {
  withr::local_seed(11)
  ions <- many(80)
  # Two isomers 6 s apart, and a drift of about 6 s.
  ions$mz[1:2] <- 132.102
  ions$time[1:2] <- c(300, 306)
  x <- drifting(ions, list(a = none, b = function(time) 6 + time / 1000))
  aligned <- measure_ms_align(
    x,
    reference = "a",
    tolerance = 0.005,
    max_shift = 20
  )$features
  track <- function(times) {
    x <- aligned
    x$location <- times
    # measure compares this column instead of `location` when it is present.
    x$predicted_location <- NULL
    x$ms_spectrum <- lapply(x$mz, function(mz) {
      data.frame(mz = mz, intensity = 1)
    })
    tracked <- measure::measure_correspondence(
      x,
      rt_sigma = 1,
      rt_max_diff = 3,
      min_ms_cosine = 0.9,
      mz_tol = 0.005
    )
    tracked$assignments
  }
  members <- function(x) {
    split(paste(x$run_id, x$feature_id), x$track_id)
  }
  right <- function(x) {
    sum(vapply(
      members(x),
      function(m) length(m) == 2L && length(unique(sub(".* ", "", m))) == 1L,
      logical(1)
    ))
  }
  expect_identical(right(track(aligned$predicted_location)), 80L)
  # Without alignment, the first isomer of run b sits on the second of run a.
  wrong <- members(track(aligned$location))
  expect_true(any(vapply(
    wrong,
    setequal,
    logical(1),
    c("a F0002", "b F0001")
  )))
})

test_that("features found in simulated spectra can be aligned", {
  skip_without("xcms")
  withr::local_seed(12)
  n <- 40
  ions <- data.frame(
    mz = sort(stats::runif(n, 100, 900)),
    time = stats::runif(n, 20, 220),
    sd = 2,
    height = 20000
  )
  time <- seq(0, 240, by = 0.5)
  find <- function(id, shift) {
    moved <- transform(ions, time = time + shift(time))
    x <- survey_run(elute(moved, time), time, injection_id = id)
    measure_ms_features(x, peak_width = c(4, 16))$features
  }
  found <- rbind(find("a", none), find("b", function(time) 4 - time / 60))
  result <- measure_ms_align(
    found,
    reference = "a",
    tolerance = 0.005,
    max_shift = 15
  )
  expect_gt(result$runs$used[[2]], 30)
  expect_lt(result$runs$after[[2]], 0.5)
  expect_gt(result$runs$before[[2]], 1.5)
  expect_identical(result$processing$operation, "retention_alignment")
})

test_that("input that can't be aligned is refused with a reason", {
  withr::local_seed(13)
  x <- drifting(many(40), list(a = none, b = bend))
  align <- function(x, ..., tolerance = 0.01, max_shift = 20) {
    measure_ms_align(x, ..., tolerance = tolerance, max_shift = max_shift)
  }
  expect_snapshot(error = TRUE, {
    align(x[-3])
    align(transform(x, mz = NA_real_))
    align(rbind(x, x))
    align(x[x$run_id == "a", ])
    align(x, reference = "c")
    align(x, max_shift = 200)
    align(x, min_pairs = 60)
    align(x, min_pairs = 2)
    align(x, span = 2)
    align(x, tolerance = 0)
  })
})
