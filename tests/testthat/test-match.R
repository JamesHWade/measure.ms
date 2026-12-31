test_that("cosine is the weighted sum over peaks with the same m/z", {
  x <- fragment_run(list(peaks(c(50, 60, 70), c(9, 16, 25))), 100)
  library <- reference(list(peaks(c(50.001, 70.002, 80), c(4, 1, 36))), 100)
  out <- measure_ms_match(x, library, "cosine", tolerance = 0.01)

  # Weights are square roots: (3 * 2 + 5 * 1) / sqrt(50 * 41).
  expect_equal(out$candidates$score, 11 / sqrt(50 * 41))
  expect_equal(out$candidates$matched_peaks, 2L)
  expect_equal(out$candidates$library_peaks, 3L)
  expect_equal(out$candidates$matches[[1]]$library_mz, c(50.001, 70.002))
  expect_equal(out$scans$status, "candidates")

  raw <- measure_ms_match(
    x,
    library,
    "cosine",
    tolerance = 0.01,
    intensity_power = 1,
    mz_power = 1
  )
  a <- c(50 * 9, 60 * 16, 70 * 25)
  b <- c(50.001 * 4, 70.002 * 1, 80 * 36)
  expect_equal(
    raw$candidates$score,
    (a[1] * b[1] + a[3] * b[2]) / sqrt(sum(a^2) * sum(b^2))
  )
})

test_that("modified cosine and neutral loss allow for the precursor difference", {
  # The scan is the library compound plus 14 on the part that gives 74.
  x <- fragment_run(list(peaks(c(50, 74, 114), c(1, 1, 1))), 114)
  library <- reference(list(peaks(c(50, 60, 100), c(1, 1, 1))), 100)
  score <- function(type) {
    measure_ms_match(x, library, type, tolerance = 0.01)$candidates
  }
  expect_equal(score("cosine")$score, 1 / 3)
  expect_equal(score("modified_cosine")$score, 1)
  expect_equal(
    score("modified_cosine")$matches[[1]]$shifted,
    c(FALSE, TRUE, TRUE)
  )
  expect_equal(score("neutral_loss")$score, 2 / 3)
  expect_equal(score("neutral_loss")$matches[[1]]$mz, c(74, 114))
  expect_equal(score("modified_cosine")$precursor_difference, 14)

  # An intact precursor pairs with any other unless it is left out.
  out <- measure_ms_match(
    x,
    library,
    "neutral_loss",
    tolerance = 0.01,
    exclude_precursor = 0.5
  )
  expect_equal(out$candidates$score, 1 / 2)
})

test_that("contested peaks are paired for the highest total", {
  # Peak 50.00 is nearest to 50.00, but pairing it with 50.02 lets both match.
  x <- fragment_run(list(peaks(c(49.985, 50), c(1, 1))), 100)
  library <- reference(list(peaks(c(50, 50.015), c(1, 1))), 100)
  out <- measure_ms_match(x, library, "cosine", tolerance = 0.0151)
  expect_equal(out$candidates$score, 1)
  expect_equal(out$candidates$matches[[1]]$library_mz, c(50, 50.015))
})

test_that("chosen pairs match an exhaustive search", {
  every_total <- function(i, j, value) {
    if (length(i) == 0L) {
      return(0)
    }
    rest <- i != i[[1L]] & j != j[[1L]]
    max(
      value[[1L]] + every_total(i[rest], j[rest], value[rest]),
      every_total(i[-1L], j[-1L], value[-1L])
    )
  }
  withr::with_seed(7, {
    for (round in 1:60) {
      edges <- unique(data.frame(
        i = sample(5, 9, replace = TRUE),
        j = sample(4, 9, replace = TRUE)
      ))
      value <- runif(nrow(edges))
      chosen <- .best_pairs(edges$i, edges$j, value)
      expect_false(anyDuplicated(edges$i[chosen]) > 0)
      expect_false(anyDuplicated(edges$j[chosen]) > 0)
      expect_equal(sum(value[chosen]), every_total(edges$i, edges$j, value))
    }
  })
})

test_that("repeated m/z values count as separate peaks", {
  spectrum <- peaks(c(50, 50, 70), c(9, 4, 1))
  x <- fragment_run(list(spectrum), 100)
  out <- measure_ms_match(x, reference(list(spectrum), 100), tolerance = 0)
  expect_equal(out$candidates$score, 1)
  expect_equal(out$candidates$matched_peaks, 3L)
})

test_that("ppm tolerances follow the library m/z", {
  x <- fragment_run(list(peaks(c(100, 1000), c(1, 1))), 500)
  library <- reference(list(peaks(c(100.0009, 1000.009), c(1, 1))), 500)
  match <- function(tolerance) {
    measure_ms_match(x, library, tolerance = tolerance, tolerance_unit = "ppm")
  }
  expect_equal(match(9.1)$candidates$matched_peaks, 2L)
  expect_equal(match(8.9)$scans$status, "no_candidates")
})

test_that("candidates are ranked and the rest are counted", {
  x <- fragment_run(list(peaks(c(50, 60), c(1, 1))), 100)
  library <- reference(
    list(
      peaks(50, 1),
      peaks(c(50, 60), c(1, 1)),
      peaks(c(50, 60, 70), c(1, 1, 1)),
      peaks(60, 1),
      peaks(80, 1)
    ),
    100
  )
  library$name <- letters[1:5]
  out <- measure_ms_match(x, library, tolerance = 0.01, max_candidates = 3)
  expect_equal(out$candidates$name, c("b", "c", "a", "d"))
  expect_equal(out$candidates$rank, c(1L, 2L, 3L, 3L))
  expect_equal(out$scans$compared, 5L)
  expect_equal(out$scans$candidates, 4L)
  expect_equal(out$scans$gap, 1 - 2 / sqrt(6))

  top <- measure_ms_match(x, library, tolerance = 0.01, max_candidates = 1)
  expect_equal(top$candidates$name, "b")
  expect_equal(top$scans$candidates, 4L)

  two <- measure_ms_match(x, library, tolerance = 0.01, min_matched_peaks = 2)
  expect_equal(two$candidates$name, c("b", "c"))

  # The gap is to the next compound, not to another spectrum of the best one.
  library$candidate_id[2:3] <- "same"
  same <- measure_ms_match(x, library, tolerance = 0.01)
  expect_equal(same$scans$gap, 1 - 1 / sqrt(2))
  library$candidate_id <- "same"
  expect_equal(
    measure_ms_match(x, library, tolerance = 0.01)$scans$gap,
    NA_real_
  )
})

test_that("polarity and precursor limits choose the library spectra", {
  spectrum <- peaks(c(50, 60), c(1, 1))
  x <- fragment_run(list(spectrum, spectrum), 100, c("positive", "negative"))
  library <- reference(
    list(spectrum, spectrum, spectrum),
    c(100, 100.02, 100),
    c("positive", "positive", "negative")
  )
  out <- measure_ms_match(x, library, tolerance = 0.01)
  expect_equal(out$scans$compared, c(2L, 1L))
  out <- measure_ms_match(
    x,
    library,
    tolerance = 0.01,
    precursor_tolerance = 0.01
  )
  expect_equal(out$candidates$spectrum_id, c("ref-1", "ref-3"))
})

test_that("scans that cannot be compared say why", {
  spectrum <- peaks(c(50, 60), c(1, 1))
  x <- fragment_run(
    list(spectrum, peaks(numeric(), numeric()), peaks(70, 1)),
    c(NA, 100, 100)
  )
  library <- reference(list(spectrum), 100)
  out <- measure_ms_match(x, library, "modified_cosine", tolerance = 0.01)
  expect_equal(out$scans$status, c("no_precursor", "no_peaks", "no_candidates"))
  expect_equal(nrow(out$candidates), 0L)
  expect_type(out$candidates$matches, "list")

  # Plain cosine needs no precursor unless you limit it.
  out <- measure_ms_match(
    x,
    library,
    "cosine",
    tolerance = 0.01,
    scans = "scan-1"
  )
  expect_equal(out$scans$status, "candidates")
  expect_equal(out$candidates$precursor_difference, NA_real_)
})

test_that("small peaks can be left out", {
  x <- fragment_run(list(peaks(c(50, 60), c(100, 1))), 100)
  library <- reference(list(peaks(c(50, 70), c(100, 1))), 100)
  out <- measure_ms_match(x, library, tolerance = 0.01, min_intensity = 0.02)
  expect_equal(out$candidates$score, 1)
  expect_equal(out$scans$peak_count, 1L)
})

test_that("the record states the settings and claims no identity", {
  spectrum <- peaks(c(50, 60), c(1, 1))
  x <- fragment_run(list(spectrum), 100)
  library <- reference(list(spectrum), 100)
  record <- measure_ms_match(x, library, tolerance = 0.01)$processing
  expect_equal(record$score, "cosine")
  expect_equal(record$tolerance, 0.01)
  expect_equal(record$identity, "not_assessed")
  expect_equal(nchar(record$library_sha256), 64L)
  library$peaks[[1]]$intensity[[1]] <- 2
  changed <- measure_ms_match(x, library, tolerance = 0.01)$processing
  expect_false(changed$library_sha256 == record$library_sha256)
})

test_that("fragment scans from a file can be matched", {
  skip_without_mzr()
  run <- example_run("numpress.mzML")
  x <- collect(run)
  first <- x$scans[x$scans$ms_level %in% 2L, ][1, ]
  spectrum <- first$.measures[[1]]
  library <- reference(
    list(peaks(spectrum$location, spectrum$value)),
    250.5,
    first$polarity
  )
  out <- measure_ms_match(x, library, tolerance = 0.001, scans = first$scan_id)
  expect_equal(out$candidates$score, 1)
})

test_that("unusable input is refused", {
  spectrum <- peaks(c(50, 60), c(1, 1))
  x <- fragment_run(list(spectrum), 100)
  library <- reference(list(spectrum), 100)
  bad <- function(name, value) {
    library[[name]] <- value
    library
  }
  expect_snapshot(error = TRUE, {
    measure_ms_match(library, library, tolerance = 0.01)
    measure_ms_match(x, library[1:4], tolerance = 0.01)
    measure_ms_match(x, library[c(1, 1), ], tolerance = 0.01)
    measure_ms_match(x, bad("rank", 1), tolerance = 0.01)
    measure_ms_match(x, bad("candidate_id", ""), tolerance = 0.01)
    measure_ms_match(x, bad("polarity", "pos"), tolerance = 0.01)
    measure_ms_match(x, bad("precursor_mz", NA_real_), tolerance = 0.01)
    measure_ms_match(
      x,
      bad("peaks", list(data.frame(mz = 1))),
      tolerance = 0.01
    )
    measure_ms_match(x, library, tolerance = -1)
    measure_ms_match(x, library, tolerance = 0.01, min_intensity = 2)
    measure_ms_match(x, library, tolerance = 0.01, scans = "scan-9")
    measure_ms_match(
      fragment_run(list(spectrum), 100, spectrum_type = "profile"),
      library,
      tolerance = 0.01
    )
    measure_ms_match(
      fragment_run(list(spectrum), 100, polarity = NA_character_),
      library,
      tolerance = 0.01
    )
  })
})
