# Scan 5 is a profile spectrum, and scan 6 does not say what it is.
centroid_scans <- c(1:4, 7, 8)
windows <- list(tic = NULL, low = c(100, 100.01), high = c(250.4, 250.6))

without_processing <- function(x) {
  attr(x, "processing") <- NULL
  x
}

test_that("paged traces equal the traces of a fully loaded run", {
  skip_without_mzr()
  run <- example_run("numpress.mzML")
  loaded <- collect(run, scans = centroid_scans)
  for (page_points in c(1, 3, 1e6)) {
    for (level in 1:2) {
      x <- measure_ms_extract(
        run,
        "positive",
        level,
        windows,
        scans = centroid_scans,
        page_points = page_points
      )
      expect_equal(unique(x$trace), names(windows))
      for (name in names(windows)) {
        core <- measure::measure_ms_trace(
          loaded,
          "ms",
          "positive",
          level,
          windows[[name]]
        )
        expect_identical(
          without_processing(x[x$trace == name, -1]),
          without_processing(core)
        )
      }
    }
  }
})

test_that("traces report the sums written to the file", {
  skip_without_mzr()
  x <- measure_ms_extract(
    example_run("scans.mzXML"),
    "positive",
    1,
    list(tic = NULL, high = c(250.4, 250.6)),
    scans = c(1, 2)
  )

  expect_equal(x$trace, c("tic", "tic", "high", "high"))
  expect_equal(x$value, c(330, 0, 300, 0), tolerance = 0)
  expect_equal(
    x$status,
    c("calculated", "empty_scan", "calculated", "empty_scan")
  )
})

test_that("a supplied polarity and type make unstated scans usable", {
  skip_without_mzr()
  path <- system.file("extdata", "numpress.mzML", package = "measure.ms")
  run <- measure_ms_open(
    path,
    polarity = "positive",
    spectrum_type = "centroid"
  )
  x <- measure_ms_extract(run, "positive", 1, scans = c(6, 8))

  expect_equal(x$scan_id, c("scan=7", "scan=9"))
  expect_equal(x$value, c(15, 612), tolerance = 2e-4)
})

test_that("each trace records its window and source file", {
  skip_without_mzr()
  run <- example_run("numpress.mzML")
  x <- measure_ms_extract(run, "positive", 2, windows)
  processing <- attr(x, "processing")

  expect_named(processing, names(windows))
  expect_null(processing$tic$mz_range)
  expect_equal(processing$high$mz_range, c(250.4, 250.6))
  expect_equal(processing$high$source_sha256, run$sha256)
  expect_equal(processing$high$source_name, "numpress.mzML")
  expect_equal(processing$high$stream_id, NA_character_)
})

test_that("traces keep the assumptions made while reading", {
  skip_without_mzr()
  path <- system.file("extdata", "numpress.mzML", package = "measure.ms")
  run <- measure_ms_open(
    path,
    polarity = "positive",
    spectrum_type = "centroid"
  )
  x <- measure_ms_extract(run, "positive", 1, scans = c(1, 2, 6))
  parser <- attr(x, "processing")$tic$parser

  expect_s3_class(parser, "measure_parser_declaration")
  expect_equal(parser$parser_name, "measure_ms_extract")
  expect_equal(parser$source_digests$source_sha256, run$sha256)
  collected <- measure::measure_parser(collect(run, scans = c(1, 2, 6)))
  expect_setequal(
    setdiff(collected$assumptions, parser$assumptions),
    "Sample, injection, channel, stream and source IDs supplied by caller"
  )
  expect_match(parser$assumptions, "Numpress", all = FALSE)
  expect_match(parser$assumptions, "Polarity supplied by caller", all = FALSE)
  expect_match(parser$assumptions, "mzR", all = FALSE)
})

test_that("a page never holds more points than asked, unless one scan does", {
  expect_equal(.assign_pages(c(2, 0, 2, 5, 1, 1), 3), c(1, 1, 2, 3, 4, 4))
  expect_equal(.assign_pages(c(0, 0, 4), 3), c(1, 1, 1))
  expect_equal(.assign_pages(numeric(), 3), integer())
})

test_that("requests core would refuse fail before any spectrum is read", {
  skip_without_mzr()
  local_mocked_bindings(.read_spectra = function(...) {
    stop("spectra were read")
  })
  run <- example_run("numpress.mzML")
  untimed <- measure_ms_open(test_path("fixtures", "untimed.mzML"))

  expect_error(measure_ms_extract(run, "positive", 1), "supply the values")
  expect_error(
    measure_ms_extract(run, "positive", 1, scans = 1:5),
    "centroid spectrum type"
  )
  expect_error(measure_ms_extract(run, "positive", 3), "No scans match")
  expect_error(measure_ms_extract(run, "both", 1), "polarity")
  expect_error(
    measure_ms_extract(untimed, "positive", 1, scans = centroid_scans),
    "retention time"
  )
})

test_that("extract explains a bad window or page size", {
  skip_without_mzr()
  run <- example_run("numpress.mzML")
  extract <- function(...) measure_ms_extract(run, "positive", 2, ...)

  expect_error(extract(c(100, 101)), "named list")
  expect_error(extract(list(c(100, 101))), "named list")
  repeated <- stats::setNames(list(NULL, NULL), c("a", "a"))
  expect_error(extract(repeated), "own name")
  expect_error(extract(list(good = NULL, bad = c(2, 1))), "bad")
  expect_error(extract(list(bad = c(NA, 1))), "bad")
  expect_error(extract(page_points = 0), "page_points")
  expect_error(extract(page_points = NA), "page_points")
  expect_error(extract(scans = 99), "scan_index")
})
