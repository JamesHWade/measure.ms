values <- function(x, column) {
  lapply(x$scans$.measures, `[[`, column)
}

test_that("collected scans are identical to the core reader", {
  skip_without_mzr()
  skip_if_not_installed("xml2")
  path <- test_path("fixtures", "zlib.mzML")
  core <- measure::measure_read_mzml(
    path,
    "mix",
    "inj-1",
    "ms",
    "ms",
    "file-1"
  )
  x <- collect(measure_ms_open(path))

  expect_equal(x$scans, core$scans, tolerance = 0)
  expect_equal(x$streams, core$streams)
  expect_equal(x$record, core$record)

  # mzR reports neither the activation method nor a second precursor.
  mine <- measure::measure_get_ms_metadata(x)$precursors
  theirs <- measure::measure_get_ms_metadata(core)$precursors
  reported <- setdiff(names(theirs), "activation_method")
  expect_equal(mine[reported], theirs[1:2, reported])
  expect_equal(
    grepv(
      "Activation|after the first",
      measure::measure_parser(x)$omitted_fields
    ),
    c(
      "Activation method, which mzR does not report",
      "Precursors after the first in a spectrum: 1"
    )
  )
})

test_that("selected ions that mzR leaves out are declared", {
  skip_without_mzr()
  original <- test_path("fixtures", "zlib.mzML")
  another <- paste0(
    "<selectedIon><cvParam cvRef=\"MS\" accession=\"MS:1000744\" ",
    "name=\"selected ion m/z\" value=\"260.5\"/></selectedIon>"
  )
  # The end of the only precursor of scan 3, and an ion of the second precursor
  # of scan 7, which is left out as a whole.
  first <- paste0(
    "</selectedIonList><activation><cvParam cvRef=\"MS\" ",
    "accession=\"MS:1000422\" ",
    "name=\"beam-type collision-induced dissociation\" value=\"\"/>",
    "<cvParam cvRef=\"MS\" accession=\"MS:1000045\" name=\"collision energy\" ",
    "value=\"25\" unitCvRef=\"UO\" unitAccession=\"UO:0000266\" ",
    "unitName=\"electronvolt\"/></activation></precursor></precursorList>"
  )
  later <- paste0(
    "<selectedIon><cvParam cvRef=\"MS\" accession=\"MS:1000744\" ",
    "name=\"selected ion m/z\" value=\"100.01\""
  )
  path <- rewrite_file(
    original,
    old = c(first, later),
    new = c(paste0(another, first), paste0(another, later))
  )
  run <- measure_ms_open(path)
  ions <- function(...) {
    grepv(
      "ions after",
      measure::measure_parser(collect(run, ...))$omitted_fields
    )
  }
  expect_equal(ions(), "Selected ions after the first of a precursor: 1")
  expect_length(ions(scans = 1:2), 0L)
  plain <- measure::measure_parser(collect(measure_ms_open(original)))
  expect_length(grepv("ions after", plain$omitted_fields), 0L)
})

test_that("Numpress spectra match the written values within its precision", {
  skip_without_mzr()
  x <- collect(example_run("numpress.mzML"))

  expect_equal(lengths(values(x, "location")), lengths(written_mz))
  mz_error <- unlist(values(x, "location")) - unlist(written_mz)
  intensity_ratio <- unlist(values(x, "value")) / unlist(written_intensity)
  # Linear prediction rounds m/z on a fixed grid. Short logged floats keep
  # relative intensity error below 2e-4.
  expect_lt(max(abs(mz_error)), 1e-6)
  expect_lt(max(abs(intensity_ratio - 1)), 2e-4)
  expect_match(
    measure::measure_parser(x)$assumptions,
    "Numpress",
    all = FALSE
  )
})

test_that("mzXML spectra keep the 32-bit values in the file", {
  skip_without_mzr()
  x <- collect(example_run("scans.mzXML"))
  as_float <- function(v) {
    readBin(writeBin(v, raw(), size = 4), "double", length(v), size = 4)
  }

  expect_equal(
    values(x, "location"),
    lapply(written_mz[-7], as_float),
    tolerance = 0
  )
  expect_equal(values(x, "value"), written_intensity[-7], tolerance = 0)
})

test_that("a subset keeps scan order and positions from the whole file", {
  skip_without_mzr()
  run <- example_run("numpress.mzML")
  all_scans <- collect(run)
  x <- collect(run, scans = c(8, 1, 2))

  expect_equal(x$scans$scan_index, c(1, 2, 8))
  expect_equal(x$scans, all_scans$scans[c(1, 2, 8), ])
  expect_equal(x$scans$.source_rows[[3]], 13:14)
  expect_match(
    measure::measure_parser(x)$omitted_fields,
    "Scans not selected: 5",
    all = FALSE
  )
})

test_that("a run can be saved and read back as a native bundle", {
  skip_without_mzr()
  x <- collect(example_run("numpress.mzML"))
  path <- withr::local_tempfile()
  measure::write_measure_acquisition(x, path)

  expect_equal(measure::read_measure_acquisition(path), x)
})

test_that("collect checks the selection before reading spectra", {
  skip_without_mzr()
  run <- example_run("numpress.mzML")
  local_mocked_bindings(.read_spectra = function(...) {
    stop("spectra were read")
  })

  expect_error(collect(run, max_points = 13), "14 points")
  expect_error(collect(run, scans = 1:3, max_points = 4), "5 points")
  expect_error(collect(run, scans = 99), "scan_index")
  expect_error(collect(run, scans = c(1, 1)), "repeat")
  expect_error(collect(run, scans = "scan=1"), "scan_index")
  expect_error(collect(run, max_points = NA_real_), "one number")
  expect_error(collect(list()), "measure_ms_open")
})

test_that("collect stops when the file changed after it was opened", {
  skip_without_mzr()
  path <- withr::local_tempfile(fileext = ".mzML")
  file.copy(test_path("fixtures", "zlib.mzML"), path)
  run <- measure_ms_open(path)
  cat("<!-- edited -->", file = path, append = TRUE)
  expect_error(collect(run), "changed since")

  unlink(path)
  expect_error(collect(run), "Cannot find")
})

test_that("collect stops when a spectrum has the wrong number of points", {
  skip_without_mzr()
  run <- example_run("numpress.mzML")
  run$scans$point_count[[3]] <- 5L

  expect_error(collect(run), "scan=3.*number of points")
})
