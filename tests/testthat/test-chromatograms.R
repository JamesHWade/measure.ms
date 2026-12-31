load_chromatograms <- function(run, ...) {
  measure_ms_chromatograms(
    run,
    sample_id = "standard",
    injection_id = "inj-1",
    source_id = "file-1",
    ...
  )
}

# Write a copy of the SRM example with some of its text replaced.
edited_srm <- function(from, to, env = parent.frame()) {
  path <- system.file("extdata", "srm.mzML", package = "measure.ms")
  text <- paste(readLines(path), collapse = "\n")
  stopifnot(grepl(from, text, fixed = TRUE))
  withr::local_tempfile(
    lines = sub(from, to, text, fixed = TRUE),
    fileext = ".mzML",
    .local_envir = env
  )
}

test_that("the chromatogram table describes each transition", {
  skip_without_mzr()
  x <- example_run("srm.mzML")$chromatograms

  expect_equal(x$chromatogram_index, 1:3)
  expect_equal(
    x$type,
    c(
      "total ion current chromatogram",
      rep("selected reaction monitoring chromatogram", 2)
    )
  )
  expect_equal(x$polarity, c(NA, "positive", "positive"))
  expect_equal(x$precursor_mz, c(NA, 195.1, 195.1), tolerance = 0)
  expect_equal(x$product_mz, c(NA, 138.1, 110.1), tolerance = 0)
  expect_equal(x$collision_energy, c(NA, 20, 25))
  expect_equal(x$collision_energy_unit, c(NA, "eV", "eV"))
  expect_equal(x$time_unit, rep("min", 3))
  expect_equal(x$intensity_unit, rep("counts", 3))
  expect_equal(x$point_count, c(3, 3, 2))
})

test_that("a run without chromatograms has an empty table and says so", {
  skip_without_mzr()
  run <- example_run("scans.mzXML")

  expect_equal(nrow(run$chromatograms), 0)
  expect_named(run$chromatograms, names(example_run("srm.mzML")$chromatograms))
  expect_error(load_chromatograms(run), "no stored chromatograms")
})

test_that("chromatograms load as curves with the times and units in the file", {
  skip_without_mzr()
  x <- load_chromatograms(example_run("srm.mzML"))

  expect_true(measure::is_measure_record(x))
  expect_equal(
    x$curves$curve_id,
    c("TIC", "SRM caffeine 195.1 to 138.1", "SRM caffeine 195.1 to 110.1")
  )
  expect_equal(
    x$channels$channel_name[2:3],
    c("m/z 195.1 to 138.1", "m/z 195.1 to 110.1")
  )
  expect_equal(x$curves$axis_unit, rep("min", 3))
  expect_identical(
    lapply(x$curves$.measures, `[[`, "location"),
    list(c(0.1, 0.2, 0.3), c(0.1, 0.2, 0.3), c(0.15, 0.25))
  )
  expect_identical(
    lapply(x$curves$.measures, `[[`, "value"),
    list(c(11, 220, 33), c(10, 200, 30), c(1, 20))
  )

  seconds <- load_chromatograms(
    measure_ms_open(test_path("fixtures", "srm-seconds.mzML"))
  )
  expect_equal(seconds$curves$axis_unit, rep("s", 3))
  expect_identical(seconds$curves$.measures[[3]]$location, c(9, 15))
})

test_that("a selection is loaded and the rest is declared", {
  skip_without_mzr()
  run <- measure_ms_open(test_path("fixtures", "zlib.mzML"))
  x <- load_chromatograms(run, chromatograms = c(3, 2))

  expect_equal(x$curves$curve_id, run$chromatograms$chromatogram_id[2:3])
  expect_equal(x$sources$source_sha256, run$sha256)
  expect_contains(
    measure::measure_parser(x)$omitted_fields,
    c("Chromatograms not selected: 1", "Spectra: 8")
  )
})

test_that("each chromatogram keeps its own time unit", {
  skip_without_mzr()
  path <- edited_srm(
    'unitAccession="UO:0000031" unitName="minute"',
    'unitAccession="UO:0000010" unitName="second"'
  )
  x <- load_chromatograms(measure_ms_open(path))

  expect_equal(x$curves$axis_unit, c("s", "min", "min"))
})

test_that("parameter groups can declare the type, units and energy", {
  skip_without_mzr()
  original <- system.file("extdata", "srm.mzML", package = "measure.ms")
  text <- readChar(original, file.size(original), useBytes = TRUE)
  term <- function(name) {
    found <- gregexpr(sprintf("<cvParam[^>]*name=\"%s\"[^>]*>", name), text)
    c(regmatches(text, found)[[1L]])
  }
  # The first time array refers to a group in seconds and the others to one in
  # minutes, as written in the original.
  minutes <- term("time array")[[1L]]
  seconds <- gsub("minute", "second", sub("0000031", "0000010", minutes))
  type <- term("total ion current chromatogram")
  intensity <- term("intensity array")[[1L]]
  energy <- term("collision energy")[[1L]]
  group <- function(id, ...) {
    sprintf(
      "<referenceableParamGroup id=\"%s\">%s</referenceableParamGroup>",
      id,
      paste0(...)
    )
  }
  refer <- function(text, term, id) {
    sub(
      term,
      sprintf("<referenceableParamGroupRef ref=\"%s\"/>", id),
      text,
      fixed = TRUE
    )
  }
  text <- refer(text, type, "tic")
  text <- refer(text, minutes, "seconds")
  text <- refer(refer(text, minutes, "minutes"), minutes, "minutes")
  text <- refer(text, intensity, "counts")
  text <- refer(text, energy, "energy")
  text <- sub(
    "<softwareList",
    paste0(
      "<referenceableParamGroupList count=\"5\">",
      group("tic", type),
      group("seconds", seconds),
      group("minutes", minutes),
      group("counts", intensity),
      group("energy", energy),
      "</referenceableParamGroupList><softwareList"
    ),
    text,
    fixed = TRUE
  )
  path <- withr::local_tempfile(fileext = ".mzML")
  writeChar(text, path, eos = NULL, useBytes = TRUE)

  grouped <- measure_ms_open(path)
  plain <- measure_ms_open(original)
  expect_equal(grouped$chromatograms$time_unit, c("s", "min", "min"))
  expect_equal(
    plain$chromatograms$collision_energy,
    c(NA, 20, 25),
    tolerance = 0
  )
  same <- setdiff(names(plain$chromatograms), "time_unit")
  expect_equal(grouped$chromatograms[same], plain$chromatograms[same])
  x <- load_chromatograms(grouped)
  expect_equal(x$curves$axis_unit, c("s", "min", "min"))
  expect_equal(x$curves$.measures, load_chromatograms(plain)$curves$.measures)
})

test_that("a chromatogram without a time unit is refused by name", {
  skip_without_mzr()
  path <- edited_srm(
    ' unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"',
    ""
  )
  run <- measure_ms_open(path)

  expect_equal(run$chromatograms$time_unit, c(NA, "min", "min"))
  expect_error(load_chromatograms(run), '"TIC" does not state a time unit')
  expect_equal(nrow(load_chromatograms(run, chromatograms = 2:3)$curves), 2)
})

test_that("damaged chromatograms are refused", {
  skip_without_mzr()
  run <- example_run("srm.mzML")
  run$chromatograms$point_count[[1]] <- 4L
  expect_error(load_chromatograms(run), "TIC.*number of points")

  chosen <- data.frame(chromatogram_id = "a", point_count = 2L)
  curve <- function(time) list(data.frame(time = time, intensity = 1))
  expect_error(.check_curves(curve(c(2, 1)), chosen), "do not increase")
  expect_error(.check_curves(curve(c(1, 1)), chosen), "do not increase")
  expect_error(.check_curves(curve(c(1, NA)), chosen), "do not increase")
  expect_no_error(.check_curves(curve(c(1, 2)), chosen))
})

test_that("the selection and point limit are checked first", {
  skip_without_mzr()
  run <- example_run("srm.mzML")

  expect_error(load_chromatograms(run, max_points = 7), "8 points")
  expect_error(load_chromatograms(run, chromatograms = 4), "chromatogram_index")
  expect_error(load_chromatograms(run, chromatograms = c(1, 1)), "repeat")
})

test_that("a file may quote its attributes either way", {
  skip_without_mzr()
  original <- test_path("fixtures", "zlib.mzML")
  text <- readChar(original, file.size(original), useBytes = TRUE)
  path <- withr::local_tempfile(fileext = ".mzML")
  writeChar(chartr("\"", "'", text), path, eos = NULL, useBytes = TRUE)

  double <- measure_ms_open(original)
  single <- measure_ms_open(path)
  expect_false(anyNA(double$chromatograms$type))
  expect_equal(single$chromatograms, double$chromatograms)
  expect_equal(single$scans, double$scans)
})
