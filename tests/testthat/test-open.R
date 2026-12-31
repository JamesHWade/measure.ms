test_that("the scan table reports what the file declares", {
  skip_without_mzr()
  scans <- example_run("numpress.mzML")$scans

  expect_equal(scans$scan_id, paste0("scan=", c(1:3, 5:9)))
  expect_equal(scans$ms_level, c(1, 1, 2, 1, 1, 1, 2, 1))
  expect_equal(
    scans$polarity,
    c(rep("positive", 3), "negative", "positive", NA, rep("positive", 2))
  )
  expect_equal(
    scans$spectrum_type,
    c(rep("centroid", 4), "profile", NA, rep("centroid", 2))
  )
  # Written in minutes.
  expect_equal(
    scans$retention_time,
    c(30, 30.6, 31.2, 31.8, 32.4, 33, 33.6, 36)
  )
  expect_equal(scans$point_count, lengths(written_mz))
})

test_that("a scan without a start time is unknown instead of zero", {
  skip_without_mzr()
  run <- measure_ms_open(test_path("fixtures", "untimed.mzML"))

  expect_equal(which(is.na(run$scans$retention_time)), 8)
  expect_true(
    "Scans without a declared start time, left unknown: 1" %in%
      measure::measure_parser(collect(run))$assumptions
  )
})

test_that("an mzXML scan without a centroid flag has an unknown type", {
  skip_without_mzr()
  scans <- example_run("scans.mzXML")$scans

  expect_equal(
    scans$spectrum_type,
    c(rep("centroid", 4), "profile", NA, "centroid")
  )
  expect_equal(scans$retention_time, c(30, 30.6, 31.2, 31.8, 32.4, 33, 36))
})

test_that("an mzXML file can say that all its scans are centroided", {
  skip_without_mzr()
  original <- system.file("extdata", "scans.mzXML", package = "measure.ms")
  types <- function(tag, supplied = NULL) {
    path <- rewrite_file(original, "<dataProcessing>", tag)
    measure_ms_open(path, spectrum_type = supplied)$scans$spectrum_type
  }
  # The fifth scan says that it is a profile, and the sixth says nothing.
  shipped <- c(rep("centroid", 4), "profile", NA, "centroid")
  centroided <- replace(shipped, 6, "centroid")

  expect_equal(types("<dataProcessing centroided=\"1\">"), centroided)
  expect_equal(types("<dataProcessing centroided='true'>"), centroided)
  expect_equal(
    types("<dataProcessing centroided=\"1\">", "profile"),
    centroided
  )
  expect_equal(types("<dataProcessing centroided=\"0\">"), shipped)
  expect_equal(
    types("<!-- <dataProcessing centroided=\"1\" --><dataProcessing>"),
    shipped
  )
})

test_that("a scan can write true or false for its centroid flag", {
  expect_equal(
    .mzxml_spectrum_type(
      c(
        "<scan num=\"1\" centroided=\"true\">",
        "<scan num=\"2\" centroided=\"false\">",
        "<scan num=\"3\">"
      ),
      character()
    ),
    c("centroid", "profile", NA)
  )
})

test_that("a caller can supply what a scan leaves out, and it is recorded", {
  skip_without_mzr()
  path <- system.file("extdata", "numpress.mzML", package = "measure.ms")
  known <- example_run("numpress.mzML")$scans
  run <- measure_ms_open(path, polarity = "negative", spectrum_type = "profile")

  # Only scan 6 leaves them out.
  expect_equal(run$scans[-6, ], known[-6, ])
  expect_equal(run$scans$polarity[[6]], "negative")
  expect_equal(run$scans$spectrum_type[[6]], "profile")

  assumptions <- function(x) measure::measure_parser(x)$assumptions
  supplied <- c(
    "Polarity supplied by caller as 'negative' for scans that do not state it: 1",
    "Spectrum type supplied by caller as 'profile' for scans that do not state it: 1"
  )
  expect_contains(assumptions(collect(run)), supplied)
  expect_length(
    grep("supplied by caller as", assumptions(collect(run, scans = 1:5))),
    0
  )
  expect_length(
    grep(
      "supplied by caller as",
      assumptions(collect(example_run("numpress.mzML")))
    ),
    0
  )

  expect_error(measure_ms_open(path, polarity = "+"), "polarity.*positive")
  expect_error(measure_ms_open(path, spectrum_type = NA), "spectrum_type")
})

test_that("precursors keep the ion, window and energy of the first precursor", {
  skip_without_mzr()
  precursors <- example_run("numpress.mzML")$precursors

  expect_equal(precursors$scan_id, c("scan=3", "scan=8"))
  expect_equal(precursors$precursor_scan_id, c("scan=1", "scan=1"))
  expect_equal(precursors$selected_ion_mz, c(250.5, 250.5), tolerance = 0)
  expect_equal(precursors$selected_ion_charge, c(1, 1))
  expect_equal(precursors$isolation_lower_offset, c(0.5, 0.5), tolerance = 0)
  expect_equal(precursors$isolation_upper_offset, c(0.7, 0.7), tolerance = 0)
  expect_equal(precursors$collision_energy, c(25, 25), tolerance = 0)
  expect_equal(precursors$collision_energy_unit, c("eV", "eV"))
})

test_that("placeholder instrument details are unknown", {
  declared <- list(n_instruments = 1L)
  info <- list(
    model = "instrument model",
    ionisation = "Unknown",
    analyzer = "quadrupole"
  )
  expect_equal(
    .mzr_instrument(info, declared),
    list(
      ionization_mode = NA_character_,
      instrument_model = NA_character_,
      analyzer = "quadrupole"
    )
  )
  expect_true(all(is.na(.mzr_instrument(info, list(n_instruments = 2L)))))
})

test_that("a file with chromatograms only opens with no scans", {
  skip_without_mzr()
  run <- example_run("srm.mzML")

  expect_equal(nrow(run$scans), 0)
  expect_equal(nrow(run$chromatograms), 3)
  expect_error(collect(run), "measure_ms_chromatograms")
})

test_that("printing summarizes the run", {
  skip_without_mzr()
  run <- example_run("numpress.mzML")
  run$backend <- "mzR"

  expect_snapshot(run)
})

test_that("open rejects paths that are not mass spectrometry files", {
  expect_error(measure_ms_open("missing.mzML"), "local file")
  expect_error(measure_ms_open(tempdir()), "local file")
  expect_error(measure_ms_open("https://example.org/run.mzML"), "local file")
  expect_error(measure_ms_open(c("a", "b")), "one file path")

  text <- withr::local_tempfile(lines = "m/z,intensity", fileext = ".mzML")
  expect_error(measure_ms_open(text), "not an mzML, mzXML or NetCDF file")

  zipped <- withr::local_tempfile(fileext = ".mzML.gz")
  con <- gzfile(zipped, "w")
  writeLines("<mzML/>", con)
  close(con)
  expect_error(measure_ms_open(zipped), "gunzip")

  entity <- withr::local_tempfile(lines = "<!DOCTYPE x><mzML/>")
  expect_error(measure_ms_open(entity), "document type")
})

test_that("open explains how to install a missing backend", {
  local_mocked_bindings(.has_package = function(package) FALSE)

  expect_error(example_run("numpress.mzML"), "BiocManager::install")

  hdf5 <- withr::local_tempfile()
  writeBin(as.raw(c(0x89, 0x48, 0x44, 0x46, 1:8)), hdf5)
  expect_error(measure_ms_open(hdf5), "install.packages.*ncdf4")
})

test_that("open stops when mzR finds a different number of spectra", {
  skip_without_mzr()
  local_mocked_bindings(.read_mzml_declarations = function(path) {
    list(n_scans = 9L, n_chromatograms = 0L)
  })

  expect_error(example_run("numpress.mzML"), "contains 9 spectra.*found 8")
})

collision_energy <- paste0(
  "<cvParam cvRef=\"MS\" accession=\"MS:1000045\" name=\"collision energy\" ",
  "value=\"25\" unitCvRef=\"UO\" unitAccession=\"UO:0000266\" ",
  "unitName=\"electronvolt\"/>"
)

test_that("a parameter group can declare a start time or collision energy", {
  skip_without_mzr()
  original <- test_path("fixtures", "zlib.mzML")
  time <- paste0(
    "<cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" ",
    "value=\"30.6\" unitCvRef=\"UO\" unitAccession=\"UO:0000010\" ",
    "unitName=\"second\"/>"
  )
  only_precursor <- "</activation></precursor></precursorList>"
  path <- rewrite_file(
    original,
    old = c(time, paste0(collision_energy, only_precursor), "<softwareList"),
    new = c(
      "<referenceableParamGroupRef ref=\"time\"/>",
      paste0("<referenceableParamGroupRef ref='energy'/>", only_precursor),
      paste0(
        "<referenceableParamGroupList count=\"3\">",
        "<referenceableParamGroup id=\"unused\"/>",
        "<referenceableParamGroup id=\"time\">",
        time,
        "</referenceableParamGroup><referenceableParamGroup id=\"energy\">",
        collision_energy,
        "</referenceableParamGroup></referenceableParamGroupList><softwareList"
      )
    )
  )
  grouped <- measure_ms_open(path)
  plain <- measure_ms_open(original)

  expect_equal(grouped$scans, plain$scans)
  expect_equal(plain$precursors$collision_energy, c(25, 25))
  expect_equal(grouped$precursors, plain$precursors)
})

test_that("the energy of a later precursor is not given to the first", {
  skip_without_mzr()
  path <- rewrite_file(
    test_path("fixtures", "zlib.mzML"),
    old = c(
      "value=\"\"/></activation></precursor></precursorList>",
      paste0(collision_energy, "</activation></precursor><precursor>")
    ),
    new = c(
      paste0(
        "value=\"\"/>",
        sub("25", "40", collision_energy),
        "</activation></precursor></precursorList>"
      ),
      "</activation></precursor><precursor>"
    )
  )
  expect_equal(measure_ms_open(path)$precursors$collision_energy, c(25, NA))
})

test_that("spaces around an equals sign don't hide an attribute", {
  skip_without_mzr()
  original <- system.file("extdata", "scans.mzXML", package = "measure.ms")
  path <- rewrite_file(
    original,
    old = "retentionTime=\"PT30.6S\" polarity=\"+\" centroided=\"1\"",
    new = "retentionTime = \"PT30.6S\" polarity=\"+\" centroided\n=\"1\""
  )
  expect_equal(measure_ms_open(path)$scans, measure_ms_open(original)$scans)
})

test_that("only the time of a spectrum's first scan counts", {
  skip_without_mzr()
  original <- test_path("fixtures", "zlib.mzML")
  time <- paste0(
    "<scan><cvParam cvRef=\"MS\" accession=\"MS:1000016\" ",
    "name=\"scan start time\" value=\"30.6\" "
  )
  later <- measure_ms_open(
    rewrite_file(original, time, paste0("<scan></scan>", time))
  )
  first <- measure_ms_open(rewrite_file(
    original,
    "unitName=\"second\"/></scan></scanList><precursorList count=\"1\">",
    paste0(
      "unitName=\"second\"/></scan><scan></scan></scanList>",
      "<precursorList count=\"1\">"
    )
  ))
  plain <- measure_ms_open(original)
  expect_equal(which(is.na(later$scans$retention_time)), 2L)
  expect_equal(first$scans$retention_time, plain$scans$retention_time)
})
