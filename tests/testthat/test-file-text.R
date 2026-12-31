test_that("declarations do not depend on where blocks split the file", {
  path <- test_path("fixtures", "zlib.mzML")
  patterns <- c("<spectrum", "MS:1000016", "MS:1000045")
  whole <- .find_in_file(path, patterns, elements = "MS:1000045")

  expect_equal(nrow(whole[["MS:1000016"]]), 8)
  for (size in c(61, 500, 4096)) {
    expect_equal(
      .find_in_file(path, patterns, elements = "MS:1000045", block_size = size),
      whole
    )
  }
})

test_that("declarations inside comments are ignored", {
  skip_without_mzr()
  original <- test_path("fixtures", "zlib.mzML")
  # mzR can't open a file with a complete tag in a comment.
  comment <- "<!-- was <spectrum index=\"99\" MS:1000016 -->"
  path <- rewrite_file(
    original,
    old = "<spectrum index=\"1\"",
    new = paste0(comment, "<!-- - -->", "<spectrum index=\"1\"")
  )

  expect_equal(measure_ms_open(path)$scans, measure_ms_open(original)$scans)
  for (size in c(61, 500, 4096)) {
    found <- .find_in_file(path, "<spectrum", block_size = size)
    expect_named(found, "<spectrum")
    expect_length(.is_start_tag(found[["<spectrum"]]), 8L)
  }
})

test_that("chromatogram precursors are not counted against spectra", {
  declared <- .read_mzml_declarations(test_path("fixtures", "zlib.mzML"))

  expect_equal(declared$n_precursors, c(0, 0, 1, 0, 0, 0, 2, 0))
  expect_equal(declared$n_chromatograms, 3)
})

test_that("attributes are read with either quote style", {
  expect_equal(
    .xml_attribute(
      c("<a unit=\"s\" x='1'>", "<a unit='min'>", "<a>", "<a unit=\" \">"),
      "unit"
    ),
    c("s", "min", NA, NA)
  )
})
