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
