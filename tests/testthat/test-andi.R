# Write a small ANDI-MS file. Core reads the classic form in base R, so it is
# an independent check on what ncdf4 returns for either form.
write_andi <- function(
  v4,
  time = c(1.5, 2.5, 3.5, 4.5),
  first = c(0, 3, 3, 5),
  count = c(3, 0, 2, 1),
  mz = c(50.5, 60.25, 70, 55, 91.5, 128),
  intensity = c(10, 20, 30, 5, 500, 7),
  scan_number = c(11, 12, 13, 14),
  intensity_type = "float",
  intensity_fill = NULL,
  intensity_attributes = list(units = "Counts"),
  attributes = list(
    test_ionization_polarity = "Positive Polarity",
    test_scan_function = "Mass Scan",
    test_ionization_mode = "Electron Impact",
    experiment_type = "Centroided Mass Spectrum",
    instrument_name = "Example GC-MS"
  ),
  drop = character(),
  env = parent.frame()
) {
  dimension <- function(name, n) {
    ncdf4::ncdim_def(name, "", seq_len(n), create_dimvar = FALSE)
  }
  scan <- dimension("scan_number", length(time))
  point <- dimension("point_number", length(mz))
  variable <- function(name, along, type, fill = NULL) {
    ncdf4::ncvar_def(name, "", along, missval = fill, prec = type)
  }
  variables <- list(
    scan_acquisition_time = variable("scan_acquisition_time", scan, "double"),
    scan_index = variable("scan_index", scan, "integer"),
    point_count = variable("point_count", scan, "integer"),
    actual_scan_number = variable("actual_scan_number", scan, "integer"),
    mass_values = variable("mass_values", point, "float"),
    intensity_values = variable(
      "intensity_values",
      point,
      intensity_type,
      intensity_fill
    )
  )
  values <- list(
    scan_acquisition_time = time,
    scan_index = first,
    point_count = count,
    actual_scan_number = scan_number,
    mass_values = mz,
    intensity_values = intensity
  )
  kept <- setdiff(names(variables), drop)
  path <- withr::local_tempfile(fileext = ".cdf", .local_envir = env)
  file <- ncdf4::nc_create(path, unname(variables[kept]), force_v4 = v4)
  for (name in names(attributes)) {
    ncdf4::ncatt_put(file, 0, name, attributes[[name]])
  }
  for (name in names(intensity_attributes)) {
    type <- if (name == "missing_value") intensity_type else NA
    ncdf4::ncatt_put(
      file,
      "intensity_values",
      name,
      intensity_attributes[[name]],
      prec = type
    )
  }
  for (name in kept) {
    ncdf4::ncvar_put(file, name, values[[name]])
  }
  ncdf4::nc_close(file)
  path
}

core_read <- function(path) {
  measure::measure_read_andi_ms(path, "mix", "inj-1", "ms", "ms", "file-1")
}

expect_same_run <- function(x, core) {
  expect_equal(x$scans, core$scans, tolerance = 0)
  expect_identical(x$streams, core$streams)
  expect_identical(
    measure::measure_get_ms_metadata(x),
    measure::measure_get_ms_metadata(core)
  )
}

test_that("both NetCDF forms match the core reader", {
  skip_without("ncdf4")
  classic <- write_andi(v4 = FALSE)
  v4 <- write_andi(v4 = TRUE)
  core <- core_read(classic)

  expect_equal(measure_ms_open(classic)$format, "ANDI-MS NetCDF-3")
  expect_equal(measure_ms_open(v4)$format, "ANDI-MS NetCDF-4")
  expect_equal(core$scans$.measures[[3]]$value, c(5, 500), tolerance = 0)
  expect_same_run(collect(measure_ms_open(classic)), core)
  expect_same_run(collect(measure_ms_open(v4)), core)
})

test_that("measure's GC-MS example matches the core reader", {
  skip_without("ncdf4")
  path <- system.file("extdata", "gcms-ei.cdf", package = "measure")
  run <- measure_ms_open(path)

  expect_same_run(collect(run), core_read(path))
  expect_equal(nrow(run$precursors), 0)
  expect_equal(nrow(run$chromatograms), 0)
})

test_that("missing values are found before scaling", {
  skip_without("ncdf4")
  cases <- list(
    list(intensity_attributes = list(scale_factor = 0.5, add_offset = 10)),
    list(intensity_fill = 20),
    list(
      intensity_type = "short",
      intensity_attributes = list(missing_value = 5, scale_factor = 2)
    ),
    list(intensity_type = "integer", intensity = c(1, 2, -2147483647, 4, 5, 6)),
    list(intensity_type = "short", intensity = c(1, 2, -32767, 4, 5, 6)),
    list(
      intensity_type = "short",
      intensity_attributes = list(missing_value = c(5, 30))
    )
  )
  for (case in cases) {
    core <- core_read(do.call(write_andi, c(case, v4 = FALSE)))
    x <- collect(measure_ms_open(do.call(write_andi, c(case, v4 = TRUE))))
    expect_same_run(x, core)
  }
  # The last case marks the third and fourth values as missing.
  expect_equal(x$scans$.measures[[1]]$value, c(10, 20, NA), tolerance = 0)
  expect_equal(x$scans$.measures[[3]]$value, c(NA, 500), tolerance = 0)
})

test_that("the default fill value of a double is missing", {
  skip_without("ncdf4")
  for (v4 in c(FALSE, TRUE)) {
    path <- write_andi(
      v4,
      intensity_type = "double",
      intensity = c(0.1, 0.2, 15 * 2^119, 1, 2, 3)
    )
    x <- collect(measure_ms_open(path))
    expect_identical(x$scans$.measures[[1]]$value, c(0.1, 0.2, NA))
  }
})

test_that("undeclared settings and scan numbers stay unknown", {
  skip_without("ncdf4")
  bare <- list(attributes = list(), drop = "actual_scan_number")
  core <- core_read(do.call(write_andi, c(bare, v4 = FALSE)))
  x <- collect(measure_ms_open(do.call(write_andi, c(bare, v4 = TRUE))))

  expect_same_run(x, core)
  expect_true(all(is.na(x$scans$source_scan_id)))
  expect_true(all(is.na(x$scans$polarity)))
  expect_contains(
    measure::measure_parser(x)$omitted_fields,
    "Scan numbers, which the file does not give"
  )

  repeated <- list(scan_number = c(1, 1, 2, 3))
  expect_same_run(
    collect(measure_ms_open(do.call(write_andi, c(repeated, v4 = TRUE)))),
    core_read(do.call(write_andi, c(repeated, v4 = FALSE)))
  )
})

test_that("scans can be read in any grouping", {
  skip_without("ncdf4")
  path <- write_andi(v4 = TRUE)
  run <- measure_ms_open(path)
  loaded <- collect(run)

  expect_identical(
    collect(run, scans = c(1, 4))$scans,
    loaded$scans[c(1, 4), ]
  )
  core <- measure::measure_ms_trace(loaded, "ms", "positive", 1L, c(90, 92))
  for (page_points in c(1, 4, 100)) {
    x <- measure_ms_extract(
      run,
      "positive",
      1,
      list(benzyl = c(90, 92)),
      page_points = page_points
    )
    expect_identical(x$value, core$value)
    expect_identical(x$.point_indices, core$.point_indices)
  }
})

test_that("scans stored out of order, with unused points, read correctly", {
  skip_without("ncdf4")
  odd <- list(first = c(4, 0, 0, 2), count = c(2, 1, 0, 2))
  expect_same_run(
    collect(measure_ms_open(do.call(write_andi, c(odd, v4 = TRUE)))),
    core_read(do.call(write_andi, c(odd, v4 = FALSE)))
  )
})

test_that("damaged and unrelated NetCDF files are refused", {
  skip_without("ncdf4")
  open_bad <- function(...) measure_ms_open(write_andi(v4 = TRUE, ...))

  expect_error(open_bad(drop = "mass_values"), "not an ANDI-MS file")
  expect_error(open_bad(count = c(3, 0, 2, 9)), "outside the stored")
  expect_error(open_bad(count = c(4, 0, 2, 1)), "share the same")
  expect_error(open_bad(count = c(3, -1, 2, 1)), "zero or more")
  expect_error(open_bad(time = c(1, 2, -1, 4)), "zero or more")
  unknown_mz <- write_andi(v4 = TRUE, mz = c(50, 60, 15 * 2^119, 55, 91, 128))
  expect_error(collect(measure_ms_open(unknown_mz)), "missing m/z")

  text <- withr::local_tempfile(fileext = ".cdf")
  writeBin(c(as.raw(c(0x89, 0x48, 0x44, 0x46)), raw(64)), text)
  expect_error(
    suppressMessages(measure_ms_open(text)),
    "could not be opened as a NetCDF"
  )
})
