# Read ANDI-MS (ASTM E2077) files through ncdf4 --------------------------------
#
# mzR can open these files too, but it loads the whole file at once and returns
# points from a neighboring scan when a scan is empty. ncdf4 reads one slice of
# an array at a time. The rules below follow measure::measure_read_andi_ms().

.with_ncdf4 <- function(path, code) {
  file <- rlang::try_fetch(
    ncdf4::nc_open(path, readunlim = FALSE, suppress_dimvals = TRUE),
    error = function(cnd) {
      cli::cli_abort(
        "{.file {basename(path)}} could not be opened as a NetCDF file.",
        parent = cnd,
        call = NULL
      )
    }
  )
  on.exit(ncdf4::nc_close(file))
  code(file)
}

.no_declarations <- function(n) {
  list(
    n_scans = n,
    n_chromatograms = 0L,
    n_instruments = 1L,
    n_precursors = integer(n),
    has_collision_energy = logical(n),
    has_representation = rep(TRUE, n),
    has_time = rep(TRUE, n),
    numpress = FALSE
  )
}

.open_andi <- function(path, call) {
  .with_ncdf4(path, function(file) {
    needed <- c(
      "scan_acquisition_time",
      "scan_index",
      "point_count",
      "mass_values",
      "intensity_values"
    )
    absent <- setdiff(needed, names(file$var))
    if (length(absent) > 0L) {
      cli::cli_abort(
        c(
          "{.file {basename(path)}} is not an ANDI-MS file.",
          x = "It has no variable called {.val {absent}}."
        ),
        call = call
      )
    }
    scans <- .andi_scans(file, call)
    context <- .andi_context(file)
    n <- nrow(scans$table)
    scans$table$polarity <- rep(context$polarity, n)
    scans$table$ms_level <- rep(context$ms_level, n)
    scans$table$spectrum_type <- rep(context$spectrum_type, n)
    none <- .mzr_scans(NULL, .no_declarations(0L))
    list(
      backend = paste("ncdf4", utils::packageVersion("ncdf4")),
      scans = scans$table[names(none)],
      source_scan_id = scans$source_scan_id,
      first_point = scans$first_point,
      precursors = .mzr_precursors(NULL, .no_declarations(0L)),
      chromatograms = .mzr_chromatograms(NULL, list()),
      instrument = context$instrument,
      units = context$units,
      declared = .no_declarations(n)
    )
  })
}

.andi_scans <- function(file, call) {
  time <- as.double(.andi_values(file, "scan_acquisition_time", call = call))
  start <- .andi_whole(file, "scan_index", call)
  count <- .andi_whole(file, "point_count", call)
  n <- length(time)
  if (n == 0L || length(start) != n || length(count) != n) {
    cli::cli_abort(
      "The scan times, positions and point counts must have the same length, and at least one scan.",
      call = call
    )
  }
  if (!all(is.finite(time)) || any(time < 0)) {
    cli::cli_abort("Every scan needs a time of zero or more.", call = call)
  }
  size <- vapply(
    c("mass_values", "intensity_values"),
    function(name) prod(file$var[[name]]$varsize),
    double(1)
  )
  if (size[[1L]] != size[[2L]] || any(start + count > size[[1L]])) {
    cli::cli_abort(
      "The scans point outside the stored m/z and intensity arrays.",
      call = call
    )
  }

  # Files that were cut down without updating point_count do this. Reading them
  # would give the same points to two scans.
  filled <- which(count > 0)
  filled <- filled[order(start[filled])]
  if (any(start[filled][-1L] < (start + count)[filled][-length(filled)])) {
    cli::cli_abort(
      c(
        "Some scans share the same stored points.",
        i = "The file's point counts and scan positions disagree."
      ),
      call = call
    )
  }

  number <- if ("actual_scan_number" %in% names(file$var)) {
    .andi_whole(file, "actual_scan_number", call, negative = TRUE)
  }
  if (!is.null(number) && length(number) != n) {
    cli::cli_abort(
      "There must be one actual scan number for each scan.",
      call = call
    )
  }
  source_id <- if (is.null(number)) {
    rep(NA_character_, n)
  } else {
    paste0("scan=", number)
  }
  list(
    table = tibble::tibble(
      scan_index = seq_len(n),
      scan_id = if (is.null(number) || anyDuplicated(number)) {
        paste0("scan=", seq_len(n))
      } else {
        source_id
      },
      retention_time = time,
      point_count = as.integer(count)
    ),
    source_scan_id = source_id,
    first_point = start
  )
}

.andi_context <- function(file) {
  text <- function(name, variable = 0) {
    value <- ncdf4::ncatt_get(file, variable, name)
    if (!value$hasatt || !rlang::is_string(value$value)) {
      return(NA_character_)
    }
    value <- trimws(value$value)
    if (nzchar(value)) value else NA_character_
  }
  # Return NA for a term that is absent or not in the standard's list.
  term <- function(name, meanings) {
    unname(meanings[tolower(text(name))])
  }
  ionization <- text("test_ionization_mode")
  mode <- term(
    "test_ionization_mode",
    c(
      "electron impact" = "ei",
      "electron ionization" = "ei",
      "chemical ionization" = "ci",
      "electrospray ionization" = "esi",
      "atmospheric pressure chemical ionization" = "apci",
      "fast atom bombardment" = "fab",
      "matrix-assisted laser desorption ionization" = "maldi"
    )
  )
  model <- text("instrument_model")
  mz_unit <- text("units", "mass_values")
  list(
    polarity = term(
      "test_ionization_polarity",
      c("positive polarity" = "positive", "negative polarity" = "negative")
    ),
    ms_level = term("test_scan_function", c("mass scan" = 1L)),
    spectrum_type = term(
      "experiment_type",
      c(
        "centroided mass spectrum" = "centroid",
        "continuum mass spectrum" = "profile"
      )
    ),
    instrument = list(
      ionization_mode = if (is.na(mode)) ionization else mode,
      instrument_model = if (is.na(model)) text("instrument_name") else model
    ),
    units = list(
      mz = if (is.na(mz_unit) || tolower(mz_unit) == "m/z") "m/z" else mz_unit,
      intensity = text("units", "intensity_values")
    )
  )
}

.andi_whole <- function(file, name, call, negative = FALSE) {
  x <- as.double(.andi_values(file, name, call = call))
  if (!all(is.finite(x)) || any(x != floor(x)) || (!negative && any(x < 0))) {
    cli::cli_abort(
      "The variable {.val {name}} must hold whole numbers{if (!negative) ' of zero or more'}.",
      call = call
    )
  }
  x
}

# Read part of a one-dimensional variable. Missing values are found in the
# stored numbers and only then is any scale or offset applied, as the NetCDF
# conventions require.
.andi_values <- function(
  file,
  name,
  start = 1,
  count = -1,
  call = rlang::caller_env()
) {
  variable <- file$var[[name]]
  # The last two are written as a product because R does not read
  # 9.969209968386869e+36 exactly on every platform.
  default_fill <- c(
    short = -32767,
    int = -2147483647,
    float = 15 * 2^119,
    double = 15 * 2^119
  )
  if (variable$ndims != 1L || !variable$prec %in% names(default_fill)) {
    cli::cli_abort(
      "The variable {.val {name}} must be one list of short, int, float or double numbers.",
      call = call
    )
  }
  if (variable$varsize == 0) {
    return(double())
  }
  # R reads the lowest 32-bit integer as NA.
  exact <- function(x) {
    lowest <- if (is.integer(x)) is.na(x) else FALSE
    x <- as.double(x)
    x[lowest] <- -2147483648
    x
  }
  attribute <- function(key) {
    value <- ncdf4::ncatt_get(file, name, key)
    if (!value$hasatt) {
      return(NULL)
    }
    several <- key == "missing_value"
    if (!is.numeric(value$value) || (length(value$value) != 1L && !several)) {
      cli::cli_abort(
        "The variable {.val {name}} has an invalid {.field {key}}.",
        call = call
      )
    }
    exact(value$value)
  }

  x <- exact(as.vector(ncdf4::ncvar_get(
    file,
    name,
    start = start,
    count = count,
    raw_datavals = TRUE
  )))
  sentinels <- c(
    attribute("_FillValue") %||% default_fill[[variable$prec]],
    attribute("missing_value")
  )
  if (variable$prec == "float") {
    narrow <- writeBin(sentinels, raw(), size = 4L)
    sentinels <- c(
      sentinels,
      readBin(narrow, "double", n = length(sentinels), size = 4L)
    )
  }
  x[x %in% sentinels] <- NA_real_
  scale <- attribute("scale_factor")
  offset <- attribute("add_offset")
  if (!is.null(scale)) {
    x <- x * scale
  }
  if (!is.null(offset)) {
    x <- x + offset
  }
  x
}

# Read neighboring scans together, since each request to the file is slow.
.andi_spectra <- function(file, run, rows, call) {
  first <- run$first_point[rows]
  count <- run$scans$point_count[rows]
  slab <- cumsum(c(TRUE, first[-1L] != (first + count)[-length(rows)]))
  out <- lapply(split(seq_along(rows), slab), function(i) {
    read <- function(name) {
      .andi_values(file, name, first[[i[[1L]]]] + 1, sum(count[i]), call)
    }
    points <- cbind(read("mass_values"), read("intensity_values"))
    before <- cumsum(count[i]) - count[i]
    lapply(seq_along(i), function(j) {
      points[before[[j]] + seq_len(count[[i[[j]]]]), , drop = FALSE]
    })
  })
  out <- unlist(out, recursive = FALSE, use.names = FALSE)
  unknown <- which(vapply(out, function(x) anyNA(x[, 1L]), NA))
  if (length(unknown) > 0L) {
    id <- run$scans$scan_id[rows[unknown[[1L]]]]
    cli::cli_abort("Spectrum {.val {id}} has a missing m/z value.", call = call)
  }
  out
}
