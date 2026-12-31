# Read mzML and mzXML through mzR, with explicit unknown values -----------------

.with_mzr <- function(path, code) {
  file <- mzR::openMSfile(path, backend = "pwiz")
  on.exit(mzR::close(file))
  code(file)
}

.open_mzr <- function(path, format, call) {
  declared <- switch(
    format,
    mzML = .read_mzml_declarations(path),
    mzXML = .read_mzxml_declarations(path)
  )
  read <- .with_mzr(path, function(file) {
    list(
      header = if (length(file) > 0L) mzR::header(file),
      # nChrom() crashes R on an mzXML file, which has no chromatograms.
      chromatograms = if (declared$n_chromatograms > 0L) {
        mzR::chromatogramHeader(file)
      },
      instrument = mzR::instrumentInfo(file)
    )
  })
  .check_count(read$header, declared$n_scans, "spectr{?um/a}", call)
  .check_count(
    read$chromatograms,
    declared$n_chromatograms,
    "chromatogram{?s}",
    call
  )
  scans <- .mzr_scans(read$header, declared, call)
  list(
    backend = paste("mzR", utils::packageVersion("mzR")),
    scans = scans,
    source_scan_id = scans$scan_id,
    first_point = cumsum(as.double(scans$point_count)) - scans$point_count,
    precursors = .mzr_precursors(read$header, declared),
    chromatograms = .mzr_chromatograms(read$chromatograms, declared),
    instrument = .mzr_instrument(read$instrument, declared),
    units = list(mz = "m/z", intensity = .intensity_unit(declared)),
    declared = declared
  )
}

.check_count <- function(header, expected, noun, call) {
  found <- if (is.null(header)) 0L else nrow(header)
  if (found != expected) {
    cli::cli_abort(
      c(
        "The index does not match the file.",
        x = paste0(
          "The file contains {expected} ",
          noun,
          ", but mzR found {found}."
        ),
        i = "The file may be cut short or have a damaged index."
      ),
      call = call
    )
  }
}

# Empty spectra are never decoded, because mzR fails on the whole request when
# an empty array was compressed.
.mzr_spectra <- function(file, count, rows) {
  out <- .empty_spectra(length(rows))
  filled <- which(count > 0L)
  if (length(filled) > 0L) {
    peaks <- mzR::peaks(file, rows[filled])
    out[filled] <- if (is.matrix(peaks)) list(peaks) else peaks
  }
  out
}

.zero_to_na <- function(x) {
  x[!is.na(x) & x == 0] <- NA
  x
}

.mzr_scans <- function(header, declared, call = rlang::caller_env()) {
  if (is.null(header)) {
    header <- data.frame(
      seqNum = integer(),
      spectrumId = character(),
      msLevel = integer(),
      polarity = integer(),
      centroided = logical(),
      retentionTime = double(),
      peaksCount = integer()
    )
  }
  if (anyDuplicated(header$spectrumId) || !all(nzchar(header$spectrumId))) {
    cli::cli_abort(
      "Each spectrum in the file must have its own identifier.",
      call = call
    )
  }
  time <- as.double(header$retentionTime)
  time[!declared$has_time] <- NA_real_
  type <- declared$spectrum_type %||%
    ifelse(header$centroided, "centroid", "profile")
  tibble::tibble(
    scan_index = as.integer(header$seqNum),
    scan_id = as.character(header$spectrumId),
    ms_level = as.integer(.zero_to_na(header$msLevel)),
    polarity = c("negative", "positive")[match(header$polarity, 0:1)],
    spectrum_type = as.character(type),
    retention_time = time,
    point_count = as.integer(header$peaksCount)
  )
}

.mzr_precursors <- function(header, declared) {
  rows <- which(declared$n_precursors > 0L)
  h <- header[rows, , drop = FALSE]
  number <- header$acquisitionNum
  parent <- match(h$precursorScanNum, number)
  # A repeated acquisition number cannot identify one parent scan.
  parent[h$precursorScanNum %in% number[duplicated(number)]] <- NA_integer_
  energy <- as.double(h$collisionEnergy)
  energy[!declared$has_collision_energy[rows]] <- NA_real_
  tibble::tibble(
    scan_id = as.character(h$spectrumId),
    precursor_index = rep(1L, length(rows)),
    precursor_scan_id = as.character(header$spectrumId)[parent],
    selected_ion_mz = as.double(.zero_to_na(h$precursorMZ)),
    selected_ion_intensity = as.double(.zero_to_na(h$precursorIntensity)),
    selected_ion_charge = as.integer(.zero_to_na(h$precursorCharge)),
    isolation_target_mz = as.double(.zero_to_na(h$isolationWindowTargetMZ)),
    isolation_lower_offset = as.double(h$isolationWindowLowerOffset),
    isolation_upper_offset = as.double(h$isolationWindowUpperOffset),
    collision_energy = energy,
    collision_energy_unit = as.character(ifelse(
      is.na(energy),
      NA_character_,
      .collision_energy_unit(declared)
    ))
  )
}

.collision_energy_unit <- function(declared) {
  unit <- declared$units$collision_energy
  if (is.null(unit) || nrow(unit) != 1L || is.na(unit$accession)) {
    return("unspecified")
  }
  .unit_code(unit$accession, unit$name)
}

.mzr_chromatograms <- function(header, declared) {
  stated <- declared$chromatograms
  if (is.null(header)) {
    header <- data.frame(
      chromatogramId = character(),
      polarity = integer(),
      precursorIsolationWindowTargetMZ = double(),
      productIsolationWindowTargetMZ = double()
    )
    stated <- list(
      type = character(),
      time_unit = character(),
      intensity_unit = character(),
      point_count = integer(),
      collision_energy = double(),
      collision_energy_unit = character()
    )
  }
  # mzR misses an energy that is declared in a parameter group.
  energy <- stated$collision_energy
  energy_unit <- stated$collision_energy_unit
  energy_unit[!is.na(energy) & is.na(energy_unit)] <- "unspecified"
  tibble::tibble(
    chromatogram_index = seq_len(nrow(header)),
    chromatogram_id = as.character(header$chromatogramId),
    type = stated$type,
    polarity = c("negative", "positive")[match(header$polarity, 0:1)],
    precursor_mz = as.double(
      .zero_to_na(header$precursorIsolationWindowTargetMZ)
    ),
    product_mz = as.double(.zero_to_na(header$productIsolationWindowTargetMZ)),
    collision_energy = energy,
    collision_energy_unit = energy_unit,
    time_unit = stated$time_unit,
    intensity_unit = stated$intensity_unit,
    point_count = stated$point_count
  )
}

.intensity_unit <- function(declared) {
  unit <- declared$units$intensity
  if (is.null(unit) || nrow(unit) != 1L || is.na(unit$accession)) {
    return(NA_character_)
  }
  .unit_code(unit$accession, unit$name)
}

.mzr_instrument <- function(info, declared) {
  # mzR writes "Unknown" for a missing detail. "instrument model" is the name of
  # the general term, used when a file does not say which model.
  unstated <- c("", "unknown", "instrument model")
  known <- function(x) {
    stated <- rlang::is_string(x) && !tolower(trimws(x)) %in% unstated
    if (stated) x else NA_character_
  }
  modes <- c(
    "electrospray ionization" = "esi",
    "nanoelectrospray" = "nanoesi",
    "electron ionization" = "ei",
    "atmospheric pressure chemical ionization" = "apci",
    "atmospheric pressure photoionization" = "appi",
    "chemical ionization" = "ci",
    "matrix-assisted laser desorption ionization" = "maldi"
  )
  # mzR describes only the first of several instrument configurations.
  if (declared$n_instruments != 1L) {
    info <- list()
  }
  mode <- known(info$ionisation)
  list(
    ionization_mode = if (mode %in% names(modes)) modes[[mode]] else mode,
    instrument_model = known(info$model),
    analyzer = known(info$analyzer)
  )
}
