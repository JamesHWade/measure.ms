# Turn mzR's header into tables with explicit unknown values -------------------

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
      productIsolationWindowTargetMZ = double(),
      precursorCollisionEnergy = double()
    )
    stated <- list(
      type = character(),
      time_unit = character(),
      intensity_unit = character(),
      point_count = integer(),
      has_collision_energy = logical(),
      collision_energy_unit = character()
    )
  }
  energy <- as.double(header$precursorCollisionEnergy)
  energy[!stated$has_collision_energy] <- NA_real_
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
