#' Open a mass spectrometry run without loading its spectra
#'
#' Read the scan table of an mzML, mzXML or ANDI-MS file. The spectra stay on
#' disk until you ask for them, so you can look through a large run and choose
#' scans before using memory for them.
#'
#' Core measure reads ordinary mzML with [measure::measure_read_mzml()] and
#' classic ANDI-MS with [measure::measure_read_andi_ms()], and needs no other
#' packages. Use this function for the files those readers do not accept: mzXML,
#' MS-Numpress compression, NetCDF-4, and runs too large to load.
#'
#' @param path Path to one local mzML, mzXML or ANDI-MS (`.cdf`) file. ANDI-MS
#'   files need the \pkg{ncdf4} package and the others need \pkg{mzR}.
#' @param polarity,spectrum_type What to record for scans that leave these out,
#'   if you know it from the method: `"positive"` or `"negative"`, and
#'   `"centroid"` or `"profile"`. A scan that states its own value keeps it. The
#'   default leaves unknown values as `NA`. [measure_ms_collect()] records
#'   which values came from you.
#'
#' @section Unknown values:
#' mzR fills in a value when a file leaves some fields out. A scan without a
#' start time gets 0 seconds, and an mzXML scan that does not say whether it is
#' centroided is labeled as profile. This function checks the file for each
#' declaration and returns `NA` when it is missing.
#'
#' An mzXML file can also say once that its data were centroided. Scans without a
#' value of their own are then `"centroid"`. If the file says that its data were
#' not centroided, they stay `NA`, because the instrument may have done it before
#' the file was converted.
#'
#' mzR also uses 0 for a precursor m/z, charge or intensity that the file does
#' not give. These are returned as `NA`, including the few files that write an
#' intensity of 0 on purpose.
#'
#' @return A `measure_ms_run`, a list that includes:
#'
#'   * `scans`: a tibble with one row per spectrum in file order. Its columns
#'     are `scan_index`, `scan_id`, `ms_level`, `polarity`, `spectrum_type`,
#'     `retention_time` in seconds, and `point_count`.
#'   * `precursors`: a tibble with the first precursor of each fragment
#'     spectrum, in the layout used by [measure::measure_ms_metadata()].
#'   * `chromatograms`: a tibble with one row per stored chromatogram, such as
#'     an SRM transition. Its columns are `chromatogram_index`,
#'     `chromatogram_id`, `type`, `polarity`, `precursor_mz`, `product_mz`,
#'     `collision_energy`, `collision_energy_unit`, `time_unit`,
#'     `intensity_unit` and `point_count`.
#'   * `format`, `path` and `sha256`: the file that was read.
#'
#' @seealso [measure_ms_collect()] to load scans into a measure acquisition,
#'   and [measure_ms_chromatograms()] to load stored chromatograms.
#' @examplesIf requireNamespace("mzR", quietly = TRUE)
#' path <- system.file("extdata", "numpress.mzML", package = "measure.ms")
#' run <- measure_ms_open(path)
#' run
#' run$scans
#' @export
measure_ms_open <- function(path, polarity = NULL, spectrum_type = NULL) {
  path <- .check_local_file(path)
  supplied <- list(
    polarity = .check_choice(polarity, c("positive", "negative")),
    spectrum_type = .check_choice(spectrum_type, c("centroid", "profile"))
  )
  format <- .detect_format(path)
  .check_backend(format)
  call <- rlang::current_env()
  read <- if (.is_netcdf(format)) {
    .open_andi(path, call)
  } else {
    .open_mzr(path, format, call)
  }
  scans <- read$scans
  for (field in names(supplied)) {
    unknown <- is.na(scans[[field]])
    supplied[[field]] <- list(value = supplied[[field]], scans = unknown)
    scans[[field]][unknown] <- supplied[[field]]$value
  }

  info <- file.info(path)
  structure(
    list(
      path = path,
      size = info$size,
      modified = info$mtime,
      sha256 = digest::digest(file = path, algo = "sha256"),
      format = format,
      backend = read$backend,
      scans = scans,
      precursors = read$precursors,
      chromatograms = read$chromatograms,
      instrument = read$instrument,
      units = read$units,
      source_scan_id = read$source_scan_id,
      first_point = read$first_point,
      declared = read$declared,
      supplied = supplied
    ),
    class = "measure_ms_run"
  )
}

#' @export
print.measure_ms_run <- function(x, ...) {
  levels <- table(x$scans$ms_level, useNA = "ifany")
  names(levels)[is.na(names(levels))] <- "unknown"
  time <- range(c(x$scans$retention_time, NA), na.rm = TRUE, finite = TRUE)
  cat("<measure_ms_run>", basename(x$path), "\n")
  cat("  Format:", x$format, "read with", x$backend, "\n")
  cat("  Scans:", format(nrow(x$scans), big.mark = ","))
  if (nrow(x$scans) > 0L) {
    cat(
      " (",
      paste0("MS level ", names(levels), ": ", levels, collapse = ", "),
      ")",
      sep = ""
    )
  }
  cat("\n")
  if (any(is.finite(x$scans$retention_time))) {
    cat("  Time:", time[[1L]], "to", time[[2L]], "s\n")
  }
  unknown <- c(
    polarity = sum(is.na(x$scans$polarity)),
    "spectrum type" = sum(is.na(x$scans$spectrum_type))
  )
  unknown <- unknown[unknown > 0L]
  if (length(unknown) > 0L) {
    counts <- paste(names(unknown), "in", unknown, "of", nrow(x$scans), "scans")
    cat("  Not stated:", paste(counts, collapse = ", "), "\n")
  }
  cat("  Points:", format(sum(x$scans$point_count), big.mark = ","), "\n")
  if (x$declared$n_chromatograms > 0L) {
    cat("  Chromatograms:", x$declared$n_chromatograms, "\n")
  }
  invisible(x)
}

.check_choice <- function(
  x,
  choices,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (is.null(x)) {
    return(NA_character_)
  }
  if (!rlang::is_string(x, choices)) {
    cli::cli_abort(
      "{.arg {arg}} must be {.or {.val {choices}}}, or {.code NULL}.",
      call = call
    )
  }
  x
}

.check_local_file <- function(path, call = rlang::caller_env()) {
  if (!rlang::is_string(path) || is.na(path) || !nzchar(path)) {
    cli::cli_abort("{.arg path} must be one file path.", call = call)
  }
  info <- file.info(path)
  if (is.na(info$size) || info$isdir) {
    cli::cli_abort(
      "{.arg path} must be a local file: {.file {path}}.",
      call = call
    )
  }
  normalizePath(path)
}

.detect_format <- function(path, call = rlang::caller_env()) {
  start <- readBin(path, "raw", n = 4096L)
  has <- function(text) length(grepRaw(text, start, fixed = TRUE)) > 0L
  if (identical(start[1:4], as.raw(c(0x89, 0x48, 0x44, 0x46)))) {
    return("ANDI-MS NetCDF-4")
  }
  if (identical(start[1:3], charToRaw("CDF"))) {
    return("ANDI-MS NetCDF-3")
  }
  if (identical(start[1:2], as.raw(c(0x1f, 0x8b)))) {
    cli::cli_abort(
      c(
        "{.file {basename(path)}} is compressed with gzip.",
        i = "Decompress it first, for example with {.code R.utils::gunzip()}."
      ),
      call = call
    )
  }
  if (has("<!DOCTYPE")) {
    cli::cli_abort(
      "Files with a document type declaration are not supported.",
      call = call
    )
  }
  if (has("<mzXML")) {
    return("mzXML")
  }
  if (has("<mzML") || has("<indexedmzML")) {
    return("mzML")
  }
  cli::cli_abort(
    "{.file {basename(path)}} is not an mzML, mzXML or NetCDF file.",
    call = call
  )
}

.is_netcdf <- function(format) {
  startsWith(format, "ANDI-MS")
}

.check_backend <- function(format, call = rlang::caller_env()) {
  package <- if (.is_netcdf(format)) "ncdf4" else "mzR"
  install <- if (.is_netcdf(format)) {
    "install.packages(\"ncdf4\")"
  } else {
    "BiocManager::install(\"mzR\")"
  }
  if (!.has_package(package)) {
    cli::cli_abort(
      c(
        "The {package} package is needed to read {format} files.",
        i = "Install it with {.code {install}}."
      ),
      call = call
    )
  }
}

.has_package <- function(package) {
  requireNamespace(package, quietly = TRUE)
}

# Run `code` on the open file and close it afterwards, even after an error.
# These handles do not survive saving, so nothing else in the package keeps one.
.with_run <- function(run, code) {
  if (.is_netcdf(run$format)) {
    .with_ncdf4(run$path, code)
  } else {
    .with_mzr(run$path, code)
  }
}
