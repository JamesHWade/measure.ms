#' Open a mass spectrometry run without loading its spectra
#'
#' Read the scan table of an mzML or mzXML file through
#' \pkg{mzR}, including files with MS-Numpress compression. The spectra stay on
#' disk until you ask for them, so you can look through a large run and choose
#' scans before using memory for them.
#'
#' Core measure reads ordinary mzML with [measure::measure_read_mzml()] and
#' needs no Bioconductor packages. Use this function for the files that reader
#' does not accept.
#'
#' @param path Path to one local mzML or mzXML file.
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
  .check_mzr(format)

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
  .check_count(read$header, declared$n_scans, "spectr{?um/a}")
  .check_count(
    read$chromatograms,
    declared$n_chromatograms,
    "chromatogram{?s}"
  )

  scans <- .mzr_scans(read$header, declared)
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
      backend = paste("mzR", utils::packageVersion("mzR")),
      scans = scans,
      precursors = .mzr_precursors(read$header, declared),
      chromatograms = .mzr_chromatograms(read$chromatograms, declared),
      instrument = .mzr_instrument(read$instrument, declared),
      declared = declared,
      supplied = supplied
    ),
    class = "measure_ms_run"
  )
}

.check_count <- function(header, expected, noun, call = rlang::caller_env()) {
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
    "{.file {basename(path)}} is not an mzML or mzXML file.",
    call = call
  )
}

.check_mzr <- function(format, call = rlang::caller_env()) {
  if (!.has_mzr()) {
    cli::cli_abort(
      c(
        "The mzR package is needed to read {format} files.",
        i = "Install it with {.code BiocManager::install(\"mzR\")}."
      ),
      call = call
    )
  }
}

.has_mzr <- function() {
  requireNamespace("mzR", quietly = TRUE)
}

# Close the file even when `code` fails. mzR handles are external pointers that
# do not survive saving, so nothing else in the package keeps one.
.with_mzr <- function(path, code) {
  file <- mzR::openMSfile(path, backend = "pwiz")
  on.exit(mzR::close(file))
  code(file)
}
