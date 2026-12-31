#' Load scans from a run into a measure acquisition
#'
#' Read the spectra of a run opened with [measure_ms_open()] and return them in
#' the same record as measure's own readers, ready for
#' [measure::measure_ms_trace()] and the other core functions.
#'
#' @param run A run from [measure_ms_open()].
#' @param sample_id,injection_id,channel_id,stream_id,source_id Names for the
#'   sample, injection, detector, stream and file.
#' @param scans Values of `run$scans$scan_index` to load. `NULL` loads every
#'   scan.
#' @param max_points The most points to load. A larger selection is an error,
#'   raised before any spectrum is read.
#'
#' @details
#' Retention times are in seconds. `.source_rows` counts points from the start
#' of the file, or of the stored arrays in an ANDI-MS file, so a subset of scans
#' keeps the positions it would have in the whole run. Saturation is unknown.
#'
#' The attached [measure::measure_parser()] declaration lists what was left out,
#' including anything mzR does not report, such as the activation method and
#' any precursor after the first.
#'
#' MS-Numpress is usually lossy. Values from such files approximate the numbers
#' the instrument software recorded, and the declaration says so.
#'
#' @return A [measure::measure_acquisition()] with a parser declaration and,
#'   when the file describes the instrument or precursors, attached
#'   [measure::measure_ms_metadata()].
#' @examplesIf requireNamespace("mzR", quietly = TRUE)
#' path <- system.file("extdata", "numpress.mzML", package = "measure.ms")
#' run <- measure_ms_open(path)
#'
#' survey <- run$scans$scan_index[
#'   run$scans$ms_level == 1 & run$scans$spectrum_type %in% "centroid"
#' ]
#' ms1 <- measure_ms_collect(
#'   run,
#'   sample_id = "mix",
#'   injection_id = "inj-1",
#'   channel_id = "ms",
#'   stream_id = "ms1",
#'   source_id = "file-1",
#'   scans = survey
#' )
#' measure::measure_parser(ms1)$omitted_fields
#'
#' trace <- measure::measure_ms_trace(
#'   ms1,
#'   "ms1",
#'   "positive",
#'   1L,
#'   c(250.4, 250.6)
#' )
#' plot(
#'   trace$retention_time,
#'   trace$value,
#'   type = "b",
#'   xlab = "Retention time (s)",
#'   ylab = "Intensity (counts)",
#'   main = "Intensity from m/z 250.4 to 250.6 in the synthetic run"
#' )
#' @export
measure_ms_collect <- function(
  run,
  sample_id,
  injection_id,
  channel_id,
  stream_id,
  source_id,
  scans = NULL,
  max_points = 1e7
) {
  .check_run(run)
  rows <- .select_scans(run, scans)
  chosen <- run$scans[rows, ]
  .check_point_budget(chosen$point_count, max_points)

  spectra <- .with_run(run, function(file) {
    .read_spectra(file, run, rows)
  })
  acquisition <- .as_acquisition(
    run,
    rows,
    spectra,
    ids = list(
      sample_id = sample_id,
      injection_id = injection_id,
      channel_id = channel_id,
      stream_id = stream_id,
      source_id = source_id
    ),
    source_rows = .source_rows(run, rows)
  )
  acquisition <- measure::measure_set_parser(
    acquisition,
    .declare_parser(run, rows, source_id)
  )
  metadata <- .ms_metadata(run, chosen$scan_id, stream_id)
  if (!is.null(metadata)) {
    acquisition <- measure::measure_set_ms_metadata(acquisition, metadata)
  }
  acquisition
}

.check_run <- function(run, call = rlang::caller_env()) {
  if (!inherits(run, "measure_ms_run")) {
    cli::cli_abort(
      "{.arg run} must come from {.fn measure_ms_open}.",
      call = call
    )
  }
  info <- file.info(run$path)
  if (is.na(info$size)) {
    cli::cli_abort("Cannot find {.file {run$path}}.", call = call)
  }
  if (info$size != run$size || info$mtime != run$modified) {
    cli::cli_abort(
      c(
        "{.file {basename(run$path)}} has changed since it was opened.",
        i = "Open it again with {.fn measure_ms_open}."
      ),
      call = call
    )
  }
}

# Return row numbers in file order.
.select_scans <- function(run, scans, call = rlang::caller_env()) {
  if (nrow(run$scans) == 0L) {
    cli::cli_abort(
      c(
        "The run has no spectra.",
        i = if (nrow(run$chromatograms) > 0L) {
          "It has chromatograms, which {.fn measure_ms_chromatograms} loads."
        }
      ),
      call = call
    )
  }
  .select_rows(scans, run$scans$scan_index, "scans", "scan_index", call)
}

.select_rows <- function(chosen, index, arg, column, call) {
  if (is.null(chosen)) {
    return(seq_along(index))
  }
  rows <- match(chosen, index)
  if (!is.numeric(chosen) || length(chosen) == 0L || anyNA(rows)) {
    cli::cli_abort(
      "{.arg {arg}} must contain values from {.code run${arg}${column}}.",
      call = call
    )
  }
  if (anyDuplicated(rows)) {
    cli::cli_abort("{.arg {arg}} must not repeat a value.", call = call)
  }
  sort(rows)
}

.check_point_budget <- function(
  point_count,
  max_points,
  arg = "scans",
  call = rlang::caller_env()
) {
  if (
    !is.numeric(max_points) || length(max_points) != 1L || is.na(max_points)
  ) {
    cli::cli_abort("{.arg max_points} must be one number.", call = call)
  }
  total <- sum(as.double(point_count))
  if (total > max_points) {
    cli::cli_abort(
      c(
        "The selected {arg} hold {format(total, big.mark = ',')} points, more than {.arg max_points} allows.",
        i = "Choose fewer {.arg {arg}} or raise {.arg max_points}."
      ),
      call = call
    )
  }
}

.empty_spectra <- function(n) {
  rep(list(matrix(double(), ncol = 2L)), n)
}

# Return one two-column matrix per row from an open file.
.read_spectra <- function(file, run, rows, call = rlang::caller_env()) {
  count <- run$scans$point_count[rows]
  out <- if (.is_netcdf(run$format)) {
    .andi_spectra(file, run, rows, call)
  } else {
    .mzr_spectra(file, count, rows)
  }
  wrong <- which(vapply(out, nrow, integer(1)) != count)
  if (length(wrong) > 0L) {
    id <- run$scans$scan_id[rows[wrong[[1L]]]]
    cli::cli_abort(
      "Spectrum {.val {id}} does not hold the number of points it declares.",
      call = call
    )
  }
  out
}

.as_acquisition <- function(run, rows, spectra, ids, source_rows = NULL) {
  chosen <- run$scans[rows, ]
  record <- measure::measure_record(
    samples = tibble::tibble(sample_id = ids$sample_id),
    injections = tibble::tibble(
      injection_id = ids$injection_id,
      sample_id = ids$sample_id
    ),
    channels = tibble::tibble(channel_id = ids$channel_id),
    sources = tibble::tibble(
      source_id = ids$source_id,
      source_name = basename(run$path),
      source_sha256 = run$sha256
    )
  )
  streams <- tibble::tibble(
    stream_id = ids$stream_id,
    injection_id = ids$injection_id,
    channel_id = ids$channel_id,
    source_id = ids$source_id,
    kind = "ms",
    time_unit = "s",
    mz_unit = run$units$mz,
    value_name = "intensity",
    value_unit = run$units$intensity
  )
  scans <- tibble::tibble(
    scan_id = chosen$scan_id,
    stream_id = ids$stream_id,
    scan_index = chosen$scan_index,
    scan_status = "acquired",
    retention_time = chosen$retention_time,
    polarity = chosen$polarity,
    ms_level = chosen$ms_level,
    spectrum_type = chosen$spectrum_type,
    source_scan_id = run$source_scan_id[rows],
    .measures = lapply(spectra, function(x) {
      measure::new_measure_tbl(unname(x[, 1L]), unname(x[, 2L]))
    }),
    .source_rows = source_rows
  )
  measure::measure_acquisition(record, streams, scans)
}

.source_rows <- function(run, rows) {
  first <- run$first_point[rows]
  count <- run$scans$point_count[rows]
  lapply(seq_along(rows), function(i) {
    if (first[[i]] + count[[i]] > .Machine$integer.max) {
      return(rep(NA_integer_, count[[i]]))
    }
    as.integer(first[[i]] + seq_len(count[[i]]))
  })
}

.ms_metadata <- function(run, scan_id, stream_id) {
  precursors <- run$precursors[run$precursors$scan_id %in% scan_id, ]
  context <- tibble::tibble(stream_id = stream_id, !!!run$instrument)
  has_context <- !all(is.na(unlist(run$instrument)))
  if (nrow(precursors) == 0L && !has_context) {
    return(NULL)
  }
  measure::measure_ms_metadata(
    stream_context = if (has_context) context,
    precursors = if (nrow(precursors) > 0L) precursors
  )
}

.declare_parser <- function(
  run,
  rows,
  source_id,
  parser = "measure_ms_collect"
) {
  declared <- run$declared
  chosen <- run$scans[rows, ]
  extra <- sum(pmax(declared$n_precursors[rows] - 1L, 0L))
  extra_ions <- sum(pmax(declared$n_selected_ions[rows] - 1L, 0L))
  untimed <- sum(!declared$has_time[rows])
  supplied <- vapply(
    run$supplied,
    function(x) if (is.na(x$value)) 0L else sum(x$scans[rows]),
    integer(1)
  )
  has_precursor <- any(declared$n_precursors[rows] > 0L)
  omitted <- c(
    "Full instrument, sample and source file metadata",
    "Processing history and scan settings, such as filter strings and ion mobility",
    "Reported TIC, base peak and other spectrum summaries",
    if (length(rows) < nrow(run$scans)) {
      paste("Scans not selected:", nrow(run$scans) - length(rows))
    },
    if (declared$n_chromatograms > 0L) {
      paste("Stored chromatograms:", declared$n_chromatograms)
    },
    if (.is_netcdf(run$format)) {
      "Times for single points, and instrument and method tables"
    },
    if (anyNA(run$source_scan_id)) {
      "Scan numbers, which the file does not give"
    },
    if (has_precursor) "Activation method, which mzR does not report",
    if (extra > 0L) {
      paste("Precursors after the first in a spectrum:", extra)
    },
    if (extra_ions > 0L) {
      paste("Selected ions after the first of a precursor:", extra_ions)
    },
    if (declared$n_instruments > 1L) {
      "Instrument details, because the file has several configurations"
    }
  )
  assumptions <- c(
    if (.is_netcdf(run$format)) {
      c(
        paste(run$backend, "decoded the arrays"),
        "scan_acquisition_time is in seconds, as ASTM E2077 requires"
      )
    } else {
      c(
        paste(run$backend, "decoded the spectra with ProteoWizard"),
        "Scan start times converted to seconds by ProteoWizard"
      )
    },
    if (declared$numpress) {
      "MS-Numpress values approximate the values recorded by the instrument"
    },
    if (untimed > 0L) {
      paste("Scans without a declared start time, left unknown:", untimed)
    },
    if (supplied[["polarity"]] > 0L) {
      sprintf(
        "Polarity supplied by caller as '%s' for scans that do not state it: %d",
        run$supplied$polarity$value,
        supplied[["polarity"]]
      )
    },
    if (supplied[["spectrum_type"]] > 0L) {
      sprintf(
        "Spectrum type supplied by caller as '%s' for scans that do not state it: %d",
        run$supplied$spectrum_type$value,
        supplied[["spectrum_type"]]
      )
    },
    if (any(run$precursors$collision_energy_unit %in% "unspecified")) {
      "Collision energy without one declared unit recorded as 'unspecified'"
    },
    if (
      any(
        (run$first_point + run$scans$point_count)[rows] > .Machine$integer.max
      )
    ) {
      "Point positions beyond 2^31 - 1 left unknown"
    },
    if (parser == "measure_ms_collect") {
      "Sample, injection, channel, stream and source IDs supplied by caller"
    },
    if (.is_netcdf(run$format)) {
      "Source rows are one-based positions in mass_values and intensity_values"
    } else {
      "Source rows count points from one across all spectra in file order"
    },
    "Saturation unknown"
  )
  measure::measure_parser_declaration(
    parser_name = parser,
    parser_version = as.character(utils::packageVersion("measure.ms")),
    source_format = run$format,
    profile = "measure-acquisition",
    source_digests = stats::setNames(run$sha256, source_id),
    omitted_fields = omitted,
    assumptions = assumptions
  )
}
