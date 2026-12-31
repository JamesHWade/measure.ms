#' Load stored chromatograms into a measure record
#'
#' Selected and multiple reaction monitoring runs often store one chromatogram
#' for each transition and no spectra. This function loads them as curves in a
#' [measure::measure_record()]. It also loads any other chromatogram stored in
#' an mzML file, such as the total ion current or a UV trace.
#'
#' @inheritParams measure_ms_collect
#' @param sample_id,injection_id,source_id Names for the sample, injection and
#'   file.
#' @param chromatograms Values of `run$chromatograms$chromatogram_index` to
#'   load. `NULL` loads every chromatogram.
#' @param max_points The most points to load. A larger selection is an error,
#'   raised before any chromatogram is read.
#'
#' @details
#' Times and intensities keep the values and units in the file, so `axis_unit`
#' is usually `"min"`. A chromatogram that does not state its time unit is an
#' error, because minutes and seconds cannot be told apart from the numbers.
#'
#' Each chromatogram becomes a channel and a curve, both named by the
#' identifier in the file. Polarity and collision energy have no place in a
#' record, so look them up in `run$chromatograms`.
#'
#' @return A [measure::measure_record()] with a [measure::measure_parser()]
#'   declaration.
#' @examplesIf requireNamespace("mzR", quietly = TRUE)
#' path <- system.file("extdata", "srm.mzML", package = "measure.ms")
#' run <- measure_ms_open(path)
#' run$chromatograms
#'
#' transitions <- run$chromatograms$chromatogram_index[
#'   !is.na(run$chromatograms$product_mz)
#' ]
#' record <- measure_ms_chromatograms(
#'   run,
#'   sample_id = "standard",
#'   injection_id = "inj-1",
#'   source_id = "file-1",
#'   chromatograms = transitions
#' )
#' record$curves
#'
#' curves <- record$curves$.measures
#' plot(
#'   curves[[1]],
#'   type = "b",
#'   ylim = c(0, max(curves[[1]]$value, curves[[2]]$value)),
#'   xlab = paste0("Retention time (", record$curves$axis_unit[[1]], ")"),
#'   ylab = "Intensity (counts)",
#'   main = "Synthetic caffeine transitions: m/z 138.1 (black), 110.1 (red)"
#' )
#' lines(curves[[2]], type = "b", col = "red")
#' @export
measure_ms_chromatograms <- function(
  run,
  sample_id,
  injection_id,
  source_id,
  chromatograms = NULL,
  max_points = 1e7
) {
  .check_run(run)
  if (nrow(run$chromatograms) == 0L) {
    cli::cli_abort("The run has no stored chromatograms.")
  }
  rows <- .select_rows(
    chromatograms,
    run$chromatograms$chromatogram_index,
    "chromatograms",
    "chromatogram_index",
    call = rlang::current_env()
  )
  chosen <- run$chromatograms[rows, ]
  .check_point_budget(chosen$point_count, max_points, "chromatograms")
  .check_time_units(chosen)

  curves <- .with_mzr(run$path, function(file) {
    x <- mzR::chromatograms(file, rows)
    if (is.data.frame(x)) list(x) else x
  })
  .check_curves(curves, chosen)

  record <- measure::measure_record(
    samples = tibble::tibble(sample_id = sample_id),
    injections = tibble::tibble(
      injection_id = injection_id,
      sample_id = sample_id
    ),
    channels = tibble::tibble(
      channel_id = chosen$chromatogram_id,
      channel_name = .channel_name(chosen)
    ),
    sources = tibble::tibble(
      source_id = source_id,
      source_name = basename(run$path),
      source_sha256 = run$sha256
    ),
    curves = tibble::tibble(
      curve_id = chosen$chromatogram_id,
      injection_id = injection_id,
      channel_id = chosen$chromatogram_id,
      source_id = source_id,
      axis_name = "retention_time",
      axis_unit = chosen$time_unit,
      value_name = "intensity",
      value_unit = chosen$intensity_unit,
      .measures = lapply(curves, function(x) {
        measure::new_measure_tbl(as.double(x[[1L]]), as.double(x[[2L]]))
      }),
      .source_rows = lapply(chosen$point_count, seq_len)
    )
  )
  measure::measure_set_parser(
    record,
    .declare_chromatogram_parser(run, rows, source_id)
  )
}

.check_time_units <- function(chosen, call = rlang::caller_env()) {
  unstated <- chosen$chromatogram_id[is.na(chosen$time_unit)]
  if (length(unstated) > 0L) {
    cli::cli_abort(
      "{cli::qty(length(unstated))}Chromatogram{?s} {.val {unstated}} {?does/do} not state a time unit.",
      call = call
    )
  }
}

.check_curves <- function(curves, chosen, call = rlang::caller_env()) {
  fail <- function(bad, problem) {
    if (any(bad)) {
      cli::cli_abort(
        "Chromatogram {.val {chosen$chromatogram_id[bad][[1L]]}} {problem}.",
        call = call
      )
    }
  }
  fail(
    vapply(curves, nrow, integer(1)) != chosen$point_count,
    "does not hold the number of points it declares"
  )
  fail(
    vapply(curves, function(x) anyNA(x[[1L]]) || any(diff(x[[1L]]) <= 0), NA),
    "has times that do not increase"
  )
}

.channel_name <- function(chosen) {
  ifelse(
    is.na(chosen$precursor_mz) | is.na(chosen$product_mz),
    chosen$type,
    paste("m/z", chosen$precursor_mz, "to", chosen$product_mz)
  )
}

.declare_chromatogram_parser <- function(run, rows, source_id) {
  left <- nrow(run$chromatograms) - length(rows)
  measure::measure_parser_declaration(
    parser_name = "measure_ms_chromatograms",
    parser_version = as.character(utils::packageVersion("measure.ms")),
    source_format = run$format,
    profile = "measure-record",
    source_digests = stats::setNames(run$sha256, source_id),
    omitted_fields = c(
      "Full instrument, sample and source file metadata",
      "Processing history and acquisition settings",
      "Polarity, collision energy, activation and isolation window widths",
      if (left > 0L) paste("Chromatograms not selected:", left),
      if (nrow(run$scans) > 0L) paste("Spectra:", nrow(run$scans))
    ),
    assumptions = c(
      paste(run$backend, "decoded the chromatograms with ProteoWizard"),
      "Times and intensities kept in the units stated in the file",
      if (run$declared$numpress) {
        "MS-Numpress values approximate the values recorded by the instrument"
      },
      "Sample, injection and source IDs supplied by caller",
      "Channel and curve IDs are the chromatogram IDs in the file",
      "Source rows count points from one within each chromatogram"
    )
  )
}
