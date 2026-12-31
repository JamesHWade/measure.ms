#' Extract ion traces without loading the whole run
#'
#' Sum the centroid intensities in each scan, over every m/z or inside one or
#' more m/z windows. The file is read a page at a time and each page is dropped
#' after its sums are taken, so memory use depends mainly on `page_points`, however
#' many points the file holds.
#'
#' Each page goes through [measure::measure_ms_trace()], so the values, status
#' codes and errors are the ones you would get by loading the run and calling
#' that function yourself.
#'
#' @param run A run from [measure_ms_open()].
#' @param polarity Either `"positive"` or `"negative"`.
#' @param ms_level One MS level.
#' @param mz_ranges A named list of m/z windows, each given as two numbers that
#'   are both included in the window. Use `NULL` in place of a window for the
#'   total ion trace. The default returns only the total ion trace, named `tic`.
#' @param scans Values of `run$scans$scan_index` to consider, for example those
#'   in a time window. `NULL` considers every scan. Only scans with the
#'   requested polarity and MS level are used.
#' @param page_points About how many points to hold at once. A spectrum larger
#'   than this is read as a page of its own.
#'
#' @details
#' Profile spectra are refused, because a sum over profile points depends on
#' how densely the instrument sampled the peak. Scans with an unknown time, or
#' whose polarity or MS level is unknown and could match the request, are also
#' an error. These checks run before any spectrum is read. Use `scans` to leave
#' such scans out.
#'
#' @return A tibble with one row per trace and scan. `trace` holds the name from
#'   `mz_ranges`, and the other columns are those of
#'   [measure::measure_ms_trace()]. Times are in seconds.
#'
#'   The `processing` attribute holds one record per trace with the window, the
#'   units, and the file name and SHA-256. `parser` in each record is a
#'   [measure::measure_parser_declaration()] with the software that read the file,
#'   any polarity or spectrum type you supplied, and what was left out. The stream
#'   and source identifiers are `NA`, because a run does not have any until
#'   [measure_ms_collect()] assigns them.
#' @examplesIf requireNamespace("mzR", quietly = TRUE)
#' path <- system.file("extdata", "numpress.mzML", package = "measure.ms")
#' run <- measure_ms_open(path)
#' survey <- run$scans$scan_index[run$scans$spectrum_type %in% "centroid"]
#' traces <- measure_ms_extract(
#'   run,
#'   polarity = "positive",
#'   ms_level = 1,
#'   mz_ranges = list(tic = NULL, "m/z 250.5" = c(250.4, 250.6)),
#'   scans = survey
#' )
#' traces[c("trace", "retention_time", "value", "status")]
#'
#' tic <- traces[traces$trace == "tic", ]
#' ion <- traces[traces$trace == "m/z 250.5", ]
#' plot(
#'   tic$retention_time,
#'   tic$value,
#'   type = "b",
#'   xlab = "Retention time (s)",
#'   ylab = "Summed intensity (counts)",
#'   main = "Synthetic run: all ions (black) and m/z 250.5 (red)"
#' )
#' lines(ion$retention_time, ion$value, type = "b", col = "red")
#' @export
measure_ms_extract <- function(
  run,
  polarity,
  ms_level,
  mz_ranges = list(tic = NULL),
  scans = NULL,
  page_points = 1e6
) {
  call <- rlang::current_env()
  .check_run(run)
  candidates <- .select_scans(run, scans)
  mz_ranges <- .check_ranges(mz_ranges)
  .check_page_points(page_points)

  trace <- function(rows, spectra, ranges) {
    scans <- run$scans[rows, ]
    page <- .as_acquisition(run, rows, spectra, ids = .placeholder_ids)
    lapply(ranges, function(range) {
      .compact_indices(
        measure::measure_ms_trace(page, "stream", polarity, ms_level, range),
        scans
      )
    })
  }
  # Core applies its selection rules to the scan table alone, so that a request
  # it would refuse fails before any spectrum is read.
  no_data <- .empty_spectra(length(candidates))
  chosen <- rlang::try_fetch(
    trace(candidates, no_data, mz_ranges[1L])[[1L]],
    error = function(cnd) .explain_refusal(cnd, run$scans[candidates, ], call)
  )
  rows <- match(chosen$scan_id, run$scans$scan_id)

  pages <- split(rows, .assign_pages(run$scans$point_count[rows], page_points))
  parts <- .with_mzr(run$path, function(file) {
    lapply(pages, function(rows) {
      trace(rows, .read_spectra(file, run, rows), mz_ranges)
    })
  })
  .combine_pages(parts, run, rows)
}

.explain_refusal <- function(cnd, scans, call) {
  unstated <- anyNA(scans$polarity) || anyNA(scans$spectrum_type)
  cli::cli_abort(
    c(
      "Cannot take a trace from these scans.",
      i = if (unstated) {
        "Some scans do not state their polarity or spectrum type. Leave them out with {.arg scans}, or supply the values in {.fn measure_ms_open}."
      }
    ),
    parent = cnd,
    call = call
  )
}

.placeholder_ids <- list(
  sample_id = "sample",
  injection_id = "injection",
  channel_id = "channel",
  stream_id = "stream",
  source_id = "source"
)

.check_ranges <- function(ranges, call = rlang::caller_env()) {
  if (!is.list(ranges) || length(ranges) == 0L || !rlang::is_named(ranges)) {
    cli::cli_abort(
      "{.arg mz_ranges} must be a named list of m/z windows.",
      call = call
    )
  }
  if (anyDuplicated(names(ranges))) {
    cli::cli_abort(
      "Each window in {.arg mz_ranges} needs its own name.",
      call = call
    )
  }
  ok <- vapply(
    ranges,
    function(x) {
      is.null(x) ||
        (is.numeric(x) &&
          length(x) == 2L &&
          all(is.finite(x)) &&
          x[[1L]] > 0 &&
          x[[1L]] <= x[[2L]])
    },
    logical(1)
  )
  if (!all(ok)) {
    cli::cli_abort(
      c(
        "Each window in {.arg mz_ranges} must be {.code NULL} or two m/z values, lower first.",
        x = "Check {.val {names(ranges)[!ok]}}."
      ),
      call = call
    )
  }
  lapply(ranges, function(x) if (!is.null(x)) as.double(x))
}

.check_page_points <- function(x, call = rlang::caller_env()) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1) {
    cli::cli_abort(
      "{.arg page_points} must be one positive number.",
      call = call
    )
  }
}

# Number consecutive scans so that no page holds more than `limit` points,
# unless one scan alone does.
.assign_pages <- function(point_count, limit) {
  page <- integer(length(point_count))
  current <- 1L
  held <- 0
  for (i in seq_along(point_count)) {
    if (held > 0 && held + point_count[[i]] > limit) {
      current <- current + 1L
      held <- 0
    }
    held <- held + point_count[[i]]
    page[[i]] <- current
  }
  page
}

# R stores a fresh 1:n without its values. For a total ion trace that saves
# four bytes for every point in the file.
.compact_indices <- function(trace, scans) {
  count <- scans$point_count[match(trace$scan_id, scans$scan_id)]
  all_points <- which(trace$selected_points == count)
  trace$.point_indices[all_points] <- lapply(count[all_points], seq_len)
  trace
}

.combine_pages <- function(parts, run, rows) {
  names <- names(parts[[1L]])
  traces <- lapply(names, function(name) {
    rows <- do.call(rbind, lapply(parts, `[[`, name))
    tibble::add_column(rows, trace = name, .before = 1L)
  })
  name <- basename(run$path)
  parser <- .declare_parser(run, rows, name, parser = "measure_ms_extract")
  processing <- lapply(parts[[1L]], function(x) {
    record <- attr(x, "processing")
    unassigned <- c("stream_id", "injection_id", "channel_id", "source_id")
    record[unassigned] <- NA_character_
    record$source_name <- name
    record$parser <- parser
    record
  })
  out <- do.call(rbind, traces)
  attr(out, "processing") <- processing
  out
}
