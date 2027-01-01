#' Find ions that rise and fall over a run
#'
#' Search the MS1 scans of one run for chromatographic peaks without a list of
#' targets. Each row of the result is one feature, meaning one ion at one
#' retention time. The table can go straight to
#' [measure::measure_correspondence()].
#'
#' @param x A [measure::measure_acquisition()] with centroid MS1 scans, from
#'   [measure_ms_collect()] or [measure_ms_centroid()].
#' @param peak_width How wide the chromatographic peaks are at their base, in the
#'   time unit of the stream. Look at a few traces from [measure_ms_extract()] to
#'   find out. `"centwave"` takes the narrowest and the widest, such as
#'   `c(5, 20)`. `"matched_filter"` takes one typical width.
#' @param method How to look for peaks:
#'   * `"centwave"` follows each ion from scan to scan, then searches its trace
#'     with wavelets of several widths. It needs accurate m/z values.
#'   * `"matched_filter"` cuts the m/z axis into slices and filters each one with
#'     a peak of fixed width. It suits low-resolution data, such as GC-MS on a
#'     quadrupole.
#' @param ... Not used. Name the arguments that follow.
#' @param ppm For `"centwave"`, how far the m/z of one ion may move between
#'   scans, in parts per million. Allow several times the instrument's mass
#'   accuracy, because weak ions vary more.
#' @param bin_width For `"matched_filter"`, the width of a step on the m/z axis.
#'   Each slice covers two steps, and neighboring slices overlap by one.
#' @param min_snr Leave out features below this signal-to-noise ratio. `NULL`
#'   means 10 for `"centwave"` and 0 for `"matched_filter"`, which has no useful
#'   estimate of the noise. Set `min_height` instead.
#' @param min_height Leave out features whose tallest point is below this
#'   intensity.
#' @param min_points For `"centwave"`, skip an ion unless this many of its points
#'   reach `min_height`.
#' @param stream_id,polarity The stream and polarity to search. You can leave
#'   them out if the MS1 scans have only one.
#'
#' @details
#' The search is done by the Bioconductor package xcms, through
#' [xcms::do_findChromPeaks_centWave()] and
#' [xcms::do_findChromPeaks_matchedFilter()]. Other xcms settings keep their
#' defaults, with two exceptions. Overlapping results for the same ion are
#' reduced to one, and matched filtering returns every peak in a slice instead of
#' the largest five. `processing` lists every value.
#'
#' Signal-to-noise ratios can't be compared between the methods, and both can
#' mislead:
#'   * `"centwave"` looks at the signal around the peak. If there is none, which is
#'     common in centroid data, the ratio is close to the height of the peak. A
#'     small peak on an ion with a strong background can fall below the limit. So
#'     can clear peaks that fill a third or more of a short run, because they
#'     raise the estimate of the noise.
#'   * `"matched_filter"` divides by the average signal in the slice, and that
#'     average includes the peaks. A ratio of 10 hides clear peaks if the same ion
#'     also has much taller ones, as m/z 73 often does in GC-MS.
#'
#' A feature is evidence of an ion, not of a compound. One compound gives several
#' features, through its isotopes, adducts and fragments. Noise and drifting
#' background give features too. A wide or uneven peak may be split in two.
#'
#' @return A list with:
#'   * `features`, a tibble with one row per feature, ordered by m/z:
#'     * `run_id` is the injection, and `feature_id` is unique within it.
#'     * `location` is the retention time at the center of the wavelet or filter
#'       that fits the peak. The tallest point is usually within two scans of it,
#'       but moves more from run to run. `scan_id` is the scan at `location`.
#'     * `start` and `end` are the limits of the peak, and `width` is the time
#'       between them.
#'     * `mz` is the mean over the peak weighted by intensity. `mz_min` and
#'       `mz_max` are the lowest and highest values around the top of the peak.
#'     * `height` is the tallest point. If `"centwave"` assigns several points of one
#'       scan to an ion, it adds them up. `area` is intensity multiplied by time,
#'       between the limits. Neither has a baseline taken off. The limits from
#'       `"matched_filter"` are narrow, so its areas are about 14% too small.
#'     * `snr` is the signal-to-noise ratio.
#'     * `ms_spectrum` holds `mz` and `height`, so that
#'       [measure::measure_correspondence()] can compare ions by m/z.
#'     * `polarity`, `record_level`, `source_id` and `source_sha256` describe
#'       where the feature comes from.
#'   * `processing`, a list with the settings and the software versions.
#' @seealso [measure_ms_extract()] to look at the trace behind a feature.
#' @examplesIf requireNamespace("xcms", quietly = TRUE)
#' # A simulated run with two ions of the same m/z that partly overlap.
#' time <- seq(0, 180, by = 0.5)
#' intensity <- 5000 * exp(-((time - 85) / 2)^2) +
#'   3000 * exp(-((time - 91) / 2)^2) + 20
#' x <- measure::measure_acquisition(
#'   measure::measure_record(
#'     samples = tibble::tibble(sample_id = "sample"),
#'     injections = tibble::tibble(injection_id = "inj-1", sample_id = "sample"),
#'     channels = tibble::tibble(channel_id = "ms")
#'   ),
#'   streams = tibble::tibble(
#'     stream_id = "ms1",
#'     injection_id = "inj-1",
#'     channel_id = "ms",
#'     kind = "ms",
#'     time_unit = "s",
#'     mz_unit = "m/z"
#'   ),
#'   scans = tibble::tibble(
#'     scan_id = paste0("scan-", seq_along(time)),
#'     stream_id = "ms1",
#'     scan_index = seq_along(time),
#'     scan_status = "acquired",
#'     retention_time = time,
#'     polarity = "positive",
#'     ms_level = 1L,
#'     spectrum_type = "centroid",
#'     .measures = lapply(intensity, function(i) {
#'       measure::new_measure_tbl(132.1019, i)
#'     })
#'   )
#' )
#' found <- measure_ms_features(x, peak_width = c(4, 12))$features
#' found[c("feature_id", "mz", "location", "start", "end", "area")]
#'
#' plot(
#'   time,
#'   intensity,
#'   type = "l",
#'   xlab = "Retention time (s)",
#'   ylab = "Intensity (counts)",
#'   main = "Two simulated ions at m/z 132.1019 and their limits"
#' )
#' abline(v = c(found$start, found$end), lty = 2, col = "gray50")
#' points(found$location, found$height, pch = 19, col = "red")
#' @export
measure_ms_features <- function(
  x,
  peak_width,
  method = c("centwave", "matched_filter"),
  ...,
  ppm = 25,
  bin_width = 0.25,
  min_snr = NULL,
  min_height = 0,
  min_points = 3,
  stream_id = NULL,
  polarity = NULL
) {
  rlang::check_dots_empty()
  method <- rlang::arg_match(method)
  unused <- if (method == "centwave") {
    c(bin_width = !missing(bin_width))
  } else {
    c(ppm = !missing(ppm), min_points = !missing(min_points))
  }
  if (any(unused)) {
    cli::cli_abort(
      "{.arg {names(which(unused))}} can't be used with {.code method = \"{method}\"}."
    )
  }
  .check_peak_width(peak_width, method)
  .check_number(ppm, "ppm", positive = TRUE)
  .check_number(bin_width, "bin_width", positive = TRUE)
  .check_number(min_snr, "min_snr", null = TRUE)
  min_snr <- min_snr %||% if (method == "centwave") 10 else 0
  .check_number(min_height, "min_height")
  .check_number(min_points, "min_points", least = 1)
  scans <- .survey_scans(x, stream_id, polarity)
  # Loading xcms warns about a name shared by two of its dependencies.
  if (!suppressWarnings(.has_package("xcms"))) {
    cli::cli_abort(c(
      "The xcms package is needed to find features.",
      i = "Install it with {.code BiocManager::install(\"xcms\")}."
    ))
  }

  points <- .flatten_scans(scans, margin = 3 * bin_width)
  settings <- if (method == "centwave") {
    list(
      ppm = ppm,
      peakwidth = as.numeric(peak_width),
      snthresh = min_snr,
      # Above zero, so that the zeros that end each scan don't count as an ion.
      prefilter = c(min_points, max(min_height, .Machine$double.xmin)),
      mzCenterFun = "wMean",
      integrate = 1,
      mzdiff = .same_ion,
      fitgauss = FALSE,
      noise = 0
    )
  } else {
    list(
      binSize = bin_width,
      impute = "none",
      fwhm = peak_width * .fwhm_per_base,
      # xcms stops at five peaks in a slice by default.
      max = nrow(scans),
      snthresh = min_snr,
      steps = 2,
      mzdiff = bin_width
    )
  }
  found <- .run_xcms(method, points, settings)
  found <- found[found[, "maxo"] >= min_height, , drop = FALSE]
  # Rounding keeps two peaks of one ion in order of time.
  found <- found[order(round(found[, "mz"], 6), found[, "rt"]), , drop = FALSE]

  stream <- x$streams[x$streams$stream_id == scans$stream_id[[1L]], ]
  source <- match(stream$source_id, x$record$sources$source_id)
  list(
    features = .feature_table(found, scans, stream, x$record$sources[source, ]),
    processing = list(
      version = 1L,
      operation = "ion_feature_detection",
      package = "measure.ms",
      package_version = as.character(utils::packageVersion("measure.ms")),
      method = method,
      backend_package = "xcms",
      backend_package_version = as.character(utils::packageVersion("xcms")),
      backend_settings = settings,
      stream_id = stream$stream_id,
      polarity = scans$polarity[[1L]],
      scan_count = nrow(scans),
      time_unit = stream$time_unit,
      value_unit = stream$value_unit
    )
  )
}

# Overlapping peaks closer in m/z than this are the same ion found twice.
.same_ion <- 1e-6

# A normal curve is about four standard deviations wide at its base.
.fwhm_per_base <- 2 * sqrt(2 * log(2)) / 4

.check_peak_width <- function(x, method, call = rlang::caller_env()) {
  size <- if (method == "centwave") 2L else 1L
  if (
    !is.numeric(x) ||
      length(x) != size ||
      !all(is.finite(x)) ||
      any(x <= 0) ||
      is.unsorted(x)
  ) {
    cli::cli_abort(
      if (size == 2L) {
        "{.arg peak_width} must be the narrowest and the widest base width, such as {.code c(5, 20)}."
      } else {
        "{.arg peak_width} must be one typical base width, such as {.code 6}."
      },
      call = call
    )
  }
}

# The MS1 scans to search, in order of time.
.survey_scans <- function(
  x,
  stream_id,
  polarity,
  call = rlang::caller_env()
) {
  if (!measure::is_measure_acquisition(x)) {
    cli::cli_abort(
      "{.arg x} must be an acquisition, such as one from {.fn measure_ms_collect}.",
      call = call
    )
  }
  scans <- x$scans[x$scans$ms_level %in% 1L, ]
  scans <- .choose_one(scans, "stream_id", stream_id, call)
  scans <- .choose_one(scans, "polarity", polarity, call)
  scans <- scans[scans$scan_status %in% "acquired", ]
  if (nrow(scans) == 0L) {
    cli::cli_abort("{.arg x} has no acquired MS1 scans to search.", call = call)
  }
  if (!all(scans$spectrum_type %in% "centroid")) {
    cli::cli_abort(
      c(
        "The MS1 scans must be marked as centroid spectra.",
        i = "Use {.fn measure_ms_centroid} on profile spectra.",
        i = "If the file doesn't say which they are, set {.arg spectrum_type} in {.fn measure_ms_open}."
      ),
      call = call
    )
  }
  scans <- scans[order(scans$retention_time), ]
  if (anyNA(scans$retention_time) || anyDuplicated(scans$retention_time)) {
    cli::cli_abort(
      "Each MS1 scan must have its own retention time.",
      call = call
    )
  }
  scans
}

.choose_one <- function(scans, column, value, call) {
  present <- unique(scans[[column]])
  if (is.null(value)) {
    if (length(present) > 1L) {
      cli::cli_abort(
        "Choose one {.arg {column}}. The MS1 scans have {.val {present}}.",
        call = call
      )
    }
    return(scans)
  }
  if (!rlang::is_string(value) || !value %in% present) {
    cli::cli_abort(
      "{.arg {column}} must be one of the values in the MS1 scans: {.val {present}}.",
      call = call
    )
  }
  scans[scans[[column]] %in% value, ]
}

# One vector of m/z and intensity over all scans, with m/z increasing in each.
#
# Each scan ends with a zero above every real m/z, for two reasons. The trace in
# centWave starts one point too early, at the last point of the scan before. If
# both belong to the same ion, it adds them together, so a run of one ion got
# nearly twice its height. And the matched filter fails on a scan without points.
.flatten_scans <- function(scans, margin = 1) {
  mz <- lapply(scans$.measures, `[[`, "location")
  intensity <- lapply(scans$.measures, `[[`, "value")
  scan <- rep(seq_along(mz), lengths(mz))
  mz <- as.numeric(unlist(mz))
  intensity <- as.numeric(unlist(intensity))
  keep <- which(is.finite(intensity) & intensity > 0)
  if (length(keep) == 0L) {
    return(NULL)
  }
  every <- seq_len(nrow(scans))
  scan <- c(scan[keep], every)
  mz <- c(mz[keep], rep(1.01 * max(mz[keep]) + margin, length(every)))
  intensity <- c(intensity[keep], numeric(length(every)))
  order <- order(scan, mz)
  list(
    mz = mz[order],
    int = intensity[order],
    scantime = scans$retention_time,
    valsPerSpect = tabulate(scan, length(every))
  )
}

.run_xcms <- function(method, points, settings, call = rlang::caller_env()) {
  none <- matrix(numeric(), 0L, length(.xcms_columns))
  colnames(none) <- .xcms_columns
  if (length(points$scantime) < 2L) {
    return(none)
  }
  search <- if (method == "centwave") {
    xcms::do_findChromPeaks_centWave
  } else {
    xcms::do_findChromPeaks_matchedFilter
  }
  found <- withCallingHandlers(
    rlang::exec(search, !!!points, !!!settings),
    message = function(cnd) rlang::cnd_muffle(cnd),
    warning = function(cnd) {
      text <- conditionMessage(cnd)
      if (startsWith(text, "No scales?")) {
        spacing <- signif(mean(diff(points$scantime)), 3)
        cli::cli_abort(
          c(
            "The scans are too far apart for peaks this narrow.",
            i = "The scans are {spacing} apart on average, and the widest {.arg peak_width} is {max(settings$peakwidth)}."
          ),
          call = call
        )
      }
      # Finding nothing is a result.
      if (grepl("^(No ROIs|No peaks|centWave: no peaks)", text)) {
        rlang::cnd_muffle(cnd)
      }
    }
  )
  if (nrow(found) == 0L) none else found[, .xcms_columns, drop = FALSE]
}

.xcms_columns <- c(
  "mz",
  "mzmin",
  "mzmax",
  "rt",
  "rtmin",
  "rtmax",
  "into",
  "maxo",
  "sn"
)

.feature_table <- function(found, scans, stream, source) {
  value <- function(name) unname(found[, name])
  count <- nrow(found)
  nearest <- vapply(
    value("rt"),
    function(time) which.min(abs(scans$retention_time - time)),
    integer(1)
  )
  tibble::tibble(
    run_id = rep(stream$injection_id, count),
    feature_id = sprintf("F%04d", seq_len(count)),
    location = value("rt"),
    start = value("rtmin"),
    end = value("rtmax"),
    width = value("rtmax") - value("rtmin"),
    mz = value("mz"),
    mz_min = value("mzmin"),
    mz_max = value("mzmax"),
    height = value("maxo"),
    area = value("into"),
    snr = value("sn"),
    scan_id = scans$scan_id[nearest],
    ms_spectrum = Map(
      function(mz, intensity) data.frame(mz = mz, intensity = intensity),
      value("mz"),
      value("maxo")
    ),
    polarity = rep(scans$polarity[[1L]], count),
    record_level = rep("ion_feature", count),
    source_id = rep(stream$source_id, count),
    source_sha256 = rep(source$source_sha256, count)
  )
}
