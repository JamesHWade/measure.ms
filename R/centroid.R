#' Turn profile spectra into centroids
#'
#' Replace the points of each profile peak with one centroid. The result is a
#' new acquisition, and the one you pass in keeps its profile points.
#'
#' @param x A [measure::measure_acquisition()] with profile spectra, such as one
#'   from [measure_ms_collect()].
#' @param scans Values of `x$scans$scan_id` to convert. `NULL` converts every
#'   profile scan. Other scans are returned as they are.
#' @param min_intensity Leave out peaks whose tallest point is below this
#'   intensity. The other centroids stay the same.
#' @param valley Two neighboring maxima count as separate peaks if the signal
#'   between them falls below this fraction of the smaller one. Otherwise the
#'   dip is treated as noise and they give one centroid.
#'
#' @details
#' The m/z of a centroid is the mean of the points around the tallest one that
#' reach a quarter of its height, weighted by how far they rise above that level.
#' The points stop at the lowest one before a neighboring peak. The intensity is
#' the height of the tallest point, not the area.
#'
#' If a peak has a tail, its centroid lies toward the tail and away from the
#' tallest point. Two overlapping peaks pull each other's centroid closer.
#'
#' A gap in the sampling ends a peak, because some files leave out runs of zeros.
#' A gap is a step more than three times as wide as the median of the 11 steps
#' around it. Missing intensities count as zero.
#'
#' Peaks made of only a few ion counts often break into several centroids. Use
#' `min_intensity` to leave them out.
#'
#' Centroiding doesn't correct mass calibration or separate peaks that the
#' instrument did not resolve. If a run is available as centroids from the vendor's
#' software, compare the two before you rely on either.
#'
#' @return A [measure::measure_acquisition()] whose converted scans have the
#'   spectrum type `"centroid"`. `.source_rows` points to the tallest profile point
#'   of each peak, so you can find it in the original. A centroid is marked as
#'   saturated if any of its points was.
#'
#'   The [measure::measure_parser()] declaration records the settings under
#'   `assumptions`, which stay with the data when you save it.
#' @examples
#' # A simulated profile peak at m/z 100.
#' mz <- seq(99.95, 100.05, by = 0.002)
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
#'     scan_id = "scan-1",
#'     stream_id = "ms1",
#'     scan_index = 1L,
#'     scan_status = "acquired",
#'     retention_time = 60,
#'     polarity = "positive",
#'     ms_level = 1L,
#'     spectrum_type = "profile",
#'     .measures = list(
#'       measure::new_measure_tbl(mz, 1000 * exp(-((mz - 100) / 0.006)^2))
#'     )
#'   )
#' )
#' centroid <- measure_ms_centroid(x)$scans$.measures[[1]]
#' centroid
#'
#' profile <- x$scans$.measures[[1]]
#' plot(
#'   profile$location,
#'   profile$value,
#'   type = "o",
#'   xlab = "m/z",
#'   ylab = "Intensity (counts)",
#'   main = "One simulated profile peak and its centroid"
#' )
#' segments(centroid$location, 0, y1 = centroid$value, col = "red", lwd = 2)
#' @export
measure_ms_centroid <- function(
  x,
  scans = NULL,
  min_intensity = 0,
  valley = 0.5
) {
  .check_number(min_intensity, "min_intensity")
  .check_number(valley, "valley", most = 1)
  if (!measure::is_measure_acquisition(x)) {
    cli::cli_abort(
      "{.arg x} must be an acquisition, such as one from {.fn measure_ms_collect}."
    )
  }
  profile <- x$scans$spectrum_type %in% "profile"
  if (is.null(scans)) {
    rows <- which(profile)
    if (length(rows) == 0L) {
      cli::cli_abort("{.arg x} has no scans marked as profile spectra.")
    }
  } else {
    rows <- match(scans, x$scans$scan_id)
    if (length(rows) == 0L || anyNA(rows) || anyDuplicated(rows)) {
      cli::cli_abort(
        "{.arg scans} must be different values of {.code x$scans$scan_id}."
      )
    }
    if (!all(profile[rows])) {
      cli::cli_abort("Every scan in {.arg scans} must be a profile spectrum.")
    }
  }

  for (row in rows) {
    spectrum <- x$scans$.measures[[row]]
    if (is.unsorted(spectrum$location)) {
      cli::cli_abort(
        "The m/z values of scan {.val {x$scans$scan_id[[row]]}} must increase."
      )
    }
    picked <- .pick_peaks(
      spectrum$location,
      spectrum$value,
      min_intensity,
      valley
    )
    x$scans$.measures[[row]] <- measure::new_measure_tbl(
      picked$mz,
      picked$intensity
    )
    x$scans$.source_rows[[row]] <- x$scans$.source_rows[[row]][picked$apex]
    x$scans$.saturated[[row]] <- .any_in_ranges(
      x$scans$.saturated[[row]],
      picked$first,
      picked$last
    )
  }
  x$scans$spectrum_type[rows] <- "centroid"

  .declare_centroids(x, length(rows), min_intensity, valley)
}

.declare_centroids <- function(x, count, min_intensity, valley) {
  version <- as.character(utils::packageVersion("measure.ms"))
  added <- c(
    sprintf(
      paste(
        "Centroids calculated from profile points in %d scans by measure.ms %s",
        "with min_intensity %s, valley %s and height fraction %s"
      ),
      count,
      version,
      format(min_intensity),
      format(valley),
      format(.centroid_height)
    ),
    "Source rows of calculated centroids point to the tallest profile point"
  )
  declaration <- measure::measure_parser(x)
  if (is.null(declaration)) {
    declaration <- measure::measure_parser_declaration(
      parser_name = "measure_ms_centroid",
      parser_version = version,
      source_format = "measure_acquisition",
      profile = "measure-acquisition",
      assumptions = added
    )
  } else {
    declaration$assumptions <- c(declaration$assumptions, added)
  }
  measure::measure_set_parser(x, declaration)
}

# Points below this fraction of a peak's height don't count toward its m/z.
.centroid_height <- 0.25

# Find peaks in one spectrum. `apex`, `first` and `last` are positions in the
# input.
.pick_peaks <- function(mz, intensity, min_intensity, valley) {
  none <- list(
    mz = numeric(),
    intensity = numeric(),
    apex = integer(),
    first = integer(),
    last = integer()
  )
  n <- length(mz)
  intensity[!is.finite(intensity) | intensity < 0] <- 0
  if (n == 0L || all(intensity == 0)) {
    return(none)
  }
  # Put a zero in each gap, so that no peak crosses one.
  step <- diff(mz)
  gap <- which(step > 3 * .usual_step(step))
  place <- c(seq_len(n), gap + 0.5)
  order <- order(place)
  original <- c(seq_len(n), rep(NA_integer_, length(gap)))[order]
  height <- c(intensity, rep(0, length(gap)))[order]
  size <- length(height)

  # A maximum is higher than the last different value and the next one. Use the
  # middle of a flat top.
  runs <- rle(height)
  end <- cumsum(runs$lengths)
  start <- end - runs$lengths + 1L
  before <- c(0, runs$values[-length(runs$values)])
  after <- c(runs$values[-1L], 0)
  top <- which(runs$values > before & runs$values > after)
  apex <- (start[top] + end[top]) %/% 2L

  apex <- .drop_shallow(apex, height, valley)

  # Widen each peak until the signal falls below a quarter of its height or
  # reaches the lowest point before the next peak. Weak peaks are left out only
  # after they have set these limits, so that no neighbor takes their points.
  low <- .lowest_between(apex, height)
  tall <- height[apex] >= min_intensity
  if (!any(tall)) {
    return(none)
  }
  apex <- apex[tall]
  left_limit <- c(1L, low)[tall]
  right_limit <- c(low, size)[tall]
  floor <- .centroid_height * height[apex]
  first <- .widen(apex, height, floor, left_limit, -1L)
  last <- .widen(apex, height, floor, right_limit, 1L)

  count <- last - first + 1L
  member <- sequence(count, first)
  peak <- rep(seq_along(apex), count)
  # Work relative to the apex to keep rounding error out of the mean.
  center <- mz[original[apex]]
  offset <- mz[original[member]] - center[peak]
  # The weight falls to zero at the edge, so the result doesn't jump when a point
  # crosses the limit.
  weight <- height[member] - floor[peak]
  mean <- rowsum(cbind(weight * offset, weight), peak, reorder = FALSE)
  list(
    mz = center + unname(mean[, 1L] / mean[, 2L]),
    intensity = height[apex],
    apex = original[apex],
    first = original[first],
    last = original[last]
  )
}

# The median of the 11 steps around each one. A single odd step or an isolated
# point between two gaps doesn't change it.
.usual_step <- function(step) {
  width <- min(11L, length(step) - (length(step) + 1L) %% 2L)
  if (width < 3L) {
    return(rep(stats::median(step), length(step)))
  }
  as.numeric(stats::runmed(step, width, endrule = "constant"))
}

# Remove maxima that rise too little above the dip beside them, smallest first
# within each neighborhood, until every dip is deep enough.
.drop_shallow <- function(apex, height, valley) {
  while (length(apex) > 1L) {
    low <- height[.lowest_between(apex, height)]
    top <- height[apex]
    smaller <- pmin(top[-length(top)], top[-1L])
    shallow <- which(low >= valley * smaller & low > 0)
    if (length(shallow) == 0L) {
      break
    }
    # Drop the smaller peak of each pair, unless a neighboring pair has a
    # shallower dip, which goes first.
    depth <- rep(Inf, length(low))
    depth[shallow] <- smaller[shallow] - low[shallow]
    first <- depth <= c(Inf, depth[-length(depth)]) &
      depth < c(depth[-1L], Inf) &
      is.finite(depth)
    pair <- which(first)
    apex <- apex[-ifelse(top[pair] < top[pair + 1L], pair, pair + 1L)]
  }
  apex
}

# Position of the lowest point between each pair of neighboring maxima.
.lowest_between <- function(apex, height) {
  if (length(apex) < 2L) {
    return(integer())
  }
  inside <- seq.int(apex[[1L]], apex[[length(apex)]] - 1L)
  pair <- findInterval(inside, apex)
  order <- order(pair, height[inside])
  inside[order][!duplicated(pair[order])]
}

.widen <- function(apex, height, floor, limit, by) {
  edge <- apex
  active <- seq_along(apex)
  while (length(active) > 0L) {
    active <- active[edge[active] != limit[active]]
    ahead <- edge[active] + by
    keep <- height[ahead] >= floor[active] & height[ahead] > 0
    active <- active[keep]
    edge[active] <- ahead[keep]
  }
  edge
}

.any_in_ranges <- function(x, first, last) {
  if (length(first) == 0L) {
    return(logical())
  }
  yes <- c(0L, cumsum(x %in% TRUE))
  unknown <- c(0L, cumsum(is.na(x)))
  any_yes <- yes[last + 1L] > yes[first]
  any_unknown <- unknown[last + 1L] > unknown[first]
  ifelse(any_yes, TRUE, ifelse(any_unknown, NA, FALSE))
}
