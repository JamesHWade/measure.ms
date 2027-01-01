#' Put the retention times of several runs on one axis
#'
#' Retention times drift from run to run. This function pairs features of the
#' same m/z between each run and a reference run, fits a smooth curve through the
#' differences in time, and uses the curve to place every feature on the time axis
#' of the reference.
#'
#' @param features The `features` tables of [measure_ms_features()] for two or
#'   more runs, combined with [rbind()]. The columns `run_id`, `feature_id`, `mz`
#'   and `location` are needed, and `polarity` is used if it is there.
#' @param reference The `run_id` whose times the others are moved to. `NULL` takes
#'   the run with the most features.
#' @param ... Not used. Name the arguments that follow.
#' @param tolerance How far apart in m/z two features of one ion may be.
#' @param tolerance_unit `"mz"`, or `"ppm"` of the reference m/z.
#' @param max_shift The largest drift to look for, in the time unit of `location`.
#'   Pairs further apart in time are not considered. Choose at least twice the
#'   drift you expect.
#' @param span The share of pairs that shape each point of the curve, from 0 to 1.
#'   A smaller value follows faster changes in drift but also more of the scatter.
#' @param min_pairs Stop if a run has fewer usable pairs than this.
#'
#' @details
#' A pair counts only if it is the one possible match for both features within
#' `tolerance` and `max_shift`. Isomers that elute close together therefore don't
#' count, and neither does an ion that is present all the time. If few pairs are
#' left, a smaller `max_shift` can help.
#'
#' The curve is a robust local regression, [stats::lowess()]. Pairs more than four
#' standard deviations from it are left out, and it is fitted again until the
#' choice of pairs is stable. The standard deviation is estimated from the median
#' distance. Before the first pair and after the last one, the shift stays the
#' same as at that pair. The curve never reverses the order in which a run's
#' features elute.
#'
#' Two unrelated runs also give pairs by chance. To see how many, the function
#' moves all times of a run by 20 different amounts beyond `max_shift`, with the
#' end of the run continuing at its start, and repeats the fit each time. It stops
#' unless the real run has more than twice as many pairs close to the curve as
#' the best of these. Close means within a tenth of `max_shift`. This needs runs
#' at least five times as long as `max_shift`.
#'
#' Alignment moves whole stretches of a run. It can't correct ions that drift
#' differently from others eluting at the same time.
#'
#' @return A list with:
#'   * `features`, the input with the column `predicted_location` added or replaced.
#'     It is the time on the axis of the reference run. `location` and the peak
#'     limits still refer to the original run.
#'   * `runs`, with one row per run: the number of `features` and `pairs`, how many
#'     pairs were `used`, how many are `close` to the curve and how many would be
#'     `close_by_chance`, the `median_shift` and `largest_shift` applied to the
#'     features, and the median distance in time between paired features `before`
#'     and `after` alignment. `before` and `after` cover the pairs used for the
#'     fit, so they are a little optimistic.
#'   * `pairs`, with one row per pair. `shift` is the value of the curve and
#'     `residual` is what it leaves. `used` is `FALSE` for pairs that were left out.
#'   * `processing`, a list with the settings.
#' @seealso [measure::measure_correspondence()], which tracks features across runs.
#'   It compares the aligned times in `predicted_location` when both features have
#'   one, so you can pass it `features` as returned.
#' @examples
#' # Two simulated runs of the same 40 ions. The second drifts by up to 6 s.
#' set.seed(1)
#' ions <- data.frame(mz = runif(40, 100, 900), time = sort(runif(40, 30, 570)))
#' drift <- function(time) 6 * sin(time / 300)
#' features <- rbind(
#'   data.frame(run_id = "a", mz = ions$mz, location = ions$time),
#'   data.frame(run_id = "b", mz = ions$mz, location = ions$time + drift(ions$time))
#' )
#' features$feature_id <- rep(sprintf("F%04d", 1:40), 2)
#' features$location <- features$location + rnorm(80, sd = 0.3)
#'
#' aligned <- measure_ms_align(
#'   features,
#'   reference = "a",
#'   tolerance = 0.005,
#'   max_shift = 15
#' )
#' aligned$runs
#'
#' plot(
#'   aligned$pairs$location,
#'   aligned$pairs$reference_location - aligned$pairs$location,
#'   xlab = "Retention time in run b (s)",
#'   ylab = "Shift to run a (s)",
#'   main = "Simulated drift, with the fitted curve"
#' )
#' lines(aligned$pairs$location, aligned$pairs$shift, col = "red")
#'
#' # Track the ions. The aligned times in `predicted_location` are compared.
#' tracked <- measure::measure_correspondence(
#'   transform(
#'     aligned$features,
#'     ms_spectrum = I(lapply(mz, function(mz) data.frame(mz = mz, intensity = 1)))
#'   ),
#'   rt_sigma = 1,
#'   rt_max_diff = 3,
#'   min_ms_cosine = 0.9,
#'   mz_tol = 0.005
#' )
#' nrow(tracked$tracks)
#' @export
measure_ms_align <- function(
  features,
  reference = NULL,
  ...,
  tolerance,
  tolerance_unit = c("mz", "ppm"),
  max_shift,
  span = 0.5,
  min_pairs = 10
) {
  rlang::check_dots_empty()
  tolerance_unit <- rlang::arg_match(tolerance_unit)
  .check_number(tolerance, "tolerance", positive = TRUE)
  .check_number(max_shift, "max_shift", positive = TRUE)
  .check_number(span, "span", most = 1, positive = TRUE)
  .check_number(min_pairs, "min_pairs", least = 4)
  .check_features(features)
  # The results are stored by run, so numbers and factors must become names.
  run_of <- as.character(features$run_id)
  run_ids <- unique(run_of)
  if (is.null(reference)) {
    reference <- run_ids[[which.max(table(factor(run_of, run_ids)))]]
  }
  reference <- as.character(reference)
  if (length(reference) != 1L || !reference %in% run_ids) {
    cli::cli_abort(
      "{.arg reference} must be one of the runs: {.val {run_ids}}."
    )
  }

  axis <- features[run_of == reference, ]
  features$predicted_location <- as.double(features$location)
  fits <- list()
  for (id in setdiff(run_ids, reference)) {
    rows <- which(run_of == id)
    run <- features[rows, ]
    pair <- function(run) {
      .pair_features(run, axis, tolerance, tolerance_unit, max_shift)
    }
    fit <- .align_run(run, pair, id, span, min_pairs, max_shift)
    features$predicted_location[rows] <- run$location + fit$shift(run$location)
    fits[[id]] <- fit
  }

  list(
    features = features,
    runs = .summarize_runs(features, fits, run_of, reference),
    pairs = do.call(rbind, unname(lapply(fits, `[[`, "pairs"))),
    processing = list(
      version = 1L,
      operation = "retention_alignment",
      package = "measure.ms",
      package_version = as.character(utils::packageVersion("measure.ms")),
      definition = paste(
        "location plus a robust local regression of the time difference between",
        "features that are the only match for each other"
      ),
      reference = reference,
      tolerance = tolerance,
      tolerance_unit = tolerance_unit,
      max_shift = max_shift,
      span = span,
      min_pairs = min_pairs,
      outlier_limit = .outlier_limit
    )
  )
}

# Pairs further from the curve than this many standard deviations are left out.
.outlier_limit <- 4

.check_features <- function(x, call = rlang::caller_env()) {
  needed <- c("run_id", "feature_id", "mz", "location")
  if (!is.data.frame(x) || !all(needed %in% names(x))) {
    cli::cli_abort(
      "{.arg features} must be a data frame with the columns {.field {needed}}.",
      call = call
    )
  }
  numbers <- c("mz", "location")
  complete <- all(vapply(
    numbers,
    function(name) is.numeric(x[[name]]) && all(is.finite(x[[name]])),
    logical(1)
  ))
  if (!complete || anyNA(x$run_id) || anyNA(x$feature_id)) {
    cli::cli_abort(
      "{.field {needed}} must be complete, and {.field {numbers}} must be numbers.",
      call = call
    )
  }
  if (anyDuplicated(x[c("run_id", "feature_id")])) {
    cli::cli_abort(
      "Each {.field feature_id} must occur once in its run.",
      call = call
    )
  }
  if (length(unique(x$run_id)) < 2L) {
    cli::cli_abort("{.arg features} must cover at least two runs.", call = call)
  }
}

# Pairs of features that are each other's only match.
.pair_features <- function(run, axis, tolerance, tolerance_unit, max_shift) {
  axis <- axis[order(axis$mz), ]
  width <- if (tolerance_unit == "ppm") {
    axis$mz * tolerance * 1e-6
  } else {
    rep(tolerance, nrow(axis))
  }
  # Search by m/z with the widest window, then check each pair.
  first <- findInterval(run$mz - max(width), axis$mz, left.open = TRUE) + 1L
  last <- findInterval(run$mz + max(width), axis$mz)
  count <- pmax(last - first + 1L, 0L)
  a <- rep(seq_len(nrow(run)), count)
  b <- sequence(count, first)
  same <- abs(run$mz[a] - axis$mz[b]) <= width[b] &
    abs(run$location[a] - axis$location[b]) <= max_shift
  if ("polarity" %in% names(run)) {
    opposite <- run$polarity[a] != axis$polarity[b]
    same <- same & !(opposite %in% TRUE)
  }
  a <- a[same]
  b <- b[same]
  alone <- !(a %in% a[duplicated(a)] | b %in% b[duplicated(b)])
  a <- a[alone]
  b <- b[alone]
  order <- order(run$location[a])
  a <- a[order]
  b <- b[order]
  tibble::tibble(
    run_id = run$run_id[a],
    feature_id = run$feature_id[a],
    reference_feature_id = axis$feature_id[b],
    mz = run$mz[a],
    location = run$location[a],
    reference_location = axis$location[b]
  )
}

# Fit the drift of one run, or stop if its pairs agree no better than by chance.
.align_run <- function(
  run,
  pair,
  id,
  span,
  min_pairs,
  max_shift,
  call = rlang::caller_env()
) {
  first <- min(run$location)
  length <- max(run$location) - first
  if (length < 5 * max_shift) {
    cli::cli_abort(
      "The features of run {.val {id}} must cover at least five times {.arg max_shift}.",
      call = call
    )
  }
  fit <- .fit_drift(pair(run), span, max_shift)
  if (sum(fit$pairs$used) < min_pairs) {
    cli::cli_abort(
      c(
        "Run {.val {id}} has too few pairs with the reference: {sum(fit$pairs$used)} of at least {min_pairs}.",
        i = "Check {.arg tolerance} and {.arg max_shift}, or choose another {.arg reference}."
      ),
      call = call
    )
  }
  moves <- seq(2 * max_shift, length - 2 * max_shift, length.out = 20L)
  chance <- vapply(
    moves,
    function(by) {
      moved <- run
      moved$location <- first + (run$location - first + by) %% length
      .fit_drift(pair(moved), span, max_shift)$close
    },
    integer(1)
  )
  fit$by_chance <- max(chance)
  if (fit$close <= 2L * fit$by_chance) {
    cli::cli_abort(
      c(
        "The pairs between run {.val {id}} and the reference don't agree on a drift.",
        x = "{fit$close} pair{?s} lie close to the curve, and up to {fit$by_chance} would by chance.",
        i = "The runs may be unrelated, or {.arg max_shift} may be too small for the drift."
      ),
      call = call
    )
  }
  fit
}

.fit_drift <- function(pairs, span, max_shift) {
  time <- pairs$location
  difference <- pairs$reference_location - time
  used <- rep(TRUE, length(time))
  if (length(time) < 4L) {
    pairs$shift <- rep(NA_real_, length(time))
    pairs$residual <- pairs$shift
    pairs$used <- used
    return(list(pairs = pairs, close = length(time)))
  }
  # The limit on repeats matters only if the choice of pairs goes in circles.
  for (i in seq_len(20L)) {
    shift <- .drift_curve(time[used], difference[used], span)
    residual <- difference - shift(time)
    spread <- 1.4826 * stats::median(abs(residual[used]))
    # Identical times leave no spread. Rounding must not exclude pairs then.
    near <- abs(residual) <= max(.outlier_limit * spread, 1e-6 * max_shift)
    if (identical(near, used)) {
      break
    }
    used <- near
  }
  pairs$shift <- shift(time)
  pairs$residual <- residual
  pairs$used <- used
  list(
    pairs = pairs,
    shift = shift,
    close = sum(abs(residual) <= max_shift / 10)
  )
}

# A function that gives the shift at any time.
.drift_curve <- function(time, difference, span) {
  smooth <- stats::lowess(time, difference, f = span)
  at <- unique(smooth$x)
  shift <- smooth$y[match(at, smooth$x)]
  # Where the curve would swap two times, give them the same one.
  aligned <- stats::isoreg(at, at + shift)$yf
  if (length(at) == 1L) {
    return(function(x) rep(shift, length(x)))
  }
  stats::approxfun(at, aligned - at, rule = 2)
}

.summarize_runs <- function(features, fits, run_of, reference) {
  shift <- features$predicted_location - features$location
  one <- function(id) {
    moved <- shift[run_of == id]
    found <- fits[[id]]
    row <- tibble::tibble(
      run_id = id,
      reference = id == reference,
      features = length(moved),
      pairs = NA_integer_,
      used = NA_integer_,
      close = NA_integer_,
      close_by_chance = NA_integer_,
      median_shift = stats::median(moved),
      largest_shift = moved[[which.max(abs(moved))]],
      before = NA_real_,
      after = NA_real_
    )
    if (!is.null(found)) {
      kept <- found$pairs[found$pairs$used, ]
      row$pairs <- nrow(found$pairs)
      row$used <- nrow(kept)
      row$close <- found$close
      row$close_by_chance <- found$by_chance
      row$before <- stats::median(abs(kept$reference_location - kept$location))
      row$after <- stats::median(abs(kept$residual))
    }
    row
  }
  do.call(rbind, lapply(unique(run_of), one))
}
