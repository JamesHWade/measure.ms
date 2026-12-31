# Compare measure_ms_align() with the obiwarp method of xcms on measured runs.
#
#     Rscript tools/qualification/align_compare.R \
#       METHOD PEAK_WIDTH MIN_HEIGHT TOLERANCE MAX_SHIFT RUN1 RUN2 ...
#
# METHOD and PEAK_WIDTH go to measure_ms_features(). Write two widths as 20,80.
# RUN1 is the reference for both methods.
#
# The two methods share no step after the scans are read. measure_ms_align()
# pairs detected features. Obiwarp finds no features and compares whole spectra
# along the run.
#
# Neither shift is the truth, so a third measurement decides. For each pair of
# features, the ion's traces in the two runs are moved against each other until
# they correlate best. Pairs whose traces don't reach 0.95 are not counted. The
# error of a method is the median distance between its shift and that lag.
# measure_ms_align() is judged only on pairs that were left out of the fit, a
# fifth of them at a time.
#
# In every run, the error may be at most one scan larger than that of obiwarp.
# Reversing the times of a run must make measure_ms_align() stop.
limit <- 1

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 7L) {
  stop("Give a method, a peak width, a height, a tolerance, a shift, two runs.")
}
if (!"measure.ms" %in% loadedNamespaces()) {
  library(measure.ms)
}
method <- arguments[[1]]
width <- as.numeric(strsplit(arguments[[2]], ",")[[1]])
least <- as.numeric(arguments[[3]])
tolerance <- as.numeric(arguments[[4]])
max_shift <- as.numeric(arguments[[5]])
paths <- arguments[-(1:5)]
ids <- tools::file_path_sans_ext(basename(paths))

runs <- lapply(seq_along(paths), function(i) {
  run <- measure_ms_open(paths[[i]])
  scans <- run$scans$scan_index[run$scans$ms_level == 1L]
  measure_ms_collect(run, ids[[i]], ids[[i]], "ms", "ms1", "file", scans)
})
names(runs) <- ids
features <- lapply(ids, function(id) {
  found <- measure_ms_features(
    runs[[id]],
    peak_width = width,
    method = method,
    min_height = least
  )$features
  found$run_id <- rep(id, nrow(found))
  found
})
features <- do.call(rbind, features)
align <- function(x) {
  measure_ms_align(
    x,
    reference = ids[[1]],
    tolerance = tolerance,
    max_shift = max_shift
  )
}
aligned <- align(features)

experiment <- MsExperiment::readMsExperiment(
  paths,
  sampleData = data.frame(run = ids)
)
warped <- xcms::adjustRtime(
  experiment,
  xcms::ObiwarpParam(binSize = 0.6, centerSample = 1L)
)
time <- split(xcms::rtime(warped, adjusted = FALSE), xcms::fromFile(warped))
shift <- split(xcms::rtime(warped, adjusted = TRUE), xcms::fromFile(warped))
shift <- Map(`-`, shift, time)

# The trace of one ion around a time, at even steps.
trace <- function(id, mz, grid) {
  scans <- runs[[id]]$scans
  rows <- which(
    scans$retention_time >= min(grid) & scans$retention_time <= max(grid)
  )
  value <- vapply(
    scans$.measures[rows],
    function(x) sum(x$value[abs(x$location - mz) <= tolerance]),
    numeric(1)
  )
  if (length(rows) < 10L || stats::sd(value) == 0) {
    return(rep(NA_real_, length(grid)))
  }
  stats::approx(scans$retention_time[rows], value, grid, rule = 2)$y
}
lag <- function(id, mz, time, step) {
  wide <- ceiling(max_shift / step)
  grid <- time + step * seq(-2L * wide, 2L * wide)
  reference <- trace(ids[[1]], mz, grid)
  middle <- seq(wide + 1L, 3L * wide + 1L)
  value <- trace(id, mz, grid)[middle]
  if (anyNA(c(reference, value)) || stats::sd(value) == 0) {
    return(NA_real_)
  }
  offsets <- seq(-wide, wide)
  agreement <- vapply(
    offsets,
    function(offset) {
      moved <- reference[middle + offset]
      if (stats::sd(moved) == 0) 0 else stats::cor(value, moved)
    },
    numeric(1)
  )
  best <- which.max(agreement)
  if (agreement[[best]] < 0.95) NA_real_ else offsets[[best]] * step
}
# The shift for every fifth pair, from a fit without those pairs.
held_out <- function(id, pairs) {
  fold <- rep_len(1:5, nrow(pairs))
  moved <- numeric(nrow(pairs))
  for (k in 1:5) {
    out <- features$run_id == id &
      features$feature_id %in% pairs$feature_id[fold == k]
    fit <- align(features[!out, ])$pairs
    fit <- fit[fit$run_id == id, ]
    moved[fold == k] <- stats::approx(
      fit$location,
      fit$shift,
      pairs$location[fold == k],
      rule = 2,
      ties = "ordered"
    )$y
  }
  moved
}

rows <- lapply(seq_along(ids)[-1], function(i) {
  id <- ids[[i]]
  scan <- stats::median(diff(time[[i]]))
  pairs <- aligned$pairs[aligned$pairs$run_id == id, ]
  mine <- held_out(id, pairs)
  # At most 300 pairs, spread over the run, keep the script fast.
  few <- unique(round(seq(1, nrow(pairs), length.out = min(300, nrow(pairs)))))
  pairs <- pairs[few, ]
  theirs <- stats::approx(time[[i]], shift[[i]], pairs$location, rule = 2)$y
  measured <- mapply(lag, id, pairs$mz, pairs$location, step = scan / 3)
  error <- function(x) {
    round(stats::median(abs(measured - x), na.rm = TRUE) / scan, 2)
  }
  all <- aligned$features[aligned$features$run_id == id, ]
  apart <- all$predicted_location -
    all$location -
    stats::approx(time[[i]], shift[[i]], all$location, rule = 2)$y

  reversed <- features
  own <- reversed$run_id == id
  reversed$location[own] <- sum(range(features$location[own])) -
    features$location[own]
  data.frame(
    run = id,
    features = nrow(all),
    pairs = sum(!is.na(measured)),
    unaligned = error(0),
    measure.ms = error(mine[few]),
    obiwarp = error(theirs),
    apart = round(stats::median(abs(apart)) / scan, 2),
    refused = inherits(try(align(reversed), silent = TRUE), "try-error")
  )
})
result <- do.call(rbind, rows)
cat("Errors in scans of", round(stats::median(diff(time[[2]])), 3), "s\n")
print(result, row.names = FALSE)
stopifnot(
  result$measure.ms <= result$obiwarp + limit,
  result$refused
)
