# Compare measure_ms_features() with OpenMS on two measured runs of one sample.
# Needs uv.
#
#     Rscript tools/qualification/features_compare.R \
#       RUN1.mzML RUN2.mzML NARROWEST WIDEST MIN_HEIGHT
#
# Profile runs are turned into centroids first, and both programs get the same
# centroids. Peaks match if they are within 15 ppm and 3 seconds in the same run,
# or 5 seconds in the other run.
#
# OpenMS also returns stretches of steady background. So the comparison covers
# peaks of at least MIN_HEIGHT that the same program finds in both runs, and for
# OpenMS only those up to twice WIDEST with their top away from the ends.
#
# The limit is 80% in each direction. README.md explains how it was chosen.
limit <- 0.8

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 5L) {
  stop("Give two runs, the narrowest and widest peak width, and an intensity.")
}
if (!"measure.ms" %in% loadedNamespaces()) {
  library(measure.ms)
}
width <- as.numeric(arguments[3:4])
least <- as.numeric(arguments[[5]])

survey <- function(path) {
  run <- measure_ms_open(path)
  scans <- run$scans$scan_index[run$scans$ms_level == 1L]
  x <- measure_ms_collect(run, "s", "inj", "ms", "ms1", "file", scans = scans)
  if (any(x$scans$spectrum_type == "profile")) {
    x <- measure_ms_centroid(x, min_intensity = least / 100)
  }
  x
}
openms <- function(x) {
  input <- tempfile(fileext = ".csv")
  output <- tempfile(fileext = ".csv")
  spectra <- x$scans$.measures
  points <- data.frame(
    time = rep(x$scans$retention_time, vapply(spectra, nrow, integer(1))),
    mz = unlist(lapply(spectra, `[[`, "location")),
    intensity = unlist(lapply(spectra, `[[`, "value"))
  )
  utils::write.csv(points, input, row.names = FALSE)
  script <- "tools/qualification/features_oracle.py"
  status <- system2(
    "uv",
    c("run", script, input, output, 25, width[[1]], least),
    stdout = FALSE
  )
  stopifnot(status == 0L)
  utils::read.csv(output)
}
matched <- function(a, b, seconds) {
  vapply(
    seq_len(nrow(a)),
    function(i) {
      any(
        abs(b$mz / a$mz[[i]] - 1) < 15e-6 &
          abs(b$location - a$location[[i]]) <= seconds
      )
    },
    logical(1)
  )
}

runs <- lapply(arguments[1:2], survey)
ours <- lapply(runs, function(x) {
  measure_ms_features(x, width, min_height = least / 20)$features
})
theirs <- lapply(runs, openms)

passed <- TRUE
for (i in 1:2) {
  other <- 3L - i
  a <- ours[[i]][ours[[i]]$height >= least, ]
  a_repeats <- matched(a, ours[[other]], 5)
  a_found <- matched(a, theirs[[i]], 3)

  b <- theirs[[i]]
  b <- b[
    b$height >= least &
      b$end - b$start <= 2 * width[[2]] &
      b$location - b$start > 0.5 &
      b$end - b$location > 0.5,
  ]
  b_repeats <- matched(b, theirs[[other]], 5)
  b_found <- matched(b, ours[[i]], 3)
  cat(sprintf(
    paste0(
      "%s\n",
      "  Ours: %d, of which %d (%.1f%%) repeat. OpenMS finds %.1f%% of those.\n",
      "  OpenMS: %d, of which %d (%.1f%%) repeat. We find %.1f%% of those.\n"
    ),
    basename(arguments[[i]]),
    nrow(a),
    sum(a_repeats),
    100 * mean(a_repeats),
    100 * mean(a_found[a_repeats]),
    nrow(b),
    sum(b_repeats),
    100 * mean(b_repeats),
    100 * mean(b_found[b_repeats])
  ))
  passed <- passed &&
    mean(a_found[a_repeats]) >= limit &&
    mean(b_found[b_repeats]) >= limit
}
if (!passed) {
  quit(status = 1L)
}
