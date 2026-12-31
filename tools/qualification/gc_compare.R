# Compare matched filtering with PyMassSpec on a measured GC-MS run. Needs uv.
#
#     Rscript tools/qualification/gc_compare.R RUN.cdf PEAK_WIDTH MIN_HEIGHT
#
# PyMassSpec lists every moment when several ions reach a maximum together, even
# if they barely move. So the comparison covers ions that reach three times their
# median within 15 seconds. A PyMassSpec peak counts as found if
# measure_ms_features() has at least three of its rising ions within 1.5 seconds.
#
# The limit is 90% of the peaks. README.md has the results.
limit <- 0.9

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 3L) {
  stop("Give one GC-MS run, a peak width and an intensity.")
}
if (!"measure.ms" %in% loadedNamespaces()) {
  library(measure.ms)
}
least <- as.numeric(arguments[[3]])
output <- tempfile(fileext = ".csv")
status <- system2(
  "uv",
  c("run", "tools/qualification/gc_oracle.py", arguments[[1]], output, least)
)
stopifnot(status == 0L)
theirs <- utils::read.csv(output)

run <- measure_ms_open(arguments[[1]])
x <- measure_ms_collect(run, "sample", "injection", "ms", "ms1", "file")
features <- measure_ms_features(
  x,
  peak_width = as.numeric(arguments[[2]]),
  method = "matched_filter",
  bin_width = 0.25,
  min_height = least
)$features

# Intensity by whole m/z and scan.
points <- x$scans$.measures
mz <- unlist(lapply(points, `[[`, "location"))
scan <- rep(seq_along(points), vapply(points, nrow, integer(1)))
mass <- round(mz)
ions <- sort(unique(mass))
level <- matrix(0, length(ions), length(points))
sums <- rowsum(unlist(lapply(points, `[[`, "value")), paste(mass, scan))
place <- matrix(as.numeric(unlist(strsplit(rownames(sums), " "))), nrow = 2L)
level[cbind(match(place[1, ], ions), place[2, ])] <- sums

time <- x$scans$retention_time
rises <- mapply(
  function(mz, location, height) {
    around <- level[match(round(mz), ions), abs(time - location) <= 15]
    height >= 3 * stats::median(around)
  },
  theirs$mz,
  theirs$location,
  theirs$height
)
found <- mapply(
  function(mz, location) {
    any(
      abs(features$mz - mz) < 0.6 & abs(features$location - location) <= 1.5
    )
  },
  theirs$mz,
  theirs$location
)
rising <- tapply(rises, theirs$location, sum)
matched <- tapply(rises & found, theirs$location, sum)
clear <- rising >= 3L
cat(sprintf(
  "PyMassSpec: %d peaks, %d with three rising ions. We find %.1f%% of those, and %.1f%% of their %d rising ions.\n",
  length(rising),
  sum(clear),
  100 * mean(matched[clear] >= 3L),
  100 * sum(matched[clear]) / sum(rising[clear]),
  sum(rising[clear])
))
missed <- names(which(clear & matched < 3L))
if (length(missed) > 0L) {
  cat("Not found, by time in seconds:", missed, "\n")
}
if (mean(matched[clear] >= 3L) < limit) {
  quit(status = 1L)
}
