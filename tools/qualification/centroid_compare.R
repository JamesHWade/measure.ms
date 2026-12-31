# Compare measure_ms_centroid() with OpenMS on a measured profile run. Needs uv.
#
#     Rscript tools/qualification/centroid_compare.R RUN.mzML MIN_INTENSITY
#
# Counts the peaks of at least MIN_INTENSITY that both programs find within 0.003
# m/z, about two sampling steps in the runs used here. An OpenMS peak that is
# missing is excused if the signal between it and our peak never falls below half
# its height, because measure_ms_centroid() joins such peaks on purpose.
#
# The limit is 97% in each direction. README.md explains why the first limits,
# which also covered the difference in m/z, were replaced.
limit <- 0.97
near <- 0.003

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 2L) {
  stop("Give one profile run and an intensity.")
}
if (!"measure.ms" %in% loadedNamespaces()) {
  library(measure.ms)
}
least <- as.numeric(arguments[[2]])
output <- tempfile(fileext = ".csv")
status <- system2(
  "uv",
  c(
    "run",
    "tools/qualification/centroid_oracle.py",
    arguments[[1]],
    output,
    least / 2
  )
)
stopifnot(status == 0L)
theirs <- utils::read.csv(output)

run <- measure_ms_open(arguments[[1]])
profile <- measure_ms_collect(run, "sample", "injection", "ms", "ms1", "file")
picked <- measure_ms_centroid(
  profile,
  min_intensity = least / 2
)$scans$.measures
ours <- data.frame(
  scan = rep(seq_along(picked), vapply(picked, nrow, integer(1))),
  mz = unlist(lapply(picked, `[[`, "location")),
  intensity = unlist(lapply(picked, `[[`, "value"))
)

# m/z from each peak in `a` to the nearest in `b`. Scans are placed far apart on
# one axis, so that one search covers them all.
nearest <- function(a, b) {
  place <- function(d) d$scan * 1e5 + d$mz
  at <- place(a)
  among <- sort(place(b))
  low <- pmax(findInterval(at, among), 1L)
  high <- pmin(low + 1L, length(among))
  below <- among[low] - at
  above <- among[high] - at
  ifelse(abs(below) <= abs(above), below, above)
}
tall <- function(peaks) peaks[peaks$intensity >= least, ]

a <- tall(ours)
off <- nearest(a, theirs)
found <- abs(off) <= near
cat(sprintf(
  "Ours: %d peaks, %.1f%% also in OpenMS. OpenMS puts the middle one %.5f m/z lower.\n",
  nrow(a),
  100 * mean(found),
  -stats::median(off[found])
))

b <- tall(theirs)
gap <- nearest(b, ours)
same <- abs(gap) <= near
joined <- !same
for (k in which(!same)) {
  scan <- profile$scans$.measures[[b$scan[[k]]]]
  ends <- range(b$mz[[k]], b$mz[[k]] + gap[[k]])
  between <- scan$value[scan$location >= ends[[1]] & scan$location <= ends[[2]]]
  joined[[k]] <- length(between) > 0L && min(between) >= b$intensity[[k]] / 2
}
cat(sprintf(
  "OpenMS: %d peaks, %.1f%% also in ours, and %.1f%% joined to a larger neighbor.\n",
  nrow(b),
  100 * mean(same),
  100 * mean(joined)
))
if (mean(found) < limit || mean(same | joined) < limit) {
  quit(status = 1L)
}
