# Compare measure_ms_match() with matchms on measured fragment spectra. Needs uv.
#
#     Rscript tools/qualification/spectra_compare.R RUN.mzML
#
# Takes 120 fragment scans with at least 8 peaks, scores each against all of
# them, and compares every score. The limit is 1e-9, set before the first run.
limit <- 1e-9

path <- commandArgs(trailingOnly = TRUE)
if (length(path) != 1L) {
  stop("Give one run with centroid fragment scans.")
}
if (!"measure.ms" %in% loadedNamespaces()) {
  library(measure.ms)
}
run <- measure_ms_open(path)
x <- measure_ms_collect(
  run,
  sample_id = "sample",
  injection_id = "injection",
  channel_id = "ms",
  stream_id = "ms2",
  source_id = "file",
  scans = run$scans$scan_index[run$scans$ms_level %in% 2]
)
precursors <- measure::measure_get_ms_metadata(x)$precursors
precursor <- precursors$selected_ion_mz[
  match(x$scans$scan_id, precursors$scan_id)
]
rich <- vapply(x$scans$.measures, function(s) sum(s$value > 0) >= 8, logical(1))
usable <- which(rich & !is.na(precursor))
set.seed(1)
chosen <- sort(sample(usable, min(120, length(usable))))
spectra <- lapply(x$scans$.measures[chosen], function(s) {
  s <- s[s$value > 0, ]
  data.frame(mz = s$location, intensity = s$value)
})
library <- tibble::tibble(
  spectrum_id = as.character(seq_along(chosen)),
  candidate_id = spectrum_id,
  precursor_mz = precursor[chosen],
  polarity = x$scans$polarity[chosen],
  peaks = spectra
)

source <- tempfile(fileext = ".json")
jsonlite::write_json(
  lapply(seq_along(chosen), function(i) {
    list(
      precursor_mz = jsonlite::unbox(precursor[chosen[i]]),
      mz = spectra[[i]]$mz,
      intensity = spectra[[i]]$intensity
    )
  }),
  source,
  digits = NA
)
types <- c("cosine", "modified_cosine", "neutral_loss")
ok <- TRUE
for (tolerance in c(0.005, 0.05)) {
  output <- tempfile(fileext = ".csv")
  status <- system2(
    "uv",
    c("run", "tools/qualification/spectra_oracle.py", source, output, tolerance)
  )
  stopifnot(status == 0L)
  other <- utils::read.csv(output)
  for (type in types) {
    theirs <- other[other$type == type, ]
    ours <- measure_ms_match(
      x,
      library,
      type,
      tolerance = tolerance,
      scans = x$scans$scan_id[chosen],
      max_candidates = Inf
    )$candidates
    at <- match(
      paste(theirs$scan, theirs$reference),
      paste(match(ours$scan_id, x$scans$scan_id[chosen]), ours$spectrum_id)
    )
    score <- ifelse(is.na(at), 0, ours$score[at])
    peaks <- ifelse(is.na(at), 0L, ours$matched_peaks[at])
    worst <- max(abs(score - theirs$score))
    ok <- ok && worst <= limit
    cat(sprintf(
      "%-16s tolerance %.3f: %5d of %d pairs share peaks, largest difference %.1e, %d peak counts differ\n",
      type,
      tolerance,
      sum(theirs$score > 0),
      nrow(theirs),
      worst,
      sum(peaks != theirs$matched_peaks)
    ))
  }
}
if (!ok) {
  quit(status = 1L)
}
