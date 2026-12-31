# CI sets MEASURE_MS_REQUIRE_BACKENDS so that a missing backend fails the check
# instead of skipping the tests that matter most.
skip_without <- function(package) {
  if (!identical(Sys.getenv("MEASURE_MS_REQUIRE_BACKENDS"), "true")) {
    testthat::skip_if_not_installed(package)
  }
}
skip_without_mzr <- function() skip_without("mzR")

example_run <- function(name) {
  measure_ms_open(system.file(
    "extdata",
    name,
    package = "measure.ms",
    mustWork = TRUE
  ))
}

collect <- function(run, ...) {
  measure_ms_collect(
    run,
    sample_id = "mix",
    injection_id = "inj-1",
    channel_id = "ms",
    stream_id = "ms",
    source_id = "file-1",
    ...
  )
}

# Values written by tools/fixtures/make_fixtures.py.
written_mz <- list(
  c(100, 100.01, 250.5),
  numeric(),
  c(80.05, 120.25),
  c(99.5, 199.25),
  c(250.4, 250.5, 250.6),
  150,
  60.5,
  c(100, 250.5)
)
written_intensity <- list(
  c(10, 20, 300),
  numeric(),
  c(40, 160),
  c(7, 70),
  c(50, 100, 50),
  15,
  5,
  c(12, 600)
)

# A copy of a file in which each `old` text is replaced by `new`. Every `old`
# must occur exactly once, so that a test can't pass on an unchanged file.
rewrite_file <- function(path, old, new, env = parent.frame()) {
  text <- readChar(path, file.size(path), useBytes = TRUE)
  for (i in seq_along(old)) {
    parts <- strsplit(text, old[[i]], fixed = TRUE)[[1L]]
    stopifnot(length(parts) == 2L)
    text <- paste(parts, collapse = new[[i]])
  }
  out <- withr::local_tempfile(
    fileext = paste0(".", tools::file_ext(path)),
    .local_envir = env
  )
  writeChar(text, out, eos = NULL, useBytes = TRUE)
  out
}
