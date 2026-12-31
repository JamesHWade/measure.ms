# CI sets MEASURE_MS_REQUIRE_MZR so that a missing backend fails the check
# instead of skipping the tests that matter most.
skip_without_mzr <- function() {
  if (!identical(Sys.getenv("MEASURE_MS_REQUIRE_MZR"), "true")) {
    testthat::skip_if_not_installed("mzR")
  }
}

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
