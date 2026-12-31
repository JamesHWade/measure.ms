# An acquisition with one MS1 scan per spectrum.
survey_run <- function(
  spectra,
  time,
  injection_id = "inj",
  polarity = "positive",
  spectrum_type = "centroid",
  time_unit = "s"
) {
  measure::measure_acquisition(
    measure::measure_record(
      samples = tibble::tibble(sample_id = "s"),
      injections = tibble::tibble(
        injection_id = injection_id,
        sample_id = "s"
      ),
      channels = tibble::tibble(channel_id = "ms"),
      sources = tibble::tibble(
        source_id = "file",
        source_name = "run.mzML",
        source_sha256 = strrep("a", 64)
      )
    ),
    streams = tibble::tibble(
      stream_id = "ms1",
      injection_id = injection_id,
      channel_id = "ms",
      source_id = "file",
      kind = "ms",
      time_unit = time_unit,
      mz_unit = "m/z"
    ),
    scans = tibble::tibble(
      scan_id = paste0("scan-", seq_along(spectra)),
      stream_id = "ms1",
      scan_index = seq_along(spectra),
      scan_status = "acquired",
      retention_time = time,
      polarity = polarity,
      ms_level = 1L,
      spectrum_type = spectrum_type,
      .measures = lapply(spectra, function(s) {
        measure::new_measure_tbl(s$mz, s$intensity)
      })
    )
  )
}

# Spectra for ions that elute as normal curves, with counting noise and `noise`
# random background points per scan. `ions` has the columns mz, time, sd and
# height. `scatter` is the m/z error in ppm.
elute <- function(ions, time, noise = 50, scatter = 3) {
  lapply(time, function(now) {
    count <- stats::rpois(
      nrow(ions),
      ions$height * exp(-((now - ions$time) / ions$sd)^2 / 2)
    )
    signal <- tapply(count, ions$mz, sum)
    signal <- signal[signal > 0]
    mz <- as.numeric(names(signal)) *
      (1 + stats::rnorm(length(signal), sd = scatter * 1e-6))
    spectrum <- data.frame(
      mz = c(mz, stats::runif(noise, 100, 900)),
      intensity = c(signal, stats::rexp(noise, 1 / 20))
    )
    spectrum[order(spectrum$mz), ]
  })
}
