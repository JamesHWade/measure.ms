# An acquisition with one fragment scan per spectrum.
fragment_run <- function(
  spectra,
  precursor_mz,
  polarity = "positive",
  spectrum_type = "centroid"
) {
  id <- paste0("scan-", seq_along(spectra))
  x <- measure::measure_acquisition(
    measure::measure_record(
      samples = tibble::tibble(sample_id = "s"),
      injections = tibble::tibble(injection_id = "inj", sample_id = "s"),
      channels = tibble::tibble(channel_id = "ms")
    ),
    streams = tibble::tibble(
      stream_id = "ms2",
      injection_id = "inj",
      channel_id = "ms",
      kind = "ms",
      time_unit = "s",
      mz_unit = "m/z"
    ),
    scans = tibble::tibble(
      scan_id = id,
      stream_id = "ms2",
      scan_index = seq_along(spectra),
      scan_status = "acquired",
      retention_time = seq_along(spectra),
      polarity = polarity,
      ms_level = 2L,
      spectrum_type = spectrum_type,
      .measures = lapply(spectra, function(s) {
        measure::new_measure_tbl(s$mz, s$intensity)
      })
    )
  )
  measure::measure_set_ms_metadata(
    x,
    measure::measure_ms_metadata(
      precursors = tibble::tibble(scan_id = id, selected_ion_mz = precursor_mz)
    )
  )
}

peaks <- function(mz, intensity) data.frame(mz = mz, intensity = intensity)

reference <- function(spectra, precursor_mz, polarity = "positive") {
  tibble::tibble(
    spectrum_id = paste0("ref-", seq_along(spectra)),
    candidate_id = paste0("compound-", seq_along(spectra)),
    precursor_mz = precursor_mz,
    polarity = polarity,
    peaks = spectra
  )
}
