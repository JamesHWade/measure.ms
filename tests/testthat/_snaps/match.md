# unusable input is refused

    Code
      measure_ms_match(library, library, tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! `x` must be an acquisition, such as one from `measure_ms_collect()`.
    Code
      measure_ms_match(x, library[1:4], tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! `library` must be a data frame with spectrum_id, candidate_id, precursor_mz, polarity, and peaks.
    Code
      measure_ms_match(x, library[c(1, 1), ], tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! Each spectrum_id in `library` must be unique.
    Code
      measure_ms_match(x, bad("rank", 1), tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! `library` has columns that this function creates: rank.
    Code
      measure_ms_match(x, bad("candidate_id", ""), tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! Each candidate_id in `library` must be text that is not blank.
    Code
      measure_ms_match(x, bad("polarity", "pos"), tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! Each polarity in `library` must be "positive" or "negative".
    Code
      measure_ms_match(x, bad("precursor_mz", NA_real_), tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! Each precursor_mz in `library` must be a positive number.
    Code
      measure_ms_match(x, bad("peaks", list(data.frame(mz = 1))), tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! Cannot use the peaks of library spectrum "ref-1".
      i They need numeric mz and intensity columns, with positive m/z and no missing values.
    Code
      measure_ms_match(x, library, tolerance = -1)
    Condition
      Error in `measure_ms_match()`:
      ! `tolerance` must be one number that is at least 0.
    Code
      measure_ms_match(x, library, tolerance = 0.01, min_intensity = 2)
    Condition
      Error in `measure_ms_match()`:
      ! `min_intensity` must be one number from 0 to 1.
    Code
      measure_ms_match(x, library, tolerance = 0.01, scans = "scan-9")
    Condition
      Error in `measure_ms_match()`:
      ! `scans` must be different values of `x$scans$scan_id`.
    Code
      measure_ms_match(fragment_run(list(spectrum), 100, spectrum_type = "profile"),
      library, tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! Every scan must be a centroid spectrum.
      i Use `scans` to leave out the others.
    Code
      measure_ms_match(fragment_run(list(spectrum), 100, polarity = NA_character_),
      library, tolerance = 0.01)
    Condition
      Error in `measure_ms_match()`:
      ! Every scan must state its polarity.
      i If you know it, give it to `measure_ms_open()`.

