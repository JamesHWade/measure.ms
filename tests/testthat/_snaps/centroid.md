# input that cannot be centroided is refused

    Code
      measure_ms_centroid(spectrum)
    Condition
      Error in `measure_ms_centroid()`:
      ! `x` must be an acquisition, such as one from `measure_ms_collect()`.
    Code
      measure_ms_centroid(x)
    Condition
      Error in `measure_ms_centroid()`:
      ! `x` has no scans marked as profile spectra.
    Code
      measure_ms_centroid(x, scans = "scan-1")
    Condition
      Error in `measure_ms_centroid()`:
      ! Every scan in `scans` must be a profile spectrum.
    Code
      measure_ms_centroid(profile, scans = "scan-9")
    Condition
      Error in `measure_ms_centroid()`:
      ! `scans` must be different values of `x$scans$scan_id`.
    Code
      measure_ms_centroid(profile, valley = 2)
    Condition
      Error in `measure_ms_centroid()`:
      ! `valley` must be one number from 0 to 1.
    Code
      measure_ms_centroid(profile, min_intensity = NA)
    Condition
      Error in `measure_ms_centroid()`:
      ! `min_intensity` must be one number that is at least 0.
    Code
      measure_ms_centroid(reversed)
    Condition
      Error in `measure_ms_centroid()`:
      ! The m/z values of scan "scan-1" must increase.

