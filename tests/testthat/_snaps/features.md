# the scans to search must be clear

    Code
      measure_ms_features(x$scans, c(4, 16))
    Condition
      Error in `measure_ms_features()`:
      ! `x` must be an acquisition, such as one from `measure_ms_collect()`.
    Code
      measure_ms_features(both, c(4, 16))
    Condition
      Error in `measure_ms_features()`:
      ! Choose one `polarity`. The MS1 scans have "positive" and "negative".
    Code
      measure_ms_features(x, c(4, 16), polarity = "negative")
    Condition
      Error in `measure_ms_features()`:
      ! `polarity` must be one of the values in the MS1 scans: "positive".
    Code
      measure_ms_features(x, c(4, 16), stream_id = "ms2")
    Condition
      Error in `measure_ms_features()`:
      ! `stream_id` must be one of the values in the MS1 scans: "ms1".
    Code
      measure_ms_features(profile, c(4, 16))
    Condition
      Error in `measure_ms_features()`:
      ! The MS1 scans must be marked as centroid spectra.
      i Use `measure_ms_centroid()` on profile spectra.
      i If the file doesn't say which they are, set `spectrum_type` in `measure_ms_open()`.
    Code
      measure_ms_features(fragments, c(4, 16))
    Condition
      Error in `measure_ms_features()`:
      ! `x` has no acquired MS1 scans to search.
    Code
      measure_ms_features(repeated, c(4, 16))
    Condition
      Error in `measure_ms_features()`:
      ! Each MS1 scan must have its own retention time.

# settings are checked

    Code
      measure_ms_features(x, 6)
    Condition
      Error in `measure_ms_features()`:
      ! `peak_width` must be the narrowest and the widest base width, such as `c(5, 20)`.
    Code
      measure_ms_features(x, c(16, 4))
    Condition
      Error in `measure_ms_features()`:
      ! `peak_width` must be the narrowest and the widest base width, such as `c(5, 20)`.
    Code
      measure_ms_features(x, c(4, 16), "matched_filter")
    Condition
      Error in `measure_ms_features()`:
      ! `peak_width` must be one typical base width, such as `6`.
    Code
      measure_ms_features(x, c(4, 16), bin_width = 0.1)
    Condition
      Error in `measure_ms_features()`:
      ! `bin_width` can't be used with `method = "centwave"`.
    Code
      measure_ms_features(x, 6, "matched_filter", ppm = 10, min_points = 4)
    Condition
      Error in `measure_ms_features()`:
      ! `ppm` and `min_points` can't be used with `method = "matched_filter"`.
    Code
      measure_ms_features(x, c(4, 16), "centwave", 10)
    Condition
      Error in `measure_ms_features()`:
      ! `...` must be empty.
      x Problematic argument:
      * ..1 = 10
      i Did you forget to name an argument?
    Code
      measure_ms_features(x, c(4, 16), ppm = 0)
    Condition
      Error in `measure_ms_features()`:
      ! `ppm` must be one number above 0.
    Code
      measure_ms_features(x, c(4, 16), min_height = -1)
    Condition
      Error in `measure_ms_features()`:
      ! `min_height` must be one number that is at least 0.

---

    Code
      measure_ms_features(x, c(0.1, 0.4))
    Condition
      Error in `measure_ms_features()`:
      ! The scans are too far apart for peaks this narrow.
      i The scans are 0.5 apart on average, and the widest `peak_width` is 0.4.

# a missing xcms is reported with the way to install it

    Code
      measure_ms_features(x, c(4, 16))
    Condition
      Error in `measure_ms_features()`:
      ! The xcms package is needed to find features.
      i Install it with `BiocManager::install("xcms")`.

