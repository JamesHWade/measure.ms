# Find ions that rise and fall over a run

Search the MS1 scans of one run for chromatographic peaks without a list
of targets. Each row of the result is one feature, meaning one ion at
one retention time. The table can go straight to
[`measure::measure_correspondence()`](https://jameshwade.github.io/measure/reference/measure_correspondence.html).

## Usage

``` r
measure_ms_features(
  x,
  peak_width,
  method = c("centwave", "matched_filter"),
  ...,
  ppm = 25,
  bin_width = 0.25,
  min_snr = NULL,
  min_height = 0,
  min_points = 3,
  stream_id = NULL,
  polarity = NULL
)
```

## Arguments

- x:

  A
  [`measure::measure_acquisition()`](https://jameshwade.github.io/measure/reference/measure_acquisition.html)
  with centroid MS1 scans, from
  [`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md)
  or
  [`measure_ms_centroid()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_centroid.md).

- peak_width:

  How wide the chromatographic peaks are at their base, in the time unit
  of the stream. Look at a few traces from
  [`measure_ms_extract()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_extract.md)
  to find out. `"centwave"` takes the narrowest and the widest, such as
  `c(5, 20)`. `"matched_filter"` takes one typical width.

- method:

  How to look for peaks:

  - `"centwave"` follows each ion from scan to scan, then searches its
    trace with wavelets of several widths. It needs accurate m/z values.

  - `"matched_filter"` cuts the m/z axis into slices and filters each
    one with a peak of fixed width. It suits low-resolution data, such
    as GC-MS on a quadrupole.

- ...:

  Not used. Name the arguments that follow.

- ppm:

  For `"centwave"`, how far the m/z of one ion may move between scans,
  in parts per million. Allow several times the instrument's mass
  accuracy, because weak ions vary more.

- bin_width:

  For `"matched_filter"`, the width of a step on the m/z axis. Each
  slice covers two steps, and neighboring slices overlap by one.

- min_snr:

  Leave out features below this signal-to-noise ratio. `NULL` means 10
  for `"centwave"` and 0 for `"matched_filter"`, which has no useful
  estimate of the noise. Set `min_height` instead.

- min_height:

  Leave out features whose tallest point is below this intensity.

- min_points:

  For `"centwave"`, skip an ion unless this many of its points reach
  `min_height`.

- stream_id, polarity:

  The stream and polarity to search. You can leave them out if the MS1
  scans have only one.

## Value

A list with:

- `features`, a tibble with one row per feature, ordered by m/z:

  - `run_id` is the injection, and `feature_id` is unique within it.

  - `location` is the retention time at the center of the wavelet or
    filter that fits the peak. The tallest point is usually within two
    scans of it, but moves more from run to run. `scan_id` is the scan
    at `location`.

  - `start` and `end` are the limits of the peak, and `width` is the
    time between them.

  - `mz` is the mean over the peak weighted by intensity. `mz_min` and
    `mz_max` are the lowest and highest values around the top of the
    peak.

  - `height` is the tallest point. If `"centwave"` assigns several
    points of one scan to an ion, it adds them up. `area` is intensity
    multiplied by time, between the limits. Neither has a baseline taken
    off. The limits from `"matched_filter"` are narrow, so its areas are
    about 14% too small.

  - `snr` is the signal-to-noise ratio.

  - `ms_spectrum` holds `mz` and `height`, so that
    [`measure::measure_correspondence()`](https://jameshwade.github.io/measure/reference/measure_correspondence.html)
    can compare ions by m/z.

  - `polarity`, `record_level`, `source_id` and `source_sha256` describe
    where the feature comes from.

- `processing`, a list with the settings and the software versions.

## Details

The search is done by the Bioconductor package xcms, through
[`xcms::do_findChromPeaks_centWave()`](https://rdrr.io/pkg/xcms/man/do_findChromPeaks_centWave.html)
and
[`xcms::do_findChromPeaks_matchedFilter()`](https://rdrr.io/pkg/xcms/man/do_findChromPeaks_matchedFilter.html).
Other xcms settings keep their defaults, with two exceptions.
Overlapping results for the same ion are reduced to one, and matched
filtering returns every peak in a slice instead of the largest five.
`processing` lists every value.

Signal-to-noise ratios can't be compared between the methods, and both
can mislead:

- `"centwave"` looks at the signal around the peak. If there is none,
  which is common in centroid data, the ratio is close to the height of
  the peak. A small peak on an ion with a strong background can fall
  below the limit. So can clear peaks that fill a third or more of a
  short run, because they raise the estimate of the noise.

- `"matched_filter"` divides by the average signal in the slice, and
  that average includes the peaks. A ratio of 10 hides clear peaks if
  the same ion also has much taller ones, as m/z 73 often does in GC-MS.

A feature is evidence of an ion, not of a compound. One compound gives
several features, through its isotopes, adducts and fragments. Noise and
drifting background give features too. A wide or uneven peak may be
split in two.

## See also

[`measure_ms_extract()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_extract.md)
to look at the trace behind a feature.

## Examples

``` r
# A simulated run with two ions of the same m/z that partly overlap.
time <- seq(0, 180, by = 0.5)
intensity <- 5000 * exp(-((time - 85) / 2)^2) +
  3000 * exp(-((time - 91) / 2)^2) + 20
x <- measure::measure_acquisition(
  measure::measure_record(
    samples = tibble::tibble(sample_id = "sample"),
    injections = tibble::tibble(injection_id = "inj-1", sample_id = "sample"),
    channels = tibble::tibble(channel_id = "ms")
  ),
  streams = tibble::tibble(
    stream_id = "ms1",
    injection_id = "inj-1",
    channel_id = "ms",
    kind = "ms",
    time_unit = "s",
    mz_unit = "m/z"
  ),
  scans = tibble::tibble(
    scan_id = paste0("scan-", seq_along(time)),
    stream_id = "ms1",
    scan_index = seq_along(time),
    scan_status = "acquired",
    retention_time = time,
    polarity = "positive",
    ms_level = 1L,
    spectrum_type = "centroid",
    .measures = lapply(intensity, function(i) {
      measure::new_measure_tbl(132.1019, i)
    })
  )
)
found <- measure_ms_features(x, peak_width = c(4, 12))$features
found[c("feature_id", "mz", "location", "start", "end", "area")]
#> # A tibble: 2 × 6
#>   feature_id    mz location start   end   area
#>   <chr>      <dbl>    <dbl> <dbl> <dbl>  <dbl>
#> 1 F0001       132.     85    81    88.5 18378.
#> 2 F0002       132.     91.5  88.5  95.5 10697.

plot(
  time,
  intensity,
  type = "l",
  xlab = "Retention time (s)",
  ylab = "Intensity (counts)",
  main = "Two simulated ions at m/z 132.1019 and their limits"
)
abline(v = c(found$start, found$end), lty = 2, col = "gray50")
points(found$location, found$height, pch = 19, col = "red")
```
