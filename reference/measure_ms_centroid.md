# Turn profile spectra into centroids

Replace the points of each profile peak with one centroid. The result is
a new acquisition, and the one you pass in keeps its profile points.

## Usage

``` r
measure_ms_centroid(x, scans = NULL, min_intensity = 0, valley = 0.5)
```

## Arguments

- x:

  A
  [`measure::measure_acquisition()`](https://jameshwade.github.io/measure/reference/measure_acquisition.html)
  with profile spectra, such as one from
  [`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md).

- scans:

  Values of `x$scans$scan_id` to convert. `NULL` converts every profile
  scan. Other scans are returned as they are.

- min_intensity:

  Leave out peaks whose tallest point is below this intensity. The other
  centroids stay the same.

- valley:

  Two neighboring maxima count as separate peaks if the signal between
  them falls below this fraction of the smaller one. Otherwise the dip
  is treated as noise and they give one centroid.

## Value

A
[`measure::measure_acquisition()`](https://jameshwade.github.io/measure/reference/measure_acquisition.html)
whose converted scans have the spectrum type `"centroid"`.
`.source_rows` points to the tallest profile point of each peak, so you
can find it in the original. A centroid is marked as saturated if any of
its points was.

The
[`measure::measure_parser()`](https://jameshwade.github.io/measure/reference/measure_parser.html)
declaration records the settings under `assumptions`, which stay with
the data when you save it.

## Details

The m/z of a centroid is the mean of the points around the tallest one
that reach a quarter of its height, weighted by how far they rise above
that level. The points stop at the lowest one before a neighboring peak.
The intensity is the height of the tallest point, not the area.

If a peak has a tail, its centroid lies toward the tail and away from
the tallest point. Two overlapping peaks pull each other's centroid
closer.

A gap in the sampling ends a peak, because some files leave out runs of
zeros. A gap is a step more than three times as wide as the median of
the 11 steps around it. Missing intensities count as zero.

Peaks made of only a few ion counts often break into several centroids.
Use `min_intensity` to leave them out.

Centroiding doesn't correct mass calibration or separate peaks that the
instrument did not resolve. If a run is available as centroids from the
vendor's software, compare the two before you rely on either.

## Examples

``` r
# A simulated profile peak at m/z 100.
mz <- seq(99.95, 100.05, by = 0.002)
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
    scan_id = "scan-1",
    stream_id = "ms1",
    scan_index = 1L,
    scan_status = "acquired",
    retention_time = 60,
    polarity = "positive",
    ms_level = 1L,
    spectrum_type = "profile",
    .measures = list(
      measure::new_measure_tbl(mz, 1000 * exp(-((mz - 100) / 0.006)^2))
    )
  )
)
centroid <- measure_ms_centroid(x)$scans$.measures[[1]]
centroid
#> # A measure_tbl: 1 x 2
#>   location value
#>      <dbl> <dbl>
#> 1      100  1000

profile <- x$scans$.measures[[1]]
plot(
  profile$location,
  profile$value,
  type = "o",
  xlab = "m/z",
  ylab = "Intensity (counts)",
  main = "One simulated profile peak and its centroid"
)
segments(centroid$location, 0, y1 = centroid$value, col = "red", lwd = 2)
```
