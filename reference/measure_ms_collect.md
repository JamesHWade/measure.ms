# Load scans from a run into a measure acquisition

Read the spectra of a run opened with
[`measure_ms_open()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_open.md)
and return them in the same record as measure's own readers, ready for
[`measure::measure_ms_trace()`](https://jameshwade.github.io/measure/reference/measure_ms_trace.html)
and the other core functions.

## Usage

``` r
measure_ms_collect(
  run,
  sample_id,
  injection_id,
  channel_id,
  stream_id,
  source_id,
  scans = NULL,
  max_points = 1e+07
)
```

## Arguments

- run:

  A run from
  [`measure_ms_open()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_open.md).

- sample_id, injection_id, channel_id, stream_id, source_id:

  Names for the sample, injection, detector, stream and file.

- scans:

  Values of `run$scans$scan_index` to load. `NULL` loads every scan.

- max_points:

  The most points to load. A larger selection is an error, raised before
  any spectrum is read.

## Value

A
[`measure::measure_acquisition()`](https://jameshwade.github.io/measure/reference/measure_acquisition.html)
with a parser declaration and, when the file describes the instrument or
precursors, attached
[`measure::measure_ms_metadata()`](https://jameshwade.github.io/measure/reference/measure_ms_metadata.html).

## Details

Retention times are in seconds. `.source_rows` counts points from the
start of the file, or of the stored arrays in an ANDI-MS file, so a
subset of scans keeps the positions it would have in the whole run.
Saturation is unknown.

The attached
[`measure::measure_parser()`](https://jameshwade.github.io/measure/reference/measure_parser.html)
declaration lists what was left out, including anything mzR does not
report, such as the activation method and any precursor after the first.

MS-Numpress is usually lossy. Values from such files approximate the
numbers the instrument software recorded, and the declaration says so.

## Examples

``` r
path <- system.file("extdata", "numpress.mzML", package = "measure.ms")
run <- measure_ms_open(path)

survey <- run$scans$scan_index[
  run$scans$ms_level == 1 & run$scans$spectrum_type %in% "centroid"
]
ms1 <- measure_ms_collect(
  run,
  sample_id = "mix",
  injection_id = "inj-1",
  channel_id = "ms",
  stream_id = "ms1",
  source_id = "file-1",
  scans = survey
)
measure::measure_parser(ms1)$omitted_fields
#> [1] "Full instrument, sample and source file metadata"                             
#> [2] "Processing history and scan settings, such as filter strings and ion mobility"
#> [3] "Reported TIC, base peak and other spectrum summaries"                         
#> [4] "Scans not selected: 4"                                                        

trace <- measure::measure_ms_trace(
  ms1,
  "ms1",
  "positive",
  1L,
  c(250.4, 250.6)
)
plot(
  trace$retention_time,
  trace$value,
  type = "b",
  xlab = "Retention time (s)",
  ylab = "Intensity (counts)",
  main = "Intensity from m/z 250.4 to 250.6 in the synthetic run"
)
```
