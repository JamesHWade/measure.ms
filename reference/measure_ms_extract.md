# Extract ion traces without loading the whole run

Sum the centroid intensities in each scan, over every m/z or inside one
or more m/z windows. The file is read a page at a time and each page is
dropped after its sums are taken, so memory use depends mainly on
`page_points`, however many points the file holds.

## Usage

``` r
measure_ms_extract(
  run,
  polarity,
  ms_level,
  mz_ranges = list(tic = NULL),
  scans = NULL,
  page_points = 1e+06
)
```

## Arguments

- run:

  A run from
  [`measure_ms_open()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_open.md).

- polarity:

  Either `"positive"` or `"negative"`.

- ms_level:

  One MS level.

- mz_ranges:

  A named list of m/z windows, each given as two numbers that are both
  included in the window. Use `NULL` in place of a window for the total
  ion trace. The default returns only the total ion trace, named `tic`.

- scans:

  Values of `run$scans$scan_index` to consider, for example those in a
  time window. `NULL` considers every scan. Only scans with the
  requested polarity and MS level are used.

- page_points:

  About how many points to hold at once. A spectrum larger than this is
  read as a page of its own.

## Value

A tibble with one row per trace and scan. `trace` holds the name from
`mz_ranges`, and the other columns are those of
[`measure::measure_ms_trace()`](https://jameshwade.github.io/measure/reference/measure_ms_trace.html).
Times are in seconds.

The `processing` attribute holds one record per trace with the window,
the units, and the file name and SHA-256. `parser` in each record is a
[`measure::measure_parser_declaration()`](https://jameshwade.github.io/measure/reference/measure_parser_declaration.html)
with the software that read the file, any polarity or spectrum type you
supplied, and what was left out. The stream and source identifiers are
`NA`, because a run does not have any until
[`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md)
assigns them.

## Details

Each page goes through
[`measure::measure_ms_trace()`](https://jameshwade.github.io/measure/reference/measure_ms_trace.html),
so the values, status codes and errors are the ones you would get by
loading the run and calling that function yourself.

Profile spectra are refused, because a sum over profile points depends
on how densely the instrument sampled the peak. Scans with an unknown
time, or whose polarity or MS level is unknown and could match the
request, are also an error. These checks run before any spectrum is
read. Use `scans` to leave such scans out.

## Examples

``` r
path <- system.file("extdata", "numpress.mzML", package = "measure.ms")
run <- measure_ms_open(path)
survey <- run$scans$scan_index[run$scans$spectrum_type %in% "centroid"]
traces <- measure_ms_extract(
  run,
  polarity = "positive",
  ms_level = 1,
  mz_ranges = list(tic = NULL, "m/z 250.5" = c(250.4, 250.6)),
  scans = survey
)
traces[c("trace", "retention_time", "value", "status")]
#> # A tibble: 6 × 4
#>   trace     retention_time value status    
#>   <chr>              <dbl> <dbl> <chr>     
#> 1 tic                 30    330. calculated
#> 2 tic                 30.6    0  empty_scan
#> 3 tic                 36    612. calculated
#> 4 m/z 250.5           30    300. calculated
#> 5 m/z 250.5           30.6    0  empty_scan
#> 6 m/z 250.5           36    600. calculated

tic <- traces[traces$trace == "tic", ]
ion <- traces[traces$trace == "m/z 250.5", ]
plot(
  tic$retention_time,
  tic$value,
  type = "b",
  xlab = "Retention time (s)",
  ylab = "Summed intensity (counts)",
  main = "Synthetic run: all ions (black) and m/z 250.5 (red)"
)
lines(ion$retention_time, ion$value, type = "b", col = "red")
```
