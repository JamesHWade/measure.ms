# Load stored chromatograms into a measure record

Selected and multiple reaction monitoring runs often store one
chromatogram for each transition and no spectra. This function loads
them as curves in a
[`measure::measure_record()`](https://jameshwade.github.io/measure/reference/measure_record.html).
It also loads any other chromatogram stored in an mzML file, such as the
total ion current or a UV trace.

## Usage

``` r
measure_ms_chromatograms(
  run,
  sample_id,
  injection_id,
  source_id,
  chromatograms = NULL,
  max_points = 1e+07
)
```

## Arguments

- run:

  A run from
  [`measure_ms_open()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_open.md).

- sample_id, injection_id, source_id:

  Names for the sample, injection and file.

- chromatograms:

  Values of `run$chromatograms$chromatogram_index` to load. `NULL` loads
  every chromatogram.

- max_points:

  The most points to load. A larger selection is an error, raised before
  any chromatogram is read.

## Value

A
[`measure::measure_record()`](https://jameshwade.github.io/measure/reference/measure_record.html)
with a
[`measure::measure_parser()`](https://jameshwade.github.io/measure/reference/measure_parser.html)
declaration.

## Details

Times and intensities keep the values and units in the file, so
`axis_unit` is usually `"min"`. A chromatogram that does not state its
time unit is an error, because minutes and seconds cannot be told apart
from the numbers.

Each chromatogram becomes a channel and a curve, both named by the
identifier in the file. Polarity and collision energy have no place in a
record, so look them up in `run$chromatograms`.

## Examples

``` r
path <- system.file("extdata", "srm.mzML", package = "measure.ms")
run <- measure_ms_open(path)
run$chromatograms
#> # A tibble: 3 × 11
#>   chromatogram_index chromatogram_id      type  polarity precursor_mz product_mz
#>                <int> <chr>                <chr> <chr>           <dbl>      <dbl>
#> 1                  1 TIC                  tota… NA                NA         NA 
#> 2                  2 SRM caffeine 195.1 … sele… positive         195.       138.
#> 3                  3 SRM caffeine 195.1 … sele… positive         195.       110.
#> # ℹ 5 more variables: collision_energy <dbl>, collision_energy_unit <chr>,
#> #   time_unit <chr>, intensity_unit <chr>, point_count <int>

transitions <- run$chromatograms$chromatogram_index[
  !is.na(run$chromatograms$product_mz)
]
record <- measure_ms_chromatograms(
  run,
  sample_id = "standard",
  injection_id = "inj-1",
  source_id = "file-1",
  chromatograms = transitions
)
record$curves
#> # A tibble: 2 × 10
#>   curve_id      injection_id channel_id source_id axis_name axis_unit value_name
#>   <chr>         <chr>        <chr>      <chr>     <chr>     <chr>     <chr>     
#> 1 SRM caffeine… inj-1        SRM caffe… file-1    retentio… min       intensity 
#> 2 SRM caffeine… inj-1        SRM caffe… file-1    retentio… min       intensity 
#> # ℹ 3 more variables: value_unit <chr>, .measures <meas>, .source_rows <list>

curves <- record$curves$.measures
plot(
  curves[[1]],
  type = "b",
  ylim = c(0, max(curves[[1]]$value, curves[[2]]$value)),
  xlab = paste0("Retention time (", record$curves$axis_unit[[1]], ")"),
  ylab = "Intensity (counts)",
  main = "Synthetic caffeine transitions: m/z 138.1 (black), 110.1 (red)"
)
lines(curves[[2]], type = "b", col = "red")
```
