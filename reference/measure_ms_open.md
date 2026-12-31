# Open a mass spectrometry run without loading its spectra

Read the scan table of an mzML, mzXML or ANDI-MS file. The spectra stay
on disk until you ask for them, so you can look through a large run and
choose scans before using memory for them.

## Usage

``` r
measure_ms_open(path, polarity = NULL, spectrum_type = NULL)
```

## Arguments

- path:

  Path to one local mzML, mzXML or ANDI-MS (`.cdf`) file. ANDI-MS files
  need the ncdf4 package and the others need mzR.

- polarity, spectrum_type:

  What to record for scans that leave these out, if you know it from the
  method: `"positive"` or `"negative"`, and `"centroid"` or `"profile"`.
  A scan that states its own value keeps it. The default leaves unknown
  values as `NA`.
  [`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md)
  records which values came from you.

## Value

A `measure_ms_run`, a list that includes:

- `scans`: a tibble with one row per spectrum in file order. Its columns
  are `scan_index`, `scan_id`, `ms_level`, `polarity`, `spectrum_type`,
  `retention_time` in seconds, and `point_count`.

- `precursors`: a tibble with the first precursor of each fragment
  spectrum, in the layout used by
  [`measure::measure_ms_metadata()`](https://jameshwade.github.io/measure/reference/measure_ms_metadata.html).

- `chromatograms`: a tibble with one row per stored chromatogram, such
  as an SRM transition. Its columns are `chromatogram_index`,
  `chromatogram_id`, `type`, `polarity`, `precursor_mz`, `product_mz`,
  `collision_energy`, `collision_energy_unit`, `time_unit`,
  `intensity_unit` and `point_count`.

- `format`, `path` and `sha256`: the file that was read.

## Details

Core measure reads ordinary mzML with
[`measure::measure_read_mzml()`](https://jameshwade.github.io/measure/reference/measure_read_mzml.html)
and classic ANDI-MS with
[`measure::measure_read_andi_ms()`](https://jameshwade.github.io/measure/reference/measure_read_andi_ms.html),
and needs no other packages. Use this function for the files those
readers do not accept: mzXML, MS-Numpress compression, NetCDF-4, and
runs too large to load.

## Unknown values

mzR fills in a value when a file leaves some fields out. A scan without
a start time gets 0 seconds, and an mzXML scan that does not say whether
it is centroided is labeled as profile. This function checks the file
for each declaration and returns `NA` when it is missing.

An mzXML file can also say once that its data were centroided. Scans
without a value of their own are then `"centroid"`. If the file says
that its data were not centroided, they stay `NA`, because the
instrument may have done it before the file was converted.

mzR also uses 0 for a precursor m/z, charge or intensity that the file
does not give. These are returned as `NA`, including the few files that
write an intensity of 0 on purpose.

## See also

[`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md)
to load scans into a measure acquisition, and
[`measure_ms_chromatograms()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_chromatograms.md)
to load stored chromatograms.

## Examples

``` r
path <- system.file("extdata", "numpress.mzML", package = "measure.ms")
run <- measure_ms_open(path)
run
#> <measure_ms_run> numpress.mzML 
#>   Format: mzML read with mzR 2.46.0 
#>   Scans: 8 (MS level 1: 6, MS level 2: 2)
#>   Time: 30 to 36 s
#>   Not stated: polarity in 1 of 8 scans, spectrum type in 1 of 8 scans 
#>   Points: 14 
run$scans
#> # A tibble: 8 × 7
#>   scan_index scan_id ms_level polarity spectrum_type retention_time point_count
#>        <int> <chr>      <int> <chr>    <chr>                  <dbl>       <int>
#> 1          1 scan=1         1 positive centroid                30             3
#> 2          2 scan=2         1 positive centroid                30.6           0
#> 3          3 scan=3         2 positive centroid                31.2           2
#> 4          4 scan=5         1 negative centroid                31.8           2
#> 5          5 scan=6         1 positive profile                 32.4           3
#> 6          6 scan=7         1 NA       NA                      33             1
#> 7          7 scan=8         2 positive centroid                33.6           1
#> 8          8 scan=9         1 positive centroid                36             2
```
