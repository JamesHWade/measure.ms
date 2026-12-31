# Read runs that core measure cannot

Core measure reads ordinary mzML and classic ANDI-MS files. measure.ms
reads mzXML, MS-Numpress compression, stored SRM and MRM chromatograms,
NetCDF-4, and runs too large to load. The [last
section](#what-each-format-keeps) lists what each format loses on the
way in.

The examples use measured runs from the Bioconductor package
[msdata](https://bioconductor.org/packages/msdata). To follow along,
install it with mzR:

``` r

BiocManager::install(c("mzR", "msdata"))
```

## Open a run

[`measure_ms_open()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_open.md)
reads the list of scans and leaves the spectra on disk.

``` r

library(measure.ms)
library(ggplot2)

path <- system.file(
  "CE-MS",
  "CEMS_10ppm.mzML",
  package = "msdata",
  mustWork = TRUE
)
run <- measure_ms_open(path)
run
#> <measure_ms_run> CEMS_10ppm.mzML 
#>   Format: mzML read with mzR 2.46.0 
#>   Scans: 982 (MS level 1: 982)
#>   Time: 400.341 to 899.883 s
#>   Points: 13,564
```

This is a capillary electrophoresis run of a standard mixture. The
msdata documentation says it contains lysine at 10 ppm and paracetamol
at 50 ppm. Each row of `run$scans` describes one spectrum:

``` r

run$scans
#> # A tibble: 982 × 7
#>    scan_index scan_id ms_level polarity spectrum_type retention_time point_count
#>         <int> <chr>      <int> <chr>    <chr>                  <dbl>       <int>
#>  1          1 scanId…        1 positive centroid                400.          12
#>  2          2 scanId…        1 positive centroid                401.          13
#>  3          3 scanId…        1 positive centroid                401.          14
#>  4          4 scanId…        1 positive centroid                402.          10
#>  5          5 scanId…        1 positive centroid                402.          14
#>  6          6 scanId…        1 positive centroid                403.          17
#>  7          7 scanId…        1 positive centroid                403.          15
#>  8          8 scanId…        1 positive centroid                404.          14
#>  9          9 scanId…        1 positive centroid                404.          14
#> 10         10 scanId…        1 positive centroid                405.          14
#> # ℹ 972 more rows
```

## Trace ions without loading the run

[`measure_ms_extract()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_extract.md)
adds up the intensity inside each m/z window, scan by scan. It reads one
page of spectra at a time and keeps only the sums. Use `NULL` for the
total ion trace. The two windows below surround the protonated masses of
lysine and paracetamol.

``` r

traces <- measure_ms_extract(
  run,
  polarity = "positive",
  ms_level = 1,
  mz_ranges = list(
    "All ions" = NULL,
    "m/z 147.113" = c(147.103, 147.123),
    "m/z 152.071" = c(152.061, 152.081)
  )
)
traces[c("trace", "scan_id", "retention_time", "value", "status")]
#> # A tibble: 2,946 × 5
#>    trace    scan_id       retention_time  value status    
#>    <chr>    <chr>                  <dbl>  <dbl> <chr>     
#>  1 All ions scanId=400349           400. 76304. calculated
#>  2 All ions scanId=400858           401. 82061. calculated
#>  3 All ions scanId=401366           401. 80006. calculated
#>  4 All ions scanId=401875           402. 80521. calculated
#>  5 All ions scanId=402383           402. 79145. calculated
#>  6 All ions scanId=402892           403. 80920. calculated
#>  7 All ions scanId=403400           403. 77945. calculated
#>  8 All ions scanId=403909           404. 76680. calculated
#>  9 All ions scanId=404417           404. 77203. calculated
#> 10 All ions scanId=404926           405. 86416. calculated
#> # ℹ 2,936 more rows
```

``` r

traces$trace <- factor(traces$trace, levels = unique(traces$trace))

ggplot(traces, aes(retention_time / 60, value)) +
  geom_line(linewidth = 0.4, color = "#6C5B7B") +
  facet_wrap(vars(trace), ncol = 1, scales = "free_y") +
  labs(x = "Migration time (min)", y = "Summed intensity (counts)") +
  theme_minimal()
```

![Three stacked traces of measured intensity against time from 6.7 to 15
minutes. The total ion trace has one narrow peak near 7 minutes and a
broader one near 14 minutes, on a raised baseline. The m/z 147.113 trace
shows only the first peak. The m/z 152.071 trace shows the second, and a
much smaller one near 9.3
minutes.](read-runs_files/figure-html/plot-traces-1.png)

The total ion trace shows both compounds on a raised baseline. Each
window keeps one of them and drops the baseline. The m/z 152.071 window
also has a small peak near 9.3 minutes, so something else in the run has
nearly the same mass. A peak in a window doesn’t identify a compound by
itself.

The values equal those from
[`measure::measure_ms_trace()`](https://jameshwade.github.io/measure/reference/measure_ms_trace.html)
on a fully loaded run, because each page goes through that function.

## Load the scans you need

Use the scan table to choose spectra, then load them into the record
that the rest of measure works with. These are the scans within five
seconds of the m/z 152.071 peak:

``` r

ion <- traces[traces$trace == "m/z 152.071", ]
apex <- ion$retention_time[which.max(ion$value)]
near_apex <- abs(run$scans$retention_time - apex) < 5

peak <- measure_ms_collect(
  run,
  sample_id = "standards",
  injection_id = "inj-1",
  channel_id = "qtof",
  stream_id = "ms1",
  source_id = "file-1",
  scans = run$scans$scan_index[near_apex]
)
peak$scans[c("scan_id", "retention_time", "spectrum_type", ".measures")]
#> # A tibble: 19 × 4
#>    scan_id       retention_time spectrum_type .measures         
#>    <chr>                  <dbl> <chr>         <list>            
#>  1 scanId=836227           836. centroid      <msr_tbl [21 × 2]>
#>  2 scanId=836736           837. centroid      <msr_tbl [19 × 2]>
#>  3 scanId=837244           837. centroid      <msr_tbl [18 × 2]>
#>  4 scanId=837753           838. centroid      <msr_tbl [22 × 2]>
#>  5 scanId=838262           838. centroid      <msr_tbl [18 × 2]>
#>  6 scanId=838770           839. centroid      <msr_tbl [21 × 2]>
#>  7 scanId=839279           839. centroid      <msr_tbl [17 × 2]>
#>  8 scanId=839787           840. centroid      <msr_tbl [18 × 2]>
#>  9 scanId=840296           840. centroid      <msr_tbl [20 × 2]>
#> 10 scanId=840804           841. centroid      <msr_tbl [12 × 2]>
#> 11 scanId=841313           841. centroid      <msr_tbl [19 × 2]>
#> 12 scanId=841821           842. centroid      <msr_tbl [23 × 2]>
#> 13 scanId=842330           842. centroid      <msr_tbl [19 × 2]>
#> 14 scanId=842838           843. centroid      <msr_tbl [18 × 2]>
#> 15 scanId=843347           843. centroid      <msr_tbl [20 × 2]>
#> 16 scanId=843855           844. centroid      <msr_tbl [17 × 2]>
#> 17 scanId=844364           844. centroid      <msr_tbl [14 × 2]>
#> 18 scanId=844872           845. centroid      <msr_tbl [23 × 2]>
#> 19 scanId=845381           845. centroid      <msr_tbl [16 × 2]>
```

``` r

top <- which.min(abs(peak$scans$retention_time - apex))
spectrum <- peak$scans$.measures[[top]]

ggplot(spectrum, aes(location, value)) +
  geom_segment(aes(xend = location, yend = 0), color = "#6C5B7B") +
  labs(x = "m/z", y = "Intensity (counts)") +
  theme_minimal()
```

![The measured spectrum at the top of the second peak, drawn as vertical
lines from m/z 147 to 153. The line at m/z 152.071 is the tallest. A
smaller one stands at m/z
147.168.](read-runs_files/figure-html/plot-spectrum-1.png)

The file covers only m/z 147 to 153. The tallest line is the ion in the
second window. The line at m/z 147.168 appears in every scan and makes
up most of the raised baseline in the total ion trace.

## Load SRM and MRM transitions

Triple quadrupole runs often store one chromatogram for each transition
and no spectra. The next run holds 137 transitions and a total ion
chromatogram.

``` r

zipped <- system.file(
  "proteomics",
  "MRM-standmix-5.mzML.gz",
  package = "msdata",
  mustWork = TRUE
)
path <- tempfile(fileext = ".mzML")
writeLines(readLines(zipped), path)

mrm <- measure_ms_open(path)
mrm$chromatograms[
  c("precursor_mz", "product_mz", "collision_energy", "time_unit", "point_count")
]
#> # A tibble: 138 × 5
#>    precursor_mz product_mz collision_energy time_unit point_count
#>           <dbl>      <dbl>            <dbl> <chr>           <int>
#>  1           NA       NA                 NA min             85799
#>  2           89       41.0               20 min               962
#>  3           89       43.0               10 min               962
#>  4          115       27.0               10 min               523
#>  5          115       71.0                2 min               523
#>  6          117       73.0               10 min               521
#>  7          117       99.0               22 min               521
#>  8          133       71.0               14 min               523
#>  9          133      115.                 6 min               523
#> 10          134       92.0               22 min              1073
#> # ℹ 128 more rows
```

Choose rows from that table and load them as curves. Two transitions
from the same precursor should rise and fall together:

``` r

chosen <- which(mrm$chromatograms$precursor_mz %in% c(133, 267.1))
record <- measure_ms_chromatograms(
  mrm,
  sample_id = "standards",
  injection_id = "inj-1",
  source_id = "file-1",
  chromatograms = chosen
)
record$curves[c("curve_id", "axis_unit", "value_unit", ".measures")]
#> # A tibble: 4 × 4
#>   curve_id                                        axis_unit value_unit .measures
#>   <chr>                                           <chr>     <chr>         <meas>
#> 1 - SRM SIC Q1=133 Q3=70.996 start=10.14745 end=… min       counts     [523 × 2]
#> 2 - SRM SIC Q1=133 Q3=114.996 start=10.1472 end=… min       counts     [523 × 2]
#> 3 - SRM SIC Q1=267.1 Q3=107.996 start=3.85806666… min       counts     [634 × 2]
#> 4 - SRM SIC Q1=267.1 Q3=134.996 start=3.85756666… min       counts     [634 × 2]
```

``` r

curves <- do.call(rbind, lapply(seq_along(chosen), function(i) {
  data.frame(
    precursor = paste("Precursor m/z", mrm$chromatograms$precursor_mz[chosen[i]]),
    product = mrm$chromatograms$product_mz[chosen[i]],
    record$curves$.measures[[i]]
  )
}))

ggplot(curves, aes(location, value, color = factor(product))) +
  geom_line(linewidth = 0.5) +
  facet_wrap(vars(precursor), ncol = 1, scales = "free") +
  scale_color_viridis_d(end = 0.8) +
  labs(
    x = "Retention time (min)",
    y = "Intensity (counts)",
    color = "Product m/z"
  ) +
  theme_minimal()
```

![Two panels of measured MRM chromatograms. In each panel, two
transitions from one precursor peak at the same time with different
heights: near 13.3 minutes for precursor m/z 133 and near 7.1 minutes
for precursor m/z 267.1.](read-runs_files/figure-html/plot-mrm-1.png)

Times stay in the unit the file states, which is minutes here. A
chromatogram that doesn’t state its unit is an error, because the
numbers alone can’t tell you whether they are minutes or seconds.

## When a file leaves something out

Some files don’t say which polarity was used or whether spectra are
centroided. Those values are `NA`, and
[`measure_ms_extract()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_extract.md)
stops instead of guessing:

``` r

path <- system.file(
  "lockmass",
  "LockMass_test.mzXML",
  package = "msdata",
  mustWork = TRUE
)
run <- measure_ms_open(path)
run
#> <measure_ms_run> LockMass_test.mzXML 
#>   Format: mzXML read with mzR 2.46.0 
#>   Scans: 400 (MS level 1: 400)
#>   Time: 0.3 to 87.937 s
#>   Not stated: polarity in 400 of 400 scans, spectrum type in 400 of 400 scans 
#>   Points: 387,298
measure_ms_extract(run, polarity = "positive", ms_level = 1)
#> Error in `measure_ms_extract()`:
#> ! Cannot take a trace from these scans.
#> ℹ Some scans do not state their polarity or spectrum type. Leave them out with
#>   `scans`, or supply the values in `measure_ms_open()`.
#> Caused by error:
#> ! A scan with unknown polarity or MS level could match the requested
#>   selectors.
```

If you know the answer from the method, supply it when you open the
file. Scans that state their own value keep it, and
[`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md)
records which values came from you.

``` r

run <- measure_ms_open(path, polarity = "positive", spectrum_type = "centroid")
measure_ms_extract(run, polarity = "positive", ms_level = 1)
#> # A tibble: 400 × 10
#>    trace scan_id scan_index source_scan_id retention_time value status    
#>    <chr> <chr>        <int> <chr>                   <dbl> <dbl> <chr>     
#>  1 tic   scan=1           1 scan=1                  0.3   9271. calculated
#>  2 tic   scan=2           2 scan=2                  0.568 1839. calculated
#>  3 tic   scan=3           3 scan=3                  0.784 1816. calculated
#>  4 tic   scan=4           4 scan=4                  1.00  1831. calculated
#>  5 tic   scan=5           5 scan=5                  1.22  1767. calculated
#>  6 tic   scan=6           6 scan=6                  1.43  1761. calculated
#>  7 tic   scan=7           7 scan=7                  1.65  1757. calculated
#>  8 tic   scan=8           8 scan=8                  1.87  1695. calculated
#>  9 tic   scan=9           9 scan=9                  2.08  1675. calculated
#> 10 tic   scan=10         10 scan=10                 2.3   1686. calculated
#> # ℹ 390 more rows
#> # ℹ 3 more variables: selected_points <int>, saturation_unknown <lgl>,
#> #   .point_indices <list>
```

## What each format keeps

|  | mzML | mzXML | ANDI-MS |
|----|----|----|----|
| m/z and intensity | Yes, approximate with MS-Numpress | Yes | Yes |
| Scan time | Yes, in seconds | Yes, in seconds | Yes, in seconds |
| Polarity, MS level, centroid or profile | For each scan, if stated | For each scan, if stated | One value for the run, if stated |
| First precursor m/z, charge and intensity | If stated | If stated | Not in the format |
| Isolation window | If stated | No | Not in the format |
| Collision energy | With its unit | Unit recorded as unspecified | Not in the format |
| Second and later precursors | Counted, not loaded | Counted, not loaded | Not in the format |
| Activation method | No | No | Not in the format |
| Stored chromatograms | With [`measure_ms_chromatograms()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_chromatograms.md) | Not in the format | No |
| Scan settings, such as filter strings and ion mobility | No | No | No |
| Saturation | Unknown | Unknown | Unknown |

The record says what was left out of your own file:

``` r

measure::measure_parser(peak)$omitted_fields
#> [1] "Full instrument, sample and source file metadata"                             
#> [2] "Processing history and scan settings, such as filter strings and ion mobility"
#> [3] "Reported TIC, base peak and other spectrum summaries"                         
#> [4] "Scans not selected: 963"
```

Keep the original file. The record stores its name and SHA-256, so you
can find the right one later.
