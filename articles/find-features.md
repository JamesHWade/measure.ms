# Find ions without a target list

When you don’t know which ions a sample holds, you can look for every
ion that rises and falls as compounds elute. This guide does that in two
runs of one sample, puts both on the same time axis, and compares the
peaks they share.

The runs are LC-MS measurements of pooled serum from the Bioconductor
package [MsDataHub](https://bioconductor.org/packages/MsDataHub). The
pool was injected first and 19th in a series, and the files cover m/z
105 to 134. To follow along, install the packages that hold the data,
read the files and find the peaks. The two files download on first use,
at 18 MB each.

``` r

BiocManager::install(c("mzR", "xcms", "MsDataHub"))
```

## Load the runs

``` r

library(measure.ms)
library(ggplot2)

paths <- c(
  MsDataHub::X20171016_POOL_POS_1_105.134.mzML(),
  MsDataHub::X20171016_POOL_POS_3_105.134.mzML()
)
names(paths) <- c("first", "later")
records <- lapply(names(paths), function(id) {
  measure_ms_collect(
    measure_ms_open(paths[[id]]),
    sample_id = "serum pool",
    injection_id = id,
    channel_id = "qtof",
    stream_id = "ms1",
    source_id = "file"
  )
})
unique(records[[1]]$scans$spectrum_type)
#> [1] "profile"
```

These are profile spectra, so each ion is a small hill of points.
Finding peaks needs one point per ion, which
[`measure_ms_centroid()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_centroid.md)
calculates. The value of 20 counts for `min_intensity` drops the weakest
hills.

``` r

centroided <- lapply(records, measure_ms_centroid, min_intensity = 20)

c(
  profile = sum(lengths(lapply(records[[1]]$scans$.measures, `[[`, "value"))),
  centroid = sum(lengths(lapply(centroided[[1]]$scans$.measures, `[[`, "value")))
)
#>  profile centroid 
#>  1679804   479708
```

## Find the features

A feature is one ion eluting once.
[`measure_ms_features()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_features.md)
needs the narrowest and widest peak to expect, in seconds. Peaks in
these runs are a few seconds wide.

``` r

features <- lapply(centroided, function(record) {
  measure_ms_features(
    record,
    peak_width = c(2, 10),
    min_height = 2000
  )$features
})
features <- do.call(rbind, features)

table(features$run_id)
#> 
#> first later 
#>   134   127
features[c("run_id", "feature_id", "mz", "location", "height", "area")]
#> # A tibble: 261 × 6
#>    run_id feature_id    mz location height    area
#>    <chr>  <chr>      <dbl>    <dbl>  <dbl>   <dbl>
#>  1 first  F0001       105.     64.7   6156  28386.
#>  2 first  F0002       105.    202.    8332  31879.
#>  3 first  F0003       105.    207.    4983  16316.
#>  4 first  F0004       106.    194.    3523   6688.
#>  5 first  F0005       106.     31.0   4878   6458.
#>  6 first  F0006       106.    181.   54316 104068.
#>  7 first  F0007       107.    181.    3251   5380.
#>  8 first  F0008       107.    174.    7384  15281.
#>  9 first  F0009       108.     35.4   2123   4765.
#> 10 first  F0010       109.     31.2   6301  12330.
#> # ℹ 251 more rows
```

`location` is the center of the peak in seconds. Look at the trace
behind a few features before you trust the rest. Leucine and isoleucine
have the same formula, so their protonated ions share m/z 132.102. Here
are the features found there, each drawn as a circle at its `location`
and `height`:

``` r

trace <- lapply(centroided, function(record) {
  scans <- record$scans
  data.frame(
    run_id = record$streams$injection_id,
    time = scans$retention_time,
    intensity = vapply(
      scans$.measures,
      function(x) sum(x$value[abs(x$location - 132.102) < 0.01]),
      numeric(1)
    )
  )
})
trace <- do.call(rbind, trace)
same_mz <- features[abs(features$mz - 132.102) < 0.01, ]

ggplot(trace, aes(time, intensity / 1000)) +
  geom_line(linewidth = 0.5, color = "#6C5B7B") +
  geom_point(
    data = same_mz,
    aes(location, height / 1000),
    shape = 21,
    size = 2.5,
    fill = "#F8B195"
  ) +
  facet_wrap(vars(run_id), ncol = 1) +
  coord_cartesian(xlim = c(135, 165)) +
  labs(x = "Retention time (s)", y = "Intensity (thousand counts)") +
  theme_minimal(base_size = 11)
```

![Two stacked traces of measured intensity at m/z 132.102 against time
from 135 to 165 seconds, one per injection. Each shows two tall peaks of
similar height, near 145 and 152 seconds, and a third about half as tall
near 155.5 seconds that overlaps the second. A circle sits at or just
beside the top of each peak. The peaks of the later injection come
slightly earlier.](find-features_files/figure-html/plot-traces-1.png)

All three peaks were found in both runs. Some circles sit a scan beside
the top. The center is fitted to the whole peak, so it moves less from
run to run than the tallest point does. The m/z alone can’t tell which
peak is leucine. That takes a standard or fragment spectra.

## Put the runs on one time axis

The same ion elutes slightly earlier in the later injection.
[`measure_ms_align()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_align.md)
pairs features that are each other’s only match in m/z and time, and
fits a smooth curve through the differences.

``` r

aligned <- measure_ms_align(
  features,
  reference = "first",
  tolerance = 0.01,
  max_shift = 10
)
aligned$runs[2, c("pairs", "used", "close", "close_by_chance", "before", "after")]
#> # A tibble: 1 × 6
#>   pairs  used close close_by_chance before after
#>   <int> <int> <int>           <int>  <dbl> <dbl>
#> 1    68    60    60               7  0.563 0.154
```

`before` and `after` give the median distance between paired features,
in seconds. `close` counts the pairs near the curve, and
`close_by_chance` shows how many unrelated runs would give. If the two
were similar, the function would stop.

``` r

ggplot(aligned$pairs, aes(location, reference_location - location)) +
  geom_point(aes(shape = used), size = 2) +
  geom_line(aes(y = shift), color = "#C06C84", linewidth = 0.8) +
  scale_shape_manual(
    values = c("TRUE" = 19, "FALSE" = 1),
    labels = c("TRUE" = "Used", "FALSE" = "Left out"),
    name = NULL
  ) +
  labs(
    x = "Retention time in the later injection (s)",
    y = "Difference from the first (s)"
  ) +
  theme_minimal(base_size = 11)
```

![Measured time difference between paired features against retention
time in the later injection. Most points lie between minus 0.3 and 1.7
seconds. The fitted curve runs through them, from 0.1 seconds at the
start to 0.9 near 133 seconds, 0.4 near 165 seconds and 1.4 at the end.
Eight open circles, up to 4 seconds away, were left out of the
fit.](find-features_files/figure-html/plot-drift-1.png)

The points fall in rows because each time is that of a scan, and scans
are 0.28 s apart. Few ions elute between 40 and 160 s, so the curve is
less certain there.

The drift here is about a second. In other public runs used to [check
this
function](https://github.com/JamesHWade/measure.ms/blob/main/tools/qualification/README.md#alignment),
the typical ion moved by up to 20 s.

## Track each ion across the runs

[`measure::measure_correspondence()`](https://jameshwade.github.io/measure/reference/measure_correspondence.html)
decides which features are the same ion. It compares the column
`location`, so give it the aligned times:

``` r

tracked <- measure::measure_correspondence(
  transform(aligned$features, location = predicted_location),
  rt_sigma = 0.5,
  rt_max_diff = 2,
  min_ms_cosine = 0.9,
  mz_tol = 0.01
)

tracks <- tracked$assignments[c("run_id", "feature_id", "track_id")]
peaks <- merge(aligned$features, tracks)
isomers <- peaks[abs(peaks$mz - 132.102) < 0.01, ]
isomers <- isomers[order(isomers$predicted_location), ]
isomers[c("track_id", "run_id", "location", "predicted_location", "area")]
#>     track_id run_id location predicted_location      area
#> 122  TRK-058  first  144.806           144.8060 329384.61
#> 248  TRK-058  later  144.522           145.2767 339323.71
#> 124  TRK-061  first  152.060           152.0600 330727.44
#> 250  TRK-061  later  151.776           152.4092 290976.63
#> 123  TRK-066  first  155.687           155.6870  97235.96
#> 249  TRK-066  later  155.403           155.9754  90274.08
```

Each peak keeps its own track. Now compare the areas of all ions that
were found in both runs. It is one sample, so they should be about
equal.

``` r

areas <- merge(
  peaks[peaks$run_id == "first", c("track_id", "width", "area")],
  peaks[peaks$run_id == "later", c("track_id", "width", "area")],
  by = "track_id",
  suffixes = c("_first", "_later")
)

ggplot(areas, aes(area_first, area_later)) +
  geom_abline(color = "grey60") +
  geom_point(color = "#6C5B7B", alpha = 0.7, size = 2) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    x = "Area in the first injection (counts × s)",
    y = "Area in the later injection (counts × s)"
  ) +
  theme_minimal(base_size = 11)
```

![Measured peak area in the later injection against peak area in the
first, both on log scales from about 5,000 to 1.6 million counts times
seconds. Most points lie close to the line of equal area. A few lie well
away from it, up to about five times below and 2.6 times
above.](find-features_files/figure-html/plot-areas-1.png)

``` r

ratio <- areas$area_later / areas$area_first
c(ions = nrow(areas), median_ratio = median(ratio))
#>         ions median_ratio 
#>   96.0000000    0.9697771

width_ratio <- areas$width_later / areas$width_first
table(
  "area differs by over 30%" = abs(ratio - 1) > 0.3,
  "width differs by over 25%" = abs(log(width_ratio)) > log(1.25)
)
#>                         width differs by over 25%
#> area differs by over 30% FALSE TRUE
#>                    FALSE    66   13
#>                    TRUE      6   11
```

Most areas agree within 30%. Of the 17 that don’t, 11 have peak limits
set in different places in the two runs. Before you read a difference in
area as a difference in the sample, compare `start` and `end`, and look
at the traces.
