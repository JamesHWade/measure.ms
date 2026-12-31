# Compare fragment spectra with a library

[`measure_ms_match()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_match.md)
scores fragment spectra against reference spectra and lists every
candidate. This guide compares a measured spectrum of threonine with
library spectra of threonine and homoserine. The two are isomers, so
their masses and isotope patterns are the same.

The measured run comes from the Bioconductor package
[msdata](https://bioconductor.org/packages/msdata). To follow along,
install it with mzR:

``` r

BiocManager::install(c("mzR", "msdata"))
```

## Load the fragment scans

This file says that its spectra are centroided. If yours doesn’t, supply
`spectrum_type` to
[`measure_ms_open()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_open.md).

``` r

library(measure.ms)
library(ggplot2)

path <- system.file(
  "threonine",
  "threonine_i2_e35_pH_tree.mzXML",
  package = "msdata"
)
run <- measure_ms_open(path)
x <- measure_ms_collect(
  run,
  sample_id = "threonine",
  injection_id = "inj-1",
  channel_id = "ms",
  stream_id = "ms2",
  source_id = "file-1",
  scans = 3
)
measure::measure_get_ms_metadata(x)$precursors[
  c("selected_ion_mz", "collision_energy")
]
#> # A tibble: 1 × 2
#>   selected_ion_mz collision_energy
#>             <dbl>            <dbl>
#> 1            120.               35
```

## Prepare a library

A library is a data frame with one row per reference spectrum. The
package comes with six from [MassBank](https://massbank.eu), measured on
two other instruments at three collision energies each:

``` r

file <- system.file("extdata", "isomer-spectra.csv", package = "measure.ms")
library <- read.csv(file) |>
  tidyr::nest(peaks = c(mz, intensity))
library[c("candidate_id", "precursor_mz", "polarity", "collision_energy", "peaks")]
#> # A tibble: 6 × 5
#>   candidate_id precursor_mz polarity collision_energy peaks            
#>   <chr>               <dbl> <chr>               <int> <list>           
#> 1 threonine            120. positive               10 <tibble [7 × 2]> 
#> 2 threonine            120. positive               20 <tibble [8 × 2]> 
#> 3 threonine            120. positive               40 <tibble [7 × 2]> 
#> 4 homoserine           120. positive               10 <tibble [10 × 2]>
#> 5 homoserine           120. positive               20 <tibble [11 × 2]>
#> 6 homoserine           120. positive               40 <tibble [7 × 2]>
```

If you use the [Spectra](https://bioconductor.org/packages/Spectra)
package, it can read whole libraries in several formats. Convert its
object like this, with the names of your own identifier and compound
fields:

``` r

library <- tibble::tibble(
  spectrum_id = sp$accession,
  candidate_id = sp$name,
  precursor_mz = Spectra::precursorMz(sp),
  polarity = ifelse(Spectra::polarity(sp) == 1, "positive", "negative"),
  peaks = lapply(as.list(Spectra::peaksData(sp)), as.data.frame)
)
```

## Compare

Compare only library spectra with the same precursor, and pair peaks
within 0.01 of each other. Leave out peaks smaller than 1% of the
largest.

``` r

result <- measure_ms_match(
  x,
  library,
  "cosine",
  tolerance = 0.01,
  precursor_tolerance = 0.01,
  min_intensity = 0.01
)
result$candidates[
  c("rank", "candidate_id", "collision_energy", "score", "matched_peaks")
]
#> # A tibble: 5 × 5
#>    rank candidate_id collision_energy  score matched_peaks
#>   <int> <chr>                   <int>  <dbl>         <int>
#> 1     1 threonine                  10 0.813              3
#> 2     2 homoserine                 10 0.637              4
#> 3     3 threonine                  20 0.613              2
#> 4     4 homoserine                 20 0.288              2
#> 5     5 homoserine                 40 0.0702             1
result$scans[c("compared", "candidates", "best_score", "gap", "status")]
#> # A tibble: 1 × 5
#>   compared candidates best_score   gap status    
#>      <int>      <int>      <dbl> <dbl> <chr>     
#> 1        6          5      0.813 0.176 candidates
```

Threonine comes first. Its isomer is second, 0.18 lower, with one more
paired peak. A library without threonine would have put homoserine
first, with a score of 0.64.

Collision energy matters too. Threonine at 20 ranks below homoserine at
10. The measured scan still has some precursor left, at m/z 120.07. So
do both spectra at 10, but the threonine spectrum at 20 has none.

``` r

mirror <- function(row) {
  candidate <- result$candidates[row, ]
  matched <- candidate$matches[[1]]
  scan <- x$scans$.measures[[1]]
  scan <- data.frame(mz = scan$location, height = scan$value)
  other <- library$peaks[[match(candidate$spectrum_id, library$spectrum_id)]]
  other <- data.frame(mz = other$mz, height = -other$intensity)
  scan$paired <- scan$mz %in% matched$mz
  other$paired <- other$mz %in% matched$library_mz
  scan$height <- 100 * scan$height / max(scan$height)
  other$height <- 100 * other$height / max(abs(other$height))
  both <- rbind(scan, other)
  both$panel <- sprintf(
    "Measured (up) and %s (down), score %.2f",
    candidate$candidate_id,
    candidate$score
  )
  both[abs(both$height) >= 1, ]
}
drawn <- rbind(mirror(1), mirror(2))
drawn$panel <- factor(drawn$panel, levels = unique(drawn$panel))

ggplot(drawn, aes(mz, height, color = paired)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_segment(aes(xend = mz, yend = 0), linewidth = 0.7) +
  facet_wrap(vars(panel), ncol = 1) +
  scale_color_manual(
    values = c("TRUE" = "#6C5B7B", "FALSE" = "#D98B5F"),
    labels = c("TRUE" = "Paired", "FALSE" = "Not paired")
  ) +
  scale_y_continuous(labels = abs) +
  labs(x = "m/z", y = "Intensity (% of largest)", color = NULL) +
  theme_minimal() +
  theme(legend.position = "top")
```

![Two mirror plots of relative intensity against m/z from 40 to 125. The
measured spectrum points up in both, with its largest line at m/z
102.06, then 74.06 and 120.07. Below the upper plot, threonine at
collision energy 10 has lines at the same three positions, with 74.06
the largest. Below the lower plot, homoserine at collision energy 10 has
its largest lines at m/z 74.06, 56.05 and 44.05. The line at 44.05 has
no partner in the measured spectrum, and the one at 56.05 has only a
small one.](match-spectra_files/figure-html/plot-1.png)

The table of pairs shows what the score rests on:

``` r

result$candidates$matches[[1]]
#> # A tibble: 3 × 5
#>      mz library_mz intensity library_intensity shifted
#>   <dbl>      <dbl>     <dbl>             <dbl> <lgl>  
#> 1  74.1       74.1  14967911            177436 FALSE  
#> 2 102.       102.   27036580             26206 FALSE  
#> 3 120.       120.    9625452             10224 FALSE
```

## Choose a score

| Score | Pairs peaks with | Use it to find |
|----|----|----|
| `"cosine"` | The same m/z | The same compound |
| `"modified_cosine"` | The same m/z, or shifted by the precursor difference | A compound with one change from a library entry |
| `"neutral_loss"` | The same distance from the precursor | A compound that loses the same groups |

The last two are for compounds that aren’t in your library, so leave
`precursor_tolerance` at `NULL`. Set `exclude_precursor` too. Otherwise
two precursors that did not fragment pair with each other, whatever they
are.

## Read the result with care

- **Compare scores only between runs of the function with the same
  settings.** Square-root intensities, the tolerance and the smallest
  peak kept all change the number. `result$processing` records them.
- **Check `matched_peaks`.** A high score from one or two peaks says
  little.
- **Check `gap`.** It is the lead over the next compound in *your*
  library.
- **Confirm with a standard.** Run it on the same method and compare the
  retention time. The result never claims an identity.
