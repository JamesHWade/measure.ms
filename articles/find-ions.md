# Look for a compound by its formula

[`measure_ms_ions()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_ions.md)
turns a formula and an adduct into the m/z values to look for. This
guide calculates the ions of two compounds, finds them in a measured
run, and checks one of them against its isotope pattern.

The run is a capillary electrophoresis measurement of a standard mixture
from the Bioconductor package
[msdata](https://bioconductor.org/packages/msdata). Its documentation
says it contains lysine at 10 ppm and paracetamol at 50 ppm. To follow
along, install the packages that read the file and hold the isotope
data:

``` r

BiocManager::install(c("mzR", "msdata"))
install.packages("enviPat")
```

## Calculate the ions

``` r

library(measure.ms)
library(ggplot2)
options(pillar.sigfig = 7) # print m/z to four decimal places

compounds <- data.frame(
  candidate_id = c("lysine", "paracetamol"),
  formula = c("C6H14N2O2", "C8H9NO2")
)
ions <- measure_ms_ions(compounds, "[M+H]+")
ions[c("candidate_id", "ion_id", "mz", "ion_formula")]
#> # A tibble: 2 × 4
#>   candidate_id ion_id       mz ion_formula
#>   <chr>        <chr>     <dbl> <chr>      
#> 1 lysine       [M+H]+ 147.1128 C6H15N2O2  
#> 2 paracetamol  [M+H]+ 152.0706 C8H10NO2
```

Write the adduct in the usual notation, with a formula for each group
gained or lost. For example, use `[M+C2H3N+H]+` for a protonated
molecule with acetonitrile.

## Find them in a run

The table works as the `targets` of
[`measure::measure_ms_targets()`](https://jameshwade.github.io/measure/reference/measure_ms_targets.html),
which looks for a peak at each m/z. This run is small enough to load
whole:

``` r

path <- system.file("CE-MS", "CEMS_10ppm.mzML", package = "msdata")
run <- measure_ms_open(path)

record <- measure_ms_collect(
  run,
  sample_id = "standards",
  injection_id = "inj-1",
  channel_id = "qtof",
  stream_id = "ms1",
  source_id = "file-1"
)
found <- measure::measure_ms_targets(
  record,
  "ms1",
  polarity = "positive",
  targets = ions,
  time_range = range(run$scans$retention_time),
  tolerance = 20,
  tolerance_unit = "ppm"
)
found$summary[c("candidate_id", "mz", "status", "apex_time", "height")]
#> # A tibble: 2 × 5
#>   candidate_id       mz status   apex_time   height
#>   <chr>           <dbl> <chr>        <dbl>    <dbl>
#> 1 lysine       147.1128 detected  414.6    192808.4
#> 2 paracetamol  152.0706 detected  840.7960 207590.7
```

Lysine peaks at 415 seconds and paracetamol at 841 seconds.

## Check the isotope pattern

About 1% of carbon is carbon-13, so an ion also gives a smaller peak
near one m/z unit higher. Its size depends on how many carbon atoms the
ion has. Ask for the peaks to be combined by nominal mass:

``` r

lysine <- measure_ms_ions(
  compounds[1, ],
  "[M+H]+",
  isotopes = "combined",
  min_abundance = 0.005
)
lysine[c("ion_id", "mz", "relative_abundance")]
#> # A tibble: 3 × 3
#>   ion_id           mz relative_abundance
#>   <chr>         <dbl>              <dbl>
#> 1 [M+H]+     147.1128        1          
#> 2 [M+H]+ M+1 148.1156        0.07468802 
#> 3 [M+H]+ M+2 149.1175        0.006534606
```

Now add up the measured intensity within 0.01 of each m/z, over the
scans where lysine is at least a tenth of its tallest point:

``` r

windows <- lapply(lysine$mz, function(mz) mz + c(-0.01, 0.01))
names(windows) <- lysine$isotope

traces <- measure_ms_extract(
  run,
  polarity = "positive",
  ms_level = 1,
  mz_ranges = windows
)
main <- traces[traces$trace == "M", ]
peak <- main$scan_id[main$value > max(main$value) / 10]
measured <- tapply(traces$value, traces$trace, function(x) {
  sum(x[main$scan_id %in% peak])
})
lysine$measured <- as.numeric(measured[lysine$isotope] / measured[["M"]])
lysine[c("ion_id", "relative_abundance", "measured")]
#> # A tibble: 3 × 3
#>   ion_id     relative_abundance    measured
#>   <chr>                   <dbl>       <dbl>
#> 1 [M+H]+            1           1          
#> 2 [M+H]+ M+1        0.07468802  0.07396109 
#> 3 [M+H]+ M+2        0.006534606 0.006254773
```

The two agree to within a tenth of a percent of the main peak. A single
spectrum is noisier, but shows what else is there. This is the scan at
the top of the lysine peak:

``` r

apex <- found$summary$apex_time[found$summary$candidate_id == "lysine"]
spectrum <- record$scans$.measures[[match(apex, record$scans$retention_time)]]
spectrum <- data.frame(
  mz = spectrum$location,
  percent = 100 * spectrum$value / max(spectrum$value)
)

ggplot(subset(spectrum, percent > 0.1), aes(mz, percent)) +
  geom_segment(aes(xend = mz, yend = 0.1), color = "#6C5B7B") +
  geom_point(
    aes(y = 100 * relative_abundance, shape = "Calculated for lysine"),
    data = lysine,
    size = 3
  ) +
  scale_shape_manual(values = 1) +
  scale_y_log10() +
  labs(x = "m/z", y = "Intensity (% of largest)", shape = NULL) +
  theme_minimal() +
  theme(legend.position = "top")
```

![The measured spectrum at the top of the lysine peak from m/z 147 to
152, drawn as vertical lines on a log scale from 0.1 to 100 percent of
the largest line. Circles mark the calculated isotope peaks at m/z
147.113, 148.116 and 149.117, and each sits at or close to the top of a
line. Other lines stand beside the first two, near m/z 147.168 at about
40 percent and m/z 148.172 at about 2
percent.](find-ions_files/figure-html/plot-pattern-1.png)

The lines at m/z 147.168 and 148.172 belong to something else. They are
present in every scan. A window wide enough to include them would spoil
the comparison.

The measured pattern fits an ion with this formula. The file stops at
m/z 153, so it can’t show the M+1 peak of paracetamol.

## What a match tells you

A matching m/z and isotope pattern supports a formula. It can’t tell
isomers apart: leucine and isoleucine give the same ions in every column
of this table. Compare the retention time with a standard, or the
fragments with a reference spectrum, before you name a compound.

[`measure_ms_ions()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_ions.md)
also leaves these judgments to you:

- **Whether the adduct forms.** It checks only that the molecule has the
  atoms to lose.
- **Whether the sample has natural isotopes.** It uses average natural
  abundances for every atom without a label. Carbon-13 varies by source,
  which matters most for large molecules.
- **Whether peaks overlap in your instrument.** `"combined"` assumes
  that peaks of the same nominal mass can’t be separated. `"resolved"`
  lists them one by one.

The table records where its numbers came from:

``` r

attr(lysine, "processing")
#> $version
#> [1] 1
#> 
#> $operation
#> [1] "ion_masses"
#> 
#> $package
#> [1] "measure.ms"
#> 
#> $package_version
#> [1] "0.0.0.9000"
#> 
#> $isotope_source
#> [1] "enviPat"
#> 
#> $isotope_source_version
#> [1] "2.8"
#> 
#> $electron_mass
#> [1] 0.0005485799
#> 
#> $isotopes
#> [1] "combined"
#> 
#> $min_abundance
#> [1] 0.005
#> 
#> $assumptions
#> [1] "Unlabeled elements have natural isotope abundance"
#> [2] "Labeled atoms are fully labeled"                  
#> [3] "Every requested adduct can form"
```
