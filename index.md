# measure.ms

measure.ms extends [measure](https://github.com/JamesHWade/measure) to
mass spectrometry files and methods that need specialist software.
measure already reads ordinary mzML and ANDI-MS files. This package
reads the ones it does not:

- mzML with MS-Numpress compression
- mzML with only chromatograms, as in SRM and MRM runs
- mzXML
- ANDI-MS in NetCDF-4 form
- any of these when the run is too large to load

It also calculates the ions to look for from a formula, finds ions
without a list, corrects drift in retention time, and compares fragment
spectra with a library.

## Installation

``` r

# install.packages(c("pak", "BiocManager"))
pak::pak("JamesHWade/measure.ms")
BiocManager::install("mzR") # mzML and mzXML
install.packages("ncdf4") # ANDI-MS
install.packages("enviPat") # isotope masses
BiocManager::install("xcms") # peak finding
```

## Read a run

The [guide to reading
runs](https://jameshwade.github.io/measure.ms/articles/read-runs.html)
works through measured data and lists what each file format keeps.

[`measure_ms_open()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_open.md)
lists the scans and leaves the spectra on disk.
[`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md)
loads the scans you choose into the record that measure uses, so
functions such as
[`measure::measure_ms_trace()`](https://jameshwade.github.io/measure/reference/measure_ms_trace.html)
work on it directly.

``` r

library(measure.ms)

run <- measure_ms_open("run.mzXML")
run$scans

survey <- run$scans$scan_index[run$scans$ms_level %in% 1]
ms1 <- measure_ms_collect(
  run,
  sample_id = "mix",
  injection_id = "inj-1",
  channel_id = "ms",
  stream_id = "ms1",
  source_id = "file-1",
  scans = survey
)
measure::measure_ms_trace(ms1, "ms1", "positive", 1L, c(250.4, 250.6))
```

Values the file does not declare stay `NA`. Fields that could not be
carried over are listed in
`measure::measure_parser(ms1)$omitted_fields`.

## Trace ions in a run too large to load

[`measure_ms_extract()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_extract.md)
reads one page of spectra at a time and keeps only the sums.

``` r

measure_ms_extract(
  run,
  polarity = "positive",
  ms_level = 1,
  mz_ranges = list(tic = NULL, caffeine = c(195.08, 195.10))
)
```

## Load SRM and MRM transitions

`run$chromatograms` lists each stored chromatogram with its precursor,
product and collision energy.
[`measure_ms_chromatograms()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_chromatograms.md)
loads them as curves.

``` r

run <- measure_ms_open("mrm.mzML")
run$chromatograms
measure_ms_chromatograms(run, "standard", "inj-1", "file-1")
```

## Turn profile spectra into centroids

Tracing and matching need centroids.
[`measure_ms_centroid()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_centroid.md)
calculates them from profile spectra. It returns a new record, so you
keep the original points.

``` r

centroids <- measure_ms_centroid(profile_record, min_intensity = 100)
```

## Look for a compound by its formula

[`measure_ms_ions()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_ions.md)
calculates the m/z of each adduct, with its isotope pattern if you ask
for one. The result works as the targets of
[`measure::measure_ms_targets()`](https://jameshwade.github.io/measure/reference/measure_ms_targets.html).
The
[guide](https://jameshwade.github.io/measure.ms/articles/find-ions.html)
checks a calculated pattern against a measured one.

``` r

compounds <- data.frame(candidate_id = "caffeine", formula = "C8H10N4O2")
measure_ms_ions(compounds, c("[M+H]+", "[M+Na]+"), isotopes = "combined")
```

## Compare fragment spectra with a library

[`measure_ms_match()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_match.md)
scores each fragment scan against reference spectra and returns every
candidate with the peaks behind its score. The
[guide](https://jameshwade.github.io/measure.ms/articles/match-spectra.html)
compares a measured spectrum with two isomers.

``` r

result <- measure_ms_match(ms2, library, "cosine", tolerance = 0.01)
result$candidates
```

## Find ions without a target list

[`measure_ms_features()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_features.md)
finds every ion that rises and falls over a run, and
[`measure_ms_align()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_align.md)
puts several runs on one time axis. The
[guide](https://jameshwade.github.io/measure.ms/articles/find-features.html)
follows the ions of a serum sample across two injections.

``` r

first <- measure_ms_features(run_1, peak_width = c(2, 10), min_height = 2000)
later <- measure_ms_features(run_2, peak_width = c(2, 10), min_height = 2000)
features <- rbind(first$features, later$features)
measure_ms_align(features, tolerance = 0.01, max_shift = 10)
```

## Which package does what

The [package
boundary](https://github.com/JamesHWade/measure/blob/main/inst/specs/ms-backend-boundary-v1.md)
records which package owns each task.
