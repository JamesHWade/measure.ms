# measure.ms

measure.ms extends [measure](https://github.com/JamesHWade/measure) to mass
spectrometry files and methods that need specialist software. measure already
reads ordinary mzML and ANDI-MS files. This package reads the ones it does not:

- mzML with MS-Numpress compression
- mzML with only chromatograms, as in SRM and MRM runs
- mzXML
- ANDI-MS in NetCDF-4 form
- any of these when the run is too large to load

## Installation

```r
# install.packages(c("pak", "BiocManager"))
pak::pak("JamesHWade/measure.ms")
BiocManager::install("mzR") # mzML and mzXML
install.packages("ncdf4") # ANDI-MS
```

## Read a run

The [guide to reading runs](https://jameshwade.github.io/measure.ms/articles/read-runs.html)
works through measured data and lists what each file format keeps.

`measure_ms_open()` lists the scans and leaves the spectra on disk.
`measure_ms_collect()` loads the scans you choose into the record that measure
uses, so functions such as `measure::measure_ms_trace()` work on it directly.

```r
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

Values the file does not declare stay `NA`. Fields that could not be carried
over are listed in `measure::measure_parser(ms1)$omitted_fields`.

## Trace ions in a run too large to load

`measure_ms_extract()` reads one page of spectra at a time and keeps only the
sums.

```r
measure_ms_extract(
  run,
  polarity = "positive",
  ms_level = 1,
  mz_ranges = list(tic = NULL, caffeine = c(195.08, 195.10))
)
```

## Load SRM and MRM transitions

`run$chromatograms` lists each stored chromatogram with its precursor, product
and collision energy. `measure_ms_chromatograms()` loads them as curves.

```r
run <- measure_ms_open("mrm.mzML")
run$chromatograms
measure_ms_chromatograms(run, "standard", "inj-1", "file-1")
```

## What comes next

- Peak picking in profile scans, feature detection without a target list, and
  retention alignment
  ([#336](https://github.com/JamesHWade/measure/issues/336))
- Ion masses from formulas, and comparison with spectral libraries
  ([#337](https://github.com/JamesHWade/measure/issues/337))

The [package boundary](https://github.com/JamesHWade/measure/blob/main/inst/specs/ms-backend-boundary-v1.md)
records which package owns each task.
