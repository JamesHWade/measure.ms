# Package index

## Read runs

Open mass spectrometry files and load the scans you need

- [`measure_ms_open()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_open.md)
  : Open a mass spectrometry run without loading its spectra
- [`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md)
  : Load scans from a run into a measure acquisition
- [`measure_ms_extract()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_extract.md)
  : Extract ion traces without loading the whole run
- [`measure_ms_chromatograms()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_chromatograms.md)
  : Load stored chromatograms into a measure record

## Find peaks

Find ions without a target list and put several runs on one time axis

- [`measure_ms_centroid()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_centroid.md)
  : Turn profile spectra into centroids
- [`measure_ms_features()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_features.md)
  : Find ions that rise and fall over a run
- [`measure_ms_align()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_align.md)
  : Put the retention times of several runs on one axis

## Interpret ions and fragments

Calculate the ions to look for and compare fragments with a library

- [`measure_ms_ions()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_ions.md)
  : Calculate the ions to look for from chemical formulas
- [`measure_ms_match()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_match.md)
  : Compare fragment spectra with a library
