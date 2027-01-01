# Changelog

## measure.ms 0.0.0.9000

- [`measure_ms_open()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_open.md)
  lists the scans of an mzML or mzXML file without loading the spectra,
  including files with MS-Numpress compression. You can supply a
  polarity or spectrum type for scans that leave it out.
- [`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md)
  loads chosen scans into a measure acquisition and records what mzR
  leaves out.
- [`measure_ms_extract()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_extract.md)
  returns total and extracted ion traces from files that are too large
  to load, reading one page of spectra at a time.
- [`measure_ms_chromatograms()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_chromatograms.md)
  loads stored chromatograms, such as SRM and MRM transitions, into a
  measure record.
- All of these except
  [`measure_ms_chromatograms()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_chromatograms.md)
  also read ANDI-MS files through ncdf4, in both the classic NetCDF-3
  and the NetCDF-4 form.
- The guide [Read runs that core measure
  cannot](https://jameshwade.github.io/measure.ms/articles/read-runs.html)
  shows each reader on measured files.
- [`measure_ms_ions()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_ions.md)
  calculates the m/z and isotope pattern of an adduct from a formula.
  The result works as the targets of
  [`measure::measure_ms_targets()`](https://jameshwade.github.io/measure/reference/measure_ms_targets.html).
- [`measure_ms_match()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_match.md)
  compares fragment spectra with a library by cosine, modified cosine or
  neutral-loss score. It returns every candidate with the paired peaks
  behind its score.
- [`measure_ms_centroid()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_centroid.md)
  turns profile spectra into centroids and leaves the original as it
  was. Each centroid points back to a profile point.
- [`measure_ms_features()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_features.md)
  finds the ions that rise and fall over a run without a list of
  targets, through the centWave and matched filter methods of xcms. The
  result works as the observations of
  [`measure::measure_correspondence()`](https://jameshwade.github.io/measure/reference/measure_correspondence.html).
- [`measure_ms_align()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_align.md)
  corrects the drift in retention time between runs. It stops if two
  runs have no more in common than chance would give. The guide [Find
  ions without a target
  list](https://jameshwade.github.io/measure.ms/articles/find-features.html)
  uses both on measured runs.
- The aligned features work directly as the observations of
  [`measure::measure_correspondence()`](https://jameshwade.github.io/measure/reference/measure_correspondence.html),
  which compares their aligned times. This needs measure 0.0.1.9005 or
  later, because older versions ignore those times within a method
  without saying so
  ([\#15](https://github.com/JamesHWade/measure.ms/issues/15)).
- The package registers with measure as the mass spectrometry pack.
