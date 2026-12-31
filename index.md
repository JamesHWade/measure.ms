# measure.ms

measure.ms extends [measure](https://github.com/JamesHWade/measure) to
mass spectrometry work that needs specialist software. It is new, and so
far it only registers itself with measure. No readers or analysis
functions have been added yet.

Planned work, in order:

1.  Read compressed mzML, mzXML and very large runs through the
    Bioconductor packages Spectra and mzR ([measure
    \#335](https://github.com/JamesHWade/measure/issues/335)).
2.  Pick peaks in profile scans, find features without a target list,
    and align retention times across runs ([measure
    \#336](https://github.com/JamesHWade/measure/issues/336)).
3.  Calculate ion masses from formulas and compare fragment spectra with
    a library ([measure
    \#337](https://github.com/JamesHWade/measure/issues/337)).

measure already reads ordinary mzML and ANDI-MS files and extracts ion
chromatograms. The [package
boundary](https://github.com/JamesHWade/measure/blob/main/inst/specs/ms-backend-boundary-v1.md)
records which package owns each task.

## Installation

``` r

# install.packages("pak")
pak::pak("JamesHWade/measure.ms")
```
