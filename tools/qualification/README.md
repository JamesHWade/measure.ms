# Check the readers against other software

These scripts compare measure.ms with readers that share none of its decoding
code. Run them after changing how a file is opened or loaded, or after a new
release of mzR or ncdf4.

| Format | Compared with |
|---|---|
| mzML and mzXML | [Pyteomics](https://pyteomics.readthedocs.io), which decodes in Python |
| ANDI-MS | `measure::measure_read_andi_ms()`, which decodes NetCDF-3 in base R |

`oracle.py` summarizes each mzML or mzXML file with Pyteomics. `compare.R` then
loads the same file with measure.ms and compares scan metadata, the first
precursor, and a SHA-256 digest of every m/z, intensity and time array. A digest
matches only when every value is identical.

For ANDI-MS, `compare.R` reads the file as it is and again after `nccopy` turns
it into NetCDF-4. `nccopy` comes with the NetCDF C library.

```sh
uv run tools/qualification/oracle.py /tmp/oracle run.mzML run.mzXML
Rscript tools/qualification/compare.R /tmp/oracle run.mzML run.mzXML run.cdf
```

## Results

All of these files matched on 2026-12-31 with mzR 2.48.0, ncdf4 1.24, Pyteomics
5.0.2 and measure at commit 6715779d.

| Measured file | Contents | Source |
|---|---|---|
| `threonine_i2_e35_pH_tree.mzXML` | 55 scans, MS levels 1 to 4 | msdata |
| `LockMass_test.mzXML` | 400 scans | msdata |
| `MM14.mzML` | 112 scans | msdata |
| `MSMSpos20_6.mzML` | 1,973 scans, MS levels 1 and 2 | msdata |
| `iontrap/extracted.mzML` | 144 scans, MS levels 1 to 3 | msdata |
| `CEMS_10ppm.mzML` | 982 scans | msdata |
| `HAM004_641fE_14-11-07--Exp1.extracted.mzML` | 1 profile scan | msdata |
| `MRM-standmix-5.mzML` | 138 chromatograms | msdata |
| `a0806_077.cdf` | 3,236 scans, 626,596 points | PyMassSpec |
| `gc01_0812_066.cdf` | 9,865 scans, 554,826 points | PyMassSpec |
| `MM-10.0_1_no_processing.cdf` | 7,062 scans, 3,396,822 points | PyMassSpec |

msdata is the Bioconductor package, version 0.53.1. The PyMassSpec files are in
`pyms-data` at commit 46b3c0f5fda102672b34c687f03934da97cc7d28. Both are under
the GPL, so the files are not copied into this repository.

The synthetic files in `inst/extdata` and `tests/testthat/fixtures` matched too,
as did `tiny.pwiz.1.1.mzML` from the HUPO-PSI mzML examples.

## What this does not cover

- No measured file here uses MS-Numpress or NetCDF-4. The Numpress check uses a
  synthetic file, and the NetCDF-4 files are converted from classic ones.
- mzR writes 0 for a precursor value the file leaves out. measure.ms returns
  `NA` for every such 0, and `compare.R` treats the two as equal.
- `ko15.CDF` from msdata is refused. Its arrays were cut down, but its point
  counts were not, so its scans overlap.
