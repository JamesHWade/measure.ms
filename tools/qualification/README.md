# Check results against other software

These scripts compare measure.ms with software that shares none of its code. Run
the file checks after changing how a file is opened or loaded, or after a new
release of mzR or ncdf4. Run the [ion checks](#ion-masses-and-isotope-patterns)
after changing `measure_ms_ions()` or after a new release of enviPat, and the
[score checks](#library-scores) after changing `measure_ms_match()`.

## Files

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

### Results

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

### What this does not cover

- No measured file here uses MS-Numpress or NetCDF-4. The Numpress check uses a
  synthetic file, and the NetCDF-4 files are converted from classic ones.
- mzR writes 0 for a precursor value the file leaves out. measure.ms returns
  `NA` for every such 0, and `compare.R` treats the two as equal.
- `ko15.CDF` from msdata is refused. Its arrays were cut down, but its point
  counts were not, so its scans overlap.

## Ion masses and isotope patterns

`ions_oracle.py` calculates 9 adducts of 17 compounds, from caffeine to insulin
dimers. They include elements with many isotopes (tin, platinum, selenium) or
lighter ones (boron, iron), and two labeled compounds. Pyteomics gives the
monoisotopic masses and IsoSpec gives the patterns. The adducts are written out
as atoms, so the check covers the adduct parser too.

```sh
uv run tools/qualification/ions_oracle.py /tmp/ions.csv
Rscript tools/qualification/ions_compare.R /tmp/ions.csv
```

The limits were set before the first comparison. Results on 2026-12-31 with
enviPat 2.8, IsoSpecPy 2.6.3 and Pyteomics 5.0.2:

| Compared | Largest difference | Limit |
|---|---|---|
| Monoisotopic m/z, 153 ions | 0.023 ppm | 0.05 ppm |
| Mean m/z of 1,093 combined peaks | 0.023 ppm | 1 ppm |
| Size of combined peaks | 0.00001% of the largest | 0.1% |
| m/z of 2,638 separate peaks | 0.023 ppm | 0.05 ppm |
| Size of separate peaks | below 0.00001% of the largest | 0.1% |

Two things came out of the first runs, when the size of combined peaks missed its
limit:

- IsoSpec's own table has 1.0788% carbon-13. enviPat and Pyteomics have the IUPAC
  value of 1.07%. For an insulin dimer, that moves some peaks by 1% of the
  largest. The script now gives IsoSpec the Pyteomics table, so the comparison
  tests the calculation and not the choice of table. Natural carbon varies by at
  least this much between sources.
- Adding up enviPat's separate peaks lost up to 0.1% of the largest peak for
  insulin, because it drops small ones. `measure_ms_ions()` now calculates
  combined peaks directly and drops nothing that matters.

## Library scores

`spectra_compare.R` takes 120 measured fragment spectra, scores every pair with
`measure_ms_match()` and with [matchms](https://matchms.readthedocs.io), and
compares all the scores. It needs uv, which installs about 650 MB for matchms the
first time.

```sh
Rscript tools/qualification/spectra_compare.R PestMix1_DDA.mzML
```

The largest difference on 2026-12-31 was 1e-15, against a limit of 1e-9, with
matchms 1.0.0 and clue 0.3.69. The number of paired peaks was the same for every pair.

| Score | Pairs that share peaks, tolerance 0.005 | Tolerance 0.05 |
|---|---|---|
| Cosine | 2,878 of 14,400 | 5,068 |
| Modified cosine | 5,448 of 14,400 | 9,650 |
| Neutral loss | 3,788 of 14,400 | 8,040 |

`PestMix1_DDA.mzML` is a measured pesticide mixture from the Bioconductor package
MsDataHub. Its SHA-256 is
`880678820f34af2b7b7af6c0879e0c196cb1ed658da04b50ea1c141cbc67b713`.

### Why measure.ms has its own scores

- **matchms** has the definitions we want, but needs Python and about 650 MB of
  packages. measure.ms uses it as the check instead.
- **MsCoreUtils** pairs each peak only with its nearest neighbor. When several
  peaks lie within the tolerance, that can miss the best pairing. In a trial on
  this run, its cosine was as much as 0.43 below the matchms score.

The scores here consider every pair within the tolerance and choose the best set
with `clue::solve_LSAP()`.
