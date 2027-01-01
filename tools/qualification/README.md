# Check results against other software

These scripts compare measure.ms with software that shares none of its code. Run
the file checks after changing how a file is opened or loaded, or after a new
release of mzR or ncdf4. Run the [ion checks](#ion-masses-and-isotope-patterns)
after changing `measure_ms_ions()` or after a new release of enviPat, and the
[score checks](#library-scores) after changing `measure_ms_match()`. Run the
[centroid checks](#centroids) after changing `measure_ms_centroid()`, and the
[feature checks](#features) after changing `measure_ms_features()` or after a new
release of xcms, and the [alignment check](#alignment) after changing
`measure_ms_align()`.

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
  counts were not, so its scans overlap. The runs in faahKO have the same fault.
  `repair_counts.R` writes a corrected copy, which the alignment check uses.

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

## Centroids

`centroid_compare.R` picks the peaks of a measured profile run with
`measure_ms_centroid()` and with PeakPickerHiRes from
[OpenMS](https://openms.de), then checks that each finds the other's peaks. It
needs uv.

```sh
Rscript tools/qualification/centroid_compare.R pool1.mzML 2000
```

Results on 2026-12-31 with pyOpenMS 3.5.0, for peaks of at least 2,000 counts:

| Run | Our peaks that OpenMS finds | OpenMS peaks that we find | OpenMS peaks we join to a neighbor |
|---|---|---|---|
| `20171016_POOL_POS_1_105-134.mzML` | 97.9% of 5,711 | 91.8% of 6,540 | 8.1% |
| `20171016_POOL_POS_3_105-134.mzML` | 97.6% of 5,430 | 92.1% of 6,187 | 7.8% |

Both are measured quadrupole time-of-flight runs of pooled serum from the
Bioconductor package MsDataHub, with 1.7 million points each.

The first limits asked for 98% of peaks within 10 ppm and a middle difference of at
most 2 ppm. The runs missed them for two reasons, and neither is an error in one
of the programs:

- **Position.** OpenMS reports the top of a fitted curve. `measure_ms_centroid()`
  reports a weighted mean. These peaks have a tail toward higher m/z, so the mean
  is 0.0003 higher, or 3 ppm at m/z 110. One sampling step is 0.0015.
- **Shoulders.** OpenMS lists shoulders on a tail as peaks of their own. The
  `valley` rule joins them unless the signal between falls below half.

The script now matches peaks within 0.003 and counts joined shoulders separately.
It requires 97% in each direction.

Simulated peaks give a check with a known answer. With 4 or 12 points across the
half height and 10,000 counts at the top, the typical error is 0.3 ppm. At 100
counts it is 1.5 to 2.6 ppm. Noise splits weak, wide peaks: with 12 points across the
half height, 22% at 30 counts and 0.2% at 100.

The choice of weights was made on the same data. Four ways to locate a peak were
compared on simulated peaks and on serine in both runs:

| Method | Error, simulated at 1,000 counts | Scatter between scans, serine |
|---|---|---|
| Weighted by height above a quarter of the maximum (used) | 0.5 to 0.8 ppm | 1.3 to 1.8 ppm |
| Weighted by height | 0.9 to 1.4 ppm | 1.8 to 2.2 ppm |
| Fitted parabola | 0.4 to 0.8 ppm | 1.5 to 2.0 ppm |
| `MsCoreUtils::refineCentroids(k = 2)` | 1.9 to 12 ppm | 5.3 to 6.3 ppm |

## Features

### LC-MS with centWave

`features_compare.R` looks for peaks in two measured runs of the same sample, with
`measure_ms_features()` and with OpenMS. OpenMS links centroids from scan to scan
and splits each trace where the smoothed signal dips, so it uses no wavelets. Both
programs get the same centroids. The script needs uv.

```sh
Rscript tools/qualification/features_compare.R pool1.mzML pool3.mzML 2 10 2000
```

The rules for which peaks count, and the limit of 80% in each direction, were set
on two serum runs. The script then ran unchanged on two pesticide runs that had not
been used for anything here. They are the same mixture, acquired in two ways.
Results on 2026-12-31 with xcms 4.12.0 and pyOpenMS 3.5.0:

| Run | Our features | Found in both runs | Of those, in OpenMS | OpenMS peaks | Found in both runs | Of those, in ours |
|---|---|---|---|---|---|---|
| **New data** | | | | | | |
| `PestMix1_DDA.mzML` | 119 | 115 | 100% | 118 | 118 | 100% |
| `PestMix1_SWATH.mzML` | 93 | 93 | 100% | 95 | 94 | 96.8% |
| **Used to set the rules** | | | | | | |
| `POS_1` | 170 | 146 | 90.4% | 146 | 131 | 84.7% |
| `POS_3` | 161 | 145 | 91.0% | 126 | 114 | 86.8% |

All four are measured runs from MsDataHub. The serum runs are the ones in the
centroid check. The pesticide runs used peak widths of 3 to 30 s, as in the xcms
tutorial for these files, and a height of 100 counts. A first try with 2,000 counts,
the value for serum, left no repeating OpenMS peaks to compare. The tallest peak in
these runs has 8,000 counts.

For serum, the plan had been to ask for 90% of all OpenMS peaks, but only 63%
matched. Many of the rest were long stretches of background from ions such as m/z
124.0866, or slopes that end at the edge of a trace. That is why the rules leave such
peaks out.

The serum peaks we miss are mostly weak or lie on a strong background. The largest is at
163 s on m/z 124.0866. It has 25,000 counts, but the same ion reaches 200,000
elsewhere in the run. Lowering `min_snr` from 10 to 1 doesn't bring it back.

Weak features repeat less often. In `POS_1`, 91% of features with at least 3,000 counts
appear in the other run, 79% with at least 1,000 and 47% with at least 100. If the
times are shifted by 80 s, about 1% match by chance.

Shuffling the scans of a run destroys its real peaks. centWave still returned 91
features instead of 480, because a few tall points can land next to each other.

Simulated runs have a known answer. In four runs with 200 noise points per scan,
centWave found all 240 separate ions between 300 and 100,000 counts and added none
of its own. Half of the areas were at least 1.6% low, and 90% were between 3.5% low
and 0.3% high. When two peaks of one ion were 1.3 or 1.7 times their half-height width
apart, it found 70 of 80.

The time of a feature is the center of the best wavelet, as in xcms. In the serum runs,
only 34% to 37% of these times are those of the tallest point, and 87% to 92% are within
two scans of it. The center is the better estimate. In three simulated runs with a scan
every 0.5 s, its median error was 0.11 s for ions below 2,000 counts, against 0.26 s for
the tallest point. Above 10,000 counts, the two were about equal.

### GC-MS with matched filtering

`gc_compare.R` compares matched filtering with
[PyMassSpec](https://pymassspec.readthedocs.io), which looks for moments when
several ions reach a maximum together. It needs uv.

```sh
Rscript tools/qualification/gc_compare.R a0806_077.cdf 5 10000
```

| Run | Peak width | PyMassSpec peaks with three rising ions | Found | Rising ions found |
|---|---|---|---|---|
| **New data** | | | | |
| `MM-10.0_1_no_processing.cdf` | 2.5 s | 112 | 99.1% | 99.5% of 1,507 |
| **Used to choose the default** | | | | |
| `a0806_077.cdf` | 5 s | 86 | 97.7% | 97.5% of 1,073 |
| `gc01_0812_066.cdf` | 5 s | 109 | 98.2% | 99.2% of 1,486 |

An ion is rising if it reaches three times its median within 15 seconds. The limit
of 90% was set before the first comparison, which failed with 67% and 66%. The cause
was the signal-to-noise ratio in xcms. For matched filtering it divides by the average
signal in an m/z slice, and that average includes the peaks. At the xcms default of
10, tall peaks of m/z 73 hid clear ones that were 20 times smaller. So
`measure_ms_features()` sets no limit on the ratio for this method and leaves the
choice to `min_height`. It also lifts the xcms limit of five peaks per slice. The
third run was first used after that change.

### A fault in xcms

In xcms 4.12.0, the ion trace behind centWave can add the last point of the scan
before. This happens when the last point of a scan and the first point of the next
belong to the same ion. A simulated run of one ion with a height of 5,020 came back as
9,739. The trace also leaves out the final point of the last scan.
`measure_ms_features()` avoids both by ending every scan with a zero above the highest
m/z. The runs above gave the same features with and without the zeros.

### Why xcms

| Option | Decision |
|---|---|
| `centWave` | Used for accurate-mass runs. |
| `matchedFilter` | Used for low-resolution runs. |
| A detector written for this package | Not written. Peaks from centWave repeat between runs about as often as those from OpenMS, and a new method would need the same checks from the start. |
| `obiwarp` and peak groups | Not used. See [why alignment is separate](#why-measurems-has-its-own-alignment). |

xcms brings about 150 packages, so it is only suggested. measure.ms calls the
functions that take plain vectors and doesn't use the xcms classes. xcms is under the
GPL, and no part of it is copied here.

## Alignment

`align_compare.R` compares `measure_ms_align()` with the obiwarp method of xcms.
measure.ms pairs the features it found. Obiwarp uses no features and compares whole
spectra along the run.

Neither shift is known to be right, so the script measures the drift a third way. For
each pair of features, it moves the ion's traces from the two runs against each other
until they correlate best. The error of a method is the median distance between its
shift and this lag. measure.ms is judged only on pairs left out of its fit, a fifth of
them at a time.

```sh
Rscript tools/qualification/repair_counts.R KO/ko15.CDF ko15.cdf
Rscript tools/qualification/align_compare.R \
  centwave 20,80 5000 0.2 60 ko15.cdf ko18.cdf ko19.cdf
Rscript tools/qualification/align_compare.R \
  matched_filter 3 20000 0.2 15 a0806_077.cdf a0806_078.cdf a0806_079.cdf
```

In every run, the error may be at most one scan larger than that of obiwarp. Results on
2026-12-31 with xcms 4.12.0, in scans:

| Run | Pairs measured | No alignment | measure.ms | obiwarp |
|---|---|---|---|---|
| **New LC-MS data**, 1.565 s per scan | | | | |
| `ko18` | 132 | 4.00 | 1.39 | 2.20 |
| `ko19` | 103 | 2.67 | 2.38 | 2.93 |
| `ko21` | 89 | 12.33 | 3.42 | 3.37 |
| `wt18` | 101 | 8.00 | 2.14 | 2.07 |
| `wt19` | 94 | 3.50 | 1.91 | 2.38 |
| `wt21` | 85 | 12.67 | 2.42 | 3.69 |
| **New GC-MS data**, 0.343 s per scan | | | | |
| `a0806_078` | 295 | 0.33 | 0.31 | 0.35 |
| `a0806_079` | 295 | 0.67 | 0.57 | 0.36 |
| `a0806_140` | 239 | 1.00 | 0.35 | 1.30 |
| `a0806_141` | 234 | 3.33 | 0.35 | 1.34 |
| `a0806_142` | 237 | 1.00 | 0.49 | 1.30 |
| **Used to set the rules**, LC-MS | | | | |
| `ko16` | 127 | 7.00 | 1.08 | 1.82 |
| `ko22` | 99 | 6.33 | 2.94 | 2.78 |
| `wt15` | 185 | 1.00 | 0.51 | 0.57 |
| `wt16` | 136 | 8.00 | 0.92 | 1.67 |
| `wt22` | 109 | 7.67 | 2.24 | 3.28 |

The LC-MS runs are in the Bioconductor package faahKO 1.54.0 and are compared with
`ko15`. The GC-MS runs are in PyMassSpec and are compared with `a0806_077`. Neither
set is copied into this repository. Obiwarp ran with m/z bins of 0.6, as in the xcms
tutorial, and otherwise with its defaults. Tuning might improve it.

Two to three scans of error remain in some LC-MS runs. In `ko22` and `wt22`, ions that
elute together drift by different amounts, and one curve can't follow them all. In
`ko19`, alignment gains little.

### Changes to the rules

The first plan was to compare the two shifts directly, with a limit of two scans for
the median difference. `wt22` missed it with 2.29. That result can't say which method
is wrong, so the lag of the ion traces was added, and the rule above was set before the
new data were used.

Reversing the times of a run must make `measure_ms_align()` stop. The first version
checked only how widely the pairs were spread, and it accepted seven of the 11 new runs
when reversed. Now it counts the pairs near the curve and compares the count with what
chance gives. It refuses all 16 reversed runs. It was then tried on two unrelated GC-MS
studies, `a0806_077` and `gc01_0812_066`, which it had not seen. It refused them too,
with 13 pairs near the curve where chance gives up to 35.

The limit of twice the chance count comes from 400 control runs, made by reversing the
runs above or moving their times. With `max_shift` from 3 to 200 s, one control reached
exactly two times the chance count, and none went above it. The real runs reached at
least 4.5 times the chance count when `max_shift` was 60 s for LC-MS and 15 s for GC-MS.
When it was about as small as the drift, some real runs were refused.

The `span` hardly matters here. From 0.1 to 1, the average error in the five runs used
to set the rules stayed between 2.3 and 2.5 s.

### Why measure.ms has its own alignment

| Option | Decision |
|---|---|
| `obiwarp` | Not used. xcms offers it only for its own run classes, and it was less accurate on 12 of the 16 runs above. |
| Peak groups | Not used. The method needs features that are already grouped across runs. In measure, `measure_correspondence()` does the grouping, after alignment. |
| Peak-density grouping | Not used. It groups features by m/z and by where their times pile up. `measure_correspondence()` also keeps the evidence for each match and the candidates it rejected. |
| A curve through paired features | Used. It needs only the feature table, so it also works for features from other software, and it runs without xcms. |
