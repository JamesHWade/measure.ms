# Compare fragment spectra with a library

Score each MS/MS scan against reference spectra and return every
candidate that passes your limits, with the peaks behind its score. The
result ranks similar spectra. It does not identify a compound.

## Usage

``` r
measure_ms_match(
  x,
  library,
  score = c("cosine", "modified_cosine", "neutral_loss"),
  ...,
  tolerance,
  tolerance_unit = c("mz", "ppm"),
  precursor_tolerance = NULL,
  scans = NULL,
  mz_power = 0,
  intensity_power = 0.5,
  min_intensity = 0,
  exclude_precursor = NULL,
  min_matched_peaks = 1,
  max_candidates = 10
)
```

## Arguments

- x:

  A
  [`measure::measure_acquisition()`](https://jameshwade.github.io/measure/reference/measure_acquisition.html)
  with centroid fragment scans, such as one from
  [`measure_ms_collect()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_collect.md).

- library:

  A data frame with one row per reference spectrum:

  - `spectrum_id`: a unique name for the spectrum.

  - `candidate_id`: the compound it belongs to. Several spectra can
    share one.

  - `precursor_mz` and `polarity`.

  - `peaks`: a list of data frames with columns `mz` and `intensity`.

  Other columns, such as a name or collision energy, are carried
  through.

- score:

  How to pair the peaks of two spectra:

  - `"cosine"`: peaks with the same m/z.

  - `"modified_cosine"`: peaks with the same m/z, or whose m/z differs
    by the difference between the two precursors. It can find a compound
    that differs from a library entry by one change, such as an added
    methyl group.

  - `"neutral_loss"`: peaks at the same distance from their own
    precursor.

- ...:

  These dots are for future extensions and must be empty.

- tolerance:

  Largest m/z difference between two paired peaks.

- tolerance_unit:

  `"mz"`, or `"ppm"` of the library m/z.

- precursor_tolerance:

  Largest difference between the two precursors, in `tolerance_unit`.
  `NULL` compares every library spectrum of the same polarity. Use
  `NULL` to look for related compounds with `"modified_cosine"` or
  `"neutral_loss"`.

- scans:

  Values of `x$scans$scan_id` to compare. `NULL` uses every scan above
  MS level 1.

- mz_power, intensity_power:

  Each peak counts as `mz^mz_power * intensity^intensity_power`. The
  defaults ignore m/z and take the square root of intensity, which keeps
  one tall peak from deciding the score.

- min_intensity:

  Leave out peaks smaller than this fraction of the largest peak in
  their spectrum.

- exclude_precursor:

  Leave out peaks within this many m/z units of the precursor. `NULL`
  keeps them. A precursor that did not fragment pairs with any other one
  under `"modified_cosine"` and `"neutral_loss"`, and raises the score
  of unrelated compounds.

- min_matched_peaks:

  Leave out candidates with fewer paired peaks.

- max_candidates:

  Return this many library spectra per scan, and any that tie with the
  last one. The count in `scans` includes the rest.

## Value

A list with three parts.

`scans` has one row per scan: `scan_id`, `retention_time`, `polarity`,
`precursor_mz`, `peak_count`, `compared` (library spectra scored),
`candidates` (library spectra that passed), `best_score`, `gap` (how far
the best score is above the next compound, or `NA` with one compound)
and `status`:

- `"candidates"`: at least one library spectrum passed.

- `"no_candidates"`: none did.

- `"no_precursor"`: the comparison needs a precursor m/z and the scan
  has none.

- `"no_peaks"`: no peaks were left to compare.

`candidates` has one row per library spectrum returned, best first:
`scan_id`, `rank`, the library columns, `score`, `matched_peaks`,
`library_peaks`, `precursor_difference` (scan minus library) and
`matches`, a list of tables with the paired peaks. `shifted` marks pairs
that match only after allowing for the precursor difference. Tied scores
share a rank.

`processing` records the settings, the score definition, and a digest of
the library.

## Scores

Each peak can be used once. When a peak could pair with several others,
the pairs are chosen to give the highest total. The score is the sum of
the products of the paired peaks, divided by the square root of the
product of each spectrum's sum of squares. It runs from 0 to 1.

If the two precursors differ by no more than `tolerance`,
`"modified_cosine"` equals `"cosine"`.

These definitions agree with the exact scores in the Python package
matchms. Scores depend on every setting here, so compare only scores
made with the same settings.

## What a score tells you

A high score means that two spectra look alike. Isomers often have
nearly the same spectrum, and a score from one or two paired peaks means
little. Look at `matched_peaks`, the gap to the next candidate, and the
retention time of a standard before you name a compound. A compound that
is missing from the library cannot be a candidate.

## See also

[`measure_ms_ions()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_ions.md)
for evidence from the intact ion.

## Examples

``` r
# Two library spectra with made-up intensities.
library <- tibble::tibble(
  spectrum_id = c("caffeine-20", "theophylline-20"),
  candidate_id = c("caffeine", "theophylline"),
  precursor_mz = c(195.0877, 181.0720),
  polarity = "positive",
  peaks = list(
    data.frame(mz = c(110.0713, 138.0662, 195.0877), intensity = c(20, 100, 60)),
    data.frame(mz = c(96.0556, 124.0505, 181.0720), intensity = c(20, 100, 60))
  )
)

# A made-up scan of caffeine, which is theophylline with one more methyl group.
x <- measure::measure_acquisition(
  measure::measure_record(
    samples = tibble::tibble(sample_id = "tea"),
    injections = tibble::tibble(injection_id = "inj-1", sample_id = "tea"),
    channels = tibble::tibble(channel_id = "ms")
  ),
  streams = tibble::tibble(
    stream_id = "ms2",
    injection_id = "inj-1",
    channel_id = "ms",
    kind = "ms",
    time_unit = "s",
    mz_unit = "m/z"
  ),
  scans = tibble::tibble(
    scan_id = "scan-1",
    stream_id = "ms2",
    scan_index = 1L,
    scan_status = "acquired",
    retention_time = 60,
    polarity = "positive",
    ms_level = 2L,
    spectrum_type = "centroid",
    .measures = list(
      measure::new_measure_tbl(c(110.0712, 138.0664, 195.0879), c(15, 90, 70))
    )
  )
)
x <- measure::measure_set_ms_metadata(
  x,
  measure::measure_ms_metadata(
    precursors = tibble::tibble(scan_id = "scan-1", selected_ion_mz = 195.0878)
  )
)
result <- measure_ms_match(x, library, "modified_cosine", tolerance = 0.005)
result$candidates[c("rank", "candidate_id", "score", "matched_peaks")]
#> # A tibble: 2 × 4
#>    rank candidate_id score matched_peaks
#>   <int> <chr>        <dbl>         <int>
#> 1     1 caffeine     0.997             3
#> 2     1 theophylline 0.997             3
# The score alone can't choose between them. The shifted pairs show why.
result$candidates$matches[[2]]
#> # A tibble: 3 × 5
#>      mz library_mz intensity library_intensity shifted
#>   <dbl>      <dbl>     <dbl>             <dbl> <lgl>  
#> 1  110.       96.1        15                20 TRUE   
#> 2  138.      124.         90               100 TRUE   
#> 3  195.      181.         70                60 TRUE   

# The scan points up and the library spectrum of theophylline points down.
scan <- x$scans$.measures[[1]]
reference <- library$peaks[[2]]
plot(
  scan$location,
  100 * scan$value / max(scan$value),
  type = "h",
  xlim = c(90, 200),
  ylim = c(-100, 100),
  xlab = "m/z",
  ylab = "Relative intensity (%)",
  main = "Made-up scan (black) and theophylline spectrum (red)"
)
lines(reference$mz, -reference$intensity, type = "h", col = "red")
abline(h = 0, col = "gray50")
```
