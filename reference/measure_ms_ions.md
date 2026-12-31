# Calculate the ions to look for from chemical formulas

Work out the m/z of each candidate for each adduct, with its isotope
pattern if you ask for one. The result can go straight into the
`targets` argument of
[`measure::measure_ms_targets()`](https://jameshwade.github.io/measure/reference/measure_ms_targets.html).

## Usage

``` r
measure_ms_ions(
  candidates,
  adducts,
  isotopes = c("monoisotopic", "combined", "resolved"),
  min_abundance = 0.01
)
```

## Arguments

- candidates:

  A data frame with a unique `candidate_id` and a `formula` for each
  compound. Other columns are carried through.

- adducts:

  Adducts to calculate for every candidate, such as `"[M+H]+"`,
  `"[2M+Na]+"`, `"[M+2H]2+"`, `"[M-H2O+H]+"` or `"[M+CHO2]-"`. Write
  added and lost groups as formulas.

- isotopes:

  Which isotope peaks to return:

  - `"monoisotopic"`: one peak, with the most common isotope of every
    element.

  - `"combined"`: one peak for each nominal mass (M, M+1, M+2, and so
    on) at the abundance-weighted mean m/z. Use it when the instrument
    cannot separate peaks of the same nominal mass.

  - `"resolved"`: one peak for each combination of isotopes.

- min_abundance:

  Leave out isotope peaks smaller than this fraction of the largest
  peak. It does not apply to `"monoisotopic"`.

## Value

A tibble with one row per peak:

- `candidate_id`, `ion_id`: together unique. `ion_id` is the adduct,
  followed by the isotope peak unless it is the monoisotopic one.

- `mz`: calculated m/z, allowing for the mass of the electrons gained or
  lost.

- `formula`, `adduct`, `ion_formula`, `charge`, `polarity`.

- `isotope`: `"M"` for the monoisotopic peak, `"M+1"` for one more
  neutron, and so on. Elements such as boron and iron also give peaks
  below `"M"`.

- `isotope_formula`: which less common isotopes the peak holds, for
  `"resolved"` only.

- `relative_abundance`: size relative to the ion's largest isotope peak,
  from 0 to 1. Peaks of the same nominal mass count together unless
  `isotopes = "resolved"`.

The `processing` attribute records the source and version of the isotope
data, the electron mass and the assumptions.

## Formulas

Formulas can have parentheses, as in `Ca(NO3)2`, and parts joined by a
period or middle dot, as in `CuSO4.5H2O`. Put an isotope label in
brackets, as in `[13C]6H12O6`. `D` means `[2H]`. Labeled atoms count as
fully labeled. Everything else has natural isotope abundance.

## Limits

A matching m/z is evidence for a formula and an adduct. Isomers have the
same ions, and other compounds can match within the instrument's error.
The function does not check that a compound can form the adduct, only
that it has the atoms to lose.

## See also

[`measure_ms_extract()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_extract.md)
to trace the calculated ions in a run.

## Examples

``` r
candidates <- data.frame(
  candidate_id = c("caffeine", "theobromine"),
  formula = c("C8H10N4O2", "C7H8N4O2")
)
measure_ms_ions(candidates, c("[M+H]+", "[M+Na]+"))
#> # A tibble: 4 × 10
#>   candidate_id ion_id     mz formula  adduct ion_formula charge polarity isotope
#>   <chr>        <chr>   <dbl> <chr>    <chr>  <chr>        <int> <chr>    <chr>  
#> 1 caffeine     [M+H]+   195. C8H10N4… [M+H]+ C8H11N4O2        1 positive M      
#> 2 caffeine     [M+Na]+  217. C8H10N4… [M+Na… C8H10N4NaO2      1 positive M      
#> 3 theobromine  [M+H]+   181. C7H8N4O2 [M+H]+ C7H9N4O2         1 positive M      
#> 4 theobromine  [M+Na]+  203. C7H8N4O2 [M+Na… C7H8N4NaO2       1 positive M      
#> # ℹ 1 more variable: relative_abundance <dbl>

# Two chlorine atoms give a strong M+2 peak.
dichlorobenzene <- data.frame(candidate_id = "DCB", formula = "C6H4Cl2")
pattern <- measure_ms_ions(dichlorobenzene, "[M]+", isotopes = "combined")
pattern[c("ion_id", "mz", "relative_abundance")]
#> # A tibble: 5 × 3
#>   ion_id      mz relative_abundance
#>   <chr>    <dbl>              <dbl>
#> 1 [M]+      146.             1     
#> 2 [M]+ M+1  147.             0.0654
#> 3 [M]+ M+2  148.             0.642 
#> 4 [M]+ M+3  149.             0.0418
#> 5 [M]+ M+4  150.             0.104 
plot(
  pattern$mz,
  100 * pattern$relative_abundance,
  type = "h",
  ylim = c(0, 100),
  xlab = "m/z",
  ylab = "Relative abundance (%)",
  main = "Calculated isotope pattern of dichlorobenzene"
)
```
