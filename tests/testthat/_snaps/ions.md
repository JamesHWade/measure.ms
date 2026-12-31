# impossible and unknown ions are refused

    Code
      measure_ms_ions(salt, "[M-H]-")
    Condition
      Error in `measure_ms_ions()`:
      ! "salt" does not have enough H to form "[M-H]-".
    Code
      measure_ms_ions(salt, "[M-NaCl]+")
    Condition
      Error in `measure_ms_ions()`:
      ! "salt" does not have enough atoms to form "[M-NaCl]+".
    Code
      measure_ms_ions(salt, "[M+ACN+H]+")
    Condition
      Error in `measure_ms_ions()`:
      ! No isotope data for "A" in "salt" as "[M+ACN+H]+".
    Code
      measure_ms_ions(salt, "M+H")
    Condition
      Error in `measure_ms_ions()`:
      ! Cannot read the adduct "M+H".
      i Write it like "[M+H]+", "[2M+Na]+" or "[M-H2O+H]+", with formulas in place of names such as ACN.
    Code
      measure_ms_ions(data.frame(candidate_id = "x", formula = "C6Xx"), "[M]+")
    Condition
      Error in `measure_ms_ions()`:
      ! No isotope data for "Xx" in "x" as "[M]+".
    Code
      measure_ms_ions(data.frame(candidate_id = "x", formula = "c6h6"), "[M]+")
    Condition
      Error in `measure_ms_ions()`:
      ! Cannot read the formula "c6h6": it has characters that are not elements, counts or parentheses.

# bad candidates and settings are refused

    Code
      measure_ms_ions("C6H6", "[M]+")
    Condition
      Error in `measure_ms_ions()`:
      ! `candidates` must be a data frame with candidate_id and formula.
    Code
      measure_ms_ions(compounds[c(1, 1), ], "[M]+")
    Condition
      Error in `measure_ms_ions()`:
      ! Each candidate_id must be text that is not blank or repeated.
    Code
      measure_ms_ions(transform(compounds, mz = 1), "[M]+")
    Condition
      Error in `measure_ms_ions()`:
      ! `candidates` has columns that this function creates: mz.
    Code
      measure_ms_ions(compounds, character())
    Condition
      Error in `measure_ms_ions()`:
      ! `adducts` must be text such as "[M+H]+", without repeats.
    Code
      measure_ms_ions(compounds, "[M]+", min_abundance = 0)
    Condition
      Error in `measure_ms_ions()`:
      ! `min_abundance` must be one number from 1e-5 to 1.
    Code
      measure_ms_ions(compounds, "[M]+", isotopes = "all")
    Condition
      Error in `measure_ms_ions()`:
      ! `isotopes` must be one of "monoisotopic", "combined", or "resolved", not "all".

