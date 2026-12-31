compounds <- data.frame(
  candidate_id = c("caffeine", "lysine"),
  formula = c("C8H10N4O2", "C6H14N2O2")
)

test_that("ion masses match published values", {
  skip_without("enviPat")
  # Monoisotopic masses from MetaboCoreUtils and the proton mass from CODATA.
  neutral <- c(194.080375560, 146.105527688)
  proton <- 1.0072764665789
  out <- measure_ms_ions(
    compounds,
    c("[M+H]+", "[M-H]-", "[2M+H]+", "[M+2H]2+")
  )
  expected <- c(rbind(
    neutral + proton,
    neutral - proton,
    2 * neutral + proton,
    neutral / 2 + proton
  ))
  expect_lt(max(abs(out$mz / expected - 1)), 5e-8)
  expect_equal(out$charge, rep(c(1L, -1L, 1L, 2L), 2))
  expect_equal(
    out$polarity,
    rep(c("positive", "negative", "positive", "positive"), 2)
  )
  expect_equal(out$ion_id, out$adduct)
  expect_equal(out$ion_formula[c(1, 3)], c("C8H11N4O2", "C16H21N8O4"))
})

test_that("losing an electron makes a radical cation lighter", {
  skip_without("enviPat")
  out <- measure_ms_ions(compounds[1, ], c("[M]+", "[M]-"))
  expect_equal(diff(out$mz), 2 * 5.485799090441e-4, tolerance = 1e-9)
})

test_that("peaks of the same nominal mass can be combined", {
  skip_without("enviPat")
  dcb <- data.frame(candidate_id = "DCB", formula = "C6H4Cl2")
  resolved <- measure_ms_ions(dcb, "[M]+", "resolved", min_abundance = 1e-5)
  combined <- measure_ms_ions(dcb, "[M]+", "combined", min_abundance = 1e-5)

  expect_equal(combined$isotope[1:5], c("M", paste0("M+", 1:4)))
  m2 <- resolved[resolved$isotope == "M+2", ]
  expect_setequal(
    m2$isotope_formula[1:2],
    c("[37Cl]", "[13C]2")
  )
  expect_equal(
    combined$relative_abundance[[3]],
    sum(m2$relative_abundance),
    tolerance = 1e-5
  )
  expect_equal(combined$mz[[3]], weighted.mean(m2$mz, m2$relative_abundance))
  # 37Cl and 35Cl abundances from IUPAC, for two chlorine atoms.
  expect_equal(
    resolved$relative_abundance[resolved$isotope_formula == "[37Cl]"],
    2 * 0.2424 / 0.7576,
    tolerance = 1e-3
  )
  expect_false("isotope_formula" %in% names(combined))
})

test_that("elements with lighter isotopes give peaks below M", {
  skip_without("enviPat")
  borane <- data.frame(candidate_id = "phenylboronic acid", formula = "C6H7BO2")
  out <- measure_ms_ions(borane, "[M-H]-", "resolved")
  expect_equal(out$isotope[1:2], c("M-1", "M"))
  expect_equal(out$relative_abundance[[1]], 0.199 / 0.801, tolerance = 0.01)
})

test_that("labeled atoms are fully labeled", {
  skip_without("enviPat")
  glucose <- data.frame(
    candidate_id = c("light", "heavy"),
    formula = c("C6H12O6", "[13C]6H12O6")
  )
  out <- measure_ms_ions(glucose, "[M+Na]+", "combined")
  light <- out[out$candidate_id == "light", ]
  heavy <- out[out$candidate_id == "heavy", ]
  expect_equal(
    heavy$mz[[1]] - light$mz[[1]],
    6 * 1.0033548378,
    tolerance = 1e-7
  )
  expect_gt(light$relative_abundance[[2]], 0.06)
  expect_false("M+1" %in% heavy$isotope)
  expect_equal(heavy$ion_formula[[1]], "[13C]6H12NaO6")

  all_labeled <- data.frame(candidate_id = "gas", formula = "[13C][18O]2")
  out <- measure_ms_ions(all_labeled, "[M]+", "combined")
  expect_equal(
    out$mz,
    13.0033548378 + 2 * 17.9991610 - 5.4858e-4,
    tolerance = 1e-7
  )
})

test_that("the largest peak need not be the monoisotopic one", {
  skip_without("enviPat")
  insulin <- data.frame(candidate_id = "insulin", formula = "C257H383N65O77S6")
  one <- measure_ms_ions(insulin, "[M+5H]5+")
  all <- measure_ms_ions(insulin, "[M+5H]5+", "combined")
  expect_equal(all$isotope[which.max(all$relative_abundance)], "M+3")
  expect_equal(one$relative_abundance, all$relative_abundance[[1]])
  expect_equal(one$mz, all$mz[[1]])
  expect_equal(max(all$relative_abundance), 1)
  expect_equal(diff(all$mz), rep(1.0025 / 5, nrow(all) - 1), tolerance = 1e-2)

  # A large protein has almost no monoisotopic peak.
  albumin <- data.frame(candidate_id = "BSA", formula = "C2934H4615N781O897S39")
  one <- measure_ms_ions(albumin, "[M+50H]50+")
  all <- measure_ms_ions(albumin, "[M+50H]50+", "combined")
  expect_lt(one$relative_abundance, 1e-15)
  expect_equal(one$mz, 1329.2, tolerance = 1e-3)
  # The average mass from IUPAC atomic weights is 66,432 (50 protons added).
  average <- weighted.mean(all$mz, all$relative_abundance)
  expect_equal(50 * (average - 1.00728), 66432, tolerance = 2e-5)
})

test_that("the ions work as targets and keep other columns", {
  skip_without("enviPat")
  compounds$class <- c("alkaloid", "amino acid")
  out <- measure_ms_ions(compounds, c("[M+H]+", "[M+Na]+"), "resolved")
  expect_false(anyDuplicated(out[c("candidate_id", "ion_id")]) > 0)
  expect_equal(unique(out$class[out$candidate_id == "lysine"]), "amino acid")
  expect_named(
    out,
    c(
      "candidate_id",
      "ion_id",
      "mz",
      "formula",
      "adduct",
      "ion_formula",
      "charge",
      "polarity",
      "isotope",
      "isotope_formula",
      "relative_abundance",
      "class"
    )
  )
  record <- attr(out, "processing")
  expect_equal(record$isotope_source, "enviPat")
  expect_equal(record$min_abundance, 0.01)
  expect_match(record$assumptions, "natural isotope abundance", all = FALSE)
})

test_that("impossible and unknown ions are refused", {
  skip_without("enviPat")
  salt <- data.frame(candidate_id = "salt", formula = "NaCl")
  expect_snapshot(error = TRUE, {
    measure_ms_ions(salt, "[M-H]-")
    measure_ms_ions(salt, "[M-NaCl]+")
    measure_ms_ions(salt, "[M+ACN+H]+")
    measure_ms_ions(salt, "M+H")
    measure_ms_ions(data.frame(candidate_id = "x", formula = "C6Xx"), "[M]+")
    measure_ms_ions(data.frame(candidate_id = "x", formula = "c6h6"), "[M]+")
  })
})

test_that("bad candidates and settings are refused", {
  skip_without("enviPat")
  expect_snapshot(error = TRUE, {
    measure_ms_ions("C6H6", "[M]+")
    measure_ms_ions(compounds[c(1, 1), ], "[M]+")
    measure_ms_ions(transform(compounds, mz = 1), "[M]+")
    measure_ms_ions(compounds, character())
    measure_ms_ions(compounds, "[M]+", min_abundance = 0)
    measure_ms_ions(compounds, "[M]+", isotopes = "all")
  })
})
