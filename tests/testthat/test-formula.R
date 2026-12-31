test_that("formulas are read as counts", {
  expect_equal(.parse_formula("C8H10N4O2"), c(C = 8, H = 10, N = 4, O = 2))
  expect_equal(.parse_formula("CH3CH2OH"), c(C = 2, H = 6, O = 1))
  expect_equal(.parse_formula("Ca(NO3)2"), c(Ca = 1, N = 2, O = 6))
  expect_equal(.parse_formula("Fe2((SO4)2)3"), c(Fe = 2, O = 24, S = 6))
  expect_equal(.parse_formula("CuSO4.5H2O"), c(Cu = 1, H = 10, O = 9, S = 1))
  expect_equal(.parse_formula("[13C]6H12O6"), c(H = 12, O = 6, "[13C]" = 6))
  expect_equal(.parse_formula("C6D5H"), c(C = 6, H = 1, "[2H]" = 5))
})

test_that("cobalt is not read as carbon and oxygen", {
  expect_equal(.parse_formula("CO"), c(C = 1, O = 1))
  expect_equal(.parse_formula("Co"), c(Co = 1))
})

test_that("unreadable formulas are refused", {
  for (text in c(
    "C8H10?",
    "(CH3",
    "CH3)2",
    "2H2O",
    "C()2",
    "",
    "c6h6",
    "H2O."
  )) {
    expect_error(.parse_formula(text), "Cannot read the formula", info = text)
  }
  expect_error(.parse_formula(NA_character_), "Cannot read the formula")
})

test_that("formulas are written with carbon and hydrogen first", {
  expect_equal(.format_formula(.parse_formula("O2N4H10C8")), "C8H10N4O2")
  expect_equal(.format_formula(.parse_formula("H2SO4")), "H2O4S")
  expect_equal(.format_formula(.parse_formula("[13C]C5D2H4")), "C5[13C]H4[2H]2")
})

test_that("adducts are read as a change in atoms and a charge", {
  expect_equal(
    .parse_adduct("[2M+Na]+"),
    list(molecules = 2, change = c(Na = 1), charge = 1L)
  )
  expect_equal(
    .parse_adduct("[M-H2O+H]+"),
    list(molecules = 1, change = c(H = -1, O = -1), charge = 1L)
  )
  expect_equal(
    .parse_adduct("[M-2H]2-"),
    list(molecules = 1, change = c(H = -2), charge = -2L)
  )
  expect_equal(
    .parse_adduct("[M+2C2H3N+2H]2+"),
    list(molecules = 1, change = c(C = 4, H = 8, N = 2), charge = 2L)
  )
  expect_equal(.parse_adduct("[M]+")$change, numeric())
})

test_that("unreadable adducts are refused", {
  for (text in c(
    "M+H",
    "[M+H]",
    "[M+H]0+",
    "[0M+H]+",
    "[M+H]2",
    "[M++H]+",
    "[M+h]+"
  )) {
    expect_error(.parse_adduct(text), "Cannot read the adduct", info = text)
  }
})
