test_that("loading the package registers one mass spectrometry pack", {
  packs <- measure::measure_packs()
  pack <- packs[packs$name == "measure.ms", ]

  expect_equal(nrow(pack), 1)
  expect_equal(pack$technique, "Mass spectrometry")
})

test_that("loading the package again keeps a single registration", {
  .onLoad(NULL, "measure.ms")

  expect_equal(sum(measure::measure_packs()$name == "measure.ms"), 1)
})
