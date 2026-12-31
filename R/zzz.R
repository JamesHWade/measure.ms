.onLoad <- function(libname, pkgname) {
  measure::register_measure_pack(
    pack_name = pkgname,
    technique = "Mass spectrometry",
    description = "LC-MS, LC-MS/MS and GC-MS acquisitions, features and spectra"
  )
}
