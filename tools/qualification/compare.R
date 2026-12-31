# Compare measure.ms with the Pyteomics summaries written by oracle.py.
#
#   Rscript tools/qualification/compare.R ORACLE_DIR FILE [FILE ...]
#
# Metadata and array digests must match exactly, except that Numpress decoders
# may round the last bits differently. An ANDI-MS file is compared with
# measure's own reader instead, which decodes NetCDF-3 in base R, both as it is
# and after `nccopy` turns it into NetCDF-4. Prints one row per file and exits with
# an error when anything differs.

args <- commandArgs(TRUE)
oracle <- args[[1L]]
files <- args[-1L]

read_table <- function(file, kind) {
  utils::read.csv(
    file.path(oracle, paste0(basename(file), ".", kind, ".csv")),
    colClasses = "character",
    na.strings = ""
  )
}
sha <- function(x) {
  digest::digest(
    writeBin(as.double(x), raw(), endian = "little"),
    algo = "sha256",
    serialize = FALSE
  )
}
# NA must match NA, and numbers must agree to `tolerance` relative error.
differs <- function(mine, theirs, tolerance = 0) {
  theirs <- methods::as(theirs, class(mine)[[1L]])
  if (is.numeric(mine) && tolerance > 0) {
    same <- abs(mine - theirs) <= tolerance * pmax(1, abs(theirs))
  } else {
    same <- mine == theirs
  }
  sum(!((is.na(mine) & is.na(theirs)) | (!is.na(same) & same)))
}

compare_andi <- function(file) {
  ids <- list("s", "i", "c", "st", "f")
  core <- do.call(
    measure::measure_read_andi_ms,
    c(file, ids)
  )
  v4 <- tempfile(fileext = ".cdf")
  on.exit(unlink(v4))
  stopifnot(system2("nccopy", c("-k", "nc4", shQuote(file), shQuote(v4))) == 0L)
  compare <- function(path) {
    run <- measure.ms::measure_ms_open(path)
    x <- do.call(
      measure.ms::measure_ms_collect,
      c(list(run), ids, max_points = 5e7)
    )
    metadata <- measure::measure_get_ms_metadata
    c(
      scans = !isTRUE(all.equal(x$scans, core$scans, tolerance = 0)),
      streams = !identical(x$streams, core$streams),
      metadata = !identical(metadata(x), metadata(core))
    )
  }
  c(netcdf3 = compare(file), netcdf4 = compare(v4))
}

compare_file <- function(file) {
  if (grepl("[.]cdf$", file, ignore.case = TRUE)) {
    return(compare_andi(file))
  }
  run <- measure.ms::measure_ms_open(file)
  scans <- run$scans
  theirs <- read_table(file, "scans")
  out <- c(scan_rows = abs(nrow(scans) - nrow(theirs)))
  if (nrow(scans) > 0L && out[["scan_rows"]] == 0L) {
    x <- measure.ms::measure_ms_collect(
      run,
      "s",
      "i",
      "c",
      "st",
      "f",
      max_points = 5e7
    )
    points <- x$scans$.measures
    out <- c(
      out,
      ms_level = differs(scans$ms_level, theirs$ms_level),
      polarity = differs(scans$polarity, theirs$polarity),
      type = differs(scans$spectrum_type, theirs$spectrum_type),
      time = differs(scans$retention_time, theirs$retention_time, 1e-9),
      count = differs(scans$point_count, theirs$point_count),
      mz = sum(
        vapply(points, function(p) sha(p$location), "") != theirs$mz_sha256
      ),
      intensity = sum(
        vapply(points, function(p) sha(p$value), "") != theirs$intensity_sha256
      )
    )
    p <- run$precursors
    q <- read_table(file, "precursors")
    q <- q[q$precursor_index == "1", ]
    # mzR writes 0 for a missing value, so measure.ms returns every 0 as NA.
    for (column in c(
      "selected_ion_mz",
      "selected_ion_charge",
      "selected_ion_intensity"
    )) {
      q[[column]][as.numeric(q[[column]]) %in% 0] <- NA
    }
    out <- c(out, precursor_rows = abs(nrow(p) - nrow(q)))
    if (nrow(p) == nrow(q)) {
      out <- c(
        out,
        ion = differs(p$selected_ion_mz, q$selected_ion_mz, 1e-12),
        charge = differs(p$selected_ion_charge, q$selected_ion_charge),
        ion_intensity = differs(
          p$selected_ion_intensity,
          q$selected_ion_intensity,
          1e-6
        ),
        energy = differs(p$collision_energy, q$collision_energy, 1e-6)
      )
    }
  }
  c(out, compare_chromatograms(run, read_table(file, "chromatograms")))
}

compare_chromatograms <- function(run, theirs) {
  mine <- run$chromatograms
  out <- c(chromatogram_rows = abs(nrow(mine) - nrow(theirs)))
  if (nrow(mine) == 0L || out > 0L) {
    return(out)
  }
  units <- c(second = "s", minute = "min")
  curves <- measure.ms::measure_ms_chromatograms(run, "s", "i", "f")$curves
  c(
    out,
    chromatogram_id = differs(mine$chromatogram_id, theirs$id),
    time_unit = differs(mine$time_unit, unname(units[theirs$time_unit])),
    chromatogram_count = differs(mine$point_count, theirs$point_count),
    q1 = differs(mine$precursor_mz, theirs$q1, 1e-12),
    q3 = differs(mine$product_mz, theirs$q3, 1e-12),
    chromatogram_time = sum(
      vapply(curves$.measures, function(p) sha(p$location), "") !=
        theirs$time_sha256
    ),
    chromatogram_intensity = sum(
      vapply(curves$.measures, function(p) sha(p$value), "") !=
        theirs$intensity_sha256
    )
  )
}

results <- lapply(files, compare_file)
for (i in seq_along(files)) {
  bad <- results[[i]][results[[i]] > 0]
  cat(
    basename(files[[i]]),
    ":",
    if (length(bad) == 0L) "match" else paste(names(bad), bad, collapse = ", "),
    "\n"
  )
}
if (any(unlist(results) > 0)) {
  quit(status = 1L)
}
