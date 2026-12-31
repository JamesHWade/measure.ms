#' Compare fragment spectra with a library
#'
#' Score each MS/MS scan against reference spectra and return every candidate
#' that passes your limits, with the peaks behind its score. The result ranks
#' similar spectra. It does not identify a compound.
#'
#' @param x A [measure::measure_acquisition()] with centroid fragment scans, such
#'   as one from [measure_ms_collect()].
#' @param library A data frame with one row per reference spectrum:
#'
#'   * `spectrum_id`: a unique name for the spectrum.
#'   * `candidate_id`: the compound it belongs to. Several spectra can share one.
#'   * `precursor_mz` and `polarity`.
#'   * `peaks`: a list of data frames with columns `mz` and `intensity`.
#'
#'   Other columns, such as a name or collision energy, are carried through.
#' @param score How to pair the peaks of two spectra:
#'
#'   * `"cosine"`: peaks with the same m/z.
#'   * `"modified_cosine"`: peaks with the same m/z, or whose m/z differs by the
#'     difference between the two precursors. It can find a compound that differs
#'     from a library entry by one change, such as an added methyl group.
#'   * `"neutral_loss"`: peaks at the same distance from their own precursor.
#' @param ... These dots are for future extensions and must be empty.
#' @param tolerance Largest m/z difference between two paired peaks.
#' @param tolerance_unit `"mz"`, or `"ppm"` of the library m/z.
#' @param precursor_tolerance Largest difference between the two precursors, in
#'   `tolerance_unit`. `NULL` compares every library spectrum of the same
#'   polarity. Use `NULL` to look for related compounds with `"modified_cosine"`
#'   or `"neutral_loss"`.
#' @param scans Values of `x$scans$scan_id` to compare. `NULL` uses every scan
#'   above MS level 1.
#' @param mz_power,intensity_power Each peak counts as
#'   `mz^mz_power * intensity^intensity_power`. The defaults ignore m/z and take
#'   the square root of intensity, which keeps one tall peak from deciding the
#'   score.
#' @param min_intensity Leave out peaks smaller than this fraction of the largest
#'   peak in their spectrum.
#' @param exclude_precursor Leave out peaks within this many m/z units of the
#'   precursor. `NULL` keeps them. A precursor that did not fragment pairs with
#'   any other one under `"modified_cosine"` and `"neutral_loss"`, and raises the
#'   score of unrelated compounds.
#' @param min_matched_peaks Leave out candidates with fewer paired peaks.
#' @param max_candidates Return this many library spectra per scan, and any that
#'   tie with the last one. The count in `scans` includes the rest.
#'
#' @section Scores:
#' Each peak can be used once. When a peak could pair with several others, the
#' pairs are chosen to give the highest total. The score is the sum of the
#' products of the paired peaks, divided by the square root of the product of
#' each spectrum's sum of squares. It runs from 0 to 1.
#'
#' If the two precursors differ by no more than `tolerance`, `"modified_cosine"`
#' equals `"cosine"`.
#'
#' These definitions agree with the exact scores in the Python package matchms.
#' Scores depend on every setting here, so compare only scores made with the same
#' settings.
#'
#' @section What a score tells you:
#' A high score means that two spectra look alike. Isomers often have nearly the
#' same spectrum, and a score from one or two paired peaks means little. Look at
#' `matched_peaks`, the gap to the next candidate, and the retention time of a
#' standard before you name a compound. A compound that is missing from the
#' library cannot be a candidate.
#'
#' @return A list with three parts.
#'
#'   `scans` has one row per scan: `scan_id`, `retention_time`, `polarity`,
#'   `precursor_mz`, `peak_count`, `compared` (library spectra scored),
#'   `candidates` (library spectra that passed), `best_score`, `gap` (how far the
#'   best score is above the next compound, or `NA` with one compound) and
#'   `status`:
#'
#'   * `"candidates"`: at least one library spectrum passed.
#'   * `"no_candidates"`: none did.
#'   * `"no_precursor"`: the comparison needs a precursor m/z and the scan has
#'     none.
#'   * `"no_peaks"`: no peaks were left to compare.
#'
#'   `candidates` has one row per library spectrum returned, best first:
#'   `scan_id`, `rank`, the library columns, `score`, `matched_peaks`,
#'   `library_peaks`, `precursor_difference` (scan minus library) and `matches`,
#'   a list of tables with the paired peaks. `shifted` marks pairs that match only
#'   after allowing for the precursor difference. Tied scores share a rank.
#'
#'   `processing` records the settings, the score definition, and a digest of the
#'   library.
#'
#' @seealso [measure_ms_ions()] for evidence from the intact ion.
#' @examples
#' # Two library spectra with made-up intensities.
#' library <- tibble::tibble(
#'   spectrum_id = c("caffeine-20", "theophylline-20"),
#'   candidate_id = c("caffeine", "theophylline"),
#'   precursor_mz = c(195.0877, 181.0720),
#'   polarity = "positive",
#'   peaks = list(
#'     data.frame(mz = c(110.0713, 138.0662, 195.0877), intensity = c(20, 100, 60)),
#'     data.frame(mz = c(96.0556, 124.0505, 181.0720), intensity = c(20, 100, 60))
#'   )
#' )
#'
#' # A made-up scan of caffeine, which is theophylline with one more methyl group.
#' x <- measure::measure_acquisition(
#'   measure::measure_record(
#'     samples = tibble::tibble(sample_id = "tea"),
#'     injections = tibble::tibble(injection_id = "inj-1", sample_id = "tea"),
#'     channels = tibble::tibble(channel_id = "ms")
#'   ),
#'   streams = tibble::tibble(
#'     stream_id = "ms2",
#'     injection_id = "inj-1",
#'     channel_id = "ms",
#'     kind = "ms",
#'     time_unit = "s",
#'     mz_unit = "m/z"
#'   ),
#'   scans = tibble::tibble(
#'     scan_id = "scan-1",
#'     stream_id = "ms2",
#'     scan_index = 1L,
#'     scan_status = "acquired",
#'     retention_time = 60,
#'     polarity = "positive",
#'     ms_level = 2L,
#'     spectrum_type = "centroid",
#'     .measures = list(
#'       measure::new_measure_tbl(c(110.0712, 138.0664, 195.0879), c(15, 90, 70))
#'     )
#'   )
#' )
#' x <- measure::measure_set_ms_metadata(
#'   x,
#'   measure::measure_ms_metadata(
#'     precursors = tibble::tibble(scan_id = "scan-1", selected_ion_mz = 195.0878)
#'   )
#' )
#' result <- measure_ms_match(x, library, "modified_cosine", tolerance = 0.005)
#' result$candidates[c("rank", "candidate_id", "score", "matched_peaks")]
#' # The score alone can't choose between them. The shifted pairs show why.
#' result$candidates$matches[[2]]
#'
#' # The scan points up and the library spectrum of theophylline points down.
#' scan <- x$scans$.measures[[1]]
#' reference <- library$peaks[[2]]
#' plot(
#'   scan$location,
#'   100 * scan$value / max(scan$value),
#'   type = "h",
#'   xlim = c(90, 200),
#'   ylim = c(-100, 100),
#'   xlab = "m/z",
#'   ylab = "Relative intensity (%)",
#'   main = "Made-up scan (black) and theophylline spectrum (red)"
#' )
#' lines(reference$mz, -reference$intensity, type = "h", col = "red")
#' abline(h = 0, col = "gray50")
#' @export
measure_ms_match <- function(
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
) {
  rlang::check_dots_empty()
  score <- rlang::arg_match(score)
  tolerance_unit <- rlang::arg_match(tolerance_unit)
  .check_number(tolerance, "tolerance")
  .check_number(precursor_tolerance, "precursor_tolerance", null = TRUE)
  .check_number(mz_power, "mz_power")
  .check_number(intensity_power, "intensity_power")
  .check_number(min_intensity, "min_intensity", most = 1)
  .check_number(exclude_precursor, "exclude_precursor", null = TRUE)
  .check_number(min_matched_peaks, "min_matched_peaks", least = 1)
  .check_number(max_candidates, "max_candidates", least = 1)
  settings <- list(
    score = score,
    tolerance = tolerance,
    tolerance_unit = tolerance_unit,
    precursor_tolerance = precursor_tolerance,
    mz_power = mz_power,
    intensity_power = intensity_power,
    min_intensity = min_intensity,
    exclude_precursor = exclude_precursor,
    min_matched_peaks = min_matched_peaks,
    max_candidates = max_candidates
  )

  reference <- .library_spectra(library, settings)
  query <- .fragment_scans(x, scans)
  found <- lapply(seq_len(nrow(query)), function(i) {
    .match_scan(query[i, ], reference, settings)
  })

  summary <- query[c("scan_id", "retention_time", "polarity", "precursor_mz")]
  for (name in c("peak_count", "compared", "candidates")) {
    summary[[name]] <- vapply(found, `[[`, integer(1), name)
  }
  for (name in c("best_score", "gap")) {
    summary[[name]] <- vapply(found, `[[`, numeric(1), name)
  }
  summary$status <- vapply(found, `[[`, character(1), "status")

  returned <- lapply(found, `[[`, "rows")
  row <- unlist(lapply(returned, `[[`, "row"))
  from <- rep(seq_along(returned), vapply(returned, nrow, integer(1)))
  field <- function(name) unlist(lapply(returned, `[[`, name))
  candidates <- tibble::tibble(
    scan_id = query$scan_id[from],
    rank = as.integer(field("rank")),
    library[row, setdiff(names(library), "peaks")],
    score = as.numeric(field("score")),
    matched_peaks = as.integer(field("matched_peaks")),
    library_peaks = lengths(reference$mz)[row],
    precursor_difference = query$precursor_mz[from] -
      library$precursor_mz[row],
    matches = unlist(lapply(returned, `[[`, "matches"), recursive = FALSE) %||%
      list()
  )

  list(
    scans = summary,
    candidates = candidates,
    processing = c(
      list(
        version = 1L,
        operation = "fragment_spectrum_match",
        package = "measure.ms",
        package_version = as.character(utils::packageVersion("measure.ms")),
        definition = .score_definition(score),
        assignment_package = "clue",
        assignment_package_version = as.character(utils::packageVersion("clue"))
      ),
      settings,
      list(
        library_spectra = nrow(library),
        library_sha256 = digest::digest(
          as.list(library[c(.library_columns, "peaks")]),
          algo = "sha256"
        ),
        identity = "not_assessed"
      )
    )
  )
}

.library_columns <- c("spectrum_id", "candidate_id", "precursor_mz", "polarity")

.score_definition <- function(score) {
  paired <- switch(
    score,
    cosine = "the same m/z",
    modified_cosine = "the same m/z, with or without the precursor difference",
    neutral_loss = "the same distance from the precursor"
  )
  paste0(
    "Sum of weight products over one-to-one peak pairs with ",
    paired,
    ", divided by sqrt(sum of squared scan weights * sum of squared library ",
    "weights). Weight is mz^mz_power * intensity^intensity_power."
  )
}

# Inputs ----------------------------------------------------------------------

.check_number <- function(
  x,
  name,
  least = 0,
  most = Inf,
  null = FALSE,
  positive = FALSE,
  call = rlang::caller_env()
) {
  if (null && is.null(x)) {
    return(invisible())
  }
  valid <- is.numeric(x) &&
    length(x) == 1L &&
    isTRUE(x >= least && x <= most && (!positive || x > 0))
  if (!valid) {
    range <- if (positive && is.finite(most)) {
      paste("above 0 and at most", most)
    } else if (positive) {
      "above 0"
    } else if (is.finite(most)) {
      paste("from", least, "to", most)
    } else {
      paste("that is at least", least)
    }
    cli::cli_abort("{.arg {name}} must be one number {range}.", call = call)
  }
}

# Return the library as parallel vectors and lists, with peaks filtered,
# weighted and sorted by m/z.
.library_spectra <- function(library, settings, call = rlang::caller_env()) {
  needed <- c(.library_columns, "peaks")
  if (
    !is.data.frame(library) ||
      nrow(library) == 0L ||
      !all(needed %in% names(library))
  ) {
    cli::cli_abort(
      "{.arg library} must be a data frame with {.field {needed}}.",
      call = call
    )
  }
  created <- c(
    "scan_id",
    "rank",
    "score",
    "matched_peaks",
    "library_peaks",
    "precursor_difference",
    "matches"
  )
  taken <- intersect(names(library), created)
  if (length(taken) > 0L) {
    cli::cli_abort(
      "{.arg library} has columns that this function creates: {.field {taken}}.",
      call = call
    )
  }
  for (name in c("spectrum_id", "candidate_id")) {
    id <- library[[name]]
    if (!is.character(id) || anyNA(id) || !all(nzchar(id))) {
      cli::cli_abort(
        "Each {.field {name}} in {.arg library} must be text that is not blank.",
        call = call
      )
    }
  }
  if (anyDuplicated(library$spectrum_id)) {
    cli::cli_abort(
      "Each {.field spectrum_id} in {.arg library} must be unique.",
      call = call
    )
  }
  if (!all(library$polarity %in% c("positive", "negative"))) {
    cli::cli_abort(
      "Each {.field polarity} in {.arg library} must be {.val positive} or {.val negative}.",
      call = call
    )
  }
  precursor <- library$precursor_mz
  if (!is.numeric(precursor) || !all(is.finite(precursor) & precursor > 0)) {
    cli::cli_abort(
      "Each {.field precursor_mz} in {.arg library} must be a positive number.",
      call = call
    )
  }
  if (!is.list(library$peaks) || is.data.frame(library$peaks)) {
    cli::cli_abort(
      "{.field peaks} in {.arg library} must be a list of data frames.",
      call = call
    )
  }
  spectra <- lapply(seq_len(nrow(library)), function(i) {
    peaks <- library$peaks[[i]]
    ok <- is.data.frame(peaks) &&
      all(c("mz", "intensity") %in% names(peaks)) &&
      is.numeric(peaks$mz) &&
      is.numeric(peaks$intensity) &&
      all(is.finite(peaks$mz) & peaks$mz > 0) &&
      all(is.finite(peaks$intensity) & peaks$intensity >= 0)
    if (!ok) {
      cli::cli_abort(
        c(
          "Cannot use the peaks of library spectrum {.val {library$spectrum_id[[i]]}}.",
          i = "They need numeric {.field mz} and {.field intensity} columns, with positive m/z and no missing values."
        ),
        call = call
      )
    }
    .prepare_peaks(peaks$mz, peaks$intensity, precursor[[i]], settings)
  })
  list(
    candidate_id = library$candidate_id,
    precursor_mz = precursor,
    polarity = library$polarity,
    mz = lapply(spectra, `[[`, "mz"),
    intensity = lapply(spectra, `[[`, "intensity"),
    weight = lapply(spectra, `[[`, "weight")
  )
}

.prepare_peaks <- function(mz, intensity, precursor, settings) {
  keep <- which(intensity > 0)
  if (length(keep) > 0L) {
    keep <- keep[
      intensity[keep] >= settings$min_intensity * max(intensity[keep])
    ]
  }
  if (!is.null(settings$exclude_precursor) && !is.na(precursor)) {
    keep <- keep[abs(mz[keep] - precursor) > settings$exclude_precursor]
  }
  keep <- keep[order(mz[keep])]
  list(
    mz = mz[keep],
    intensity = intensity[keep],
    weight = mz[keep]^settings$mz_power *
      intensity[keep]^settings$intensity_power
  )
}

.fragment_scans <- function(x, scans, call = rlang::caller_env()) {
  if (!measure::is_measure_acquisition(x)) {
    cli::cli_abort(
      "{.arg x} must be an acquisition, such as one from {.fn measure_ms_collect}.",
      call = call
    )
  }
  table <- x$scans
  if (is.null(scans)) {
    table <- table[table$ms_level > 1L & !is.na(table$ms_level), ]
    if (nrow(table) == 0L) {
      cli::cli_abort("{.arg x} has no scans above MS level 1.", call = call)
    }
  } else {
    unknown <- setdiff(scans, table$scan_id)
    if (length(unknown) > 0L || length(scans) == 0L || anyDuplicated(scans)) {
      cli::cli_abort(
        "{.arg scans} must be different values of {.code x$scans$scan_id}.",
        call = call
      )
    }
    table <- table[match(scans, table$scan_id), ]
  }
  if (!all(table$spectrum_type %in% "centroid")) {
    cli::cli_abort(
      c(
        "Every scan must be a centroid spectrum.",
        i = "Use {.arg scans} to leave out the others."
      ),
      call = call
    )
  }
  if (!all(table$polarity %in% c("positive", "negative"))) {
    cli::cli_abort(
      c(
        "Every scan must state its polarity.",
        i = "If you know it, give it to {.fn measure_ms_open}."
      ),
      call = call
    )
  }

  precursors <- measure::measure_get_ms_metadata(x)$precursors
  if (is.null(precursors)) {
    table$precursor_mz <- NA_real_
  } else {
    precursors <- precursors[order(precursors$precursor_index), ]
    first <- match(table$scan_id, precursors$scan_id)
    table$precursor_mz <- precursors$selected_ion_mz[first]
  }
  table[c(
    "scan_id",
    "retention_time",
    "polarity",
    "precursor_mz",
    ".measures"
  )]
}

# Scoring ---------------------------------------------------------------------

.within <- function(difference, tolerance, unit, reference) {
  limit <- if (unit == "ppm") tolerance * 1e-6 * reference else tolerance
  abs(difference) <= limit
}

.match_scan <- function(scan, reference, settings) {
  spectrum <- scan$.measures[[1L]]
  precursor <- scan$precursor_mz
  known <- is.finite(spectrum$value) & is.finite(spectrum$location)
  peaks <- .prepare_peaks(
    spectrum$location[known],
    spectrum$value[known],
    precursor,
    settings
  )
  nothing <- function(status, compared = 0L) {
    list(
      peak_count = length(peaks$mz),
      compared = compared,
      candidates = 0L,
      best_score = NA_real_,
      gap = NA_real_,
      status = status,
      rows = data.frame(row = integer())
    )
  }
  needs_precursor <- settings$score != "cosine" ||
    !is.null(settings$precursor_tolerance) ||
    !is.null(settings$exclude_precursor)
  if (needs_precursor && is.na(precursor)) {
    return(nothing("no_precursor"))
  }
  if (length(peaks$mz) == 0L) {
    return(nothing("no_peaks"))
  }

  row <- which(reference$polarity == scan$polarity)
  if (!is.null(settings$precursor_tolerance)) {
    near <- .within(
      precursor - reference$precursor_mz[row],
      settings$precursor_tolerance,
      settings$tolerance_unit,
      reference$precursor_mz[row]
    )
    row <- row[near]
  }
  pairs <- lapply(row, function(k) {
    other <- list(
      mz = reference$mz[[k]],
      weight = reference$weight[[k]],
      precursor_mz = reference$precursor_mz[[k]]
    )
    .pair_peaks(peaks, other, precursor - reference$precursor_mz[[k]], settings)
  })
  count <- vapply(pairs, function(pair) length(pair$i), integer(1))
  score <- vapply(pairs, `[[`, numeric(1), "score")
  passed <- which(count >= settings$min_matched_peaks & score > 0)
  if (length(passed) == 0L) {
    return(nothing("no_candidates", length(row)))
  }

  # Break ties by library order, so the result is repeatable.
  passed <- passed[order(-score[passed], row[passed])]
  rank <- rank(-score[passed], ties.method = "min")
  best <- score[passed][[1L]]
  compound <- reference$candidate_id[row[passed]]
  others <- score[passed][compound != compound[[1L]]]
  keep <- which(rank <= settings$max_candidates)
  rows <- data.frame(
    row = row[passed][keep],
    rank = rank[keep],
    score = score[passed][keep],
    matched_peaks = count[passed][keep]
  )
  rows$matches <- lapply(passed[keep], function(k) {
    pair <- pairs[[k]]
    tibble::tibble(
      mz = peaks$mz[pair$i],
      library_mz = reference$mz[[row[[k]]]][pair$j],
      intensity = peaks$intensity[pair$i],
      library_intensity = reference$intensity[[row[[k]]]][pair$j],
      shifted = pair$shifted
    )
  })
  list(
    peak_count = length(peaks$mz),
    compared = length(row),
    candidates = length(passed),
    best_score = best,
    gap = if (length(others) > 0L) best - others[[1L]] else NA_real_,
    status = "candidates",
    rows = rows
  )
}

# Find the one-to-one pairs with the highest total and score them. `shift` is
# the scan's precursor m/z minus the library's.
.pair_peaks <- function(a, b, shift, settings) {
  close <- function(shift) {
    .close_peaks(a$mz, b$mz, shift, settings$tolerance, settings$tolerance_unit)
  }
  same_mz <- if (settings$score != "neutral_loss") close(0)
  same_precursor <- .within(
    shift,
    settings$tolerance,
    settings$tolerance_unit,
    b$precursor_mz
  )
  moved <- if (
    settings$score == "neutral_loss" ||
      (settings$score == "modified_cosine" && !same_precursor)
  ) {
    close(shift)
  }
  i <- c(same_mz$i, moved$i)
  j <- c(same_mz$j, moved$j)
  shifted <- rep(c(FALSE, TRUE), c(length(same_mz$i), length(moved$i)))
  # A pair can match both ways when the shift is within twice the tolerance.
  first <- !duplicated(i + (j - 1) * length(a$mz))
  i <- i[first]
  j <- j[first]
  shifted <- shifted[first]

  product <- a$weight[i] * b$weight[j]
  chosen <- .best_pairs(i, j, product)
  chosen <- chosen[order(i[chosen])]
  size <- sqrt(sum(a$weight^2)) * sqrt(sum(b$weight^2))
  list(
    i = i[chosen],
    j = j[chosen],
    shifted = shifted[chosen],
    score = if (length(chosen) > 0L) min(sum(product[chosen]) / size, 1) else 0
  )
}

# Every pair of peaks within the tolerance. Both vectors are sorted.
.close_peaks <- function(a, b, shift, tolerance, unit) {
  limit <- if (unit == "ppm") {
    tolerance * 1e-6 * b
  } else {
    rep(tolerance, length(b))
  }
  first <- findInterval(b + shift - limit, a, left.open = TRUE) + 1L
  last <- findInterval(b + shift + limit, a)
  count <- pmax(last - first + 1L, 0L)
  list(i = sequence(count, first), j = rep(seq_along(b), count))
}

# Indices of the one-to-one pairs with the highest total. Most peaks have one
# possible partner. The rest fall into small groups, solved one at a time.
.best_pairs <- function(i, j, value) {
  contested <- i %in% i[duplicated(i)] | j %in% j[duplicated(j)]
  chosen <- which(!contested & value > 0)
  if (!any(contested)) {
    return(chosen)
  }
  left <- which(contested & value > 0)
  group <- .connected_pairs(i[left], j[left])
  solved <- lapply(split(left, group), function(edges) {
    rows <- unique(i[edges])
    columns <- unique(j[edges])
    total <- matrix(0, length(rows), length(columns))
    at <- cbind(match(i[edges], rows), match(j[edges], columns))
    total[at] <- value[edges]
    if (nrow(total) > ncol(total)) {
      partner <- clue::solve_LSAP(t(total), maximum = TRUE)
      edges[at[, 1L] == partner[at[, 2L]]]
    } else {
      partner <- clue::solve_LSAP(total, maximum = TRUE)
      edges[at[, 2L] == partner[at[, 1L]]]
    }
  })
  c(chosen, unlist(solved, use.names = FALSE))
}

# Label pairs that share a peak, directly or through other pairs.
.connected_pairs <- function(i, j) {
  i <- match(i, unique(i))
  j <- match(j, unique(j))
  group <- i
  repeat {
    lowest <- .group_min(group, j)[j]
    lowest <- .group_min(lowest, i)[i]
    if (identical(lowest, group)) {
      return(group)
    }
    group <- lowest
  }
}

.group_min <- function(x, by) {
  order <- order(by, x)
  x[order][!duplicated(by[order])]
}
