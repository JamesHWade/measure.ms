#' Calculate the ions to look for from chemical formulas
#'
#' Work out the m/z of each candidate for each adduct, with its isotope pattern
#' if you ask for one. The result can go straight into the `targets` argument of
#' [measure::measure_ms_targets()].
#'
#' @param candidates A data frame with a unique `candidate_id` and a `formula`
#'   for each compound. Other columns are carried through.
#' @param adducts Adducts to calculate for every candidate, such as `"[M+H]+"`,
#'   `"[2M+Na]+"`, `"[M+2H]2+"`, `"[M-H2O+H]+"` or `"[M+CHO2]-"`. Write added and
#'   lost groups as formulas.
#' @param isotopes Which isotope peaks to return:
#'
#'   * `"monoisotopic"`: one peak, with the most common isotope of every element.
#'   * `"combined"`: one peak for each nominal mass (M, M+1, M+2, and so on) at
#'     the abundance-weighted mean m/z. Use it when the instrument cannot
#'     separate peaks of the same nominal mass.
#'   * `"resolved"`: one peak for each combination of isotopes.
#' @param min_abundance Leave out isotope peaks smaller than this fraction of
#'   the largest peak. It does not apply to `"monoisotopic"`.
#'
#' @section Formulas:
#' Formulas can have parentheses, as in `Ca(NO3)2`, and parts joined by a period
#' or middle dot, as in `CuSO4.5H2O`. Put an isotope label in brackets, as in
#' `[13C]6H12O6`. `D` means `[2H]`. Labeled atoms count as fully labeled.
#' Everything else has natural isotope abundance.
#'
#' @section Limits:
#' A matching m/z is evidence for a formula and an adduct. Isomers have the same
#' ions, and other compounds can match within the instrument's error. The
#' function does not check that a compound can form the adduct, only that it has
#' the atoms to lose.
#'
#' @return A tibble with one row per peak:
#'
#'   * `candidate_id`, `ion_id`: together unique. `ion_id` is the adduct, followed
#'     by the isotope peak unless it is the monoisotopic one.
#'   * `mz`: calculated m/z, allowing for the mass of the electrons gained or
#'     lost.
#'   * `formula`, `adduct`, `ion_formula`, `charge`, `polarity`.
#'   * `isotope`: `"M"` for the monoisotopic peak, `"M+1"` for one more neutron,
#'     and so on. Elements such as boron and iron also give peaks below `"M"`.
#'   * `isotope_formula`: which less common isotopes the peak holds, for
#'     `"resolved"` only.
#'   * `relative_abundance`: size relative to the ion's largest isotope peak,
#'     from 0 to 1. Peaks of the same nominal mass count together unless
#'     `isotopes = "resolved"`.
#'
#'   The `processing` attribute records the source and version of the isotope
#'   data, the electron mass and the assumptions.
#'
#' @seealso [measure_ms_extract()] to trace the calculated ions in a run.
#' @examplesIf requireNamespace("enviPat", quietly = TRUE)
#' candidates <- data.frame(
#'   candidate_id = c("caffeine", "theobromine"),
#'   formula = c("C8H10N4O2", "C7H8N4O2")
#' )
#' measure_ms_ions(candidates, c("[M+H]+", "[M+Na]+"))
#'
#' # Two chlorine atoms give a strong M+2 peak.
#' dichlorobenzene <- data.frame(candidate_id = "DCB", formula = "C6H4Cl2")
#' pattern <- measure_ms_ions(dichlorobenzene, "[M]+", isotopes = "combined")
#' pattern[c("ion_id", "mz", "relative_abundance")]
#' plot(
#'   pattern$mz,
#'   100 * pattern$relative_abundance,
#'   type = "h",
#'   ylim = c(0, 100),
#'   xlab = "m/z",
#'   ylab = "Relative abundance (%)",
#'   main = "Calculated isotope pattern of dichlorobenzene"
#' )
#' @export
measure_ms_ions <- function(
  candidates,
  adducts,
  isotopes = c("monoisotopic", "combined", "resolved"),
  min_abundance = 0.01
) {
  isotopes <- rlang::arg_match(isotopes)
  call <- rlang::current_env()
  .check_candidates(candidates)
  .check_adducts(adducts)
  if (
    !is.numeric(min_abundance) ||
      length(min_abundance) != 1L ||
      !isTRUE(min_abundance >= 1e-5 && min_abundance <= 1)
  ) {
    cli::cli_abort("{.arg min_abundance} must be one number from 1e-5 to 1.")
  }
  if (!.has_package("enviPat")) {
    cli::cli_abort(c(
      "The enviPat package is needed for isotope masses.",
      i = "Install it with {.code install.packages(\"enviPat\")}."
    ))
  }

  table <- .isotope_table()
  molecules <- lapply(candidates$formula, .parse_formula, call = call)
  changes <- lapply(adducts, .parse_adduct, call = call)
  peaks <- lapply(seq_along(molecules), function(i) {
    lapply(seq_along(changes), function(j) {
      counts <- .ion_counts(molecules[[i]], changes[[j]])
      name <- candidates$candidate_id[[i]]
      .check_ion_counts(counts, table, name, adducts[[j]], call)
      peaks <- .ion_peaks(counts, isotopes, min_abundance, table, call)
      z <- changes[[j]]$charge
      tibble::tibble(
        candidate = i,
        candidate_id = name,
        ion_id = .ion_id(adducts[[j]], peaks),
        mz = (peaks$mass - z * .electron_mass) / abs(z),
        formula = candidates$formula[[i]],
        adduct = adducts[[j]],
        ion_formula = .format_formula(counts),
        charge = z,
        polarity = if (z > 0L) "positive" else "negative",
        isotope = peaks$isotope,
        isotope_formula = peaks$isotope_formula,
        relative_abundance = peaks$relative_abundance
      )
    })
  })
  out <- do.call(rbind, unlist(peaks, recursive = FALSE))
  extra <- setdiff(names(candidates), names(out))
  out[extra] <- lapply(candidates[extra], `[`, out$candidate)
  out$candidate <- NULL
  if (isotopes != "resolved") {
    out$isotope_formula <- NULL
  }
  attr(out, "processing") <- list(
    version = 1L,
    operation = "ion_masses",
    package = "measure.ms",
    package_version = as.character(utils::packageVersion("measure.ms")),
    isotope_source = "enviPat",
    isotope_source_version = as.character(utils::packageVersion("enviPat")),
    electron_mass = .electron_mass,
    isotopes = isotopes,
    min_abundance = if (isotopes != "monoisotopic") min_abundance,
    assumptions = c(
      "Unlabeled elements have natural isotope abundance",
      "Labeled atoms are fully labeled",
      "Every requested adduct can form"
    )
  )
  out
}

# CODATA 2022, in unified atomic mass units.
.electron_mass <- 5.485799090441e-4

.check_candidates <- function(candidates, call = rlang::caller_env()) {
  if (
    !is.data.frame(candidates) ||
      nrow(candidates) == 0L ||
      !all(c("candidate_id", "formula") %in% names(candidates))
  ) {
    cli::cli_abort(
      "{.arg candidates} must be a data frame with {.field candidate_id} and {.field formula}.",
      call = call
    )
  }
  id <- candidates$candidate_id
  if (!is.character(id) || anyNA(id) || !all(nzchar(id)) || anyDuplicated(id)) {
    cli::cli_abort(
      "Each {.field candidate_id} must be text that is not blank or repeated.",
      call = call
    )
  }
  reserved <- intersect(
    names(candidates),
    c(
      "candidate",
      "ion_id",
      "mz",
      "adduct",
      "ion_formula",
      "charge",
      "polarity",
      "isotope",
      "isotope_formula",
      "relative_abundance"
    )
  )
  if (length(reserved) > 0L) {
    cli::cli_abort(
      "{.arg candidates} has columns that this function creates: {.field {reserved}}.",
      call = call
    )
  }
}

.check_adducts <- function(adducts, call = rlang::caller_env()) {
  if (
    !is.character(adducts) ||
      length(adducts) == 0L ||
      anyNA(adducts) ||
      anyDuplicated(adducts)
  ) {
    cli::cli_abort(
      "{.arg adducts} must be text such as {.val [M+H]+}, without repeats.",
      call = call
    )
  }
}

.check_ion_counts <- function(counts, table, name, adduct, call) {
  unknown <- setdiff(names(counts), c(table$element, table$label))
  if (length(unknown) > 0L) {
    cli::cli_abort(
      "No isotope data for {.val {unknown}} in {.val {name}} as {.val {adduct}}.",
      call = call
    )
  }
  short <- if (length(counts) > 0L) names(counts)[counts < 0] else "atoms"
  if (length(short) > 0L) {
    cli::cli_abort(
      "{.val {name}} does not have enough {short} to form {.val {adduct}}.",
      call = call
    )
  }
}

.ion_id <- function(adduct, peaks) {
  id <- ifelse(peaks$isotope == "M", adduct, paste(adduct, peaks$isotope))
  detail <- !is.na(peaks$isotope_formula) & nzchar(peaks$isotope_formula)
  id[detail] <- paste(id[detail], peaks$isotope_formula[detail])
  id
}

.envipat_isotopes <- function() {
  store <- new.env()
  utils::data("isotopes", package = "enviPat", envir = store)
  store$isotopes
}

# Natural isotopes from enviPat. Its separate entries for labeled elements are
# left out because some have natural abundances instead of 1.
.isotope_table <- function() {
  x <- .envipat_isotopes()
  x <- x[grepl("^[A-Z][a-z]?$", x$element) & x$element != "D", ]
  x <- x[x$abundance > 0, ]
  main <- tapply(x$abundance, x$element, max)
  data.frame(
    element = x$element,
    label = paste0("[", x$isotope, "]"),
    nucleons = as.integer(sub("[A-Za-z]+$", "", x$isotope)),
    mass = x$mass,
    abundance = x$abundance,
    main = x$abundance == main[x$element]
  )
}

# Isotope peaks of an ion before its electrons are counted, smallest mass first.
.ion_peaks <- function(counts, isotopes, min_abundance, table, call) {
  labeled <- startsWith(names(counts), "[")
  label_mass <- table$mass[match(names(counts)[labeled], table$label)]
  natural <- counts[!labeled]
  main <- table[table$main, ]
  main <- main[match(names(natural), main$element), ]

  peaks <- if (isotopes == "resolved") {
    .resolved_peaks(natural, main, min_abundance, table, call)
  } else {
    combined <- .combined_peaks(natural, table)
    largest <- max(combined$abundance)
    if (isotopes == "combined") {
      data.frame(
        shift = combined$shift,
        mass = combined$mass,
        isotope_formula = NA_character_,
        relative_abundance = combined$abundance / largest
      )
    } else {
      data.frame(
        shift = 0L,
        mass = 0,
        isotope_formula = NA_character_,
        relative_abundance = prod(main$abundance^natural) / largest
      )
    }
  }
  if (isotopes != "monoisotopic") {
    peaks <- peaks[peaks$relative_abundance >= min_abundance, ]
  }
  peaks <- peaks[order(peaks$mass), ]
  peaks$mass <- peaks$mass +
    sum(natural * main$mass) +
    sum(counts[labeled] * label_mass)
  peaks$isotope <- paste0(
    "M",
    ifelse(peaks$shift == 0L, "", sprintf("%+d", peaks$shift))
  )
  peaks
}

# Each combination of isotopes, from enviPat. Masses are relative to the
# monoisotopic mass.
.resolved_peaks <- function(natural, main, min_abundance, table, call) {
  if (length(natural) == 0L) {
    return(data.frame(
      shift = 0L,
      mass = 0,
      isotope_formula = "",
      relative_abundance = 1
    ))
  }
  formula <- paste0(names(natural), .plain_number(natural), collapse = "")
  # enviPat takes the threshold as a percentage of the largest peak.
  pattern <- enviPat::isopattern(
    .envipat_isotopes(),
    formula,
    threshold = 100 * min_abundance,
    charge = FALSE,
    verbose = FALSE
  )[[1L]]
  if (!is.matrix(pattern)) {
    cli::cli_abort(
      c(
        "enviPat could not separate the isotope peaks of {.val {formula}}.",
        i = "Raise {.arg min_abundance}, or use {.code isotopes = \"combined\"}."
      ),
      call = call
    )
  }
  number <- pattern[, -(1:2), drop = FALSE]
  isotope <- table[match(paste0("[", colnames(number), "]"), table$label), ]
  extra <- isotope$nucleons -
    main$nucleons[match(isotope$element, main$element)]
  rare <- !isotope$main
  data.frame(
    shift = as.integer(number %*% extra),
    mass = pattern[, 1L] - sum(natural * main$mass),
    isotope_formula = apply(number[, rare, drop = FALSE], 1L, function(n) {
      held <- n > 0
      count <- ifelse(n[held] == 1, "", n[held])
      paste0(isotope$label[rare][held], count, collapse = "")
    }),
    relative_abundance = pattern[, 2L] / 100
  )
}

# Peaks joined by nominal mass. Combine one atom at a time, doubling the number
# of atoms where possible, and keep the abundance and the abundance times mass
# for each extra nucleon. Nothing is left out, so this works for ions of any size.
.combined_peaks <- function(natural, table) {
  total <- list(from = 0L, abundance = 1, moment = 0)
  for (element in names(natural)) {
    isotope <- table[table$element == element, ]
    main <- isotope[isotope$main, ]
    shift <- isotope$nucleons - main$nucleons
    atom <- list(
      from = min(shift),
      abundance = numeric(diff(range(shift)) + 1L)
    )
    atom$moment <- atom$abundance
    place <- shift - atom$from + 1L
    atom$abundance[place] <- isotope$abundance
    atom$moment[place] <- isotope$abundance * (isotope$mass - main$mass)

    left <- natural[[element]]
    while (left > 0) {
      if (left %% 2 == 1) {
        total <- .join_patterns(total, atom)
      }
      left <- left %/% 2
      if (left > 0) {
        atom <- .join_patterns(atom, atom)
      }
    }
  }
  present <- total$abundance > 0
  data.frame(
    shift = as.integer(total$from + seq_along(total$abundance) - 1L)[present],
    mass = (total$moment / total$abundance)[present],
    abundance = total$abundance[present]
  )
}

.join_patterns <- function(a, b) {
  size <- length(a$abundance) + length(b$abundance) - 1L
  abundance <- moment <- numeric(size)
  for (i in seq_along(a$abundance)) {
    at <- i - 1L + seq_along(b$abundance)
    abundance[at] <- abundance[at] + a$abundance[[i]] * b$abundance
    moment[at] <- moment[at] +
      a$abundance[[i]] * b$moment +
      a$moment[[i]] * b$abundance
  }
  # Drop the far ends, which are too small to affect the result.
  keep <- range(which(abundance > 1e-18 * max(abundance)))
  keep <- seq(keep[[1L]], keep[[2L]])
  list(
    from = a$from + b$from + keep[[1L]] - 1L,
    abundance = abundance[keep],
    moment = moment[keep]
  )
}
