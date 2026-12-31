# Read declarations straight from an mzML or mzXML file ------------------------
#
# mzR reports a missing scan time as 0, a missing mzXML representation as
# profile, only the first precursor of a spectrum with its first ion, and
# chromatogram times without their unit. These helpers search the file for the
# declarations behind those values so that the reader can tell an unknown value
# from a real one. They look for fixed text in bounded blocks and never parse the
# document.

# Find `patterns` in a file. Returns one data frame per pattern with the byte
# position of each match, the byte that follows it and, for patterns listed in
# `elements`, the text of the XML element that contains it. Matches inside XML
# comments are left out.
.find_in_file <- function(
  path,
  patterns,
  elements = character(),
  block_size = 1024^2
) {
  con <- file(path, open = "rb")
  on.exit(close(con))
  comment <- c(start = "<!--", end = "-->")
  wanted <- patterns
  patterns <- c(patterns, comment)
  found <- stats::setNames(vector("list", length(patterns)), patterns)
  carry <- raw()
  offset <- 0
  repeat {
    new <- readBin(con, "raw", n = block_size)
    at_end <- length(new) < block_size
    block <- c(carry, new)
    # Stop each block after a complete element so that no match is split.
    last <- if (at_end) length(block) else .last_close(block)
    if (last > 0L) {
      carry <- block[-seq_len(last)]
      length(block) <- last
      for (pattern in patterns) {
        hits <- .find_in_block(block, pattern, pattern %in% elements)
        hits$position <- hits$position + offset
        found[[pattern]] <- c(found[[pattern]], list(hits))
      }
      offset <- offset + last
    } else {
      carry <- block
    }
    if (at_end) {
      break
    }
  }
  found <- lapply(found, function(x) do.call(rbind, x))
  starts <- found[[comment[["start"]]]]$position
  ends <- found[[comment[["end"]]]]$position
  lapply(found[wanted], function(hits) {
    hits[!.is_between(hits$position, starts, ends), ]
  })
}

# Is the last start before a position later than the last end before it?
.is_between <- function(position, starts, ends) {
  c(0, starts)[findInterval(position, starts) + 1L] >
    c(0, ends)[findInterval(position, ends) + 1L]
}

# Position of the last ">", or 0. Look near the end first, since a whole block
# is rarely one element.
.last_close <- function(block) {
  tail_start <- max(1L, length(block) - 65535L)
  near_end <- which(block[tail_start:length(block)] == charToRaw(">"))
  if (length(near_end) > 0L) {
    return(tail_start - 1L + max(near_end))
  }
  max(0L, grepRaw(">", block, fixed = TRUE, all = TRUE))
}

.find_in_block <- function(block, pattern, with_element) {
  position <- grepRaw(pattern, block, fixed = TRUE, all = TRUE)
  after <- position + nchar(pattern, "bytes")
  element <- if (with_element) {
    vapply(position, .element_at, character(1), block = block)
  } else {
    rep(NA_character_, length(position))
  }
  data.frame(
    position = as.double(position),
    following = as.integer(block[pmin(after, length(block))]),
    element = element
  )
}

.element_at <- function(position, block, reach = 4096L) {
  from <- max(1L, position - reach)
  to <- min(length(block), position + reach)
  text <- rawToChar(block[from:to])
  Encoding(text) <- "bytes"
  opens <- gregexpr("<", text, fixed = TRUE, useBytes = TRUE)[[1L]]
  closes <- gregexpr(">", text, fixed = TRUE, useBytes = TRUE)[[1L]]
  here <- position - from + 1L
  start <- opens[opens > 0L & opens <= here]
  end <- closes[closes >= here]
  if (length(start) == 0L || length(end) == 0L) {
    return(NA_character_)
  }
  out <- rawToChar(block[(from + max(start) - 1L):(from + min(end) - 1L)])
  iconv(out, "UTF-8", "UTF-8", sub = "?")
}

.xml_attribute <- function(element, name) {
  # XML allows spaces around the equals sign.
  pattern <- paste0(
    ".*[[:space:]]",
    name,
    "[[:space:]]*=[[:space:]]*(\"([^\"]*)\"|'([^']*)').*"
  )
  value <- ifelse(
    grepl(pattern, element),
    sub(pattern, "\\2\\3", element),
    NA_character_
  )
  value[!is.na(value) & !nzchar(trimws(value))] <- NA_character_
  value
}

# Whitespace or ">" ends an element name, so "<spectrum" skips <spectrumList>.
.is_start_tag <- function(hits) {
  hits$position[hits$following %in% c(9L, 10L, 13L, 32L, 62L)]
}

.count_by_scan <- function(position, scans) {
  tabulate(findInterval(position, scans), nbins = length(scans))
}

.read_mzml_declarations <- function(path) {
  units <- c(
    time_array = "MS:1000595",
    intensity = "MS:1000515",
    collision_energy = "MS:1000045"
  )
  # Prefixes of MS:1002312 to MS:1002314 and MS:1002746 to MS:1002748.
  numpress <- c("MS:100231", "MS:100274")
  # The end of a name such as "selected reaction monitoring chromatogram".
  chromatogram_types <- c("chromatogram\"", "chromatogram'")
  found <- .find_in_file(
    path,
    c(
      "<spectrum",
      "<chromatogram",
      "<scan",
      "<precursor",
      "<selectedIon",
      "<instrumentConfiguration",
      "<referenceableParamGroup",
      "</referenceableParamGroup",
      "MS:1000016",
      chromatogram_types,
      units,
      numpress
    ),
    elements = c("<chromatogram", chromatogram_types, units, numpress)
  )
  # Every spectrum can refer to groups, and the text of these tags is slow to
  # read. So read them once, and only if a group holds a term of interest.
  group_tags <- NULL
  delayedAssign("group_tags", {
    tag <- "<referenceableParamGroup"
    .find_in_file(path, tag, elements = tag)[[tag]]
  })
  scans <- .is_start_tag(found[["<spectrum"]])
  chromatograms <- .is_start_tag(found[["<chromatogram"]])
  # Chromatograms follow the spectra and carry their own precursors.
  in_scans <- function(position) {
    position[position < min(Inf, chromatograms)]
  }
  # mzR reports the first precursor of a spectrum and the time of its first
  # <scan>, so what the others declare doesn't count.
  in_first <- function(position, starts) {
    first <- which(!duplicated(findInterval(starts, scans)))
    position[findInterval(position, starts) %in% first]
  }
  precursors <- in_scans(.is_start_tag(found[["<precursor"]]))
  energy <- in_first(
    in_scans(
      .resolve_groups(
        found[[units[["collision_energy"]]]],
        found,
        group_tags
      )$position
    ),
    precursors
  )
  time <- in_first(
    in_scans(
      .resolve_groups(found[["MS:1000016"]], found, group_tags)$position
    ),
    in_scans(.is_start_tag(found[["<scan"]]))
  )
  selected_ions <- in_first(
    in_scans(.is_start_tag(found[["<selectedIon"]])),
    precursors
  )
  declared_units <- lapply(units, function(term) {
    element <- found[[term]]$element
    unique(data.frame(
      accession = .xml_attribute(element, "unitAccession"),
      name = .xml_attribute(element, "unitName")
    ))
  })
  names(declared_units) <- names(units)
  list(
    n_scans = length(scans),
    n_chromatograms = length(chromatograms),
    n_instruments = length(.is_start_tag(found[["<instrumentConfiguration"]])),
    has_time = .count_by_scan(time, scans) > 0L,
    has_collision_energy = .count_by_scan(energy, scans) > 0L,
    n_precursors = .count_by_scan(precursors, scans),
    n_selected_ions = .count_by_scan(selected_ions, scans),
    chromatograms = .chromatogram_declarations(
      found,
      chromatograms,
      units,
      types = do.call(rbind, found[chromatogram_types]),
      group_tags
    ),
    units = declared_units,
    numpress = any(
      .xml_attribute(
        unlist(lapply(found[numpress], `[[`, "element")),
        "accession"
      ) %in%
        sprintf("MS:%d", c(1002312:1002314, 1002746:1002748))
    )
  )
}

# Where a term is declared. A file can put a term in a parameter group near its
# start. Then each reference to the group declares the term, with the text it has
# in the group. `tags` holds the groups and references of the file. It is a lazy
# argument, so the file is read again only if a term is in a group.
.resolve_groups <- function(hits, found, tags) {
  starts <- .is_start_tag(found[["<referenceableParamGroup"]])
  # These include the end of the list, because an empty group has no end tag.
  ends <- found[["</referenceableParamGroup"]]$position
  group <- findInterval(hits$position, starts)
  inside <- .is_between(hits$position, starts, ends)
  if (!any(inside)) {
    return(hits)
  }
  id <- .xml_attribute(tags$element, "id")
  id <- id[match(starts[group[inside]], tags$position)]
  references <- tags[startsWith(tags$element, "<referenceableParamGroupRef"), ]
  held <- match(.xml_attribute(references$element, "ref"), id)
  references$element <- hits$element[inside][held]
  hits <- rbind(hits[!inside, ], references[!is.na(held), ])
  hits[order(hits$position), ]
}

# Read what each <chromatogram> says about itself. `starts` holds the position
# of each one, in file order.
.chromatogram_declarations <- function(
  found,
  starts,
  units,
  types,
  group_tags
) {
  first_in_each <- function(hits, attribute) {
    owner <- findInterval(hits$position, starts)
    value <- .xml_attribute(hits$element, attribute)
    value[match(seq_along(starts), owner)]
  }
  types <- types[startsWith(types$element, "<cvParam"), ]
  types <- .resolve_groups(types[order(types$position), ], found, group_tags)
  time <- .resolve_groups(found[[units[["time_array"]]]], found, group_tags)
  intensity <- .resolve_groups(found[[units[["intensity"]]]], found, group_tags)
  tags <- found[["<chromatogram"]]
  tags <- tags[tags$position %in% starts, ]
  energy <- .resolve_groups(
    found[[units[["collision_energy"]]]],
    found,
    group_tags
  )
  data.frame(
    point_count = as.integer(.xml_attribute(
      tags$element,
      "defaultArrayLength"
    )),
    type = first_in_each(types, "name"),
    time_unit = .unit_code(
      first_in_each(time, "unitAccession"),
      first_in_each(time, "unitName")
    ),
    intensity_unit = .unit_code(
      first_in_each(intensity, "unitAccession"),
      first_in_each(intensity, "unitName")
    ),
    collision_energy = as.double(first_in_each(energy, "value")),
    collision_energy_unit = .unit_code(
      first_in_each(energy, "unitAccession"),
      first_in_each(energy, "unitName")
    )
  )
}

# Use measure's codes for common units and the file's own name for the rest.
.unit_code <- function(accession, name) {
  codes <- c(
    "UO:0000010" = "s",
    "UO:0000028" = "ms",
    "UO:0000031" = "min",
    "UO:0000032" = "h",
    "UO:0000266" = "eV",
    "MS:1000131" = "counts"
  )
  known <- unname(codes[accession])
  ifelse(is.na(known), name, known)
}

.read_mzxml_declarations <- function(path) {
  found <- .find_in_file(
    path,
    c("<scan", "<precursorMz", "<msInstrument", "<dataProcessing"),
    elements = c("<scan", "<dataProcessing")
  )
  tags <- found[["<scan"]]
  tags <- tags[tags$following %in% c(9L, 10L, 13L, 32L, 62L), ]
  list(
    n_scans = nrow(tags),
    n_chromatograms = 0L,
    n_instruments = length(.is_start_tag(found[["<msInstrument"]])),
    has_time = !is.na(.xml_attribute(tags$element, "retentionTime")),
    spectrum_type = .mzxml_spectrum_type(
      tags$element,
      found[["<dataProcessing"]]$element
    ),
    has_collision_energy = !is.na(
      .xml_attribute(tags$element, "collisionEnergy")
    ),
    n_precursors = .count_by_scan(
      .is_start_tag(found[["<precursorMz"]]),
      tags$position
    ),
    # mzXML has one ion per precursor.
    n_selected_ions = integer(nrow(tags)),
    units = list(),
    numpress = FALSE
  )
}

# A scan can say whether it is centroided, and so can the file for all scans. mzR
# misses the file's statement in some files and reads "true" as profile. A file
# that says no describes its conversion. The instrument may have centroided the
# data before that, so those scans stay unknown.
.mzxml_spectrum_type <- function(scans, processing) {
  yes <- c("1", "true")
  scan <- .xml_attribute(scans, "centroided")
  file <- .xml_attribute(processing, "centroided")
  type <- ifelse(scan %in% yes, "centroid", "profile")
  type[is.na(scan)] <- if (any(file %in% yes)) "centroid" else NA_character_
  type
}
