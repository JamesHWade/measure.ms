# Chemical formulas as named counts -------------------------------------------
#
# A formula is a named number vector such as c(C = 6, H = 12, O = 6). An isotope
# label keeps its brackets, so [13C]6H12O6 is c("[13C]" = 6, H = 12, O = 6).

.parse_formula <- function(text, call = rlang::caller_env()) {
  fail <- function(problem) {
    cli::cli_abort(
      "Cannot read the formula {.val {text}}: {problem}.",
      call = call
    )
  }
  if (!rlang::is_string(text) || is.na(text) || !nzchar(text)) {
    fail("it must be one piece of text")
  }
  # Read CuSO4.5H2O as CuSO4 plus five H2O.
  parts <- strsplit(text, "[.\u00b7]")[[1L]]
  if (!all(nzchar(parts)) || grepl("[.\u00b7]$", text)) {
    fail("a part is empty")
  }
  counts <- lapply(seq_along(parts), function(i) {
    times <- if (i > 1L) sub("^([0-9]*).*", "\\1", parts[[i]]) else ""
    body <- substring(parts[[i]], nchar(times) + 1L)
    times <- if (nzchar(times)) as.numeric(times) else 1
    times * .parse_formula_part(body, fail)
  })
  .add_counts(unlist(counts))
}

.parse_formula_part <- function(text, fail) {
  pattern <- "\\[[0-9]+[A-Z][a-z]?\\]|[A-Z][a-z]?|[()]|[0-9]+"
  tokens <- regmatches(text, gregexpr(pattern, text))[[1L]]
  if (sum(nchar(tokens)) != nchar(text) || length(tokens) == 0L) {
    fail("it has characters that are not elements, counts or parentheses")
  }
  # Each open parenthesis starts a new group on the stack. `last` is the element
  # or group that a count would apply to.
  stack <- list(numeric())
  last <- numeric()
  add <- function(stack, counts) {
    depth <- length(stack)
    stack[[depth]] <- c(stack[[depth]], counts)
    stack
  }
  for (token in tokens) {
    if (grepl("^[0-9]+$", token)) {
      if (length(last) == 0L) {
        fail(paste("the count", token, "does not follow an element"))
      }
      stack <- add(stack, last * as.numeric(token))
      last <- numeric()
      next
    }
    stack <- add(stack, last)
    last <- numeric()
    if (token == "(") {
      stack <- c(stack, list(numeric()))
    } else if (token == ")") {
      if (length(stack) == 1L) {
        fail("the parentheses do not match")
      }
      last <- stack[[length(stack)]]
      stack[[length(stack)]] <- NULL
    } else {
      last <- stats::setNames(1, if (token == "D") "[2H]" else token)
    }
  }
  if (length(stack) != 1L) {
    fail("the parentheses do not match")
  }
  add(stack, last)[[1L]]
}

# Sum repeated elements. The order must not depend on the locale.
.add_counts <- function(counts) {
  element <- names(counts)
  element <- factor(element, sort(unique(element), method = "radix"))
  total <- tapply(counts, element, sum)
  total <- stats::setNames(as.numeric(total), names(total))
  total[total != 0]
}

# Write counts in Hill order: carbon, hydrogen, then the rest by name. Labels
# follow the element they belong to.
.format_formula <- function(counts) {
  element <- gsub("[^A-Za-z]", "", names(counts))
  has_carbon <- "C" %in% element
  rank <- ifelse(
    has_carbon & element %in% c("C", "H"),
    paste0("0", element),
    paste0("1", element)
  )
  counts <- counts[order(
    rank,
    startsWith(names(counts), "["),
    method = "radix"
  )]
  number <- ifelse(
    counts == 1,
    "",
    .plain_number(counts)
  )
  paste0(names(counts), number, collapse = "")
}

.plain_number <- function(x) format(x, trim = TRUE, scientific = FALSE)

# Read "[2M+Na]+" as two molecules, plus Na, with charge 1.
.parse_adduct <- function(text, call = rlang::caller_env()) {
  whole <- "^\\[((?:[1-9][0-9]*)?)M((?:[+-][0-9]*[A-Z][A-Za-z0-9()]*)*)\\]((?:[1-9][0-9]*)?)([+-])$"
  if (!rlang::is_string(text) || !grepl(whole, text, perl = TRUE)) {
    cli::cli_abort(
      c(
        "Cannot read the adduct {.val {text}}.",
        i = "Write it like {.val [M+H]+}, {.val [2M+Na]+} or {.val [M-H2O+H]+}, with formulas in place of names such as ACN."
      ),
      call = call
    )
  }
  number <- function(x) if (nzchar(x)) as.numeric(x) else 1
  changes <- sub(whole, "\\2", text, perl = TRUE)
  terms <- regmatches(changes, gregexpr("[+-][^+-]+", changes))[[1L]]
  counts <- lapply(terms, function(term) {
    sign <- if (startsWith(term, "-")) -1 else 1
    times <- number(sub("^[+-]([0-9]*).*", "\\1", term))
    sign * times * .parse_formula(sub("^[+-][0-9]*", "", term), call = call)
  })
  sign <- if (sub(whole, "\\4", text, perl = TRUE) == "+") 1L else -1L
  list(
    molecules = number(sub(whole, "\\1", text, perl = TRUE)),
    change = if (length(counts) > 0L) {
      .add_counts(unlist(counts))
    } else {
      numeric()
    },
    charge = sign * as.integer(number(sub(whole, "\\3", text, perl = TRUE)))
  )
}

.ion_counts <- function(molecule, adduct) {
  .add_counts(c(adduct$molecules * molecule, adduct$change))
}
