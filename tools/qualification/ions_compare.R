# Compare measure_ms_ions() with the table from ions_oracle.py.
#
#     Rscript tools/qualification/ions_compare.R TABLE.csv
#
# Limits, set before the first comparison:
#   monoisotopic and separate peaks  0.05 ppm
#   mean m/z of combined peaks       1 ppm
#   abundance                        0.1% of the largest peak
limits <- c(
  monoisotopic_ppm = 0.05,
  combined_ppm = 1,
  combined_abundance = 0.001,
  resolved_ppm = 0.05,
  resolved_abundance = 0.001
)

path <- commandArgs(trailingOnly = TRUE)
if (length(path) != 1L) {
  stop("Give the table from ions_oracle.py.")
}
if (!"measure.ms" %in% loadedNamespaces()) {
  library(measure.ms)
}
other <- utils::read.csv(path)
candidates <- unique(other[c("candidate_id", "formula")])
adducts <- unique(other$adduct)

key <- function(x) paste(x$candidate_id, x$adduct)
ppm <- function(x, y) max(abs(1e6 * (x / y - 1)))

one <- measure_ms_ions(candidates, adducts)
first <- other[!duplicated(key(other)), ]
stopifnot(setequal(key(one), key(first)), !anyDuplicated(key(one)))
mono <- ppm(one$mz, first$monoisotopic[match(key(one), key(first))])

# A peak that only one side returns counts as 0 on the other.
ours <- measure_ms_ions(candidates, adducts, "combined", min_abundance = 1e-3)
ours$shift <- as.integer(sub(
  "^M$",
  "0",
  sub("^M(?=.)", "", ours$isotope, perl = TRUE)
))
joined <- merge(
  as.data.frame(ours),
  other[other$peaks == "combined", ],
  by = c("candidate_id", "adduct", "shift"),
  all = TRUE,
  suffixes = c("", "_other")
)
for (column in c("relative_abundance", "abundance")) {
  joined[[column]][is.na(joined[[column]])] <- 0
}
big <- pmin(joined$relative_abundance, joined$abundance) >= 0.01

# Both sides list separate peaks from 1% of the largest, so line them up by m/z.
in_order <- function(x) x[order(key(x), x$mz), ]
ours <- in_order(measure_ms_ions(candidates, adducts, "resolved"))
theirs <- in_order(other[other$peaks == "resolved", ])
stopifnot(identical(key(ours), key(theirs)))

largest <- c(
  mono,
  ppm(joined$mz[big], joined$mz_other[big]),
  max(abs(joined$relative_abundance - joined$abundance)),
  ppm(ours$mz, theirs$mz),
  max(abs(ours$relative_abundance - theirs$abundance))
)
cat(
  nrow(candidates),
  "compounds,",
  nrow(one),
  "ions,",
  sum(big),
  "combined peaks and",
  nrow(ours),
  "separate peaks of at least 1%\n"
)
print(data.frame(
  largest = signif(largest, 3),
  limit = limits,
  ok = largest <= limits
))
if (any(largest > limits)) {
  quit(status = 1L)
}
