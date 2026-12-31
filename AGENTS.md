# AGENTS.md

Guidance for coding agents working in this repository.

## What belongs here

measure.ms is a technique pack for
[measure](https://github.com/JamesHWade/measure). Read
`inst/specs/ms-backend-boundary-v1.md` in the measure repository before
adding a feature. Core measure owns acquisition records, the lightweight
mzML and ANDI-MS readers, targeted ion chromatograms and correspondence.
This package owns the work that needs Bioconductor or other specialist
software.

- Return core records such as `measure_acquisition()`. Attach
  `measure_ms_metadata()` and `measure_parser_declaration()` so that
  readers can see the source, backend version, assumptions and lost
  fields.
- Keep raw scans separate from anything derived from them.
- A mass match, shared retention time or similarity score is evidence
  for a candidate. Do not report it as a confirmed identity.
- Compare numerical results with an independent calculation or reader.
  State the tolerance before comparing.
- Bioconductor packages that the code uses go in `Suggests`, with an
  error that says how to install them when they are missing. Packages
  that only the website uses, such as data packages, go in
  `Config/Needs/website`.

## Commands

``` r

devtools::document()
devtools::test()
devtools::check()   # 0 errors, 0 warnings, 0 notes
```

``` bash
air format .
jarl check .
```

## Workflow

- Work on a branch in your own worktree. Only merge commits go to
  `main`.
- Write tests with testthat edition 3, and add a `NEWS.md` bullet for
  each change users will notice.
- List new exports in `_pkgdown.yml` once it has a reference section.
- Examples should plot the signal behind a result and label units. Set
  `fig.alt` in articles. Help pages have no place for it, so say in a
  comment or title what the plot shows.
- Open pull requests ready for review. The maintainer merges them.
- Track work for this package in its
  [issues](https://github.com/JamesHWade/measure.ms/issues). Work that
  spans packages belongs in the [measure
  backlog](https://github.com/JamesHWade/measure/issues) with the
  `area: ms` label.
