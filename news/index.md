# Changelog

## phruta 0.6.1

- acc.table.retrieve() accepts several names for the same gene, combines
  clades in one search with combine, and limits the number of sequences
  with maxSeqs.
- Small searches are faster on Mac.

## phruta 0.5.0

New function
[`tree.dating.sample()`](https://ropensci.github.io/phruta/reference/tree.dating.sample.md)
dates a tree with ages from published trees and returns a set of dated
trees.

## phruta 0.4.0

New function
[`tree.dating.iqtree()`](https://ropensci.github.io/phruta/reference/tree.dating.iqtree.md)
dates the tree from
[`tree.iqtree()`](https://ropensci.github.io/phruta/reference/tree.iqtree.md)
with least-squares dating, using a table of calibrations with their
sources.

## phruta 0.3.0

- New function tree.iqtree() infers the combined tree, the gene trees
  and gene concordance factors with IQ-TREE.
- sq.retrieve.indirect() no longer stops when GenBank fails to return a
  sequence.

## `phruta` 0.2.0

- sq.curate() accepts a taxonomy table with the new taxonomy argument.
- acc.table.retrieve() returns the sequence length in the Length column.

## phruta 0.1.5

- sq.curate() works again with rgbif 3.9.0 and later. Species names now
  follow the Catalogue of Life when using a recent rgbif.
- Fixed sq.curate(), which did not always remove outliers or species
  outside filterTaxonomicCriteria.
- removeOutliers is now FALSE by default.

## `phruta` 0.1.4

- Fixed a bug in
  [`sq.retrieve.direct()`](https://ropensci.github.io/phruta/reference/sq.retrieve.direct.md)
  where a failed sequence search (caught by `tryCatch`) could crash the
  function with an “argument is of length zero” error instead of just
  skipping that search.
- Fixed a bug in
  [`acc.retrieve()`](https://ropensci.github.io/phruta/reference/acc.retrieve.md)
  where running on an operating system other than macOS, Linux, or
  Windows left the results object unassigned instead of falling back to
  a working code path.
- Removed the duplicated curation logic in
  [`sq.curate()`](https://ropensci.github.io/phruta/reference/sq.curate.md).
  The function now shares one internal implementation between its
  file-based and object-based modes, so a fix only needs to be made once
  going forward.
- Removed a broken `Release` job from the R-CMD-check GitHub Action
  workflow. It referenced a job id that didn’t exist and called scripts
  (`deploy.sh`, a Docker Hub webhook) that aren’t part of this
  repository.
- Added a Bioconductor install step to the R-CMD-check GitHub Action so
  `Biostrings`, `msa`, `odseq`, and `DECIPHER` install correctly on CI.
  These are Bioconductor packages and were never reliably resolved by
  [`remotes::install_deps()`](https://remotes.r-lib.org/reference/install_deps.html)
  alone.
- Updated `actions/checkout`, `actions/cache`, and
  `actions/upload-artifact` in the R-CMD-check GitHub Action to v4.
  GitHub deprecated `actions/cache` v1/v2 and started failing runs that
  use them, and `actions/upload-artifact` was pinned to the floating
  `@main` tag, which can change without warning.
- Applied the same `actions/checkout`/`actions/cache` v4 update to the
  pkgdown and test-coverage GitHub Actions, and added a matching
  Bioconductor install step to both, since both install the package and
  need `Biostrings`, `msa`, `odseq`, and `DECIPHER` to do so.
- Fixed a malformed tag trigger in the pkgdown workflow (`-'*'` instead
  of `- '*'`), which is invalid YAML list syntax and likely meant the
  release-tag trigger was never actually firing.
- Confirmed `Remotes:` in DESCRIPTION still needs `cran/ips`, since
  `ips` was archived on CRAN in November 2025. `Rogue` needs no remote,
  it remains on CRAN.

## `phruta` 0.1.3

- Version accepted in ROpenSci
- `salphycon` released (v. 0.1)
