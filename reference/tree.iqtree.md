# Tree inference with IQ-TREE

Infers a tree for the combined alignment, with one partition per gene
and ultrafast bootstrap. When there are at least two genes, it also
infers one tree per gene and calculates gene concordance factors. The
best model is selected by IQ-TREE. All files are saved to
`"3.Phylogeny"`.

## Usage

``` r
tree.iqtree(
  folder = "2.Alignments",
  FilePatterns = "Masked_",
  aln.object = NULL,
  iqtree_exec = "iqtree3",
  Bootstrap = 1000,
  outgroup = NULL,
  seed = 1234,
  threads = "AUTO"
)
```

## Arguments

- folder:

  Name of the folder with the aligned sequences (character).

- FilePatterns:

  A string that is common to all the files in `folder` to be used
  (character).

- aln.object:

  The object returned by `sq.aln`. Only use if the alignments were not
  saved locally.

- iqtree_exec:

  Name or path of the IQ-TREE executable, version 2 or later
  (character).

- Bootstrap:

  Number of ultrafast bootstrap replicates, at least 1000 (numeric).

- outgroup:

  Species in the outgroup (character; optional).

- seed:

  Random seed (numeric).

- threads:

  Number of threads, or `"AUTO"`.

## Value

A list with the combined tree (`tree`), the gene trees (`gene.trees`)
and the combined tree with bootstrap and gene concordance factors as
node labels (`concordance`). The last two are `NULL` with a single gene.

## Examples

``` r
if (FALSE) { # \dontrun{
tree.iqtree(folder = "2.Alignments", FilePatterns = "Masked_",
            outgroup = "Manis_pentadactyla")
} # }
```
