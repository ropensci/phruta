# Tree dating with IQ-TREE

Dates the combined tree from `tree.iqtree` using the least-squares
method (LSD2) in IQ-TREE. This method is fast and useful for exploring
calibrations. All files are saved to `"4.Timetree"`.

## Usage

``` r
tree.dating.iqtree(
  calibrations,
  outgroup,
  folder = "3.Phylogeny",
  iqtree_exec = "iqtree3",
  replicates = 100,
  seed = 1234,
  threads = "AUTO"
)
```

## Arguments

- calibrations:

  A `data.frame` with one calibration per row and the columns `taxon1`
  and `taxon2` (two species whose most recent common ancestor is dated),
  `min` and `max` (ages in millions of years, `NA` if unknown), and
  `source` (reference of the fossil or age).

- outgroup:

  Species in the outgroup, used to root the tree (character).

- folder:

  Name of the folder with the output of `tree.iqtree` (character).

- iqtree_exec:

  Name or path of the IQ-TREE executable, version 2 or later
  (character).

- replicates:

  Number of replicates for the confidence intervals (numeric).

- seed:

  Random seed (numeric).

- threads:

  Number of threads, or `"AUTO"`.

## Value

A list with the dated tree (`tree`), the age and confidence interval of
each node (`ages`), and the calibrations with their estimated ages
(`calibrations`). Nodes are numbered as in `tree`.

## Examples

``` r
if (FALSE) { # \dontrun{
calibrations <- data.frame(taxon1 = "Felis_catus", taxon2 = "Phoca_largha",
                           min = 40, max = 60, source = "Reference")
tree.dating.iqtree(calibrations, outgroup = "Manis_pentadactyla")
} # }
```
