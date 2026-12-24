# Tree dating with ages from published trees

Dates a tree using the ages of the nodes that it shares with published
dated trees. In each replicate, the ages come from one published tree
and the relationships from one bootstrap tree, both chosen at random.
The branch lengths vary according to the number of sites and to
differences in rates among branches. Each replicate is dated with the
least-squares method (LSD2) in IQ-TREE. All files are saved to
`"4.Timetree"`.

## Usage

``` r
tree.dating.sample(
  outgroup,
  trees = NULL,
  tree = NULL,
  boot.trees = NULL,
  sites = NULL,
  replicates = 100,
  clock.sd = 0.2,
  min.nodes = 2,
  folder = "3.Phylogeny",
  taxonomyFolder = "1.CuratedSequences",
  iqtree_exec = "iqtree3",
  seed = 1234
)
```

## Arguments

- outgroup:

  Species in the outgroup, used to root the tree (character).

- trees:

  Published dated trees (`phylo` or `multiPhylo`) with species or genera
  as tips. If `NULL`, the family-level tree from Scholl and Wiens (2016)
  is used.

- tree:

  Tree to be dated (`phylo`), with branch lengths in substitutions per
  site. If `NULL`, the tree from `tree.iqtree` or `tree.raxml` is used.

- boot.trees:

  Bootstrap trees with branch lengths (`multiPhylo`). If `tree` and
  `boot.trees` are `NULL`, the bootstrap trees from `tree.iqtree` are
  used. Without bootstrap trees, the relationships are the same in all
  the replicates.

- sites:

  Number of sites in the alignment (numeric). Only needed if `tree` is
  provided.

- replicates:

  Number of dated trees (numeric).

- clock.sd:

  Variation in rates among branches, as the standard deviation of a
  lognormal distribution with a mean of one (numeric).

- min.nodes:

  Minimum number of nodes that a published tree must share with the tree
  (numeric).

- folder:

  Name of the folder with the output of `tree.iqtree` or `tree.raxml`
  (character).

- taxonomyFolder:

  Name of the folder with `"1.Taxonomy.csv"`. Only used if `trees` is
  `NULL` (character).

- iqtree_exec:

  Name or path of the IQ-TREE executable (character).

- seed:

  Random seed (numeric).

## Value

A list with the dated tree (`tree`, median ages), all the dated trees
(`trees`), the median age and 95\\ (`ages`), and the ages used in each
replicate (`calibrations`). Nodes are numbered as in `tree`. The age of
a node is the age of the common ancestor of its species in each dated
tree, and `support` is the proportion of the dated trees with that node.

## References

Scholl, Joshua P., and John J. Wiens. "Diversification rates and species
richness across the Tree of Life." Proceedings of the Royal Society B:
Biological Sciences 283.1838 (2016): 20161334.

## Examples

``` r
if (FALSE) { # \dontrun{
published <- ape::read.tree("published_trees.tre")
tree.dating.sample(outgroup = "Manis_pentadactyla", trees = published)
} # }
```
