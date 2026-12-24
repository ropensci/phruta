unlink("3.Phylogeny", recursive = TRUE)

change <- function(x, sites) {
  x[sites] <- c(a = "c", c = "g", g = "t", t = "a")[x[sites]]
  x
}

make_gene <- function() {
  base <- sample(c("a", "c", "g", "t"), 600, replace = TRUE)
  clade <- change(base, 1:40)
  seqs <- lapply(1:6, function(i) {
    change(if (i <= 3) clade else base, 40 + sample(560, 15))
  })
  names(seqs) <- paste0("Species_", letters[1:6])
  ape::as.DNAbin(seqs)
}

set.seed(1)
alns <- list("gene one" = list(Aln.Original = make_gene()),
             "gene two" = list(Aln.Original = make_gene()))

test_that("Wrong arguments give an error", {
  expect_error(tree.iqtree(aln.object = alns, Bootstrap = 100), "1000")
  expect_error(tree.iqtree(aln.object = alns, iqtree_exec = "not_a_program"),
               "not found")
})

test_that("Combined and gene trees are inferred", {
  skip_if(Sys.which("iqtree3") == "")
  res <- tree.iqtree(aln.object = alns, threads = 1)
  expect_equal(length(res$tree$tip.label), 6)
  expect_equal(length(res$gene.trees), 2)
  expect_true(ape::is.monophyletic(ape::unroot(res$tree),
                                   paste0("Species_", letters[1:3])))
  expect_true(any(grepl("/", res$concordance$node.label)))
  expect_length(ape::read.tree("3.Phylogeny/concat.ufboot"), 1000)
})

unlink("3.Phylogeny", recursive = TRUE)
