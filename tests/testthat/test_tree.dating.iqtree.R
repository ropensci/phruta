unlink(c("3.Phylogeny", "4.Timetree"), recursive = TRUE)

true <- ape::read.tree(text = "((((A:20,B:20):20,(C:30,D:30):10):30,E:70):30,O:100);")
bases <- c("a", "c", "g", "t")

make_gene <- function(tree, sites, rate) {
  seqs <- list()
  seqs[[ape::Ntip(tree) + 1]] <- sample(bases, sites, replace = TRUE)
  for (i in seq_len(nrow(tree$edge))) {
    x <- seqs[[tree$edge[i, 1]]]
    hit <- runif(sites) > exp(-4 / 3 * rate * tree$edge.length[i])
    x[hit] <- sample(bases, sum(hit), replace = TRUE)
    seqs[[tree$edge[i, 2]]] <- x
  }
  seqs <- seqs[seq_len(ape::Ntip(tree))]
  names(seqs) <- tree$tip.label
  ape::as.DNAbin(seqs)
}

calibrations <- data.frame(taxon1 = c("A", "A"), taxon2 = c("C", "E"),
                           min = c(40, 60), max = c(40, 90), source = "Test")

test_that("Wrong calibrations give an error", {
  expect_error(tree.dating.iqtree(calibrations[, -5], outgroup = "O"), "columns")
  no_max <- transform(calibrations, max = NA)
  expect_error(tree.dating.iqtree(no_max, outgroup = "O"), "maximum age")
  reversed <- transform(calibrations, min = 100)
  expect_error(tree.dating.iqtree(reversed, outgroup = "O"), "older")
})

test_that("Known ages are recovered", {
  skip_if(Sys.which("iqtree3") == "")
  set.seed(1)
  alns <- list(g1 = list(Aln.Original = make_gene(true, 2000, 0.002)),
               g2 = list(Aln.Original = make_gene(true, 2000, 0.002)))
  tree.iqtree(aln.object = alns, outgroup = "O", threads = 1)
  res <- tree.dating.iqtree(calibrations, outgroup = "O", threads = 1)

  expect_true(ape::is.ultrametric(res$tree, tol = 1e-4))
  expect_equal(res$calibrations$estimated[1], 40, tolerance = 0.01)
  expect_true(res$calibrations$estimated[2] >= 60 && res$calibrations$estimated[2] <= 90)

  ab <- res$ages[res$ages$node == ape::getMRCA(res$tree, c("A", "B")), ]
  expect_true(abs(ab$age - 20) < 5)
  expect_true(ab$lower <= ab$age && ab$age <= ab$upper)
})

unlink(c("3.Phylogeny", "4.Timetree"), recursive = TRUE)
