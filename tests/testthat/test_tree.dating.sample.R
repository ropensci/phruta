unlink("4.Timetree", recursive = TRUE)

# The six species in the clade of interest are f1 to f6
true <- ape::read.tree(text = paste0(
  "(((((f1:8,f2:8):7,(f3:5,f4:5):10):10,(f5:12,f6:12):13):20,",
  "((r1:18,r2:18):17,(r3:25,r4:25):10):10):25,(O1:30,O2:30):40);"))
tree <- true
tree$edge.length <- true$edge.length * 0.002

# Published trees only have one species of that clade
published <- ape::keep.tip(true, c("f1", "r1", "r2", "r3", "r4", "O1", "O2"))
set.seed(1)
samples <- lapply(rlnorm(20, 0, 0.1), function(x) {
  published$edge.length <- published$edge.length * x
  published
})
class(samples) <- "multiPhylo"

test_that("Missing information gives an error", {
  skip_if(Sys.which("iqtree3") == "")
  expect_error(tree.dating.sample("O1", samples, tree), "number of sites")
  expect_error(tree.dating.sample("X", samples, tree, sites = 2000), "not in the tree")
  other <- published
  other$tip.label <- paste0("x", other$tip.label)
  expect_error(tree.dating.sample(c("O1", "O2"), other, tree, sites = 2000),
               "do not share any nodes")
})

test_that("Known ages are recovered", {
  skip_if(Sys.which("iqtree3") == "")
  res <- tree.dating.sample(c("O1", "O2"), samples, tree, sites = 2000)

  expect_length(res$trees, 100)
  expect_true(ape::is.ultrametric(res$tree, tol = 1e-4))
  expect_true(all(table(res$calibrations$source.tree) == 6))

  crown <- res$ages[res$ages$node == ape::getMRCA(res$tree, c("f1", "f6")), ]
  expect_true(crown$lower < 25 && crown$upper > 25)
  expect_true(abs(crown$age - 25) < 5)
})

test_that("The ages of a single published tree are kept", {
  skip_if(Sys.which("iqtree3") == "")
  expect_message(
    res <- tree.dating.sample(c("O1", "O2"), published, tree, sites = 2000,
                              replicates = 10),
    "Only one published tree")
  stem <- res$ages[res$ages$node == ape::getMRCA(res$tree, c("f1", "r1")), ]
  expect_equal(stem$age, 45, tolerance = 0.01)
})

unlink("4.Timetree", recursive = TRUE)
