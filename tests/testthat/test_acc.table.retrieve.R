test_that("Sequence length is in the accession table", {
  skip_if_offline()
  skip_on_ci()
  acc <- acc.table.retrieve(species = "Phoca largha", genes = "cytb",
                            speciesLevel = FALSE)
  seq1 <- ape::read.GenBank(acc$Acc[1])
  expect_equal(names(acc)[ncol(acc)], "Length")
  expect_equal(acc$Length[1], length(seq1[[1]]))
  expect_true(all(grepl("\\.[0-9]+$", acc$AccVersion)))
  expect_equal(sub("\\.[0-9]+$", "", acc$AccVersion), as.character(acc$Acc))
})

test_that("Several gene names and clades can be combined", {
  skip_if_offline()
  skip_on_ci()
  one <- acc.table.retrieve(species = c("Phoca largha", "Phoca vitulina"),
                            genes = c("cytb", "cytochrome b"), speciesLevel = FALSE)
  all <- acc.table.retrieve(species = c("Phoca largha", "Phoca vitulina"),
                            genes = list(CYTB = c("cytb", "cytochrome b")),
                            speciesLevel = FALSE, combine = TRUE)
  expect_setequal(all$Acc, one$Acc)
  expect_equal(unique(all$gene), "CYTB")
})

test_that("Names that are not in GenBank are ignored", {
  skip_if_offline()
  skip_on_ci()
  both <- acc.table.retrieve(clades = c("Phoca largha", "Notagenus"), genes = "cytb",
                             speciesLevel = FALSE, combine = TRUE)
  one <- acc.table.retrieve(clades = "Phoca largha", genes = "cytb", speciesLevel = FALSE)
  none <- acc.table.retrieve(clades = "Notagenus", genes = "cytb", speciesLevel = FALSE)
  expect_setequal(both$Acc, one$Acc)
  expect_equal(NROW(none), 0)
})
