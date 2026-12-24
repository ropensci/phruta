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
