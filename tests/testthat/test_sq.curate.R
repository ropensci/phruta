unlink(list.dirs("."), recursive = TRUE)


test_that("expect_error default", {
  expect_error(sq.curate())
})

test_that("filterTaxonomicCriteria length >1", {
  expect_error(sq.curate(filterTaxonomicCriteria = c(1, 2)))
})

test_that("folder null", {
  expect_error(sq.curate(filterTaxonomicCriteria = "A", folder = NULL))
})

test_that("Wrong Kingdom", {
  expect_error(sq.curate(filterTaxonomicCriteria = "A", kingdom = "I"))
})

test_that("assuming the function runs", {
  expect_error(sq.curate(filterTaxonomicCriteria = "A", kingdom = "animals"))
})

test_that("assuming the function runs x2", {
  expect_error(sq.curate(filterTaxonomicCriteria = "A", kingdom = "animals"))
})

species <- c("Vulpes vulpes", "Vulpes lagopus", "Vulpes zerda", "Vulpes corsac",
             "Canis lupus", "Canis latrans", "Phoca largha", "Phoca vitulina",
             "Lynx lynx", "Panthera leo")

set.seed(1)
base <- sample(c("a", "c", "g", "t"), 300, replace = TRUE)
seqs <- rep(list(base), length(species))
seqs[[8]] <- base[101:200]
names(seqs) <- paste0("AB0000", 11:20, " ", species)
sqs <- list(COI = ape::as.DNAbin(seqs))

test_that("Outliers are removed", {
  skip_if_offline()
  res <- sq.curate(filterTaxonomicCriteria = "Vulpes|Canis|Phoca|Lynx|Panthera",
                   kingdom = "animals", sqs.object = sqs, removeOutliers = TRUE)
  kept <- names(res$Sequences$COI$Renamed)
  expect_false("Phoca_vitulina" %in% kept)
  expect_true("Vulpes_vulpes" %in% kept)
})

test_that("Species outside the criteria are removed", {
  skip_if_offline()
  res <- sq.curate(filterTaxonomicCriteria = "Vulpes|Canis|Phoca",
                   kingdom = "animals", sqs.object = sqs, removeOutliers = FALSE)
  kept <- names(res$Sequences$COI$Renamed)
  expect_false(any(c("Lynx_lynx", "Panthera_leo") %in% kept))
  expect_true("Vulpes_vulpes" %in% kept)
})

taxonomy <- data.frame(name = species, kingdom = "Animalia", phylum = "Chordata",
                       class = "Mammalia", order = "Carnivora", family = "Family",
                       genus = sub(" .*", "", species), species = species)
taxonomy$species[1] <- "Vulpes accepted"
taxonomy$order[2] <- NA
taxonomy$species[3] <- NA

test_that("A taxonomy table can be used", {
  res <- sq.curate(filterTaxonomicCriteria = "Vulpes|Canis|Phoca|Lynx|Panthera",
                   sqs.object = sqs, taxonomy = taxonomy)
  kept <- names(res$Sequences$COI$Renamed)
  expect_true(all(c("Vulpes_accepted", "Vulpes_lagopus") %in% kept))
  expect_false(any(c("Vulpes_vulpes", "Vulpes_zerda") %in% kept))
})

test_that("Each synonym gets its own accepted name", {
  synonyms <- taxonomy
  synonyms$species <- species
  synonyms$species[c(1, 5)] <- c("Vulpes accepted", "Canis accepted")
  res <- sq.curate(filterTaxonomicCriteria = "Vulpes|Canis|Phoca|Lynx|Panthera",
                   sqs.object = sqs, taxonomy = synonyms)
  kept <- names(res$Sequences$COI$Renamed)
  expect_equal(kept, sub(" ", "_", synonyms$species))
})

test_that("The taxonomy table has the right columns", {
  expect_error(sq.curate(filterTaxonomicCriteria = "Vulpes", sqs.object = sqs,
                         taxonomy = taxonomy[, -1]), "name column")
})

unlink(list.dirs("."), recursive = TRUE)
