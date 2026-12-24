#' Curate sequences from genbank
#'
#' After downloading sequences from genbank, this function curates sequences
#' based on taxonomic information. Note that this function provides two summary
#' datasets. First, the accession numbers. Second, the taxonomic information
#' for each species in the database. The taxonomy strictly follows
#' the gbif taxonomic backbone. The resulting files are saved to
#'\code{"1.CuratedSequences"}. The resulting files also have the most recent
#'curated taxonomy following the gbif taxonomic backbone.
#'
#' @param species_names A vector of species names
#' @param database A name of a database with taxonomic information.
#'                 'gbif' only works for animals and plants. Databases
#'                 follows taxize::classification
#' @param kingdom Optional and only used when database = 'gbif'. Two possible
#'                options: "animals" or "plants."
#' @param ranks Taxonomic ranks to retrieve from the target species.
#'
#' @importFrom rgbif name_backbone
#' @importFrom taxize classification
#' @importFrom pbapply pblapply
#'
#' @return \code{data.frame} of taxonomic information for the target species
#'         (valid in the database)
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' taxonomy.retrieve(
#'   species_names = c(
#'     "Felis_catus", "PREDICTED:_Vulpes",
#'     "Phoca_largha", "PREDICTED:_Phoca",
#'     "PREDICTED:_Manis", "Felis_silvestris", "Felis_nigripes"
#'   ),
#'   database = "gbif", kingdom = "animals"
#' )
#' }

taxonomy.retrieve <-
  function(species_names = NULL,
           database = "gbif",
           kingdom = NULL,
           ranks =
             c("kingdom",
               "phylum",
               "class",
               "order",
               "family",
               "genus",
               "species")) {
    
    
    if (database != "gbif") {
      taxo <- classification(species_names, db = database, rows = 1)
      invisible(Taxonomy_species <-
                  as.data.frame(do.call(
                    rbind, lapply(seq_along(taxo), function(x) {
                      if (!all(is.na(taxo[[x]]))) {
                        t(data.frame(taxo[[x]][taxo[[x]][, 2] %in% ranks, 1]))
                      } else {
                        sma <- matrix(nrow = 1, ncol = length(ranks) - 1)
                        cbind(sma, species_names[x])
                      }
                    })
                  )))
      row.names(Taxonomy_species) <- NULL
      colnames(Taxonomy_species) <- ranks
      Taxonomy_species$species <-
        sub(" ", "_", Taxonomy_species$species)
      Taxonomy_species
    } else {
      ## If animals and plants
      gbif_taxonomy <-
        pblapply(species_names, function(x)
          as.data.frame(name_backbone(name = x, kingdom = kingdom)))
      Taxonomy_species <-
        lapply(seq_along(gbif_taxonomy), function(y) {
          sub1 <- gbif_taxonomy[[y]]
          cate <-
            t(data.frame(unlist(lapply(seq_along(ranks), function(x) {
              nu <- which(colnames(sub1) == ranks[x])
              if (length(nu) != 1) {
                NA
              } else {
                sub1[, nu]
              }
            }))))
          colnames(cate) <- ranks
          row.names(cate) <- NULL
          cate
        })
      Taxonomy_species <- do.call(rbind.data.frame, Taxonomy_species)
      Taxonomy_species
    }
  }