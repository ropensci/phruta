#' Retrieve accession numbers and titles for a given combination of species and genes in genbank
#'
#' Retrieve accession numbers and titles for complex searches conducted in genbank.
#' Note that this function depends on \code{acc.retrieve} as it actually uses \code{expand.grid}
#' to find all the relevant organism/gene combinations in genbank.
#'
#' @param clades A vector of clade names (character). Note that this can either be
#'               the name of a clade (e.g. Apis) or the code in NCBI (e.g. txid7459).
#' @param species A vector of species names (logical). Note that this can either be
#'               the name of a clade (e.g. Apis) or the code in NCBI (e.g. txid7459).
#' @param genes A vector of gene names (character), or a named list with several names
#'              for each gene. The names of the list are used in the results.
#' @param speciesLevel Whether the result should be a species-level dataset (logical).
#' @param npar Number of parallel searches (the default is probably the best option).
#' @param nSearchesBatch Number of searches per batch
#' @param combine Whether all the clades and species are included in the same search
#'                (logical). This is faster for many clades.
#' @param maxSeqs Maximum number of sequences to list for each search (numeric).
#'
#' @return This function returns an object of class \code{data.frame} that
#'        includes the following columns. First, \code{Species} with the 
#'        species name listed in GenBank. Second, \code{Ti} including the title
#'        of the accession in GenBank. Third, \code{Acc} listing the accession
#'        number. Fourth, \code{AccVersion} with the accession number and its
#'        version. Fifth, \code{gene} including the name of the target gene.
#'        Sixth, \code{Length} with the length of the sequence.
#'
#' @name acc.table.retrieve
#'
#'
#' @import reutils
#' @import foreach
#' @import doParallel
#' @import doSNOW
#'
#' @examples
#' \dontrun{
#' acc.table.retrieve(
#'  clades  = c('Felis', 'Vulpes', 'Phoca'),
#'  species = 'Manis_pentadactyla' ,
#'  genes   = c("A2AB","ADORA3","ADRB2","APOB",
#'             "APP","ATP7","BCHE","BDNF",
#'             "BMI1","BRCA1","BRCA2","CNR1",
#'             "COI","CREM","CYTB","DMP1",
#'             "EDG1","ENAM","FBN1","GHR",
#'             "IRBP","ND1","ND2","PLCB4",
#'             "PNOC","RAG1a","RAG1b","RAG2",
#'             "TTN","TYR1","VWF"),
#'  speciesLevel = FALSE
#' )
#'
#' acc.table.retrieve(
#'  clades  = c('Felis', 'Vulpes', 'Phoca'),
#'  genes   = list(COI = c("COI", "COX1"), CYTB = c("cytb", "cytochrome b")),
#'  speciesLevel = FALSE, combine = TRUE
#' )
#' }
#' @export


acc.table.retrieve <- function(clades = NULL,
                               species = NULL,
                               genes = NULL,
                               speciesLevel = NULL,
                               npar = 2,
                               nSearchesBatch = 499,
                               combine = FALSE,
                               maxSeqs = Inf){

  if (!is.list(genes)) names(genes) <- genes
  organisms <- if (combine) list(c(clades, species)) else as.list(c(clades, species))
  fullTerms <- expand.grid(seq_along(organisms), seq_along(genes))
  fullSearch <-
    Map(acc.retrieve,
        organism = organisms[fullTerms[,1]],
        gene = genes[fullTerms[,2]],
        speciesLevel = speciesLevel,
        npar = npar,
        nSearchesBatch = nSearchesBatch,
        gene.name = names(genes)[fullTerms[,2]],
        maxSeqs = maxSeqs)
if(length(fullSearch) >0){
  fullSearch.df <- do.call(rbind.data.frame, fullSearch)
  row.names(fullSearch.df) <- NULL
  fullSearch.df
}else{
  message("\nNo genes accession numners identified for the combination of genes and taxa...")
}
}
