#' Retrieve accession numbers and titles for a genbank search
#'
#' Retrieve accession numbers and titles for searches in genbank. This function
#' is useful for exploring the gene-, population-, and species-level sampling
#' in genbank.
#'
#' @param organism The name of one or more taxa. All of them are included in the same
#'                 search (character).
#' @param acc.num Logical indicating whether the \code{organism}
#'                is actually a vector or accession numbers.
#' @param gene The name of a single gene region, or several names of the same region
#'             (character; optional).
#' @param speciesLevel Whether the result should be a species-level dataset (logical).
#' @param npar Number of parallel searches (the default is probably the best option).
#' @param nSearchesBatch Number of searches per batch
#' @param gene.name Name of the gene region in the results (character).
#' @param maxSeqs Maximum number of sequences to list (numeric).
#'
#' @return This function returns an object of class \code{data.frame} that
#'        includes the following columns. First, \code{Species} with the 
#'        species name listed in GenBank. Second, \code{Ti} including the title
#'        of the accession in GenBank. Third, \code{Acc} listing the accession
#'        number. Fourth, \code{gene} including the name of the target gene.
#'        Fifth, \code{Length} with the sequence length in base pairs.
#'
#' @keywords internal
#'
#' @name acc.retrieve
#'
#'
#' @import reutils
#' @import foreach
#' @import doParallel
#' @import doSNOW
#' @import XML
#'
#' @examples
#' \dontrun{
#' acc.retrieve(organism="Vulpes", gene = 'cytb', species=TRUE)
#' }

acc.retrieve <- function(organism,
                         acc.num = FALSE,
                         gene=NULL,
                         speciesLevel=FALSE,
                         npar = 2,
                         nSearchesBatch = 499,
                         gene.name = gene[1],
                         maxSeqs = Inf){

  if (is.null(gene) & speciesLevel ) {stop("\nPlease provide the name of a gene region or disable the species-level filtering")}

  x <- NULL
  get_gene = function(x, search){
    tryCatch({
      recs_summ <- reutils::efetch(db = "nuccore",
                      querykey = search$QueryKey,
                      webenv = search$WebEnv,
                      rettype = "docsum",
                      retmode = "text",
                      retstart = x,
                      retmax = by)
      doc <- reutils::content(recs_summ)
      xml_data <- XML::xmlToList(doc)
      do.call(rbind.data.frame, lapply(xml_data, function(y){
        cbind.data.frame('Ti' = y[[3]][[1]], "Acc" = y[[2]][[1]],
                         "AccVersion" = sub(".*\\|([^|]+\\.[0-9]+)\\|.*", "\\1", y[[4]][[1]]),
                         "Length" = as.numeric(y[[10]][[1]]))
      }))
    }, error = function(e){})
  }


  if (!acc.num) {
  organisms <- paste0("(", paste0(organism, "[orgn]", collapse = " OR "), ") ")
  titles <- if (!is.null(gene)) paste0("AND (", paste0(gene, "[TITL]", collapse = " OR "), ") ")
  base.search <- esearch(term = paste0(organisms, titles,
                                       "NOT sp NOT unverified NOT genome NOT aff NOT cf NOT predicted NOT TSA NOT EST"),
                         db = 'nuccore', usehistory = TRUE)
  }else{
    base.search <- esearch(term = paste(organism, collapse = " "),
                           db = 'nuccore', usehistory = TRUE)
  }


  xml <- content(base.search, "xml")
  search <- XML::xmlToList(xml)
  count <- as.numeric(search$Count)

  # GenBank ignores the names that it does not have
  absent <- unlist(search$ErrorList)
  if (!acc.num && (all(paste0(organism, "[orgn]") %in% absent) ||
                   (!is.null(gene) && all(paste0(gene, "[TITL]") %in% absent)))) count <- 0

  if (count > 0) {
    if (!acc.num) {
    message("\nSequences found for gene ", gene.name, " and organism ",
            paste(organism, collapse = ", "))
    }

    sys <- Sys.info()["sysname"]

    by = nSearchesBatch
    cuts <- seq(0, min(count, maxSeqs) - 1, by)

    if(sys == "Darwin" && length(cuts) > 1){

    cl <- makeCluster(npar, type = "SOCK")
    registerDoSNOW(cl)
    iterations <- length(cuts)
    invisible(pb <- txtProgressBar(max = iterations, style = 3))
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)
    AccDS <- foreach(x = cuts,
                     .packages = "reutils",
                     .options.snow = opts
                     ,.combine = 'rbind'
    ) %dopar% get_gene(x, search = search)
    stopCluster(cl)
    } else {

      # Linux, Windows, and any other platform fall back to pblapply
      AccDS <- pblapply(cuts, function(x){
        get_gene(x, search = search)
      })
      AccDS <- do.call(rbind, AccDS)
    }

    if (NROW(AccDS) < min(count, maxSeqs))
      warning("Only ", NROW(AccDS), " of ", count, " sequences were retrieved for ",
              gene.name, " and ", paste(organism, collapse = " "))

    Species <- sapply(AccDS[,1], function(z) paste(strsplit(z, " ")[[1]][1:2], collapse = " " ))
    AccDS <- cbind.data.frame(Species, AccDS)
    if (!is.null(gene)) {AccDS$gene <- gene.name}
    AccDS <- AccDS[, c(setdiff(names(AccDS), "Length"), "Length")]
    row.names(AccDS) <- NULL

    if (speciesLevel) {
      AccDS[!duplicated(AccDS$Species),]
    }else{
      AccDS
    }

  }else{
    if (!acc.num) {
    message("\nNo sequences found for gene ", gene.name, " and organism ",
            paste(organism, collapse = ", "))
    }
  }
}

