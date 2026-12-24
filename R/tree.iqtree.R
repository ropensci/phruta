#' Tree inference with IQ-TREE
#'
#' Infers a tree for the combined alignment, with one partition per gene and
#' ultrafast bootstrap. When there are at least two genes, it also infers one
#' tree per gene and calculates gene concordance factors. The best model is
#' selected by IQ-TREE. All files are saved to \code{"3.Phylogeny"}.
#'
#' @param folder Name of the folder with the aligned sequences (character).
#' @param FilePatterns A string that is common to all the files in \code{folder}
#'                     to be used (character).
#' @param aln.object The object returned by \code{sq.aln}. Only use if the
#'                   alignments were not saved locally.
#' @param iqtree_exec Name or path of the IQ-TREE executable, version 2 or later
#'                    (character).
#' @param Bootstrap Number of ultrafast bootstrap replicates, at least 1000
#'                  (numeric).
#' @param outgroup Species in the outgroup (character; optional).
#' @param seed Random seed (numeric).
#' @param threads Number of threads, or \code{"AUTO"}.
#'
#' @importFrom ape read.FASTA write.FASTA read.tree
#'
#' @return A list with the combined tree (\code{tree}), the gene trees
#'         (\code{gene.trees}) and the combined tree with bootstrap and gene
#'         concordance factors as node labels (\code{concordance}). The last
#'         two are \code{NULL} with a single gene.
#'
#' @examples
#' \dontrun{
#' tree.iqtree(folder = "2.Alignments", FilePatterns = "Masked_",
#'             outgroup = "Manis_pentadactyla")
#' }
#' @export

tree.iqtree <- function(folder = "2.Alignments",
                        FilePatterns = "Masked_",
                        aln.object = NULL,
                        iqtree_exec = "iqtree3",
                        Bootstrap = 1000,
                        outgroup = NULL,
                        seed = 1234,
                        threads = "AUTO") {
  if (!is.numeric(Bootstrap) || Bootstrap < 1000)
    stop("Please use at least 1000 bootstrap replicates")
  if (Sys.which(iqtree_exec) == "")
    stop("IQ-TREE was not found. Please check the iqtree_exec argument")

  if (is.null(aln.object)) {
    files <- list.files(folder, FilePatterns, full.names = TRUE)
    alns <- lapply(files, read.FASTA)
    names(alns) <- sub("\\.fasta$", "", basename(files))
  } else {
    alns <- lapply(Filter(Negate(is.null), aln.object), function(x) {
      if (is.null(x$Aln.Masked)) x$Aln.Original else x$Aln.Masked
    })
  }
  if (length(alns) == 0) stop("No alignments were found")

  if (interactive() && !isTRUE(pkg.env$.testMode)) {
    UI <- readline(paste0("This function might overwrite ",
                          "3.Phylogeny", ". Are you sure you want to continue? (y/n)  "))
    if (UI != "y") stop("Exiting since you did not press y")
  }

  unlink("3.Phylogeny", recursive = TRUE)
  dir.create("3.Phylogeny/genes", recursive = TRUE)
  for (i in seq_along(alns)) {
    gene <- gsub("[^A-Za-z0-9]+", "_", names(alns)[i])
    write.FASTA(alns[[i]], paste0("3.Phylogeny/genes/", gene, ".fasta"))
  }

  run <- function(...) {
    status <- system2(iqtree_exec, c(..., "-seed", seed))
    if (status != 0) stop("IQ-TREE failed. Please check the log files in 3.Phylogeny")
  }

  run("-p", "3.Phylogeny/genes", "--prefix", "3.Phylogeny/concat",
      "-B", Bootstrap, "--wbtl", "-T", threads,
      if (!is.null(outgroup)) c("-o", paste(outgroup, collapse = ",")))
  res <- list(tree = read.tree("3.Phylogeny/concat.treefile"),
              gene.trees = NULL, concordance = NULL)

  if (length(alns) > 1) {
    run("-S", "3.Phylogeny/genes", "--prefix", "3.Phylogeny/loci", "-T", threads)
    run("-t", "3.Phylogeny/concat.treefile", "--gcf", "3.Phylogeny/loci.treefile",
        "--prefix", "3.Phylogeny/concord")
    res$gene.trees <- read.tree("3.Phylogeny/loci.treefile")
    res$concordance <- read.tree("3.Phylogeny/concord.cf.tree")
  }
  res
}
