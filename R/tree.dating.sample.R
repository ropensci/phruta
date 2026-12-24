#' Tree dating with ages from published trees
#'
#' Dates a tree using the ages of the nodes that it shares with published dated
#' trees. In each replicate, the ages come from one published tree chosen at
#' random and the branch lengths vary according to the number of sites and to
#' differences in rates among branches. Each replicate is dated with the
#' least-squares method (LSD2) in IQ-TREE. The topology is the same in all
#' replicates. All files are saved to \code{"4.Timetree"}.
#'
#' @param outgroup Species in the outgroup, used to root the tree (character).
#' @param trees Published dated trees (\code{phylo} or \code{multiPhylo}) with
#'              species as tips. If \code{NULL}, the family-level tree from
#'              Scholl and Wiens (2016) is used.
#' @param tree Tree to be dated (\code{phylo}), with branch lengths in
#'             substitutions per site. If \code{NULL}, the tree from
#'             \code{tree.iqtree} or \code{tree.raxml} is used.
#' @param sites Number of sites in the alignment (numeric). Only needed if
#'              \code{tree} is provided.
#' @param replicates Number of dated trees (numeric).
#' @param clock.sd Variation in rates among branches, as the standard deviation
#'                 of a lognormal distribution with a mean of one (numeric).
#' @param folder Name of the folder with the output of \code{tree.iqtree} or
#'               \code{tree.raxml} (character).
#' @param taxonomyFolder Name of the folder with \code{"1.Taxonomy.csv"}. Only
#'                       used if \code{trees} is \code{NULL} (character).
#' @param iqtree_exec Name or path of the IQ-TREE executable (character).
#' @param seed Random seed (numeric).
#'
#' @importFrom geiger congruify.phylo
#'
#' @return A list with the dated tree (\code{tree}, median ages), all the dated
#'         trees (\code{trees}), the median age and 95\% interval of each node
#'         (\code{ages}), and the ages taken from each published tree
#'         (\code{calibrations}). Nodes are numbered as in \code{tree}.
#'
#' @references Scholl, Joshua P., and John J. Wiens. "Diversification rates and
#'             species richness across the Tree of Life." Proceedings of the
#'             Royal Society B: Biological Sciences 283.1838 (2016): 20161334.
#'
#' @examples
#' \dontrun{
#' published <- ape::read.tree("published_trees.tre")
#' tree.dating.sample(outgroup = "Manis_pentadactyla", trees = published)
#' }
#' @export

tree.dating.sample <- function(outgroup,
                               trees = NULL,
                               tree = NULL,
                               sites = NULL,
                               replicates = 100,
                               clock.sd = 0.2,
                               folder = "3.Phylogeny",
                               taxonomyFolder = "1.CuratedSequences",
                               iqtree_exec = "iqtree3",
                               seed = 1234) {
  if (Sys.which(iqtree_exec) == "")
    stop("IQ-TREE was not found. Please check the iqtree_exec argument")

  if (is.null(tree)) {
    files <- file.path(folder, c("concat.treefile", "RAxML_bipartitions.phruta"))
    files <- files[file.exists(files)]
    if (length(files) == 0)
      stop("Please run tree.iqtree or tree.raxml first, or provide a tree")
    tree <- read.tree(files[1])
    if (is.null(sites)) {
      alns <- list.files(file.path(folder, "genes"), full.names = TRUE)
      if (length(alns) == 0)
        alns <- list.files("2.Alignments", "Masked_", full.names = TRUE)
      sites <- sum(sapply(alns, function(x) length(read.FASTA(x)[[1]])))
    }
  }
  if (is.null(sites) || sites == 0)
    stop("Please provide the number of sites in the alignment")
  if (is.null(tree$edge.length)) stop("The tree needs branch lengths")
  if (!all(outgroup %in% tree$tip.label)) stop("The outgroup is not in the tree")
  tree$node.label <- NULL
  if (is.rooted(tree)) tree <- unroot(tree)
  if (!is.monophyletic(tree, outgroup)) stop("The outgroup is not monophyletic")

  taxonomy <- NULL
  if (is.null(trees)) {
    trees <- SW.phruta[[1]]
    taxonomy <- read.csv(file.path(taxonomyFolder, "1.Taxonomy.csv"))
    row.names(taxonomy) <- taxonomy$species_names
    taxonomy <- base::as.matrix(taxonomy)
  }
  if (inherits(trees, "phylo")) trees <- list(trees)
  if (length(trees) == 1)
    message("Only one published tree is used. The intervals do not include ",
            "the uncertainty in its ages")

  if (interactive() && !isTRUE(pkg.env$.testMode)) {
    UI <- readline(paste0("This function might overwrite ",
                          "4.Timetree", ". Are you sure you want to continue? (y/n)  "))
    if (UI != "y") stop("Exiting since you did not press y")
  }

  set.seed(seed)
  source.tree <- sample(length(trees), replicates, replace = TRUE)

  # Node numbers must increase from the root to the tips to match the nodes
  rooted <- root(tree, outgroup, resolve.root = TRUE)
  rooted <- read.tree(text = write.tree(rooted))
  get.ages <- function(i) {
    published <- trees[[i]]
    if (is.null(taxonomy)) {
      shared <- intersect(published$tip.label, rooted$tip.label)
      if (length(shared) < 2) return(NULL)
      published <- keep.tip(published, shared)
    }
    matched <- suppressWarnings(
      congruify.phylo(published, rooted, taxonomy = taxonomy, scale = NA))
    if (!is.list(matched)) return(NULL)
    data.frame(source.tree = i, taxon1 = matched$calibrations$taxonA,
               taxon2 = matched$calibrations$taxonB,
               age = matched$calibrations$MaxAge)
  }
  calibrations <- do.call(rbind, lapply(sort(unique(source.tree)), get.ages))
  if (!all(source.tree %in% calibrations$source.tree))
    stop("Some of the published trees do not share any nodes with the tree")

  unlink("4.Timetree", recursive = TRUE)
  dir.create("4.Timetree")
  run.folder <- tempfile("dating")
  dir.create(run.folder)
  on.exit(unlink(run.folder, recursive = TRUE))
  path <- function(x) file.path(run.folder, x)

  # IQ-TREE needs an alignment but does not use it when branch lengths are fixed
  dummy <- replicate(Ntip(tree), sample(c("a", "c", "g", "t"), 50, replace = TRUE),
                     simplify = FALSE)
  names(dummy) <- tree$tip.label
  write.FASTA(as.DNAbin(dummy), path("dummy.fasta"))

  date.tree <- function(i) {
    n <- length(tree$edge.length)
    draw <- tree
    draw$edge.length <- rpois(n, tree$edge.length * sites) / sites *
      rlnorm(n, -clock.sd^2 / 2, clock.sd)
    write.tree(draw, path("draw.tre"))
    ages <- calibrations[calibrations$source.tree == i, ]
    writeLines(paste0(ages$taxon1, ",", ages$taxon2, " -", ages$age), path("ages.txt"))

    # The option -l -1 keeps the nodes with very short branches
    status <- system2(iqtree_exec,
                      c("-s", shQuote(path("dummy.fasta")), "-m", "JC",
                        "-te", shQuote(path("draw.tre")), "-blfix",
                        "-o", paste(outgroup, collapse = ","),
                        "--date", shQuote(path("ages.txt")), "--date-tip", 0,
                        "--date-options", shQuote(paste("-s", sites, "-l -1")),
                        "--prefix", shQuote(path("run")), "-T", 1, "-redo"),
                      stdout = FALSE)
    if (status != 0) stop("IQ-TREE could not date the tree with published tree ", i)
    nexus <- grep("(", readLines(path("run.timetree.nex")), fixed = TRUE, value = TRUE)[1]
    dated <- read.tree(text = gsub("\\[[^]]*\\]", "", sub("^[^(]*", "", nexus)))
    dated$node.label <- NULL
    dated
  }
  dated <- lapply(source.tree, date.tree)
  class(dated) <- "multiPhylo"

  # All the dated trees have the same topology and node numbers
  node.ages <- sapply(dated, function(x) {
    depth <- node.depth.edgelength(x)
    max(depth) - depth
  })
  median.age <- apply(node.ages, 1, median)
  final <- dated[[1]]
  final$edge.length <- median.age[final$edge[, 1]] - median.age[final$edge[, 2]]
  nodes <- Ntip(final) + seq_len(final$Nnode)
  ages <- data.frame(node = nodes, age = median.age[nodes],
                     lower = apply(node.ages[nodes, ], 1, quantile, 0.025),
                     upper = apply(node.ages[nodes, ], 1, quantile, 0.975))

  write.tree(final, "4.Timetree/dated.tre")
  write.tree(dated, "4.Timetree/dated.trees")
  write.csv(ages, "4.Timetree/ages.csv", row.names = FALSE)
  write.csv(calibrations, "4.Timetree/calibrations.csv", row.names = FALSE)
  list(tree = final, trees = dated, ages = ages, calibrations = calibrations)
}
