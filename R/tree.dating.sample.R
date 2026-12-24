#' Tree dating with ages from published trees
#'
#' Dates a tree using the ages of the nodes that it shares with published dated
#' trees. In each replicate, the ages come from one published tree and the
#' relationships from one bootstrap tree, both chosen at random. The branch
#' lengths vary according to the number of sites and to differences in rates
#' among branches. Each replicate is dated with the least-squares method (LSD2)
#' in IQ-TREE. All files are saved to \code{"4.Timetree"}.
#'
#' @param outgroup Species in the outgroup, used to root the tree (character).
#' @param trees Published dated trees (\code{phylo} or \code{multiPhylo}) with
#'              species or genera as tips. If \code{NULL}, the family-level tree
#'              from Scholl and Wiens (2016) is used.
#' @param tree Tree to be dated (\code{phylo}), with branch lengths in
#'             substitutions per site. If \code{NULL}, the tree from
#'             \code{tree.iqtree} or \code{tree.raxml} is used.
#' @param boot.trees Bootstrap trees with branch lengths (\code{multiPhylo}). If
#'                   \code{tree} and \code{boot.trees} are \code{NULL}, the
#'                   bootstrap trees from \code{tree.iqtree} are used. Without
#'                   bootstrap trees, the relationships are the same in all the
#'                   replicates.
#' @param sites Number of sites in the alignment (numeric). Only needed if
#'              \code{tree} is provided.
#' @param replicates Number of dated trees (numeric).
#' @param clock.sd Variation in rates among branches, as the standard deviation
#'                 of a lognormal distribution with a mean of one (numeric).
#' @param min.nodes Minimum number of nodes that a published tree must share with
#'                  the tree (numeric).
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
#'         (\code{ages}), and the ages used in each replicate
#'         (\code{calibrations}). Nodes are numbered as in \code{tree}. The age
#'         of a node is the age of the common ancestor of its species in each
#'         dated tree, and \code{support} is the proportion of the dated trees
#'         with that node.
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
                               boot.trees = NULL,
                               sites = NULL,
                               replicates = 100,
                               clock.sd = 0.2,
                               min.nodes = 2,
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
    boot.file <- file.path(folder, "concat.ufboot")
    if (is.null(boot.trees) && file.exists(boot.file))
      boot.trees <- read.tree(boot.file)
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

  clean.tree <- function(x) {
    x$node.label <- NULL
    if (is.rooted(x)) unroot(x) else x
  }
  tree <- clean.tree(tree)
  if (!is.monophyletic(tree, outgroup)) stop("The outgroup is not monophyletic")
  if (is.null(boot.trees)) {
    boot.trees <- list(tree)
  } else {
    boot.trees <- lapply(seq_along(boot.trees), function(i) clean.tree(boot.trees[[i]]))
    if (!all(sapply(boot.trees, function(x) setequal(x$tip.label, tree$tip.label))))
      stop("The bootstrap trees and the tree must have the same species")
    boot.trees <- Filter(function(x) is.monophyletic(x, outgroup), boot.trees)
    if (length(boot.trees) == 0)
      stop("The outgroup is not monophyletic in any of the bootstrap trees")
  }

  taxonomy <- NULL
  if (is.null(trees)) {
    trees <- SW.phruta[[1]]
    taxonomy <- read.csv(file.path(taxonomyFolder, "1.Taxonomy.csv"))
    row.names(taxonomy) <- taxonomy$species_names
    taxonomy <- base::as.matrix(taxonomy)
  }
  if (inherits(trees, "phylo")) trees <- list(trees)

  # Node numbers must increase from the root to the tips to match the nodes
  root.tree <- function(x) {
    read.tree(text = write.tree(root(x, outgroup, resolve.root = TRUE)))
  }
  if (is.null(taxonomy)) {
    genera <- sub("_.*", "", tree$tip.label)
    trees <- lapply(seq_along(trees), function(i) {
      published <- trees[[i]]
      shared <- intersect(published$tip.label, c(tree$tip.label, genera))
      if (length(shared) < 2) NULL else keep.tip(published, shared)
    })
  }
  get.ages <- function(x, i) {
    if (is.null(trees[[i]])) return(NULL)
    matched <- suppressWarnings(
      congruify.phylo(trees[[i]], root.tree(x), taxonomy = taxonomy, scale = NA))
    if (!is.list(matched)) return(NULL)
    data.frame(source.tree = i, taxon1 = matched$calibrations$taxonA,
               taxon2 = matched$calibrations$taxonB,
               age = matched$calibrations$MaxAge)
  }

  n.nodes <- sapply(seq_along(trees), function(i) NROW(get.ages(tree, i)))
  usable <- which(n.nodes >= min.nodes)
  if (length(usable) == 0)
    stop("None of the published trees shares at least ", min.nodes,
         " nodes with the tree")
  if (length(usable) < length(trees))
    message(length(trees) - length(usable), " of ", length(trees),
            " published trees share fewer than ", min.nodes,
            " nodes with the tree and are not used")
  if (length(usable) == 1)
    message("Only one published tree is used. The intervals do not include ",
            "the uncertainty in its ages")

  if (interactive() && !isTRUE(pkg.env$.testMode)) {
    UI <- readline(paste0("This function might overwrite ",
                          "4.Timetree", ". Are you sure you want to continue? (y/n)  "))
    if (UI != "y") stop("Exiting since you did not press y")
  }
  unlink("4.Timetree", recursive = TRUE)
  dir.create("4.Timetree")
  run.folder <- tempfile("dating")
  dir.create(run.folder)
  on.exit(unlink(run.folder, recursive = TRUE))
  path <- function(x) file.path(run.folder, x)
  set.seed(seed)

  # IQ-TREE needs an alignment but does not use it when branch lengths are fixed
  dummy <- replicate(Ntip(tree), sample(c("a", "c", "g", "t"), 50, replace = TRUE),
                     simplify = FALSE)
  names(dummy) <- tree$tip.label
  write.FASTA(as.DNAbin(dummy), path("dummy.fasta"))

  # Bootstrap trees without enough shared nodes are replaced by another one
  draw.tree <- function(i) {
    for (b in sample(length(boot.trees))) {
      ages <- get.ages(boot.trees[[b]], i)
      if (NROW(ages) >= min.nodes) return(list(tree = boot.trees[[b]], ages = ages))
    }
    stop("None of the bootstrap trees shares at least ", min.nodes,
         " nodes with published tree ", i)
  }

  date.tree <- function(x, ages) {
    n <- length(x$edge.length)
    x$edge.length <- rpois(n, x$edge.length * sites) / sites *
      rlnorm(n, -clock.sd^2 / 2, clock.sd)
    write.tree(x, path("draw.tre"))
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
    if (status != 0)
      stop("IQ-TREE could not date the tree with published tree ", ages$source.tree[1])
    nexus <- grep("(", readLines(path("run.timetree.nex")), fixed = TRUE, value = TRUE)[1]
    dated <- read.tree(text = gsub("\\[[^]]*\\]", "", sub("^[^(]*", "", nexus)))
    dated$node.label <- NULL
    dated
  }

  source.tree <- usable[sample(length(usable), replicates, replace = TRUE)]
  draws <- lapply(source.tree, draw.tree)
  dated <- lapply(draws, function(x) date.tree(x$tree, x$ages))
  class(dated) <- "multiPhylo"
  calibrations <- do.call(rbind, lapply(seq_along(draws), function(i) {
    cbind(replicate = i, draws[[i]]$ages)
  }))

  # Common ancestors keep every node at least as old as the nodes within it
  final <- root.tree(tree)
  nodes <- Ntip(final) + seq_len(final$Nnode)
  clades <- lapply(nodes, function(x) extract.clade(final, x)$tip.label)
  ancestors <- lapply(dated, function(x) {
    ancestor <- sapply(clades, function(species) getMRCA(x, species))
    depth <- node.depth.edgelength(x)
    list(age = max(depth) - depth[ancestor],
         present = node.depth(x)[ancestor] == lengths(clades))
  })
  node.ages <- do.call(cbind, lapply(ancestors, function(x) x$age))
  present <- do.call(cbind, lapply(ancestors, function(x) x$present))
  ages <- data.frame(node = nodes, age = apply(node.ages, 1, median),
                     lower = apply(node.ages, 1, quantile, 0.025),
                     upper = apply(node.ages, 1, quantile, 0.975),
                     support = rowMeans(present))
  all.ages <- c(rep(0, Ntip(final)), ages$age)
  final$edge.length <- all.ages[final$edge[, 1]] - all.ages[final$edge[, 2]]

  write.tree(final, "4.Timetree/dated.tre")
  write.tree(dated, "4.Timetree/dated.trees")
  write.csv(ages, "4.Timetree/ages.csv", row.names = FALSE)
  write.csv(calibrations, "4.Timetree/calibrations.csv", row.names = FALSE)
  list(tree = final, trees = dated, ages = ages, calibrations = calibrations)
}
