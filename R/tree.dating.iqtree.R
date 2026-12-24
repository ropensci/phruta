#' Tree dating with IQ-TREE
#'
#' Dates the combined tree from \code{tree.iqtree} using the least-squares method
#' (LSD2) in IQ-TREE. This method is fast and useful for exploring calibrations.
#' All files are saved to \code{"4.Timetree"}.
#'
#' @param calibrations A \code{data.frame} with one calibration per row and the
#'                     columns \code{taxon1} and \code{taxon2} (two species whose
#'                     most recent common ancestor is dated), \code{min} and
#'                     \code{max} (ages in millions of years, \code{NA} if
#'                     unknown), and \code{source} (reference of the fossil or age).
#' @param outgroup Species in the outgroup, used to root the tree (character).
#' @param folder Name of the folder with the output of \code{tree.iqtree}
#'               (character).
#' @param iqtree_exec Name or path of the IQ-TREE executable, version 2 or later
#'                    (character).
#' @param replicates Number of replicates for the confidence intervals (numeric).
#' @param seed Random seed (numeric).
#' @param threads Number of threads, or \code{"AUTO"}.
#'
#' @return A list with the dated tree (\code{tree}), the age and confidence
#'         interval of each node (\code{ages}), and the calibrations with their
#'         estimated ages (\code{calibrations}). Nodes are numbered as in
#'         \code{tree}.
#'
#' @examples
#' \dontrun{
#' calibrations <- data.frame(taxon1 = "Felis_catus", taxon2 = "Phoca_largha",
#'                            min = 40, max = 60, source = "Reference")
#' tree.dating.iqtree(calibrations, outgroup = "Manis_pentadactyla")
#' }
#' @export

tree.dating.iqtree <- function(calibrations,
                               outgroup,
                               folder = "3.Phylogeny",
                               iqtree_exec = "iqtree3",
                               replicates = 100,
                               seed = 1234,
                               threads = "AUTO") {
  columns <- c("taxon1", "taxon2", "min", "max", "source")
  if (!all(columns %in% names(calibrations)))
    stop("The calibrations need these columns: ", paste(columns, collapse = ", "))
  min.age <- calibrations$min
  max.age <- calibrations$max
  if (any(is.na(min.age) & is.na(max.age)))
    stop("Each calibration needs a minimum or a maximum age")
  if (all(is.na(max.age)))
    stop("At least one calibration needs a maximum age")
  if (any(min.age > max.age, na.rm = TRUE))
    stop("Minimum ages cannot be older than maximum ages")
  if (Sys.which(iqtree_exec) == "")
    stop("IQ-TREE was not found. Please check the iqtree_exec argument")

  tree.file <- file.path(folder, "concat.treefile")
  if (!file.exists(tree.file)) stop("Please run tree.iqtree first")
  tree <- read.tree(tree.file)
  absent <- setdiff(c(outgroup, calibrations$taxon1, calibrations$taxon2),
                    tree$tip.label)
  if (length(absent) > 0)
    stop("Species not found in the tree: ", paste(absent, collapse = ", "))
  if (!is.monophyletic(tree, outgroup)) stop("The outgroup is not monophyletic")

  if (interactive() && !isTRUE(pkg.env$.testMode)) {
    UI <- readline(paste0("This function might overwrite ",
                          "4.Timetree", ". Are you sure you want to continue? (y/n)  "))
    if (UI != "y") stop("Exiting since you did not press y")
  }
  unlink("4.Timetree", recursive = TRUE)
  dir.create("4.Timetree")

  # IQ-TREE uses negative dates for the past, from oldest to youngest
  dates <- paste0(ifelse(is.na(max.age), "NA", -max.age), ":",
                  ifelse(is.na(min.age), "NA", -min.age))
  fixed <- which(min.age == max.age)
  dates[fixed] <- -max.age[fixed]
  writeLines(paste0(calibrations$taxon1, ",", calibrations$taxon2, " ", dates),
             "4.Timetree/calibrations.txt")

  status <- system2(iqtree_exec,
                    c("-p", file.path(folder, "genes"), "-te", tree.file,
                      "-o", paste(outgroup, collapse = ","),
                      "--date", "4.Timetree/calibrations.txt", "--date-tip", 0,
                      "--date-ci", replicates, "--date-options", shQuote("-l -1"),
                      "--prefix", "4.Timetree/dated",
                      "-T", threads, "-seed", seed))
  if (status != 0) stop("IQ-TREE failed. Please check the log file in 4.Timetree")

  # The Newick file has branch lengths in substitutions, the Nexus file in time
  nexus <- grep("(", readLines("4.Timetree/dated.timetree.nex"), fixed = TRUE, value = TRUE)[1]
  nexus <- sub("^[^(]*", "", nexus)
  nexus <- gsub("\\)[^][(),:]*\\[[^]{]*CI_height=\\{([^,]*),([^}]*)\\}[^]]*\\]",
                ")\\1_\\2", nexus)
  dated <- read.tree(text = gsub("\\[[^]]*\\]", "", nexus))

  depth <- node.depth.edgelength(dated)
  node.ages <- max(depth) - depth
  limits <- lapply(strsplit(dated$node.label, "_"), function(x) sort(as.numeric(x)))
  ages <- data.frame(node = Ntip(dated) + seq_len(dated$Nnode),
                     age = node.ages[-seq_len(Ntip(dated))],
                     lower = sapply(limits, `[`, 1),
                     upper = sapply(limits, `[`, 2))
  dated$node.label <- NULL

  calibrations$estimated <- mapply(function(x, y) node.ages[getMRCA(dated, c(x, y))],
                                   calibrations$taxon1, calibrations$taxon2)
  write.tree(dated, "4.Timetree/dated.tre")
  write.csv(ages, "4.Timetree/ages.csv", row.names = FALSE)
  write.csv(calibrations, "4.Timetree/calibrations.csv", row.names = FALSE)
  list(tree = dated, ages = ages, calibrations = calibrations)
}
