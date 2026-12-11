library(testthat)
library(AnaCoDa)
rm(list = ls(all.names = TRUE))

context("Synthesis rate (phi) updates")

# ======================================================================
# Tests for the per-gene update of phi and mixture assignment
# (MCMCAlgorithm::acceptRejectSynthesisRateLevelForAllGenes and
# calculateLogLikelihoodRatioPerGene in ROCModel.cpp / FONSEModel.cpp).
#
# Codon specific parameters and sphi are held fixed throughout, so the
# exact answers are known.
# ======================================================================

dataDir      <- file.path("UnitTestingData", "testMCMCROCFiles")
mutationCsv  <- read.csv(file.path(dataDir, "mutation_1.csv"))
selectionCsv <- read.csv(file.path(dataDir, "selection_1.csv"))

writeCsp <- function(csp, values) {
  csp$Posterior <- values
  f <- tempfile(fileext = ".csv")
  write.csv(csp, f, row.names = FALSE, quote = FALSE)
  f
}

writeGenes <- function(genes) {
  f <- tempfile(fileext = ".fasta")
  writeLines(paste0(">", names(genes), "\n", genes), f)
  f
}

# Run a chain in which only phi (and optionally mixture assignment) is updated.
runPhiOnly <- function(genome, model.name, selection, samples, thinning = 1,
                       num.mixtures = 1, est.mix = FALSE, seed = 1) {
  set.seed(seed)
  n <- length(genome)
  mutationFile  <- writeCsp(mutationCsv, mutationCsv$Posterior)
  selectionFile <- writeCsp(selectionCsv, selection)
  sink(tempfile())
  on.exit(sink())
  # Sparse genomes give harmless warnings from the initial codon regression;
  # its values are overwritten below.
  parameter <- suppressWarnings(initializeParameterObject(
    genome, sphi = rep(1, num.mixtures), num.mixtures = num.mixtures,
    gene.assignment = rep(1, n), initial.expression.values = rep(1, n),
    model = model.name))
  parameter$initMutationCategories(rep(mutationFile, num.mixtures), num.mixtures, TRUE)
  parameter$initSelectionCategories(rep(selectionFile, num.mixtures), num.mixtures, TRUE)
  model <- initializeModelObject(parameter, model.name, with.phi = FALSE)
  mcmc  <- initializeMCMCObject(samples, thinning, adaptive.width = 50,
                                est.expression = TRUE, est.csp = FALSE,
                                est.hyper = FALSE, est.mix = est.mix)
  runMCMC(mcmc, genome, model, 1, 0)
  trace <- parameter$getTraceObject()
  list(phi    = sapply(seq_len(n), function(g) trace$getSynthesisRateTraceForGene(g)),
       mix    = sapply(seq_len(n), function(g) trace$getMixtureAssignmentTraceForGene(g)),
       logLik = mcmc$getLogLikelihoodTrace())
}

# ----------------------------------------------------------------------
# Every amino acid present in a gene contributes to the phi likelihood,
# whichever other amino acids are absent.
# ----------------------------------------------------------------------

# Log likelihood of a gene, summed over the amino acids the models use.
# The weight multiplies phi * selection at each codon position (0-based).
logLikOracle <- function(seq, phi, selection, weight) {
  codons <- substring(seq, seq(1, nchar(seq), 3), seq(3, nchar(seq), 3))
  total  <- 0
  for (aa in unique(mutationCsv$AA)) {
    family <- AAToCodon(aa, FALSE)
    use    <- mutationCsv$AA == aa
    dM     <- c(mutationCsv$Posterior[use], 0)
    dSel   <- c(selection[use], 0)
    stopifnot(identical(family[-length(family)], as.character(mutationCsv$Codon[use])))
    for (p in which(codons %in% family)) {
      logit <- -dM - phi * weight(p - 1) * dSel
      total <- total + logit[match(codons[p], family)] - log(sum(exp(logit)))
    }
  }
  total
}

# All genes start with ATG. Each lacks the amino acid named after "no", which
# is the one found at the group list position of the amino acid after "has".
indexGenes <- c(
  noW_hasZ = "ATGGCAAGCAGCAGTAGCAGC",
  noN_hasP = "ATGGCACCACCCCCGCCACCT",
  noV_hasY = "ATGGCATACTATTACTACTAT",
  noT_hasV = "ATGGCAGTAGTCGTGGTTGTA",
  complete = paste0("ATG", paste(setdiff(codons(), c("ATG", "TAA", "TAG", "TGA")),
                                 collapse = ""))
)

checkLogLik <- function(model.name, selection, weight) {
  for (g in names(indexGenes)) {
    # Parameter initialization needs several genes, so pad with complete ones.
    genes <- c(indexGenes[g], setNames(rep(indexGenes["complete"], 3), paste0("pad", 1:3)))
    run <- runPhiOnly(initializeGenomeObject(writeGenes(genes)), model.name,
                      selection, samples = 5)
    expected <- apply(run$phi[-1, ], 1, function(phi)
      sum(mapply(logLikOracle, genes, phi,
                 MoreArgs = list(selection = selection, weight = weight))))
    expect_equal(run$logLik[-1], expected, tolerance = 1e-5, info = g)
  }
}

test_that("ROC phi likelihood includes every amino acid present in the gene", {
  checkLogLik("ROC", selectionCsv$Posterior, function(position) 1)
})

test_that("FONSE phi likelihood includes every amino acid present in the gene", {
  checkLogLik("FONSE", selectionCsv$Posterior * 1e-3,
              function(position) 4 + 4 * position)
})
