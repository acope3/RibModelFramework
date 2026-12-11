library(testthat)
library(AnaCoDa)
rm(list = ls(all.names = TRUE))

context("Mixture assignment and synthesis rate categories")

# ======================================================================
# Tests for the update of phi and mixture assignment when there is more than
# one mixture (MCMCAlgorithm::acceptRejectSynthesisRateLevelForAllGenes).
#
# Codon specific parameters and sphi are held fixed. Selection is 0, so codon
# counts say nothing about phi and its posterior is the prior of its category:
# log(phi) ~ Normal(-sphi^2 / 2, sphi).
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

senseCodons <- setdiff(codons(), c("ATG", "TAA", "TAG", "TGA"))
completeGene <- paste0("ATG", paste(senseCodons, collapse = ""))

makeGenome <- function(genes) {
  f <- tempfile(fileext = ".fasta")
  writeLines(paste0(">gene", seq_along(genes), "\n", genes), f)
  initializeGenomeObject(f)
}

# mutation: list with one vector of values per mutation category.
# sphi: one value per synthesis rate category. initializeParameterObject wants
# one per mixture, so unused values are added when there are fewer categories.
# definition: keyword, or matrix of mutation and selection category per mixture.
runMixtures <- function(genome, mutation, definition = "allUnique", sphi = c(1, 1),
                        assignment = rep(1, length(genome)), num.mixtures = 2,
                        model.name = "ROC", samples = 2000, thinning = 5,
                        est.mix = TRUE, est.expression = TRUE, seed = 1) {
  set.seed(seed)
  n <- length(genome)
  custom <- is.matrix(definition)
  sink(tempfile())
  on.exit(sink())
  parameter <- suppressWarnings(initializeParameterObject(
    genome, sphi = c(sphi, rep(5, num.mixtures - length(sphi))), num.mixtures = num.mixtures, gene.assignment = assignment,
    initial.expression.values = rep(1, n), model = model.name,
    mixture.definition = if (custom) "allUnique" else definition,
    mixture.definition.matrix = if (custom) definition else NULL))
  parameter$initMutationCategories(sapply(mutation, writeCsp, csp = mutationCsv),
                                   length(mutation), TRUE)
  parameter$initSelectionCategories(rep(writeCsp(selectionCsv, 0), length(sphi)),
                                    length(sphi), TRUE)
  model <- initializeModelObject(parameter, model.name, with.phi = FALSE)
  mcmc  <- initializeMCMCObject(samples, thinning, adaptive.width = 50,
                                est.expression = est.expression, est.csp = FALSE,
                                est.hyper = FALSE, est.mix = est.mix)
  runMCMC(mcmc, genome, model, 1, 0)
  trace <- parameter$getTraceObject()
  genes <- seq_len(n)
  # The assignment trace counts mixtures from 0.
  list(mix    = sapply(genes, function(g) trace$getMixtureAssignmentTraceForGene(g))[-1, ] + 1,
       phi    = sapply(genes, function(g) trace$getSynthesisRateTraceForGene(g))[-1, ],
       phiIn  = function(m) sapply(genes, function(g)
         trace$getSynthesisRateTraceByMixtureElementForGene(m, g))[-1, ],
       logLik = mcmc$getLogLikelihoodTrace()[-1],
       logPost = mcmc$getLogPosteriorTrace()[-1])
}

burnIn <- function(x) x[-(1:200), ]
sdLogPhi <- function(phi) mean(apply(log(burnIn(phi)), 2, sd))

flatMutation <- mutationCsv$Posterior
flatGenome   <- makeGenome(rep(completeGene, 50))

test_that("phi acceptances are independent between synthesis rate categories", {
  run <- runMixtures(flatGenome, list(flatMutation, flatMutation), thinning = 1,
                     samples = 4000)
  # Early on, acceptance rates fall in both categories while the proposal widths
  # adapt, which is a correlation too. Use the second half only.
  moved <- lapply(1:2, function(m) as.vector(diff(run$phiIn(m)[2001:4000, ]) != 0))
  expect_lt(abs(cor(moved[[1]], moved[[2]])), 0.02)
})

test_that("phi has the right spread when mixtures share a synthesis rate category", {
  run <- runMixtures(flatGenome, list(flatMutation, flatMutation),
                     definition = "selectionShared", sphi = 1)
  expect_equal(sdLogPhi(run$phi), 1, tolerance = 0.1)
})

for (model.name in c("ROC", "FONSE")) {
  test_that(paste(model.name, "uses the sphi of each synthesis rate category"), {
    run <- runMixtures(flatGenome, list(flatMutation, flatMutation),
                       sphi = c(1, 0.3), model.name = model.name)
    expect_equal(sdLogPhi(run$phiIn(1)), 1, tolerance = 0.1)
    expect_equal(sdLogPhi(run$phiIn(2)), 0.3, tolerance = 0.1)
  })
}

# Categories are not numbered like the mixtures: mixture 3 uses category 2.
test_that("phi and sphi of the right category are used with a custom definition", {
  run <- runMixtures(flatGenome, list(flatMutation, flatMutation), num.mixtures = 3,
                     definition = cbind(c(1, 2, 1), c(1, 1, 2)), sphi = c(1, 0.3),
                     assignment = rep(c(1, 3), each = 25), est.mix = FALSE)
  expect_equal(sdLogPhi(run$phi[, 1:25]), 1, tolerance = 0.1)
  expect_equal(sdLogPhi(run$phi[, 26:50]), 0.3, tolerance = 0.1)
})

# Mutation category 2 favours the codons that category 1 avoids, and each gene
# is made of codons typical of one category.
oppositeMutation <- list(rep(3, nrow(mutationCsv)), rep(-3, nrow(mutationCsv)))
codonsOf <- function(which) {
  used <- unlist(lapply(unique(mutationCsv$AA), function(aa) {
    family <- AAToCodon(aa, FALSE)
    if (which == 1) family[length(family)] else family[-length(family)]
  }))
  paste0("ATG", paste(rep(used, length.out = 100), collapse = ""))
}
twoTypes <- makeGenome(rep(c(codonsOf(1), codonsOf(2)), each = 20))

test_that("genes are assigned to the mixture that generated them", {
  run <- runMixtures(twoTypes, oppositeMutation, samples = 200)
  expect_true(all(run$mix[-(1:50), 1:20] == 1))
  expect_true(all(run$mix[-(1:50), 21:40] == 2))
})

# Mixtures 1 and 3 share selection category 1. Only mixture 3 has mutation
# category 2, so the second half of the genes belongs there.
test_that("genes are assigned to the right mixture with a custom definition", {
  run <- runMixtures(twoTypes, oppositeMutation, num.mixtures = 3, samples = 200,
                     definition = cbind(c(1, 1, 2), c(1, 2, 1)))
  expect_true(all(run$mix[-(1:50), 1:20] %in% 1:2))
  expect_true(all(run$mix[-(1:50), 21:40] == 3))
})

test_that("log likelihood trace is that of the current mixture assignments", {
  run <- runMixtures(twoTypes, oppositeMutation, samples = 200)
  fixed <- runMixtures(twoTypes, oppositeMutation, samples = 200, est.mix = FALSE,
                       assignment = rep(1:2, each = 20))
  expect_equal(tail(run$logLik, 1), tail(fixed$logLik, 1), tolerance = 1e-5)
  expect_true(all(is.finite(run$logPost)))
})

test_that("a mixture without genes can gain genes again", {
  run <- runMixtures(makeGenome(rep(completeGene, 10)), list(flatMutation, flatMutation),
                     samples = 5000)
  inTwo <- rowMeans(run$mix == 2)
  expect_true(any(inTwo == 0))
  expect_equal(mean(inTwo), 0.5, tolerance = 0.15)
})
