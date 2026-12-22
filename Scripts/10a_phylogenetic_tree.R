# =============================================================================
# 10a_phylogenetic_tree.R
# Maximum-likelihood ITS2 tree of the fungal OTUs (tree.rds), read by
# 10_hmsc.R for the phylogeny variant (Section 1) and the season-response
# correlogram (Section 6.6b). Run after 4_data_prep.R and before 10_hmsc.R.
#
# Method: DECIPHER alignment -> neighbour-joining start tree -> GTR + Gamma +
# invariant sites, optimised with phangorn (stochastic rearrangement). The tree
# is unrooted; 10_hmsc.R roots it on the Ascomycota stem.
#
# This was Section 4 of 6_diversity_analyses.R until 2026-12-08 (last version
# there: git show aa30910:Scripts/6_diversity_analyses.R). It is a separate
# script because phangorn masks functions script 6 uses, and only script 10
# needs the tree. The alignment, model and search settings are unchanged; only
# the seed, the input/output overrides and the overwrite guard are new.
#
# THE TREE BEHIND THE PUBLISHED RESULTS is the saved tree.rds of 2026-07-03, not
# a re-run of this script. Two things make a rebuild close but not identical:
#   (1) the search is stochastic and the 2026-07-03 run set no seed;
#   (2) it was built on the workspace that preceded the July depth-filter fix
#       (kept as eco_analysis.RData.bak_20260701_partial; 1144 OTUs). The
#       current alldat_full$nopool holds 1143 of those OTUs, with identical
#       sequences; the one missing (OTU695) is not modelled in script 10.
# tree.rds is therefore a pinned input: repro/run_repro.sh records its checksum
# and does not rebuild it. This script stops rather than overwrite a file.
#
# Requires: eco_analysis.RData (alldat_full$nopool, with reference sequences)
# Output:   tree.rds -- that phyloseq object with the ML tree attached
#
# Run: TREE_OUT=/some/dir/tree_rebuild.rds conda run -n r_env Rscript Scripts/10a_phylogenetic_tree.R
#   TREE_IN  -> workspace to read  (default: eco_analysis.RData in the data dir)
#   TREE_OUT -> file to write      (default: tree.rds in the data dir)
# =============================================================================

suppressMessages({
  library(phyloseq)
  library(DECIPHER)
  library(phangorn)
})

DATA_DIR <- "/home/daniel/Ptarmigan/trimmed/mergedPlates"
TREE_IN  <- Sys.getenv("TREE_IN",  file.path(DATA_DIR, "eco_analysis.RData"))
TREE_OUT <- Sys.getenv("TREE_OUT", file.path(DATA_DIR, "tree.rds"))
if (file.exists(TREE_OUT))
  stop(TREE_OUT, " already exists and is not overwritten. ",
       "Set TREE_OUT to another file to build a new tree.")

# Load into its own environment: the workspace also carries helper functions.
ws <- new.env()
load(TREE_IN, envir = ws)
# Full-complexity object (PCR-replicate level): the widest set of OTUs available.
ps <- ws$alldat_full$nopool
cat(sprintf("Input %s: %d OTUs, %d samples\n", TREE_IN, ntaxa(ps), nsamples(ps)))

set.seed(20260703)

# ---- Align sequences --------------------------------------------------------
align <- AlignSeqs(DNAStringSet(refseq(ps)), anchor = NA)

# ---- NJ starting tree, then optimise GTR + Gamma + invariant sites -----------
phang_align <- phyDat(as(align, "matrix"), type = "DNA")
dm     <- dist.ml(phang_align)
treeNJ <- NJ(dm)
fit    <- pml(treeNJ, data = phang_align)
fitGTR <- update(fit, k = 4, inv = 0.2)
fit    <- optim.pml(fitGTR, model = "GTR", optInv = TRUE, optGamma = TRUE,
                    optNni = FALSE, optBf = TRUE, optQ = TRUE, optEdge = TRUE,
                    optRooted = FALSE, rearrangement = "stochastic",
                    control = pml.control(trace = 0))

tree_data <- merge_phyloseq(ps, fit$tree)
saveRDS(tree_data, TREE_OUT)
cat(sprintf("Log-likelihood %.1f; %d tips. Wrote %s\n",
            as.numeric(logLik(fit)), length(fit$tree$tip.label), TREE_OUT))
