# =============================================================================
# 6_diversity_analyses.R
#
# PART A -- H2 (alpha diversity; preregistered):
#   Hill numbers (q=0,1,2) via coverage-based rarefaction/extrapolation of the
#   pooled seasons (iNEXT3D) and size-standardised per-sample values (also
#   iNEXT3D). Full-sample main effect tested
#   frequentist (mixed model, Season + (1|Year) + (1|indivID)); diet-richness
#   mechanism tested on the plant-matched subset, Bayesian (brms).
#
# PART B -- Phylogenetic diversity & community structure (supplementary; not
#   part of the core H2 preregistration -- kept for completeness/possible
#   later use): ML tree construction, iNEXT3D meanPD, NRI/NTI, beta-NTI, and
#   UniFrac PERMANOVA.
#
# Requires objects from 4_data_prep.R (eco_analysis.RData):
#   alldat, alldat.rfy, alldat_full  (each: list nopool/pool/pspool)
# Requires: /home/daniel/Ptarmigan/plant_ITS/phyloseq_plant_ITS.rds
#   (plant ITS2 phyloseq, samples keyed by Sample_ID_field / RL_#### -- see
#   4_data_prep.R for the join key: the raw RL_#### string,
#   no suffix stripping)
#
# nopool is the primary strategy throughout (matches scripts 4/5/7).
#
# Reference: 6_diversity_analyses.R @ 65fbffa (Root_fungi_DADA2) -- an Andean
# root study with a forest/subparamo/paramo habitat gradient across 3 sites.
# This study has no habitat/site gradient; the design is Season (winter/
# summer) x Year (2022-2024) x indivID (repeated individuals) -- see H1/H2 in
# project notes. Reference `habitat`/`site` groupings are mapped onto
# Season/Year in Part B below, same mapping used in scripts 5 and 8.
# =============================================================================

library(phyloseq)
library(DECIPHER)
library(phangorn)
library(iNEXT.3D)
library(lme4)
library(lmerTest)
library(picante)
library(vegan)
library(ape)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(writexl)

setwd("/home/daniel/Ptarmigan/trimmed/mergedPlates/")
load("eco_analysis.RData")

# Absolute output dirs (independent of the data working dir above), matching
# the convention set in 5_community_composition.R. S6_OUT_ROOT / S6_SUPP_DIR
# override them (same pattern as 10_hmsc.R's HMSC_OUT_ROOT / HMSC_SUPP_DIR) so
# the script can run from a git worktree without writing into the shared
# models/, plots/ or main Supplementary/. Defaults are the canonical paths.
OUT_ROOT <- Sys.getenv("S6_OUT_ROOT", "/home/daniel/Ptarmigan")
SUPP_DIR <- Sys.getenv("S6_SUPP_DIR", "/home/daniel/Ptarmigan/Scripts_server/Supplementary")
out_dir  <- file.path(OUT_ROOT, "models")
plot_dir <- file.path(OUT_ROOT, "plots")
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Plotting strategy: always write PNG via an explicit png() device -------
# Remote/headless server -- see 5_community_composition.R for the full
# rationale (standing null device + explicit png()/dev.off(), never bare
# ggsave() or an interactive graphics window).
grDevices::pdf(NULL)
save_png <- function(plot_obj, filename, width, height, dpi = 800, units = "in") {
  png(file.path(plot_dir, filename), width = width, height = height, units = units, res = dpi)
  print(plot_obj)
  dev.off()
}

# ---- Shared helper: phyloseq otu_table -> samples x taxa matrix -------------
otu_mat_of <- function(ps) {
  m <- as(otu_table(ps), "matrix")
  if (taxa_are_rows(ps)) m <- t(m)
  m
}

# ---- Shared helper: indivID with unidentified samples as unique singletons --
# indivID is NA for samples lacking a confirmed microsatellite match; giving
# each a unique placeholder makes it an unshared singleton random intercept
# instead of silently pooling unrelated unidentified individuals together.
# Same convention as indivID_glm in 7_gllvm.R -- reused here for consistency.
add_indivID_glm <- function(md) {
  md$indivID_glm <- ifelse(is.na(md$indivID) | md$indivID == "",
                            paste0("unk_", md$sample), md$indivID)
  md$indivID_glm <- droplevels(factor(md$indivID_glm))
  md
}

# ---- Shared helper: size-standardised Hill numbers via iNEXT.3D -------------
# Replaces the previous `rarefy_even_depth() %>% hillR::hill_taxa()` pattern
# used in Sections 2 and 3. Both compute the SAME estimand -- the Hill number
# of a sample of `level` reads drawn without replacement -- but they differ in
# how they get there:
#   hillR on a rarefied object = ONE random draw from that distribution, so the
#     answer moves with the rarefaction seed. Verified against 200 independent
#     draws: the committed draw sat a median 0.68-0.82 draw-SD from the
#     expectation (up to 3.3 SD; up to 12.7 OTUs at q0).
#   estimate3D(base="size") = the ANALYTIC EXPECTATION, computed from the full
#     raw counts. Same check put it 0.05-0.07 draw-SD from the expectation.
# So this is the same quantity estimated ~10x more precisely, deterministically,
# and without discarding ~97% of the reads. Input must be RAW counts.
#
# `level` defaults to the minimum library size, i.e. exactly the depth the old
# rarefaction used, so the two are directly comparable.
#
# GOTCHA: iNEXT.3D refuses any assemblage with fewer than 5 observed species
# ("the number of observed species should be at least five"). A handful of
# low-richness rows here trip that. Rather than drop them (which would silently
# change n), those are computed from the exact closed-form rarefaction
# expectations of Chao et al. 2014 (Ecol Monogr 84:45-67) -- Hurlbert's formula
# for q0, the expected plug-in Shannon entropy for q1, and the exact expected
# inverse Simpson for q2. Verified against estimate3D on rows where both run:
# max absolute difference 8.5e-10, i.e. the identical estimand.
hill_rarefy_exact <- function(x, m) {
  x <- x[x > 0]; n <- sum(x)
  stopifnot(m <= n)
  if (m == n) { p <- x/n
    return(c(q0 = length(x), q1 = exp(-sum(p*log(p))), q2 = 1/sum(p^2))) }
  q0 <- sum(1 - exp(lchoose(n - x, m) - lchoose(n, m)))
  lcnm <- lchoose(n, m); H <- 0
  for (xi in x) {                       # X_i ~ Hypergeometric(n, x_i, m)
    k  <- seq.int(max(1L, m - (n - xi)), min(xi, m))
    kk <- k/m
    H  <- H + sum(exp(lchoose(xi, k) + lchoose(n - xi, m - k) - lcnm) * (-kk*log(kk)))
  }
  q2 <- 1/(1/m + (1 - 1/m) * sum(x*(x-1))/(n*(n-1)))
  c(q0 = q0, q1 = exp(H), q2 = q2)
}

hill_inext_size <- function(ps, level = NULL, label = "") {
  m <- otu_mat_of(ps)                                   # rows = assemblages
  if (is.null(level)) level <- min(rowSums(m))
  stopifnot(level >= 1, all(rowSums(m) >= level))
  S   <- rowSums(m > 0)
  big <- rownames(m)[S >= 5]; small <- rownames(m)[S < 5]

  out <- data.frame(row = rownames(m), q0 = NA_real_, q1 = NA_real_, q2 = NA_real_,
                    stringsAsFactors = FALSE)
  if (length(big)) {
    d <- as.data.frame(t(m[big, , drop = FALSE]))
    d <- d[rowSums(d) > 0, , drop = FALSE]
    e <- iNEXT.3D::estimate3D(d, diversity = "TD", q = c(0,1,2), datatype = "abundance",
                              base = "size", level = level, nboot = 0)
    w <- reshape(e[, c("Assemblage","Order.q","qTD")], idvar = "Assemblage",
                 timevar = "Order.q", direction = "wide")
    names(w) <- c("row","q0","q1","q2")
    i <- match(w$row, out$row); out[i, c("q0","q1","q2")] <- w[, c("q0","q1","q2")]
  }
  for (r in small)
    out[match(r, out$row), c("q0","q1","q2")] <- as.list(hill_rarefy_exact(m[r, ], level))

  stopifnot(!anyNA(out[, c("q0","q1","q2")]), identical(out$row, rownames(m)))
  cat(sprintf("%sSize-standardised Hill numbers at m = %d reads: %d assemblages (%d via estimate3D, %d via exact formula, S.obs < 5)\n",
              if (nzchar(label)) paste0(label, ": ") else "", level, nrow(out), length(big), length(small)))
  out
}


# #############################################################################
# PART A -- H2: ALPHA DIVERSITY (preregistered)
# #############################################################################

# =============================================================================
# SECTION 1 -- iNEXT3D: COVERAGE-BASED TAXONOMIC HILL DIVERSITY (q = 0, 1, 2)
# Standardised diversity comparison between timeblocks (winter vs summer).
# The PRIMARY pooled result is the depth-controlled block at the end of this
# section (H2_iNEXT3D_TD_coverage_rarefied.csv, appendix Table S8); the raw-count
# asymptotic/coverage outputs just below are secondary (Table S8b).
# =============================================================================

ps <- alldat$nopool

stopifnot(inherits(ps, "phyloseq"))
sd  <- as.data.frame(sample_data(ps))
OTU <- as(otu_table(ps), "matrix");  if (!taxa_are_rows(ps)) OTU <- t(OTU)

# Build incidence matrices (species x sampling-units) per Season
inc_by_season_TD <- lapply(split(rownames(sd), sd$Season), function(samps){
  M <- OTU[, colnames(OTU) %in% samps, drop=FALSE]
  M[M > 0] <- 1L;  storage.mode(M) <- "numeric";  M
})

set.seed(1)
out_TD <- iNEXT3D(data=inc_by_season_TD, diversity="TD", q=c(0,1,2),
                  datatype="incidence_raw", nboot=500)

# Relabel Seasons for plotting
labs_map  <- c(winter="Winter", summer="Summer")
lvl_order <- c("Winter","Summer")
# Season colours match the main-text grammar (orange = summer, blue = winter);
# ggiNEXT3D's default palette would otherwise colour winter orange.
season_cols <- c(Winter = "#0072B2", Summer = "#D55E00")

.relabel <- function(df){
  if (!("Assemblage" %in% names(df))) return(df)
  df$Assemblage <- factor(labs_map[df$Assemblage], levels=lvl_order)
  df
}
out_TD$TDInfo   <- .relabel(as.data.frame(out_TD$TDInfo))
out_TD$TDAsyEst <- .relabel(as.data.frame(out_TD$TDAsyEst))
if (!is.null(out_TD$TDiNextEst))
  out_TD$TDiNextEst <- lapply(out_TD$TDiNextEst, function(d) .relabel(as.data.frame(d)))

write.csv(as.data.frame(out_TD$TDAsyEst), file.path(out_dir, "H2_iNEXT3D_TD_asymptotic.csv"),
          row.names=FALSE)

p_TD_1 <- ggiNEXT3D(out_TD, type=1, facet.var="Order.q") +
  scale_colour_manual(values=season_cols) + scale_fill_manual(values=season_cols) +
  labs(x="Sampling units (droppings)") +
  theme_minimal(base_size=14) +
  theme(plot.title=element_blank(), legend.title=element_blank())

p_TD_3 <- ggiNEXT3D(out_TD, type=3, facet.var="Order.q") +
  labs(x="Sampling units") +
  theme_minimal(base_size=14) +
  theme(plot.title=element_blank(), legend.title=element_blank())

save_png(p_TD_1, "H2_iNEXT_TD_by_Season.png", width=10, height=6, dpi=800)   # appendix Section 5.1 (raw-count curves)
save_png(p_TD_3, "H2_iNEXT_TD_by_Season_coverage.png", width=10, height=6, dpi=800)

# ---- Coverage-standardised comparison at shared minimum coverage -----------
# "standardised diversity comparison between timeblocks" (prereg wording):
# rarefy/extrapolate both Seasons to the coverage level of the least-sampled
# Season (Cmin) so TD estimates are compared at equal sample completeness,
# not equal sample size.
Cmin <- min(as.data.frame(out_TD$TDInfo)[["SC(T)"]])
est_TD <- estimate3D(inc_by_season_TD, diversity="TD", q=c(0,1,2),
                     datatype="incidence_raw", base="coverage",
                     level=Cmin, nboot=500)
write.csv(est_TD, file.path(out_dir, "H2_iNEXT3D_TD_coverage_standardised.csv"),
          row.names=FALSE)
cat(sprintf("\nCoverage-standardised TD at shared coverage Cmin=%.4f:\n", Cmin))
print(est_TD)

# Single source for appendix Sections 5.1-5.2 (the sec5-build chunk used to
# carry a verbatim copy; it now reads the tables staged at the end of Section 2).
# ---- Table S8 (primary) -- the same comparison with sequencing depth held equal
# The incidence matrices above record whether an OTU was DETECTED in a dropping,
# and detection rises with read depth. Summer libraries are ~2.6x deeper than
# winter ones (median 551k vs 210k reads), so on raw counts the pooled summer
# advantage is partly a depth effect. Here every sample is first rarefied to the
# canonical minimum depth (12,615 reads) and the coverage-standardised comparison
# is repeated over NDRAW independent draws, all at ONE common coverage level (the
# lowest sample coverage reached by either Season in any draw, rounded down), so
# the draws are comparable. Reported: the median over draws of the estimate and
# of its bootstrap 95% CI. Asymptotic estimates (above, now secondary) are not
# used for inference: they extrapolate to ~2x the observed richness.
# Placed AFTER the raw-count block so the seeded outputs above are unchanged;
# each draw has its own seed.
NDRAW <- 50
X_sxo <- t(OTU)                                     # samples x OTUs, raw counts
rar_depth_pool <- min(rowSums(X_sxo))
inc_of <- function(M) lapply(split(rownames(sd), sd$Season), function(samps) {
  I <- t((M[samps, , drop = FALSE] > 0) * 1)        # OTUs x sampling units
  storage.mode(I) <- "numeric"; I[rowSums(I) > 0, , drop = FALSE]
})
rar_draws <- lapply(seq_len(NDRAW), function(k) {
  set.seed(20260929 + k); inc_of(vegan::rrarefy(X_sxo, rar_depth_pool))
})
sc_draw  <- vapply(rar_draws, function(L)
  min(DataInfo3D(L, diversity = "TD", datatype = "incidence_raw")[["SC(T)"]]), numeric(1))
C_common <- floor(100 * min(sc_draw)) / 100
est_rar <- do.call(rbind, lapply(seq_len(NDRAW), function(k) {
  set.seed(20260929 + k)
  e <- estimate3D(rar_draws[[k]], diversity = "TD", q = c(0, 1, 2),
                  datatype = "incidence_raw", base = "coverage",
                  level = C_common, nboot = 100)
  e$draw <- k; e
}))
write.csv(est_rar, file.path(out_dir, "H2_iNEXT3D_TD_coverage_rarefied_draws.csv"),
          row.names = FALSE)

# Per-bootstrap replicates of the same 50 x 100 estimates (main-text Figure 5A).
# estimate3D() returns only each draw's bootstrap s.e., so this block REPLAYS its
# bootstrap: same seed per draw, same data conversion and the same calls as
# iNEXT.3D 1.0.12's invChat() (incidence_freq branch), keeping every replicate.
# The guard below proves the replay is exact: each draw's replicate SD must equal
# the s.e. estimate3D reported. The summer/winter ratio is then formed within each
# draw x bootstrap (replicate b of summer with replicate b of winter).
# .Random.seed is saved and restored, so nothing seeded after this block moves.
boot_TD <- function(L, seed, C, q = c(0, 1, 2), nboot = 100) {
  set.seed(seed)
  dat <- iNEXT.3D:::check.datatype(L, "incidence_raw", nT = NULL, to.datalist = TRUE)[[2]]
  do.call(rbind, lapply(names(dat), function(a) {
    x_ <- dat[[a]]
    est <- iNEXT.3D:::invChat.Sam(x_, q, C)
    Prob.hat <- iNEXT.3D:::EstiBootComm.Sam(x_)
    M <- t(sapply(Prob.hat, function(p) rbinom(nboot, x_[1], p)))
    M <- matrix(c(rbind(x_[1], M)), ncol = nboot)
    drop <- which(colSums(M) == x_[1]); if (length(drop)) M <- M[, -drop, drop = FALSE]
    bt <- matrix(apply(M, 2, function(b) iNEXT.3D:::invChat.Sam(b, q, C)$qTD), nrow = length(q))
    data.frame(Assemblage = a, Order.q = rep(q, ncol(bt)), boot = rep(seq_len(ncol(bt)), each = length(q)),
               qTD_boot = as.vector(bt), qTD = rep(est$qTD, ncol(bt)))
  }))
}
rng_saved <- .Random.seed
boot_rar <- do.call(rbind, lapply(seq_len(NDRAW), function(k) {
  b <- boot_TD(rar_draws[[k]], 20260929 + k, C_common); b$draw <- k; b
}))
.Random.seed <- rng_saved
chk <- merge(aggregate(qTD_boot ~ Assemblage + Order.q + draw, boot_rar, stats::sd),
             est_rar[, c("Assemblage", "Order.q", "draw", "qTD", "s.e.")])
chk_pt <- merge(unique(boot_rar[, c("Assemblage", "Order.q", "draw", "qTD")]),
                est_rar[, c("Assemblage", "Order.q", "draw", "qTD")], by = c("Assemblage", "Order.q", "draw"))
stopifnot(nrow(chk) == nrow(est_rar), max(abs(chk$qTD_boot - chk$s.e.)) < 1e-8,
          max(abs(chk_pt$qTD.x - chk_pt$qTD.y)) < 1e-8)
boot_w <- reshape(boot_rar[, c("Assemblage", "Order.q", "draw", "boot", "qTD_boot")],
                  idvar = c("Order.q", "draw", "boot"), timevar = "Assemblage", direction = "wide")
boot_w <- boot_w[complete.cases(boot_w), ]           # pair replicate b with replicate b
names(boot_w) <- sub("^qTD_boot\\.", "qTD_", names(boot_w))
boot_w$ratio_summer_winter <- boot_w$qTD_summer / boot_w$qTD_winter
boot_w <- boot_w[order(boot_w$Order.q, boot_w$draw, boot_w$boot),
                 c("Order.q", "draw", "boot", "qTD_winter", "qTD_summer", "ratio_summer_winter")]
write.csv(boot_w, file.path(out_dir, "H2_iNEXT3D_TD_coverage_rarefied_boot.csv"), row.names = FALSE)
print(t(sapply(split(boot_w$ratio_summer_winter, boot_w$Order.q), quantile,
               probs = c(0.025, 0.5, 0.975))))
s8 <- aggregate(cbind(qTD, qTD.LCL, qTD.UCL) ~ Assemblage + Order.q, est_rar, median)
s8$SC <- C_common; s8$depth <- rar_depth_pool; s8$n_draws <- NDRAW
s8$Season <- factor(labs_map[s8$Assemblage], levels = lvl_order)
wide <- reshape(est_rar[, c("Assemblage", "Order.q", "qTD", "draw")],
                idvar = c("Order.q", "draw"), timevar = "Assemblage", direction = "wide")
rq <- tapply(wide$qTD.summer / wide$qTD.winter, wide$Order.q,
             quantile, probs = c(0.025, 0.5, 0.975))
s8$ratio_summer_winter_median <- NA_real_
s8$ratio_draw_2.5 <- NA_real_; s8$ratio_draw_97.5 <- NA_real_
for (q in names(rq)) {
  i <- s8$Order.q == as.numeric(q)
  s8[i, c("ratio_draw_2.5", "ratio_summer_winter_median", "ratio_draw_97.5")] <-
    matrix(rq[[q]], nrow = sum(i), ncol = 3, byrow = TRUE)
}
# Share of draws in which the two Seasons' 95% CIs are separated, per order q.
sep <- reshape(est_rar[, c("Assemblage", "Order.q", "qTD.LCL", "qTD.UCL", "draw")],
               idvar = c("Order.q", "draw"), timevar = "Assemblage", direction = "wide")
sep_share <- tapply(sep$qTD.LCL.summer > sep$qTD.UCL.winter, sep$Order.q, mean)
s8$share_draws_CI_separated <- as.numeric(sep_share[as.character(s8$Order.q)])
s8 <- s8[order(s8$Order.q, s8$Season), c("Season", "Order.q", "SC", "depth", "n_draws",
         "qTD", "qTD.LCL", "qTD.UCL", "ratio_summer_winter_median", "ratio_draw_2.5",
         "ratio_draw_97.5", "share_draws_CI_separated")]
write.csv(s8, file.path(out_dir, "H2_iNEXT3D_TD_coverage_rarefied.csv"), row.names = FALSE)

# Figure S7 companion: rarefaction/extrapolation curves on the ONE draw whose q0
# summer/winter ratio sits closest to the median over draws, so the curves shown
# are representative of the depth-controlled estimates in Table S8.
r0 <- wide[wide$Order.q == 0, ]
k_rep <- r0$draw[which.min(abs(r0$qTD.summer / r0$qTD.winter - rq[["0"]][2]))]
set.seed(20260929 + k_rep)
out_rep <- iNEXT3D(data = rar_draws[[k_rep]], diversity = "TD", q = c(0, 1, 2),
                   datatype = "incidence_raw", nboot = 200)
if (!is.null(out_rep$TDiNextEst))
  out_rep$TDiNextEst <- lapply(out_rep$TDiNextEst, function(d) .relabel(as.data.frame(d)))
p_TD_rar <- ggiNEXT3D(out_rep, type = 1, facet.var = "Order.q") +
  scale_colour_manual(values = season_cols) + scale_fill_manual(values = season_cols) +
  labs(x = "Sampling units (droppings)") + theme_minimal(base_size = 14) +
  theme(plot.title = element_blank(), legend.title = element_blank())
save_png(p_TD_rar, "H2_iNEXT_TD_by_Season_rarefied.png", width = 10, height = 6, dpi = 800)
print(s8)

# =============================================================================
# SUPERSEDED AS THE H2 TEST (2026-09-29; appendix Table S9c): the Season test
# is now the per-sample gamma GLM written as H2_season_effect_per_sample.csv
# in Section 3 below, fitted on the same unit the appendix plots. This
# replicate-level model is kept for reference only.
# SECTION 2 -- PER-PCR-REPLICATE HILL DIVERSITY (iNEXT3D, size-standardised)
# + FREQUENTIST MIXED
# MODEL, WITH PCR REPLICATE AS AN EXPLICIT RANDOM EFFECT
# H2 full-sample main effect: diversity ~ Season + (1|Year) + (1|indivID) +
# (1|PCR replicate)
#
# Uses alldat_full[[1]] (== alldat_full$nopool) -- one row per PCR replicate
# (114 rows = 57 dung samples x 2 replicates), NOT the PCR-collapsed
# alldat/alldat.rfy. The two technical replicates of a dung sample are kept
# as separate rows and their pseudoreplication is handled explicitly via a
# (1|pcr_replicate_id) random intercept (pcr_replicate_id groups the 2 reps
# of the same sample via the native `sample` column) -- same convention as
# 7_gllvm.R's row.eff=~(1|indivID_glm)+(1|pcr_replicate_id), just applied to
# a Hill-diversity outcome instead of a GLLVM count model.
#
# "timeblock" in the preregistration = the clean 2-level winter/summer
# `Season` factor (see 7_gllvm.R for the same Season-vs-TimeBlock note --
# `TimeBlock` is a finer Season x Year-block code, S_1/S_2/S_3/W_1/W_2/W_3,
# not the H2 fixed effect).
# =============================================================================

# ---- Depth filter + rarefaction at the PCR-replicate level ------------------
# alldat_full is deliberately NOT depth-filtered/rarefied at the object level
# (4_data_prep.R uses a pass-through threshold, min_depth_full=1, since it's
# built for GLLVM/HMSC-style read-count-offset models). Individual PCR
# replicates range from 4 to ~637,000 reads (verified on current data) --
# Hill numbers need comparable sampling effort across rows, so computing them
# with no floor at all would make a 4-read reaction meaningless and
# would crush the shared rarefaction depth for every other row. We apply the
# same canonical min_depth (10,000 reads) already used for `alldat`, just at
# the replicate level here (stricter than the sample-level bar since it's
# applied before the 2 replicates are combined) -- change PCR_MIN_DEPTH below
# for a looser/tighter bar; ~16/114 replicates currently fall below 10,000.
PCR_MIN_DEPTH <- 10000

ps_pcr <- prune_samples(sample_sums(alldat_full[[1]]) >= PCR_MIN_DEPTH, alldat_full[[1]])
ps_pcr <- prune_taxa(taxa_sums(ps_pcr) > 0, ps_pcr)
cat(sprintf("\nPCR replicates retained at >= %d reads: %d of %d\n",
            PCR_MIN_DEPTH, nsamples(ps_pcr), nsamples(alldat_full[[1]])))

# Size-standardised at the minimum retained library size -- the same depth the
# previous rarefy_even_depth() call used, but as the analytic expectation via
# iNEXT.3D rather than one random draw (see hill_inext_size() above).
rar_depth_pcr <- min(sample_sums(ps_pcr))

m_pcr  <- otu_mat_of(ps_pcr)
md_pcr <- as.data.frame(sample_data(ps_pcr))
stopifnot(identical(rownames(m_pcr), rownames(md_pcr)))
hill_pcr_raw <- hill_inext_size(ps_pcr, level=rar_depth_pcr, label="Per-PCR-replicate")
stopifnot(identical(hill_pcr_raw$row, rownames(m_pcr)))

md_pcr$Season <- factor(md_pcr$Season, levels=c("winter","summer"))
md_pcr$Year   <- factor(md_pcr$Year)
md_pcr <- add_indivID_glm(md_pcr)
# PCR-replicate random effect: groups the (up to) 2 technical replicates of
# the same dung sample via the native `sample` column.
md_pcr$pcr_replicate_id <- droplevels(factor(md_pcr$sample))

hill_pcr <- data.frame(
  pcr_row     = rownames(m_pcr),
  q0          = hill_pcr_raw$q0,
  q1          = hill_pcr_raw$q1,
  q2          = hill_pcr_raw$q2,
  Season      = md_pcr$Season,
  Year        = md_pcr$Year,
  indivID_glm = md_pcr$indivID_glm,
  pcr_replicate_id = md_pcr$pcr_replicate_id,
  stringsAsFactors = FALSE
)
write.csv(hill_pcr, file.path(out_dir, "H2_hill_per_pcr_replicate.csv"), row.names=FALSE)
cat(sprintf("\nPer-PCR-replicate Hill diversity size-standardised to %d reads (%d rows, %d distinct samples)\n",
            rar_depth_pcr, nrow(hill_pcr), nlevels(hill_pcr$pcr_replicate_id)))

hl_pcr <- hill_pcr %>% pivot_longer(c(q0,q1,q2), names_to="q", values_to="value")
p_hill_box <- ggplot(hl_pcr, aes(Season, value)) +
  geom_boxplot(outlier.shape=NA, fill="grey92") +
  geom_jitter(aes(colour=Year), width=0.15, size=1.6, alpha=0.7) +
  facet_wrap(~q, scales="free_y",
             labeller=as_labeller(c(q0="q0 richness", q1="q1 Shannon", q2="q2 Simpson"))) +
  labs(title=sprintf("Per-PCR-replicate Hill diversity (iNEXT3D, size-standardised to %d reads)", rar_depth_pcr),
       y="Hill number", x=NULL) +
  theme_bw(base_size=12)
save_png(p_hill_box, "H2_hill_boxplot_Season_pcr.png", width=10, height=4.5, dpi=800)

# ---- Frequentist mixed model, one per Hill order q = 0, 1, 2 ---------------
# Fallback ladder if the full random-effects structure is singular: drop
# (1|indivID_glm) first (most likely culprit -- many NA-individual singleton
# placeholders), then (1|Year), then plain lm(). (1|pcr_replicate_id) is kept
# as long as possible since it's the effect this section was changed to add.
# Reports whichever model actually converged, flagged in `re_structure`.
fit_h2_lmm <- function(dat, qcol) {
  f_full <- as.formula(sprintf("%s ~ Season + (1|Year) + (1|indivID_glm) + (1|pcr_replicate_id)", qcol))
  fit <- tryCatch(lmerTest::lmer(f_full, data=dat), error=function(e) NULL)
  re_structure <- "Season + (1|Year) + (1|indivID_glm) + (1|pcr_replicate_id)"

  if (is.null(fit) || isSingular(fit)) {
    f2 <- as.formula(sprintf("%s ~ Season + (1|Year) + (1|pcr_replicate_id)", qcol))
    fit <- tryCatch(lmerTest::lmer(f2, data=dat), error=function(e) NULL)
    re_structure <- "Season + (1|Year) + (1|pcr_replicate_id)"
  }
  if (is.null(fit) || isSingular(fit)) {
    f3 <- as.formula(sprintf("%s ~ Season + (1|pcr_replicate_id)", qcol))
    fit <- tryCatch(lmerTest::lmer(f3, data=dat), error=function(e) NULL)
    re_structure <- "Season + (1|pcr_replicate_id)"
  }
  if (is.null(fit) || isSingular(fit)) {
    fit <- lm(as.formula(sprintf("%s ~ Season", qcol)), data=dat)
    re_structure <- "Season (lm, no random effects)"
  }

  co  <- summary(fit)$coefficients
  est <- co["Seasonsummer","Estimate"]
  se  <- co["Seasonsummer","Std. Error"]
  pv  <- if ("Pr(>|t|)" %in% colnames(co)) co["Seasonsummer","Pr(>|t|)"] else co["Seasonsummer","Pr(>|z|)"]

  list(
    summary = data.frame(
      metric = qcol, re_structure = re_structure,
      summer_minus_winter = round(est,3),
      lwr = round(est-1.96*se,3), upr = round(est+1.96*se,3),
      p = round(pv,4)
    ),
    fit = fit
  )
}

h2_lmm_fits <- lapply(c("q0","q1","q2"), function(q) fit_h2_lmm(hill_pcr, q))
names(h2_lmm_fits) <- c("q0","q1","q2")
h2_lmm_tab <- dplyr::bind_rows(lapply(h2_lmm_fits, `[[`, "summary"))

write.csv(h2_lmm_tab, file.path(out_dir, "H2_lmm_season_effect.csv"), row.names=FALSE)
cat("\nH2 full-sample frequentist mixed model (Season effect, summer vs winter ref):\n")
print(h2_lmm_tab)
cat("\nq1 (Shannon) model detail:\n")
print(summary(h2_lmm_fits$q1$fit))

# =============================================================================
# SECTION 3 -- H2 MECHANISM: BAYESIAN DIET-RICHNESS MODEL (matched subset)
# Fungal Hill diversity ~ plant (diet) richness + Season + Year (Year fixed;
# see the note at the model call for why the preregistered REs were dropped).
# H2-mechanism supported if P(slope_diet_richness > 0) > 0.95.
#
# Self-contained from here: plant ITS2 diet data is one row per biological
# dung sample (not per PCR replicate), so this section needs the PCR-
# collapsed fungal object -- it builds its own `ps_rar_sample`/`hill_sample`
# from alldat$nopool rather than reusing Section 2's now PCR-replicate-
# level `ps_pcr`/`hill_pcr`.
# =============================================================================

# Size-standardised Hill numbers need the RAW PCR-collapsed counts (alldat), not
# the pre-rarefied alldat.rfy: iNEXT.3D does the standardisation itself and uses
# the full read depth to do it. The target depth is min(sample_sums(alldat)) --
# identical to the depth alldat.rfy was rarefied to, so the two are directly
# comparable and the object choice changes the estimand not at all.
ps_rar_sample <- alldat$nopool
m_rar_sample  <- otu_mat_of(ps_rar_sample)
md_rar_sample <- as.data.frame(sample_data(ps_rar_sample))
stopifnot(identical(rownames(m_rar_sample), rownames(md_rar_sample)))
samp_depth <- min(rowSums(m_rar_sample))
hill_sample_raw <- hill_inext_size(ps_rar_sample, level=samp_depth, label="Per-sample")
stopifnot(identical(hill_sample_raw$row, rownames(m_rar_sample)))

md_rar_sample$Season <- factor(md_rar_sample$Season, levels=c("winter","summer"))
md_rar_sample$Year   <- factor(md_rar_sample$Year)
md_rar_sample <- add_indivID_glm(md_rar_sample)

hill_sample <- data.frame(
  sample  = rownames(m_rar_sample),
  q0      = hill_sample_raw$q0,
  q1      = hill_sample_raw$q1,
  q2      = hill_sample_raw$q2,
  Season  = md_rar_sample$Season,
  Year    = md_rar_sample$Year,
  indivID_glm = md_rar_sample$indivID_glm,
  stringsAsFactors = FALSE
)
write.csv(hill_sample, file.path(out_dir, "H2_hill_per_sample.csv"), row.names=FALSE)

# Figure S8 (appendix Section 5.2) -- moved here from the sec5-build chunk.
hl_sample <- hill_sample %>% pivot_longer(c(q0, q1, q2), names_to = "q", values_to = "value")
p_hill_sample_box <- ggplot(hl_sample, aes(Season, value)) +
  geom_boxplot(outlier.shape = NA, fill = "grey92") +
  geom_jitter(aes(colour = Year), width = 0.15, size = 1.6, alpha = 0.7) +
  facet_wrap(~q, scales = "free_y",
             labeller = as_labeller(c(q0 = "q0 richness", q1 = "q1 Shannon",
                                      q2 = "q2 Simpson"))) +
  labs(title = sprintf("Per-sample Hill diversity (PCR-collapsed, iNEXT3D size-standardised to %d reads)",
                       samp_depth), y = "Hill number", x = NULL) +
  theme_bw(base_size = 12)
save_png(p_hill_sample_box, "H2_hill_boxplot_Season.png", width = 10, height = 4.5)
cat(sprintf("\nPer-sample (PCR-collapsed) Hill diversity size-standardised to %d reads (%d samples)\n",
            samp_depth, nrow(hill_sample)))

# Single source for appendix Sections 5.1-5.2 (the sec5-build chunk used to
# carry a verbatim copy; it now reads the tables staged at the end of Section 2).
# ===========================================================================
# Table S9 (primary) + S9b -- Season effect on PER-SAMPLE Hill numbers
# ===========================================================================
# The test is fitted on the same unit Figure S8 / Figure S8b(B) plot: one value per
# dung sample (n = 52), size-standardised above. Year is a FIXED effect (three
# levels is too few to estimate a variance -- the replicate-level fits above went
# singular on it). Individual bird is not modelled: only 3 birds were sampled
# more than once. Primary family: gamma with a log link (Hill numbers are
# positive and right-skewed; exp(coef) is a summer/winter ratio). Season x Year is
# tested by F-test and dAICc against the additive model. Table S9b repeats the
# Season test under other families, as the Paramo revision did, because the q0
# result is the one sensitive to that choice.
aicc <- function(m) { k <- length(coef(m)) + 1L; n <- nobs(m)
  AIC(m) + 2 * k * (k + 1) / (n - k - 1) }
hs <- hill_sample; hs$Season <- factor(hs$Season, levels = c("winter", "summer"))
s9 <- do.call(rbind, lapply(c("q0", "q1", "q2"), function(q) {
  f_add <- as.formula(paste(q, "~ Season + Year"))
  f_int <- as.formula(paste(q, "~ Season * Year"))
  g_add <- glm(f_add, family = Gamma(link = "log"), data = hs)
  g_int <- glm(f_int, family = Gamma(link = "log"), data = hs)
  dr  <- drop1(g_add, test = "F")
  ci  <- exp(confint.default(g_add)["Seasonsummer", ])
  data.frame(metric = q, n = nobs(g_add),
             mean_winter = mean(hs[[q]][hs$Season == "winter"]),
             mean_summer = mean(hs[[q]][hs$Season == "summer"]),
             ratio_summer_winter = exp(coef(g_add)[["Seasonsummer"]]),
             ratio_lwr = ci[[1]], ratio_upr = ci[[2]],
             F_season = dr["Season", "F value"], p_season = dr["Season", "Pr(>F)"],
             p_year = dr["Year", "Pr(>F)"],
             p_season_x_year = anova(g_add, g_int, test = "F")[2, "Pr(>F)"],
             dAICc_interaction = aicc(g_int) - aicc(g_add),
             stringsAsFactors = FALSE)
}))
write.csv(s9, file.path(out_dir, "H2_season_effect_per_sample.csv"), row.names = FALSE)

s9b <- do.call(rbind, lapply(c("q0", "q1", "q2"), function(q) {
  f  <- as.formula(paste(q, "~ Season + Year"))
  fl <- as.formula(paste("log(", q, ") ~ Season + Year"))
  g  <- glm(f, family = Gamma(link = "log"), data = hs)
  la <- lm(f, data = hs); ll <- lm(fl, data = hs)
  data.frame(metric = q,
             p_gaussian  = drop1(la, test = "F")["Season", "Pr(>F)"],
             p_lognormal = drop1(ll, test = "F")["Season", "Pr(>F)"],
             p_gamma     = drop1(g,  test = "F")["Season", "Pr(>F)"],
             p_wilcoxon  = wilcox.test(as.formula(paste(q, "~ Season")), data = hs)$p.value,
             # AIC on the response scale; the log-normal gets the Jacobian term
             # so it is comparable (the Paramo family screen omitted it).
             AIC_gaussian  = AIC(la),
             AIC_lognormal = AIC(ll) + 2 * sum(log(hs[[q]])),
             AIC_gamma     = AIC(g),
             stringsAsFactors = FALSE)
}))
write.csv(s9b, file.path(out_dir, "H2_season_effect_family_sensitivity.csv"), row.names = FALSE)
print(s9); print(s9b)

# ---- Stage Section 5.1-5.2 outputs for the Quarto appendix -------------------
# Tables S8, S8b, S9, S9b, S9c and Figures S7, S8 (+ their per-draw / per-sample
# source tables, which the remaining sec5-build chunk, fig5-build and figS8b-build read).
invisible(file.copy(file.path(plot_dir, c("H2_iNEXT_TD_by_Season.png",
                                          "H2_iNEXT_TD_by_Season_rarefied.png",
                                          "H2_hill_boxplot_Season.png",
                                          "H2_hill_boxplot_Season_pcr.png")),
                    file.path(SUPP_DIR, "figures"), overwrite = TRUE))
invisible(file.copy(file.path(out_dir, c("H2_iNEXT3D_TD_asymptotic.csv",
                                         "H2_iNEXT3D_TD_coverage_standardised.csv",
                                         "H2_iNEXT3D_TD_coverage_rarefied.csv",
                                         "H2_iNEXT3D_TD_coverage_rarefied_draws.csv",
                                         "H2_iNEXT3D_TD_coverage_rarefied_boot.csv",
                                         "H2_hill_per_pcr_replicate.csv",
                                         "H2_lmm_season_effect.csv",
                                         "H2_hill_per_sample.csv",
                                         "H2_season_effect_per_sample.csv",
                                         "H2_season_effect_family_sensitivity.csv")),
                    file.path(SUPP_DIR, "tables"), overwrite = TRUE))
cat("Staged Section 5 (H2) figures/tables into Supplementary/figures|tables\n")
if (Sys.getenv("S6_STOP_AFTER") == "H2") quit(save = "no", status = 0)

# ---- Build the plant-matched subset -----------------------------------------
# Matched = canonical fungal samples (ps_rar_sample, PCR-collapsed raw counts;
# only sample identity and metadata are taken from it here)
# that also have a plant ITS2 sample, joined on the raw Sample_ID_field key
# (RL_####, no suffix stripping -- see 4_data_prep.R).
# This is the literal "matched subset" of the preregistration (~31 samples
# per the project design note); it does NOT additionally require
# microsatellite-confirmed species ID.
#
# OPTIONAL STRICTER VARIANT (not used by default): restrict further to
# microsatellite-confirmed L. lagopus only, by uncommenting the line below.
# This trades sample size (~31 -> high-20s) for species-identity certainty;
# an earlier exploratory pass (working/Fable/confirmatory_analysis.R) used
# this stricter variant as its primary analysis set.
plant <- readRDS("/home/daniel/Ptarmigan/plant_ITS/phyloseq_plant_ITS.rds")

md_all <- as.data.frame(sample_data(ps_rar_sample))
matched_ids <- rownames(md_all)[md_all$Sample_ID_field %in% sample_names(plant)]
# matched_ids <- rownames(md_all)[md_all$Sample_ID_field %in% sample_names(plant) &
#                                    !is.na(md_all$NINAmicrosat) & md_all$NINAmicrosat == "success"]

ps_match <- prune_samples(matched_ids, ps_rar_sample)
ps_match <- prune_taxa(taxa_sums(ps_match) > 0, ps_match)

md_match     <- as.data.frame(sample_data(ps_match))
plant_match  <- prune_samples(md_match$Sample_ID_field, plant)
plant_match  <- prune_taxa(taxa_sums(plant_match) > 0, plant_match)

cat(sprintf("\nH2-mechanism matched subset: %d fungal samples with paired plant ITS2 data\n",
            nsamples(ps_match)))

# ---- Per-sample plant (diet) richness ---------------------------------------
# Rarefy plant OTU table to its own minimum depth (independent of the fungal
# rarefaction depth above) for a fair richness comparison across matched
# samples.
plant_otu   <- otu_mat_of(plant_match)
plant_rar   <- rarefy_even_depth(plant_match, sample.size=min(rowSums(plant_otu)),
                                 replace=FALSE, rngseed=1, verbose=FALSE)
plant_rich  <- rowSums(otu_mat_of(plant_rar) > 0)   # names = Sample_ID_field

# ---- Assemble model data frame ----------------------------------------------
# Reuse Section 2's fungal Hill values (same rarefaction) rather than
# recomputing -- PRIMARY_Q selects which Hill order is modelled as the
# mechanism outcome (q1 = Shannon-equivalent, the preregistration's default
# "fungal Hill diversity"; switch to "q0" or "q2" to test richness/Simpson
# instead).
PRIMARY_Q <- "q1"

diet <- data.frame(
  sample          = rownames(md_match),
  fungal_hill     = hill_sample[[PRIMARY_Q]][match(rownames(md_match), hill_sample$sample)],
  plant_richness  = plant_rich[md_match$Sample_ID_field],
  Season          = factor(md_match$Season, levels=c("winter","summer")),
  Year            = factor(md_match$Year),
  indivID         = md_match$indivID,
  stringsAsFactors = FALSE
)
diet <- add_indivID_glm(diet)
diet <- diet[complete.cases(diet[, c("fungal_hill","plant_richness")]), ]

diet$fungal_hill_z    <- as.numeric(scale(diet$fungal_hill))
diet$plant_richness_z <- as.numeric(scale(diet$plant_richness))

write.csv(diet, file.path(out_dir, "H2_diet_richness_matched_data.csv"), row.names=FALSE)
cat(sprintf("Bayesian diet-richness model n = %d (metric: fungal %s)\n", nrow(diet), PRIMARY_Q))

# ---- Bayesian regression (brms) ---------------------------------------------
# TUNABLE PARAMETERS (documented inline so they're easy to revisit):
#   - PRIMARY_Q       : which Hill order is the outcome (set above; "q0"/"q1"/"q2").
#   - family          : Gamma(link = "log") on the RAW Hill number (2026-10-01,
#                         branch exp/brms-refit). The previous gaussian() on the
#                         z-scored Hill number failed its posterior-predictive
#                         skewness check outright (raw q1 runs 1.5-55.8, skew 1.96;
#                         Bayesian p = 0.000). Gamma passes every check, beats the
#                         Gaussian by 13.1 +/- 3.5 elpd (LOO, raw-q1 scale), and is
#                         the family Table S9 already uses for the per-sample
#                         Season test. Lognormal fits as well (-1.5 +/- 0.9 elpd) and
#                         is reported beside it in the family-choice table (3b).
#                         Slopes are on the LOG scale: exp(slope) = multiplicative
#                         change in fungal Hill diversity per SD of plant richness.
#   - priors below     : slope ~ Normal(0, 1) per SD of plant richness (log scale),
#                         intercept ~ Normal(log(median outcome), 1).
#   - random effects  : NONE. The preregistration named (1|Year) + (1|indivID).
#                         The individual RE is unidentifiable here: 24 distinct
#                         birds among the 27 matched samples, so it is the same
#                         quantity as the residual (an earlier fit with both REs, on
#                         a stale 30-sample frame, had 477 divergences and max Rhat
#                         1.12). Year is a FIXED effect (three levels). A (1|Year)-
#                         only Gaussian fit converges but fits no better than the
#                         fixed-Year Gaussian (exp/brms-refit pilot memo).
#   - chains/iter/warmup/adapt_delta/cores : standard brms sampler controls.
#   - decision threshold : the preregistration's support criterion is
#                         P(slope_plant_richness > 0) > 0.95 -- change
#                         `support_threshold` below to explore sensitivity.
library(brms)

h2_prior_for <- function(y) c(
  brms::set_prior("normal(0,1)", class="b"),
  brms::set_prior(sprintf("normal(%.4f,1)", log(median(y))), class="Intercept")
)
h2_prior <- h2_prior_for(diet$fungal_hill)

b_h2 <- brms::brm(
  fungal_hill ~ plant_richness_z + Season + Year,
  data    = diet,
  family  = Gamma(link = "log"),
  prior   = h2_prior,
  chains  = 4, iter = 6000, warmup = 3000, cores = 4,
  control = list(adapt_delta = 0.999, max_treedepth = 15),
  seed    = 1, refresh = 0,
  file    = file.path(out_dir, "H2_brms_diet_richness_gamma")
)

draws_slope <- brms::as_draws_df(b_h2)$b_plant_richness_z
support_threshold <- 0.95

h2_mechanism_summary <- data.frame(
  metric   = PRIMARY_Q,
  n        = nrow(diet),
  median   = median(draws_slope),
  lwr95    = unname(quantile(draws_slope, .025)),
  upr95    = unname(quantile(draws_slope, .975)),
  P_gt0    = mean(draws_slope > 0),
  supported = mean(draws_slope > 0) > support_threshold
)
write.csv(h2_mechanism_summary, file.path(out_dir, "H2_mechanism_brms_summary.csv"), row.names=FALSE)

cat("\nH2-mechanism (diet-richness) posterior summary:\n")
print(h2_mechanism_summary)
cat(sprintf("\nH2-mechanism %s (P[slope>0] = %.3f, threshold = %.2f)\n",
            ifelse(h2_mechanism_summary$supported, "SUPPORTED", "NOT supported"),
            h2_mechanism_summary$P_gt0, support_threshold))

# ---- Convergence diagnostics -------------------------------------------------
rh <- brms::rhat(b_h2); es <- brms::neff_ratio(b_h2)
cat(sprintf("Max Rhat = %.4f | Min Neff ratio = %.3f (want Rhat<1.01, Neff ratio not too close to 0)\n",
            max(rh, na.rm=TRUE), min(es, na.rm=TRUE)))

# ---- Posterior predictive check ---------------------------------------------
png(file.path(plot_dir, "H2_brms_diet_richness_ppc.png"), width=900, height=600, res=150)
print(brms::pp_check(b_h2, ndraws=100) + labs(title="H2 mechanism: posterior predictive check"))
dev.off()

# =============================================================================
# SECTION 3b -- H2-MECHANISM: SECOND MODEL, FAMILY CHOICE, SENSITIVITY,
# ROBUSTNESS, STAGING
# The H2 mechanism is reported as two complementary Gamma(log) models,
# documented side by side in appendix Section 6.1:
#   (1) b_h2        : Season-adjusted, Year fixed -- primary (fitted above)
#   (2) b_h2_noyear : Season only (Year dropped)  -- less-conservative variant
# plus a small family-choice table recording why Gamma replaced the Gaussian
# used until 2026-09 (pilot evidence: model_development/brms_refit/README.md).
# =============================================================================

# ---- (2) Drop-Year model ----------------------------------------------------
b_h2_noyear <- brms::brm(
  fungal_hill ~ plant_richness_z + Season,
  data    = diet,
  family  = Gamma(link = "log"),
  prior   = h2_prior,
  chains  = 4, iter = 6000, warmup = 3000, cores = 4,
  control = list(adapt_delta = 0.999, max_treedepth = 15),
  seed    = 1, refresh = 0,
  file    = file.path(out_dir, "H2_brms_diet_richness_gamma_noyear")
)

# ---- Slope-summary / diagnostic helpers -------------------------------------
.slope_draws <- function(fit) brms::as_draws_df(fit)$b_plant_richness_z
.n_div       <- function(fit) { np <- brms::nuts_params(fit)
                                sum(np$Value[np$Parameter == "divergent__"]) }
.slope_row <- function(fit, label, form) {
  d <- .slope_draws(fit)
  data.frame(model=label, formula=form, median=median(d),
             lwr95=unname(quantile(d, .025)), upr95=unname(quantile(d, .975)),
             P_gt0=mean(d > 0), max_rhat=round(max(brms::rhat(fit), na.rm=TRUE), 4),
             divergences=.n_div(fit), supported=mean(d > 0) > support_threshold,
             stringsAsFactors=FALSE)
}

# ---- Model-comparison table (both models side by side) ----------------------
h2_model_comparison <- rbind(
  .slope_row(b_h2,        "Season-adjusted (primary)", "~ plant_richness_z + Season + Year"),
  .slope_row(b_h2_noyear, "Drop-Year",                 "~ plant_richness_z + Season")
)
write.csv(h2_model_comparison,
          file.path(out_dir, "H2_mechanism_model_comparison.csv"), row.names=FALSE)
cat("\nH2-mechanism model comparison:\n"); print(h2_model_comparison, digits=3)

# ---- Family choice: Gaussian on z (pre-2026-10) vs lognormal vs Gamma -------
# Same two structures, same seed and sampler. The Gaussian rows refit the
# pre-2026-10 model verbatim (its priors were on the z scale), so they
# reproduce the old Table S12 exactly. Fit compared by PSIS-LOO on the RAW q1
# scale (the z-scale log-likelihood is shifted by -log(sd(q1)), the Jacobian
# of the affine transform) and by a posterior-predictive skewness check.
.skew <- function(x) { m <- mean(x); mean((x - m)^3) / sd(x)^3 }
.fam_fit <- function(fam, drop_year) {
  rhs <- if (drop_year) "plant_richness_z + Season" else "plant_richness_z + Season + Year"
  if (fam == "Gamma (log link)") return(if (drop_year) b_h2_noyear else b_h2)
  z <- fam == "Gaussian on z-score"
  brms::brm(as.formula(paste(if (z) "fungal_hill_z" else "fungal_hill", "~", rhs)),
            data = diet, family = if (z) gaussian() else lognormal(),
            prior = if (z) c(brms::set_prior("normal(0,1)",   class="b"),
                             brms::set_prior("normal(0,0.5)", class="Intercept"))
                    else h2_prior,
            chains = 4, iter = 6000, warmup = 3000, cores = 4,
            control = list(adapt_delta = 0.999, max_treedepth = 15),
            seed = 1, refresh = 0)
}
fam_grid <- expand.grid(family = c("Gamma (log link)", "Lognormal", "Gaussian on z-score"),
                        model = c("Season-adjusted", "Drop-Year"), stringsAsFactors = FALSE)
fam_fits <- Map(function(f, m) .fam_fit(f, m == "Drop-Year"), fam_grid$family, fam_grid$model)
fam_ll   <- lapply(seq_along(fam_fits), function(i) {
  ll <- brms::log_lik(fam_fits[[i]])
  if (fam_grid$family[i] == "Gaussian on z-score") ll <- ll - log(sd(diet$fungal_hill))
  ll })
fam_loo  <- lapply(fam_ll, function(ll) suppressWarnings(loo::loo(ll,
              r_eff = loo::relative_eff(exp(ll), chain_id = rep(1:4, each = nrow(ll) / 4)))))
ref_pw   <- fam_loo[[1]]$pointwise[, "elpd_loo"]           # primary: Gamma, Season-adjusted
h2_family_choice <- do.call(rbind, lapply(seq_along(fam_fits), function(i) {
  fit <- fam_fits[[i]]; d <- .slope_draws(fit)
  y    <- if (fam_grid$family[i] == "Gaussian on z-score") diet$fungal_hill_z else diet$fungal_hill
  yrep <- brms::posterior_predict(fit, ndraws = 4000)
  pw   <- fam_loo[[i]]$pointwise[, "elpd_loo"] - ref_pw
  data.frame(family = fam_grid$family[i], model = fam_grid$model[i],
             slope_scale = if (fam_grid$family[i] == "Gaussian on z-score") "SD of q1" else "log q1",
             median = median(d), lwr95 = unname(quantile(d, .025)), upr95 = unname(quantile(d, .975)),
             P_gt0 = mean(d > 0), divergences = .n_div(fit),
             ppc_p_skewness = mean(apply(yrep, 1, .skew) >= .skew(y)),
             elpd_diff_vs_primary = sum(pw), se_diff = sqrt(length(pw) * var(pw)),
             pareto_k_gt_0.7 = sum(fam_loo[[i]]$diagnostics$pareto_k > 0.7),
             stringsAsFactors = FALSE)
}))
write.csv(h2_family_choice, file.path(out_dir, "H2_mechanism_family_choice.csv"), row.names = FALSE)
cat("\nH2-mechanism family choice:\n"); print(h2_family_choice, digits = 3)

# ---- Sensitivity: Hill order q0/q1/q2 x both model structures ----------------
# Same Gamma(log) family on each raw Hill number; slopes comparable across
# orders as log-scale change per SD of plant richness.
diet$q0 <- hill_sample$q0[match(diet$sample, hill_sample$sample)]
diet$q1 <- diet$fungal_hill
diet$q2 <- hill_sample$q2[match(diet$sample, hill_sample$sample)]

fit_sens <- function(ycol, drop_year) {
  form <- as.formula(paste0(ycol, if (drop_year) " ~ plant_richness_z + Season"
                                  else            " ~ plant_richness_z + Season + Year"))
  brms::brm(form, data=diet, family=Gamma(link = "log"), prior=h2_prior_for(diet[[ycol]]),
            chains=4, iter=6000, warmup=3000, cores=4,
            control=list(adapt_delta=0.999, max_treedepth=15),
            seed=1, refresh=0)
}
sens_grid <- expand.grid(q=c("q0","q1","q2"), model=c("Season-adjusted","Drop-Year"),
                         stringsAsFactors=FALSE)
h2_sensitivity <- do.call(rbind, Map(function(q, m) {
  fit <- fit_sens(q, drop_year = (m == "Drop-Year"))
  d   <- .slope_draws(fit)
  data.frame(metric=q, model=m, median=median(d),
             lwr95=unname(quantile(d, .025)), upr95=unname(quantile(d, .975)),
             P_gt0=mean(d > 0), stringsAsFactors=FALSE)
}, sens_grid$q, sens_grid$model))
write.csv(h2_sensitivity, file.path(out_dir, "H2_mechanism_sensitivity.csv"), row.names=FALSE)
cat("\nH2-mechanism sensitivity (Hill order x model structure):\n")
print(h2_sensitivity, digits=3)

# ---- Robustness: leave-one-out influence + rank correlation -----------------
# The Bayesian slope is modest and, at n=27, carried by samples at the high end
# of a short diet-richness gradient. Quantified frequentist-style (fast refits,
# same Gamma(log) family) on the primary q1 outcome, for both model structures.
# The Spearman rows are UNADJUSTED marginal correlations (no Season/Year).
.glm_form <- function(dy) {
  if (dy) fungal_hill ~ plant_richness_z + Season
  else    fungal_hill ~ plant_richness_z + Season + Year
}
.glm_co    <- function(df, dy=FALSE)
  summary(glm(.glm_form(dy), family=Gamma(link="log"), data=df))$coefficients["plant_richness_z", ]
.lm_slope  <- function(df, dy=FALSE) unname(.glm_co(df, dy)["Estimate"])
.lm_p      <- function(df, dy=FALSE) unname(.glm_co(df, dy)["Pr(>|t|)"])

inf <- do.call(rbind, lapply(c(FALSE, TRUE), function(dy) {
  fs <- .lm_slope(diet, dy); fp <- .lm_p(diet, dy)
  loo <- t(sapply(seq_len(nrow(diet)), function(i)
            c(slope=.lm_slope(diet[-i, ], dy), p=.lm_p(diet[-i, ], dy))))
  data.frame(model = if (dy) "Drop-Year" else "Season-adjusted",
             freq_slope=fs, freq_p=fp,
             loo_slope_min=min(loo[, "slope"]), loo_slope_max=max(loo[, "slope"]),
             loo_nonsig_refits=sum(loo[, "p"] > 0.05),
             most_influential=diet$sample[which.max(abs(loo[, "slope"] - fs))],
             stringsAsFactors=FALSE)
}))
.sp <- function(df, lab) {
  ct <- suppressWarnings(cor.test(df$fungal_hill, df$plant_richness, method="spearman"))
  data.frame(scope=lab, n=nrow(df), rho=unname(ct$estimate), p=ct$p.value,
             stringsAsFactors=FALSE)
}
sp <- rbind(.sp(diet, "overall"),
            .sp(diet[diet$Season == "winter", ], "within winter"),
            .sp(diet[diet$Season == "summer", ], "within summer"))

# Flatten to one tidy long table for the appendix.
h2_robustness <- rbind(
  data.frame(check="leave-one-out influence", group=inf$model, quantity="freq. slope (p)",
             value=sprintf("%.3f (p=%.3f)", inf$freq_slope, inf$freq_p)),
  data.frame(check="leave-one-out influence", group=inf$model, quantity="LOO slope range",
             value=sprintf("%.3f to %.3f", inf$loo_slope_min, inf$loo_slope_max)),
  data.frame(check="leave-one-out influence", group=inf$model,
             quantity="# of n-1 refits with p>0.05", value=as.character(inf$loo_nonsig_refits)),
  data.frame(check="leave-one-out influence", group=inf$model,
             quantity="most influential sample", value=inf$most_influential),
  data.frame(check="rank correlation (Spearman, unadjusted)", group=sp$scope,
             quantity=sprintf("rho (n=%d)", sp$n),
             value=sprintf("%.3f (p=%.3f)", sp$rho, sp$p)),
  stringsAsFactors=FALSE
)
write.csv(h2_robustness, file.path(out_dir, "H2_mechanism_robustness.csv"), row.names=FALSE)
cat("\nH2-mechanism robustness summary:\n"); print(h2_robustness, right=FALSE)

# ---- Figure: fitted relationship on the raw scale, BOTH models --------------
rich_grid <- seq(min(diet$plant_richness_z), max(diet$plant_richness_z), length=60)
rich_mean <- mean(diet$plant_richness); rich_sd <- sd(diet$plant_richness)
ribbon_of <- function(fit, has_year) {
  nd <- data.frame(plant_richness_z=rich_grid,
                   Season=factor("winter", levels=levels(diet$Season)))
  if (has_year) nd$Year <- factor(levels(diet$Year)[1], levels=levels(diet$Year))
  fe <- brms::posterior_epred(fit, newdata=nd, re_formula=NA)   # raw q1 scale
  data.frame(plant_richness = rich_grid * rich_sd + rich_mean,
             fit = apply(fe, 2, median),
             lwr = apply(fe, 2, quantile, .025),
             upr = apply(fe, 2, quantile, .975))
}
rib_primary <- ribbon_of(b_h2, TRUE)
rib_noyear  <- ribbon_of(b_h2_noyear, FALSE)

p_diet <- ggplot(diet, aes(plant_richness, fungal_hill)) +
  geom_ribbon(data=rib_primary, aes(plant_richness, ymin=lwr, ymax=upr),
              inherit.aes=FALSE, alpha=0.18) +
  geom_line(data=rib_primary, aes(plant_richness, fit, linetype="Season-adjusted"),
            inherit.aes=FALSE, linewidth=0.8) +
  geom_line(data=rib_noyear, aes(plant_richness, fit, linetype="Drop-Year"),
            inherit.aes=FALSE, linewidth=0.8) +
  geom_point(aes(colour=Season), size=3) +
  scale_colour_manual(values=c(winter="#0072B2", summer="#E69F00")) +
  scale_linetype_manual(name="Model fit",
                        values=c("Season-adjusted"="solid", "Drop-Year"="22")) +
  labs(title=sprintf("Fungal Hill %s vs dietary plant richness (matched n=%d)", PRIMARY_Q, nrow(diet)),
       subtitle=sprintf("Gamma (log link); plant-richness slope P(>0): %.2f (Season-adjusted), %.2f (drop-Year)",
                        h2_model_comparison$P_gt0[1], h2_model_comparison$P_gt0[2]),
       x="Plant OTU richness (rarefied)", y=sprintf("Fungal Hill %s", PRIMARY_Q),
       caption="Fitted lines at reference Season (winter)/Year; ribbon = 95% CrI (primary model).") +
  theme_bw(base_size=12)
save_png(p_diet, "H2_diet_richness_fit.png", width=7.5, height=5.5, dpi=800)

# ---- Figure: posterior of the diet-richness slope, both models --------------
slope_df <- rbind(
  data.frame(model="Season-adjusted", slope=.slope_draws(b_h2)),
  data.frame(model="Drop-Year",       slope=.slope_draws(b_h2_noyear))
)
slope_df$model <- factor(slope_df$model, levels=c("Season-adjusted", "Drop-Year"))
p_slope <- ggplot(slope_df, aes(slope, fill=model, colour=model)) +
  geom_density(alpha=0.35) +
  geom_vline(xintercept=0, linetype="dashed") +
  scale_fill_manual(values=c("Season-adjusted"="#009E73", "Drop-Year"="#CC79A7")) +
  scale_colour_manual(values=c("Season-adjusted"="#009E73", "Drop-Year"="#CC79A7")) +
  labs(title=sprintf("Posterior of the diet-richness slope (Gamma, log link; fungal Hill %s)", PRIMARY_Q),
       subtitle=sprintf("P(slope>0) = %.3f (Season-adjusted), %.3f (drop-Year)",
                        h2_model_comparison$P_gt0[1], h2_model_comparison$P_gt0[2]),
       x="Slope of plant richness (log scale, per SD)", y="Posterior density",
       fill="Model", colour="Model") +
  theme_bw(base_size=12)
save_png(p_slope, "H2_mechanism_slope_posterior.png", width=7.5, height=5, dpi=800)

# ---- Stage H2-mechanism outputs for the Quarto appendix (Section 6.1) --------
# Same convention as 9_dark_taxa_SH_matching.R Section 7: the appendix reads
# committed copies from Supplementary/figures|tables via relative paths.
supp_fig <- file.path(SUPP_DIR, "figures")
supp_tab <- file.path(SUPP_DIR, "tables")
invisible(file.copy(file.path(plot_dir, c("H2_diet_richness_fit.png",
                                          "H2_mechanism_slope_posterior.png")),
                    supp_fig, overwrite=TRUE))
invisible(file.copy(file.path(out_dir, c("H2_mechanism_model_comparison.csv",
                                         "H2_mechanism_family_choice.csv",
                                         "H2_mechanism_sensitivity.csv",
                                         "H2_mechanism_robustness.csv")),
                    supp_tab, overwrite=TRUE))
cat("Staged H2-mechanism figures/tables into Supplementary/figures|tables\n")

# Run control: S6_STOP_AFTER=H2 stops after Section 2, =H2MECH here, =H3 after Section 3c (e.g. a
# worktree run with S6_OUT_ROOT / S6_SUPP_DIR overridden). Unset = full script.
if (Sys.getenv("S6_STOP_AFTER") == "H2MECH") quit(save = "no", status = 0)


# =============================================================================
# SECTION 3c -- H3: OTU-PLANT COVARIATION (Bayesian hurdle NB, matched subset)
# Preregistered H3 (specificity of plant covariation): on the diet-matched
# subset, do individual fungal OTUs differ in HOW SPECIFICALLY they covary with
# the diet-plant community? Tight single-plant covariation -> likely ingested
# dietary passenger (the strong, forward-directional signal); recognised
# coprophilous taxa (Dung Saprotrophs / Sordariales) are expected to covary
# DIFFUSELY. Inference is forward-directional only -- a diffuse/absent
# association is never read as evidence of residency.
#
# REBUILT 2026-10-01 (branch exp/brms-refit; evidence in
# model_development/brms_refit/README.md). The previous version had three structural problems that
# no amount of sampling fixes:
#   (1) its six plant predictors (decostand "rclr") were EXACTLY rank 3 --
#       vegan imputes zeros by rank-3 matrix completion -- so half of each OTU's
#       plant slopes were set by the prior alone;
#   (2) Season was one community-wide coefficient, so per-OTU seasonality
#       leaked into the plant slopes (Vaccinium is the summer diet here);
#   (3) a single negative-binomial shape (0.024) predicted mean counts ~5x too
#       high and missed the per-OTU zero fractions.
# Now: full-rank diet-species predictors, per-OTU Season and Year, and a HURDLE
# negative binomial -- the only likelihood of the pilot arms that converged and
# reproduced the data (plain NB cannot separate the sample x OTU effect from
# overdispersion with two replicates per cell; zero-inflated NB did not mix).
#
# DATA OBJECT (2026-07-14): PCR-REPLICATE-level, minimally-filtered
# `alldat_full$nopool` (min_depth_full=1000), mirroring the GLLVM object choice
# (script 7). Matched subset: 30 biological samples / 60 PCR-rep rows; shallow
# reps are handled by the per-rep log-library-size offset, not excluded.
#
# MODEL (long format, PCR-rep row x fungal OTU):
#   count ~ 1 + Season + Year + plants + (1 + Season + Year + plants || OTU)
#           + (1 | Sample_ID_field:OTU) + offset(log_libsize)
#   hu    ~ 1 + Season + Year + plants + (1 + Season + Year + plants || OTU)
# family hurdle_negbinomial. The count part is abundance GIVEN presence; hu is
# P(zero), reported here on the DETECTION scale (sign flipped: positive = the
# OTU is detected MORE often as that plant rises in the diet). Specificity is
# judged from each OTU's DEVIATION from the community-wide plant slope (the
# ranef), because a slope shared by every OTU is not specificity.
#
# HONEST-POWER CAVEAT: the diet is dominated by Betula (winter, near-pure in
# 2023-2024), then Vaccinium (summer) and Empetrum; winter diet variation sits
# almost entirely in 2022. Specificity can only be assessed over four plant
# species and the coprophilous OTU group is small. Directional/exploratory.
# =============================================================================

# ---- TUNABLE PARAMETERS -----------------------------------------------------
MIN_OTU_PREV_H3 <- 5        # keep fungal OTUs present in >= this many matched BIOLOGICAL samples
H3_ZERO_SHARE   <- 1e-3     # zero plant reads -> this share of the diet before the CLR
H3_ITER         <- 4000     # brms iterations
H3_WARMUP       <- 2000
# Diet predictors: every plant taxon present as >= 1% of diet reads in >= 7 of
# the 30 matched samples, at the finest rank the plant ITS2 reference resolves
# (Betula only to genus). The 3-genus set is the sensitivity fit.
H3_PLANT_SETS <- list(
  species = c("Betula_sp", "Vaccinium_myrtillus", "Vaccinium_uliginosum", "Empetrum_nigrum"),
  genus   = c("Betula", "Vaccinium", "Empetrum")
)

# COPRO_GENERA: standard coprophilous-genus list (verbatim from
# working/Fable/confirmatory_analysis.R), used only for the genus-list
# SENSITIVITY grouping of the contrast (FUNGuild is the primary grouping).
COPRO_GENERA <- c("Sordaria","Podospora","Cercophora","Chaetomium","Schizothecium",
                  "Preussia","Delitschia","Pilobolus","Ascobolus","Saccobolus",
                  "Sporormiella","Coprinopsis","Thelebolus","Coniochaeta")

# ---- Build the matched COUNT object (PCR-rep level; non-rarefied + offset) ---
# H3 is a count model: PCR-rep raw counts from alldat_full$nopool + a per-rep
# log-library-size offset. `plant` is already loaded above (Section 3).
if (!exists("plant")) plant <- readRDS("/home/daniel/Ptarmigan/plant_ITS/phyloseq_plant_ITS.rds")

ps_cnt  <- alldat_full$nopool                # PCR-rep-level, min_depth_full=1000
md_cnt  <- data.frame(as(sample_data(ps_cnt), "data.frame"), stringsAsFactors=FALSE)
match_r <- rownames(md_cnt)[md_cnt$Sample_ID_field %in% sample_names(plant)]

psf <- prune_samples(match_r, ps_cnt)
psf <- prune_taxa(taxa_sums(psf) > 0, psf)
md_f <- data.frame(as(sample_data(psf), "data.frame"), stringsAsFactors=FALSE)
md_f$Season <- factor(md_f$Season, levels=c("winter","summer"))
md_f$Year   <- factor(md_f$Year)

fom     <- otu_mat_of(psf)                   # PCR-rep rows x fungal OTUs (counts)
libsize <- rowSums(fom)                      # per-PCR-rep library size (all OTUs)
n_bio   <- length(unique(md_f$Sample_ID_field))
# Prevalence at BIOLOGICAL-sample level: an OTU counts as present in a sample if
# it is detected in either of that sample's PCR replicates.
pres_bysamp <- rowsum((fom > 0) * 1, group = md_f$Sample_ID_field) > 0   # bio-sample x OTU
prev_f   <- colSums(pres_bysamp)
keep_otu <- names(prev_f)[prev_f >= MIN_OTU_PREV_H3]
fom_k    <- fom[, keep_otu, drop=FALSE]
cat(sprintf("\nH3 matched subset: %d biological samples (%d PCR-rep rows); %d OTUs modelled (present in >=%d samples)\n",
            n_bio, nrow(fom_k), ncol(fom_k), MIN_OTU_PREV_H3))

# ---- Diet predictors: fixed-share zero replacement -> CLR over full diet ----
# Plant data are one row per biological sample (keyed by Sample_ID_field).
# Each sample's plant reads are aggregated to species (or genus), turned into
# proportions, zeros replaced by H3_ZERO_SHARE (multiplicative replacement, so
# the result does not depend on plant read depth), CLR-transformed over the
# WHOLE diet composition, and the chosen columns z-scored. Unlike
# decostand("rclr") this is full rank (asserted). Predictors correlate >= 0.98
# across zero shares 0.01%-0.5% (model_development/brms_refit/README.md).
field_ids <- unique(md_f$Sample_ID_field)
plant_m <- prune_samples(field_ids, plant)
plant_m <- prune_taxa(taxa_sums(plant_m) > 0, plant_m)
pom     <- otu_mat_of(plant_m)[field_ids, , drop = FALSE]
ptt     <- data.frame(as(tax_table(plant_m), "matrix"), stringsAsFactors=FALSE)[colnames(pom), ]
.na_lab <- function(x, bad) ifelse(is.na(x) | x %in% bad, NA, x)
g_lab <- .na_lab(ptt$Genus,   c("", "NA", "g__"))
f_lab <- .na_lab(ptt$Family,  c("", "NA", "f__"))
s_lab <- .na_lab(ptt$Species, c("", "NA", "s__"))
lab_genus   <- ifelse(!is.na(g_lab), g_lab,
                      ifelse(!is.na(f_lab), paste0(f_lab, "_fam"), colnames(pom)))
lab_species <- ifelse(!is.na(s_lab), s_lab, lab_genus)

h3_plant_predictors <- function(level) {
  agg <- t(rowsum(t(pom), group = if (level == "species") lab_species else lab_genus))
  Z   <- agg / rowSums(agg)
  for (i in seq_len(nrow(Z))) {
    z <- Z[i, ] == 0
    Z[i, z]  <- H3_ZERO_SHARE
    Z[i, !z] <- Z[i, !z] * (1 - sum(z) * H3_ZERO_SHARE)
  }
  clr  <- log(Z); clr <- clr - rowMeans(clr)
  keep <- H3_PLANT_SETS[[level]]
  stopifnot(all(keep %in% colnames(clr)))
  X  <- scale(clr[, keep, drop = FALSE])
  sv <- svd(X)$d
  stopifnot(!anyNA(X), qr(X)$rank == ncol(X), max(sv) / min(sv) < 10)
  X
}

# ---- Assemble the long-format model frame (PCR-rep row x OTU) ---------------
h3_long <- function(pg_z) {
  plant_var <- make.names(colnames(pg_z)); colnames(pg_z) <- plant_var
  field_of <- setNames(md_f$Sample_ID_field, rownames(md_f))
  pg_byrow <- pg_z[field_of[rownames(fom_k)], , drop=FALSE]
  rownames(pg_byrow) <- rownames(fom_k)
  stopifnot(!anyNA(pg_byrow))
  otus <- colnames(fom_k); ns <- nrow(fom_k)
  long <- data.frame(
    row_id          = rep(rownames(fom_k), times=length(otus)),
    OTU             = rep(otus,            each=ns),
    count           = as.vector(fom_k),       # column-major: matches rep() above
    stringsAsFactors = FALSE
  )
  long$OTU             <- factor(long$OTU)
  long$log_libsize     <- log(libsize[long$row_id])
  long$Sample_ID_field <- field_of[long$row_id]
  long$Season          <- md_f$Season[match(long$row_id, rownames(md_f))]
  long$Year            <- md_f$Year[match(long$row_id, rownames(md_f))]
  for (v in plant_var) long[[v]] <- pg_byrow[long$row_id, v]
  list(long = long, plant_var = plant_var)
}

# ---- Fit the hierarchical hurdle NB model (brms) ----------------------------
# Priors: fixed slopes N(0,1); per-OTU plant-slope SDs student_t(3,0,0.5) in both
# parts (regularising); per-OTU intercept / Season / Year SDs in the count part
# widened to student_t(3,0,2.5) so season-exclusive OTUs are reachable; other
# hu SDs keep brms defaults. Sampler as validated in the production run.
# GOTCHA: brms file= caches the fit -- delete/rename the cached .rds
# after any change to formula, priors or data, or it silently reloads.
library(brms)
fit_h3 <- function(level) {
  bl <- h3_long(h3_plant_predictors(level))
  plant_terms <- paste(bl$plant_var, collapse = " + ")
  mu_form <- as.formula(sprintf(
    "count ~ 1 + Season + Year + %s + (%s || OTU) + (1 | Sample_ID_field:OTU) + offset(log_libsize)",
    plant_terms, paste(c("1", "Season", "Year", plant_terms), collapse = " + ")))
  hu_form <- as.formula(sprintf(
    "hu ~ 1 + Season + Year + %s + (1 + Season + Year + %s || OTU)", plant_terms, plant_terms))
  pri <- c(brms::set_prior("normal(0,1)",        class = "b"),
           brms::set_prior("normal(0,2)",        class = "Intercept"),
           brms::set_prior("student_t(3,0,0.5)", class = "sd"),
           do.call(c, lapply(c("Intercept", "Seasonsummer", "Year2023", "Year2024"), function(cf)
             brms::set_prior("student_t(3,0,2.5)", class = "sd", group = "OTU", coef = cf))),
           brms::set_prior("normal(0,1)", class = "b", dpar = "hu"),
           do.call(c, lapply(bl$plant_var, function(cf)
             brms::set_prior("student_t(3,0,0.5)", class = "sd", group = "OTU", coef = cf, dpar = "hu"))))
  fit <- brms::brm(brms::bf(mu_form, hu_form), data = bl$long, family = hurdle_negbinomial(),
                   prior = pri, chains = 4, iter = H3_ITER, warmup = H3_WARMUP, cores = 4,
                   control = list(adapt_delta = 0.95, max_treedepth = 12),
                   init_r = 0.5, seed = 1, refresh = 0,
                   file = file.path(out_dir, sprintf("H3_brms_hurdle_%s", level)))
  list(fit = fit, plant_var = bl$plant_var, long = bl$long)
}
h3_sp <- fit_h3("species")
h3_ge <- fit_h3("genus")
b_h3  <- h3_sp$fit
plant_var   <- h3_sp$plant_var
plant_label <- setNames(gsub("_", " ", sub("_sp$", "", H3_PLANT_SETS$species)), plant_var)
write.csv(h3_sp$long, file.path(out_dir, "H3_matched_long.csv"), row.names=FALSE)

# ---- Convergence + posterior-predictive checks (both fits) -------------------
h3_checks <- function(fit, label) {
  np <- brms::nuts_params(fit)
  sm <- posterior::summarise_draws(brms::as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
  sm <- sm[!sm$variable %in% c("lp__", "lprior"), ]
  d  <- fit$data
  yr <- brms::posterior_predict(fit, ndraws = 500)
  pm <- rowMeans(yr)
  oz <- tapply(d$count == 0, d$OTU, mean)
  pz <- sapply(names(oz), function(o) mean(yr[, d$OTU == o] == 0))
  data.frame(fit = label, divergences = sum(np$Value[np$Parameter == "divergent__"]),
             max_rhat = max(sm$rhat, na.rm = TRUE), min_ess_bulk = min(sm$ess_bulk, na.rm = TRUE),
             min_ess_tail = min(sm$ess_tail, na.rm = TRUE),
             obs_mean_count = mean(d$count), pred_mean_lwr95 = unname(quantile(pm, .025)),
             pred_mean_upr95 = unname(quantile(pm, .975)),
             zero_frac_cor_by_OTU = cor(oz, pz), zero_frac_max_gap = max(abs(oz - pz)),
             P_pred_max_le_max_library = mean(apply(yr, 1, max) <= max(exp(d$log_libsize))),
             stringsAsFactors = FALSE)
}
h3_check_tbl <- rbind(h3_checks(h3_sp$fit, "four diet species (primary)"),
                      h3_checks(h3_ge$fit, "three diet genera (sensitivity)"))
write.csv(h3_check_tbl, file.path(out_dir, "H3_model_checks.csv"), row.names = FALSE)
cat("\nH3 model checks:\n"); print(h3_check_tbl, digits = 3)
if (any(h3_check_tbl$max_rhat > 1.01 | h3_check_tbl$divergences > 0))
  warning("H3 hurdle model may not have converged -- see H3_model_checks.csv")

# ---- Per-OTU plant slopes: total and OTU-specific deviation, both parts ------
# coef() = community slope + OTU deviation; ranef() = the deviation alone.
# Occurrence is put on the DETECTION scale (sign of hu flipped).
h3_slopes <- function(fit, pv) {
  co <- coef(fit, summary = FALSE)$OTU; re <- ranef(fit, summary = FALSE)$OTU
  pick <- function(arr, prefix, sgn) {
    a <- sgn * arr[, , paste0(prefix, pv), drop = FALSE]; dimnames(a)[[3]] <- pv; a }
  list(otu_ids = dimnames(co)[[2]],
       abundance  = list(tot = pick(co, "", 1),     dev = pick(re, "", 1)),
       occurrence = list(tot = pick(co, "hu_", -1), dev = pick(re, "hu_", -1)))
}
qa <- function(a, p) apply(a, c(2, 3), quantile, p)
hhi_of <- function(v) { a <- abs(v); s <- sum(a); if (s == 0) NA_real_ else sum((a/s)^2) }

sl      <- h3_slopes(b_h3, plant_var)
otu_ids <- sl$otu_ids; notu <- length(otu_ids); kp <- length(plant_var)
parts   <- c("abundance", "occurrence")
summ <- lapply(setNames(parts, parts), function(pt) {
  tot <- sl[[pt]]$tot; dev <- sl[[pt]]$dev
  a   <- abs(tot)
  list(tot_med = apply(tot, c(2, 3), median), tot_l95 = qa(tot, .025), tot_u95 = qa(tot, .975),
       dev_med = apply(dev, c(2, 3), median), dev_l95 = qa(dev, .025), dev_u95 = qa(dev, .975),
       hhi_draws = sapply(seq_len(notu), function(o) { x <- a[, o, ]; rowSums((x / rowSums(x))^2) }),
       p_top = t(sapply(seq_len(notu), function(o)
                 tabulate(max.col(a[, o, ], ties.method = "first"), nbins = kp) / dim(a)[1])))
})
for (pt in parts) {
  summ[[pt]]$hhi <- apply(summ[[pt]]$tot_med, 1, hhi_of)
  summ[[pt]]$dev_resolved <- (summ[[pt]]$dev_l95 > 0) | (summ[[pt]]$dev_u95 < 0)   # OTU x plant
}

# ---- FUNGuild guild grouping for the preregistered contrast -----------------
fg_row     <- funguild_otu[match(otu_ids, funguild_otu$OTU_ID), ]
guild_str  <- fg_row$Guild
prim_guild <- vapply(guild_str, function(s) {
  if (is.na(s)) return(NA_character_)
  m <- regmatches(s, regexpr("\\|[^|]+\\|", s))
  if (length(m) == 0) NA_character_ else gsub("\\|", "", m)
}, character(1), USE.NAMES = FALSE)

is_copro <- !is.na(guild_str) & grepl("Dung Saprotroph", guild_str)
is_plant <- !is.na(guild_str) & !is_copro &
            grepl("Endophyte|Plant Saprotroph|Plant Pathogen|Epiphyte", guild_str)
guild_group <- ifelse(is_copro, "coprophilous",
                ifelse(is_plant, "plant_associated", "other/unassigned"))

tax_all    <- data.frame(as(tax_table(alldat$nopool), "matrix"), stringsAsFactors=FALSE)
strip_rank <- function(x) sub("^[a-z]__", "", x)   # UNITE "g__Sporormiella" -> "Sporormiella"
otu_gen    <- strip_rank(tax_all$Genus[match(otu_ids, rownames(tax_all))])

# ---- Write per-OTU tables ---------------------------------------------------
coef_tbl <- do.call(rbind, lapply(parts, function(pt) { S <- summ[[pt]]
  data.frame(OTU_ID = rep(otu_ids, times = kp), part = pt,
             plant = rep(unname(plant_label[plant_var]), each = notu),
             slope_med = round(as.vector(S$tot_med), 3),
             slope_lwr95 = round(as.vector(S$tot_l95), 3), slope_upr95 = round(as.vector(S$tot_u95), 3),
             dev_med = round(as.vector(S$dev_med), 3),
             dev_lwr95 = round(as.vector(S$dev_l95), 3), dev_upr95 = round(as.vector(S$dev_u95), 3),
             dev_resolved95 = as.vector(S$dev_resolved),
             stringsAsFactors = FALSE) }))
coef_tbl$Genus       <- otu_gen[match(coef_tbl$OTU_ID, otu_ids)]
coef_tbl$guild_group <- guild_group[match(coef_tbl$OTU_ID, otu_ids)]
write.csv(coef_tbl, file.path(out_dir, "H3_perOTU_plant_coef.csv"), row.names=FALSE)

top_of <- function(m) unname(plant_label[plant_var[max.col(m, ties.method = "first")]])
spec_tbl <- data.frame(
  OTU_ID = otu_ids, Genus = otu_gen, prevalence = as.integer(prev_f[otu_ids]),
  occ_specificity_HHI = round(summ$occurrence$hhi, 3),
  occ_top_plant = top_of(summ$occurrence$p_top),
  occ_P_top_plant = round(apply(summ$occurrence$p_top, 1, max), 3),
  occ_resolved_plants = apply(summ$occurrence$dev_resolved, 1, function(r)
                          paste(unname(plant_label[plant_var[r]]), collapse = "; ")),
  abund_specificity_HHI = round(summ$abundance$hhi, 3),
  abund_top_plant = top_of(summ$abundance$p_top),
  abund_P_top_plant = round(apply(summ$abundance$p_top, 1, max), 3),
  abund_resolved_plants = apply(summ$abundance$dev_resolved, 1, function(r)
                            paste(unname(plant_label[plant_var[r]]), collapse = "; ")),
  diffuse_baseline = round(1 / kp, 3),
  guild_group = guild_group, primary_guild = prim_guild, FUNGuild = guild_str,
  stringsAsFactors = FALSE)
spec_tbl$n_resolved <- rowSums(summ$occurrence$dev_resolved) + rowSums(summ$abundance$dev_resolved)
spec_tbl <- spec_tbl[order(-spec_tbl$n_resolved, -spec_tbl$occ_specificity_HHI), ]
write.csv(spec_tbl, file.path(out_dir, "H3_specificity_index.csv"), row.names=FALSE)

# Community-level (population) plant slopes and per-OTU slope SDs, both parts.
.pv_rx <- paste(plant_var, collapse = "|")
hy <- posterior::summarise_draws(brms::as_draws_df(b_h3), "median", ~quantile(.x, c(.025, .975)))
hy <- as.data.frame(hy[grepl(sprintf("^(b|sd_OTU_)_(hu_)?(%s)$", .pv_rx), hy$variable), ])
names(hy) <- c("variable", "median", "lwr95", "upr95")
hy$part  <- ifelse(grepl("_hu_", hy$variable), "occurrence", "abundance")
hy$kind  <- ifelse(grepl("^b_", hy$variable), "community slope", "SD of OTU deviations")
hy$plant <- unname(plant_label[regmatches(hy$variable, regexpr(.pv_rx, hy$variable))])
flip <- hy$part == "occurrence" & hy$kind == "community slope"     # detection scale
hy[flip, c("median", "lwr95", "upr95")] <- -hy[flip, c("median", "upr95", "lwr95")]
h3_hyper <- hy[order(hy$part, hy$kind, hy$plant), c("part", "kind", "plant", "median", "lwr95", "upr95")]
write.csv(h3_hyper, file.path(out_dir, "H3_model_summary.csv"), row.names = FALSE)

# ---- Preregistered contrast: coprophilous vs plant-associated specificity ---
# Forward-directional: coprophilous taxa are expected to be MORE DIFFUSE, i.e.
# LOWER specificity, than plant-associated taxa. Reported for each model part
# two ways: (i) a point-estimate one-sided Wilcoxon on the per-OTU HHI, and
# (ii) an uncertainty-propagated per-draw group-mean difference.
contrast_of <- function(grp_vec, source_label, pt) {
  S  <- summ[[pt]]
  ci <- which(grp_vec == "coprophilous")
  pi <- which(grp_vec == "plant_associated")
  base <- data.frame(part=pt, grouping=source_label, n_coprophilous=length(ci),
                     n_plant_assoc=length(pi),
                     copro_spec_med=NA_real_, plant_spec_med=NA_real_,
                     wilcox_p_copro_lower=NA_real_, prop_diff_med=NA_real_,
                     prop_diff_lwr95=NA_real_, prop_diff_upr95=NA_real_,
                     P_copro_lower=NA_real_, stringsAsFactors=FALSE)
  if (length(ci) < 1 || length(pi) < 1) return(base)
  base$copro_spec_med <- round(median(S$hhi[ci]), 3)
  base$plant_spec_med <- round(median(S$hhi[pi]), 3)
  base$wilcox_p_copro_lower <- tryCatch(round(suppressWarnings(
    wilcox.test(S$hhi[ci], S$hhi[pi], alternative="less")$p.value), 3),
    error=function(e) NA_real_)
  d <- rowMeans(S$hhi_draws[, ci, drop=FALSE]) - rowMeans(S$hhi_draws[, pi, drop=FALSE])
  base$prop_diff_med   <- round(median(d), 3)
  base$prop_diff_lwr95 <- round(quantile(d, 0.025), 3)
  base$prop_diff_upr95 <- round(quantile(d, 0.975), 3)
  base$P_copro_lower   <- round(mean(d < 0), 3)   # prereg direction: copro MORE diffuse
  base
}
# Sensitivity grouping: coprophilous by the COPRO_GENERA taxonomy list instead
copro_by_genus <- !is.na(otu_gen) & otu_gen %in% COPRO_GENERA
group_genus <- ifelse(copro_by_genus, "coprophilous",
                ifelse(guild_group == "plant_associated", "plant_associated", "other/unassigned"))
h3_contrast <- do.call(rbind, lapply(parts, function(pt) rbind(
  contrast_of(guild_group, "FUNGuild (primary)", pt),
  contrast_of(group_genus, "COPRO_GENERA genus list (sensitivity)", pt))))
write.csv(h3_contrast, file.path(out_dir, "H3_specificity_contrast.csv"), row.names=FALSE)

# ---- Sensitivity: three diet genera instead of four diet species ------------
# Betula and Empetrum are the same taxon at both ranks; genus Vaccinium pools
# V. myrtillus and V. uliginosum.
sl_g <- h3_slopes(h3_ge$fit, h3_ge$plant_var)
stopifnot(identical(sl_g$otu_ids, otu_ids))
h3_sens <- do.call(rbind, lapply(parts, function(pt) {
  ms <- apply(sl[[pt]]$tot, c(2, 3), median); mg <- apply(sl_g[[pt]]$tot, c(2, 3), median)
  rg <- (qa(sl_g[[pt]]$dev, .025) > 0) | (qa(sl_g[[pt]]$dev, .975) < 0)
  data.frame(part = pt, comparison = c("Betula", "Empetrum nigrum vs Empetrum",
                                       "Vaccinium myrtillus vs Vaccinium", "Vaccinium uliginosum vs Vaccinium"),
             cor_OTU_slopes = c(cor(ms[, "Betula_sp"], mg[, "Betula"]),
                                cor(ms[, "Empetrum_nigrum"], mg[, "Empetrum"]),
                                cor(ms[, "Vaccinium_myrtillus"], mg[, "Vaccinium"]),
                                cor(ms[, "Vaccinium_uliginosum"], mg[, "Vaccinium"])),
             n_resolved_species = c(sum(summ[[pt]]$dev_resolved[, "Betula_sp"]),
                                    sum(summ[[pt]]$dev_resolved[, "Empetrum_nigrum"]),
                                    sum(summ[[pt]]$dev_resolved[, "Vaccinium_myrtillus"]),
                                    sum(summ[[pt]]$dev_resolved[, "Vaccinium_uliginosum"])),
             n_resolved_genus = c(sum(rg[, "Betula"]), sum(rg[, "Empetrum"]),
                                  sum(rg[, "Vaccinium"]), sum(rg[, "Vaccinium"])),
             stringsAsFactors = FALSE)
}))
write.csv(h3_sens, file.path(out_dir, "H3_species_vs_genus.csv"), row.names = FALSE)

n_res <- sapply(parts, function(pt) sum(summ[[pt]]$dev_resolved))
cat(sprintf("H3: OTU-specific plant deviations with a 95%% CrI excluding 0 -- abundance %d, occurrence %d (of %d OTU x plant pairs each)\n",
            n_res["abundance"], n_res["occurrence"], notu * kp))
print(h3_contrast[, c("part", "grouping", "copro_spec_med", "plant_spec_med",
                      "wilcox_p_copro_lower", "P_copro_lower")])

# ---- Figures ----------------------------------------------------------------
# Fig A: per-OTU total plant slopes, both parts side by side, rows grouped by
# guild class and ordered by occurrence specificity; a dot marks an OTU-specific
# deviation whose 95% CrI excludes 0. Fig B: specificity index by guild, by part.
otu_lab <- ifelse(is.na(otu_gen), otu_ids, paste0(otu_ids, " (", otu_gen, ")"))
hm <- coef_tbl
hm$OTU_lab  <- factor(otu_lab[match(hm$OTU_ID, otu_ids)],
                      levels = rev(otu_lab[match(spec_tbl$OTU_ID, otu_ids)]))
hm$plant    <- factor(hm$plant, levels = unname(plant_label[plant_var]))
hm$part     <- factor(hm$part, levels = parts,
                      labels = c("Abundance given presence", "Occurrence (detection)"))
hm$grp_fac  <- factor(hm$guild_group, levels=c("coprophilous","plant_associated","other/unassigned"))
slim <- max(abs(hm$slope_med), na.rm=TRUE)
p_hm <- ggplot(hm, aes(plant, OTU_lab, fill=slope_med)) +
  geom_tile(colour="grey85") +
  geom_point(data = hm[hm$dev_resolved95, ], shape = 21, size = 2.2, fill = "black", colour = "white") +
  facet_grid(grp_fac ~ part, scales="free_y", space="free_y") +
  scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=0,
                       limits=c(-slim, slim), name="Median\nplant slope\n(log / log-odds)") +
  labs(title="H3: per-OTU covariation with the main diet plants",
       subtitle=sprintf("Hurdle NB, per-OTU Season + Year, PCR-rep offset; n=%d samples, %d OTUs, %d diet species",
                        n_bio, notu, kp),
       x="Diet plant (CLR, standardised)", y=NULL,
       caption="Fill = OTU's total slope (community + OTU deviation). Dot = OTU-specific deviation, 95% CrI excludes 0.\nOccurrence on the detection scale: positive = detected more often as the plant rises in the diet.") +
  theme_bw(base_size=11) +
  theme(axis.text.x = element_text(angle=45, hjust=1))
save_png(p_hm, "H3_perOTU_plant_coef.png", width=9, height=11, dpi=800)

spec_long <- rbind(
  data.frame(part = "Abundance given presence", OTU_ID = otu_ids, hhi = summ$abundance$hhi, guild_group = guild_group),
  data.frame(part = "Occurrence (detection)",   OTU_ID = otu_ids, hhi = summ$occurrence$hhi, guild_group = guild_group))
spec_plot <- spec_long[spec_long$guild_group %in% c("coprophilous","plant_associated"), ]
spec_plot$guild_group <- factor(spec_plot$guild_group, levels=c("coprophilous","plant_associated"))
spec_plot$part <- factor(spec_plot$part, levels = c("Abundance given presence", "Occurrence (detection)"))
p_spec <- ggplot(spec_plot, aes(guild_group, hhi, colour=guild_group)) +
  geom_boxplot(outlier.shape=NA, width=0.5, colour="grey50") +
  geom_jitter(width=0.12, height=0, size=3, alpha=0.85) +
  geom_hline(yintercept = 1/kp, linetype="dashed", colour="grey60") +
  facet_wrap(~ part) +
  scale_colour_manual(values=c(coprophilous="#0072B2", plant_associated="#E69F00"),
                      guide="none") +
  labs(title="H3: plant-association specificity by guild class",
       subtitle="Preregistered direction: coprophilous expected MORE diffuse (lower HHI)",
       x=NULL, y="Specificity index (HHI of |plant slopes|)",
       caption=sprintf(paste0("Dashed line = maximally-diffuse baseline (1/k = %.2f). Points = per-OTU posterior medians.\n",
                              "Uncertainty-propagated P(copro more diffuse): abundance %.2f, occurrence %.2f (FUNGuild grouping)."),
                       1/kp, h3_contrast$P_copro_lower[h3_contrast$part == "abundance" & grepl("FUNGuild", h3_contrast$grouping)],
                       h3_contrast$P_copro_lower[h3_contrast$part == "occurrence" & grepl("FUNGuild", h3_contrast$grouping)])) +
  theme_bw(base_size=12)
save_png(p_spec, "H3_specificity_contrast.png", width=9, height=5.5, dpi=800)

# ---- Stage H3 outputs for the Quarto appendix (Section 6.2) -----------------
invisible(file.copy(file.path(plot_dir, c("H3_perOTU_plant_coef.png",
                                          "H3_specificity_contrast.png")),
                    supp_fig, overwrite=TRUE))
invisible(file.copy(file.path(out_dir, c("H3_specificity_index.csv",
                                         "H3_perOTU_plant_coef.csv",
                                         "H3_specificity_contrast.csv",
                                         "H3_model_summary.csv",
                                         "H3_model_checks.csv",
                                         "H3_species_vs_genus.csv")),
                    supp_tab, overwrite=TRUE))
cat("Staged H3 figures/tables into Supplementary/figures|tables\n")

if (Sys.getenv("S6_STOP_AFTER") == "H3") quit(save = "no", status = 0)

# #############################################################################
# PART B -- PHYLOGENETIC DIVERSITY & COMMUNITY STRUCTURE (supplementary)
# May not be used in the final analysis; kept for completeness. Adapted only
# to current object names/paths and the Season/Year design -- internal logic
# preserved from the reference script.
# #############################################################################

# =============================================================================
# SECTION 4 -- PHYLOGENETIC TREE CONSTRUCTION
# Build a maximum-likelihood ITS phylogeny from the full-complexity, no-rg2
# object (alldat_full$nopool -- widest taxon universe available). Already run
# once (see tree.rds); re-runs only if the cached tree is missing.
# =============================================================================

tree_path <- "tree.rds"

if (!file.exists(tree_path)) {
  ps <- alldat_full$nopool

  # ---- Align sequences --------------------------------------------------------
  align <- AlignSeqs(DNAStringSet(refseq(ps)), anchor=NA)

  # ---- Build NJ starting tree, then optimise GTR + Gamma + Invariant sites ---
  phang_align <- phyDat(as(align, "matrix"), type="DNA")
  dm     <- dist.ml(phang_align)
  treeNJ <- NJ(dm)
  fit    <- pml(treeNJ, data=phang_align)
  fitGTR <- update(fit, k=4, inv=0.2)
  fit    <- optim.pml(fitGTR, model="GTR", optInv=TRUE, optGamma=TRUE,
                      optNni=FALSE, optBf=TRUE, optQ=TRUE, optEdge=TRUE,
                      optRooted=FALSE, rearrangement="stochastic",
                      control=pml.control(trace=0))

  tree_data <- merge_phyloseq(ps, fit$tree)
  saveRDS(tree_data, tree_path)
} else {
  cat("Loading precomputed ML tree from", tree_path, "\n")
  tree_data <- readRDS(tree_path)
}

# =============================================================================
# SECTION 5 -- iNEXT3D: PHYLOGENETIC DIVERSITY (meanPD)
# =============================================================================

ps <- tree_data    # phyloseq object with phylogenetic tree (full-complexity)

sd <- as.data.frame(sample_data(ps))
sd$Season <- factor(sd$Season, levels=c("winter","summer"))
sample_data(ps)$Season <- sd$Season

print(table(sample_data(ps)$Season, useNA="ifany"))

OTU <- as(otu_table(ps), "matrix");  if (taxa_are_rows(ps)) OTU <- t(OTU)
sd  <- as.data.frame(sample_data(ps))

inc_by_season_PD <- lapply(split(seq_len(nrow(OTU)), sd$Season), function(i){
  M  <- t(OTU[i,, drop=FALSE]);  M[] <- as.integer(M > 0)
  M[rowSums(M) > 0,, drop=FALSE]
})
inc_by_season_PD <- inc_by_season_PD[vapply(inc_by_season_PD, function(M) nrow(M)>0 & ncol(M)>0, TRUE)]

# Prepare tree: prune, deduplicate labels, root
tr    <- phy_tree(ps)
keep  <- intersect(tr$tip.label, unique(unlist(lapply(inc_by_season_PD, rownames))))
stopifnot(length(keep) >= 2)
tr2   <- keep.tip(tr, keep)
if (any(duplicated(tr2$tip.label))) tr2 <- drop.tip(tr2, which(duplicated(tr2$tip.label)))
tr2$node.label <- NULL
if (!is.rooted(tr2)) tr2 <- midpoint(tr2)

tipset          <- tr2$tip.label
inc_by_season_PD <- lapply(inc_by_season_PD, function(M) M[rownames(M) %in% tipset,, drop=FALSE])
inc_by_season_PD <- inc_by_season_PD[vapply(inc_by_season_PD, function(M) nrow(M)>0 & ncol(M)>0, TRUE)]

set.seed(1)
out_PD <- iNEXT3D(data=inc_by_season_PD, diversity="PD", q=c(0,1,2),
                  datatype="incidence_raw", nboot=500,
                  PDtree=tr2, PDtype="meanPD")

write.csv(as.data.frame(out_PD$PDAsyEst), file.path(out_dir, "PhyloSupp_iNEXT3D_PD_asymptotic.csv"),
          row.names=FALSE)

# =============================================================================
# SECTION 6 -- COMMUNITY PHYLOGENETIC STRUCTURE: NRI / NTI
# Standardised effect sizes for MPD (NRI) and MNTD (NTI) via tip shuffling.
# Canonical object per 4_data_prep.R design: alldat (non-rarefied, PCR-
# collapsed) for NRI/NTI.
# =============================================================================

ps <- alldat$nopool

# Attach pruned tree from tree_data (built in Section 4)
tr_full   <- phy_tree(tree_data)
tx_ps     <- taxa_names(ps)
tr_pruned <- keep.tip(tr_full, intersect(tx_ps, tr_full$tip.label))
if (!is.rooted(tr_pruned)) tr_pruned <- midpoint(tr_pruned)
ps <- prune_taxa(taxa_names(ps) %in% tr_pruned$tip.label, ps)
phy_tree(ps) <- tr_pruned

# Samples x taxa matrix aligned to tree
tr2  <- phy_tree(ps)
comm <- as(otu_table(ps), "matrix");  if (taxa_are_rows(ps)) comm <- t(comm)
keep_taxa <- intersect(colnames(comm), tr2$tip.label)
comm <- comm[, keep_taxa, drop=FALSE];  tr2 <- ape::keep.tip(tr2, keep_taxa)

# Drop ultra-rare taxa to stabilise null distributions
keep_taxa2 <- colSums(comm) >= 200
comm <- comm[, keep_taxa2, drop=FALSE];  tr2 <- ape::keep.tip(tr2, colnames(comm))

md <- as(sample_data(ps), "data.frame") %>%
  mutate(Season=factor(Season, levels=c("winter","summer")), Year=factor(Year))

dist_phy <- cophenetic(tr2)

set.seed(1)
mpd_aw  <- ses.mpd (comm, dist_phy, null.model="taxa.labels", runs=999, abundance.weighted=TRUE)
mntd_aw <- ses.mntd(comm, dist_phy, null.model="taxa.labels", runs=999, abundance.weighted=TRUE)
comm_pa <- 1 * (comm > 0)
mpd_pa  <- ses.mpd (comm_pa, dist_phy, null.model="taxa.labels", runs=999, abundance.weighted=FALSE)
mntd_pa <- ses.mntd(comm_pa, dist_phy, null.model="taxa.labels", runs=999, abundance.weighted=FALSE)

# Compile results
md <- as.data.frame(md)[rownames(comm),, drop=FALSE]
out <- data.frame(
  sample  = rownames(comm),
  NRI_aw  = -mpd_aw$mpd.obs.z,  NTI_aw  = -mntd_aw$mntd.obs.z,
  NRI_pa  = -mpd_pa$mpd.obs.z,  NTI_pa  = -mntd_pa$mntd.obs.z,
  stringsAsFactors=FALSE
)
rownames(out) <- out$sample
out <- cbind(out, md[rownames(out), c("Season","Year"), drop=FALSE])
out <- out[complete.cases(out[, c("NRI_aw","NTI_aw","NRI_pa","NTI_pa")]),]
out$Season <- droplevels(factor(out$Season))
out$Year   <- droplevels(factor(out$Year))

print(table(out$Season, useNA="ifany"))

# Season-level summaries
sum_season <- out %>% group_by(Season) %>%
  summarize(n=n(),
            NRI_aw_med=median(NRI_aw,na.rm=TRUE), NRI_aw_IQR=IQR(NRI_aw,na.rm=TRUE),
            NTI_aw_med=median(NTI_aw,na.rm=TRUE), NTI_aw_IQR=IQR(NTI_aw,na.rm=TRUE),
            NRI_pa_med=median(NRI_pa,na.rm=TRUE),  NRI_pa_IQR=IQR(NRI_pa,na.rm=TRUE),
            NTI_pa_med=median(NTI_pa,na.rm=TRUE),  NTI_pa_IQR=IQR(NTI_pa,na.rm=TRUE),
            .groups="drop")
print(sum_season)
write.csv(sum_season, file.path(out_dir, "PhyloSupp_NRI_NTI_season_summary.csv"), row.names=FALSE)

# Linear models: abundance-weighted NRI and NTI
m_NRI_aw <- lm(NRI_aw ~ Season + Year, data=out)
m_NTI_aw <- lm(NTI_aw ~ Season + Year, data=out)
anova(m_NRI_aw);  anova(m_NTI_aw)

# Residual diagnostics
png(file.path(plot_dir, "PhyloSupp_NTI_aw_residuals.png"), width=1800, height=1600, res=200)
par(mfrow=c(2,2), mar=c(4,4,2,1));  plot(m_NTI_aw);  par(mfrow=c(1,1))
dev.off()

# =============================================================================
# SECTION 7 -- BETA-NTI (pairwise phylogenetic turnover)
# =============================================================================

stopifnot(all(rownames(comm) %in% rownames(md)))

compute_betaNTI <- function(comm_mat, tree, abundance_weighted=TRUE, nperm=999, seed=1) {
  set.seed(seed)
  Dphy <- cophenetic(tree)
  beta_mntd_obs  <- comdistnt(comm_mat, Dphy, abundance.weighted=abundance_weighted)
  null_fun <- function(i) {
    tr_null <- tipShuffle(tree)
    comdistnt(comm_mat, cophenetic(tr_null), abundance.weighted=abundance_weighted)
  }
  null_list <- lapply(seq_len(nperm), null_fun)
  mu  <- Reduce(`+`, null_list) / nperm
  mu2 <- Reduce(`+`, lapply(null_list, function(m) m*m)) / nperm
  sdv <- sqrt(pmax(0, mu2 - mu*mu))
  (beta_mntd_obs - mu) / sdv
}

betaNTI_aw <- compute_betaNTI(comm,    tr2, abundance_weighted=TRUE,  nperm=999, seed=1)
betaNTI_pa <- compute_betaNTI(comm_pa, tr2, abundance_weighted=FALSE, nperm=999, seed=1)

# Tidy long format
# comdistnt() returns a "dist" object, not a plain matrix -- row()/col()/
# upper.tri() below require a matrix, so coerce first (as.matrix.dist keeps
# the Labels as dimnames). md_df's native `sample` column already equals its
# rownames (unlike the reference study), so join on it directly instead of
# rownames_to_column("sample"), which would collide with the existing column.
to_long <- function(mat, md_df) {
  mat <- as.matrix(mat)
  nms <- rownames(mat)
  utx <- upper.tri(mat)
  tibble(
    sample_i = nms[row(mat)[utx]],
    sample_j = nms[col(mat)[utx]],
    betaNTI  = mat[utx]
  ) %>%
    left_join(md_df %>% select(sample, Season, Year),
              by=c("sample_i"="sample")) %>%
    left_join(md_df %>% select(sample, Season, Year),
              by=c("sample_j"="sample"), suffix=c("_i","_j")) %>%
    mutate(
      same_Season = Season_i == Season_j,
      same_Year   = Year_i == Year_j,
      season_pair = paste(pmin(as.character(Season_i), as.character(Season_j)),
                          pmax(as.character(Season_i), as.character(Season_j)), sep="-")
    )
}

betaNTI_aw_long <- to_long(betaNTI_aw, md)

sum_beta <- betaNTI_aw_long %>%
  mutate(group=ifelse(same_Season,"within","between")) %>%
  group_by(group) %>%
  summarize(n_pairs=n(), median=median(betaNTI,na.rm=TRUE), IQR=IQR(betaNTI,na.rm=TRUE),
            prop_gt2=mean(betaNTI>2,na.rm=TRUE), prop_lt2=mean(betaNTI<(-2),na.rm=TRUE),
            prop_abs_lt2=mean(abs(betaNTI)<2,na.rm=TRUE), .groups="drop")
print(sum_beta)
write.csv(sum_beta, file.path(out_dir, "PhyloSupp_betaNTI_summary.csv"), row.names=FALSE)

# =============================================================================
# SECTION 8 -- UNIFRAC PERMANOVA ON PHYLOGENETIC BETA-DIVERSITY
# Canonical object per 4_data_prep.R design: alldat.rfy (rarefied) for
# UniFrac -- rebuilt here with the tree attached rather than reusing
# ps/tr2 from Sections 6-7 (those are deliberately on the non-rarefied
# `alldat` object).
# =============================================================================

ps_rfy <- alldat.rfy$nopool
tr_full_rfy   <- phy_tree(tree_data)
tr_pruned_rfy <- keep.tip(tr_full_rfy, intersect(taxa_names(ps_rfy), tr_full_rfy$tip.label))
if (!is.rooted(tr_pruned_rfy)) tr_pruned_rfy <- midpoint(tr_pruned_rfy)

ps_u <- prune_taxa(taxa_names(ps_rfy) %in% tr_pruned_rfy$tip.label, ps_rfy)
tr_pruned_rfy <- keep.tip(tr_pruned_rfy, taxa_names(ps_u))
phy_tree(ps_u) <- tr_pruned_rfy
stopifnot(!is.null(phy_tree(ps_u))); stopifnot(is.rooted(phy_tree(ps_u)))

UFw  <- UniFrac(ps_u, weighted=TRUE,  normalized=TRUE, parallel=FALSE, fast=TRUE)
UFuw <- UniFrac(ps_u, weighted=FALSE, normalized=TRUE, parallel=FALSE, fast=TRUE)
md_u <- as(sample_data(ps_u), "data.frame")
md_u$Season <- factor(md_u$Season, levels=c("winter","summer"))
md_u$Year   <- factor(md_u$Year)

set.seed(1)
per_w  <- adonis2(as.dist(UFw)  ~ Season * Year, by="terms", data=md_u, permutations=9999)
per_uw <- adonis2(as.dist(UFuw) ~ Season * Year, by="terms", data=md_u, permutations=9999)

bd_w_season  <- betadisper(as.dist(UFw),  md_u$Season);  bdw_season_a  <- anova(bd_w_season)
bd_uw_season <- betadisper(as.dist(UFuw), md_u$Season);  bduw_season_a <- anova(bd_uw_season)
bd_w_year    <- betadisper(as.dist(UFw),  md_u$Year);    bdw_year_a    <- anova(bd_w_year)
bd_uw_year   <- betadisper(as.dist(UFuw), md_u$Year);    bduw_year_a   <- anova(bd_uw_year)

per_w;  per_uw
bdw_season_a;  bduw_season_a
bdw_year_a;   bduw_year_a

write.csv(as.data.frame(per_w),  file.path(out_dir, "PhyloSupp_UniFrac_weighted_permanova.csv"))
write.csv(as.data.frame(per_uw), file.path(out_dir, "PhyloSupp_UniFrac_unweighted_permanova.csv"))
