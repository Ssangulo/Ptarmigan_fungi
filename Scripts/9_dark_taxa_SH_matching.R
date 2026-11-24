# =============================================================================
# 9_dark_taxa_SH_matching.R
# E1 (dark taxa) exploration: assign UNITE Species Hypothesis (SH) identifiers
# to the retained fungal OTUs of alldat[[1]] via the authoritative TU-NHM
# sh_matching pipeline (the service behind PlutoF / unite.ut.ee), run locally
# in a Singularity container.
#
# Motivation. DADA2 + UNITE naive-Bayes (minBoot=80) leaves a large share of
# OTUs taxonomically unresolved ("dark taxa"; operationally is.na(Genus)). The
# co-author data-check report flags that WINTER samples are dominated by these
# dark taxa -- winter's most persistent OTU, OTU1369, is unclassified below
# Class (Dothideomycetes). This script gives every retained fungal OTU a stable
# SH handle + best-hit lineage + % similarity + a present_in (matches an
# existing SH) vs new-SH (novel) status, so we can state how much of the dark
# winter community is *placeable* to a known SH versus *genuinely novel*.
#
# NB. The pipeline's per-OTU consensus file (matches_out_taxonomy.csv) is the
# same format already produced for non-fungal removal in 4_data_prep.R
# (matches_out_taxonomy_nopool.csv) -- but that step only used common_taxonomy
# and only on the unresolved subset. Here we run SHmatching on the whole
# retained fungal community AND capture the SH codes / new-SH status that step
# discarded.
#
# Requires: Scripts/9_setup_sh_matching.sh run once (builds the container +
#           UNITE SH reference UDBs under /home/daniel/Ptarmigan/sh_matching).
# Run:      conda run -n r_env Rscript Scripts/9_dark_taxa_SH_matching.R
#
# Reference: sh_matching_pub v2.0.4 (github.com/TU-NHM/sh_matching_pub).
# Cite: Abarenkov, Koljalg & Nilsson (2022) BISS 6: e93856.
# =============================================================================

suppressMessages({
  library(phyloseq)
  library(Biostrings)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

# ---- Config -----------------------------------------------------------------
sh_base   <- "/home/daniel/Ptarmigan/sh_matching"          # run cwd for the pipeline
sif       <- file.path(sh_base, "sh_matching.sif")
run_id    <- "1"                                            # must be numeric (pipeline asserts)
region    <- "its2"                                         # amplicons are ITS2-only
itsx_step <- "yes"                                          # QC via ITSx; see exclusion check below
force_rerun <- FALSE          # TRUE -> re-run the (slow) container even if outputs exist
primary_thr <- "02"          # primary SH distance threshold: 2.0% (also report 1.5%/3.0%)
report_thrs <- c("015", primary_thr, "03")

data_dir  <- "/home/daniel/Ptarmigan/trimmed/mergedPlates/"
# S9_OUT_ROOT / S9_SUPP_DIR redirect everything this script WRITES (same pattern
# as 6_diversity_analyses.R's S6_OUT_ROOT / S6_SUPP_DIR); defaults unchanged.
# When redirected, the query fasta and the unzip scratch go under
# S9_OUT_ROOT/sh_matching and dark_taxa_SH.rds under S9_OUT_ROOT; the container
# output (outdata/source_1.zip) is still READ from sh_base.
S9_REDIRECTED <- nzchar(Sys.getenv("S9_OUT_ROOT"))
OUT_ROOT  <- Sys.getenv("S9_OUT_ROOT", "/home/daniel/Ptarmigan")
SUPP_DIR  <- Sys.getenv("S9_SUPP_DIR", "/home/daniel/Ptarmigan/Scripts_server/Supplementary")
work_base <- if (S9_REDIRECTED) file.path(OUT_ROOT, "sh_matching") else sh_base
rds_dir   <- if (S9_REDIRECTED) OUT_ROOT else data_dir
out_dir   <- file.path(OUT_ROOT, "models")
plot_dir  <- file.path(OUT_ROOT, "plots")
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# Headless-server plotting guard (see 4/5 DECISIONS): standing null device so
# no base-graphics call tries to open X11; write PNGs via explicit png().
grDevices::pdf(NULL)
save_png <- function(plot_obj, filename, width, height, dpi = 300, units = "in") {
  png(file.path(plot_dir, filename), width = width, height = height, units = units, res = dpi)
  print(plot_obj); dev.off()
}

# =============================================================================
# SECTION 1 — LOAD alldat[[1]] AND EXPORT REP. SEQUENCES
# =============================================================================
load(file.path(data_dir, "eco_analysis.RData"))
ps <- alldat[[1]]                                # nopool: PCR reps collapsed, fungal-only
stopifnot(!is.null(refseq(ps)))
cat(sprintf("alldat[[1]]: %d samples x %d OTUs\n", nsamples(ps), ntaxa(ps)))

tax <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
tax$OTU_ID <- rownames(tax)
tax$is_dark <- is.na(tax$Genus)                  # E1 operational definition (is.na Genus)
cat(sprintf("Dark taxa (is.na Genus): %d / %d (%.1f%%)\n",
            sum(tax$is_dark), nrow(tax), 100 * mean(tax$is_dark)))

# Write query fasta: indata/source_<run_id>, headers = OTU IDs
indata_fa <- file.path(work_base, "indata", paste0("source_", run_id))
dir.create(dirname(indata_fa), showWarnings = FALSE, recursive = TRUE)
writeXStringSet(refseq(ps), filepath = indata_fa, format = "fasta")
cat("Wrote query fasta:", indata_fa, "(", length(refseq(ps)), "seqs )\n")

# =============================================================================
# SECTION 2 — RUN THE SH MATCHING CONTAINER
# =============================================================================
out_zip <- file.path(sh_base, "outdata", paste0("source_", run_id, ".zip"))
if (force_rerun || !file.exists(out_zip)) {
  if (S9_REDIRECTED)
    stop("container re-run requested under S9_OUT_ROOT: the pipeline reads its ",
         "query from sh_base/indata, so run it unredirected")
  stopifnot("container not built -- run Scripts/9_setup_sh_matching.sh first" =
              file.exists(sif))
  # run_pipeline.sh positional args: run_id region itsx remove_userdir vsearch usearch05
  cmd <- sprintf(
    "cd %s && singularity run %s /sh_matching/run_pipeline.sh %s %s %s no no no",
    shQuote(sh_base), shQuote(sif), run_id, region, itsx_step)
  cat("Running SH matching (this can take a while)...\n  ", cmd, "\n")
  log_path <- file.path(sh_base, sprintf("run_sh_matching_%s.log", run_id))
  status <- system2("bash", c("-c", shQuote(cmd)),
                    stdout = log_path, stderr = log_path)
  cat("Container exit status:", status, "-- log:", log_path, "\n")
  if (status != 0 || !file.exists(out_zip))
    stop("SH matching run failed; inspect ", log_path)
} else {
  cat("Reusing existing SH matching output:", out_zip,
      "\n(set force_rerun <- TRUE to regenerate)\n")
}

# =============================================================================
# SECTION 3 — PARSE SH MATCHING OUTPUT
# =============================================================================
parse_dir <- file.path(work_base, "outdata", paste0("parsed_", run_id))
unlink(parse_dir, recursive = TRUE); dir.create(parse_dir, recursive = TRUE)
utils::unzip(out_zip, exdir = parse_dir)

# 3a) Per-OTU consensus taxonomy across thresholds (seq_name = OTU ID)
tax_csv <- file.path(parse_dir, "matches", "matches_out_taxonomy.csv")
sh_tax <- read.delim(tax_csv, stringsAsFactors = FALSE, check.names = FALSE)
# columns: seq_id, seq_name, common_name_selection_status, common_taxonomy,
#          common_rank, matched_sequence, similarity_percentage
names(sh_tax)[names(sh_tax) == "seq_name"] <- "OTU_ID"
sh_tax$similarity_percentage <- suppressWarnings(as.numeric(sh_tax$similarity_percentage))
sh_tax$common_rank <- suppressWarnings(as.numeric(sh_tax$common_rank))

# 3b) SH code + status per threshold. Existing-SH hits live in
# matches_out_<thr>.csv (status "present_in"); new SHs in matches_1_out_<thr>.csv.
# Both share a fixed 9-col tab schema -> parse positionally.
read_threshold <- function(thr) {
  f_hit <- file.path(parse_dir, "matches", sprintf("matches_out_%s.csv", thr))
  f_new <- file.path(parse_dir, "matches", sprintf("matches_1_out_%s.csv", thr))
  cols  <- c("seq_id_tmp","OTU_ID","status","SH_code","SH_taxonomy",
             "compound_cl_code","compound_taxonomy","dup_id","dup_accno")
  grab <- function(f) {
    if (!file.exists(f) || length(readLines(f, n = 2)) < 2) return(NULL)
    # Data rows carry a trailing empty tab-field (one more column than the
    # header). read.delim would silently take col 1 as row.names and shift
    # every column left by one -- so read headerless with padded names for any
    # trailing field(s), then keep the 9 real columns.
    d <- read.table(f, header = FALSE, sep = "\t", quote = "", skip = 1,
                    fill = TRUE, comment.char = "", stringsAsFactors = FALSE,
                    col.names = c(cols, "extra1", "extra2"))
    if (nrow(d) == 0) return(NULL)
    d[, cols]
  }
  out <- dplyr::bind_rows(grab(f_hit), grab(f_new))
  if (is.null(out) || nrow(out) == 0) return(NULL)
  out <- out[, c("OTU_ID","status","SH_code","SH_taxonomy")]
  names(out)[-1] <- paste0(names(out)[-1], "_", thr)
  out
}
sh_thr <- Reduce(function(a, b) full_join(a, b, by = "OTU_ID"),
                 Filter(Negate(is.null), lapply(report_thrs, read_threshold)))

# 3c) ID translation table (OTU_ID <-> internal code) + ITSx-excluded seqs.
# excluded_<run_id>.txt lists INTERNAL codes (i1_Ni), so translate to OTU IDs.
names_path <- file.path(parse_dir, paste0("source_", run_id, "_names"))
id_map   <- read.delim(names_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
code2otu <- setNames(id_map$V1, id_map$V2)             # V1=OTU_ID, V2=internal code
excl_path <- file.path(parse_dir, paste0("excluded_", run_id, ".txt"))
excl_otus <- character(0)
if (file.exists(excl_path)) {
  ex <- read.delim(excl_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  excl_otus <- unique(na.omit(code2otu[ex[[1]]]))
}
cat(sprintf("ITSx-excluded (chimeric/non-ITS) OTUs: %d\n", length(excl_otus)))

# ---- Classify each OTU ------------------------------------------------------
#   placeable_existing_SH : matched a named UNITE SH (status present_in)
#   novel_new_SH          : formed a new SH / singleton within a known compound
#   no_SH_match           : no >=80% match to any UNITE SH ref (deepest dark)
#   excluded_nonITS       : dropped by ITSx as chimeric/broken/non-ITS
status_col <- paste0("status_", primary_thr)
sh <- tax %>%
  left_join(sh_tax[, c("OTU_ID","common_taxonomy","common_rank",
                       "similarity_percentage")], by = "OTU_ID") %>%
  left_join(sh_thr, by = "OTU_ID")
sh$SH_class <- dplyr::case_when(
  sh$OTU_ID %in% excl_otus                               ~ "excluded_nonITS",
  grepl("present", sh[[status_col]], ignore.case = TRUE) ~ "placeable_existing_SH",
  !is.na(sh[[status_col]])                               ~ "novel_new_SH",
  TRUE                                                   ~ "no_SH_match")
cat("\n-- SH classification (all retained OTUs) --\n"); print(table(sh$SH_class))
cat("\n-- SH classification for DARK taxa (is.na Genus) --\n")
print(table(sh$SH_class[sh$is_dark]))

# ---- 3d) PlutoF live-database upgrade (optional) ----------------------------
# The novel taxa (E1_novel_taxa_for_plutof.fasta) were re-run through the PlutoF
# web SH matching service, whose reference DB is larger/more current than the
# local container reference. OTUs that PlutoF now matches to an EXISTING named
# SH are upgraded here (novel -> placeable) with the real SH code + refreshed
# taxonomy; provenance is recorded in SH_source. IMPORTANT: PlutoF's downloadable
# matching output carries NO DOIs and does NOT mint SHs for the still-novel taxa
# -- those remain CANDIDATE new SHs pending public sequence deposition (ENA/
# GenBank) + the separate PlutoF imprint step. PlutoF's chimera flag is recorded
# only (plutof_chimera_flag), NOT acted on: it is a coverage heuristic (<=85%
# alignment) that flips run-to-run (these same OTUs passed cleanly in the
# container run), so it is treated as unreliable.
sh$SH_source <- "UNITE_container"
sh$plutof_chimera_flag <- NA
plutof_zip <- "/home/daniel/Ptarmigan/models/source_67536.zip"
if (file.exists(plutof_zip)) {
  pl_run <- sub("^.*source_([0-9]+)\\.zip$", "\\1", plutof_zip)
  pdir   <- file.path(work_base, "outdata", "plutof_parsed")
  unlink(pdir, recursive = TRUE); dir.create(pdir, recursive = TRUE)
  utils::unzip(plutof_zip, exdir = pdir)
  pcols <- c("seq_id_tmp","OTU_ID","status","SH_code","SH_taxonomy",
             "compound_cl_code","compound_taxonomy","dup_id","dup_accno")
  pf <- read.table(file.path(pdir, "matches", sprintf("matches_out_%s.csv", primary_thr)),
                   header = FALSE, sep = "\t", quote = "", skip = 1, fill = TRUE,
                   comment.char = "", stringsAsFactors = FALSE,
                   col.names = c(pcols, "extra1", "extra2"))[, pcols]
  pf_tax <- read.delim(file.path(pdir, "matches", "matches_out_taxonomy.csv"),
                       stringsAsFactors = FALSE, check.names = FALSE)
  pf_tax$common_rank <- suppressWarnings(as.numeric(pf_tax$common_rank))
  pf_tax$similarity_percentage <- suppressWarnings(as.numeric(pf_tax$similarity_percentage))
  # OTUs PlutoF places into an existing NAMED SH (real SH code)
  upg <- pf[grepl("present", pf$status) &
            grepl("^SH[0-9]+\\.[0-9]+FU$", pf$SH_code), ]
  ix  <- match(upg$OTU_ID, sh$OTU_ID); keep <- !is.na(ix)
  ix  <- ix[keep]; upg <- upg[keep, ]
  sh$SH_class[ix]                              <- "placeable_existing_SH"
  sh[[paste0("SH_code_", primary_thr)]][ix]    <- upg$SH_code
  sh$SH_source[ix]                             <- "PlutoF_live"
  tix <- match(sh$OTU_ID[ix], pf_tax$seq_name)
  ok  <- !is.na(tix)
  sh$common_taxonomy[ix][ok]        <- pf_tax$common_taxonomy[tix][ok]
  sh$common_rank[ix][ok]            <- pf_tax$common_rank[tix][ok]
  sh$similarity_percentage[ix][ok]  <- pf_tax$similarity_percentage[tix][ok]
  # Record (do not act on) PlutoF chimera flag
  pex <- read.delim(file.path(pdir, sprintf("excluded_%s.txt", pl_run)),
                    header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  pn  <- read.delim(file.path(pdir, sprintf("source_%s_names", pl_run)),
                    header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  c2o <- setNames(pn$V1, pn$V2)
  chim_otus <- unique(na.omit(c2o[pex$V1[grepl("chimeric", pex$V3, ignore.case = TRUE)]]))
  sh$plutof_chimera_flag <- sh$OTU_ID %in% chim_otus
  cat(sprintf("\nPlutoF live-DB upgrade: %d OTUs novel->existing named SH (%d dark); %d flagged chimeric (recorded, NOT excluded)\n",
              length(ix), sum(sh$is_dark[ix]), length(chim_otus)))
  cat("-- DARK taxa SH classification AFTER PlutoF upgrade --\n")
  print(table(sh$SH_class[sh$is_dark]))
}

# =============================================================================
# SECTION 4 — SEASONAL OCCUPANCY & READ SHARE (for the winter caveat)
# =============================================================================
otu <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu <- t(otu)             # -> samples x taxa
sd  <- as(sample_data(ps), "data.frame")
stopifnot(identical(rownames(otu), rownames(sd)))
rel <- sweep(otu, 1, rowSums(otu), "/")          # per-sample relative abundance

season_stats <- function(season) {
  idx <- which(sd$Season == season)
  data.frame(
    OTU_ID   = colnames(otu),
    occ      = colSums(otu[idx, , drop = FALSE] > 0),          # n samples present
    n_season = length(idx),
    mean_share = colMeans(rel[idx, , drop = FALSE]),           # mean rel. abundance
    stringsAsFactors = FALSE)
}
w <- season_stats("winter"); s <- season_stats("summer")
occ <- data.frame(
  OTU_ID = w$OTU_ID,
  winter_occ = w$occ, winter_n = w$n_season, winter_mean_share = w$mean_share,
  summer_occ = s$occ, summer_n = s$n_season, summer_mean_share = s$mean_share)

sh <- left_join(sh, occ, by = "OTU_ID")

# ---- 4b) Per-sample read share by SH stratum (main-text Fig. 4A) -------------
# Sections 5a/5b count OTUs and report per-OTU season means; the main figure also
# needs the READ-weighted view per sample, so the seasonal claim ("dark, largely
# candidate-novel lineages dominate winter dung") can be shown and tested rather
# than asserted. Strata collapse no_SH_match together with excluded_nonITS: both
# mean "no UNITE reference within 80% identity was established for this OTU", and
# the figure draws them as one bar (see the appendix Section 10.5 caption).
sh_stratum <- c(placeable_existing_SH = "Dark: placeable",
                novel_new_SH          = "Dark: candidate novel",
                no_SH_match           = "Dark: no reference <80%",
                excluded_nonITS       = "Dark: no reference <80%")
STRATA <- c("Named", "Dark: placeable", "Dark: candidate novel",
            "Dark: no reference <80%")
# rel is samples x taxa; sh carries the tax_table's row order, which need not
# match, so index by OTU_ID rather than assuming alignment.
ix <- match(colnames(rel), sh$OTU_ID)
stopifnot(!anyNA(ix))
stratum <- factor(ifelse(sh$is_dark[ix], unname(sh_stratum[sh$SH_class[ix]]), "Named"),
                  levels = STRATA)
stopifnot(!anyNA(stratum))

# rowsum() aggregates over the TAXA margin, so transpose in and out.
share_mat <- t(rowsum(t(rel), stratum))[, STRATA, drop = FALSE]
stopifnot(all(abs(rowSums(share_mat) - 1) < 1e-10))

readshare <- data.frame(
  sample     = rep(rownames(share_mat), times = length(STRATA)),
  Season     = rep(sd$Season, times = length(STRATA)),
  stratum    = factor(rep(STRATA, each = nrow(share_mat)), levels = STRATA),
  read_share = as.vector(share_mat),
  stringsAsFactors = FALSE)
write.csv(readshare, file.path(out_dir, "E1_SH_readshare_by_sample.csv"),
          row.names = FALSE)

cat("\n-- Mean per-sample read share by SH stratum (%) --\n")
print(round(100 * t(sapply(STRATA, function(k)
  tapply(share_mat[, k], sd$Season, mean))), 2))
cat(sprintf("Dark total: winter %.1f%%, summer %.1f%%\n",
            100 * mean(rowSums(share_mat[sd$Season == "winter", -1, drop = FALSE])),
            100 * mean(rowSums(share_mat[sd$Season == "summer", -1, drop = FALSE]))))
cat(sprintf("Candidate-novel share, winter vs summer: Wilcoxon p = %.3g\n",
            wilcox.test(share_mat[, "Dark: candidate novel"] ~ sd$Season)$p.value))

# ---- Citable UNITE identifier for placeable OTUs ----------------------------
# Each existing UNITE SH has a stable page https://unite.ut.ee/sh/<SH_code>
# carrying the taxon name and the SH's formal DOI. NB the DOI is a Taxon-
# Hypothesis id (e.g. 10.15156/BIO/TH106574) that is NOT derivable from the SH
# code, so we link the resolvable SH page rather than fabricate a DOI. Novel /
# no-match OTUs carry a LOCAL cluster id (e.g. "104"), not a real SH code, so
# they get NA -- candidate new SHs whose DOI is only minted if imprinted via
# PlutoF (see the export in Section 5e).
sh_code_primary <- sh[[paste0("SH_code_", primary_thr)]]
is_real_sh <- grepl("^SH[0-9]+\\.[0-9]+FU$", sh_code_primary)
sh$SH_URL <- ifelse(is_real_sh,
                    paste0("https://unite.ut.ee/sh/", sh_code_primary),
                    NA_character_)
cat(sprintf("UNITE SH page links set for %d placeable OTUs\n", sum(is_real_sh)))

# Sanity check vs the data-check report's OTU1369 figures (~20/26 winter, 11.2%)
o1369 <- sh[sh$OTU_ID == "OTU1369", ]
if (nrow(o1369) == 1)
  cat(sprintf("\nOTU1369 check: winter %d/%d (%.1f%% mean share), summer %d/%d (%.1f%%); SH=%s [%s], %.1f%% id\n",
              o1369$winter_occ, o1369$winter_n, 100*o1369$winter_mean_share,
              o1369$summer_occ, o1369$summer_n, 100*o1369$summer_mean_share,
              o1369[[paste0("SH_code_", primary_thr)]], o1369$SH_class,
              o1369$similarity_percentage))

# =============================================================================
# SECTION 5 — E1 SUMMARIES & THE WINTER-CAVEAT ANSWER
# =============================================================================
# 5a) SH-assignment rates among dark taxa
dark <- sh[sh$is_dark, ]
assign_summary <- dark %>%
  summarise(
    n_dark               = n(),
    placeable_existing_SH = sum(SH_class == "placeable_existing_SH"),
    novel_new_SH          = sum(SH_class == "novel_new_SH"),
    excluded_nonITS       = sum(SH_class == "excluded_nonITS"),
    no_SH_match           = sum(SH_class == "no_SH_match"),
    gained_finer_lineage  = sum(!is.na(common_rank) & common_rank > 5, na.rm = TRUE),
    median_similarity     = median(similarity_percentage, na.rm = TRUE))
cat("\n-- E1: dark-taxa SH assignment summary --\n"); print(assign_summary)
write.csv(assign_summary, file.path(out_dir, "E1_SH_assignment_summary.csv"),
          row.names = FALSE)

# 5b) Winter-dominant dark taxa (ranked by winter mean share), with SH info
winter_dark <- dark %>%
  arrange(desc(winter_mean_share)) %>%
  transmute(OTU_ID, Class, Order,
            SH_code = .data[[paste0("SH_code_", primary_thr)]], SH_URL,
            SH_class, SH_source, SH_common_taxonomy = common_taxonomy,
            similarity_percentage,
            winter_occ, winter_n, winter_mean_share,
            summer_occ, summer_n, summer_mean_share) %>%
  head(30)
cat("\n-- E1: top winter-dominant dark taxa --\n"); print(head(winter_dark, 12))
write.csv(winter_dark, file.path(out_dir, "E1_winter_dominant_dark_taxa_SH.csv"),
          row.names = FALSE)

# 5c) Full per-OTU SH table (the deliverable)
sh_out <- sh %>%
  select(OTU_ID, Kingdom, Phylum, Class, Order, Family, Genus, Species, is_dark,
         SH_class, SH_source, SH_URL, plutof_chimera_flag, common_taxonomy,
         common_rank, similarity_percentage,
         dplyr::starts_with("SH_code_"), dplyr::starts_with("status_"),
         winter_occ, winter_mean_share, summer_occ, summer_mean_share)
write.csv(sh_out, file.path(out_dir, "dark_taxa_SH_matching.csv"), row.names = FALSE)
saveRDS(sh_out, file.path(rds_dir, "dark_taxa_SH.rds"))

# 5d) The winter-caveat answer: per winter sample, what fraction of dark-taxon
#     reads is SH-placeable vs novel vs unresolved.
dark_ids   <- sh$OTU_ID[sh$is_dark]
place_ids  <- sh$OTU_ID[sh$is_dark & sh$SH_class == "placeable_existing_SH"]
winter_ids <- rownames(otu)[sd$Season == "winter"]
frac_tbl <- do.call(rbind, lapply(winter_ids, function(s) {
  tot  <- sum(otu[s, ]); dk <- sum(otu[s, dark_ids])
  plc  <- sum(otu[s, place_ids])
  data.frame(sample = s,
             dark_read_frac      = dk / tot,
             dark_placeable_frac = if (dk > 0) plc / dk else NA_real_)
}))
cat(sprintf("\n-- Winter caveat: dark reads = %.1f%% of winter reads on average;\n   of those, %.1f%% are placeable to an existing UNITE SH --\n",
            100 * mean(frac_tbl$dark_read_frac),
            100 * mean(frac_tbl$dark_placeable_frac, na.rm = TRUE)))
write.csv(frac_tbl, file.path(out_dir, "E1_winter_dark_placeable_fraction.csv"),
          row.names = FALSE)

# 5e) PlutoF export for the NOVEL taxa (candidate new SHs). Placeable OTUs
# already have DOIs (SH_DOI); novel taxa get a DOI only if imprinted via the
# PlutoF web platform. Export their sequences + metadata + instructions so the
# imprint can be done manually when desired.
novel_ids <- sh$OTU_ID[sh$SH_class %in% c("novel_new_SH", "no_SH_match")]
writeXStringSet(refseq(ps)[novel_ids],
                file.path(out_dir, "E1_novel_taxa_for_plutof.fasta"),
                format = "fasta")
novel_meta <- sh %>%
  filter(OTU_ID %in% novel_ids) %>%
  transmute(OTU_ID, is_dark, SH_class,
            best_hit_lineage = common_taxonomy, similarity_percentage,
            winter_occ, winter_mean_share, summer_occ, summer_mean_share)
write.csv(novel_meta, file.path(out_dir, "E1_novel_taxa_metadata.csv"),
          row.names = FALSE)
cat(sprintf("Exported %d novel/no-match OTUs for optional PlutoF DOI minting\n",
            length(novel_ids)))
writeLines(c(
  "# Minting UNITE DOIs for the novel ptarmigan dark taxa (E1)",
  "",
  "Existing-SH matches already resolve to a stable UNITE SH page (SH_URL column",
  "in `dark_taxa_SH_matching.csv`, `https://unite.ut.ee/sh/<SH_code>`) that carries",
  "the taxon name and the SH's formal DOI. Novel taxa (`SH_class` = novel_new_SH /",
  "no_SH_match) form candidate new SHs and receive a DOI only if imprinted into",
  "UNITE via PlutoF. Manual steps:",
  "",
  "1. Log in at https://plutof.ut.ee (free account).",
  "2. Open the SH matching / 'Add sequences to UNITE' workbench.",
  "3. Upload `E1_novel_taxa_for_plutof.fasta` (marker region: ITS2).",
  "4. Review the proposed new SHs and imprint them (public or personal) to mint",
  "   DOIs for the candidate new species hypotheses.",
  "5. Download the returned `matches_out_*` files; dropping them into",
  "   `sh_matching/outdata/parsed_1/` lets the parser in 9_dark_taxa_SH_matching.R",
  "   ingest the minted SH codes/DOIs.",
  "",
  "Companion metadata: `E1_novel_taxa_metadata.csv`."
), file.path(out_dir, "E1_plutof_instructions.md"))

# =============================================================================
# SECTION 6 — PLOTS
# =============================================================================
# 6a) SH % similarity: dark vs named OTUs
p_sim <- ggplot(sh[!is.na(sh$similarity_percentage), ],
                aes(x = similarity_percentage, fill = is_dark)) +
  geom_histogram(binwidth = 1, position = "identity", alpha = 0.6) +
  scale_fill_manual(values = c(`FALSE` = "grey50", `TRUE` = "firebrick"),
                    labels = c("named (Genus known)", "dark (is.na Genus)"),
                    name = NULL) +
  labs(x = "Best-hit similarity to UNITE SH (%)", y = "OTUs",
       title = "SH-match similarity: dark vs named OTUs") +
  theme_bw()
save_png(p_sim, "E1_SH_similarity_hist.png", width = 7, height = 4.5)

# 6b) Dark-taxa SH class breakdown
p_cls <- ggplot(dark, aes(x = SH_class, fill = SH_class)) +
  geom_bar() + coord_flip() + guides(fill = "none") +
  labs(x = NULL, y = "dark OTUs", title = "E1 dark taxa: placeable vs novel SH") +
  theme_bw()
save_png(p_cls, "E1_dark_taxa_novel_vs_placeable.png", width = 7, height = 4)

# =============================================================================
# SECTION 7 — STAGE OUTPUTS FOR THE QUARTO APPENDIX
# =============================================================================
# Supplementary_Appendix.qmd reads committed copies from Supplementary/figures|
# tables via relative paths -- keep them in sync on every run.
supp_fig <- file.path(SUPP_DIR, "figures")
supp_tab <- file.path(SUPP_DIR, "tables")
invisible(file.copy(file.path(plot_dir, c("E1_SH_similarity_hist.png",
                                          "E1_dark_taxa_novel_vs_placeable.png")),
                    supp_fig, overwrite = TRUE))
# dark_taxa_SH_matching.csv is staged too: it is the per-OTU source main-text
# Fig. 4 (appendix Section 10.3; Fig. 5 when written) uses as its drift guard. The three E1_* files
# below serve its panels: assignment_summary + the per-OTU table for A,
# readshare_by_sample (Section 4b) for B, winter_dominant for C.
invisible(file.copy(file.path(out_dir, c("E1_SH_assignment_summary.csv",
                                         "E1_SH_readshare_by_sample.csv",
                                         "E1_winter_dominant_dark_taxa_SH.csv",
                                         "dark_taxa_SH_matching.csv")),
                    supp_tab, overwrite = TRUE))
cat("Staged E1 figures/tables into Supplementary/figures|tables\n")

cat("\nDone. Tables ->", out_dir, "| plots ->", plot_dir, "\n")
