# repro/run_checks.R -- run the three checks for one reproducibility run and
# write <log>/summary.md.  The verdict rests on the SUBMISSION appendix (scope.R);
# findings that touch only the documentation build are listed separately.  Called at the end of run_repro.sh, or on its own via
# `run_repro.sh checks <RUN_ID>`.
# Usage: Rscript run_checks.R <repo> <log_dir> <sandbox_dir>
args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(args[1]); log <- args[2]; sandbox <- args[3]
here <- file.path(repo, "repro")
for (f in c("scope.R", "compare_outputs.R", "check_manifest.R", "check_claims.R")) source(file.path(here, f))

mode      <- readLines(file.path(log, ".mode"))
run_start <- as.POSIXct(as.numeric(readLines(file.path(log, ".run_start_epoch"))), origin = "1970-01-01")
tol       <- if (mode == "cold") 0.05 else 1e-8     # cold: flag, then judge against MC error by hand

steps <- utils::read.delim(file.path(log, "steps.tsv"), stringsAsFactors = FALSE)
cmp   <- compare_outputs(repo, sandbox, run_start, tol)
man   <- check_manifest(repo, cmp)
# scope of each compared file = the scope check_manifest gave it (not listed: submission)
docs_files <- unique(basename(man$file[man$scope == "docs"]))
cmp$scope  <- ifelse(basename(cmp$file) %in% docs_files, "docs", "submission")
utils::write.csv(cmp, file.path(log, "diff_outputs.csv"), row.names = FALSE)
utils::write.csv(man, file.path(log, "manifest_check.csv"), row.names = FALSE)
reg   <- check_registry(repo)
utils::write.csv(reg, file.path(log, "claims_result.csv"), row.names = FALSE)
sw    <- sweep_numbers(repo, utils::read.csv(file.path(here, "claims.csv"), stringsAsFactors = FALSE))
utils::write.csv(sw[sw$category == "UNVERIFIED", ], file.path(log, "unverified_numbers.csv"), row.names = FALSE)
utils::write.csv(sw, file.path(log, "sweep_all_numbers.csv"), row.names = FALSE)
wsc <- file.path(log, "workspace_compare.csv")
ws  <- if (file.exists(wsc)) utils::read.csv(wsc, stringsAsFactors = FALSE) else NULL

# ---- summary.md ---------------------------------------------------------------
md <- character(0); w <- function(...) md <<- c(md, paste0(...))
tbl <- function(d) {
  if (is.null(d) || !nrow(d)) return(w("_none_\n"))
  d[] <- lapply(d, function(x) gsub("\\|", "/", as.character(x)))
  w("| ", paste(names(d), collapse = " | "), " |")
  w("|", paste(rep("---", ncol(d)), collapse = "|"), "|")
  for (i in seq_len(nrow(d))) w("| ", paste(d[i, ], collapse = " | "), " |")
  w("")
}
env <- readLines(file.path(log, "env.txt"), warn = FALSE)
ok_out  <- c("identical", "same_values", "same_pixels", "same_content", "within_tol", "NO_CANONICAL")
# Script outputs that are not appendix files are compared with the canonical models/
# copies for information only: those copies can be legitimately stale.
bad_out  <- cmp[!cmp$status %in% ok_out & cmp$set != "sandbox_vs_canonical", ]
info_out <- cmp[!cmp$status %in% ok_out & cmp$set == "sandbox_vs_canonical", ]
fail_steps <- steps[steps$status != "PASS", ]
fail_man   <- man[man$status == "FAIL", ]
fail_reg   <- reg[reg$status == "FAIL", ]
is_docs    <- function(d) d[d$scope == "docs", names(d) != "scope"]
is_sub     <- function(d) d[d$scope == "submission", names(d) != "scope"]
gate_ok    <- !is.null(ws) && all(ws$status[ws$role == "GATE"] == "PASS")

verdict <- if (!nrow(fail_steps) && !nrow(is_sub(bad_out)) && !nrow(is_sub(fail_man)) && !nrow(is_sub(fail_reg)) && gate_ok)
  "PASS" else "FINDINGS -- see below"
w("# Reproducibility run `", basename(log), "`\n")
w("**Submission appendix: ", verdict, "**\n")
app  <- cmp[cmp$set == "appendix", ]
line <- function(s) sprintf("%d of %d files unchanged, %d of %d quoted numbers match their table",
  sum(app$scope == s & app$status %in% ok_out), sum(app$scope == s),
  sum(reg$scope == s & reg$status == "PASS"), sum(reg$scope == s))
w("- submission appendix and main-text figures: ", line("submission"))
w("- documentation build only (does not affect the verdict): ", line("docs"))
w("- mode: `", mode, "` (", if (mode == "cached") "fitted models reused as copies; everything downstream of a fit regenerated" else
  "every model refitted from scratch", ")")
w("- ", grep("^git commit", env, value = TRUE), "  ")
w("- ", grep("^run date", env, value = TRUE), "  ")
w("- sandbox: `", sandbox, "`\n")
w("Scripts 1-3 are not re-run; their outputs are pinned in `inputs.sha256`.\n")

w("## 1. Steps\n"); tbl(steps)
w("## 2. Script 4 workspace gate\n")
if (is.null(ws)) w("_not run_\n") else {
  w(if (gate_ok) "PASS -- a fresh `4_data_prep.R` rebuilds `alldat`, `alldat.rfy`, `alldat_full` and `alldat_rg2_sensitivity` exactly.\n"
    else "**FAIL** -- see `workspace_compare.csv`.\n")
  tbl(ws[ws$role != "other" | !ws$status %in% c("PASS"), ][, c("object", "role", "status", "detail")])
}
w("## 3. Outputs vs committed / canonical\n")
w("Counts by comparison set and status:\n")
tbl(as.data.frame(table(set = cmp$set, status = cmp$status), stringsAsFactors = FALSE)[
  as.data.frame(table(cmp$set, cmp$status))$Freq > 0, ])
w("Submission files (and script copies of them) not identical or equal in value / pixels:\n"); tbl(is_sub(bad_out))
w("For information -- script outputs that differ from the canonical models/ copy of the same name (does not affect the verdict):\n"); tbl(info_out)
w("## 4. Manifest\n")
tbl(as.data.frame(table(check = man$check, status = man$status), stringsAsFactors = FALSE)[
  as.data.frame(table(man$check, man$status))$Freq > 0, ])
w("Failures and exceptions:\n"); tbl(is_sub(man[man$status %in% c("FAIL", "EXCEPTION"), ]))
w("## 5. Quoted numbers\n")
w(sprintf("Submission appendix: %d of %d registered numbers pass.\n", sum(reg$scope == "submission" & reg$status == "PASS"),
          sum(reg$scope == "submission")))
tbl(is_sub(fail_reg))
sw_sub <- sw[sw$scope == "submission", ]
w(sprintf("Sweep of every number in the submission's prose and captions (%d): ", nrow(sw_sub)),
  paste(sprintf("%s %d", names(table(sw_sub$category)), table(sw_sub$category)), collapse = ", "),
  ". Only the registry verifies a number. UNVERIFIED ones are listed in `unverified_numbers.csv`: quoted in the prose but tied to no table -- each is either worth adding to the registry (and, if no table stores it yet, to a table) or legitimately table-free (literature values, settings, dates).\n")
w("## 6. Documentation build only (does not affect the verdict)\n")
w("Files and quoted numbers that only the documentation build shows, plus tracked files shown in neither build: ", line("docs"), ".\n")
w("Files that differ:\n"); tbl(is_docs(bad_out))
w("Manifest failures and exceptions:\n"); tbl(is_docs(man[man$status %in% c("FAIL", "EXCEPTION"), ]))
w("Quoted numbers that fail:\n"); tbl(is_docs(fail_reg))
writeLines(md, file.path(log, "summary.md"))
cat(md, sep = "\n")
quit(status = if (verdict == "PASS") 0 else 1)
