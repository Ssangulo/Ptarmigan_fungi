# repro/check_claims.R -- do the numbers QUOTED in the appendix prose still
# match the tables they come from?  Sourced by run_checks.R and check_numbers.R
# (after scope.R).
#
# (1) Registry. claims.csv, one row per headline number:
#   id        short unique id (S4_permanova_season_R2)
#   section   appendix section (4.2)
#   file      table it comes from, relative to Supplementary/
#   expr      R expression returning ONE number; the table is bound to `d`
#             (e.g. d$R2[d$term == "Season"], or 100 * mean(d$x[d$Season == "winter"]));
#             tab("tables/other.csv") reads a second table when a claim joins two
#   digits    decimal places the prose rounds to
#   quoted    the number exactly as the prose writes it (no thousands commas)
#   snippet   a verbatim piece of the qmd containing that number
# A claim PASSES when round(value, digits) equals `quoted` AND the snippet is
# still in the qmd -- so it fails whether the data moved or the prose was edited.
# Its scope is "docs" when the snippet is visible only in the documentation build,
# else "submission" (a snippet found nowhere counts as submission, so it is not
# overlooked).
#
# (2) Sweep. Every other number in the prose and captions is matched against
# the tables at the precision it is quoted to; the leftovers go to
# unverified_numbers.csv for a human to triage (most are sample sizes,
# thresholds or literature values that need no table).

check_registry <- function(repo) {
  lines <- readLines(file.path(repo, "Supplementary/Supplementary_Appendix.qmd"), warn = FALSE,
                     encoding = "UTF-8")
  qmd <- paste(lines, collapse = "\n")
  sub_qmd <- paste(submission_view(lines), collapse = "\n")
  cl <- utils::read.csv(file.path(repo, "repro/claims.csv"), stringsAsFactors = FALSE,
                        na.strings = "", colClasses = "character")
  cache <- list()
  get_tab <- function(f) {
    if (is.null(cache[[f]])) cache[[f]] <<- utils::read.csv(file.path(repo, "Supplementary", f),
                                                           check.names = FALSE, stringsAsFactors = FALSE)
    cache[[f]]
  }
  out <- lapply(seq_len(nrow(cl)), function(i) {
    r <- cl[i, ]
    val <- tryCatch({
      d <- get_tab(r$file)
      x <- eval(parse(text = r$expr), list(d = d, tab = get_tab), globalenv())
      x <- suppressWarnings(as.numeric(gsub("[,%]", "", as.character(x))))
      if (length(x) != 1) stop(sprintf("expr returned %d values", length(x)))
      x
    }, error = function(e) structure(NA_real_, err = conditionMessage(e)))
    err <- attr(val, "err")
    dg  <- as.integer(r$digits)
    q   <- as.numeric(gsub("[,−]", "", sub("^−", "-", r$quoted)))
    # inclusive half-unit: a value exactly on a rounding boundary (often a CSV
    # that itself stores a rounded number) cannot contradict either rounding
    value_ok <- !is.na(val) && isTRUE(abs(val - q) <= 10^(-dg) / 2 + 1e-9)
    tie <- value_ok && isTRUE(abs(abs(val - q) - 10^(-dg) / 2) < 1e-9)
    snip_ok  <- !is.na(r$snippet) && grepl(r$snippet, qmd, fixed = TRUE)
    scope <- if (snip_ok && !grepl(r$snippet, sub_qmd, fixed = TRUE)) "docs" else "submission"
    data.frame(scope = scope, id = r$id, section = r$section, file = r$file, quoted = r$quoted,
               value = if (is.na(val)) NA_character_ else format(signif(val, 8)),
               value_ok = value_ok, snippet_ok = snip_ok,
               status = if (value_ok && snip_ok) "PASS" else "FAIL",
               detail = if (!is.null(err)) err else
                        if (tie && snip_ok) "rounding tie (table precision cannot resolve the last digit)" else
                        if (!value_ok) sprintf("table gives %s at %d dp", format(round(val, dg), nsmall = dg), dg) else
                        if (!snip_ok) "snippet no longer in the qmd (prose edited?)" else "")
  })
  do.call(rbind, out)
}

# ---- sweep -------------------------------------------------------------------
prose_units <- function(lines) {
  # Returns data.frame(line, section, text): prose lines outside chunks, plus
  # long string literals inside chunks (table captions).
  in_chunk <- FALSE; in_yaml <- FALSE; in_comment <- FALSE; sec <- "front"
  out <- list()
  for (i in seq_along(lines)) {
    l <- lines[i]
    if (i == 1 && l == "---") { in_yaml <- TRUE; next }
    if (in_yaml) { if (l == "---") in_yaml <- FALSE; next }
    if (grepl("^```", l)) { in_chunk <- !in_chunk && grepl("^```\\{", l); next }
    if (in_chunk) {
      s <- regmatches(l, gregexpr('"[^"]{40,}"', l))[[1]]
      if (length(s)) out[[length(out) + 1]] <- data.frame(line = i, section = sec, kind = "caption",
                                                          text = paste(s, collapse = " "))
      next
    }
    if (grepl("<!--", l)) in_comment <- TRUE
    if (in_comment) { if (grepl("-->", l)) in_comment <- FALSE; next }
    h <- regmatches(l, regexpr("^#{2,3} +(Section +)?[0-9]+(\\.[0-9]+)?", l))
    if (length(h)) sec <- sub("^#{2,3} +(Section +)?", "", h)
    if (grepl("^#|^!\\[|^:::", l) || !nzchar(trimws(l))) next
    out[[length(out) + 1]] <- data.frame(line = i, section = sec, kind = "prose", text = l)
  }
  do.call(rbind, out)
}

extract_numbers <- function(txt) {
  t <- gsub("#[0-9A-Fa-f]{6}|&#[0-9]+;", " ", txt)                 # HTML colours / entities
  t <- gsub("`[^`]*`", " ", t)                                    # inline code / filenames
  t <- gsub("\\]\\([^)]*\\)", "]", t)                              # link targets
  t <- gsub("(Sections?|§|Tables?|Figures?|Figs?\\.|Fig|Data|OTU|PC|PCoA|q|S|H|E|R|SH|lv|v)\\s?[0-9][0-9A-Za-z.–-]*", " ", t, perl = TRUE)
  t <- gsub("\\b(19|20)[0-9]{2}(-[0-9]{2}-[0-9]{2})?\\b", " ", t, perl = TRUE)  # years / dates
  t <- gsub("[a-zA-Z][0-9]+", " ", t, perl = TRUE)                 # ids like rclr0, log10, R2
  m <- regmatches(t, gregexpr("(?<![0-9.])[−-]?[0-9]{1,3}(,[0-9]{3})+(\\.[0-9]+)?|(?<![0-9.])[−-]?[0-9]+(\\.[0-9]+)?", t, perl = TRUE))[[1]]
  m
}

# Values of the SMALL tables only (summary tables, <= 60 rows). Large per-OTU
# tables hold enough numbers that almost any quoted value matches one by
# chance, so they are never used as evidence -- only as a weak hint.
table_values <- function(repo, files, max_rows = 60) {
  v <- unlist(lapply(files, function(f) {
    p <- file.path(repo, "Supplementary", f)
    if (!file.exists(p) || !grepl("\\.csv$", f)) return(NULL)
    d <- tryCatch(utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
    if (is.null(d) || nrow(d) > max_rows) return(NULL)
    unlist(lapply(d, function(x) suppressWarnings(as.numeric(gsub("[,%]", "", as.character(x))))))
  }))
  v <- v[is.finite(v)]
  unique(c(v, 100 * v))
}

# Design constants and conventions: quoted everywhere, verified once by the
# registry (sample sizes) or not numbers about the data at all.
SWEEP_CONSTANTS  <- c("52", "26", "57", "55", "109", "114", "54", "226", "1129", "1,129", "12,615",
                      "10,000", "27", "30", "60", "46", "31", "24", "19", "11", "600", "1000", "500", "999")
SWEEP_CONVENTION <- c("95", "0.95", "0.05", "2.5", "97.5", "50", "100", "0.5", "1.1", "1.01", "80",
                      "90", "0.25", "0.01", "0.001", "10", "−10", "-10", "1", "5", "0", "200")

sweep_numbers <- function(repo, registry) {
  lines <- readLines(file.path(repo, "Supplementary/Supplementary_Appendix.qmd"), warn = FALSE)
  view  <- submission_view(lines)
  pu <- prose_units(lines)
  top <- sub("\\..*$", "", pu$section)
  sec_files <- tapply(seq_len(nrow(pu)), top, function(ix) {
    rng <- range(pu$line[ix]); seg <- lines[rng[1]:rng[2]]
    unique(unlist(regmatches(seg, gregexpr("tables/[A-Za-z0-9_./-]+\\.csv", seg))))
  }, simplify = FALSE)
  pool_sec <- lapply(sec_files, function(f) table_values(repo, f))
  reg_snips <- registry$snippet
  rows <- list()
  for (k in seq_len(nrow(pu))) {
    nums <- extract_numbers(pu$text[k])
    for (s in nums) {
      n <- as.numeric(gsub("[,]", "", sub("^−", "-", s)))
      if (is.na(n)) next
      dp <- if (grepl("\\.", s)) nchar(sub("^.*\\.", "", s)) else 0
      if (dp == 0 && abs(n) < 10) next                                  # trivial small integers
      covered <- any(vapply(reg_snips, function(sn) grepl(s, sn, fixed = TRUE) &&
                              grepl(sn, pu$text[k], fixed = TRUE), logical(1)))
      pool <- pool_sec[[top[k]]]
      hint <- !is.null(pool) && any(abs(pool - n) <= 10^(-dp) / 2 + 1e-9)
      cat <- if (covered) "registry" else
             if (s %in% SWEEP_CONSTANTS) "design_constant" else
             if (s %in% SWEEP_CONVENTION) "convention" else "UNVERIFIED"
      pos <- regexpr(s, pu$text[k], fixed = TRUE)
      rows[[length(rows) + 1]] <- data.frame(
        scope = if (s %in% extract_numbers(view[pu$line[k]])) "submission" else "docs",
        line = pu$line[k], section = pu$section[k],
        kind = pu$kind[k], number = s, category = cat,
        hint = if (cat == "UNVERIFIED" && hint) "a summary table of this section holds this value" else "",
        context = substr(gsub("\\s+", " ", pu$text[k]), max(1, pos - 70), pos + 70))
    }
  }
  out <- do.call(rbind, rows)
  out[order(out$scope != "submission", out$line), ]
}
