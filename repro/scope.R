# repro/scope.R -- which parts of the appendix does the SUBMISSION build show?
#
# The .qmd renders two ways. The submission build (the default) drops everything
# wrapped in `.content-visible when-profile="docs"`, as a block (:::: {...}) or
# inline ([...]{...}). submission_view() returns the .qmd lines with that
# content blanked and the line numbers unchanged. The checks use it to sort
# every quoted number and file into
#   submission : shown in the submitted appendix -- decides the verdict
#   docs       : shown only in the documentation build -- reported, never decides

DOCS_MARK <- '{.content-visible when-profile="docs"}'

# Drop "[...]{docs}" spans from one line, matching nested brackets.
drop_inline_docs <- function(l) {
  end <- paste0("]", DOCS_MARK)
  while ((p <- regexpr(end, l, fixed = TRUE)) > 0) {
    ch <- strsplit(substr(l, 1, p), "")[[1]]
    depth <- rev(cumsum(rev((ch == "]") - (ch == "["))))
    open <- which(ch == "[" & depth == 0)
    if (!length(open)) stop("unmatched docs-only span: ", substr(l, 1, 80))
    l <- paste0(substr(l, 1, max(open) - 1), substr(l, p + nchar(end), nchar(l)))
  }
  l
}

submission_view <- function(lines) {
  docs <- logical(0)                       # one entry per open div: docs-only?
  in_code <- FALSE; hidden <- logical(length(lines))
  for (i in seq_along(lines)) {
    l <- lines[i]
    if (grepl("^\\s*```", l)) in_code <- !in_code
    else if (!in_code && grepl("^:{3,}", l)) {
      if (grepl("^:{3,}\\s*$", l)) docs <- docs[-length(docs)]
      else docs <- c(docs, grepl(DOCS_MARK, l, fixed = TRUE))
    }
    hidden[i] <- any(docs)
  }
  if (length(docs) || in_code) stop("unbalanced ::: or ``` fences in the qmd")
  lines[hidden] <- ""
  inline <- grep(paste0("]", DOCS_MARK), lines, fixed = TRUE)
  lines[inline] <- vapply(lines[inline], drop_inline_docs, character(1), USE.NAMES = FALSE)
  lines
}
