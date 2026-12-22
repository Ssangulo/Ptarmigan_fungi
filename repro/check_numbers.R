# repro/check_numbers.R -- do the numbers quoted in the appendix match the
# committed tables? Needs only this repository and base R (no server data, no
# extra packages), takes seconds and writes nothing.
#
# Usage: Rscript repro/check_numbers.R      (from anywhere in the repository)
# Exit status 1 if a number quoted in the submission appendix fails.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(here, "scope.R")); source(file.path(here, "check_claims.R"))

reg <- check_registry(dirname(here))
for (s in c("submission", "docs")) {
  r <- reg[reg$scope == s, ]
  cat(sprintf("%-26s %d of %d quoted numbers match their table\n",
              c(submission = "Submission appendix:", docs = "Documentation build only:")[[s]],
              sum(r$status == "PASS"), nrow(r)))
}
bad <- reg[reg$status == "FAIL", c("scope", "id", "file", "quoted", "detail")]
if (nrow(bad)) print(bad, row.names = FALSE)
quit(status = if (any(bad$scope == "submission")) 1 else 0)
