#!/usr/bin/env Rscript

# Exact-byte and parsed-value comparison for two CSV trees. This validator is
# reusable and writes only to an explicitly supplied result path.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript --vanilla validation/compare_csv_trees.R <expected-dir> <observed-dir> <result.csv>",
       call. = FALSE)
}
expected_root <- normalizePath(args[[1L]], winslash = "/", mustWork = TRUE)
observed_root <- normalizePath(args[[2L]], winslash = "/", mustWork = TRUE)
result_path <- normalizePath(args[[3L]], winslash = "/", mustWork = FALSE)
dir.create(dirname(result_path), recursive = TRUE, showWarnings = FALSE)

relative_csvs <- function(root) {
  paths <- list.files(root, pattern = "[.]csv$", recursive = TRUE,
                      full.names = TRUE, all.files = FALSE)
  sort(substring(normalizePath(paths, winslash = "/"), nchar(root) + 2L))
}
expected_members <- relative_csvs(expected_root)
observed_members <- relative_csvs(observed_root)
members <- sort(unique(c(expected_members, observed_members)))

same_values <- function(left, right) {
  if (!identical(names(left), names(right)) || nrow(left) != nrow(right)) return(FALSE)
  for (name in names(left)) {
    a <- left[[name]]; b <- right[[name]]
    if (!identical(is.na(a), is.na(b))) return(FALSE)
    keep <- !is.na(a)
    if (is.numeric(a) && is.numeric(b)) {
      if (!isTRUE(all.equal(a[keep], b[keep], tolerance = 0, check.attributes = FALSE))) return(FALSE)
    } else if (!identical(as.character(a[keep]), as.character(b[keep]))) return(FALSE)
  }
  TRUE
}

rows <- lapply(members, function(member) {
  expected <- file.path(expected_root, member)
  observed <- file.path(observed_root, member)
  membership <- file.exists(expected) && file.exists(observed)
  byte_identity <- membership && identical(readBin(expected, "raw", file.info(expected)$size),
                                           readBin(observed, "raw", file.info(observed)$size))
  value_identity <- FALSE
  detail <- ""
  if (membership) {
    parsed <- tryCatch({
      a <- read.csv(expected, check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = c("NA", ""), encoding = "UTF-8")
      b <- read.csv(observed, check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = c("NA", ""), encoding = "UTF-8")
      value_identity <- same_values(a, b)
      TRUE
    }, error = function(error) { detail <<- conditionMessage(error); FALSE })
    if (!parsed && !nzchar(detail)) detail <- "CSV parse failed"
  } else detail <- "member missing on one side"
  data.frame(path = member, membership = membership, byte_identity = byte_identity,
             scientific_value_identity = value_identity,
             status = if (membership && byte_identity && value_identity) "PASS" else "FAIL",
             detail = detail, stringsAsFactors = FALSE)
})
result <- do.call(rbind, rows)
write.csv(result, result_path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
if (!identical(expected_members, observed_members) || any(result$status != "PASS")) {
  stop("CSV tree comparison failed; see ", result_path, call. = FALSE)
}
cat("PASS: ", nrow(result), " CSV files are byte- and value-identical.\n", sep = "")
