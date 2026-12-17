#!/usr/bin/env Rscript

if (!requireNamespace("digest", quietly = TRUE)) stop("Missing required package: digest", call. = FALSE)
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(root, "provenance", "retained_fit_index.csv"))) {
  stop("Run from the repository root.", call. = FALSE)
}
args <- commandArgs(trailingOnly = TRUE)
stamp <- format(Sys.time(), "%Y%m%dT%H%M%S")
output <- if (length(args)) args[[1L]] else file.path(root, "validation", "runs", "core", stamp, "core_validation.csv")
output <- normalizePath(output, winslash = "/", mustWork = FALSE)
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)

rows <- list()
add <- function(check, path, status, detail = "") {
  rows[[length(rows) + 1L]] <<- data.frame(check = check, path = path, status = status,
                                           detail = detail, stringsAsFactors = FALSE)
}

products <- read.csv(file.path(root, "provenance", "accepted_products.csv"),
                     check.names = FALSE, stringsAsFactors = FALSE)
for (i in seq_len(nrow(products))) {
  path <- file.path(root, products$path[[i]])
  present <- file.exists(path)
  actual <- if (present) digest::digest(file = path, algo = "sha256", serialize = FALSE) else ""
  add("accepted_product_identity", products$path[[i]],
      if (present && identical(actual, products$sha256[[i]]) && file.info(path)$size == products$bytes[[i]]) "PASS" else "FAIL",
      if (present) actual else "missing")
}

inventory_path <- file.path(root, "provenance", "source_inventory.csv")
if (file.exists(inventory_path)) {
  inventory <- read.csv(inventory_path, check.names = FALSE, stringsAsFactors = FALSE)
  for (i in seq_len(nrow(inventory))) {
    path <- file.path(root, inventory$path[[i]])
    present <- file.exists(path)
    actual <- if (present) digest::digest(file = path, algo = "sha256", serialize = FALSE) else ""
    add("source_inventory_identity", inventory$path[[i]],
        if (present && identical(actual, inventory$sha256[[i]]) && file.info(path)$size == inventory$bytes[[i]]) "PASS" else "FAIL",
        if (present) actual else "missing")
  }
}

assets <- read.csv(file.path(root, "provenance", "external_assets.csv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
for (i in seq_len(nrow(assets))) {
  path <- file.path(root, assets$expected_relative_path[[i]])
  if (!file.exists(path)) {
    add("external_fit_prerequisite", assets$expected_relative_path[[i]],
        "PREREQUISITE_MISSING",
        "install verified v1.0 release fits with: Rscript --vanilla scripts/download_fits.R all")
  } else {
    add("external_fit_size", assets$expected_relative_path[[i]],
        if (file.info(path)$size == assets$bytes[[i]]) "PASS" else "FAIL",
        paste0("expected_bytes=", assets$bytes[[i]], "; actual_bytes=", file.info(path)$size))
  }
}

result <- do.call(rbind, rows)
write.csv(result, output, row.names = FALSE, na = "", fileEncoding = "UTF-8")
if (any(result$status == "FAIL")) stop("Core validation failed; see ", output, call. = FALSE)
cat("PASS: core files verified. External-fit availability is reported separately in ", output,
    ". Full fit hashes are verified by scripts/download_fits.R.\n", sep = "")
