#!/usr/bin/env Rscript

# Download and install the exact retained v1.0 fits. Sourcing this file only
# defines functions; command-line work runs only when this is the top-level file.

fit_sha256 <- function(path) {
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

fit_release_root <- function() {
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  required <- file.path(root, "provenance", c("release_assets.csv", "fit_manifest_v1.0.csv"))
  if (!all(file.exists(required))) stop("Run from the repository root.", call. = FALSE)
  root
}

parse_fit_selector <- function(args) {
  if (length(args) != 1L || !args[[1L]] %in% c("PB", "RB", "GC", "all")) {
    stop("Usage: Rscript --vanilla scripts/download_fits.R {PB|RB|GC|all}", call. = FALSE)
  }
  if (identical(args[[1L]], "all")) c("PB", "RB", "GC") else args[[1L]]
}

read_fit_release_contract <- function(root) {
  assets <- utils::read.csv(file.path(root, "provenance", "release_assets.csv"),
                            check.names = FALSE, stringsAsFactors = FALSE)
  fits <- utils::read.csv(file.path(root, "provenance", "fit_manifest_v1.0.csv"),
                          check.names = FALSE, stringsAsFactors = FALSE)
  required_assets <- c("repository", "tag", "visibility", "study", "asset_name", "bytes", "sha256")
  required_fits <- c("study", "model", "expected_relative_path", "original_bytes",
                     "original_sha256", "bundle_name", "acceptance_decision", "manuscript_primary")
  if (!all(required_assets %in% names(assets)) || !all(required_fits %in% names(fits))) {
    stop("Release contract columns are incomplete.", call. = FALSE)
  }
  if (!identical(unique(assets$tag), "v1.0") || length(unique(assets$repository)) != 1L ||
      length(unique(assets$visibility)) != 1L ||
      !unique(assets$visibility) %in% c("public", "private")) {
    stop("Release contract repository, visibility, or v1.0 tag is invalid.", call. = FALSE)
  }
  list(assets = assets, fits = fits)
}

verify_release_asset <- function(path, expected_bytes, expected_sha256) {
  if (!file.exists(path)) stop("Missing release asset: ", path, call. = FALSE)
  actual_bytes <- file.info(path)$size
  if (!identical(as.numeric(actual_bytes), as.numeric(expected_bytes))) {
    stop("Release asset size mismatch: ", basename(path), call. = FALSE)
  }
  actual_sha256 <- fit_sha256(path)
  if (!identical(actual_sha256, expected_sha256)) {
    stop("Release asset SHA-256 mismatch: ", basename(path), call. = FALSE)
  }
  invisible(path)
}

validate_fit_member_names <- function(names, expected) {
  unsafe <- grepl("\\\\", names) | grepl("^/", names) | grepl("^[A-Za-z]:", names) |
    vapply(strsplit(names, "/", fixed = TRUE), function(parts) {
      any(parts %in% c("", ".", ".."))
    }, logical(1))
  if (any(unsafe)) stop("Bundle contains an absolute or traversal path.", call. = FALSE)
  if (anyDuplicated(names)) stop("Bundle contains duplicate members.", call. = FALSE)
  if (anyDuplicated(tolower(names))) stop("Bundle contains case-colliding members.", call. = FALSE)
  if (!identical(sort(names), sort(expected))) stop("Bundle membership is not exact.", call. = FALSE)
  invisible(TRUE)
}

validate_fit_listing <- function(listing, study_fits) {
  validate_fit_member_names(listing$filename, study_fits$expected_relative_path)
  if (any(tolower(listing$type) != "file")) stop("Bundle contains a link or non-file member.", call. = FALSE)
  if (any(tolower(listing$encryption) != "none")) stop("Encrypted bundle members are not supported.", call. = FALSE)
  expected_sizes <- setNames(as.numeric(study_fits$original_bytes), study_fits$expected_relative_path)
  if (any(as.numeric(listing$uncompressed_size) != expected_sizes[listing$filename])) {
    stop("Bundle member size metadata is incorrect.", call. = FALSE)
  }
  invisible(TRUE)
}

validate_fit_bundle <- function(path, study_fits) {
  listing <- zip::zip_list(path)
  validate_fit_listing(listing, study_fits)
  invisible(listing)
}

find_gh <- function() {
  found <- Sys.which("gh")
  if (nzchar(found)) return(unname(found))
  candidates <- c("C:/Program Files/GitHub CLI/gh.exe",
                  file.path(Sys.getenv("LOCALAPPDATA"), "Programs/GitHub CLI/gh.exe"))
  candidates <- candidates[file.exists(candidates)]
  if (!length(candidates)) stop("GitHub CLI is required for this private release.", call. = FALSE)
  candidates[[1L]]
}

download_fit_asset <- function(asset_row, cache_dir) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  destination <- file.path(cache_dir, asset_row$asset_name)
  if (file.exists(destination)) {
    verify_release_asset(destination, asset_row$bytes, asset_row$sha256)
    message("Using verified cache: ", destination)
    return(destination)
  }
  if (identical(asset_row$visibility, "private")) {
    gh <- find_gh()
    status <- system2(gh, c("release", "download", asset_row$tag,
                            "--repo", asset_row$repository,
                            "--pattern", asset_row$asset_name,
                            "--dir", cache_dir))
    if (!identical(status, 0L)) stop("GitHub CLI release download failed.", call. = FALSE)
  } else {
    url <- sprintf("https://github.com/%s/releases/download/%s/%s",
                   asset_row$repository, asset_row$tag, asset_row$asset_name)
    status <- utils::download.file(url, destination, mode = "wb", quiet = FALSE)
    if (!identical(status, 0L)) stop("HTTPS release download failed.", call. = FALSE)
  }
  verify_release_asset(destination, asset_row$bytes, asset_row$sha256)
  destination
}

safe_remove_stage <- function(path, cache_dir) {
  resolved <- normalizePath(path, winslash = "/", mustWork = FALSE)
  parent <- normalizePath(cache_dir, winslash = "/", mustWork = TRUE)
  if (!startsWith(paste0(resolved, "/"), paste0(parent, "/"))) {
    stop("Refusing to remove a staging path outside the release cache.", call. = FALSE)
  }
  if (dir.exists(path)) unlink(path, recursive = TRUE, force = FALSE)
}

extract_and_verify_fits <- function(bundle, study_fits, cache_dir) {
  validate_fit_bundle(bundle, study_fits)
  stage <- tempfile(pattern = "fit-extract-", tmpdir = cache_dir)
  dir.create(stage, recursive = FALSE, showWarnings = FALSE)
  on.exit(safe_remove_stage(stage, cache_dir), add = TRUE)
  zip::unzip(bundle, files = study_fits$expected_relative_path,
             overwrite = FALSE, junkpaths = FALSE, exdir = stage)
  for (i in seq_len(nrow(study_fits))) {
    path <- file.path(stage, study_fits$expected_relative_path[[i]])
    if (!file.exists(path) || file.info(path)$size != study_fits$original_bytes[[i]] ||
        !identical(fit_sha256(path), study_fits$original_sha256[[i]])) {
      stop("Extracted fit identity failure: ", study_fits$expected_relative_path[[i]], call. = FALSE)
    }
  }
  retained <- tempfile(pattern = "verified-fits-", tmpdir = cache_dir)
  if (!file.rename(stage, retained)) stop("Could not retain verified extraction stage.", call. = FALSE)
  retained
}

install_verified_fits <- function(stage, study_fits, root) {
  actions <- character(nrow(study_fits))
  destinations <- file.path(root, study_fits$expected_relative_path)
  for (i in seq_len(nrow(study_fits))) {
    destination <- destinations[[i]]
    if (file.exists(destination)) {
      if (file.info(destination)$size != study_fits$original_bytes[[i]] ||
          !identical(fit_sha256(destination), study_fits$original_sha256[[i]])) {
        stop("Existing destination conflicts with retained fit: ", study_fits$expected_relative_path[[i]], call. = FALSE)
      }
      actions[[i]] <- "SKIP_VERIFIED"
    } else {
      actions[[i]] <- "INSTALL"
    }
  }
  installed <- character()
  tryCatch({
    for (i in which(actions == "INSTALL")) {
      source <- file.path(stage, study_fits$expected_relative_path[[i]])
      destination <- destinations[[i]]
      dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
      if (!file.copy(source, destination, overwrite = FALSE, copy.date = TRUE)) {
        stop("Failed to install fit: ", study_fits$expected_relative_path[[i]], call. = FALSE)
      }
      installed <- c(installed, destination)
    }
  }, error = function(error) {
    for (path in installed) if (file.exists(path)) unlink(path, recursive = FALSE, force = FALSE)
    stop(conditionMessage(error), call. = FALSE)
  })
  data.frame(path = study_fits$expected_relative_path, action = actions, stringsAsFactors = FALSE)
}

download_fits_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!requireNamespace("digest", quietly = TRUE)) stop("Missing required package: digest", call. = FALSE)
  if (!requireNamespace("zip", quietly = TRUE)) stop("Missing required package: zip", call. = FALSE)
  studies <- parse_fit_selector(args)
  root <- fit_release_root()
  contract <- read_fit_release_contract(root)
  cache_dir <- Sys.getenv("RESTORATION_FIT_CACHE",
                          file.path(root, "work", "release_cache", "v1.0"))
  cache_dir <- normalizePath(cache_dir, winslash = "/", mustWork = FALSE)
  selected_fits <- contract$fits[contract$fits$study %in% studies, , drop = FALSE]
  selected_assets <- contract$assets[contract$assets$study %in% studies, , drop = FALSE]
  if (nrow(selected_assets) != length(studies) ||
      !setequal(selected_assets$asset_name, unique(selected_fits$bundle_name))) {
    stop("Selected release-asset contract is incomplete.", call. = FALSE)
  }
  stages <- list()
  on.exit({
    for (stage in stages) if (dir.exists(stage)) safe_remove_stage(stage, cache_dir)
  }, add = TRUE)
  for (study in studies) {
    asset <- selected_assets[selected_assets$study == study, , drop = FALSE]
    fits <- selected_fits[selected_fits$study == study, , drop = FALSE]
    bundle <- download_fit_asset(asset[1L, ], cache_dir)
    stages[[study]] <- extract_and_verify_fits(bundle, fits, cache_dir)
  }
  # All selected bundles and all destination conflicts are validated before installation.
  for (study in studies) {
    fits <- selected_fits[selected_fits$study == study, , drop = FALSE]
    destinations <- file.path(root, fits$expected_relative_path)
    for (i in seq_len(nrow(fits))) {
      if (file.exists(destinations[[i]]) &&
          (file.info(destinations[[i]])$size != fits$original_bytes[[i]] ||
           !identical(fit_sha256(destinations[[i]]), fits$original_sha256[[i]]))) {
        stop("Existing destination conflicts with retained fit: ", fits$expected_relative_path[[i]], call. = FALSE)
      }
    }
  }
  installation_plan <- selected_fits[match(unlist(lapply(studies, function(study) {
    which(selected_fits$study == study)
  })), seq_len(nrow(selected_fits))), , drop = FALSE]
  destinations <- file.path(root, installation_plan$expected_relative_path)
  actions <- ifelse(file.exists(destinations), "SKIP_VERIFIED", "INSTALL")
  installed <- character()
  tryCatch({
    for (i in which(actions == "INSTALL")) {
      source <- file.path(stages[[installation_plan$study[[i]]]],
                          installation_plan$expected_relative_path[[i]])
      destination <- destinations[[i]]
      dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
      if (!file.copy(source, destination, overwrite = FALSE, copy.date = TRUE)) {
        stop("Failed to install fit: ", installation_plan$expected_relative_path[[i]], call. = FALSE)
      }
      installed <- c(installed, destination)
    }
  }, error = function(error) {
    for (path in installed) if (file.exists(path)) unlink(path, recursive = FALSE, force = FALSE)
    stop(conditionMessage(error), call. = FALSE)
  })
  result <- data.frame(path = installation_plan$expected_relative_path,
                       action = actions, stringsAsFactors = FALSE)
  for (i in seq_len(nrow(result))) message(result$action[[i]], ": ", result$path[[i]])
  invisible(result)
}

if (sys.nframe() == 0L) {
  status <- tryCatch({download_fits_main(); 0L}, error = function(error) {
    message("ERROR: ", conditionMessage(error)); 1L
  })
  quit(save = "no", status = status, runLast = FALSE)
}
