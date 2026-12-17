#!/usr/bin/env Rscript

if (!requireNamespace("digest", quietly = TRUE)) stop("Missing required package: digest", call. = FALSE)
if (!requireNamespace("zip", quietly = TRUE)) stop("Missing required package: zip", call. = FALSE)
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(root, "scripts", "download_fits.R"))) stop("Run from repository root.", call. = FALSE)
source(file.path(root, "scripts", "download_fits.R"))

rows <- list()
check <- function(name, value, detail = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    check = name, status = if (isTRUE(value)) "PASS" else "FAIL", detail = detail,
    stringsAsFactors = FALSE)
}
errors <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")

check("selector_rejects_invalid", errors(parse_fit_selector("invalid")))
check("selector_all_expands", identical(parse_fit_selector("all"), c("PB", "RB", "GC")))

fixture <- tempfile("download-fit-validation-")
dir.create(fixture)
on.exit(unlink(fixture, recursive = TRUE, force = FALSE), add = TRUE)
before <- list.files(fixture, recursive = TRUE, all.files = TRUE)
sys.source(file.path(root, "scripts", "download_fits.R"), envir = new.env(parent = globalenv()))
after <- list.files(fixture, recursive = TRUE, all.files = TRUE)
check("source_is_load_only", identical(before, after), "sourcing created no files")

payload_root <- file.path(fixture, "payload")
relative <- "fits/PB/fit_demo.rds"
payload <- file.path(payload_root, relative)
dir.create(dirname(payload), recursive = TRUE)
writeBin(charToRaw("small synthetic fit bytes"), payload)
payload_size <- file.info(payload)$size
payload_hash <- fit_sha256(payload)
fits <- data.frame(
  study = "PB", model = "demo", expected_relative_path = relative,
  original_bytes = payload_size, original_sha256 = payload_hash,
  bundle_name = "fixture.zip", acceptance_decision = "ACCEPT",
  manuscript_primary = FALSE, stringsAsFactors = FALSE
)
bundle <- file.path(fixture, "fixture.zip")
zip::zipr(bundle, files = relative, include_directories = FALSE,
          root = payload_root, mode = "mirror")
check("valid_bundle_passes", !errors(validate_fit_bundle(bundle, fits)))

bad_asset <- file.path(fixture, "bad-asset.bin")
writeBin(charToRaw("wrong"), bad_asset)
check("asset_hash_failure_rejected",
      errors(verify_release_asset(bad_asset, file.info(bad_asset)$size, payload_hash)))
check("traversal_member_rejected",
      errors(validate_fit_member_names("../fit_demo.rds", relative)))
check("absolute_member_rejected",
      errors(validate_fit_member_names("C:/fits/PB/fit_demo.rds", relative)))
check("duplicate_member_rejected",
      errors(validate_fit_member_names(c(relative, relative), c(relative, relative))))
check("case_collision_rejected",
      errors(validate_fit_member_names(c(relative, toupper(relative)), c(relative, toupper(relative)))))

listing <- zip::zip_list(bundle)
listing$type[[1L]] <- "symlink"
check("link_member_rejected", errors(validate_fit_listing(listing, fits)))
listing <- zip::zip_list(bundle)
listing$filename[[1L]] <- "fits/GC/fit_demo.rds"
check("wrong_study_membership_rejected", errors(validate_fit_listing(listing, fits)))

cache <- file.path(fixture, "cache")
dir.create(cache)
stage <- extract_and_verify_fits(bundle, fits, cache)
install_root <- file.path(fixture, "install-root")
dir.create(install_root)
first <- install_verified_fits(stage, fits, install_root)
destination <- file.path(install_root, relative)
first_time <- file.info(destination)$mtime
Sys.sleep(1.1)
second <- install_verified_fits(stage, fits, install_root)
second_time <- file.info(destination)$mtime
check("fresh_install_passes", identical(first$action, "INSTALL") && file.exists(destination))
check("repeat_install_skips", identical(second$action, "SKIP_VERIFIED") && identical(first_time, second_time))

conflict_root <- file.path(fixture, "conflict-root")
conflict <- file.path(conflict_root, relative)
dir.create(dirname(conflict), recursive = TRUE)
writeBin(charToRaw("conflicting preexisting bytes"), conflict)
conflict_before <- fit_sha256(conflict)
check("existing_conflict_rejected", errors(install_verified_fits(stage, fits, conflict_root)))
check("existing_conflict_preserved", identical(fit_sha256(conflict), conflict_before))

result <- do.call(rbind, rows)
output <- file.path(root, "validation", "runs", "download_fits",
                    format(Sys.time(), "%Y%m%dT%H%M%S"), "download_fits_validation.csv")
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
write.csv(result, output, row.names = FALSE, fileEncoding = "UTF-8")
print(result, row.names = FALSE)
if (any(result$status != "PASS")) stop("Fit downloader validation failed; see ", output, call. = FALSE)
cat("PASS: fit downloader validation (", nrow(result), "/", nrow(result), ").\n", sep = "")
