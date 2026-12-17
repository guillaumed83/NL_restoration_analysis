#!/usr/bin/env Rscript

# Non-JAGS doubles for the protected Spec 15A execution boundaries after path
# curation. No candidate is deserialized and no sampler is invoked.

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(root, "provenance", "retained_fit_index.csv"))) stop("Run from repository root.", call. = FALSE)
args <- commandArgs(trailingOnly = TRUE)
stamp <- format(Sys.time(), "%Y%m%dT%H%M%S")
output <- if (length(args)) args[[1L]] else file.path(root, "validation", "runs", "smoke_boundaries", stamp, "boundary_validation.csv")
output <- normalizePath(output, winslash = "/", mustWork = FALSE)
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)

env <- new.env(parent = globalenv())
sys.source(file.path(root, "scripts", "test_refit_sampling.R"), envir = env, chdir = FALSE)
register <- env$spec15_route_register()
batch <- paste0("g", format(Sys.time(), "%H%M%S"))
safe <- vapply(register$model, env$spec15_safe_model_component, character(1L))
route_run <- paste("spec15", batch, register$study, safe, sep = "_")
candidate <- file.path(root, "fits", "refit_candidates", route_run, register$study,
                       paste0("fit_", register$model, ".rds"))
for (path in candidate) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (!file.create(path)) stop("Could not create guarded empty candidate fixture.", call. = FALSE)
}
on.exit({
  for (directory in unique(dirname(dirname(candidate)))) unlink(directory, recursive = TRUE, force = TRUE)
}, add = TRUE)

manifest <- data.frame(
  batch = batch, study = register$study, model = register$model,
  route_key = paste(register$study, register$model, sep = "::"),
  route_run_id = route_run, purpose = "SPEC15_SMOKE_TEST_ONLY",
  eligible_for_production = FALSE, sampling_status = "PASS",
  candidate_path = candidate, candidate_bytes = 0,
  candidate_sha256 = rep(strrep("0", 64L), nrow(register)),
  stringsAsFactors = FALSE
)

hash_calls <- 0L; read_calls <- 0L
hash_spy <- function(path) { hash_calls <<- hash_calls + 1L; stop("hash spy reached") }
read_spy <- function(path) { read_calls <<- read_calls + 1L; stop("read spy reached") }
capture_error <- function(code) tryCatch({ force(code); "NO_ERROR" }, error = conditionMessage)

public_output_error <- capture_error(env$spec15_preflight_summary_plan(
  manifest,
  setNames(file.path(root, "outputs", c("PB", "RB", "GC")), c("PB", "RB", "GC")),
  studies = c("PB", "RB", "GC"), summary_attempt = "summaries", root = root,
  verify_candidates = TRUE, hash_fun = hash_spy, read_fun = read_spy
))
public_calls <- c(hash_calls, read_calls)

hash_calls <- 0L; read_calls <- 0L
retained_manifest <- manifest
retained_manifest$candidate_path[[1L]] <- file.path(root, "fits", "PB", "fit_M12_did_restoration.rds")
retained_error <- capture_error(env$spec15_validate_candidate_manifest(
  retained_manifest, root = root, verify_bytes = TRUE,
  hash_fun = hash_spy, read_fun = read_spy
))
retained_calls <- c(hash_calls, read_calls)

rscript <- file.path(R.home("bin"), "Rscript.exe")
driver <- file.path(root, "scripts", "test_refit_sampling.R")
load_status <- system2(rscript, c("--vanilla", shQuote(driver), "--load-only"),
                       stdout = TRUE, stderr = TRUE)
load_code <- attr(load_status, "status"); if (is.null(load_code)) load_code <- 0L
failure_status <- system2(rscript, c("--vanilla", shQuote(driver), "--study=INVALID", paste0("--run-id=", batch)),
                          stdout = TRUE, stderr = TRUE)
failure_code <- attr(failure_status, "status"); if (is.null(failure_code)) failure_code <- 0L

checks <- data.frame(
  check = c("definition_load_success", "public_output_rejected_before_io",
            "retained_fit_substitution_rejected_before_io", "cli_failure_nonzero"),
  status = c(
    if (load_code == 0L) "PASS" else "FAIL",
    if (!identical(public_output_error, "NO_ERROR") && all(public_calls == 0L)) "PASS" else "FAIL",
    if (!identical(retained_error, "NO_ERROR") && all(retained_calls == 0L)) "PASS" else "FAIL",
    if (failure_code != 0L) "PASS" else "FAIL"
  ),
  detail = c(
    paste0("exit=", load_code),
    paste0(public_output_error, "; hash_calls=", public_calls[[1L]], "; read_calls=", public_calls[[2L]]),
    paste0(retained_error, "; hash_calls=", retained_calls[[1L]], "; read_calls=", retained_calls[[2L]]),
    paste0("exit=", failure_code)
  ), stringsAsFactors = FALSE
)
write.csv(checks, output, row.names = FALSE, na = "", fileEncoding = "UTF-8")
if (any(checks$status != "PASS")) stop("Smoke-boundary validation failed; see ", output, call. = FALSE)
cat("PASS: curated smoke path retains protected-output, retained-fit substitution, definition-load, and CLI-exit boundaries.\n")
