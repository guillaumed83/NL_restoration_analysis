#!/usr/bin/env Rscript

# Fit-free identity validation for all 16 retained preparation routes. No JAGS
# package is loaded and no compilation, adaptation, updating, or sampling occurs.

if (!requireNamespace("digest", quietly = TRUE)) stop("Missing required package: digest", call. = FALSE)
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(root, "provenance", "retained_fit_index.csv"))) stop("Run from repository root.", call. = FALSE)
args <- commandArgs(trailingOnly = TRUE)
stamp <- format(Sys.time(), "%Y%m%dT%H%M%S")
output <- if (length(args)) args[[1L]] else file.path(root, "validation", "runs", "preparation", stamp, "preparation_validation.csv")
output <- normalizePath(output, winslash = "/", mustWork = FALSE)
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)

env <- new.env(parent = globalenv())
for (name in c("refit_PB.R", "refit_RB.R", "refit_GC.R")) {
  sys.source(file.path(root, "scripts", name), envir = env, chdir = FALSE)
}
sets <- list(PB = env$prepare_refit_PB(), RB = env$prepare_refit_RB(), GC = env$prepare_refit_GC())
prepared <- unlist(sets, recursive = FALSE)
names(prepared) <- unlist(lapply(names(sets), function(study) paste(study, names(sets[[study]]), sep = "::")))

contract_root <- file.path(root, "provenance", "contracts", "refit_preparation")
config <- read.csv(file.path(contract_root, "retained_model_configuration_map.csv"), check.names = FALSE, stringsAsFactors = FALSE)
initialization <- read.csv(file.path(contract_root, "retained_initialization_comparison.csv"), check.names = FALSE, stringsAsFactors = FALSE)
identity <- read.csv(file.path(contract_root, "model_identity_checks.csv"), check.names = FALSE, stringsAsFactors = FALSE)
key <- function(x) paste(x$study, x$model, sep = "::")
expected <- key(config)
if (length(prepared) != 16L || !setequal(names(prepared), expected)) stop("Prepared route set differs from the 16-route contract.", call. = FALSE)

result <- do.call(rbind, lapply(expected, function(route) {
  x <- prepared[[route]]
  cfg <- config[match(route, expected), , drop = FALSE]
  init <- initialization[match(route, key(initialization)), , drop = FALSE]
  ident <- identity[match(route, key(identity)), , drop = FALSE]
  seeds <- vapply(x$initial_values, function(value) as.integer(value$.RNG.seed), integer(1L))
  rngs <- vapply(x$initial_values, function(value) as.character(value$.RNG.name), character(1L))
  actual_init <- digest::digest(x$initial_values, algo = "sha256")
  checks <- c(
    corrected_frame = all(x$comparison$status == "PASS"),
    model_source_sha256 = identical(x$identity$model_sha256, ident$expected_model_sha256),
    model_text_sha256 = identical(x$identity$model_text_sha256, ident$expected_model_text_sha256),
    model_ready_sha256 = identical(x$identity$model_ready_sha256, ident$model_ready_sha256),
    initialization_sha256 = identical(actual_init, init$prepared_sha256),
    initialization_repeatable = identical(x$initial_values,
      switch(x$study, PB = env$prepare_refit_PB(x$model), RB = env$prepare_refit_RB(x$model), GC = env$prepare_refit_GC(x$model))$initial_values),
    chain_seeds = identical(paste(seeds, collapse = ";"), cfg$chain_seeds),
    chain_rng = identical(paste(rngs, collapse = ";"), cfg$chain_rng),
    monitors = identical(paste(x$monitors, collapse = ";"), cfg$monitors),
    settings = identical(c(x$config$chains, x$config$adapt, x$config$burn, x$config$iterations,
                           x$config$thin, x$config$stored_per_chain),
                         as.integer(cfg[c("chains", "adapt", "burn", "iterations", "thin", "stored_per_chain")])),
    no_jags_model = !inherits(x, "jags") && !"jags" %in% loadedNamespaces()
  )
  data.frame(study = x$study, model = x$model, check = names(checks),
             status = ifelse(checks, "PASS", "FAIL"),
             detail = ifelse(names(checks) == "initialization_sha256", actual_init, ""),
             stringsAsFactors = FALSE)
}))
write.csv(result, output, row.names = FALSE, na = "", fileEncoding = "UTF-8")
if (any(result$status != "PASS")) stop("Preparation validation failed; see ", output, call. = FALSE)
cat("PASS: all 16 retained routes match accepted preparation identities; no JAGS execution occurred.\n")
