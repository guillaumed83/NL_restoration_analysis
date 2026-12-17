#!/usr/bin/env Rscript

# Spec 15 bounded short-sampling and isolated lean-summary compatibility.
# Sourcing this file only defines functions. It never samples or writes files.

spec15_root <- function() {
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "provenance", "retained_fit_index.csv"))) {
    stop("Run from the restoration-analysis project root.", call. = FALSE)
  }
  root
}

spec15_write_csv <- function(x, path) {
  utils::write.csv(
    x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8"
  )
  invisible(path)
}

spec15_relative <- function(path, root = spec15_root()) {
  normalized <- normalizePath(path, winslash = "/", mustWork = FALSE)
  prefix <- paste0(normalizePath(root, winslash = "/", mustWork = TRUE), "/")
  ifelse(
    startsWith(tolower(normalized), tolower(prefix)),
    substring(normalized, nchar(prefix) + 1L),
    normalized
  )
}

spec15_safe_run_id <- function(run_id) {
  if (length(run_id) != 1L || is.na(run_id) ||
      !grepl("^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$", run_id) ||
      grepl("..", run_id, fixed = TRUE)) {
    stop(
      "--run-id must contain only 1-64 letters, digits, underscores or hyphens, starting with a letter or digit.",
      call. = FALSE
    )
  }
  run_id
}

spec15_assert_within <- function(path, approved_root, must_be_unused = FALSE) {
  approved <- normalizePath(approved_root, winslash = "/", mustWork = FALSE)
  target <- normalizePath(path, winslash = "/", mustWork = FALSE)
  if (!startsWith(tolower(paste0(target, "/")),
                  tolower(paste0(approved, "/"))) ||
      identical(tolower(target), tolower(approved))) {
    stop("Planned destination is outside its approved root: ", target,
         call. = FALSE)
  }
  if (must_be_unused && (file.exists(target) || dir.exists(target))) {
    stop("Planned destination is not unused: ", target, call. = FALSE)
  }
  ancestor <- dirname(target)
  repeat {
    if (file.exists(ancestor) || dir.exists(ancestor)) {
      link <- Sys.readlink(ancestor)
      if (length(link) && !is.na(link) && nzchar(link)) {
        stop("Existing destination ancestor is a link/reparse target: ",
             ancestor, call. = FALSE)
      }
    }
    if (identical(tolower(ancestor), tolower(approved)) ||
        identical(dirname(ancestor), ancestor)) break
    ancestor <- dirname(ancestor)
  }
  target
}

spec15_load_interfaces <- function(root = spec15_root()) {
  env <- new.env(parent = globalenv())
  sys.source(
    file.path(root, "scripts", "check_refit_compilation.R"),
    envir = env, chdir = FALSE
  )
  env$refit_compilation_load_preparation(root)
}

spec15_routes <- function(env, root = spec15_root()) {
  compiler_env <- new.env(parent = globalenv())
  sys.source(
    file.path(root, "scripts", "check_refit_compilation.R"),
    envir = compiler_env, chdir = FALSE
  )
  compiler_env$refit_compilation_routes(env, root)
}

spec15_select_routes <- function(routes, study = "all", model = NULL) {
  if (length(study) != 1L || !study %in% c("all", "PB", "RB", "GC")) {
    stop("Unknown --study selector; use all, PB, RB or GC.", call. = FALSE)
  }
  if (!is.null(model) &&
      (length(model) != 1L || is.na(model) || !nzchar(model))) {
    stop("Specify at most one non-empty exact retained model key.",
         call. = FALSE)
  }
  if (study == "all" && !is.null(model)) {
    stop("--model requires one explicit study.", call. = FALSE)
  }
  selected <- if (study == "all") {
    routes
  } else {
    routes[routes$study == study, , drop = FALSE]
  }
  if (!is.null(model)) {
    selected <- selected[selected$model == model, , drop = FALSE]
  }
  if (!nrow(selected)) {
    stop("Unknown retained model key for selected study: ", model,
         call. = FALSE)
  }
  selected
}

spec15_safe_model_component <- function(model) {
  encoded <- gsub("[^A-Za-z0-9_-]", "_", model)
  if (!nzchar(encoded)) stop("Model key cannot be safely encoded.", call. = FALSE)
  encoded
}

spec15_build_plan <- function(run_id, selected, root = spec15_root(),
                              summary_attempt = "summaries") {
  run_id <- spec15_safe_run_id(run_id)
  if (anyDuplicated(selected[c("study", "model")])) {
    stop("Duplicate route keys in write plan.", call. = FALSE)
  }
  candidate_root <- file.path(root, "fits", "refit_candidates")
  summary_root <- file.path(root, "validation", "runs", "refit_sampling")
  evidence_dir <- file.path(
    root, "validation", "runs", "refit_sampling", run_id
  )
  route_run_id <- paste(
    "spec15", run_id, selected$study,
    vapply(selected$model, spec15_safe_model_component, character(1L)),
    sep = "_"
  )
  if (anyDuplicated(route_run_id)) stop("Encoded route destinations collide.", call. = FALSE)
  candidate_dir <- file.path(candidate_root, route_run_id, selected$study)
  candidate_path <- file.path(
    candidate_dir, paste0("fit_", selected$model, ".rds")
  )
  summary_batch_root <- file.path(summary_root, run_id)
  summary_attempt_root <- file.path(summary_batch_root, summary_attempt)
  summary_dirs <- setNames(
    file.path(summary_attempt_root, c("PB", "RB", "GC")),
    c("PB", "RB", "GC")
  )
  plan <- data.frame(
    study = selected$study,
    model = selected$model,
    route_key = paste(selected$study, selected$model, sep = "::"),
    route_run_id = route_run_id,
    candidate_dir = vapply(candidate_dir, spec15_assert_within, character(1L),
      approved_root = candidate_root, must_be_unused = TRUE),
    candidate_path = normalizePath(candidate_path, winslash = "/", mustWork = FALSE),
    stringsAsFactors = FALSE
  )
  if (anyDuplicated(tolower(plan$candidate_path))) {
    stop("Candidate paths are not unique.", call. = FALSE)
  }
  if (dir.exists(summary_attempt_root) || file.exists(summary_attempt_root)) {
    stop("Summary attempt destination is not unused: ", summary_attempt_root,
         call. = FALSE)
  }
  spec15_assert_within(
    summary_attempt_root, summary_root, must_be_unused = TRUE
  )
  list(
    run_id = run_id, routes = plan,
    candidate_root = normalizePath(candidate_root, winslash = "/", mustWork = FALSE),
    evidence_dir = normalizePath(evidence_dir, winslash = "/", mustWork = FALSE),
    summary_attempt = summary_attempt,
    summary_attempt_root = normalizePath(
      summary_attempt_root, winslash = "/", mustWork = FALSE
    ),
    summary_dirs = vapply(summary_dirs, normalizePath, character(1L),
      winslash = "/", mustWork = FALSE)
  )
}

spec15_with_warnings <- function(expr, stage, warning_store) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      warning_store$rows[[length(warning_store$rows) + 1L]] <- data.frame(
        stage = stage, message = conditionMessage(w), stringsAsFactors = FALSE
      )
      invokeRestart("muffleWarning")
    }
  )
}

spec15_chain_checks <- function(samples, prep) {
  if (!inherits(samples, "mcmc.list") || length(samples) != 3L) {
    stop("Sample is not a three-chain mcmc.list.", call. = FALSE)
  }
  matrices <- lapply(samples, as.matrix)
  draws <- vapply(matrices, nrow, integer(1L))
  if (!identical(draws, rep(100L, 3L))) {
    stop("Expected exactly 100 stored draws in each chain.", call. = FALSE)
  }
  names_by_chain <- lapply(matrices, colnames)
  if (!all(vapply(names_by_chain[-1L], identical, logical(1L),
                  names_by_chain[[1L]]))) {
    stop("Sampled variable names/order differ across chains.", call. = FALSE)
  }
  mcpar <- lapply(samples, attr, which = "mcpar")
  if (!all(vapply(mcpar, function(x) length(x) == 3L && x[[3L]] == 5,
                  logical(1L)))) {
    stop("Sample mcpar metadata do not record thinning 5.", call. = FALSE)
  }
  combined <- do.call(rbind, matrices)
  density_nodes <- paste0("d[", seq_len(nrow(prep$label_frame)), "]")
  if (!all(density_nodes %in% colnames(combined))) {
    stop("Required indexed density nodes are missing.", call. = FALSE)
  }
  if (any(!is.finite(combined[, density_nodes, drop = FALSE]))) {
    stop("Required density nodes contain non-finite values.", call. = FALSE)
  }
  probability_columns <- grep(
    "^(p|p_mean|psi)(\\[|$)", colnames(combined), value = TRUE
  )
  if (length(probability_columns) &&
      any(combined[, probability_columns, drop = FALSE] < 0 |
          combined[, probability_columns, drop = FALSE] > 1)) {
    stop("Sampled probability nodes are outside [0,1].", call. = FALSE)
  }
  if (any(!is.finite(combined))) {
    stop("A defined sampled column contains non-finite values.", call. = FALSE)
  }
  list(
    draws_per_chain = draws,
    stored_draws_total = sum(draws),
    variables = colnames(combined),
    mcpar = mcpar,
    combined = combined
  )
}

spec15_monitor_rows <- function(study, model, monitors, variables,
                                frame_rows) {
  rows <- lapply(monitors, function(family) {
    pattern <- paste0("^", gsub("([][{}()+*^$|\\?.])", "\\\\\\1", family),
                      "(\\[|$)")
    present <- grep(pattern, variables, value = TRUE)
    expected <- if (family %in% c("N", "p", "d", "log_lik", "log_d_rep")) {
      frame_rows
    } else {
      NA_integer_
    }
    status <- if (!length(present)) {
      "FAIL_MISSING_FAMILY"
    } else if (!is.na(expected) && length(present) != expected) {
      "FAIL_INDEX_COUNT"
    } else {
      "PASS_DEFINED_INDEXED_NODES"
    }
    data.frame(
      study = study, model = model, monitor_family = family,
      defined_columns = length(present), expected_columns = expected,
      first_defined = if (length(present)) present[[1L]] else "",
      last_defined = if (length(present)) tail(present, 1L) else "",
      structural_note = if (is.na(expected))
        "Defined coda columns inspected; structurally undefined array positions may be absent."
      else "Complete unit-indexed family required.",
      status = status, stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

spec15_sample_route <- function(route, plan_row, prep_env, accepted_inits,
                                root = spec15_root()) {
  study <- route$study[[1L]]
  model <- route$model[[1L]]
  route_key <- paste(study, model, sep = "::")
  result <- list(status = "FAIL", error_stage = "preparation",
                 error_message = "", candidate = NULL)
  warning_store <- new.env(parent = emptyenv()); warning_store$rows <- list()
  prep <- NULL; jm <- NULL; samples <- NULL
  started <- Sys.time(); counters <- c(constructor = NA_integer_, adaptation = NA_integer_,
                                      burnin = NA_integer_, sampling = NA_integer_)
  adaptation_return <- NA
  preparation_hashes <- list()
  cat("BEGIN SPEC15", route_key, "\n")
  tryCatch({
    prepare_fun <- prep_env[[paste0("prepare_refit_", study)]]
    prep <- spec15_with_warnings(
      prepare_fun(model), "preparation", warning_store
    )
    accepted_init <- accepted_inits[
      accepted_inits$study == study & accepted_inits$model == model,
      , drop = FALSE
    ]
    init_hash <- digest::digest(prep$initial_values, algo = "sha256")
    if (nrow(accepted_init) != 1L || accepted_init$status != "PASS" ||
        accepted_init$prepared_sha256 != init_hash ||
        !all(prep$comparison$status == "PASS") ||
        prep$config$chains != 3L ||
        paste(vapply(prep$initial_values, function(x) as.integer(x$.RNG.seed),
                     integer(1L)), collapse = ";") != route$chain_seeds ||
        paste(vapply(prep$initial_values, function(x) as.character(x$.RNG.name),
                     character(1L)), collapse = ";") != route$chain_rng) {
      stop("Accepted preparation/init/chain identity differs.", call. = FALSE)
    }
    preparation_hashes <- list(
      data_sha256 = digest::digest(prep$jags_data, algo = "sha256"),
      initial_values_sha256 = init_hash,
      frame_sha256 = digest::digest(prep$label_frame, algo = "sha256")
    )
    result$error_stage <- "jags.model"
    dir.create(plan_row$candidate_dir, recursive = TRUE, showWarnings = FALSE)
    con <- textConnection(prep$model_text)
    on.exit(try(close(con), silent = TRUE), add = TRUE)
    jm <- spec15_with_warnings(
      rjags::jags.model(
        con, data = prep$jags_data, inits = prep$initial_values,
        n.chains = 3L, n.adapt = 0L, quiet = FALSE
      ),
      "jags.model", warning_store
    )
    counters[["constructor"]] <- as.integer(jm$iter())
    if (counters[["constructor"]] != 0L) {
      stop("Constructor advanced the JAGS iteration counter.", call. = FALSE)
    }
    result$error_stage <- "adapt"
    adaptation_return <- spec15_with_warnings(
      rjags::adapt(jm, n.iter = 500L, end.adaptation = TRUE),
      "adapt", warning_store
    )
    counters[["adaptation"]] <- as.integer(jm$iter())
    if (counters[["adaptation"]] > 500L) {
      stop("Adaptation exceeded the 500-iteration budget.", call. = FALSE)
    }
    result$error_stage <- "burnin"
    spec15_with_warnings(
      stats::update(jm, n.iter = 250L, progress.bar = "none"),
      "burnin", warning_store
    )
    counters[["burnin"]] <- as.integer(jm$iter())
    if (counters[["burnin"]] - counters[["adaptation"]] != 250L) {
      stop("Burn-in counter increment differs from 250.", call. = FALSE)
    }
    result$error_stage <- "sampling"
    samples <- spec15_with_warnings(
      rjags::coda.samples(
        jm, variable.names = prep$monitors, n.iter = 500L, thin = 5L,
        na.rm = TRUE, progress.bar = "none"
      ),
      "sampling", warning_store
    )
    counters[["sampling"]] <- as.integer(jm$iter())
    if (counters[["sampling"]] - counters[["burnin"]] != 500L ||
        counters[["sampling"]] > 1250L) {
      stop("Sampling counter increment/budget is wrong.", call. = FALSE)
    }
    checks <- spec15_chain_checks(samples, prep)
    monitor_rows <- spec15_monitor_rows(
      study, model, prep$monitors, checks$variables, nrow(prep$label_frame)
    )
    if (any(startsWith(monitor_rows$status, "FAIL"))) {
      stop("Actual monitor/index coverage failed.", call. = FALSE)
    }
    result$error_stage <- "serialization"
    completed_time <- Sys.time()
    warning_rows <- if (length(warning_store$rows)) {
      do.call(rbind, warning_store$rows)
    } else {
      data.frame(stage = character(), message = character())
    }
    candidate <- list(
      study = study, model_id = model, model_label = model,
      completed = TRUE, samples = samples, frame = prep$label_frame,
      provenance = list(
        purpose = "SPEC15_SMOKE_TEST_ONLY",
        eligible_for_production = FALSE,
        completed_semantics = paste(
          "TRUE means only that the authorized bounded sampling segment completed;",
          "it does not establish adaptation adequacy, convergence or scientific acceptance."
        ),
        batch = plan_row$route_run_id,
        route_key = route_key,
        historical_model_status = route$convergence_decision,
        manuscript_primary = route$manuscript_primary,
        preparation = prep[c("config", "identity")],
        preparation_hashes = preparation_hashes,
        model_path = prep$model_path,
        monitored_nodes = prep$monitors,
        initial_values = prep$initial_values,
        retained_configuration = prep$config,
        smoke_configuration = list(
          chains = 3L, constructor_adaptation = 0L,
          explicit_adaptation = 500L, adaptation_calls = 1L,
          end_adaptation = TRUE, burnin = 250L,
          sampling_iterations = 500L, thin = 5L,
          expected_stored_per_chain = 100L,
          maximum_advancing_iterations_per_chain = 1250L
        ),
        phase_counters = counters,
        adaptation_return = isTRUE(adaptation_return),
        adaptation_readiness = if (isTRUE(adaptation_return))
          "ADAPTATION_REPORTED_COMPLETE_WITHIN_BOUND" else
          "ADAPTATION_REPORTED_INCOMPLETE_NO_EXTENSION",
        warnings = warning_rows,
        started = format(started, "%Y-%m-%dT%H:%M:%OS6%z"),
        completed_time = format(completed_time, "%Y-%m-%dT%H:%M:%OS6%z"),
        elapsed_seconds = as.numeric(difftime(completed_time, started,
                                             units = "secs")),
        R_version = R.version.string,
        rjags_version = as.character(utils::packageVersion("rjags")),
        coda_version = as.character(utils::packageVersion("coda")),
        JAGS_version = as.character(rjags::jags.version()),
        loaded_modules = rjags::list.modules(),
        session_info = paste(capture.output(sessionInfo()), collapse = "\n")
      )
    )
    saveRDS(candidate, plan_row$candidate_path, compress = TRUE)
    reloaded <- readRDS(plan_row$candidate_path)
    if (!identical(candidate, reloaded)) {
      stop("Candidate saveRDS/readRDS round-trip is not identical.",
           call. = FALSE)
    }
    candidate_hash <- digest::digest(
      file = plan_row$candidate_path, algo = "sha256", serialize = FALSE
    )
    result <- list(
      status = "PASS", error_stage = "", error_message = "",
      prep = prep, checks = checks, monitor_rows = monitor_rows,
      warnings = warning_rows, counters = counters,
      adaptation_return = isTRUE(adaptation_return),
      candidate = reloaded,
      candidate_path = normalizePath(
        plan_row$candidate_path, winslash = "/", mustWork = TRUE
      ),
      candidate_sha256 = candidate_hash,
      candidate_bytes = as.numeric(file.info(plan_row$candidate_path)$size),
      preparation_hashes = preparation_hashes,
      elapsed_seconds = reloaded$provenance$elapsed_seconds
    )
  }, error = function(e) {
    result$error_message <<- conditionMessage(e)
  })
  jm <- NULL; samples <- NULL; invisible(gc(verbose = FALSE))
  cat("END SPEC15", route_key, result$status,
      if (nzchar(result$error_message)) result$error_message else "", "\n")
  result
}

spec15_summary_requirements <- function() {
  list(
    PB = c(
      M12_did_restoration = "M12_did_restoration",
      M12_psl_did_restoration = "M12_psl_did_restoration",
      M12_zip_did_restoration = "M12_zip_did_restoration",
      M12_zip_trt_psi_did_restoration =
        "M12_zip_trt_psi_did_restoration"
    ),
    RB = c(M13c = "M13c", m13c_zip = "m13c_zip",
           m13c_zip_trt_psi = "m13c_zip_trt_psi"),
    GC = c(M13c = "M13c", m13c_psl = "m13c_psl",
           m13c_zip = "m13c_zip",
           m13c_zip_hab_psi = "m13c_zip_hab_psi")
  )
}

spec15_summary_products <- function() {
  list(
    PB = c("density_group.csv", "density_station.csv", "did_contrasts.csv",
      "biomass_group.csv", "biomass_total_group.csv", "potential_production.csv",
      "zero_capture_station_years.csv", "retained_sensitivity_effects.csv"),
    RB = c("density_treatment_year.csv", "density_station_year.csv",
      "treatment_effects_year.csv", "life_stage_weights_corrected.csv",
      "biomass_treatment_year.csv", "biomass_treatment_contrasts.csv",
      "total_biomass_treatment_year.csv", "biomass_station_year.csv",
      "total_biomass_station_year.csv", "replacement_capacity.csv",
      "zero_capture_station_years.csv",
      "retained_sensitivity_treatment_effects.csv",
      "retained_sensitivity_other_parameters.csv"),
    GC = c("density_habitat_year.csv", "density_station_year.csv",
      "habitat_effects_year.csv", "life_stage_weights_corrected.csv",
      "biomass_habitat_year.csv", "biomass_habitat_contrasts.csv",
      "zero_capture_by_stage_habitat_year.csv",
      "retained_sensitivity_habitat_effects.csv",
      "retained_sensitivity_other_parameters.csv")
  )
}

spec15_route_register <- function() {
  data.frame(
    study = c(rep("PB", 4L), rep("RB", 6L), rep("GC", 6L)),
    model = c(
      "M12_did_restoration", "M12_psl_did_restoration",
      "M12_zip_did_restoration", "M12_zip_trt_psi_did_restoration",
      "M13", "M13b", "M13c", "m13c_psl", "m13c_zip",
      "m13c_zip_trt_psi", "M13", "M13b", "M13c", "m13c_psl",
      "m13c_zip", "m13c_zip_hab_psi"
    ),
    stringsAsFactors = FALSE
  )
}

spec15_path_has_parent_reference <- function(path) {
  grepl("(^|[/\\\\])\\.\\.([/\\\\]|$)", path)
}

spec15_canonical_candidate_paths <- function(manifest, batch,
                                             root = spec15_root()) {
  candidate_root <- normalizePath(
    file.path(root, "fits", "refit_candidates"),
    winslash = "/", mustWork = TRUE
  )
  raw_paths <- as.character(manifest$candidate_path)
  if (any(!nzchar(raw_paths)) || any(spec15_path_has_parent_reference(raw_paths))) {
    stop("Candidate paths contain an empty or traversal component.", call. = FALSE)
  }
  if (!all(file.exists(raw_paths))) {
    stop("A manifest candidate file does not exist.", call. = FALSE)
  }
  actual <- vapply(
    raw_paths, normalizePath, character(1L), winslash = "/", mustWork = TRUE
  )
  safe_model <- vapply(manifest$model, spec15_safe_model_component, character(1L))
  expected_run <- paste("spec15", batch, manifest$study, safe_model, sep = "_")
  expected <- file.path(
    candidate_root, expected_run, manifest$study,
    paste0("fit_", manifest$model, ".rds")
  )
  expected <- vapply(
    expected, normalizePath, character(1L), winslash = "/", mustWork = TRUE
  )
  inside <- startsWith(tolower(actual), paste0(tolower(candidate_root), "/"))
  exact <- tolower(actual) == tolower(expected)
  if (!all(inside) || !all(exact) ||
      !identical(as.character(manifest$route_run_id), expected_run)) {
    stop(
      "Candidate path is outside the canonical Spec 15 batch/route location.",
      call. = FALSE
    )
  }
  if (anyDuplicated(tolower(actual))) {
    stop("Candidate paths are not unique after canonical resolution.",
         call. = FALSE)
  }
  actual
}

spec15_validate_candidate_manifest <- function(
    manifest, batch = NULL, root = spec15_root(), verify_bytes = TRUE,
    hash_fun = function(path) digest::digest(
      file = path, algo = "sha256", serialize = FALSE
    ),
    read_fun = readRDS) {
  required <- c(
    "batch", "study", "model", "route_key", "route_run_id", "purpose",
    "eligible_for_production", "sampling_status", "candidate_path",
    "candidate_bytes", "candidate_sha256"
  )
  if (!is.data.frame(manifest) || length(setdiff(required, names(manifest))) ||
      nrow(manifest) != 16L || anyDuplicated(manifest[c("study", "model")])) {
    stop("A complete 16-route Spec 15 manifest is required.", call. = FALSE)
  }
  manifest_batch <- unique(as.character(manifest$batch))
  if (length(manifest_batch) != 1L || is.na(manifest_batch) ||
      !nzchar(manifest_batch)) {
    stop("Manifest batch identity is not unique.", call. = FALSE)
  }
  manifest_batch <- spec15_safe_run_id(manifest_batch)
  if (!is.null(batch) && !identical(manifest_batch, spec15_safe_run_id(batch))) {
    stop("Manifest batch does not match the requested batch.", call. = FALSE)
  }
  register <- spec15_route_register()
  manifest_keys <- paste(manifest$study, manifest$model, sep = "::")
  register_keys <- paste(register$study, register$model, sep = "::")
  eligibility <- suppressWarnings(as.logical(manifest$eligible_for_production))
  if (!setequal(manifest_keys, register_keys) ||
      !identical(as.character(manifest$route_key), manifest_keys) ||
      !all(manifest$purpose == "SPEC15_SMOKE_TEST_ONLY") ||
      anyNA(eligibility) || any(eligibility) ||
      !all(manifest$sampling_status == "PASS")) {
    stop("Manifest route, purpose, eligibility or sampling identity is invalid.",
         call. = FALSE)
  }
  canonical <- spec15_canonical_candidate_paths(
    manifest, manifest_batch, root = root
  )
  fits <- NULL
  if (isTRUE(verify_bytes)) {
    info <- file.info(canonical)
    if (any(is.na(info$size)) ||
        !all(as.numeric(info$size) == as.numeric(manifest$candidate_bytes))) {
      stop("Candidate byte size differs from the manifest.", call. = FALSE)
    }
    observed_hash <- vapply(canonical, hash_fun, character(1L))
    if (!identical(tolower(unname(observed_hash)),
                   tolower(as.character(manifest$candidate_sha256)))) {
      stop("Candidate SHA-256 differs from the manifest.", call. = FALSE)
    }
    fits <- lapply(canonical, read_fun)
    fit_ok <- vapply(seq_along(fits), function(i) {
      fit <- fits[[i]]
      is.list(fit) && isTRUE(fit$completed) &&
        identical(fit$study, manifest$study[[i]]) &&
        identical(fit$model_id, manifest$model[[i]]) &&
        identical(fit$provenance$purpose, "SPEC15_SMOKE_TEST_ONLY") &&
        identical(fit$provenance$eligible_for_production, FALSE)
    }, logical(1L))
    if (!all(fit_ok)) {
      stop("Candidate smoke metadata does not match the manifest.", call. = FALSE)
    }
    names(fits) <- manifest_keys
  }
  list(
    batch = manifest_batch, manifest = manifest, canonical_paths = canonical,
    fits = fits
  )
}

spec15_preflight_summary_plan <- function(
    manifest, output_dirs, studies = c("PB", "RB", "GC"),
    summary_attempt, root = spec15_root(), require_unused = TRUE,
    verify_candidates = TRUE,
    hash_fun = function(path) digest::digest(
      file = path, algo = "sha256", serialize = FALSE
    ),
    read_fun = readRDS) {
  if (!length(studies) || anyDuplicated(studies) ||
      !all(studies %in% c("PB", "RB", "GC")) ||
      is.null(names(output_dirs)) || !setequal(names(output_dirs), studies)) {
    stop("Summary plan studies/output directories are invalid.", call. = FALSE)
  }
  if (length(summary_attempt) != 1L || is.na(summary_attempt) ||
      !grepl("^(summaries|summaries_retry_[0-9]{2,})$", summary_attempt)) {
    stop("Summary attempt name is invalid.", call. = FALSE)
  }
  # Identity and all candidate/output paths are checked before any candidate
  # hash, deserialization, directory creation or summary-script source call.
  candidate_boundary <- spec15_validate_candidate_manifest(
    manifest, root = root, verify_bytes = FALSE
  )
  batch <- candidate_boundary$batch
  summary_root <- file.path(root, "validation", "runs", "refit_sampling")
  expected_dirs <- setNames(
    file.path(summary_root, batch, summary_attempt, studies), studies
  )
  supplied <- setNames(as.character(output_dirs[studies]), studies)
  if (any(!nzchar(supplied)) || any(spec15_path_has_parent_reference(supplied))) {
    stop("Summary output paths contain an empty or traversal component.",
         call. = FALSE)
  }
  supplied_norm <- vapply(
    supplied, normalizePath, character(1L), winslash = "/", mustWork = FALSE
  )
  names(supplied_norm) <- studies
  expected_norm <- vapply(
    expected_dirs, normalizePath, character(1L), winslash = "/", mustWork = FALSE
  )
  if (!identical(tolower(unname(supplied_norm)),
                 tolower(unname(expected_norm)))) {
    stop("Summary destination is outside the exact batch/attempt/study plan.",
         call. = FALSE)
  }
  for (path in supplied_norm) {
    spec15_assert_within(
      path, summary_root, must_be_unused = isTRUE(require_unused)
    )
  }
  planned_products <- lapply(studies, function(study) {
    normalizePath(
      file.path(supplied_norm[[study]], spec15_summary_products()[[study]]),
      winslash = "/", mustWork = FALSE
    )
  })
  names(planned_products) <- studies
  if (isTRUE(require_unused) && any(vapply(
      unlist(planned_products, use.names = FALSE),
      function(path) file.exists(path) || dir.exists(path), logical(1L)))) {
    stop("A planned summary product already exists.", call. = FALSE)
  }
  candidate_boundary <- spec15_validate_candidate_manifest(
    manifest, batch = batch, root = root,
    verify_bytes = verify_candidates, hash_fun = hash_fun, read_fun = read_fun
  )
  structure(
    c(candidate_boundary, list(
      studies = studies, summary_attempt = summary_attempt,
      output_dirs = supplied_norm, planned_products = planned_products,
      require_unused = require_unused, boundary_validated = TRUE
    )),
    class = "spec15_summary_boundary"
  )
}

spec15_run_summary <- function(study, manifest, output_dir,
                               root = spec15_root(), boundary = NULL,
                               hash_fun = function(path) digest::digest(
                                 file = path, algo = "sha256", serialize = FALSE
                               ),
                               read_fun = readRDS, source_fun = sys.source) {
  if (!study %in% c("PB", "RB", "GC")) {
    stop("Unknown summary study.", call. = FALSE)
  }
  if (is.null(boundary)) {
    attempt <- basename(dirname(output_dir))
    boundary <- spec15_preflight_summary_plan(
      manifest, setNames(output_dir, study), studies = study,
      summary_attempt = attempt, root = root, require_unused = TRUE,
      verify_candidates = TRUE, hash_fun = hash_fun, read_fun = read_fun
    )
  }
  if (!inherits(boundary, "spec15_summary_boundary") ||
      !isTRUE(boundary$boundary_validated) ||
      !study %in% boundary$studies ||
      !identical(
        tolower(normalizePath(output_dir, winslash = "/", mustWork = FALSE)),
        tolower(unname(boundary$output_dirs[[study]]))
      )) {
    stop("Missing or mismatched validated Spec 15 summary boundary.",
         call. = FALSE)
  }
  requirements <- spec15_summary_requirements()[[study]]
  rows <- lapply(unname(requirements), function(model) {
    found <- manifest[manifest$study == study & manifest$model == model,
                      , drop = FALSE]
    if (nrow(found) != 1L || found$sampling_status != "PASS" ||
        !file.exists(found$candidate_path)) {
      stop("Missing/invalid explicit summary candidate: ", study, "::", model,
           call. = FALSE)
    }
    found
  })
  selected <- do.call(rbind, rows)
  fit_map <- setNames(selected$candidate_path, names(requirements))
  read_paths <- character(); write_paths <- character()
  config <- list(
    study = study, fit_map = fit_map, output_directory = output_dir,
    batch = boundary$batch, summary_attempt = boundary$summary_attempt,
    boundary_validated = TRUE,
    candidate_root = file.path(root, "fits", "refit_candidates"),
    summary_root = file.path(root, "validation", "runs", "refit_sampling"),
    planned_products = boundary$planned_products[[study]],
    read_receipt = function(path) read_paths <<- c(read_paths, path),
    write_receipt = function(path) write_paths <<- c(write_paths, path)
  )
  old_option <- getOption("restoration.spec15.summary_config", NULL)
  on.exit(options("restoration.spec15.summary_config" = old_option), add = TRUE)
  options("restoration.spec15.summary_config" = config)
  summary_env <- new.env(parent = globalenv())
  started <- Sys.time()
  source_fun(
    file.path(root, "scripts", paste0("summarise_", study, ".R")),
    envir = summary_env, chdir = FALSE
  )
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  expected_writes <- normalizePath(
    file.path(output_dir, spec15_summary_products()[[study]]),
    winslash = "/", mustWork = TRUE
  )
  if (!setequal(unique(read_paths), normalizePath(
      unname(fit_map), winslash = "/", mustWork = TRUE)) ||
      !setequal(unique(write_paths), expected_writes) ||
      anyDuplicated(write_paths) || length(write_paths) != length(expected_writes)) {
    stop("Summary read/write receipts differ from the explicit plan for ",
         study, ".", call. = FALSE)
  }
  io <- rbind(
    data.frame(study = study, operation = "READ_CANDIDATE_RDS",
      path = read_paths, status = "PASS_EXPLICIT_CANDIDATE", stringsAsFactors = FALSE),
    data.frame(study = study, operation = "WRITE_ISOLATED_CSV",
      path = write_paths, status = "PASS_ISOLATED_WRITE", stringsAsFactors = FALSE)
  )
  list(
    result = data.frame(
      study = study, candidates_loaded = length(read_paths),
      products_written = length(write_paths), elapsed_seconds = elapsed,
      status = "PASS_PRODUCTION_SUMMARY_ENTRYPOINT", stringsAsFactors = FALSE
    ),
    io = io
  )
}

spec15_manifest_from_results <- function(selected, plan, results) {
  rows <- lapply(seq_len(nrow(selected)), function(i) {
    route <- selected[i, , drop = FALSE]; res <- results[[i]]
    data.frame(
      batch = plan$run_id, study = route$study, model = route$model,
      route_key = paste(route$study, route$model, sep = "::"),
      route_run_id = plan$routes$route_run_id[[i]],
      purpose = "SPEC15_SMOKE_TEST_ONLY", eligible_for_production = FALSE,
      retained_authority_role = route$authority_role,
      retained_convergence_decision = route$convergence_decision,
      retained_manuscript_primary = route$manuscript_primary,
      sampling_status = res$status,
      adaptation_readiness = if (res$status == "PASS") {
        if (isTRUE(res$adaptation_return))
          "ADAPTATION_REPORTED_COMPLETE_WITHIN_BOUND" else
          "ADAPTATION_REPORTED_INCOMPLETE_NO_EXTENSION"
      } else "NOT_ESTABLISHED",
      serialized_fit_compatibility = if (res$status == "PASS")
        "PASS_IDENTICAL_ROUNDTRIP" else "FAIL",
      candidate_path = if (res$status == "PASS") res$candidate_path else
        plan$routes$candidate_path[[i]],
      candidate_bytes = if (res$status == "PASS") res$candidate_bytes else NA_real_,
      candidate_sha256 = if (res$status == "PASS") res$candidate_sha256 else "",
      constructor_adaptation = 0L, explicit_adaptation = 500L,
      burnin = 250L, sampling_iterations = 500L, thin = 5L,
      stored_per_chain = if (res$status == "PASS") 100L else NA_integer_,
      stored_total = if (res$status == "PASS") 300L else NA_integer_,
      error_stage = res$error_stage, error_message = res$error_message,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

spec15_with_caller_state <- function(code) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) {
    get(".Random.seed", .GlobalEnv, inherits = FALSE)
  } else {
    NULL
  }
  old_wd <- getwd()
  old_options <- options()
  on.exit({
    options(old_options)
    if (!identical(getwd(), old_wd)) setwd(old_wd)
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, .GlobalEnv)
    } else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  force(code)
}

run_refit_sampling_compatibility <- function(run_id, study = "all",
                                             model = NULL) {
  spec15_with_caller_state({
  root <- spec15_root()
  dependencies <- c(
    digest = requireNamespace("digest", quietly = TRUE),
    rjags = requireNamespace("rjags", quietly = TRUE),
    coda = requireNamespace("coda", quietly = TRUE)
  )
  if (!all(dependencies)) {
    stop("Missing required package(s): ",
         paste(names(dependencies)[!dependencies], collapse = ", "),
         call. = FALSE)
  }
  prep_env <- spec15_load_interfaces(root)
  routes <- spec15_routes(prep_env, root)
  selected <- spec15_select_routes(routes, study, model)
  plan <- spec15_build_plan(run_id, selected, root)
  manifest_path <- file.path(plan$evidence_dir, "candidate_manifest.csv")
  if (file.exists(manifest_path)) {
    stop("Candidate manifest destination already exists.", call. = FALSE)
  }
  # The complete selector/path plan is now validated. Filesystem mutation and
  # native JAGS calls begin only below this point.
  dir.create(plan$evidence_dir, recursive = TRUE, showWarnings = FALSE)
  accepted_inits <- utils::read.csv(
    file.path(root, "provenance", "contracts", "refit_preparation",
              "retained_initialization_comparison.csv"),
    check.names = FALSE, stringsAsFactors = FALSE, encoding = "UTF-8"
  )
  results <- vector("list", nrow(selected))
  for (i in seq_len(nrow(selected))) {
    results[[i]] <- spec15_sample_route(
      selected[i, , drop = FALSE], plan$routes[i, , drop = FALSE],
      prep_env, accepted_inits, root
    )
  }
  manifest <- spec15_manifest_from_results(selected, plan, results)
  spec15_write_csv(manifest, manifest_path)

  route_results <- do.call(rbind, lapply(seq_len(nrow(selected)), function(i) {
    res <- results[[i]]; route <- selected[i, , drop = FALSE]
    data.frame(
      study = route$study, model = route$model,
      route_key = paste(route$study, route$model, sep = "::"),
      sampling_execution = if (res$status == "PASS")
        "PASS_BOUNDED_EXECUTION" else "FAIL",
      adaptation_readiness = manifest$adaptation_readiness[[i]],
      serialized_fit_compatibility = manifest$serialized_fit_compatibility[[i]],
      summary_compatibility = "NOT_RUN_AT_ROUTE_STAGE",
      elapsed_seconds = if (res$status == "PASS") res$elapsed_seconds else NA_real_,
      error_stage = res$error_stage, error_message = res$error_message,
      stringsAsFactors = FALSE
    )
  }))
  spec15_write_csv(route_results, file.path(plan$evidence_dir,
                                            "route_sampling_results.csv"))
  passed <- which(vapply(results, function(x) x$status == "PASS", logical(1L)))
  counter_rows <- do.call(rbind, lapply(passed, function(i) data.frame(
    study = selected$study[[i]], model = selected$model[[i]],
    phase = names(results[[i]]$counters),
    counter = as.integer(results[[i]]$counters), stringsAsFactors = FALSE
  )))
  monitor_rows <- do.call(rbind, lapply(passed, function(i)
    results[[i]]$monitor_rows))
  warning_rows <- do.call(rbind, lapply(passed, function(i) {
    x <- results[[i]]$warnings
    if (!nrow(x)) return(data.frame(
      study = selected$study[[i]], model = selected$model[[i]],
      stage = "none", message = "", stringsAsFactors = FALSE
    ))
    cbind(study = selected$study[[i]], model = selected$model[[i]], x,
          stringsAsFactors = FALSE)
  }))
  structure_rows <- do.call(rbind, lapply(passed, function(i) {
    checks <- results[[i]]$checks
    data.frame(
      study = selected$study[[i]], model = selected$model[[i]],
      chains = 3L, draws_chain_1 = checks$draws_per_chain[[1L]],
      draws_chain_2 = checks$draws_per_chain[[2L]],
      draws_chain_3 = checks$draws_per_chain[[3L]],
      total_draws = checks$stored_draws_total,
      variables = length(checks$variables),
      mcpar_chain_1 = paste(checks$mcpar[[1L]], collapse = ";"),
      mcpar_chain_2 = paste(checks$mcpar[[2L]], collapse = ";"),
      mcpar_chain_3 = paste(checks$mcpar[[3L]], collapse = ";"),
      finite_defined_nodes = "PASS", roundtrip = "PASS_IDENTICAL",
      stringsAsFactors = FALSE
    )
  }))
  if (length(passed)) {
    spec15_write_csv(counter_rows, file.path(plan$evidence_dir,
                                             "phase_counters.csv"))
    spec15_write_csv(monitor_rows, file.path(plan$evidence_dir,
                                             "monitor_coverage.csv"))
    spec15_write_csv(warning_rows, file.path(plan$evidence_dir,
                                             "sampling_warnings.csv"))
    spec15_write_csv(structure_rows, file.path(plan$evidence_dir,
                                               "candidate_structure_checks.csv"))
  }
  runtime <- data.frame(
    component = c("R", "rjags", "coda", "linked_JAGS", "loaded_modules"),
    value = c(R.version.string, as.character(utils::packageVersion("rjags")),
      as.character(utils::packageVersion("coda")),
      as.character(rjags::jags.version()),
      paste(rjags::list.modules(), collapse = ";")),
    stringsAsFactors = FALSE
  )
  spec15_write_csv(runtime, file.path(plan$evidence_dir,
                                      "runtime_versions.csv"))

  summary_results <- data.frame(); summary_io <- data.frame()
  complete_run <- nrow(manifest) == 16L && all(manifest$sampling_status == "PASS")
  if (complete_run) {
    summary_boundary <- spec15_preflight_summary_plan(
      manifest, plan$summary_dirs, studies = c("PB", "RB", "GC"),
      summary_attempt = plan$summary_attempt, root = root,
      require_unused = TRUE, verify_candidates = TRUE
    )
    summaries <- lapply(c("PB", "RB", "GC"), function(current_study) {
      spec15_run_summary(
        current_study, manifest, plan$summary_dirs[[current_study]], root,
        boundary = summary_boundary
      )
    })
    summary_results <- do.call(rbind, lapply(summaries, `[[`, "result"))
    summary_io <- do.call(rbind, lapply(summaries, `[[`, "io"))
    spec15_write_csv(summary_results, file.path(plan$evidence_dir,
                                                "summary_run_results.csv"))
    spec15_write_csv(summary_io, file.path(plan$evidence_dir,
                                           "summary_io_receipts.csv"))
  } else {
    spec15_write_csv(data.frame(
      status = "NOT_RUN_INCOMPLETE_ROUTE_COVERAGE",
      detail = paste(sum(manifest$sampling_status == "PASS"), "of",
                     nrow(manifest), "selected routes passed; a complete 16-route run is required."),
      stringsAsFactors = FALSE
    ), file.path(plan$evidence_dir, "summary_run_results.csv"))
  }
  cat("Spec 15 sampling:", sum(manifest$sampling_status == "PASS"), "of",
      nrow(manifest), "routes PASS; summaries:",
      if (complete_run) "PB/RB/GC PASS" else "NOT_RUN", "\n")
  invisible(list(plan = plan, manifest = manifest, routes = route_results,
                 summaries = summary_results, summary_io = summary_io))
  })
}

spec15_next_summary_attempt <- function(root, run_id) {
  base <- file.path(root, "validation", "runs", "refit_sampling", run_id)
  index <- 1L
  repeat {
    name <- paste0("summaries_retry_", sprintf("%02d", index))
    if (!file.exists(file.path(base, name)) && !dir.exists(file.path(base, name)))
      return(name)
    index <- index + 1L
  }
}

spec15_summaries_only <- function(
    candidate_manifest, manifest_data = NULL, output_dirs = NULL,
    dry_run_preflight = FALSE,
    hash_fun = function(path) digest::digest(
      file = path, algo = "sha256", serialize = FALSE
    ),
    read_fun = readRDS, source_fun = sys.source) {
  root <- spec15_root()
  manifest <- if (is.null(manifest_data)) {
    manifest_path <- normalizePath(candidate_manifest, winslash = "/",
                                   mustWork = TRUE)
    utils::read.csv(
      manifest_path, check.names = FALSE, stringsAsFactors = FALSE,
      encoding = "UTF-8"
    )
  } else manifest_data
  run_id <- unique(manifest$batch)
  if (length(run_id) != 1L) stop("Manifest batch is not unique.", call. = FALSE)
  run_id <- spec15_safe_run_id(run_id)
  attempt <- spec15_next_summary_attempt(root, run_id)
  if (is.null(output_dirs)) {
    summary_attempt_root <- file.path(
      root, "validation", "runs", "refit_sampling", run_id, attempt
    )
    summary_dirs <- setNames(
      file.path(summary_attempt_root, c("PB", "RB", "GC")),
      c("PB", "RB", "GC")
    )
  } else {
    summary_dirs <- output_dirs
    attempt <- basename(dirname(unname(summary_dirs[[1L]])))
  }
  boundary <- spec15_preflight_summary_plan(
    manifest, summary_dirs, studies = c("PB", "RB", "GC"),
    summary_attempt = attempt, root = root, require_unused = TRUE,
    verify_candidates = TRUE, hash_fun = hash_fun, read_fun = read_fun
  )
  if (isTRUE(dry_run_preflight)) {
    return(invisible(list(attempt = attempt, boundary = boundary)))
  }
  summaries <- lapply(c("PB", "RB", "GC"), function(study) {
    spec15_run_summary(
      study, manifest, summary_dirs[[study]], root, boundary = boundary,
      source_fun = source_fun
    )
  })
  results <- do.call(rbind, lapply(summaries, `[[`, "result"))
  io <- do.call(rbind, lapply(summaries, `[[`, "io"))
  evidence <- file.path(root, "validation", "runs",
                        "refit_sampling", run_id)
  spec15_write_csv(results, file.path(evidence,
    paste0("summary_run_results_", attempt, ".csv")))
  spec15_write_csv(io, file.path(evidence,
    paste0("summary_io_receipts_", attempt, ".csv")))
  invisible(list(attempt = attempt, results = results, io = io))
}

spec15_parse_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (identical(args, "--load-only")) return(list(load_only = TRUE))
  if ("--load-only" %in% args) {
    stop("--load-only cannot be combined with other arguments.", call. = FALSE)
  }
  summaries_only <- "--summaries-only" %in% args
  allowed_flag <- args == "--summaries-only" |
    grepl("^--(run-id|study|model|candidate-manifest)=", args)
  if (any(!allowed_flag)) {
    stop("Unknown argument(s): ", paste(args[!allowed_flag], collapse = ", "),
         call. = FALSE)
  }
  value <- function(name) {
    hits <- grep(paste0("^--", name, "="), args, value = TRUE)
    if (length(hits) > 1L) stop("Duplicate --", name, ".", call. = FALSE)
    if (!length(hits)) return(NULL)
    sub(paste0("^--", name, "="), "", hits)
  }
  out <- list(
    load_only = FALSE, summaries_only = summaries_only,
    run_id = value("run-id"), study = value("study"),
    model = value("model"), candidate_manifest = value("candidate-manifest")
  )
  if (summaries_only) {
    if (is.null(out$candidate_manifest) ||
        !is.null(out$run_id) || !is.null(out$study) || !is.null(out$model)) {
      stop("--summaries-only requires only --candidate-manifest=<path>.",
           call. = FALSE)
    }
  } else if (is.null(out$run_id) || !is.null(out$candidate_manifest)) {
    stop("Sampling requires --run-id=<unused-id>; candidate manifests are summaries-only.",
         call. = FALSE)
  }
  if (is.null(out$study)) out$study <- "all"
  out
}

spec15_assert_cli_outcome <- function(result, parsed) {
  if (!is.list(result)) stop("Coordinator did not return a result object.",
                             call. = FALSE)
  if (isTRUE(parsed$summaries_only)) {
    summaries <- result$results
    if (!is.data.frame(summaries) || nrow(summaries) != 3L ||
        !all(summaries$status == "PASS_PRODUCTION_SUMMARY_ENTRYPOINT")) {
      stop("Required summaries-only execution failed.", call. = FALSE)
    }
    return(invisible(TRUE))
  }
  routes <- result$routes
  if (!is.data.frame(routes) || !nrow(routes) ||
      !all(routes$sampling_execution == "PASS_BOUNDED_EXECUTION")) {
    stop("One or more selected sampling routes failed.", call. = FALSE)
  }
  if (identical(parsed$study, "all")) {
    summaries <- result$summaries
    if (!is.data.frame(summaries) || nrow(summaries) != 3L ||
        !setequal(summaries$study, c("PB", "RB", "GC")) ||
        !all(summaries$status == "PASS_PRODUCTION_SUMMARY_ENTRYPOINT")) {
      stop("Required all-study summary compatibility failed.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

spec15_cli <- function(
    args = commandArgs(trailingOnly = TRUE),
    coordinator = run_refit_sampling_compatibility,
    summaries_runner = spec15_summaries_only) {
  parsed <- spec15_parse_cli(args)
  if (isTRUE(parsed$load_only)) return(invisible(NULL))
  result <- if (isTRUE(parsed$summaries_only)) {
    summaries_runner(parsed$candidate_manifest)
  } else {
    coordinator(
      parsed$run_id, study = parsed$study, model = parsed$model
    )
  }
  spec15_assert_cli_outcome(result, parsed)
  if (!isTRUE(parsed$summaries_only) && !identical(parsed$study, "all")) {
    cat("Spec 15 CLI PASS for selected subset; full 16-route/three-study coverage NOT_RUN.\n")
  } else {
    cat("Spec 15 CLI PASS; required selected scope completed.\n")
  }
  invisible(result)
}

if (sys.nframe() == 0L) spec15_cli()
