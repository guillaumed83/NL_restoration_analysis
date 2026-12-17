#!/usr/bin/env Rscript

# Compile and initialize retained JAGS routes only. This file never adapts,
# updates, samples, monitors, serializes or writes a fitted object.

refit_compilation_root <- function() {
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "provenance", "retained_fit_index.csv")))
    stop("Run from the restoration-analysis project root.", call. = FALSE)
  root
}

refit_compilation_load_preparation <- function(root = refit_compilation_root()) {
  env <- new.env(parent = globalenv())
  for (name in c("refit_PB.R", "refit_RB.R", "refit_GC.R"))
    sys.source(file.path(root, "scripts", name), envir = env, chdir = FALSE)
  env
}

refit_compilation_routes <- function(env, root = refit_compilation_root()) {
  registries <- list(PB = env$refit_PB_registry(), RB = env$refit_RB_registry(), GC = env$refit_GC_registry())
  routes <- do.call(rbind, lapply(names(registries), function(study)
    data.frame(study = study, model = registries[[study]]$model, stringsAsFactors = FALSE)))
  row.names(routes) <- NULL
  accepted <- read.csv(file.path(root, "provenance", "contracts", "refit_preparation",
    "retained_model_configuration_map.csv"), check.names = FALSE, stringsAsFactors = FALSE,
    encoding = "UTF-8")
  accepted <- accepted[c("study", "model", "preparation_status", "authority_role",
    "convergence_decision", "manuscript_primary", "chains", "chain_seeds", "chain_rng")]
  key <- function(x) paste(x$study, x$model, sep = "::")
  if (anyDuplicated(routes[c("study", "model")]) || anyDuplicated(accepted[c("study", "model")]) ||
      !setequal(key(routes), key(accepted)))
    stop("Current refit registries differ from the accepted Spec 11A route register.", call. = FALSE)
  accepted[match(key(routes), key(accepted)), , drop = FALSE]
}

refit_select_compilation_routes <- function(routes, study = "all", model = NULL) {
  if (length(study) != 1L || !study %in% c("all", "PB", "RB", "GC"))
    stop("Unknown --study selector; use all, PB, RB or GC.", call. = FALSE)
  if (!is.null(model) && (length(model) != 1L || !nzchar(model)))
    stop("Specify at most one non-empty exact retained model key.", call. = FALSE)
  if (study == "all" && !is.null(model))
    stop("--model requires one explicit study, not --study=all.", call. = FALSE)
  selected <- if (study == "all") routes else routes[routes$study == study, , drop = FALSE]
  if (!is.null(model)) selected <- selected[selected$model == model, , drop = FALSE]
  if (!nrow(selected)) stop("Unknown retained model key for the selected study: ", model, call. = FALSE)
  selected
}

refit_compile_boundary <- function(model_text, data, inits, n.chains, n.adapt = 0L,
                                   compiler = NULL, observer = NULL) {
  if (length(n.adapt) != 1L || is.na(n.adapt) || as.integer(n.adapt) != 0L)
    stop("Compile-only boundary requires n.adapt=0; positive adaptation is forbidden.", call. = FALSE)
  if (length(n.chains) != 1L || as.integer(n.chains) < 1L || length(inits) != as.integer(n.chains))
    stop("Compile-only boundary requires the full declared chain-specific initialization list.", call. = FALSE)
  n.adapt <- 0L; n.chains <- as.integer(n.chains)
  if (!is.null(observer)) observer(model_text = model_text, data = data, inits = inits,
    n.chains = n.chains, n.adapt = n.adapt)
  if (is.null(compiler)) compiler <- rjags::jags.model
  con <- textConnection(model_text)
  on.exit(close(con), add = TRUE)
  compiler(file = con, data = data, inits = inits, n.chains = n.chains,
    n.adapt = n.adapt, quiet = FALSE)
}

refit_same_numeric <- function(expected, actual, tolerance = 1e-12) {
  if (length(expected) != length(actual)) return(FALSE)
  expected <- as.numeric(expected); actual <- as.numeric(actual)
  defined <- !is.na(expected)
  if (!any(defined)) return(TRUE)
  if (any(is.na(actual[defined]))) return(FALSE)
  all(abs(expected[defined] - actual[defined]) <= tolerance * pmax(1, abs(expected[defined]), abs(actual[defined])))
}

refit_model_lines <- function(model_text) {
  con <- textConnection(model_text)
  on.exit(close(con), add = TRUE)
  readLines(con, warn = FALSE)
}

refit_inspect_initial_state <- function(prep, compiled) {
  rows <- list(); internal <- compiled$state(internal = TRUE)
  for (chain in seq_len(prep$config$chains)) {
    public <- stats::coef(compiled, chain = chain)
    for (node in setdiff(names(prep$initial_values[[chain]]), c(".RNG.name", ".RNG.seed", ".RNG.state"))) {
      expected <- prep$initial_values[[chain]][[node]]
      if (!node %in% names(public)) {
        status <- "UNSUPPORTED_NOT_EXPOSED"; checked <- 0L; detail <- "node absent from read-only state"
      } else if (length(expected) != length(public[[node]])) {
        status <- "UNSUPPORTED_REPRESENTATION"; checked <- 0L
        detail <- paste("prepared length", length(expected), "state length", length(public[[node]]))
      } else {
        checked <- sum(!is.na(expected)); ok <- refit_same_numeric(expected, public[[node]])
        status <- if (ok) "PASS_DEFINED_ENTRIES" else "FAIL_VALUE_MISMATCH"
        detail <- paste(checked, "explicitly supplied defined entries")
      }
      rows[[length(rows) + 1L]] <- data.frame(study = prep$study, model = prep$model,
        chain = chain, node = node, checked_entries = checked, status = status, detail = detail,
        stringsAsFactors = FALSE)
    }
    expected_rng <- as.character(prep$initial_values[[chain]]$.RNG.name)
    actual_rng <- as.character(internal[[chain]]$.RNG.name)
    rows[[length(rows) + 1L]] <- data.frame(study = prep$study, model = prep$model,
      chain = chain, node = ".RNG.name", checked_entries = 1L,
      status = if (identical(expected_rng, actual_rng)) "PASS_RNG_IDENTITY" else "FAIL_RNG_IDENTITY",
      detail = paste("prepared", expected_rng, "state", actual_rng), stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

refit_inspect_compiled_data <- function(prep, compiled) {
  actual <- compiled$data(); shared <- intersect(names(prep$jags_data), names(actual))
  rows <- lapply(shared, function(node) {
    expected <- prep$jags_data[[node]]; observed <- actual[[node]]
    comparable <- length(expected) == length(observed)
    ok <- comparable && refit_same_numeric(expected, observed)
    data.frame(study = prep$study, model = prep$model, node = node,
      prepared_length = length(expected), compiled_length = length(observed),
      status = if (!comparable) "UNSUPPORTED_REPRESENTATION" else if (ok) "PASS_SHARED_DATA" else "FAIL_DATA_MISMATCH",
      stringsAsFactors = FALSE)
  })
  if (!length(rows)) return(data.frame(study = prep$study, model = prep$model, node = NA_character_,
    prepared_length = 0L, compiled_length = 0L, status = "FAIL_NO_SHARED_DATA", stringsAsFactors = FALSE))
  do.call(rbind, rows)
}

refit_compilation_runtime <- function() {
  implementation <- paste(deparse(rjags::jags.model), collapse = "\n")
  data.frame(component = c("R", "platform", "rjags", "coda", "linked_JAGS", "loaded_modules",
      "R_rng_policy", "compiler", "zero_adaptation_implementation", "advancing_operations"),
    value = c(R.version.string, R.version$platform, as.character(packageVersion("rjags")),
      as.character(packageVersion("coda")), as.character(rjags::jags.version()),
      paste(rjags::list.modules(), collapse = ";"), "Mersenne-Twister;Inversion;Rejection",
      "rjags::jags.model", if (grepl("if (n.adapt > 0)", implementation, fixed = TRUE))
        "installed implementation gates adapt() behind n.adapt > 0" else "UNCONFIRMED",
      "adapt/update/coda.samples/jags.samples/DIC/WAIC calls absent from compile runner"),
    stringsAsFactors = FALSE)
}

refit_compilation_write <- function(x, path) write.csv(x, path, row.names = FALSE, na = "",
  fileEncoding = "UTF-8")

check_refit_compilation <- function(study = "all", model = NULL, compiler = NULL,
                                    observer = NULL, write_evidence = TRUE,
                                    evidence_dir = NULL) {
  root <- refit_compilation_root()
  old_kind <- RNGkind(); had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", .GlobalEnv, inherits = FALSE) else NULL
  old_wd <- getwd(); old_options <- options()
  on.exit({
    options(old_options); if (!identical(getwd(), old_wd)) setwd(old_wd)
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, .GlobalEnv) else
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  if (!requireNamespace("digest", quietly = TRUE)) stop("BLOCKED_DEPENDENCY: digest is required.", call. = FALSE)
  env <- refit_compilation_load_preparation(root)
  routes <- refit_compilation_routes(env, root)
  selected <- refit_select_compilation_routes(routes, study, model)
  actual_runtime <- is.null(compiler)
  dependencies <- c(rjags = requireNamespace("rjags", quietly = TRUE),
                    coda = requireNamespace("coda", quietly = TRUE))
  if (actual_runtime && !all(dependencies)) {
    missing <- names(dependencies)[!dependencies]
    stop("BLOCKED_DEPENDENCY: missing ", paste(missing, collapse = ", "), call. = FALSE)
  }
  accepted_inits <- read.csv(file.path(root, "provenance", "contracts", "refit_preparation",
    "retained_initialization_comparison.csv"), check.names = FALSE, stringsAsFactors = FALSE,
    encoding = "UTF-8")
  results <- list(); state_rows <- list(); data_rows <- list(); boundary_rows <- list()
  for (i in seq_len(nrow(selected))) {
    route <- selected[i, ]; route_key <- paste(route$study, route$model, sep = "::")
    cat("BEGIN COMPILE_INITIALIZE", route_key, "\n")
    started <- proc.time()[["elapsed"]]; warnings_seen <- character(); compiled <- NULL
    prep <- NULL; compiler_invoked <- FALSE; error_stage <- ""; error_message <- ""
    status <- "FAIL_PREPARATION_IDENTITY"; init_check_status <- "NOT_RUN"; data_check_status <- "NOT_RUN"
    counter_method <- "NOT_AVAILABLE"; counter_value <- NA_integer_; counter_status <- "NOT_AVAILABLE"
    class_status <- "NOT_RUN"; nchain_status <- "NOT_RUN"; rng_status <- "NOT_RUN"
    model_text_status <- "NOT_RUN"; nodes_checked <- 0L; nodes_unsupported <- 0L; data_nodes_checked <- 0L
    boundary_capture <- new.env(parent = emptyenv())
    route_observer <- function(model_text, data, inits, n.chains, n.adapt) {
      compiler_invoked <<- TRUE
      boundary_capture$model_text_sha256 <- digest::digest(model_text, algo = "sha256", serialize = FALSE)
      boundary_capture$data_sha256 <- digest::digest(data, algo = "sha256")
      boundary_capture$initial_values_sha256 <- digest::digest(inits, algo = "sha256")
      boundary_capture$n.chains <- n.chains; boundary_capture$n.adapt <- n.adapt
      if (!is.null(observer)) observer(model_text = model_text, data = data, inits = inits,
        n.chains = n.chains, n.adapt = n.adapt)
    }
    tryCatch(withCallingHandlers({
      prepare_fun <- env[[paste0("prepare_refit_", route$study)]]
      prep <- prepare_fun(route$model)
      accepted_init <- accepted_inits[accepted_inits$study == route$study &
        accepted_inits$model == route$model, , drop = FALSE]
      init_hash <- digest::digest(prep$initial_values, algo = "sha256")
      if (nrow(accepted_init) != 1L || accepted_init$status != "PASS" ||
          accepted_init$prepared_sha256 != init_hash ||
          !all(prep$comparison$status == "PASS") || prep$config$chains != as.integer(route$chains) ||
          paste(vapply(prep$initial_values, function(x) as.integer(x$.RNG.seed), integer(1)), collapse = ";") != route$chain_seeds ||
          paste(vapply(prep$initial_values, function(x) as.character(x$.RNG.name), character(1)), collapse = ";") != route$chain_rng)
        stop("Accepted Spec 11A preparation/init/chain identity differs.", call. = FALSE)
      status <- "FAIL_COMPILE_INITIALIZE"; error_stage <- "jags.model compile/initialize"
      compiled <- refit_compile_boundary(prep$model_text, prep$jags_data, prep$initial_values,
        prep$config$chains, n.adapt = 0L, compiler = compiler, observer = route_observer)
      if (!inherits(compiled, "jags")) stop("Compiler result is not a live jags object.", call. = FALSE)
      class_status <- "PASS_LIVE_JAGS"
      nchain_status <- if (identical(as.integer(compiled$nchain()), as.integer(prep$config$chains)))
        "PASS_CHAIN_COUNT" else "FAIL_CHAIN_COUNT"
      if (nchain_status != "PASS_CHAIN_COUNT") stop("Initialized chain count differs.", call. = FALSE)
      model_text_status <- if (identical(compiled$model(), refit_model_lines(prep$model_text)))
        "PASS_MODEL_TEXT" else "FAIL_MODEL_TEXT"
      if (model_text_status != "PASS_MODEL_TEXT") stop("Compiled model text differs from verified text.", call. = FALSE)
      counter_method <- "jags_object$iter()"; counter_value <- as.integer(compiled$iter())
      counter_status <- if (identical(counter_value, 0L)) "PASS_ZERO_ITERATIONS" else "FAIL_NONZERO_ITERATIONS"
      if (counter_status != "PASS_ZERO_ITERATIONS") stop("JAGS iteration counter is nonzero.", call. = FALSE)
      sr <- refit_inspect_initial_state(prep, compiled); state_rows[[length(state_rows) + 1L]] <- sr
      nodes_checked <- sum(sr$checked_entries[sr$status %in% c("PASS_DEFINED_ENTRIES", "PASS_RNG_IDENTITY")])
      nodes_unsupported <- sum(startsWith(sr$status, "UNSUPPORTED"))
      init_check_status <- if (any(startsWith(sr$status, "FAIL"))) "FAIL_INITIAL_STATE_CHECK" else "PASS_INITIAL_STATE"
      rng_status <- if (all(sr$status[sr$node == ".RNG.name"] == "PASS_RNG_IDENTITY"))
        "PASS_RNG_IDENTITIES" else "FAIL_RNG_IDENTITIES"
      if (init_check_status != "PASS_INITIAL_STATE" || rng_status != "PASS_RNG_IDENTITIES")
        stop("Read-only initialized-state comparison failed.", call. = FALSE)
      dr <- refit_inspect_compiled_data(prep, compiled); data_rows[[length(data_rows) + 1L]] <- dr
      data_nodes_checked <- sum(dr$status == "PASS_SHARED_DATA")
      data_check_status <- if (any(startsWith(dr$status, "FAIL"))) "FAIL_COMPILED_DATA" else "PASS_COMPILED_DATA"
      if (data_check_status != "PASS_COMPILED_DATA") stop("Read-only compiled-data comparison failed.", call. = FALSE)
      status <- "PASS_COMPILE_INITIALIZE"; error_stage <- ""; error_message <- ""
    }, warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
    }), error = function(e) {
      error_message <<- conditionMessage(e)
      if (status == "FAIL_COMPILE_INITIALIZE" && grepl("state|chain count|model text|iteration|compiled-data", error_message, ignore.case = TRUE))
        status <<- "FAIL_INITIAL_STATE_CHECK"
    })
    elapsed <- proc.time()[["elapsed"]] - started
    if (exists("model_text_sha256", boundary_capture, inherits = FALSE)) {
      boundary_rows[[length(boundary_rows) + 1L]] <- data.frame(study = route$study, model = route$model,
        model_text_sha256 = boundary_capture$model_text_sha256, data_sha256 = boundary_capture$data_sha256,
        initial_values_sha256 = boundary_capture$initial_values_sha256,
        n_chains = boundary_capture$n.chains, n_adapt = boundary_capture$n.adapt,
        exact_prepared_objects = identical(boundary_capture$model_text_sha256,
          digest::digest(prep$model_text, algo = "sha256", serialize = FALSE)) &&
          identical(boundary_capture$data_sha256, digest::digest(prep$jags_data, algo = "sha256")) &&
          identical(boundary_capture$initial_values_sha256, digest::digest(prep$initial_values, algo = "sha256")),
        status = "PASS_BOUNDARY_CAPTURE", stringsAsFactors = FALSE)
    }
    warning_class <- if (!length(warnings_seen)) "NONE" else if (all(grepl("Unused variable|Unused initial value", warnings_seen)))
      "UNUSED_DATA_OR_INIT" else "WARNING_REVIEW"
    init_hash_value <- if (is.null(prep)) NA_character_ else digest::digest(prep$initial_values, algo = "sha256")
    results[[length(results) + 1L]] <- data.frame(study = route$study, model = route$model,
      route_key = route_key, authority_role = route$authority_role,
      historical_model_status = route$convergence_decision, manuscript_primary = route$manuscript_primary,
      compilation_status = status, compiler_invoked = compiler_invoked,
      chain_count = if (is.null(prep)) NA_integer_ else prep$config$chains,
      frame_rows = if (is.null(prep)) NA_integer_ else nrow(prep$label_frame),
      frame_columns = if (is.null(prep)) NA_integer_ else ncol(prep$label_frame),
      model_source_sha256 = if (is.null(prep)) NA_character_ else prep$identity$model_sha256,
      model_text_sha256 = if (is.null(prep)) NA_character_ else prep$identity$model_text_sha256,
      model_ready_sha256 = if (is.null(prep)) NA_character_ else prep$identity$model_ready_sha256,
      initial_values_sha256 = init_hash_value,
      prepared_comparison_status = if (is.null(prep)) "NOT_RUN" else paste(unique(prep$comparison$status), collapse = ";"),
      chain_seeds = route$chain_seeds, chain_rng = route$chain_rng,
      r_initialization_rng = "Mersenne-Twister;Inversion;Rejection", n_adapt_passed = 0L,
      counter_method = counter_method, counter_value = counter_value, counter_status = counter_status,
      class_status = class_status, nchain_status = nchain_status, model_text_status = model_text_status,
      initial_state_status = init_check_status, initial_entries_checked = nodes_checked,
      initial_nodes_unsupported = nodes_unsupported, rng_identity_status = rng_status,
      compiled_data_status = data_check_status, compiled_data_nodes_checked = data_nodes_checked,
      warning_count = length(warnings_seen), warning_classification = warning_class,
      warnings = paste(unique(warnings_seen), collapse = " | "), error_stage = error_stage,
      error_message = error_message, elapsed_seconds = round(elapsed, 3), stringsAsFactors = FALSE)
    cat("END COMPILE_INITIALIZE", route_key, status, "counter=", counter_value,
        "warnings=", length(warnings_seen), "elapsed=", round(elapsed, 3), "\n")
    compiled <- NULL; invisible(gc(verbose = FALSE))
  }
  result <- do.call(rbind, results)
  state <- if (length(state_rows)) do.call(rbind, state_rows) else data.frame()
  compiled_data <- if (length(data_rows)) do.call(rbind, data_rows) else data.frame()
  boundary <- if (length(boundary_rows)) do.call(rbind, boundary_rows) else data.frame()
  runtime <- if (actual_runtime) refit_compilation_runtime() else data.frame(component = "compiler", value = "injected test double")
  if (write_evidence) {
    if (is.null(evidence_dir)) evidence_dir <- file.path(root, "validation", "evidence", "refit_compilation")
    dir.create(evidence_dir, recursive = TRUE, showWarnings = FALSE)
    refit_compilation_write(result, file.path(evidence_dir, "route_compilation_results.csv"))
    refit_compilation_write(state, file.path(evidence_dir, "initial_state_checks.csv"))
    refit_compilation_write(compiled_data, file.path(evidence_dir, "compiled_data_checks.csv"))
    refit_compilation_write(boundary, file.path(evidence_dir, "compiler_boundary_receipts.csv"))
    refit_compilation_write(runtime, file.path(evidence_dir, "runtime_versions_modules.csv"))
  }
  invisible(list(results = result, state = state, compiled_data = compiled_data,
    boundary = boundary, runtime = runtime))
}

refit_compilation_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  if ("--load-only" %in% args) {
    if (length(args) != 1L) stop("--load-only cannot be combined with selectors.", call. = FALSE)
    return(invisible(NULL))
  }
  study_arg <- grep("^--study=", args, value = TRUE)
  model_arg <- grep("^--model=", args, value = TRUE)
  evidence_arg <- grep("^--evidence-dir=", args, value = TRUE)
  recognized <- c(study_arg, model_arg, evidence_arg)
  if (length(recognized) != length(args) || length(study_arg) != 1L ||
      length(model_arg) > 1L || length(evidence_arg) > 1L)
    stop("Use exactly one --study= selector and at most one --model= and --evidence-dir=.", call. = FALSE)
  study <- sub("^--study=", "", study_arg)
  model <- if (length(model_arg)) sub("^--model=", "", model_arg) else NULL
  evidence <- if (length(evidence_arg)) sub("^--evidence-dir=", "", evidence_arg) else NULL
  checked <- check_refit_compilation(study = study, model = model, evidence_dir = evidence)
  ok <- all(checked$results$compilation_status == "PASS_COMPILE_INITIALIZE")
  cat("Spec 14 compile/initialize:", sum(checked$results$compilation_status == "PASS_COMPILE_INITIALIZE"),
      "of", nrow(checked$results), "routes PASS; adaptation/update/sampling NOT_RUN.\n")
  if (!ok) quit(save = "no", status = 1L, runLast = FALSE)
  invisible(checked)
}

if (sys.nframe() == 0L) refit_compilation_cli()
