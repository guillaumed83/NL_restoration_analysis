#!/usr/bin/env Rscript

# Preparation-only entry point for the retained Granite Canal models.
# Sourcing defines functions only; direct CLI use performs deterministic
# preparation and identity checks without invoking JAGS.

refit_GC_root <- function() {
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "provenance", "retained_fit_index.csv"))) {
    stop("Run from the restoration-analysis project root.", call. = FALSE)
  }
  root
}

refit_GC_registry <- function() {
  ids <- c("M13", "M13b", "M13c", "m13c_psl", "m13c_zip", "m13c_zip_hab_psi")
  data.frame(
    model = ids,
    model_path = file.path("models", "GC", c("m13_gc.R", "m13b_gc.R", "m13c.bug", "m13c_psl.bug",
                                              "m13c_zip.bug", "m13c_zip_hab_psi.bug")),
    source_kind = c("embedded_r", "embedded_r", rep("bug", 4)),
    embedded_object = c("jags_m13", "jags_m13b", rep(NA_character_, 4)),
    fit_record = file.path("provenance", "contracts", "model_reporting",
      "GC", "diagnostics",
      paste0("fit_record_", ids, ".csv")),
    stringsAsFactors = FALSE
  )
}

refit_GC_drop_index <- function(x) {
  bad <- names(x) == "" | grepl("^X($|\\.)", names(x)); x[, !bad, drop = FALSE]
}

refit_GC_model_text <- function(path, kind, object_name) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (kind == "bug") return(paste(lines, collapse = "\n"))
  pattern <- paste0("^\\s*", object_name, "\\s*<-\\s*\\\"")
  start <- grep(pattern, lines)
  if (length(start) != 1L) stop("Could not uniquely locate GC embedded model.", call. = FALSE)
  first <- sub(pattern, "", lines[start]); tail_lines <- lines[seq.int(start + 1L, length(lines))]
  end_rel <- grep("^\\s*\\\"\\s*$", tail_lines)[1]
  if (is.na(end_rel)) stop("Could not locate GC embedded model closing quote.", call. = FALSE)
  body <- if (end_rel == 1L) character() else tail_lines[seq_len(end_rel - 1L)]
  paste(c(first, body), collapse = "\n")
}

refit_GC_with_rng <- function(seed, code) {
  old_kind <- RNGkind(); had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, .GlobalEnv) else
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  set.seed(seed); force(code)
}

refit_GC_compare <- function(rebuilt, reference) {
  if (!identical(names(rebuilt), names(reference))) stop("GC rebuilt column order differs from reference.", call. = FALSE)
  if (nrow(rebuilt) != nrow(reference)) stop("GC rebuilt row count differs from reference.", call. = FALSE)
  key <- function(x) paste(x$year, as.character(x$station), x$species, sep = "|")
  if (!identical(key(rebuilt), key(reference))) stop("GC rebuilt key order differs from reference.", call. = FALSE)
  for (nm in names(reference)) {
    a <- rebuilt[[nm]]; b <- reference[[nm]]
    ok <- if (is.numeric(a) && is.numeric(b)) identical(is.na(a), is.na(b)) &&
      all(abs(a - b) <= 1e-8, na.rm = TRUE) else identical(as.character(a), as.character(b))
    if (!ok) stop("GC rebuilt values differ in column: ", nm, call. = FALSE)
  }
  data.frame(check = c("row_count", "column_order", "key_order", "all_values"), status = "PASS",
             detail = c(nrow(reference), length(reference), nrow(reference), paste0(length(reference), " columns")),
             stringsAsFactors = FALSE)
}

refit_GC_rebuild <- function(root) {
  x <- refit_GC_drop_index(read.csv(file.path(root, "data", "corrected", "GC", "df_tab1_area_GC_LF.csv"),
                                    check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8"))
  x$Year <- as.integer(x$Year); x$Station <- as.character(x$Station)
  x$habitat <- ifelse(grepl("Run$", x$Station), "MC-Run",
                      ifelse(grepl("Riffle$", x$Station), "MC-Riffle", "SC-Run"))
  x$station <- x$Station; x$year <- x$Year; x$species <- x$Species
  x$n1 <- as.integer(x$abun_1); x$n2 <- as.integer(x$abun_2); x$n3 <- as.integer(x$abun_3)
  x$area <- as.numeric(x$area); x$hab_type <- x$habitat
  x$station_label <- ifelse(x$hab_type == "SC-Run", paste0("SC", x$station), x$station)
  x$ntot <- x$n1 + x$n2 + x$n3; x$prior_driven <- x$ntot == 0L
  x <- x[order(x$year, x$station, match(x$species, c("AS", "ASYOY", "BT", "BTYOY"))), ]
  rownames(x) <- NULL; x
}

refit_GC_beta_hab <- function(n_hab, sd_value) {
  x <- matrix(NA_real_, n_hab, 4)
  x[2:n_hab, ] <- if (sd_value == 0) 0 else matrix(rnorm((n_hab - 1L) * 4L, 0, sd_value), n_hab - 1L, 4)
  x
}

refit_GC_beta_hab_year <- function(n_years, n_hab, sd_value) {
  x <- array(NA_real_, dim = c(n_years, n_hab, 4L))
  for (k in 2:n_hab) x[, k, ] <- if (sd_value == 0) 0 else
    matrix(rnorm(n_years * 4L, 0, sd_value), nrow = n_years)
  x
}

refit_GC_common_chain <- function(ch, prep) {
  scale <- c(.3, .7, 1.5)[ch]
  list(mu_p = c(-.5, 0, .5)[ch], sigma_p = scale, sigma_year = rep(scale, 4),
       sigma_d = rep(c(1.41, 1, .71)[ch], 4), logit_p = rep(0, nrow(prep$label_frame)),
       log_d = prep$log_d_init + c(-log(2), 0, log(2))[ch],
       log_mu_d = rep(c(-3, -2.3, -1.6)[ch], 4), N = as.integer(prep$label_frame$ntot + 10L),
       .RNG.name = c("base::Wichmann-Hill", "base::Marsaglia-Multicarry", "base::Super-Duper")[ch],
       .RNG.seed = as.integer(ch))
}

refit_GC_inits <- function(model, prep) {
  if (model == "M13") return(refit_GC_with_rng(42L, {
    beta <- list(refit_GC_beta_hab(prep$n_hab, .1), refit_GC_beta_hab(prep$n_hab, 0),
                 refit_GC_beta_hab(prep$n_hab, .1))
    lapply(1:3, function(ch) {
      x <- refit_GC_common_chain(ch, prep); x$beta_hab <- beta[[ch]]
      x$alpha_year <- if (ch == 2L) matrix(0, prep$n_years, 4) else matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4)
      x
    })
  }))
  if (model == "M13b") return(refit_GC_with_rng(42L, lapply(1:3, function(ch) {
    x <- refit_GC_common_chain(ch, prep)
    x$alpha_year <- if (ch == 2L) matrix(0, prep$n_years, 4) else matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4)
    x$beta_hab_year <- refit_GC_beta_hab_year(prep$n_years, prep$n_hab, if (ch == 2L) 0 else .1)
    x
  })))
  lapply(1:3, function(ch) refit_GC_with_rng(42L + ch, {
    x <- refit_GC_common_chain(ch, prep); sd_init <- if (ch == 2L) 0 else .1
    x$mu_beta_hab <- refit_GC_beta_hab(prep$n_hab, sd_init)
    x$sigma_beta <- rep(c(.3, .7, 1.5)[ch], 4)
    x$alpha_year <- if (ch == 2L) matrix(0, prep$n_years, 4) else matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4)
    x$beta_hab_year <- refit_GC_beta_hab_year(prep$n_years, prep$n_hab, sd_init)
    if (model == "m13c_psl") { x$mu_p <- rep(x$mu_p, 4); x$sigma_p <- rep(x$sigma_p, 4); x$.RNG.seed <- ch + 10L }
    if (model %in% c("m13c_zip", "m13c_zip_hab_psi")) {
      z <- as.integer(rowSums(prep$jags_data$C) > 0); x$z <- z; x$N[z == 0L] <- 0L
      x$psi <- if (model == "m13c_zip") rep(.5, 4) else matrix(.5, 4, prep$n_hab)
      x$.RNG.seed <- ch + if (model == "m13c_zip") 20L else 30L
    }
    x
  }))
}

refit_GC_monitors <- function(model) {
  base <- c("N", "p", "d", "mu_p", "sigma_p", "p_mean", "log_mu_d", "sigma_d",
            "alpha_year", "sigma_year", "log_lik", "log_d_rep")
  if (model == "M13") return(c(base, "beta_hab"))
  if (model == "M13b") return(c(base, "beta_hab_year"))
  h <- c(base, "sigma_beta", "mu_beta_hab", "beta_hab_year")
  if (model == "m13c_zip") c(h, "z", "psi") else
    if (model == "m13c_zip_hab_psi") c(h, "z", "psi", "psi_diff") else h
}

prepare_refit_GC <- function(model = NULL) {
  if (is.null(model)) { ids <- refit_GC_registry()$model; return(setNames(lapply(ids, prepare_refit_GC), ids)) }
  if (length(model) != 1L) stop("Specify exactly one GC model.", call. = FALSE)
  root <- refit_GC_root(); registry <- refit_GC_registry(); row <- registry[registry$model == model, , drop = FALSE]
  if (nrow(row) != 1L) stop("Unknown retained GC model: ", model, call. = FALSE)
  if (!requireNamespace("digest", quietly = TRUE)) stop("Preparation requires package: digest", call. = FALSE)
  rebuilt <- refit_GC_rebuild(root)
  reference_path <- file.path(root, "data", "model_ready", "GC", "model_ready_gc.csv")
  reference <- read.csv(reference_path, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  comparison <- refit_GC_compare(rebuilt, reference)
  model_path <- file.path(root, row$model_path); text <- refit_GC_model_text(model_path, row$source_kind, row$embedded_object)
  record <- read.csv(file.path(root, row$fit_record), check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(digest::digest(file = model_path, algo = "sha256", serialize = FALSE), record$model_sha256) ||
      !identical(digest::digest(text, algo = "sha256", serialize = FALSE), record$model_text_sha256)) {
    stop("GC model identity differs from the retained fit record.", call. = FALSE)
  }
  reference_sha256 <- digest::digest(file = reference_path, algo = "sha256", serialize = FALSE)
  if (!identical(reference_sha256, record$data_sha256)) stop("GC model-ready reference hash differs from the fit record.", call. = FALSE)
  corrected_path <- file.path(root, "data", "corrected", "GC", "df_tab1_area_GC_LF.csv")
  years <- c(2004L, 2005L, 2007L, 2009L, 2016L); habitats <- c("MC-Run", "MC-Riffle", "SC-Run")
  sp <- c("AS", "ASYOY", "BT", "BTYOY"); C <- as.matrix(rebuilt[c("n1", "n2", "n3")]); storage.mode(C) <- "integer"
  data_list <- list(n_units = nrow(rebuilt), C = C, area = as.numeric(rebuilt$area),
    sl_idx = match(rebuilt$species, sp), year_idx = match(rebuilt$year, years),
    hab_idx = match(rebuilt$hab_type, habitats), n_years = length(years), n_hab = length(habitats))
  prep <- list(study = "GC", model = model, model_path = normalizePath(model_path, winslash = "/"),
    source_kind = row$source_kind, embedded_object = row$embedded_object, model_text = text,
    jags_data = data_list, label_frame = rebuilt, n_years = length(years), n_hab = length(habitats),
    log_d_init = log(pmax((rebuilt$ntot + 1) / rebuilt$area, 1e-4)),
    monitors = refit_GC_monitors(model), comparison = comparison,
    config = list(classification = "RECORDED_HISTORICAL", chains = as.integer(record$chains),
      adapt = as.integer(record$adapt), burn = as.integer(record$burn), iterations = as.integer(record$iterations),
      thin = as.integer(record$thin), stored_per_chain = as.integer(record$stored_per_chain),
      chain_seeds = record$chain_seeds, chain_rng = record$chain_rng,
      r_initialization_rng = c("Mersenne-Twister", "Inversion", "Rejection"),
      r_initialization_rng_classification = "NEW_FORWARD_RNG_POLICY",
      historical_R_rng_kind = "UNKNOWN_NOT_RECORDED",
      historical_JAGS_version = "UNKNOWN_NOT_RECORDED", forward_runtime_compatibility = "NOT_RUN",
      forward_output_policy = "NEW_FORWARD_DESTINATION_ONLY"),
    identity = list(model_sha256 = record$model_sha256, model_text_sha256 = record$model_text_sha256,
      model_ready_path = normalizePath(reference_path, winslash = "/"),
      model_ready_sha256 = reference_sha256,
      corrected_input_paths = normalizePath(corrected_path, winslash = "/"),
      corrected_input_sha256 = digest::digest(file = corrected_path, algo = "sha256", serialize = FALSE),
      fit_record = normalizePath(file.path(root, row$fit_record), winslash = "/")))
  prep$initial_values <- refit_GC_inits(model, prep); prep
}

run_refit_GC <- function(model, output_dir) {
  prep <- prepare_refit_GC(model); root <- refit_GC_root()
  candidate_root <- normalizePath(file.path(root, "fits", "refit_candidates"), winslash = "/", mustWork = FALSE)
  destination <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
  relative <- substring(destination, nchar(candidate_root) + 2L); parts <- strsplit(relative, "/", fixed = TRUE)[[1]]
  if (!startsWith(paste0(destination, "/"), paste0(candidate_root, "/")) || length(parts) != 2L ||
      !nzchar(parts[1]) || parts[2] != "GC") stop("output_dir must be fits/refit_candidates/<run_id>/GC.", call. = FALSE)
  if (file.exists(destination) || dir.exists(destination)) stop("output_dir must be unused.", call. = FALSE)
  if (!requireNamespace("rjags", quietly = TRUE) || !requireNamespace("coda", quietly = TRUE)) {
    stop("A future fit requires rjags and coda; preparation does not.", call. = FALSE)
  }
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  con <- textConnection(prep$model_text); on.exit(close(con), add = TRUE)
  started <- Sys.time(); warnings_seen <- character()
  samples <- withCallingHandlers({
    jm <- rjags::jags.model(con, data = prep$jags_data, inits = prep$initial_values,
                            n.chains = prep$config$chains, n.adapt = prep$config$adapt, quiet = FALSE)
    stats::update(jm, n.iter = prep$config$burn, progress.bar = "text")
    rjags::coda.samples(jm, variable.names = prep$monitors,
                        n.iter = prep$config$iterations, thin = prep$config$thin,
                        progress.bar = "text")
  }, warning = function(w) warnings_seen <<- c(warnings_seen, conditionMessage(w)))
  target <- file.path(destination, paste0("fit_", model, ".rds"))
  provenance <- list(
    preparation = prep[c("config", "identity")], model_path = prep$model_path,
    monitored_nodes = prep$monitors, initial_values = prep$initial_values,
    JAGS_version = as.character(rjags::jags.version()), R_version = R.version.string,
    started = format(started, "%Y-%m-%dT%H:%M:%S%z"),
    completed = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), warnings = unique(warnings_seen),
    session_info = paste(capture.output(sessionInfo()), collapse = "\n"))
  saveRDS(list(study = "GC", model_id = model, model_label = model, completed = TRUE,
               samples = samples, frame = prep$label_frame, provenance = provenance),
          target, compress = TRUE)
  normalizePath(target, winslash = "/", mustWork = TRUE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(setdiff(args, "--prepare-only"))) stop("Only --prepare-only is supported by the CLI.", call. = FALSE)
  prepared <- prepare_refit_GC()
  cat("GC preparation PASS: ", length(prepared), " models; ", nrow(prepared[[1]]$label_frame),
      " rows; compilation/adaptation/burn/sampling NOT_RUN.\n", sep = "")
}
