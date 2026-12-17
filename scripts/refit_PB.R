#!/usr/bin/env Rscript

# Preparation-only entry point for the retained Pamehac Brook models.
# Sourcing this file defines functions only. Direct CLI use prepares and checks
# all models; it never invokes JAGS.

refit_PB_root <- function() {
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "provenance", "retained_fit_index.csv"))) {
    stop("Run from the restoration-analysis project root.", call. = FALSE)
  }
  root
}

refit_PB_registry <- function() {
  data.frame(
    model = c("M12_did_restoration", "M12_psl_did_restoration",
              "M12_zip_did_restoration", "M12_zip_trt_psi_did_restoration"),
    model_path = file.path("models", "PB", c(
      "m12_did_restoration_d.R", "m12_psl_d.R",
      "m12_zip_did_restoration_d.R", "m12_zip_trt_psi_did_restoration_d.R")),
    embedded_object = c("jags_m12", "jags_m12_psl", "jags_m12_zip", "jags_m12_zip_trt"),
    fit_record = file.path(
      "provenance", "contracts", "model_reporting", "PB", "diagnostics",
      paste0("fit_record_", c("M12_did_restoration", "M12_psl_did_restoration",
                              "M12_zip_did_restoration",
                              "M12_zip_trt_psi_did_restoration"), ".csv")),
    stringsAsFactors = FALSE
  )
}

refit_PB_drop_index <- function(x) {
  bad <- names(x) == "" | grepl("^X($|\\.)", names(x))
  x[, !bad, drop = FALSE]
}

refit_PB_extract_model <- function(path, object_name) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  start_pattern <- paste0("^\\s*", object_name, "\\s*<-\\s*\\\"")
  start <- grep(start_pattern, lines)
  if (length(start) != 1L) stop("Could not uniquely locate embedded model: ", object_name, call. = FALSE)
  first <- sub(start_pattern, "", lines[start])
  tail_lines <- lines[seq.int(start + 1L, length(lines))]
  end_rel <- grep("^\\s*\\\"\\s*$", tail_lines)[1]
  if (is.na(end_rel)) stop("Could not locate embedded model closing quote.", call. = FALSE)
  body <- if (end_rel == 1L) character() else tail_lines[seq_len(end_rel - 1L)]
  paste(c(first, body), collapse = "\n")
}

refit_PB_with_rng <- function(seed, code) {
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  set.seed(seed)
  force(code)
}

refit_PB_compare <- function(rebuilt, reference) {
  keys <- c("year", "station", "species")
  if (!identical(names(rebuilt), names(reference))) stop("PB rebuilt column order differs from reference.", call. = FALSE)
  if (nrow(rebuilt) != nrow(reference)) stop("PB rebuilt row count differs from reference.", call. = FALSE)
  key <- function(x) do.call(paste, c(lapply(x[keys], as.character), sep = "|"))
  if (!identical(key(rebuilt), key(reference))) stop("PB rebuilt key order differs from reference.", call. = FALSE)
  for (nm in names(reference)) {
    a <- rebuilt[[nm]]; b <- reference[[nm]]
    ok <- if (is.numeric(a) && is.numeric(b)) {
      identical(is.na(a), is.na(b)) && all(abs(a - b) <= 1e-10, na.rm = TRUE)
    } else identical(as.character(a), as.character(b))
    if (!ok) stop("PB rebuilt values differ in column: ", nm, call. = FALSE)
  }
  data.frame(check = c("row_count", "column_order", "key_order", "all_values"),
             status = "PASS", detail = c(nrow(reference), length(reference), nrow(reference),
                                          paste0(length(reference), " columns")),
             stringsAsFactors = FALSE)
}

refit_PB_rebuild <- function(root) {
  source_path <- file.path(root, "data", "corrected", "PB", "EF_NL_tab1_area_LF.csv")
  x <- refit_PB_drop_index(read.csv(source_path, check.names = FALSE,
                                     stringsAsFactors = FALSE, fileEncoding = "UTF-8"))
  out <- data.frame(
    year = as.integer(x$Year), station = as.character(x$Station), species = x$Species,
    n1 = as.integer(x$abun_1), n2 = as.integer(x$abun_2), n3 = as.integer(x$abun_3),
    bio1 = as.numeric(x$bio.sum_1), bio2 = as.numeric(x$bio.sum_2), bio3 = as.numeric(x$bio.sum_3),
    name = as.character(x$name), area = as.numeric(x$area), stringsAsFactors = FALSE
  )
  out <- out[!out$station %in% c("5B", "9") & !(out$species == "ASYOY" & out$year == 1992L), ]
  out$ntot <- out$n1 + out$n2 + out$n3
  out$group <- ifelse(out$species %in% c("ASYOY", "BTYOY"), "0+", "1+")
  out$prior_driven <- out$ntot == 0L
  out$treatment <- ifelse(out$station %in% c("6", "7"), "Control", "Treatment")
  out <- out[order(out$year, out$station,
                   match(out$species, c("AS", "ASYOY", "BT", "BTYOY"))), ]
  rownames(out) <- NULL
  out
}

refit_PB_inits <- function(model, prep) {
  refit_PB_with_rng(42L, {
    n <- nrow(prep$label_frame)
    base <- list(
      list(mu_p = -0.5, sigma_p = 0.3, sigma_year = rep(0.3, 4), sigma_delta = rep(0.3, 4),
           alpha_year = matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4),
           delta_year = matrix(rnorm(prep$n_post_years * 4, 0, .1), prep$n_post_years, 4),
           logit_p = rep(0, n), log_d = prep$log_d_init - log(2), log_mu_d = rep(-3, 4),
           sigma_d = rep(1.5, 4), N = as.integer(prep$label_frame$ntot + 10L),
           .RNG.name = "base::Wichmann-Hill", .RNG.seed = 1L),
      list(mu_p = 0, sigma_p = 0.7, sigma_year = rep(0.7, 4), sigma_delta = rep(0.7, 4),
           alpha_year = matrix(0, prep$n_years, 4), delta_year = matrix(0, prep$n_post_years, 4),
           logit_p = rep(0, n), log_d = prep$log_d_init, log_mu_d = rep(-2.3, 4),
           sigma_d = rep(1, 4), N = as.integer(prep$label_frame$ntot + 10L),
           .RNG.name = "base::Marsaglia-Multicarry", .RNG.seed = 2L),
      list(mu_p = 0.5, sigma_p = 1.5, sigma_year = rep(1.5, 4), sigma_delta = rep(1.5, 4),
           alpha_year = matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4),
           delta_year = matrix(rnorm(prep$n_post_years * 4, 0, .1), prep$n_post_years, 4),
           logit_p = rep(0, n), log_d = prep$log_d_init + log(2), log_mu_d = rep(-1.6, 4),
           sigma_d = rep(.7, 4), N = as.integer(prep$label_frame$ntot + 10L),
           .RNG.name = "base::Super-Duper", .RNG.seed = 3L)
    )
    if (model == "M12_psl_did_restoration") for (ch in seq_along(base)) {
      base[[ch]]$mu_p <- rep(base[[ch]]$mu_p, 4); base[[ch]]$sigma_p <- rep(base[[ch]]$sigma_p, 4)
    }
    if (model %in% c("M12_zip_did_restoration", "M12_zip_trt_psi_did_restoration")) {
      z <- as.integer(rowSums(prep$jags_data$C) > 0)
      for (ch in seq_along(base)) {
        base[[ch]]$z <- z; base[[ch]]$N[z == 0L] <- 0L
        base[[ch]]$psi <- if (model == "M12_zip_did_restoration") rep(.5, 4) else matrix(.5, 4, 2)
      }
    }
    base
  })
}

refit_PB_monitors <- function(model) {
  base <- c("N", "p", "d", "mu_p", "sigma_p", "p_mean", "log_mu_d", "sigma_d",
            "alpha_year", "sigma_year", "delta_year", "sigma_delta", "log_lik", "log_d_rep")
  if (model == "M12_zip_did_restoration") c(base, "z", "psi") else
    if (model == "M12_zip_trt_psi_did_restoration") c(base, "z", "psi", "psi_diff") else base
}

prepare_refit_PB <- function(model = NULL) {
  if (is.null(model)) {
    ids <- refit_PB_registry()$model
    return(setNames(lapply(ids, prepare_refit_PB), ids))
  }
  if (length(model) != 1L) stop("Specify exactly one PB model.", call. = FALSE)
  root <- refit_PB_root(); registry <- refit_PB_registry()
  row <- registry[registry$model == model, , drop = FALSE]
  if (nrow(row) != 1L) stop("Unknown retained PB model: ", model, call. = FALSE)
  if (!requireNamespace("digest", quietly = TRUE)) stop("Preparation requires package: digest", call. = FALSE)
  rebuilt <- refit_PB_rebuild(root)
  reference_path <- file.path(root, "data", "model_ready", "PB", "PB_model_ready_LF_no_asyoy_1992.csv")
  reference <- read.csv(reference_path, check.names = FALSE, stringsAsFactors = FALSE,
                        fileEncoding = "UTF-8")
  comparison <- refit_PB_compare(rebuilt, reference)
  model_path <- file.path(root, row$model_path)
  model_text <- refit_PB_extract_model(model_path, row$embedded_object)
  record <- read.csv(file.path(root, row$fit_record), check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(digest::digest(file = model_path, algo = "sha256", serialize = FALSE), record$model_sha256)) {
    stop("PB model source hash differs from the retained fit record.", call. = FALSE)
  }
  if (!identical(digest::digest(model_text, algo = "sha256", serialize = FALSE), record$model_text_sha256)) {
    stop("PB embedded model text differs from the retained fit record.", call. = FALSE)
  }
  reference_sha256 <- digest::digest(file = reference_path, algo = "sha256", serialize = FALSE)
  if (!identical(reference_sha256, record$data_sha256)) stop("PB model-ready reference hash differs from the fit record.", call. = FALSE)
  corrected_path <- file.path(root, "data", "corrected", "PB", "EF_NL_tab1_area_LF.csv")
  years <- c(1990L, 1991L, 1992L, 1996L, 2016L); post_years <- c(1991L, 1992L, 1996L, 2016L)
  sp <- c("AS", "ASYOY", "BT", "BTYOY")
  C <- as.matrix(rebuilt[c("n1", "n2", "n3")]); storage.mode(C) <- "integer"
  treat <- as.integer(rebuilt$treatment == "Treatment"); post <- as.integer(rebuilt$year %in% post_years)
  data_list <- list(n_units = nrow(rebuilt), C = C, area = as.numeric(rebuilt$area),
                    sp_idx = match(rebuilt$species, sp), year_idx = match(rebuilt$year, years),
                    n_years = length(years), treat = treat, ctrl = 1L - treat, post = post,
                    post_year_idx = as.integer(ifelse(post == 1L, match(rebuilt$year, post_years), 1L)),
                    n_post_years = length(post_years))
  prep <- list(study = "PB", model = model, model_path = normalizePath(model_path, winslash = "/"),
               source_kind = "embedded_r", embedded_object = row$embedded_object,
               model_text = model_text, jags_data = data_list, label_frame = rebuilt,
               n_years = length(years), n_post_years = length(post_years),
               log_d_init = log(pmax((rebuilt$ntot + 1) / rebuilt$area, 1e-4)),
               monitors = refit_PB_monitors(model), comparison = comparison,
               config = list(classification = "RECORDED_HISTORICAL",
                             chains = as.integer(record$chains), adapt = as.integer(record$adapt),
                             burn = as.integer(record$burn), iterations = as.integer(record$iterations),
                             thin = as.integer(record$thin), stored_per_chain = as.integer(record$stored_per_chain),
                             chain_seeds = record$chain_seeds, chain_rng = record$chain_rng,
                             r_initialization_rng = c("Mersenne-Twister", "Inversion", "Rejection"),
                             r_initialization_rng_classification = "NEW_FORWARD_RNG_POLICY",
                             historical_R_rng_kind = "UNKNOWN_NOT_RECORDED",
                             historical_JAGS_version = "UNKNOWN_NOT_RECORDED",
                             forward_runtime_compatibility = "NOT_RUN",
                             forward_output_policy = "NEW_FORWARD_DESTINATION_ONLY"),
               identity = list(model_sha256 = record$model_sha256,
                               model_text_sha256 = record$model_text_sha256,
                               model_ready_path = normalizePath(reference_path, winslash = "/"),
                               model_ready_sha256 = reference_sha256,
                               corrected_input_paths = normalizePath(corrected_path, winslash = "/"),
                               corrected_input_sha256 = digest::digest(file = corrected_path, algo = "sha256", serialize = FALSE),
                               fit_record = normalizePath(file.path(root, row$fit_record), winslash = "/")))
  prep$initial_values <- refit_PB_inits(model, prep)
  if (model == "M12_zip_trt_psi_did_restoration") prep$jags_data$trt_idx <- prep$jags_data$treat + 1L
  prep
}

run_refit_PB <- function(model, output_dir) {
  prep <- prepare_refit_PB(model)
  root <- refit_PB_root()
  candidate_root <- normalizePath(file.path(root, "fits", "refit_candidates"), winslash = "/", mustWork = FALSE)
  destination <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
  relative <- substring(destination, nchar(candidate_root) + 2L)
  parts <- strsplit(relative, "/", fixed = TRUE)[[1]]
  if (!startsWith(paste0(destination, "/"), paste0(candidate_root, "/")) ||
      length(parts) != 2L || !nzchar(parts[1]) || parts[2] != "PB") {
    stop("output_dir must be fits/refit_candidates/<run_id>/PB.", call. = FALSE)
  }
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
  saveRDS(list(study = "PB", model_id = model, model_label = model, completed = TRUE,
               samples = samples, frame = prep$label_frame, provenance = provenance),
          target, compress = TRUE)
  normalizePath(target, winslash = "/", mustWork = TRUE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(setdiff(args, "--prepare-only"))) stop("Only --prepare-only is supported by the CLI.", call. = FALSE)
  prepared <- prepare_refit_PB()
  cat("PB preparation PASS: ", length(prepared), " models; ",
      nrow(prepared[[1]]$label_frame), " rows; compilation/adaptation/burn/sampling NOT_RUN.\n", sep = "")
}
