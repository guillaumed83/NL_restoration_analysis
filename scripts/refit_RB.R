#!/usr/bin/env Rscript

# Preparation-only entry point for the retained Rose Blanche models.
# Direct CLI use never invokes JAGS; future fitting requires an explicit
# run_refit_RB() call and a new candidate destination.

refit_RB_root <- function() {
  root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (!file.exists(file.path(root, "provenance", "retained_fit_index.csv"))) {
    stop("Run from the restoration-analysis project root.", call. = FALSE)
  }
  root
}

refit_RB_registry <- function() {
  ids <- c("M13", "M13b", "M13c", "m13c_psl", "m13c_zip", "m13c_zip_trt_psi")
  data.frame(
    model = ids,
    model_path = file.path("models", "RB", c("m13_anova_glmm_rb.R", "m13b_anova_glmm_rb.R",
                                              "m13c.bug", "m13c_psl.bug", "m13c_zip.bug",
                                              "m13c_zip_trt_psi.bug")),
    source_kind = c("embedded_r", "embedded_r", rep("bug", 4)),
    embedded_object = c("jags_m13", "jags_m13b", rep(NA_character_, 4)),
    fit_record = file.path("provenance", "contracts", "model_reporting",
      "RB", "diagnostics",
      paste0("fit_record_", ids, ".csv")),
    stringsAsFactors = FALSE
  )
}

refit_RB_drop_index <- function(x) {
  bad <- names(x) == "" | grepl("^X($|\\.)", names(x))
  x[, !bad, drop = FALSE]
}

refit_RB_model_text <- function(path, kind, object_name) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (kind == "bug") return(paste(lines, collapse = "\n"))
  pattern <- paste0("^\\s*", object_name, "\\s*<-\\s*\\\"")
  start <- grep(pattern, lines)
  if (length(start) != 1L) stop("Could not uniquely locate RB embedded model.", call. = FALSE)
  first <- sub(pattern, "", lines[start]); tail_lines <- lines[seq.int(start + 1L, length(lines))]
  end_rel <- grep("^\\s*\\\"\\s*$", tail_lines)[1]
  if (is.na(end_rel)) stop("Could not locate RB embedded model closing quote.", call. = FALSE)
  body <- if (end_rel == 1L) character() else tail_lines[seq_len(end_rel - 1L)]
  paste(c(first, body), collapse = "\n")
}

refit_RB_with_rng <- function(seed, code) {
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

refit_RB_compare <- function(rebuilt, reference) {
  if (!identical(names(rebuilt), names(reference))) stop("RB rebuilt column order differs from reference.", call. = FALSE)
  if (nrow(rebuilt) != nrow(reference)) stop("RB rebuilt row count differs from reference.", call. = FALSE)
  key <- function(x) paste(x$year, as.character(x$station), x$species, sep = "|")
  if (!identical(key(rebuilt), key(reference))) stop("RB rebuilt key order differs from reference.", call. = FALSE)
  for (nm in names(reference)) {
    a <- rebuilt[[nm]]; b <- reference[[nm]]
    ok <- if (is.numeric(a) && is.numeric(b)) identical(is.na(a), is.na(b)) &&
      all(abs(a - b) <= 1e-8, na.rm = TRUE) else identical(as.character(a), as.character(b))
    if (!ok) stop("RB rebuilt values differ in column: ", nm, call. = FALSE)
  }
  data.frame(check = c("row_count", "column_order", "key_order", "all_values"), status = "PASS",
             detail = c(nrow(reference), length(reference), nrow(reference), paste0(length(reference), " columns")),
             stringsAsFactors = FALSE)
}

refit_RB_rebuild <- function(root) {
  summary <- refit_RB_drop_index(read.csv(file.path(root, "data", "corrected", "RB", "RB_df_a3_LF.csv"),
                                           check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8"))
  fish <- refit_RB_drop_index(read.csv(file.path(root, "data", "corrected", "RB", "RB_individual_LF.csv"),
                                        check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8"))
  summary$Year <- as.integer(summary$Year); summary$Station <- as.character(summary$Station)
  fish$Year <- as.integer(fish$Year); fish$Station <- as.character(fish$Station); fish$Sweep <- as.integer(fish$Sweep)
  frame <- summary[, c("Year", "Station", "Species", "type", "Area", "abun", "bio")]
  pass_counts <- aggregate(rep(1L, nrow(fish)),
    list(Year = fish$Year, Station = fish$Station, Species = fish$Species_LF, Sweep = fish$Sweep), sum)
  names(pass_counts)[5] <- "abundance"
  pass_biomass <- aggregate(as.numeric(fish$Weight.g),
    list(Year = fish$Year, Station = fish$Station, Species = fish$Species_LF, Sweep = fish$Sweep), sum, na.rm = TRUE)
  names(pass_biomass)[5] <- "biomass"
  pass_long <- merge(pass_counts, pass_biomass, by = c("Year", "Station", "Species", "Sweep"), all = TRUE)
  pass_long$abundance[is.na(pass_long$abundance)] <- 0L; pass_long$biomass[is.na(pass_long$biomass)] <- 0
  out <- frame
  for (p in 1:3) {
    z <- pass_long[pass_long$Sweep == p, c("Year", "Station", "Species", "abundance", "biomass")]
    names(z)[4:5] <- c(paste0("n", p), paste0("bio", p))
    out <- merge(out, z, by = c("Year", "Station", "Species"), all.x = TRUE, sort = FALSE)
  }
  count_cols <- paste0("n", 1:3); biomass_cols <- paste0("bio", 1:3)
  out[count_cols][is.na(out[count_cols])] <- 0L; out[biomass_cols][is.na(out[biomass_cols])] <- 0
  out$reconstructed_abundance <- rowSums(out[count_cols]); out$reconstructed_biomass <- rowSums(out[biomass_cols])
  out$abundance_difference <- out$reconstructed_abundance - out$abun
  out$biomass_difference <- out$reconstructed_biomass - out$bio
  out$reconstruction_pass <- out$abundance_difference == 0 & abs(out$biomass_difference) < 1e-6
  out <- out[order(out$Year, as.integer(out$Station), match(out$Species, c("AS", "ASYOY", "BT", "BTYOY"))), ]
  out$year <- out$Year; out$station <- as.character(out$Station); out$species <- out$Species; out$area <- out$Area
  out$ntot <- rowSums(out[count_cols]); out$prior_driven <- out$ntot == 0L
  out$treat <- as.integer(out$station %in% as.character(1:7)); out$control <- 1L - out$treat
  out$group_label <- ifelse(out$treat == 1L, "Treatment", "Control")
  rownames(out) <- NULL; out
}

refit_RB_common_chain <- function(ch, prep) {
  scale <- c(.3, .7, 1.5)[ch]
  list(mu_p = c(-.5, 0, .5)[ch], sigma_p = scale, sigma_year = rep(scale, 4),
       sigma_d = rep(c(1.41, 1, .71)[ch], 4), logit_p = rep(0, nrow(prep$label_frame)),
       log_d = prep$log_d_init + c(-log(2), 0, log(2))[ch],
       log_mu_d = rep(c(-3, -2.3, -1.6)[ch], 4), N = as.integer(prep$label_frame$ntot + 10L),
       .RNG.name = c("base::Wichmann-Hill", "base::Marsaglia-Multicarry", "base::Super-Duper")[ch],
       .RNG.seed = as.integer(ch))
}

refit_RB_inits <- function(model, prep) {
  refit_RB_with_rng(42L, lapply(1:3, function(ch) {
    x <- refit_RB_common_chain(ch, prep)
    if (model == "M13") {
      x$beta_sp <- if (ch == 2L) rep(0, 4) else rnorm(4, 0, .1)
      x$alpha_year <- if (ch == 2L) matrix(0, prep$n_years, 4) else matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4)
    } else if (model == "M13b") {
      x$beta_year <- if (ch == 2L) matrix(0, prep$n_years, 4) else matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4)
      x$alpha_year <- if (ch == 2L) matrix(0, prep$n_years, 4) else matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4)
    } else {
      x$mu_beta <- if (ch == 2L) rep(0, 4) else rnorm(4, 0, .1)
      x$sigma_beta <- rep(c(.3, .7, 1.5)[ch], 4)
      x$alpha_year <- if (ch == 2L) matrix(0, prep$n_years, 4) else matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4)
      x$beta_year <- if (ch == 2L) matrix(0, prep$n_years, 4) else matrix(rnorm(prep$n_years * 4, 0, .1), prep$n_years, 4)
      if (model == "m13c_psl") { x$mu_p <- rep(x$mu_p, 4); x$sigma_p <- rep(x$sigma_p, 4) }
      if (model %in% c("m13c_zip", "m13c_zip_trt_psi")) {
        z <- as.integer(rowSums(prep$jags_data$C) > 0); x$z <- z; x$N[z == 0L] <- 0L
        x$psi <- if (model == "m13c_zip") rep(.5, 4) else matrix(.5, 4, 2)
      }
    }
    x
  }))
}

refit_RB_monitors <- function(model) {
  base <- c("N", "p", "d", "mu_p", "sigma_p", "p_mean", "log_mu_d", "sigma_d",
            "alpha_year", "sigma_year", "log_lik", "log_d_rep")
  if (model == "M13") return(c(base, "beta_sp"))
  if (model == "M13b") return(c(base, "beta_year"))
  h <- c(base, "sigma_beta", "mu_beta", "beta_year")
  if (model == "m13c_zip") c(h, "z", "psi") else
    if (model == "m13c_zip_trt_psi") c(h, "z", "psi", "psi_diff") else h
}

prepare_refit_RB <- function(model = NULL) {
  if (is.null(model)) { ids <- refit_RB_registry()$model; return(setNames(lapply(ids, prepare_refit_RB), ids)) }
  if (length(model) != 1L) stop("Specify exactly one RB model.", call. = FALSE)
  root <- refit_RB_root(); registry <- refit_RB_registry(); row <- registry[registry$model == model, , drop = FALSE]
  if (nrow(row) != 1L) stop("Unknown retained RB model: ", model, call. = FALSE)
  if (!requireNamespace("digest", quietly = TRUE)) stop("Preparation requires package: digest", call. = FALSE)
  rebuilt <- refit_RB_rebuild(root)
  reference_path <- file.path(root, "data", "model_ready", "RB", "model_ready_rb.csv")
  reference <- read.csv(reference_path, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  comparison <- refit_RB_compare(rebuilt, reference)
  model_path <- file.path(root, row$model_path); text <- refit_RB_model_text(model_path, row$source_kind, row$embedded_object)
  record <- read.csv(file.path(root, row$fit_record), check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(digest::digest(file = model_path, algo = "sha256", serialize = FALSE), record$model_sha256) ||
      !identical(digest::digest(text, algo = "sha256", serialize = FALSE), record$model_text_sha256)) {
    stop("RB model identity differs from the retained fit record.", call. = FALSE)
  }
  reference_sha256 <- digest::digest(file = reference_path, algo = "sha256", serialize = FALSE)
  if (!identical(reference_sha256, record$data_sha256)) stop("RB model-ready reference hash differs from the fit record.", call. = FALSE)
  corrected_paths <- file.path(root, "data", "corrected", "RB", c("RB_df_a3_LF.csv", "RB_individual_LF.csv"))
  years <- c(2000L, 2001L, 2002L, 2015L); sp <- c("AS", "ASYOY", "BT", "BTYOY")
  C <- as.matrix(rebuilt[c("n1", "n2", "n3")]); storage.mode(C) <- "integer"
  data_list <- list(n_units = nrow(rebuilt), C = C, area = as.numeric(rebuilt$area),
                    sl_idx = match(rebuilt$species, sp), year_idx = match(rebuilt$year, years),
                    n_years = length(years), treat = as.integer(rebuilt$treat),
                    ctrl = as.integer(rebuilt$control), trt_idx = as.integer(rebuilt$treat) + 1L)
  prep <- list(study = "RB", model = model, model_path = normalizePath(model_path, winslash = "/"),
               source_kind = row$source_kind, embedded_object = row$embedded_object, model_text = text,
               jags_data = data_list, label_frame = rebuilt, n_years = length(years),
               log_d_init = log(pmax((rebuilt$ntot + 1) / rebuilt$area, 1e-4)),
               monitors = refit_RB_monitors(model), comparison = comparison,
               config = list(classification = "RECORDED_HISTORICAL", chains = as.integer(record$chains),
                 adapt = as.integer(record$adapt), burn = as.integer(record$burn),
                 iterations = as.integer(record$iterations), thin = as.integer(record$thin),
                 stored_per_chain = as.integer(record$stored_per_chain), chain_seeds = record$chain_seeds,
                 chain_rng = record$chain_rng,
                 r_initialization_rng = c("Mersenne-Twister", "Inversion", "Rejection"),
                 r_initialization_rng_classification = "NEW_FORWARD_RNG_POLICY",
                 historical_R_rng_kind = "UNKNOWN_NOT_RECORDED",
                 historical_JAGS_version = "UNKNOWN_NOT_RECORDED",
                 forward_runtime_compatibility = "NOT_RUN", forward_output_policy = "NEW_FORWARD_DESTINATION_ONLY"),
               identity = list(model_sha256 = record$model_sha256, model_text_sha256 = record$model_text_sha256,
                 model_ready_path = normalizePath(reference_path, winslash = "/"),
                 model_ready_sha256 = reference_sha256,
                 corrected_input_paths = normalizePath(corrected_paths, winslash = "/"),
                 corrected_input_sha256 = vapply(corrected_paths, digest::digest, character(1), file = TRUE,
                                                  algo = "sha256", serialize = FALSE),
                 fit_record = normalizePath(file.path(root, row$fit_record), winslash = "/")))
  prep$initial_values <- refit_RB_inits(model, prep); prep
}

run_refit_RB <- function(model, output_dir) {
  prep <- prepare_refit_RB(model); root <- refit_RB_root()
  candidate_root <- normalizePath(file.path(root, "fits", "refit_candidates"), winslash = "/", mustWork = FALSE)
  destination <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
  relative <- substring(destination, nchar(candidate_root) + 2L); parts <- strsplit(relative, "/", fixed = TRUE)[[1]]
  if (!startsWith(paste0(destination, "/"), paste0(candidate_root, "/")) || length(parts) != 2L ||
      !nzchar(parts[1]) || parts[2] != "RB") stop("output_dir must be fits/refit_candidates/<run_id>/RB.", call. = FALSE)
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
  saveRDS(list(study = "RB", model_id = model, model_label = model, completed = TRUE,
               samples = samples, frame = prep$label_frame, provenance = provenance),
          target, compress = TRUE)
  normalizePath(target, winslash = "/", mustWork = TRUE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(setdiff(args, "--prepare-only"))) stop("Only --prepare-only is supported by the CLI.", call. = FALSE)
  prepared <- prepare_refit_RB()
  cat("RB preparation PASS: ", length(prepared), " models; ", nrow(prepared[[1]]$label_frame),
      " rows; compilation/adaptation/burn/sampling NOT_RUN.\n", sep = "")
}
