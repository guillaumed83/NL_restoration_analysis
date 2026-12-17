# Restoration Spec 09: lean shared manuscript model tables
#
# From the project root, either command writes all four owned CSV products:
#   source("scripts/manuscript_models.R")
#   Rscript --vanilla scripts/manuscript_models.R
#
# Load definitions without writing, then regenerate one table:
#   option_name <- "restoration.manuscript_models.autorun"
#   prior_present <- option_name %in% names(options())
#   prior_value <- getOption(option_name)
#   tryCatch({
#     options(structure(list(FALSE), names = option_name))
#     sys.source("scripts/manuscript_models.R", envir = .GlobalEnv)
#     write_models_table_c1()
#   }, finally = {
#     if (prior_present) options(structure(list(prior_value), names = option_name))
#     else options(structure(list(NULL), names = option_name))
#   })
#
# This script reads compact accepted CSVs and retained model text only. It never
# sources fitting code, loads fits, or recalculates diagnostics/WAIC/posteriors.

.models_tables <- new.env(parent = emptyenv())

# ---- Exact project-local paths ----------------------------------------------

.models_tables$root <- normalizePath(".", winslash = "/", mustWork = TRUE)
.models_tables$selection <- file.path(.models_tables$root, "outputs", "model_reporting", "model_selection.csv")
.models_tables$diagnostics <- file.path(.models_tables$root, "outputs", "model_reporting", "model_diagnostics.csv")
.models_tables$pb_effects <- file.path(.models_tables$root, "outputs", "PB", "retained_sensitivity_effects.csv")
.models_tables$pb_occupancy <- file.path(
  .models_tables$root, "provenance", "contracts",
  "pb_treatment_occupancy_differences.csv"
)
.models_tables$rb_effects <- file.path(.models_tables$root, "outputs", "RB", "retained_sensitivity_treatment_effects.csv")
.models_tables$rb_other <- file.path(.models_tables$root, "outputs", "RB", "retained_sensitivity_other_parameters.csv")
.models_tables$gc_effects <- file.path(.models_tables$root, "outputs", "GC", "retained_sensitivity_habitat_effects.csv")
.models_tables$gc_other <- file.path(.models_tables$root, "outputs", "GC", "retained_sensitivity_other_parameters.csv")
.models_tables$pb_model <- file.path(.models_tables$root, "models", "PB", "m12_did_restoration_d.R")
.models_tables$rb_model <- file.path(.models_tables$root, "models", "RB", "m13c.bug")
.models_tables$gc_model <- file.path(.models_tables$root, "models", "GC", "m13c.bug")
.models_tables$main_dir <- file.path(.models_tables$root, "outputs", "manuscript", "shared", "main", "tables")
.models_tables$supp_dir <- file.path(.models_tables$root, "outputs", "manuscript", "shared", "supplementary", "tables")

.models_tables$relative_source <- function(path) {
  normalized <- rep(NA_character_, length(path))
  keep <- !is.na(path)
  normalized[keep] <- normalizePath(path[keep], winslash = "/", mustWork = FALSE)
  prefix <- paste0(.models_tables$root, "/")
  normalized[keep] <- ifelse(
    startsWith(tolower(normalized[keep]), tolower(prefix)),
    substring(normalized[keep], nchar(prefix) + 1L), normalized[keep])
  normalized
}

dir.create(.models_tables$main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(.models_tables$supp_dir, recursive = TRUE, showWarnings = FALSE)

.models_tables$read_csv <- function(path) {
  if (!file.exists(path)) stop("Missing compact accepted input: ", path)
  prior_ctype <- Sys.getlocale("LC_CTYPE")
  on.exit(Sys.setlocale("LC_CTYPE", prior_ctype), add = TRUE)
  utf8_ctype <- suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8"))
  if (is.na(utf8_ctype) || !nzchar(utf8_ctype)) {
    stop("Unable to activate a UTF-8 character locale for shared-table CSV reading")
  }
  utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                  na.strings = c("NA", ""), fileEncoding = "UTF-8")
}

.models_tables$selection_data <- .models_tables$read_csv(.models_tables$selection)
.models_tables$diagnostic_data <- .models_tables$read_csv(.models_tables$diagnostics)
.models_tables$pb_effect_data <- .models_tables$read_csv(.models_tables$pb_effects)
.models_tables$pb_occupancy_data <- .models_tables$read_csv(.models_tables$pb_occupancy)
.models_tables$rb_effect_data <- .models_tables$read_csv(.models_tables$rb_effects)
.models_tables$rb_other_data <- .models_tables$read_csv(.models_tables$rb_other)
.models_tables$gc_effect_data <- .models_tables$read_csv(.models_tables$gc_effects)
.models_tables$gc_other_data <- .models_tables$read_csv(.models_tables$gc_other)

stopifnot(
  nrow(.models_tables$selection_data) == 16L,
  nrow(.models_tables$diagnostic_data) == 16L,
  identical(.models_tables$selection_data[c("study", "model")],
            .models_tables$diagnostic_data[c("study", "model")]),
  sum(.models_tables$selection_data$manuscript_primary) == 3L
)

.models_tables$write_csv <- function(data, path) {
  prior_ctype <- Sys.getlocale("LC_CTYPE")
  on.exit(Sys.setlocale("LC_CTYPE", prior_ctype), add = TRUE)
  utf8_ctype <- suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8"))
  if (is.na(utf8_ctype) || !nzchar(utf8_ctype)) {
    stop("Unable to activate a UTF-8 character locale for shared-table CSV writing")
  }
  utils::write.csv(data, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  invisible(path)
}

.models_tables$interval_class <- function(lower, upper) {
  ifelse(lower > 0, "above_zero", ifelse(upper < 0, "below_zero", "overlaps_zero"))
}

.models_tables$effect_comparison <- function(primary, alternative, keys) {
  p <- primary
  a <- alternative
  p$.key <- do.call(paste, c(p[keys], sep = "\r"))
  a$.key <- do.call(paste, c(a[keys], sep = "\r"))
  if (anyDuplicated(p$.key) || anyDuplicated(a$.key) || !setequal(p$.key, a$.key)) {
    stop("Effect comparison keys are not one-to-one")
  }
  a <- a[match(p$.key, a$.key), , drop = FALSE]
  data.frame(
    key = p$.key,
    primary_median = p$q50,
    alternative_median = a$q50,
    primary_lower = p$q2.5,
    primary_upper = p$q97.5,
    alternative_lower = a$q2.5,
    alternative_upper = a$q97.5,
    same_direction = sign(p$q50) == sign(a$q50),
    same_interval_class = .models_tables$interval_class(p$q2.5, p$q97.5) ==
      .models_tables$interval_class(a$q2.5, a$q97.5),
    stringsAsFactors = FALSE
  )
}

# ---- Table 2: retained primary-model parameters -----------------------------
# Static entries are direct, documented translations of the retained primary
# model text. JAGS dnorm's second argument is precision; displayed Normal
# distributions use variance. The captured table's sigma_p "variance" label and
# mu_p centre at log(0.1) are corrected to the retained code.

.models_tables$make_table_2 <- function() {
  data.frame(
    parameter_key = c(
      "log_mu_d[sl]", "sigma_d[sl]", "mu_p", "sigma_p", "logit_p[i]",
      "alpha_year[y,sl]", "sigma_year[sl]",
      "delta_year[t,sl]", "sigma_delta[sl]",
      "mu_beta[sl]", "beta_year[y,sl]", "sigma_beta[sl]",
      "mu_beta_hab[k,sl]", "beta_hab_year[y,k,sl]", "beta_hab_year[y,1,sl]",
      "sigma_beta[sl]"
    ),
    parameter_display = c(
      "log(\u03bc[d,sl])", "\u03c3[d,sl]", "\u03bc[p]", "\u03c3[p]", "logit(p[i])",
      "\u03b1[t,sl]", "\u03c3[year,sl]", "\u03b4[pt,sl]", "\u03c3[delta,sl]",
      "\u03bc[beta,sl]", "\u03b2[t,sl]", "\u03c3[beta,sl]", "\u03bc[beta,hab(k),sl]", "\u03b2[t,hab(k),sl]",
      "\u03b2[t,MC-Run,sl]", "\u03c3[beta,sl]"
    ),
    description = c(
      "Overall log-mean density for each species life-stage",
      "Residual SD of log-density within a species life-stage",
      "Population mean of sampling-unit logit capture probability",
      "SD of sampling-unit logit capture probability (not a variance)",
      "Sampling-unit logit capture probability",
      "Annual background log-density deviation; control-only at PB and all stations at RB/GC",
      "Species-life-stage-specific SD of annual background deviations",
      "Post-restoration treatment-station deviation; not itself the PB DiD estimand",
      "Species-life-stage-specific SD of PB treatment deviations",
      "Species-life-stage-specific mean treatment effect across years",
      "Annual direct Treatment minus Control effect, partially pooled around the estimated mean",
      "Species-life-stage-specific SD of annual RB treatment effects",
      "Mean effect of non-reference habitat k (MC-Riffle or SC-Run) versus MC-Run",
      "Annual habitat contrast, partially pooled around its habitat-specific mean",
      "MC-Run reference constraint",
      "Species-life-stage-specific SD shared by the two non-reference GC habitats"
    ),
    distribution_or_constraint = c(
      "Normal(-2.3, variance 1000)", "Uniform(0, 10)",
      "Normal(0, variance 1000)", "Uniform(0, 10)",
      "Normal(\u03bc[p], variance \u03c3[p]\u00b2)", "Normal(0, variance \u03c3[year,sl]\u00b2)",
      "Uniform(0, 10)", "Normal(0, variance \u03c3[delta,sl]\u00b2)", "Uniform(0, 10)",
      "Normal(0, variance 1000)", "Normal(\u03bc[beta,sl], variance \u03c3[beta,sl]\u00b2)",
      "Uniform(0, 10)", "Normal(0, variance 1000)",
      "Normal(\u03bc[beta,hab(k),sl], variance \u03c3[beta,sl]\u00b2)", "Fixed at 0", "Uniform(0, 10)"
    ),
    study = c(rep("All", 7), rep("PB", 2), rep("RB", 3), rep("GC", 4)),
    source_reference = c(
      rep("PB m12_did_restoration_d.R:87-89; RB m13c.bug:11-13; GC m13c.bug:10-12", 2),
      rep("PB m12_did_restoration_d.R:38-40; RB m13c.bug:2-4; GC m13c.bug:2-4", 3),
      "PB m12_did_restoration_d.R:65-67; RB m13c.bug:15-18; GC m13c.bug:15-18",
      "PB m12_did_restoration_d.R:46-47; RB m13c.bug:6-7; GC m13c.bug:6-7",
      "PB m12_did_restoration_d.R:77-79",
      "PB m12_did_restoration_d.R:54-55",
      "RB m13c.bug:10", "RB m13c.bug:17", "RB m13c.bug:8-9",
      "GC m13c.bug:14", "GC m13c.bug:15-17", "GC m13c.bug:16",
      "GC m13c.bug:8-9"
    ),
    jags_precision_or_rule = c(
      "0.001", "tau_d = 1/sigma_d^2", "0.001", "tau_p = 1/sigma_p^2",
      "tau_p", "tau_year[sl]", "tau_year = 1/sigma_year^2",
      "tau_delta[sl]", "tau_delta = 1/sigma_delta^2", "0.001",
      "tau_beta[sl]", "tau_beta = 1/sigma_beta^2", "0.001",
      "tau_beta[sl]", "deterministic reference", "tau_beta = 1/sigma_beta^2"
    ),
    stringsAsFactors = FALSE
  )
}

write_models_table_2 <- function() {
  source_data <- .models_tables$make_table_2()
  csv <- file.path(.models_tables$main_dir, "Table_2_model_parameters.csv")
  .models_tables$write_csv(source_data, csv)
  invisible(csv)
}

# ---- Table B1: captured development history plus accepted final decisions ----

.models_tables$make_table_b1 <- function() {
  data.frame(
    study_key = c(rep("PB", 7), rep("RB", 6), rep("GC", 5)),
    study_display = c("Pamehac Brook", rep("", 6), "Rose Blanche", rep("", 5),
                      "Granite Canal", rep("", 4)),
    display_model = c(
      "M1-M3", "M4-M5", "M6-M9", "M10-M11", "M12",
      "M12_psl_did_restoration", "M12_zip_did_restoration / M12_zip_trt_psi_did_restoration",
      "M13", "M13b", "M13c", "M13d", "m13c_psl", "m13c_zip / m13c_zip_trt_psi",
      "M13", "M13b", "M13c", "m13c_psl", "m13c_zip / m13c_zip_hab_psi"
    ),
    scientific_model_key = c(
      rep("historical_exploratory", 4), "M12_did_restoration", "M12_psl_did_restoration",
      "M12_zip_did_restoration|M12_zip_trt_psi_did_restoration",
      "M13", "M13b", "M13c", "historical_M13d", "m13c_psl",
      "m13c_zip|m13c_zip_trt_psi", "M13", "M13b", "M13c", "m13c_psl",
      "m13c_zip|m13c_zip_hab_psi"
    ),
    provenance_type = c(rep("captured historical development", 4), rep("accepted retained record", 3),
                        rep("accepted retained record", 3), "captured historical development",
                        rep("accepted retained record", 2), rep("accepted retained record", 5)),
    model_development = c(
      "Progressively separated density among age and species-life-stage groups while retaining a relatively pooled capture structure",
      "Introduced increasingly independent capture-probability parameters",
      "Introduced hierarchical capture-probability structures",
      "Introduced temporal variation in density, first by species and then by species life-stage",
      "Separated annual control-station deviations from post-restoration treatment-station deviations; DiD effects were derived relative to the 1990 baseline",
      "Introduced species-life-stage-specific capture-probability hyperparameters",
      "Introduced structural occupancy states, indexed by species life-stage or by species life-stage and treatment",
      "Estimated one treatment-control effect across years while allowing annual background density variation",
      "Introduced independent annual treatment effects without hierarchical pooling",
      "Introduced hierarchical annual treatment effects centred on species-life-stage-specific means",
      "Introduced electrofishing-sweep- and station-area-dependent capture probability",
      "Introduced species-life-stage-specific capture-probability hyperparameters",
      "Introduced structural occupancy indexed by species life-stage or by species life-stage and treatment",
      "Estimated constant MC-Riffle and SC-Run effects relative to MC-Run with annual background density variation",
      "Introduced independent annual habitat effects without hierarchical pooling",
      "Introduced hierarchical annual habitat effects with separate habitat-specific means and a shared species-life-stage-specific among-year SD",
      "Introduced species-life-stage-specific capture-probability hyperparameters",
      "Introduced structural occupancy indexed by species life-stage or by species life-stage and habitat"
    ),
    purpose = c(
      "Establish biological resolution for density estimation", "Explore heterogeneity in capture probability",
      "Allow capture heterogeneity while sharing information", "Allow temporal density changes to differ among biological groups",
      "Estimate annual restoration effects while accounting for background variation and the pre-restoration difference",
      "Test sensitivity to a shared capture distribution", "Test structural zeros and treatment-control occupancy differences",
      "Estimate average Treatment minus Control density", "Allow treatment contrasts to vary by year",
      "Retain annual contrasts with partial pooling", "Explore additional observation-process heterogeneity",
      "Test sensitivity to a shared capture distribution", "Test structural zeros and treatment-control occupancy differences",
      "Estimate average habitat differences", "Allow habitat contrasts to vary by year",
      "Retain annual habitat contrasts with partial pooling", "Test sensitivity to a shared capture distribution",
      "Test structural zeros and habitat occupancy differences"
    ),
    evaluation_and_outcome = c(
      "Species-life-stage density resolution was carried forward", "The fully independent formulation had convergence problems and was not retained",
      "A global hierarchical capture structure was carried forward", "The species-life-stage temporal structure provided the basis for M12",
      "ACCEPT; primary. All structural parameters and 19 restoration contrasts passed the accepted gates",
      "ACCEPT; retained sensitivity model; slower mixing was confined to the capture hierarchy and did not cross the gate",
      "ACCEPT; both retained sensitivity models. Structural and restoration estimands passed; ZIP WAIC values were higher than the primary",
      "ACCEPT_WITH_CAVEAT; predictively competitive, but cannot represent changing treatment effects",
      "ACCEPT_WITH_CAVEAT; provides annual effects without sharing information among years",
      "ACCEPT_WITH_CAVEAT; primary because annual treatment inference is partially pooled",
      "Capture parameters were poorly identified; historical exploratory formulation not retained and not one of the final 16",
      "FAIL/excluded: AS-0+ control group-density estimands in 2002 and 2015 failed the RB gate; direct treatment and capture parameters passed",
      "ACCEPT_WITH_CAVEAT; treatment and occupancy parameters passed; caveats are confined to heavy-tailed conditional density for zero-catch observations",
      "ACCEPT; similar WAIC to M13c but cannot represent changing habitat effects",
      "FAIL/excluded: the 2004 BT-1+ MC-Riffle versus MC-Run contrast had inadequate bulk ESS",
      "ACCEPT; primary. All 48 habitat contrasts passed",
      "ACCEPT; all 40 reported annual contrasts retained their primary-model median direction",
      "ACCEPT_WITH_CAVEAT; habitat and occupancy parameters passed; isolated zero-catch conditional-density caveats do not affect structural inference"
    ),
    source_reference = c(
      rep("captured manuscript Table B1 and Appendix B narrative", 4),
      rep("retained_fit_index.csv; model_selection.csv; model_diagnostics.csv", 3),
      rep("retained_fit_index.csv; model_selection.csv; model_diagnostics.csv", 3),
      "captured manuscript Table B1 and Appendix B narrative",
      rep("retained_fit_index.csv; model_selection.csv; model_diagnostics.csv", 7)
    ), stringsAsFactors = FALSE
  )
}

write_models_table_b1 <- function() {
  source_data <- .models_tables$make_table_b1()
  csv <- file.path(.models_tables$supp_dir, "Table_B1_model_development.csv")
  .models_tables$write_csv(source_data, csv)
  invisible(csv)
}

# ---- Table C1: accepted 16-model comparison ---------------------------------

.models_tables$role_display <- c(
  primary = "Primary", constant_comparator = "Constant effect",
  unpooled_comparator = "Independent annual effect",
  PSL_sensitivity = "Species/life-stage capture", ZIP_sensitivity = "ZIP sensitivity"
)

.models_tables$decision_display <- c(
  ACCEPT = "Accept", ACCEPT_WITH_CAVEAT = "Accept with caveat", FAIL = "Fail"
)

.models_tables$make_table_c1 <- function() {
  s <- .models_tables$selection_data
  d <- .models_tables$diagnostic_data
  key <- paste(s$study, s$model, sep = "\r")
  dkey <- paste(d$study, d$model, sep = "\r")
  if (anyDuplicated(key) || anyDuplicated(dkey) || !identical(key, dkey)) stop("C1 key/order mismatch")
  data.frame(
    row_order = seq_len(nrow(s)), study = s$study, model = s$model,
    primary_model = s$primary_model, manuscript_primary = s$manuscript_primary,
    role_key = s$role, role_display = unname(.models_tables$role_display[s$role]),
    convergence_decision = s$convergence_decision,
    diagnostic_decision_display = unname(.models_tables$decision_display[s$convergence_decision]),
    eligible_for_WAIC = s$eligible_for_WAIC,
    marginal_WAIC = s$WAIC, delta_WAIC_vs_primary = s$delta_WAIC_vs_primary,
    comparison_status = s$comparison_status, pointwise_warning = s$pointwise_warning,
    n_p_waic_i_over_0_4 = s$n_p_waic_i_over_0_4,
    max_Rhat = d$max_Rhat, min_bulk_ESS = d$min_bulk_ESS,
    diagnostic_issue = d$diagnostic_issue, exclusion_reason = s$exclusion_reason,
    selection_caveat = s$selection_caveat,
    stringsAsFactors = FALSE
  )
}

write_models_table_c1 <- function() {
  source_data <- .models_tables$make_table_c1()
  csv <- file.path(.models_tables$supp_dir, "Table_C1_model_comparison.csv")
  .models_tables$write_csv(source_data, csv)
  invisible(csv)
}

# ---- Table C2: accepted effect/occupancy sensitivity statements -------------

.models_tables$model_row <- function(study, model) {
  x <- .models_tables$selection_data
  out <- x[x$study == study & x$model == model, , drop = FALSE]
  if (nrow(out) != 1L) stop("Missing unique model-report key: ", study, "/", model)
  out
}

.models_tables$make_table_c2 <- function() {
  pb <- .models_tables$pb_effect_data
  pb <- pb[!is.na(pb$year) & !(pb$response == "ASYOY" & pb$year == 1992), , drop = FALSE]
  pb_primary <- pb[pb$model == "M12_did_restoration", , drop = FALSE]
  pb_psl <- .models_tables$effect_comparison(
    pb_primary, pb[pb$model == "M12_psl_did_restoration", , drop = FALSE], c("response", "year"))
  pb_zip <- .models_tables$effect_comparison(
    pb_primary, pb[pb$model == "M12_zip_did_restoration", , drop = FALSE], c("response", "year"))
  pb_zip_trt <- .models_tables$effect_comparison(
    pb_primary, pb[pb$model == "M12_zip_trt_psi_did_restoration", , drop = FALSE], c("response", "year"))

  rb <- .models_tables$rb_effect_data
  rb_primary <- rb[rb$model == "m13c", , drop = FALSE]
  rb_zip <- .models_tables$effect_comparison(
    rb_primary, rb[rb$model == "m13c_zip", , drop = FALSE], c("species", "year"))
  rb_zip_trt <- .models_tables$effect_comparison(
    rb_primary, rb[rb$model == "m13c_zip_trt_psi", , drop = FALSE], c("species", "year"))

  gc <- .models_tables$gc_effect_data
  gc <- gc[gc$effect_scope == "year_specific", , drop = FALSE]
  gc_primary <- gc[gc$model == "m13c", , drop = FALSE]
  gc_psl <- .models_tables$effect_comparison(
    gc_primary, gc[gc$model == "m13c_psl", , drop = FALSE],
    c("species", "year", "habitat_contrast"))
  gc_zip <- .models_tables$effect_comparison(
    gc_primary, gc[gc$model == "m13c_zip", , drop = FALSE],
    c("species", "year", "habitat_contrast"))
  gc_zip_hab <- .models_tables$effect_comparison(
    gc_primary, gc[gc$model == "m13c_zip_hab_psi", , drop = FALSE],
    c("species", "year", "habitat_contrast"))

  pb_occ <- .models_tables$pb_occupancy_data
  rb_occ <- .models_tables$rb_other_data[
    .models_tables$rb_other_data$model == "m13c_zip_trt_psi" &
      .models_tables$rb_other_data$response == "occupancy treatment difference", , drop = FALSE]
  gc_occ <- .models_tables$gc_other_data[
    .models_tables$gc_other_data$model == "m13c_zip_hab_psi" &
      grepl("^psi_diff", .models_tables$gc_other_data$node), , drop = FALSE]

  models <- c(
    "M12_psl_did_restoration", "M12_zip_did_restoration", "M12_zip_trt_psi_did_restoration",
    "m13c_psl", "m13c_zip", "m13c_zip_trt_psi",
    "m13c_psl", "m13c_zip", "m13c_zip_hab_psi"
  )
  studies <- rep(c("PB", "RB", "GC"), each = 3)
  deltas <- vapply(seq_along(models), function(i) {
    as.numeric(.models_tables$model_row(studies[i], models[i])$delta_WAIC_vs_primary)
  }, numeric(1))
  comps <- list(pb_psl, pb_zip, pb_zip_trt, NULL, rb_zip, rb_zip_trt,
                gc_psl, gc_zip, gc_zip_hab)
  comparison_n <- vapply(comps, function(x) if (is.null(x)) NA_integer_ else nrow(x), integer(1))
  same_direction_n <- vapply(comps, function(x) if (is.null(x)) NA_integer_ else sum(x$same_direction), integer(1))
  same_interval_class_n <- vapply(comps, function(x) if (is.null(x)) NA_integer_ else sum(x$same_interval_class), integer(1))

  data.frame(
    row_order = 1:9,
    study = studies,
    study_display = c("Pamehac Brook", "", "", "Rose Blanche", "", "", "Granite Canal", "", ""),
    alternative_model = models,
    alternative_display = c(
      "Species-life-stage-specific capture probability",
      "ZIP with species-life-stage-specific occupancy",
      "ZIP with treatment-specific occupancy",
      "Species-life-stage-specific capture probability",
      "ZIP with species-life-stage-specific occupancy",
      "ZIP with treatment-specific occupancy",
      "Species-life-stage-specific capture probability",
      "ZIP with species-life-stage-specific occupancy",
      "ZIP with habitat-specific occupancy"
    ),
    delta_WAIC_vs_primary = deltas,
    comparison_n = comparison_n,
    same_median_direction_n = same_direction_n,
    same_95_interval_class_n = same_interval_class_n,
    max_absolute_median_change = c(
      max(abs(pb_psl$alternative_median - pb_psl$primary_median)),
      max(abs(pb_zip$alternative_median - pb_zip$primary_median)),
      max(abs(pb_zip_trt$alternative_median - pb_zip_trt$primary_median)),
      NA, max(abs(rb_zip$alternative_median - rb_zip$primary_median)),
      max(abs(rb_zip_trt$alternative_median - rb_zip_trt$primary_median)),
      max(abs(gc_psl$alternative_median - gc_psl$primary_median)),
      max(abs(gc_zip$alternative_median - gc_zip$primary_median)),
      max(abs(gc_zip_hab$alternative_median - gc_zip_hab$primary_median))
    ),
    occupancy_contrast_n = c(NA, NA, nrow(pb_occ), NA, NA, nrow(rb_occ), NA, NA, nrow(gc_occ)),
    occupancy_all_95_intervals_include_zero = c(
      NA, NA, all(pb_occ$cri_lower <= 0 & pb_occ$cri_upper >= 0),
      NA, NA, all(rb_occ$q2.5 <= 0 & rb_occ$q97.5 >= 0),
      NA, NA, all(gc_occ$q2.5 <= 0 & gc_occ$q97.5 >= 0)
    ),
    occupancy_median_min = c(NA, NA, min(pb_occ$median), NA, NA, min(rb_occ$q50), NA, NA, min(gc_occ$q50)),
    occupancy_median_max = c(NA, NA, max(pb_occ$median), NA, NA, max(rb_occ$q50), NA, NA, max(gc_occ$q50)),
    occupancy_probability_min = c(NA, NA, min(pb_occ$pr_positive), NA, NA,
                                  min(rb_occ$posterior_probability_positive), NA, NA,
                                  min(gc_occ$posterior_probability_positive)),
    occupancy_probability_max = c(NA, NA, max(pb_occ$pr_positive), NA, NA,
                                  max(rb_occ$posterior_probability_positive), NA, NA,
                                  max(gc_occ$posterior_probability_positive)),
    density_effect_sensitivity = c(
      "Median direction was unchanged for 14/15 eligible annual DiD effects. BT-1+ in 1992 changed from positive to negative; both 95% CrIs overlapped zero. Interval classification was unchanged for 15/15.",
      "Median direction was unchanged for 14/15 eligible annual DiD effects. BT-0+ in 2016 changed from positive to negative; both 95% CrIs overlapped zero. Interval classification was unchanged for 15/15.",
      "Median direction was unchanged for 14/15 eligible annual DiD effects, with the same BT-0+ 2016 exception. Interval classification was unchanged for 15/15.",
      "FAIL/excluded. AS-0+ control group-density estimands for 2002 and 2015 failed the RB gate; direct treatment parameters passed, but this is not a full sensitivity comparison.",
      "All 16 annual Treatment minus Control effects retained their median direction and 95% interval classification.",
      "All 16 annual effects retained their median direction. BT-1+ in 2015 changed from excluding zero in the primary model to overlapping zero; 15/16 interval classifications were unchanged.",
      "All 40 annual habitat contrasts retained their median direction. AS-1+ SC-Run versus MC-Run in 2005, 2007 and 2009 changed from overlapping zero to above zero; 37/40 interval classifications were unchanged.",
      "All 40 annual habitat contrasts retained their median direction. BT-0+ SC-Run versus MC-Run in 2007 changed from overlapping zero to above zero; 39/40 interval classifications were unchanged.",
      sprintf("All 40 annual habitat contrasts retained their median direction and interval classification. The maximum absolute median change was %.3f on the log-density scale.", max(abs(gc_zip_hab$alternative_median - gc_zip_hab$primary_median)))
    ),
    occupancy_results = c(
      "Not applicable.",
      "Occupancy was estimated by species life-stage and did not vary between treatment groups.",
      sprintf("Treatment minus Control median occupancy differences ranged from %.3f to %.3f; all four 95%% CrIs included zero, and Pr(difference > 0) ranged from %.2f to %.2f.", min(pb_occ$median), max(pb_occ$median), min(pb_occ$pr_positive), max(pb_occ$pr_positive)),
      "Not applicable; excluded model.",
      "Occupancy was estimated by species life-stage and did not vary between treatment groups.",
      sprintf("All four occupancy-difference 95%% CrIs included zero. BT-1+ had median %.3f (95%% CrI %.3f to %.3f), Pr(difference > 0) = %.2f.", rb_occ$q50[rb_occ$species == "BT"], rb_occ$q2.5[rb_occ$species == "BT"], rb_occ$q97.5[rb_occ$species == "BT"], rb_occ$posterior_probability_positive[rb_occ$species == "BT"]),
      "Not applicable.",
      "Occupancy was estimated by species life-stage and did not vary among habitats.",
      sprintf("All eight habitat occupancy-difference 95%% CrIs included zero. The largest Pr(difference > 0) was %.2f for AS-1+ in SC-Run versus MC-Run: median %.3f (95%% CrI %.3f to %.3f).", max(gc_occ$posterior_probability_positive), gc_occ$q50[gc_occ$node == "psi_diff[3,1]"], gc_occ$q2.5[gc_occ$node == "psi_diff[3,1]"], gc_occ$q97.5[gc_occ$node == "psi_diff[3,1]"])
    ),
    overall_interpretation = c(
      "Generally consistent; one uncertain median direction changed.",
      "Generally consistent in direction; ZIP density is conditional on occupancy.",
      "Generally consistent, with little evidence of systematic occupancy differences; ZIP density is conditional on occupancy.",
      "Excluded from full sensitivity inference despite convergence of direct effects.",
      "Treatment-effect patterns were consistent; ZIP density is conditional on occupancy.",
      "Treatment-effect patterns were consistent, with one uncertainty-class change and suggestive but interval-overlapping BT-1+ occupancy evidence.",
      "Directions were maintained; evidence strengthened for three AS-1+ SC-Run contrasts.",
      "Directions were maintained; one BT-0+ interval classification changed.",
      "Habitat-effect patterns were consistent, with little evidence of systematic occupancy differences."
    ),
    effect_source = .models_tables$relative_source(c(
      rep(.models_tables$pb_effects, 3), rep(.models_tables$rb_effects, 3),
      rep(.models_tables$gc_effects, 3))),
    occupancy_source = .models_tables$relative_source(c(
      NA, .models_tables$pb_model, .models_tables$pb_occupancy,
      NA, .models_tables$rb_model, .models_tables$rb_other,
      NA, .models_tables$gc_model, .models_tables$gc_other)),
    stringsAsFactors = FALSE
  )
}

write_models_table_c2 <- function() {
  source_data <- .models_tables$make_table_c2()
  csv <- file.path(.models_tables$supp_dir, "Table_C2_effect_sensitivity.csv")
  .models_tables$write_csv(source_data, csv)
  invisible(csv)
}

write_all_models_tables <- function() {
  unlist(list(
    write_models_table_2(), write_models_table_b1(),
    write_models_table_c1(), write_models_table_c2()
  ), use.names = FALSE)
}

if (isTRUE(getOption("restoration.manuscript_models.autorun", TRUE))) {
  written <- write_all_models_tables()
  message("Wrote ", length(written), " shared model-table files.")
}

invisible(TRUE)
