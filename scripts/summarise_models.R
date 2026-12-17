# Lean model-selection and diagnostic reporting
#
# Run from the restoration-analysis project root with either:
#   source("scripts/summarise_models.R")
#   Rscript --vanilla scripts/summarise_models.R
#
# This script reports existing retained CSV results. It does not load fits or
# calculate WAIC, convergence diagnostics, or new model-selection quantities.

# Authoritative retained inputs, outputs, and expected identities ------------

source_root <- "provenance/contracts/model_reporting"
selection_path <- file.path(
  source_root, "audit/final_model_selection_register.csv"
)
fit_manifest_path <- file.path(
  source_root, "audit/final_authoritative_fit_manifest.csv"
)
diagnostic_paths <- file.path(
  source_root, c(
    "PB/diagnostics/final_model_diagnostics.csv",
    "RB/diagnostics/final_model_diagnostics.csv",
    "GC/diagnostics/final_model_diagnostics.csv"
  )
)
waic_paths <- file.path(
  source_root, c(
    "PB/waic/corrected_WAIC_summary.csv",
    "RB/waic/corrected_WAIC_summary.csv",
    "GC/waic/corrected_WAIC_summary.csv"
  )
)

output_directory <- "outputs/model_reporting"
selection_output_path <- file.path(output_directory, "model_selection.csv")
diagnostic_output_path <- file.path(output_directory, "model_diagnostics.csv")

expected_models <- data.frame(
  study = c(rep("PB", 4L), rep("RB", 6L), rep("GC", 6L)),
  model = c(
    "M12_did_restoration", "M12_psl_did_restoration",
    "M12_zip_did_restoration", "M12_zip_trt_psi_did_restoration",
    "M13", "M13b", "M13c", "m13c_psl", "m13c_zip",
    "m13c_zip_trt_psi",
    "M13", "M13b", "M13c", "m13c_psl", "m13c_zip",
    "m13c_zip_hab_psi"
  ),
  stringsAsFactors = FALSE
)

selection_schema <- c(
  "study", "model", "role", "primary_model", "manuscript_primary",
  "fit_sha256", "convergence_decision", "eligible_for_WAIC",
  "n_observations", "n_posterior_draws", "lppd", "p_WAIC", "WAIC",
  "delta_WAIC_vs_primary", "comparison_status",
  "n_p_waic_i_over_0_4", "n_p_waic_i_over_1", "max_p_waic_i",
  "pointwise_warning", "paired_delta_elpd", "paired_se_delta_elpd",
  "exclusion_reason", "likelihood_source", "selection_caveat"
)
diagnostic_schema <- c(
  "study", "model", "role", "primary_model", "manuscript_primary",
  "fit_sha256", "decision", "max_Rhat", "min_bulk_ESS", "min_tail_ESS",
  "warning_count", "diagnostic_issue", "manuscript_estimands_affected",
  "eligible_for_WAIC", "diagnostic_notes", "metric_definition"
)

# Small checks and ordinary CSV helpers --------------------------------------

read_required_csv <- function(path, columns) {
  if (!file.exists(path)) {
    stop("Required retained CSV is missing: ", path, call. = FALSE)
  }
  table <- utils::read.csv(
    path, stringsAsFactors = FALSE, check.names = FALSE,
    na.strings = c("NA", "")
  )
  missing_columns <- setdiff(columns, names(table))
  if (length(missing_columns)) {
    stop(
      "Required columns are missing from ", path, ": ",
      paste(missing_columns, collapse = ", "), call. = FALSE
    )
  }
  table
}

model_keys <- function(table) paste(table$study, table$model, sep = "\r")

order_by_expected_keys <- function(table, label) {
  expected_keys <- model_keys(expected_models)
  observed_keys <- model_keys(table)
  if (anyDuplicated(observed_keys)) {
    stop(label, " has duplicate study/model keys.", call. = FALSE)
  }
  if (!setequal(observed_keys, expected_keys)) {
    stop(label, " does not contain exactly the 16 expected keys.",
         call. = FALSE)
  }
  table[match(expected_keys, observed_keys), , drop = FALSE]
}

same_values <- function(left, right) {
  if (length(left) != length(right)) return(FALSE)
  missing_left <- is.na(left)
  missing_right <- is.na(right)
  if (!identical(missing_left, missing_right)) return(FALSE)
  keep <- !missing_left
  if (!any(keep)) return(TRUE)
  if (is.numeric(left) && is.numeric(right)) {
    return(isTRUE(all.equal(
      unname(left[keep]), unname(right[keep]),
      tolerance = 0, check.attributes = FALSE
    )))
  }
  identical(as.character(left[keep]), as.character(right[keep]))
}

require_agreement <- function(left, right, description) {
  if (!same_values(left, right)) {
    stop("Authoritative sources disagree about ", description, ".",
         call. = FALSE)
  }
}

write_report_csv <- function(table, path) {
  old_digits <- getOption("digits")
  on.exit(options(digits = old_digits), add = TRUE)
  options(digits = 17)
  utils::write.csv(
    table, path, row.names = FALSE, na = "NA", quote = TRUE
  )
  invisible(path)
}

# Read the retained structured records directly -----------------------------

selection <- read_required_csv(selection_path, c(
  "study", "model", "role", "primary_model", "convergence_decision",
  "eligible_for_WAIC", "WAIC", "delta_WAIC_vs_primary",
  "comparison_status", "exclusion_reason", "n_p_waic_i_over_0_4",
  "n_p_waic_i_over_1", "max_p_waic_i", "pointwise_warning",
  "paired_delta_elpd", "paired_se_delta_elpd", "notes"
))
fit_manifest <- read_required_csv(fit_manifest_path, c(
  "study", "model", "role", "authoritative_for_manuscript", "fit_sha256",
  "convergence_decision", "eligible_for_WAIC", "WAIC",
  "delta_WAIC_vs_primary", "comparison_status"
))
diagnostics <- do.call(rbind, lapply(diagnostic_paths, read_required_csv,
  columns = c(
    "study", "model", "decision", "max_Rhat", "min_bulk_ESS",
    "min_tail_ESS", "warning_count", "diagnostic_issue",
    "manuscript_estimands_affected", "eligible_for_WAIC", "notes"
  )
))
waic <- do.call(rbind, lapply(waic_paths, read_required_csv,
  columns = c(
    "study", "model", "convergence_decision", "n_observations",
    "n_posterior_draws", "lppd", "p_WAIC", "WAIC",
    "delta_WAIC_vs_primary", "comparison_status", "likelihood_source"
  )
))

selection <- order_by_expected_keys(selection, "Selection register")
fit_manifest <- order_by_expected_keys(fit_manifest, "Fit manifest")
diagnostics <- order_by_expected_keys(diagnostics, "Diagnostic records")
waic <- order_by_expected_keys(waic, "WAIC records")

# Check overlaps before assembling or writing either report. The comparisons
# protect case-sensitive model identities and stop on a scientific conflict.
require_agreement(selection$role, fit_manifest$role, "model roles")
require_agreement(
  selection$convergence_decision, fit_manifest$convergence_decision,
  "fit decisions"
)
require_agreement(
  selection$convergence_decision, diagnostics$decision,
  "diagnostic decisions"
)
require_agreement(
  selection$convergence_decision, waic$convergence_decision,
  "WAIC-record decisions"
)
require_agreement(
  selection$eligible_for_WAIC, fit_manifest$eligible_for_WAIC,
  "WAIC eligibility"
)
require_agreement(
  selection$eligible_for_WAIC, diagnostics$eligible_for_WAIC,
  "diagnostic-record WAIC eligibility"
)
require_agreement(selection$WAIC, fit_manifest$WAIC, "WAIC values")
require_agreement(selection$WAIC, waic$WAIC, "corrected WAIC values")
require_agreement(
  selection$delta_WAIC_vs_primary,
  fit_manifest$delta_WAIC_vs_primary,
  "delta WAIC values"
)
require_agreement(
  selection$delta_WAIC_vs_primary, waic$delta_WAIC_vs_primary,
  "corrected delta WAIC values"
)
require_agreement(
  selection$comparison_status, waic$comparison_status,
  "comparison statuses"
)

# Assemble the two reports through explicit, case-sensitive keyed matches ----

# Negative delta WAIC values and paired delta-ELPD signs are retained exactly
# as recorded against each study's manuscript primary; no rebasing is done.
model_selection <- data.frame(
  study = selection$study,
  model = selection$model,
  role = selection$role,
  primary_model = selection$primary_model,
  manuscript_primary = fit_manifest$authoritative_for_manuscript,
  fit_sha256 = fit_manifest$fit_sha256,
  convergence_decision = selection$convergence_decision,
  eligible_for_WAIC = selection$eligible_for_WAIC,
  n_observations = waic$n_observations,
  n_posterior_draws = waic$n_posterior_draws,
  lppd = waic$lppd,
  p_WAIC = waic$p_WAIC,
  WAIC = selection$WAIC,
  delta_WAIC_vs_primary = selection$delta_WAIC_vs_primary,
  comparison_status = selection$comparison_status,
  n_p_waic_i_over_0_4 = selection$n_p_waic_i_over_0_4,
  n_p_waic_i_over_1 = selection$n_p_waic_i_over_1,
  max_p_waic_i = selection$max_p_waic_i,
  pointwise_warning = selection$pointwise_warning,
  paired_delta_elpd = selection$paired_delta_elpd,
  paired_se_delta_elpd = selection$paired_se_delta_elpd,
  exclusion_reason = selection$exclusion_reason,
  likelihood_source = waic$likelihood_source,
  selection_caveat = selection$notes,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# The four metric columns below are the existing model-level fields. Notes are
# retained separately because coda PSRF/ESS, rank R-hat, core autocorrelation,
# and parameter-specific warnings are not interchangeable with those extrema.
metric_definition <- paste(
  "Recorded model-level max_Rhat, min_bulk_ESS, min_tail_ESS and",
  "warning_count from final_model_diagnostics.csv; coda, rank-based, core",
  "and parameter-specific summaries in the notes retain their own definitions."
)
model_diagnostics <- data.frame(
  study = diagnostics$study,
  model = diagnostics$model,
  role = selection$role,
  primary_model = selection$primary_model,
  manuscript_primary = fit_manifest$authoritative_for_manuscript,
  fit_sha256 = fit_manifest$fit_sha256,
  decision = diagnostics$decision,
  max_Rhat = diagnostics$max_Rhat,
  min_bulk_ESS = diagnostics$min_bulk_ESS,
  min_tail_ESS = diagnostics$min_tail_ESS,
  warning_count = diagnostics$warning_count,
  diagnostic_issue = diagnostics$diagnostic_issue,
  manuscript_estimands_affected = diagnostics$manuscript_estimands_affected,
  eligible_for_WAIC = diagnostics$eligible_for_WAIC,
  diagnostic_notes = diagnostics$notes,
  metric_definition = metric_definition,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!identical(names(model_selection), selection_schema) ||
    !identical(names(model_diagnostics), diagnostic_schema) ||
    nrow(model_selection) != 16L || nrow(model_diagnostics) != 16L ||
    !identical(model_keys(model_selection), model_keys(expected_models)) ||
    !identical(model_keys(model_diagnostics), model_keys(expected_models))) {
  stop("Assembled report schema, row count, or key order is wrong.",
       call. = FALSE)
}

# Write only the two owned report products -----------------------------------

if (!dir.exists(output_directory) &&
    !dir.create(output_directory, recursive = TRUE)) {
  stop("Could not create the model-reporting output directory.",
       call. = FALSE)
}
write_report_csv(model_selection, selection_output_path)
write_report_csv(model_diagnostics, diagnostic_output_path)

message(
  "Lean model reporting wrote two 16-row tables to ", output_directory, "."
)
invisible(list(
  model_selection = model_selection,
  model_diagnostics = model_diagnostics
))
