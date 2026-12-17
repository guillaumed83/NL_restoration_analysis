#!/usr/bin/env Rscript

# Lean PB exploratory presentation route (Specs 12 and 13).
# Plot mechanics are adapted from the station-density and annual-effect blocks in
# provenance/original_code/Manuscript_figs_tab_corrected/figures_PB_final.R.
# This script reads accepted CSV summaries only; it never reads fits or rebuilds summaries.

if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Missing required package: ggplot2", call. = FALSE)

explore_pb_species_labels <- c(AS = "AS-1+", ASYOY = "AS-0+", BT = "BT-1+", BTYOY = "BT-0+")
explore_pb_species_order <- c("AS-0+", "AS-1+", "BT-0+", "BT-1+")
explore_pb_group_colours <- c(Control = "#222222", Treatment = "#2C7FB8")
explore_pb_model_colours <- c(
  M12_did_restoration = "#1B1B1B", M12_psl_did_restoration = "#7570B3",
  M12_zip_did_restoration = "#D95F02", M12_zip_trt_psi_did_restoration = "#1B9E77")
explore_pb_model_labels <- c(
  M12_did_restoration = "M12 (primary)", M12_psl_did_restoration = "M12 PSL",
  M12_zip_did_restoration = "M12 ZIP (conditional d)",
  M12_zip_trt_psi_did_restoration = "M12 ZIP treatment-psi (conditional d)")

explore_pb_require <- function(x, fields, label) {
  missing <- setdiff(fields, names(x))
  if (length(missing)) stop(label, " lacks fields: ", paste(missing, collapse = ", "), call. = FALSE)
}
explore_pb_unique <- function(x, keys, label) {
  if (anyDuplicated(x[keys])) stop(label, " has duplicate scientific keys: ", paste(keys, collapse = ", "), call. = FALSE)
}
explore_pb_read <- function(root, relative, fields, label) {
  path <- file.path(root, relative)
  if (!file.exists(path)) stop("Missing accepted PB input: ", relative, call. = FALSE)
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA"), encoding = "UTF-8")
  explore_pb_require(x, fields, label)
  x
}
explore_pb_write_csv <- function(x, path) {
  old <- options(digits = 17, scipen = 999)
  on.exit(options(old), add = TRUE)
  write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
explore_pb_paths <- function(root, stem) {
  figures <- file.path(root, "outputs", "exploratory", "PB", "figures")
  tables <- file.path(root, "outputs", "exploratory", "PB", "tables")
  dir.create(figures, recursive = TRUE, showWarnings = FALSE)
  dir.create(tables, recursive = TRUE, showWarnings = FALSE)
  list(png = file.path(figures, paste0(stem, ".png")), csv = file.path(tables, paste0(stem, ".csv")))
}

build_explore_pb_station_density <- function(root = getwd()) {
  source <- explore_pb_read(root, "outputs/PB/density_station.csv",
    c("model", "year", "species", "station", "area", "ntot", "trt", "prior_driven",
      "q2.5", "q25", "q50", "q75", "q97.5"), "PB station density")
  explore_pb_unique(source, c("year", "station", "species"), "PB station density")
  association <- c(Control = "Above", Treatment = "Below")
  if (!all(source$trt %in% names(association))) stop("Unexpected PB treatment label.", call. = FALSE)
  station_groups <- unique(source[c("station", "trt")])
  explore_pb_unique(station_groups, "station", "PB station/group association")
  table <- data.frame(
    year = source$year, station = source$station, species = source$species,
    species_label = unname(explore_pb_species_labels[source$species]),
    treatment_group = source$trt, reach = unname(association[source$trt]),
    association = paste(source$trt, unname(association[source$trt]), sep = " / "),
    model = source$model, units = "fish/m^2", area_m2 = source$area,
    observed_total_catch = source$ntot, prior_driven = source$prior_driven,
    q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50,
    q75 = source$q75, q97.5 = source$q97.5, stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_pb_species_order)
  table$treatment_group <- factor(table$treatment_group, levels = c("Control", "Treatment"))
  table$station <- factor(table$station, levels = unique(source$station))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = station, y = q50, colour = treatment_group)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.35, alpha = 0.55) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75), linewidth = 1.15) +
    ggplot2::geom_point(size = 1.5) +
    ggplot2::facet_grid(species_label ~ year, scales = "free_y") +
    ggplot2::scale_colour_manual(values = explore_pb_group_colours, breaks = names(explore_pb_group_colours)) +
    ggplot2::labs(title = "PB station density", subtitle = "Points: median; thin/thick intervals: 95%/50% CrI",
                  x = "Station", y = "Density (fish/m^2)", colour = "Group") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  list(table = transform(table, species_label = as.character(species_label),
                         treatment_group = as.character(treatment_group), station = as.character(station)), plot = plot)
}

build_explore_pb_zero_capture <- function(root = getwd()) {
  source <- explore_pb_read(root, "outputs/PB/zero_capture_station_years.csv",
    c("species", "trt", "year", "n_station_years", "n_zero", "pct_zero"), "PB zero capture")
  explore_pb_unique(source, c("species", "trt", "year"), "PB zero capture")
  table <- data.frame(
    year = source$year, species = source$species,
    species_label = unname(explore_pb_species_labels[source$species]), treatment_group = source$trt,
    sampled_station_years = source$n_station_years, zero_capture_count = source$n_zero,
    percent_zero = source$pct_zero,
    zero_definition = "Observed total catch across retained sweeps equals zero",
    denominator_definition = "Observed sampled station-years in this species/group/year row",
    scope_note = "PB accepted source; AS-0+/1992 stocking combination excluded",
    stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_pb_species_order)
  table$treatment_group <- factor(table$treatment_group, levels = c("Control", "Treatment"))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = treatment_group, fill = percent_zero)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = paste0(zero_capture_count, "/", sampled_station_years)), size = 3.2) +
    ggplot2::facet_wrap(~species_label, ncol = 2, drop = FALSE) +
    ggplot2::scale_fill_gradient(low = "#F7FBFF", high = "#2171B5", limits = c(0, 100), na.value = "grey90") +
    ggplot2::labs(title = "PB observed zero-capture coverage",
      subtitle = "Labels are zero-capture station-years / sampled station-years; blank cells are not inferred",
      x = "Year", y = NULL, fill = "% zero") + ggplot2::theme_bw(base_size = 11)
  list(table = transform(table, species_label = as.character(species_label),
                         treatment_group = as.character(treatment_group)), plot = plot)
}

build_explore_pb_effect_sensitivity <- function(root = getwd()) {
  source <- explore_pb_read(root, "outputs/PB/retained_sensitivity_effects.csv",
    c("model", "response", "year", "contrast", "q2.5", "q25", "q50", "q75", "q97.5", "prob_pos"),
    "PB retained sensitivity effects")
  source <- source[!is.na(source$year) & source$contrast == "DiD contrast relative to 1990", , drop = FALSE]
  explore_pb_unique(source, c("model", "response", "year", "contrast"), "PB annual sensitivity effects")
  if (nrow(source) != 60L || any(source$response == "ASYOY" & source$year == 1992) || any(source$year == 1990))
    stop("PB annual sensitivity scope is not the required 15 keys per model.", call. = FALSE)
  conditional <- grepl("zip", source$model, ignore.case = TRUE)
  table <- data.frame(
    model = source$model, model_display = unname(explore_pb_model_labels[source$model]),
    primary_reference = "M12_did_restoration", conditional_on_occupancy = conditional,
    estimand_note = ifelse(conditional, "Conditional density log-effect given occupancy", "Unconditional density log-effect"),
    species = source$response, species_label = unname(explore_pb_species_labels[source$response]),
    year = source$year, contrast = source$contrast, scale = "log density effect",
    q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50, q75 = source$q75, q97.5 = source$q97.5,
    posterior_probability_positive = source$prob_pos, stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_pb_species_order)
  table$model <- factor(table$model, levels = names(explore_pb_model_colours))
  dodge <- ggplot2::position_dodge(width = 0.62)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, colour = model, group = model)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q2.5, ymax = q97.5), width = 0.16, linewidth = 0.35, position = dodge) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q25, ymax = q75), width = 0.08, linewidth = 1.05, position = dodge) +
    ggplot2::geom_point(position = dodge, size = 1.8) + ggplot2::facet_wrap(~species_label, ncol = 2, scales = "free_y") +
    ggplot2::scale_colour_manual(values = explore_pb_model_colours, breaks = names(explore_pb_model_colours),
                                 labels = explore_pb_model_labels) +
    ggplot2::labs(title = "PB annual effect sensitivity", subtitle = "DiD relative to 1990; ZIP density effects are conditional on occupancy",
                  x = "Year", y = "Effect (log-density scale)", colour = "Retained model") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label), model = as.character(model)), plot = plot)
}

build_explore_pb_group_biomass <- function(root = getwd()) {
  component <- explore_pb_read(root, "outputs/PB/biomass_group.csv",
    c("model", "year", "species", "trt", "n_stations", "q2.5", "q25", "q50", "q75", "q97.5",
      "mean", "sd", "prob_pos", "quantity"), "PB group biomass components")
  total <- explore_pb_read(root, "outputs/PB/biomass_total_group.csv",
    c("model", "year", "trt", "n_stations", "q2.5", "q25", "q50", "q75", "q97.5", "mean", "sd"),
    "PB stored group biomass totals")
  explore_pb_unique(component, c("year", "species", "trt"), "PB group biomass components")
  explore_pb_unique(total, c("year", "trt"), "PB stored group biomass totals")
  if (any(component$species == "ASYOY" & component$year == 1992L))
    stop("PB AS-0+/1992 must remain excluded from group biomass.", call. = FALSE)
  association <- c(Control = "Above", Treatment = "Below")
  make_rows <- function(x, total_row = FALSE) data.frame(
    year = x$year,
    species = if (total_row) "ALL_SALMONIDS" else x$species,
    species_label = if (total_row) "Stored all-salmonid total" else unname(explore_pb_species_labels[x$species]),
    treatment_group = x$trt, reach = unname(association[x$trt]),
    model = x$model, n_stations = x$n_stations,
    quantity_class = if (total_row) "stored_draw_wise_total" else "species_component",
    quantity_definition = if (total_row)
      "Stored draw-wise sum across species followed by group averaging; not a sum of displayed medians" else
      "Draw-wise station biomass density averaged within year/species/group",
    source_units = "g/100m^2", display_units = "g/m^2", conversion_divisor = 100,
    source_q2.5 = x$q2.5, source_q25 = x$q25, source_q50 = x$q50,
    source_q75 = x$q75, source_q97.5 = x$q97.5,
    q2.5 = x$q2.5 / 100, q25 = x$q25 / 100, q50 = x$q50 / 100,
    q75 = x$q75 / 100, q97.5 = x$q97.5 / 100,
    source_mean = x$mean, source_sd = x$sd,
    posterior_probability_positive = if (total_row) NA_real_ else x$prob_pos,
    source_file = if (total_row) "outputs/PB/biomass_total_group.csv" else "outputs/PB/biomass_group.csv",
    stringsAsFactors = FALSE)
  table <- rbind(make_rows(component), make_rows(total, TRUE))
  table$species_label <- factor(table$species_label,
    levels = c(explore_pb_species_order, "Stored all-salmonid total"))
  table$treatment_group <- factor(table$treatment_group, levels = c("Control", "Treatment"))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, colour = treatment_group,
                                               group = treatment_group)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5),
                            position = ggplot2::position_dodge(width = 0.42), linewidth = 0.35, alpha = 0.6) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75),
                            position = ggplot2::position_dodge(width = 0.42), linewidth = 1.05) +
    ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.42), size = 1.7) +
    ggplot2::facet_wrap(~species_label, scales = "free_y", ncol = 2, drop = FALSE) +
    ggplot2::scale_colour_manual(values = explore_pb_group_colours) +
    ggplot2::labs(title = "PB group biomass density",
      subtitle = "Stored species components and independent draw-wise total; thin/thick intervals: 95%/50% CrI",
      x = "Year", y = "Biomass density (g/m^2)", colour = "Group") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label),
                         treatment_group = as.character(treatment_group)), plot = plot)
}

build_explore_pb_productive_capacity <- function(root = getwd()) {
  source <- explore_pb_read(root, "outputs/PB/potential_production.csv",
    c("model", "year", "above_units", "below_units", "total_units",
      "average_biomass_q2.5", "average_biomass_q25", "average_biomass_q50", "average_biomass_q75",
      "average_biomass_q97.5", "potential_kg_q2.5", "potential_kg_q25", "potential_kg_q50",
      "potential_kg_q75", "potential_kg_q97.5", "fold_vs_1990_q2.5", "fold_vs_1990_q25",
      "fold_vs_1990_q50", "fold_vs_1990_q75", "fold_vs_1990_q97.5", "prob_exceeds_1990"),
    "PB productive capacity")
  explore_pb_unique(source, "year", "PB productive capacity")
  common <- data.frame(model = source$model, year = source$year, above_area_units = source$above_units,
    below_area_units = source$below_units, total_area_units = source$total_units,
    average_biomass_source_units = "g/100m^2",
    average_biomass_q2.5 = source$average_biomass_q2.5,
    average_biomass_q25 = source$average_biomass_q25, average_biomass_q50 = source$average_biomass_q50,
    average_biomass_q75 = source$average_biomass_q75, average_biomass_q97.5 = source$average_biomass_q97.5,
    posterior_probability_exceeds_1990 = source$prob_exceeds_1990,
    baseline_year = 1990L, stocking_exclusion = "AS-0+/1992 excluded from accepted PB model frame",
    source_file = "outputs/PB/potential_production.csv", stringsAsFactors = FALSE)
  capacity <- cbind(common, data.frame(metric = "Potential production", units = "kg",
    quantity_definition = "Stored draw-wise potential production under accepted habitat-area assumptions",
    q2.5 = source$potential_kg_q2.5, q25 = source$potential_kg_q25, q50 = source$potential_kg_q50,
    q75 = source$potential_kg_q75, q97.5 = source$potential_kg_q97.5,
    reference_value = NA_real_, interval_availability = "95% and 50%", stringsAsFactors = FALSE))
  fold <- cbind(common, data.frame(metric = "Fold vs 1990", units = "fold",
    quantity_definition = "Stored draw-wise fold relative to the 1990 pre-project baseline; not a ratio of displayed medians",
    q2.5 = source$fold_vs_1990_q2.5, q25 = source$fold_vs_1990_q25, q50 = source$fold_vs_1990_q50,
    q75 = source$fold_vs_1990_q75, q97.5 = source$fold_vs_1990_q97.5,
    reference_value = 1, interval_availability = "95% and 50%", stringsAsFactors = FALSE))
  table <- rbind(capacity, fold)
  refs <- data.frame(metric = "Fold vs 1990", reference_value = 1)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, group = 1)) +
    ggplot2::geom_hline(data = refs, ggplot2::aes(yintercept = reference_value),
                        inherit.aes = FALSE, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.4, colour = "#2C7FB8") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75), linewidth = 1.15, colour = "#2C7FB8") +
    ggplot2::geom_point(size = 2, colour = "#1B1B1B") +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 1) +
    ggplot2::labs(title = "PB productive capacity",
      subtitle = "Potential production: kg; Fold vs 1990: dimensionless fold change; 1990 is the pre-project baseline",
      x = "Year", y = "Metric-specific units") + ggplot2::theme_bw(base_size = 11)
  list(table = table, plot = plot)
}

build_explore_pb_occupancy_contrasts <- function(root = getwd()) {
  relative <- "provenance/contracts/pb_treatment_occupancy_differences.csv"
  source <- explore_pb_read(root, relative,
    c("model", "species_lifestage", "parameter", "median", "cri_lower", "cri_upper", "pr_positive", "n_draws"),
    "PB occupancy contrasts")
  explore_pb_unique(source, c("model", "parameter"), "PB occupancy contrasts")
  expected <- paste0("psi_diff[", 1:4, "]")
  if (!identical(source$parameter, expected) || any(source$model != "M12_zip_trt_psi_did_restoration"))
    stop("PB occupancy authority rows or index order differ from the accepted four-row scope.", call. = FALSE)
  table <- data.frame(model = source$model, parameter = source$parameter,
    species_label = source$species_lifestage, contrast = "Treatment - Control",
    quantity_definition = "Direct stored difference in occupancy probability",
    units = "difference in probability", interval_availability = "95% only",
    q2.5 = source$cri_lower, q25 = NA_real_, q50 = source$median, q75 = NA_real_, q97.5 = source$cri_upper,
    posterior_probability_positive = source$pr_positive, n_draws = source$n_draws,
    source_file = relative, stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = c("AS-1+", "AS-0+", "BT-1+", "BT-0+"))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = species_label, y = q50)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q2.5, ymax = q97.5), width = 0.16, linewidth = 0.5,
                           colour = "#2C7FB8") + ggplot2::geom_point(size = 2, colour = "#1B1B1B") +
    ggplot2::coord_cartesian(ylim = c(-1, 1)) +
    ggplot2::labs(title = "PB occupancy contrasts", subtitle = "Direct treatment-minus-control differences; 95% CrI",
                  x = "Species/life stage", y = "Difference in occupancy probability") +
    ggplot2::theme_bw(base_size = 11)
  list(table = transform(table, species_label = as.character(species_label)), plot = plot)
}

write_explore_pb_product <- function(stem, built, root = getwd(), width, height) {
  paths <- explore_pb_paths(root, stem)
  explore_pb_write_csv(built$table, paths$csv)
  ggplot2::ggsave(paths$png, built$plot, width = width, height = height, units = "in", dpi = 180, bg = "white")
  invisible(paths)
}
write_explore_pb_station_density <- function(root = getwd())
  write_explore_pb_product("station_density", build_explore_pb_station_density(root), root, 16, 10)
write_explore_pb_zero_capture <- function(root = getwd())
  write_explore_pb_product("zero_capture", build_explore_pb_zero_capture(root), root, 11, 7)
write_explore_pb_effect_sensitivity <- function(root = getwd())
  write_explore_pb_product("effect_sensitivity", build_explore_pb_effect_sensitivity(root), root, 12, 8)
write_explore_pb_group_biomass <- function(root = getwd())
  write_explore_pb_product("group_biomass", build_explore_pb_group_biomass(root), root, 12, 10)
write_explore_pb_productive_capacity <- function(root = getwd())
  write_explore_pb_product("productive_capacity", build_explore_pb_productive_capacity(root), root, 9, 8)
write_explore_pb_occupancy_contrasts <- function(root = getwd())
  write_explore_pb_product("occupancy_contrasts", build_explore_pb_occupancy_contrasts(root), root, 8, 5.5)
explore_pb_writers <- function() list(
  station_density = write_explore_pb_station_density,
  zero_capture = write_explore_pb_zero_capture,
  effect_sensitivity = write_explore_pb_effect_sensitivity,
  group_biomass = write_explore_pb_group_biomass,
  productive_capacity = write_explore_pb_productive_capacity,
  occupancy_contrasts = write_explore_pb_occupancy_contrasts)
write_explore_pb_selected <- function(products, root = getwd()) {
  writers <- explore_pb_writers(); products <- unique(products)
  unknown <- setdiff(products, names(writers))
  if (length(unknown)) stop("Unknown PB exploratory product(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  paths <- lapply(products, function(product) writers[[product]](root)); names(paths) <- products
  invisible(paths)
}
write_explore_pb_spec13 <- function(root = getwd())
  write_explore_pb_selected(c("group_biomass", "productive_capacity", "occupancy_contrasts"), root)
write_explore_pb_all <- function(root = getwd()) {
  write_explore_pb_selected(names(explore_pb_writers()), root)
}

explore_pb_args <- commandArgs(trailingOnly = TRUE)
explore_pb_load_only <- identical(Sys.getenv("RESTORATION_EXPLORE_LOAD_ONLY", unset = "0"), "1") ||
  (sys.nframe() == 0L && "--load-only" %in% explore_pb_args)
if (!explore_pb_load_only) {
  selector <- grep("^--products=", explore_pb_args, value = TRUE)
  if (length(selector) > 1L) stop("Use at most one --products= selector.", call. = FALSE)
  products <- if (length(selector)) strsplit(sub("^--products=", "", selector), ",", fixed = TRUE)[[1]] else
    names(explore_pb_writers())
  products <- trimws(products); products <- products[nzchar(products)]
  write_explore_pb_selected(products, getwd())
  cat("PB exploratory outputs PASS:", length(products), "PNG/CSV pair(s):", paste(products, collapse = ", "), "\n")
}
