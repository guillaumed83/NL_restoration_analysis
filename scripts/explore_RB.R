#!/usr/bin/env Rscript

# Lean RB exploratory presentation route (Specs 12 and 13).
# Plot mechanics are adapted from the station-density and annual-effect blocks in
# provenance/original_code/Manuscript_figs_tab_corrected/figures_RB_final.R.
# Accepted compact CSV summaries are the only numerical inputs.

if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Missing required package: ggplot2", call. = FALSE)

explore_rb_species_labels <- c(AS = "AS-1+", ASYOY = "AS-0+", BT = "BT-1+", BTYOY = "BT-0+")
explore_rb_species_order <- c("AS-0+", "AS-1+", "BT-0+", "BT-1+")
explore_rb_group_colours <- c(Control = "#222222", Treatment = "#2C7FB8")
explore_rb_model_colours <- c(m13c = "#1B1B1B", m13c_zip = "#D95F02", m13c_zip_trt_psi = "#1B9E77")
explore_rb_model_labels <- c(m13c = "M13c (primary)", m13c_zip = "M13c ZIP (conditional d)",
                             m13c_zip_trt_psi = "M13c ZIP treatment-psi (conditional d)")

explore_rb_require <- function(x, fields, label) {
  missing <- setdiff(fields, names(x)); if (length(missing)) stop(label, " lacks fields: ", paste(missing, collapse = ", "), call. = FALSE)
}
explore_rb_unique <- function(x, keys, label) {
  if (anyDuplicated(x[keys])) stop(label, " has duplicate scientific keys: ", paste(keys, collapse = ", "), call. = FALSE)
}
explore_rb_read <- function(root, relative, fields, label) {
  path <- file.path(root, relative); if (!file.exists(path)) stop("Missing accepted RB input: ", relative, call. = FALSE)
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA"), encoding = "UTF-8")
  explore_rb_require(x, fields, label); x
}
explore_rb_write_csv <- function(x, path) {
  old <- options(digits = 17, scipen = 999); on.exit(options(old), add = TRUE)
  write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
explore_rb_paths <- function(root, stem) {
  figures <- file.path(root, "outputs", "exploratory", "RB", "figures")
  tables <- file.path(root, "outputs", "exploratory", "RB", "tables")
  dir.create(figures, recursive = TRUE, showWarnings = FALSE); dir.create(tables, recursive = TRUE, showWarnings = FALSE)
  list(png = file.path(figures, paste0(stem, ".png")), csv = file.path(tables, paste0(stem, ".csv")))
}

build_explore_rb_station_density <- function(root = getwd()) {
  source <- explore_rb_read(root, "outputs/RB/density_station_year.csv",
    c("station", "year", "species", "group_label", "treat", "ntot", "prior_driven", "model", "units",
      "q2.5", "q25", "q50", "q75", "q97.5", "posterior_probability_positive"), "RB station density")
  explore_rb_unique(source, c("station", "year", "species"), "RB station density")
  station_groups <- unique(source[c("station", "group_label", "treat")])
  explore_rb_unique(station_groups, "station", "RB station/group association")
  expected <- ifelse(source$treat == 1L, "Treatment", "Control")
  if (!identical(expected, source$group_label)) stop("RB treatment label/code association mismatch.", call. = FALSE)
  table <- data.frame(
    year = source$year, station = source$station, species = source$species,
    species_label = unname(explore_rb_species_labels[source$species]), treatment_group = source$group_label,
    treatment_code = source$treat, model = source$model, units = source$units,
    observed_total_catch = source$ntot, prior_driven = source$prior_driven,
    q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50, q75 = source$q75, q97.5 = source$q97.5,
    posterior_probability_positive = source$posterior_probability_positive, stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_rb_species_order)
  table$treatment_group <- factor(table$treatment_group, levels = c("Control", "Treatment"))
  table$station <- factor(table$station, levels = sort(unique(source$station)))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = station, y = q50, colour = treatment_group)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.35, alpha = 0.55) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75), linewidth = 1.15) + ggplot2::geom_point(size = 1.5) +
    ggplot2::facet_grid(species_label ~ year, scales = "free_y") +
    ggplot2::scale_colour_manual(values = explore_rb_group_colours, breaks = names(explore_rb_group_colours)) +
    ggplot2::labs(title = "RB station density", subtitle = "Points: median; thin/thick intervals: 95%/50% CrI",
                  x = "Station", y = "Density (fish/m^2)", colour = "Group") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  list(table = transform(table, species_label = as.character(species_label), treatment_group = as.character(treatment_group),
                         station = as.integer(as.character(station))), plot = plot)
}

build_explore_rb_zero_capture <- function(root = getwd()) {
  source <- explore_rb_read(root, "outputs/RB/zero_capture_station_years.csv",
    c("year", "species", "group_label", "n_units", "n_zero", "percent_zero"), "RB zero capture")
  explore_rb_unique(source, c("year", "species", "group_label"), "RB zero capture")
  table <- data.frame(
    year = source$year, species = source$species, species_label = unname(explore_rb_species_labels[source$species]),
    treatment_group = source$group_label, sampled_station_years = source$n_units,
    zero_capture_count = source$n_zero, percent_zero = source$percent_zero,
    zero_definition = "Observed total catch across retained sweeps equals zero",
    denominator_definition = "Observed sampled station-years in this species/group/year row",
    scope_note = "RB accepted observed station-year source", stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_rb_species_order)
  table$treatment_group <- factor(table$treatment_group, levels = c("Control", "Treatment"))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = treatment_group, fill = percent_zero)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = paste0(zero_capture_count, "/", sampled_station_years)), size = 3.2) +
    ggplot2::facet_wrap(~species_label, ncol = 2, drop = FALSE) +
    ggplot2::scale_fill_gradient(low = "#F7FBFF", high = "#2171B5", limits = c(0, 100), na.value = "grey90") +
    ggplot2::labs(title = "RB observed zero-capture coverage",
      subtitle = "Labels are zero-capture station-years / sampled station-years",
      x = "Year", y = NULL, fill = "% zero") + ggplot2::theme_bw(base_size = 11)
  list(table = transform(table, species_label = as.character(species_label),
                         treatment_group = as.character(treatment_group)), plot = plot)
}

build_explore_rb_effect_sensitivity <- function(root = getwd()) {
  source <- explore_rb_read(root, "outputs/RB/retained_sensitivity_treatment_effects.csv",
    c("year", "species", "model", "contrast", "scale", "units", "q2.5", "q25", "q50", "q75", "q97.5",
      "posterior_probability_positive"), "RB retained sensitivity effects")
  explore_rb_unique(source, c("model", "year", "species", "contrast"), "RB annual sensitivity effects")
  if (nrow(source) != 48L || !setequal(unique(source$model), names(explore_rb_model_colours)))
    stop("RB sensitivity scope is not the required 16 keys for each retained accepted model.", call. = FALSE)
  conditional <- grepl("zip", source$model, ignore.case = TRUE)
  table <- data.frame(
    model = source$model, model_display = unname(explore_rb_model_labels[source$model]),
    primary_reference = "M13c", conditional_on_occupancy = conditional,
    estimand_note = ifelse(conditional, "Conditional density log-effect given occupancy", "Unconditional density log-effect"),
    species = source$species, species_label = unname(explore_rb_species_labels[source$species]), year = source$year,
    contrast = source$contrast, scale = source$scale, units = source$units,
    q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50, q75 = source$q75, q97.5 = source$q97.5,
    posterior_probability_positive = source$posterior_probability_positive, stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_rb_species_order)
  table$model <- factor(table$model, levels = names(explore_rb_model_colours))
  dodge <- ggplot2::position_dodge(width = 0.58)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, colour = model, group = model)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q2.5, ymax = q97.5), width = 0.16, linewidth = 0.35, position = dodge) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q25, ymax = q75), width = 0.08, linewidth = 1.05, position = dodge) +
    ggplot2::geom_point(position = dodge, size = 1.8) + ggplot2::facet_wrap(~species_label, ncol = 2, scales = "free_y") +
    ggplot2::scale_colour_manual(values = explore_rb_model_colours, breaks = names(explore_rb_model_colours), labels = explore_rb_model_labels) +
    ggplot2::labs(title = "RB annual effect sensitivity", subtitle = "Treatment minus Control; ZIP density effects are conditional on occupancy",
                  x = "Year", y = "Effect (log-density scale)", colour = "Retained model") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label), model = as.character(model)), plot = plot)
}

explore_rb_biomass_rows <- function(x, total_row, grain, source_file) {
  data.frame(
    year = x$year, station = if (startsWith(grain, "station")) x$station else NA_integer_,
    species = if (total_row) "ALL_SALMONIDS" else x$species,
    species_label = if (total_row) "Stored all-salmonid total" else unname(explore_rb_species_labels[x$species]),
    treatment_group = x$group_label, treatment_code = x$treat,
    model = if ("model" %in% names(x)) x$model else "m13c", grain = grain,
    quantity_class = if (total_row) "stored_draw_wise_total" else "species_component",
    quantity_definition = if (total_row)
      "Stored draw-wise sum across species; not a sum of displayed component medians" else
      if (startsWith(grain, "station")) "Station-year species biomass density from accepted primary-model density and corrected weight" else
        "Draw-wise station biomass density averaged within year/species/treatment group",
    source_units = x$units, display_units = "g/m^2", conversion_divisor = 100,
    source_q2.5 = x$q2.5, source_q25 = x$q25, source_q50 = x$q50,
    source_q75 = x$q75, source_q97.5 = x$q97.5,
    q2.5 = x$q2.5 / 100, q25 = x$q25 / 100, q50 = x$q50 / 100,
    q75 = x$q75 / 100, q97.5 = x$q97.5 / 100,
    posterior_probability_positive = x$posterior_probability_positive,
    corrected_weight_g = if (!total_row && "w_bar" %in% names(x)) x$w_bar else NA_real_,
    weight_sd_g = if (!total_row && "w_sd" %in% names(x)) x$w_sd else NA_real_,
    weight_fish_count = if (!total_row && "n_fish" %in% names(x)) x$n_fish else NA_integer_,
    weight_source = if (!total_row && "weight_source" %in% names(x)) x$weight_source else NA_character_,
    threshold_exceedance_probability = if (total_row && "p_above" %in% names(x)) x$p_above else NA_real_,
    source_file = source_file, stringsAsFactors = FALSE)
}

build_explore_rb_group_biomass <- function(root = getwd()) {
  component <- explore_rb_read(root, "outputs/RB/biomass_treatment_year.csv",
    c("year", "species", "treat", "group_label", "model", "units", "q2.5", "q25", "q50", "q75", "q97.5",
      "posterior_probability_positive"), "RB group biomass components")
  total <- explore_rb_read(root, "outputs/RB/total_biomass_treatment_year.csv",
    c("year", "treat", "group_label", "q2.5", "q25", "q50", "q75", "q97.5",
      "posterior_probability_positive", "units", "p_above"), "RB stored group biomass totals")
  explore_rb_unique(component, c("year", "species", "group_label"), "RB group biomass components")
  explore_rb_unique(total, c("year", "group_label"), "RB stored group biomass totals")
  table <- rbind(
    explore_rb_biomass_rows(component, FALSE, "treatment_group_year", "outputs/RB/biomass_treatment_year.csv"),
    explore_rb_biomass_rows(total, TRUE, "treatment_group_year", "outputs/RB/total_biomass_treatment_year.csv"))
  table$species_label <- factor(table$species_label,
    levels = c(explore_rb_species_order, "Stored all-salmonid total"))
  table$treatment_group <- factor(table$treatment_group, levels = c("Control", "Treatment"))
  dodge <- ggplot2::position_dodge(width = 0.45)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, colour = treatment_group,
                                               group = treatment_group)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5), position = dodge, linewidth = 0.35, alpha = 0.6) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75), position = dodge, linewidth = 1.05) +
    ggplot2::geom_point(position = dodge, size = 1.7) +
    ggplot2::facet_wrap(~species_label, scales = "free_y", ncol = 2) +
    ggplot2::scale_colour_manual(values = explore_rb_group_colours) +
    ggplot2::labs(title = "RB group biomass density",
      subtitle = "Stored species components and independent draw-wise total; thin/thick intervals: 95%/50% CrI",
      x = "Year", y = "Biomass density (g/m^2)", colour = "Group") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label),
                         treatment_group = as.character(treatment_group)), plot = plot)
}

build_explore_rb_station_biomass <- function(root = getwd()) {
  component <- explore_rb_read(root, "outputs/RB/biomass_station_year.csv",
    c("station", "year", "species", "group_label", "treat", "w_bar", "w_sd", "n_fish", "weight_source",
      "units", "q2.5", "q25", "q50", "q75", "q97.5", "posterior_probability_positive"),
    "RB station biomass components")
  total <- explore_rb_read(root, "outputs/RB/total_biomass_station_year.csv",
    c("year", "station", "treat", "group_label", "q2.5", "q25", "q50", "q75", "q97.5",
      "posterior_probability_positive", "units", "p_above"), "RB stored station biomass totals")
  explore_rb_unique(component, c("year", "station", "species"), "RB station biomass components")
  explore_rb_unique(total, c("year", "station"), "RB stored station biomass totals")
  table <- rbind(
    explore_rb_biomass_rows(component, FALSE, "station_year", "outputs/RB/biomass_station_year.csv"),
    explore_rb_biomass_rows(total, TRUE, "station_year", "outputs/RB/total_biomass_station_year.csv"))
  table$species_label <- factor(table$species_label,
    levels = c(explore_rb_species_order, "Stored all-salmonid total"))
  table$treatment_group <- factor(table$treatment_group, levels = c("Control", "Treatment"))
  table$station <- factor(table$station, levels = sort(unique(table$station)))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = station, y = q50, colour = treatment_group)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.3, alpha = 0.55) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75), linewidth = 0.95) +
    ggplot2::geom_point(size = 1.3) + ggplot2::facet_grid(species_label ~ year, scales = "free_y") +
    ggplot2::scale_colour_manual(values = explore_rb_group_colours) +
    ggplot2::labs(title = "RB station biomass density",
      subtitle = "Stored total uncertainty is draw-wise and independent of component medians",
      x = "Station", y = "Biomass density (g/m^2)", colour = "Group") +
    ggplot2::theme_bw(base_size = 8.5) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  list(table = transform(table, species_label = as.character(species_label),
                         treatment_group = as.character(treatment_group), station = as.integer(as.character(station))), plot = plot)
}

build_explore_rb_biomass_contrasts <- function(root = getwd()) {
  source <- explore_rb_read(root, "outputs/RB/biomass_treatment_contrasts.csv",
    c("year", "species", "contrast", "units", "q2.5", "q25", "q50", "q75", "q97.5",
      "posterior_probability_positive"), "RB biomass contrasts")
  explore_rb_unique(source, c("year", "species", "contrast"), "RB biomass contrasts")
  if (any(source$contrast != "Treatment - Control")) stop("RB biomass contrast direction differs.", call. = FALSE)
  table <- data.frame(year = source$year, species = source$species,
    species_label = unname(explore_rb_species_labels[source$species]), contrast = source$contrast,
    model = "m13c", quantity_definition = "Direct stored response-scale group biomass-density difference",
    source_units = source$units, display_units = "g/m^2", conversion_divisor = 100,
    source_q2.5 = source$q2.5, source_q25 = source$q25, source_q50 = source$q50,
    source_q75 = source$q75, source_q97.5 = source$q97.5,
    q2.5 = source$q2.5 / 100, q25 = source$q25 / 100, q50 = source$q50 / 100,
    q75 = source$q75 / 100, q97.5 = source$q97.5 / 100,
    posterior_probability_positive = source$posterior_probability_positive,
    source_file = "outputs/RB/biomass_treatment_contrasts.csv", stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_rb_species_order)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, group = 1)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.35, colour = "#2C7FB8") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75), linewidth = 1.05, colour = "#2C7FB8") +
    ggplot2::geom_point(size = 1.8) + ggplot2::facet_wrap(~species_label, scales = "free_y", ncol = 2) +
    ggplot2::labs(title = "RB biomass-density contrasts", subtitle = "Direct Treatment minus Control distributions",
                  x = "Year", y = "Difference in biomass density (g/m^2)") + ggplot2::theme_bw(base_size = 10)
  list(table = transform(table, species_label = as.character(species_label)), plot = plot)
}

build_explore_rb_replacement_capacity <- function(root = getwd()) {
  source <- explore_rb_read(root, "outputs/RB/replacement_capacity.csv",
    c("year", "group_label", "q2.5", "q25", "q50", "q75", "q97.5", "p_above",
      "replacement_threshold_g_100m2", "capacity_ratio_median"), "RB replacement capacity")
  explore_rb_unique(source, c("year", "group_label"), "RB replacement capacity")
  common <- data.frame(year = source$year, treatment_group = source$group_label, model = "m13c",
    source_threshold_g_per_100m2 = source$replacement_threshold_g_100m2,
    display_threshold_g_per_m2 = source$replacement_threshold_g_100m2 / 100,
    strict_exceedance_probability = source$p_above,
    historical_destroyed_total_kg = 23.940, accepted_2001_manuscript_mass_kg = 24.266,
    source_file = "outputs/RB/replacement_capacity.csv", stringsAsFactors = FALSE)
  density <- cbind(common, data.frame(metric = "Biomass density", units = "g/m^2",
    quantity_definition = "Stored Treatment-group total biomass density; threshold exceedance is strict",
    q2.5 = source$q2.5 / 100, q25 = source$q25 / 100, q50 = source$q50 / 100,
    q75 = source$q75 / 100, q97.5 = source$q97.5 / 100,
    reference_value = source$replacement_threshold_g_100m2 / 100,
    interval_availability = "95% and 50%", stringsAsFactors = FALSE))
  ratio <- cbind(common, data.frame(metric = "Capacity ratio", units = "fold",
    quantity_definition = "Stored median biomass-density ratio to 239.4 g/100m^2; interval unavailable",
    q2.5 = NA_real_, q25 = NA_real_, q50 = source$capacity_ratio_median, q75 = NA_real_, q97.5 = NA_real_,
    reference_value = 1, interval_availability = "median only", stringsAsFactors = FALSE))
  table <- rbind(density, ratio)
  refs <- unique(table[c("metric", "reference_value")])
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, group = 1)) +
    ggplot2::geom_hline(data = refs, ggplot2::aes(yintercept = reference_value), inherit.aes = FALSE,
                        linetype = "dashed", colour = "#B2182B") +
    ggplot2::geom_linerange(data = density, ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.4,
                            colour = "#2C7FB8") +
    ggplot2::geom_linerange(data = density, ggplot2::aes(ymin = q25, ymax = q75), linewidth = 1.15,
                            colour = "#2C7FB8") + ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(~metric, scales = "free_y", ncol = 1) +
    ggplot2::labs(title = "RB replacement capacity",
      subtitle = "Density threshold: 2.394 g/m^2; ratio reference: 1; ratio intervals are unavailable",
      x = "Year", y = "Metric-specific units") + ggplot2::theme_bw(base_size = 11)
  list(table = table, plot = plot)
}

build_explore_rb_life_stage_weights <- function(root = getwd()) {
  source <- explore_rb_read(root, "outputs/RB/life_stage_weights_corrected.csv",
    c("year", "station", "species", "unit_idx", "w_bar", "w_sd", "n_fish", "weight_source"),
    "RB corrected life-stage weights")
  explore_rb_unique(source, c("year", "station", "species"), "RB corrected life-stage weights")
  available <- source$n_fish > 0L
  table <- data.frame(year = source$year, station = source$station, species = source$species,
    species_label = unname(explore_rb_species_labels[source$species]), unit_idx = source$unit_idx,
    source_weight_g = source$w_bar, display_weight_g = ifelse(available, source$w_bar, NA_real_),
    weight_sd_g = source$w_sd, fish_count = source$n_fish, weight_source = source$weight_source,
    weight_status = ifelse(available, "observed_first_three_sweeps", "zero_catch_no_empirical_weight"),
    units = "g", uncertainty_plotted = FALSE,
    missingness_note = ifelse(available, NA_character_, "Stored zero fixes biomass for zero catch; it is not a biological mean weight"),
    source_file = "outputs/RB/life_stage_weights_corrected.csv", stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_rb_species_order)
  table$station <- factor(table$station, levels = sort(unique(table$station)))
  plotted <- table[is.finite(table$display_weight_g), , drop = FALSE]
  plot <- ggplot2::ggplot(plotted, ggplot2::aes(x = station, y = display_weight_g, colour = species_label)) +
    ggplot2::geom_point(size = 1.8) + ggplot2::facet_grid(species_label ~ year, scales = "free_y") +
    ggplot2::scale_colour_manual(values = c("AS-0+" = "#1B9E77", "AS-1+" = "#1F78B4",
                                             "BT-0+" = "#E6AB02", "BT-1+" = "#D95F02"), guide = "none") +
    ggplot2::labs(title = "RB corrected life-stage weights",
      subtitle = "First-three-sweep empirical means; zero-catch rows are omitted rather than plotted as zero",
      x = "Station", y = "Representative weight (g)") + ggplot2::theme_bw(base_size = 8.5) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  list(table = transform(table, species_label = as.character(species_label),
                         station = as.integer(as.character(station))), plot = plot)
}

build_explore_rb_occupancy_probabilities <- function(root = getwd()) {
  source <- explore_rb_read(root, "outputs/RB/retained_sensitivity_other_parameters.csv",
    c("param", "q2.5", "q25", "q50", "q75", "q97.5", "posterior_probability_positive",
      "model", "response"), "RB retained occupancy parameters")
  source <- source[source$response == "occupancy probability" & source$model %in% c("m13c_zip", "m13c_zip_trt_psi"), , drop = FALSE]
  if (nrow(source) != 12L) stop("RB occupancy-probability scope must contain 12 direct psi rows.", call. = FALSE)
  index_text <- sub("^psi\\[([^]]+)\\]$", "\\1", source$param)
  indices <- strsplit(index_text, ",", fixed = TRUE)
  species_index <- as.integer(vapply(indices, `[`, character(1), 1L))
  group_index <- vapply(indices, function(z) if (length(z) == 2L) as.integer(z[2]) else NA_integer_, integer(1))
  species <- c("AS", "ASYOY", "BT", "BTYOY")[species_index]
  scope <- ifelse(is.na(group_index), "Shared across Control/Treatment", c("Control", "Treatment")[group_index])
  table <- data.frame(model = source$model, parameter = source$param, species = species,
    species_label = unname(explore_rb_species_labels[species]), occupancy_scope = scope,
    index_mapping = "psi[species,group]; one-index psi is species-only shared occupancy",
    units = "probability", q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50,
    q75 = source$q75, q97.5 = source$q97.5,
    posterior_probability_positive = source$posterior_probability_positive,
    source_file = "outputs/RB/retained_sensitivity_other_parameters.csv", stringsAsFactors = FALSE)
  explore_rb_unique(table, c("model", "parameter"), "RB occupancy probabilities")
  table$species_label <- factor(table$species_label, levels = explore_rb_species_order)
  table$occupancy_scope <- factor(table$occupancy_scope,
    levels = c("Shared across Control/Treatment", "Control", "Treatment"))
  dodge <- ggplot2::position_dodge(width = 0.55)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = species_label, y = q50, colour = occupancy_scope,
                                               group = occupancy_scope)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q2.5, ymax = q97.5), position = dodge, width = 0.14, linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q25, ymax = q75), position = dodge, width = 0.07, linewidth = 1.05) +
    ggplot2::geom_point(position = dodge, size = 1.8) + ggplot2::facet_wrap(~model, ncol = 1) +
    ggplot2::scale_colour_manual(values = c("Shared across Control/Treatment" = "#7570B3",
      "Control" = "#222222", "Treatment" = "#2C7FB8")) + ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(title = "RB occupancy probabilities", subtitle = "Direct probability-scale psi summaries",
                  x = "Species/life stage", y = "Occupancy probability", colour = "Scope") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label),
                         occupancy_scope = as.character(occupancy_scope)), plot = plot)
}

build_explore_rb_occupancy_contrasts <- function(root = getwd()) {
  source <- explore_rb_read(root, "outputs/RB/retained_sensitivity_other_parameters.csv",
    c("param", "q2.5", "q25", "q50", "q75", "q97.5", "posterior_probability_positive",
      "model", "response", "species", "contrast"), "RB retained occupancy contrasts")
  source <- source[source$response == "occupancy treatment difference" & source$model == "m13c_zip_trt_psi", , drop = FALSE]
  if (nrow(source) != 4L || !identical(source$param, paste0("psi_diff[", 1:4, "]")))
    stop("RB occupancy-contrast index scope differs from the accepted four rows.", call. = FALSE)
  table <- data.frame(model = source$model, parameter = source$param, species = source$species,
    species_label = unname(explore_rb_species_labels[source$species]), contrast = source$contrast,
    quantity_definition = "Direct stored treatment-minus-control occupancy probability difference",
    units = "difference in probability", q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50,
    q75 = source$q75, q97.5 = source$q97.5,
    posterior_probability_positive = source$posterior_probability_positive,
    source_file = "outputs/RB/retained_sensitivity_other_parameters.csv", stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_rb_species_order)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = species_label, y = q50)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q2.5, ymax = q97.5), width = 0.16, linewidth = 0.4,
                           colour = "#2C7FB8") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q25, ymax = q75), width = 0.08, linewidth = 1.05,
                           colour = "#2C7FB8") + ggplot2::geom_point(size = 2) +
    ggplot2::coord_cartesian(ylim = c(-1, 1)) +
    ggplot2::labs(title = "RB occupancy contrasts", subtitle = "Direct Treatment minus Control differences",
                  x = "Species/life stage", y = "Difference in occupancy probability") + ggplot2::theme_bw(base_size = 11)
  list(table = transform(table, species_label = as.character(species_label)), plot = plot)
}

write_explore_rb_product <- function(stem, built, root = getwd(), width, height) {
  paths <- explore_rb_paths(root, stem); explore_rb_write_csv(built$table, paths$csv)
  ggplot2::ggsave(paths$png, built$plot, width = width, height = height, units = "in", dpi = 180, bg = "white")
  invisible(paths)
}
write_explore_rb_station_density <- function(root = getwd())
  write_explore_rb_product("station_density", build_explore_rb_station_density(root), root, 16, 10)
write_explore_rb_zero_capture <- function(root = getwd())
  write_explore_rb_product("zero_capture", build_explore_rb_zero_capture(root), root, 11, 7)
write_explore_rb_effect_sensitivity <- function(root = getwd())
  write_explore_rb_product("effect_sensitivity", build_explore_rb_effect_sensitivity(root), root, 12, 8)
write_explore_rb_group_biomass <- function(root = getwd())
  write_explore_rb_product("group_biomass", build_explore_rb_group_biomass(root), root, 12, 10)
write_explore_rb_station_biomass <- function(root = getwd())
  write_explore_rb_product("station_biomass", build_explore_rb_station_biomass(root), root, 15, 11)
write_explore_rb_biomass_contrasts <- function(root = getwd())
  write_explore_rb_product("biomass_contrasts", build_explore_rb_biomass_contrasts(root), root, 10, 7)
write_explore_rb_replacement_capacity <- function(root = getwd())
  write_explore_rb_product("replacement_capacity", build_explore_rb_replacement_capacity(root), root, 9, 8)
write_explore_rb_life_stage_weights <- function(root = getwd())
  write_explore_rb_product("life_stage_weights", build_explore_rb_life_stage_weights(root), root, 13, 9)
write_explore_rb_occupancy_probabilities <- function(root = getwd())
  write_explore_rb_product("occupancy_probabilities", build_explore_rb_occupancy_probabilities(root), root, 10, 7)
write_explore_rb_occupancy_contrasts <- function(root = getwd())
  write_explore_rb_product("occupancy_contrasts", build_explore_rb_occupancy_contrasts(root), root, 8, 5.5)
explore_rb_writers <- function() list(
  station_density = write_explore_rb_station_density,
  zero_capture = write_explore_rb_zero_capture,
  effect_sensitivity = write_explore_rb_effect_sensitivity,
  group_biomass = write_explore_rb_group_biomass,
  station_biomass = write_explore_rb_station_biomass,
  biomass_contrasts = write_explore_rb_biomass_contrasts,
  replacement_capacity = write_explore_rb_replacement_capacity,
  life_stage_weights = write_explore_rb_life_stage_weights,
  occupancy_probabilities = write_explore_rb_occupancy_probabilities,
  occupancy_contrasts = write_explore_rb_occupancy_contrasts)
write_explore_rb_selected <- function(products, root = getwd()) {
  writers <- explore_rb_writers(); products <- unique(products); unknown <- setdiff(products, names(writers))
  if (length(unknown)) stop("Unknown RB exploratory product(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  paths <- lapply(products, function(product) writers[[product]](root)); names(paths) <- products
  invisible(paths)
}
write_explore_rb_spec13 <- function(root = getwd())
  write_explore_rb_selected(c("group_biomass", "station_biomass", "biomass_contrasts", "replacement_capacity",
    "life_stage_weights", "occupancy_probabilities", "occupancy_contrasts"), root)
write_explore_rb_all <- function(root = getwd()) {
  write_explore_rb_selected(names(explore_rb_writers()), root)
}

explore_rb_args <- commandArgs(trailingOnly = TRUE)
explore_rb_load_only <- identical(Sys.getenv("RESTORATION_EXPLORE_LOAD_ONLY", unset = "0"), "1") ||
  (sys.nframe() == 0L && "--load-only" %in% explore_rb_args)
if (!explore_rb_load_only) {
  selector <- grep("^--products=", explore_rb_args, value = TRUE)
  if (length(selector) > 1L) stop("Use at most one --products= selector.", call. = FALSE)
  products <- if (length(selector)) strsplit(sub("^--products=", "", selector), ",", fixed = TRUE)[[1]] else
    names(explore_rb_writers())
  products <- trimws(products); products <- products[nzchar(products)]
  write_explore_rb_selected(products, getwd())
  cat("RB exploratory outputs PASS:", length(products), "PNG/CSV pair(s):", paste(products, collapse = ", "), "\n")
}
