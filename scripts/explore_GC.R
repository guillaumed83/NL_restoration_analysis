#!/usr/bin/env Rscript

# Lean GC exploratory presentation route (Specs 12 and 13).
# Plot mechanics are adapted from the station-density and annual habitat-effect
# blocks in provenance/original_code/Manuscript_figs_tab_corrected/figures_GC_final.R.
# Accepted compact CSV summaries are the only numerical inputs.

if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Missing required package: ggplot2", call. = FALSE)

explore_gc_species_labels <- c(AS = "AS-1+", ASYOY = "AS-0+", BT = "BT-1+", BTYOY = "BT-0+")
explore_gc_species_order <- c("AS-0+", "AS-1+", "BT-0+", "BT-1+")
explore_gc_habitat_colours <- c(`MC-Run` = "#1B1B1B", `MC-Riffle` = "#2C7FB8", `SC-Run` = "#D95F02")
explore_gc_model_colours <- c(m13c = "#1B1B1B", m13c_psl = "#7570B3", m13c_zip = "#D95F02",
                              m13c_zip_hab_psi = "#1B9E77")
explore_gc_model_labels <- c(m13c = "M13c (primary)", m13c_psl = "M13c PSL",
  m13c_zip = "M13c ZIP (conditional d)", m13c_zip_hab_psi = "M13c ZIP habitat-psi (conditional d)")

explore_gc_require <- function(x, fields, label) {
  missing <- setdiff(fields, names(x)); if (length(missing)) stop(label, " lacks fields: ", paste(missing, collapse = ", "), call. = FALSE)
}
explore_gc_unique <- function(x, keys, label) {
  if (anyDuplicated(x[keys])) stop(label, " has duplicate scientific keys: ", paste(keys, collapse = ", "), call. = FALSE)
}
explore_gc_read <- function(root, relative, fields, label) {
  path <- file.path(root, relative); if (!file.exists(path)) stop("Missing accepted GC input: ", relative, call. = FALSE)
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA"), encoding = "UTF-8")
  explore_gc_require(x, fields, label); x
}
explore_gc_write_csv <- function(x, path) {
  old <- options(digits = 17, scipen = 999); on.exit(options(old), add = TRUE)
  write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
explore_gc_paths <- function(root, stem) {
  figures <- file.path(root, "outputs", "exploratory", "GC", "figures")
  tables <- file.path(root, "outputs", "exploratory", "GC", "tables")
  dir.create(figures, recursive = TRUE, showWarnings = FALSE); dir.create(tables, recursive = TRUE, showWarnings = FALSE)
  list(png = file.path(figures, paste0(stem, ".png")), csv = file.path(tables, paste0(stem, ".csv")))
}

build_explore_gc_station_density <- function(root = getwd()) {
  source <- explore_gc_read(root, "outputs/GC/density_station_year.csv",
    c("unit_idx", "year", "station", "station_label", "species", "hab_type", "area", "ntot", "prior_driven",
      "q2.5", "q25", "q50", "q75", "q97.5", "posterior_probability_positive"), "GC station density")
  explore_gc_unique(source, c("year", "station", "species"), "GC station density")
  station_habitat <- unique(source[c("station", "station_label", "hab_type")])
  explore_gc_unique(station_habitat, "station", "GC station/habitat association")
  if (!all(source$hab_type %in% names(explore_gc_habitat_colours))) stop("Unexpected GC habitat label.", call. = FALSE)
  table <- data.frame(
    year = source$year, station = source$station, station_label = source$station_label,
    species = source$species, species_label = unname(explore_gc_species_labels[source$species]), habitat = source$hab_type,
    area_m2 = source$area, observed_total_catch = source$ntot, prior_driven = source$prior_driven,
    units = "fish/m^2", q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50, q75 = source$q75, q97.5 = source$q97.5,
    posterior_probability_positive = source$posterior_probability_positive, stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_gc_species_order)
  table$habitat <- factor(table$habitat, levels = names(explore_gc_habitat_colours))
  table$station_label <- factor(table$station_label, levels = unique(source$station_label))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = station_label, y = q50, colour = habitat)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.35, alpha = 0.55) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75), linewidth = 1.15) + ggplot2::geom_point(size = 1.5) +
    ggplot2::facet_grid(species_label ~ year, scales = "free_y") +
    ggplot2::scale_colour_manual(values = explore_gc_habitat_colours, breaks = names(explore_gc_habitat_colours)) +
    ggplot2::labs(title = "GC station density", subtitle = "Observed unbalanced station-year pattern; points: median; thin/thick: 95%/50% CrI",
                  x = "Station", y = "Density (fish/m^2)", colour = "Habitat") +
    ggplot2::theme_bw(base_size = 9) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 55, hjust = 1))
  list(table = transform(table, species_label = as.character(species_label), habitat = as.character(habitat),
                         station_label = as.character(station_label)), plot = plot)
}

build_explore_gc_zero_capture <- function(root = getwd()) {
  source <- explore_gc_read(root, "outputs/GC/zero_capture_by_stage_habitat_year.csv",
    c("year", "hab_type", "species", "n_units", "n_zero", "pct_zero"), "GC zero capture")
  explore_gc_unique(source, c("year", "hab_type", "species"), "GC zero capture")
  table <- data.frame(
    year = source$year, habitat = source$hab_type, species = source$species,
    species_label = unname(explore_gc_species_labels[source$species]), sampled_units = source$n_units,
    zero_capture_count = source$n_zero, percent_zero = source$pct_zero,
    zero_definition = "Observed total catch across retained sweeps equals zero",
    denominator_definition = "Observed sampled units in this species/habitat/year row",
    scope_note = "GC accepted observed stage/habitat/year source; no station rows fabricated",
    stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_gc_species_order)
  table$habitat <- factor(table$habitat, levels = names(explore_gc_habitat_colours))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = habitat, fill = percent_zero)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = paste0(zero_capture_count, "/", sampled_units)), size = 3.0) +
    ggplot2::facet_wrap(~species_label, ncol = 2, drop = FALSE) +
    ggplot2::scale_fill_gradient(low = "#F7FBFF", high = "#2171B5", limits = c(0, 100), na.value = "grey90") +
    ggplot2::labs(title = "GC observed zero-capture coverage",
      subtitle = "Labels are zero-capture units / sampled units at the accepted habitat-year grain",
      x = "Year", y = NULL, fill = "% zero") + ggplot2::theme_bw(base_size = 11)
  list(table = transform(table, species_label = as.character(species_label), habitat = as.character(habitat)), plot = plot)
}

build_explore_gc_effect_sensitivity <- function(root = getwd()) {
  source <- explore_gc_read(root, "outputs/GC/retained_sensitivity_habitat_effects.csv",
    c("q2.5", "q25", "q50", "q75", "q97.5", "posterior_probability_positive", "habitat_contrast",
      "species", "model", "year", "effect_scope"), "GC retained sensitivity effects")
  source <- source[source$effect_scope == "year_specific", , drop = FALSE]
  explore_gc_unique(source, c("model", "year", "species", "habitat_contrast"), "GC annual sensitivity effects")
  if (nrow(source) != 160L || any(source$year == 2006) ||
      !identical(sort(unique(source$year)), c(2004L, 2005L, 2007L, 2009L, 2016L)))
    stop("GC sensitivity scope is not the required 40 annual keys per retained accepted model.", call. = FALSE)
  conditional <- grepl("zip", source$model, ignore.case = TRUE)
  table <- data.frame(
    model = source$model, model_display = unname(explore_gc_model_labels[source$model]), primary_reference = "M13c",
    conditional_on_occupancy = conditional,
    estimand_note = ifelse(conditional, "Conditional density log-effect given occupancy", "Unconditional density log-effect"),
    species = source$species, species_label = unname(explore_gc_species_labels[source$species]), year = source$year,
    contrast = source$habitat_contrast, effect_scope = source$effect_scope, scale = "log density effect",
    q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50, q75 = source$q75, q97.5 = source$q97.5,
    posterior_probability_positive = source$posterior_probability_positive, stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_gc_species_order)
  table$model <- factor(table$model, levels = names(explore_gc_model_colours))
  table$contrast <- factor(table$contrast, levels = c("MC-Riffle vs MC-Run", "SC-Run vs MC-Run"))
  dodge <- ggplot2::position_dodge(width = 0.64)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, colour = model, group = model)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q2.5, ymax = q97.5), width = 0.15, linewidth = 0.35, position = dodge) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q25, ymax = q75), width = 0.07, linewidth = 1.0, position = dodge) +
    ggplot2::geom_point(position = dodge, size = 1.6) +
    ggplot2::facet_grid(species_label ~ contrast, scales = "free_y") +
    ggplot2::scale_colour_manual(values = explore_gc_model_colours, breaks = names(explore_gc_model_colours), labels = explore_gc_model_labels) +
    ggplot2::labs(title = "GC annual habitat-effect sensitivity",
      subtitle = "Contrasts are relative to MC-Run; ZIP density effects are conditional on occupancy",
      x = "Year", y = "Effect (log-density scale)", colour = "Retained model") +
    ggplot2::theme_bw(base_size = 9) + ggplot2::theme(legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label), model = as.character(model),
                         contrast = as.character(contrast)), plot = plot)
}

build_explore_gc_group_biomass <- function(root = getwd()) {
  source <- explore_gc_read(root, "outputs/GC/biomass_habitat_year.csv",
    c("year", "hab_type", "species", "q2.5", "q25", "q50", "q75", "q97.5", "units"),
    "GC habitat biomass")
  explore_gc_unique(source, c("year", "hab_type", "species"), "GC habitat biomass")
  if (!all(source$hab_type %in% names(explore_gc_habitat_colours))) stop("Unexpected GC biomass habitat.", call. = FALSE)
  table <- data.frame(year = source$year, habitat = source$hab_type, species = source$species,
    species_label = unname(explore_gc_species_labels[source$species]), model = "m13c",
    grain = "habitat_year_species", quantity_class = "species_component",
    quantity_definition = "Draw-wise station biomass density averaged within year/species/habitat",
    source_units = source$units, display_units = "g/m^2", conversion_divisor = 100,
    source_q2.5 = source$q2.5, source_q25 = source$q25, source_q50 = source$q50,
    source_q75 = source$q75, source_q97.5 = source$q97.5,
    q2.5 = source$q2.5 / 100, q25 = source$q25 / 100, q50 = source$q50 / 100,
    q75 = source$q75 / 100, q97.5 = source$q97.5 / 100,
    total_availability = "No accepted GC all-salmonid total in this product scope",
    source_file = "outputs/GC/biomass_habitat_year.csv", stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_gc_species_order)
  table$habitat <- factor(table$habitat, levels = names(explore_gc_habitat_colours))
  dodge <- ggplot2::position_dodge(width = 0.62)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, colour = habitat, group = habitat)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5), position = dodge, linewidth = 0.35, alpha = 0.6) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75), position = dodge, linewidth = 1.05) +
    ggplot2::geom_point(position = dodge, size = 1.7) +
    ggplot2::facet_wrap(~species_label, scales = "free_y", ncol = 2) +
    ggplot2::scale_colour_manual(values = explore_gc_habitat_colours) +
    ggplot2::labs(title = "GC habitat-group biomass density",
      subtitle = "Available habitat/year/species grain; thin/thick intervals: 95%/50% CrI",
      x = "Year", y = "Biomass density (g/m^2)", colour = "Habitat") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label), habitat = as.character(habitat)), plot = plot)
}

build_explore_gc_biomass_contrasts <- function(root = getwd()) {
  source <- explore_gc_read(root, "outputs/GC/biomass_habitat_contrasts.csv",
    c("year", "species", "habitat_contrast", "q2.5", "q25", "q50", "q75", "q97.5",
      "posterior_probability_positive", "percentage_median", "denominator_median", "small_denominator_warning"),
    "GC biomass contrasts")
  explore_gc_unique(source, c("year", "species", "habitat_contrast"), "GC biomass contrasts")
  expected_contrasts <- c("MC-Riffle vs MC-Run", "SC-Run vs MC-Run")
  if (!all(source$habitat_contrast %in% expected_contrasts)) stop("GC biomass contrast direction differs.", call. = FALSE)
  table <- data.frame(year = source$year, species = source$species,
    species_label = unname(explore_gc_species_labels[source$species]), contrast = source$habitat_contrast,
    reference_habitat = "MC-Run", model = "m13c",
    quantity_definition = "Direct stored response-scale habitat minus MC-Run biomass-density difference",
    source_units = "g/100m^2", display_units = "g/m^2", conversion_divisor = 100,
    source_q2.5 = source$q2.5, source_q25 = source$q25, source_q50 = source$q50,
    source_q75 = source$q75, source_q97.5 = source$q97.5,
    q2.5 = source$q2.5 / 100, q25 = source$q25 / 100, q50 = source$q50 / 100,
    q75 = source$q75 / 100, q97.5 = source$q97.5 / 100,
    posterior_probability_positive = source$posterior_probability_positive,
    stored_percentage_median = source$percentage_median,
    source_denominator_median_g_per_100m2 = source$denominator_median,
    small_denominator_warning = source$small_denominator_warning,
    source_file = "outputs/GC/biomass_habitat_contrasts.csv", stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_gc_species_order)
  table$contrast <- factor(table$contrast, levels = expected_contrasts)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = factor(year), y = q50, group = 1)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.35, colour = "#2C7FB8") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = q25, ymax = q75), linewidth = 1.05, colour = "#2C7FB8") +
    ggplot2::geom_point(size = 1.6) + ggplot2::facet_grid(species_label ~ contrast, scales = "free_y") +
    ggplot2::labs(title = "GC biomass-density contrasts", subtitle = "Direct habitat-minus-MC-Run distributions",
                  x = "Year", y = "Difference in biomass density (g/m^2)") + ggplot2::theme_bw(base_size = 9)
  list(table = transform(table, species_label = as.character(species_label), contrast = as.character(contrast)), plot = plot)
}

build_explore_gc_life_stage_weights <- function(root = getwd()) {
  source <- explore_gc_read(root, "outputs/GC/life_stage_weights_corrected.csv",
    c("species", "year", "station", "unit_idx", "w_bar", "w_sd", "n_fish", "year_species_mean",
      "species_mean", "weight_source"), "GC corrected life-stage weights")
  explore_gc_unique(source, c("year", "station", "species"), "GC corrected life-stage weights")
  fallback <- source$weight_source == "year-stage first-three-pass fallback"
  table <- data.frame(year = source$year, station = source$station, species = source$species,
    species_label = unname(explore_gc_species_labels[source$species]), unit_idx = source$unit_idx,
    representative_weight_g = source$w_bar, weight_sd_g = source$w_sd, fish_count = source$n_fish,
    year_species_mean_g = source$year_species_mean, species_mean_g = source$species_mean,
    weight_source = source$weight_source,
    weight_status = ifelse(fallback, "year_stage_fallback_no_station_fish", "station_year_stage_observed"),
    fallback_used = fallback, units = "g", uncertainty_plotted = FALSE,
    source_file = "outputs/GC/life_stage_weights_corrected.csv", stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_gc_species_order)
  table$station <- factor(table$station, levels = sort(unique(table$station)))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = station, y = representative_weight_g,
                                               shape = weight_status, colour = species_label)) +
    ggplot2::geom_point(size = 1.7) + ggplot2::facet_grid(species_label ~ year, scales = "free_y") +
    ggplot2::scale_colour_manual(values = c("AS-0+" = "#1B9E77", "AS-1+" = "#1F78B4",
                                             "BT-0+" = "#E6AB02", "BT-1+" = "#D95F02"), guide = "none") +
    ggplot2::scale_shape_manual(values = c(station_year_stage_observed = 16, year_stage_fallback_no_station_fish = 4)) +
    ggplot2::labs(title = "GC corrected life-stage weights",
      subtitle = "First-three-sweep station means and identified year-stage fallbacks; no uncertainty interval inferred",
      x = "Station", y = "Representative weight (g)", shape = "Weight status") +
    ggplot2::theme_bw(base_size = 8.2) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 55, hjust = 1),
                                                        legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label),
                         station = as.character(station)), plot = plot)
}

build_explore_gc_occupancy_probabilities <- function(root = getwd()) {
  source <- explore_gc_read(root, "outputs/GC/retained_sensitivity_other_parameters.csv",
    c("node", "q2.5", "q25", "q50", "q75", "q97.5", "posterior_probability_positive", "model"),
    "GC retained occupancy parameters")
  source <- source[grepl("^psi\\[", source$node) & !grepl("^psi_diff", source$node) &
    source$model %in% c("m13c_zip", "m13c_zip_hab_psi"), , drop = FALSE]
  if (nrow(source) != 16L) stop("GC occupancy-probability scope must contain 16 direct psi rows.", call. = FALSE)
  index_text <- sub("^psi\\[([^]]+)\\]$", "\\1", source$node)
  indices <- strsplit(index_text, ",", fixed = TRUE)
  species_index <- as.integer(vapply(indices, `[`, character(1), 1L))
  habitat_index <- vapply(indices, function(z) if (length(z) == 2L) as.integer(z[2]) else NA_integer_, integer(1))
  species <- c("AS", "ASYOY", "BT", "BTYOY")[species_index]
  scope <- ifelse(is.na(habitat_index), "Shared across habitats",
                  c("MC-Run", "MC-Riffle", "SC-Run")[habitat_index])
  table <- data.frame(model = source$model, parameter = source$node, species = species,
    species_label = unname(explore_gc_species_labels[species]), occupancy_scope = scope,
    index_mapping = "psi[species,habitat]; one-index psi is species-only shared occupancy",
    units = "probability", q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50,
    q75 = source$q75, q97.5 = source$q97.5,
    posterior_probability_positive = source$posterior_probability_positive,
    source_file = "outputs/GC/retained_sensitivity_other_parameters.csv", stringsAsFactors = FALSE)
  explore_gc_unique(table, c("model", "parameter"), "GC occupancy probabilities")
  table$species_label <- factor(table$species_label, levels = explore_gc_species_order)
  table$occupancy_scope <- factor(table$occupancy_scope,
    levels = c("Shared across habitats", "MC-Run", "MC-Riffle", "SC-Run"))
  colours <- c("Shared across habitats" = "#7570B3", explore_gc_habitat_colours)
  dodge <- ggplot2::position_dodge(width = 0.66)
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = species_label, y = q50, colour = occupancy_scope,
                                               group = occupancy_scope)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q2.5, ymax = q97.5), position = dodge, width = 0.14, linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q25, ymax = q75), position = dodge, width = 0.07, linewidth = 1.0) +
    ggplot2::geom_point(position = dodge, size = 1.7) + ggplot2::facet_wrap(~model, ncol = 1) +
    ggplot2::scale_colour_manual(values = colours) + ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(title = "GC occupancy probabilities", subtitle = "Direct probability-scale psi summaries",
                  x = "Species/life stage", y = "Occupancy probability", colour = "Scope") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label),
                         occupancy_scope = as.character(occupancy_scope)), plot = plot)
}

build_explore_gc_occupancy_contrasts <- function(root = getwd()) {
  source <- explore_gc_read(root, "outputs/GC/retained_sensitivity_other_parameters.csv",
    c("node", "q2.5", "q25", "q50", "q75", "q97.5", "posterior_probability_positive", "model"),
    "GC retained occupancy contrasts")
  source <- source[grepl("^psi_diff\\[", source$node) & source$model == "m13c_zip_hab_psi", , drop = FALSE]
  if (nrow(source) != 8L) stop("GC occupancy-contrast scope must contain eight direct psi_diff rows.", call. = FALSE)
  index_text <- sub("^psi_diff\\[([^]]+)\\]$", "\\1", source$node)
  indices <- strsplit(index_text, ",", fixed = TRUE)
  habitat_index <- as.integer(vapply(indices, `[`, character(1), 1L))
  species_index <- as.integer(vapply(indices, `[`, character(1), 2L))
  if (!all(habitat_index %in% c(2L, 3L)) || !all(species_index %in% 1:4))
    stop("GC psi_diff[habitat,species] indices differ from the retained model definition.", call. = FALSE)
  species <- c("AS", "ASYOY", "BT", "BTYOY")[species_index]
  habitat <- c("MC-Run", "MC-Riffle", "SC-Run")[habitat_index]
  table <- data.frame(model = source$model, parameter = source$node, species = species,
    species_label = unname(explore_gc_species_labels[species]), habitat = habitat,
    contrast = paste0(habitat, " - MC-Run"), reference_habitat = "MC-Run",
    index_mapping = "psi_diff[habitat,species] = psi[species,habitat] - psi[species,MC-Run]",
    quantity_definition = "Direct stored habitat-minus-reference occupancy probability difference",
    units = "difference in probability", q2.5 = source$q2.5, q25 = source$q25, q50 = source$q50,
    q75 = source$q75, q97.5 = source$q97.5,
    posterior_probability_positive = source$posterior_probability_positive,
    source_file = "outputs/GC/retained_sensitivity_other_parameters.csv", stringsAsFactors = FALSE)
  table$species_label <- factor(table$species_label, levels = explore_gc_species_order)
  table$contrast <- factor(table$contrast, levels = c("MC-Riffle - MC-Run", "SC-Run - MC-Run"))
  plot <- ggplot2::ggplot(table, ggplot2::aes(x = species_label, y = q50, colour = contrast, group = contrast)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q2.5, ymax = q97.5),
                           position = ggplot2::position_dodge(width = 0.48), width = 0.14, linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q25, ymax = q75),
                           position = ggplot2::position_dodge(width = 0.48), width = 0.07, linewidth = 1.0) +
    ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.48), size = 1.8) +
    ggplot2::scale_colour_manual(values = c("MC-Riffle - MC-Run" = "#2C7FB8", "SC-Run - MC-Run" = "#D95F02")) +
    ggplot2::coord_cartesian(ylim = c(-1, 1)) +
    ggplot2::labs(title = "GC occupancy contrasts", subtitle = "Direct habitat minus MC-Run differences",
                  x = "Species/life stage", y = "Difference in occupancy probability", colour = "Contrast") +
    ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
  list(table = transform(table, species_label = as.character(species_label), contrast = as.character(contrast)), plot = plot)
}

write_explore_gc_product <- function(stem, built, root = getwd(), width, height) {
  paths <- explore_gc_paths(root, stem); explore_gc_write_csv(built$table, paths$csv)
  ggplot2::ggsave(paths$png, built$plot, width = width, height = height, units = "in", dpi = 180, bg = "white")
  invisible(paths)
}
write_explore_gc_station_density <- function(root = getwd())
  write_explore_gc_product("station_density", build_explore_gc_station_density(root), root, 16, 10)
write_explore_gc_zero_capture <- function(root = getwd())
  write_explore_gc_product("zero_capture", build_explore_gc_zero_capture(root), root, 11, 7)
write_explore_gc_effect_sensitivity <- function(root = getwd())
  write_explore_gc_product("effect_sensitivity", build_explore_gc_effect_sensitivity(root), root, 14, 9)
write_explore_gc_group_biomass <- function(root = getwd())
  write_explore_gc_product("group_biomass", build_explore_gc_group_biomass(root), root, 12, 8)
write_explore_gc_biomass_contrasts <- function(root = getwd())
  write_explore_gc_product("biomass_contrasts", build_explore_gc_biomass_contrasts(root), root, 12, 9)
write_explore_gc_life_stage_weights <- function(root = getwd())
  write_explore_gc_product("life_stage_weights", build_explore_gc_life_stage_weights(root), root, 15, 10)
write_explore_gc_occupancy_probabilities <- function(root = getwd())
  write_explore_gc_product("occupancy_probabilities", build_explore_gc_occupancy_probabilities(root), root, 10, 8)
write_explore_gc_occupancy_contrasts <- function(root = getwd())
  write_explore_gc_product("occupancy_contrasts", build_explore_gc_occupancy_contrasts(root), root, 9, 6)
explore_gc_writers <- function() list(
  station_density = write_explore_gc_station_density,
  zero_capture = write_explore_gc_zero_capture,
  effect_sensitivity = write_explore_gc_effect_sensitivity,
  group_biomass = write_explore_gc_group_biomass,
  biomass_contrasts = write_explore_gc_biomass_contrasts,
  life_stage_weights = write_explore_gc_life_stage_weights,
  occupancy_probabilities = write_explore_gc_occupancy_probabilities,
  occupancy_contrasts = write_explore_gc_occupancy_contrasts)
write_explore_gc_selected <- function(products, root = getwd()) {
  writers <- explore_gc_writers(); products <- unique(products); unknown <- setdiff(products, names(writers))
  if (length(unknown)) stop("Unknown GC exploratory product(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  paths <- lapply(products, function(product) writers[[product]](root)); names(paths) <- products
  invisible(paths)
}
write_explore_gc_spec13 <- function(root = getwd())
  write_explore_gc_selected(c("group_biomass", "biomass_contrasts", "life_stage_weights",
    "occupancy_probabilities", "occupancy_contrasts"), root)
write_explore_gc_all <- function(root = getwd()) {
  write_explore_gc_selected(names(explore_gc_writers()), root)
}

explore_gc_args <- commandArgs(trailingOnly = TRUE)
explore_gc_load_only <- identical(Sys.getenv("RESTORATION_EXPLORE_LOAD_ONLY", unset = "0"), "1") ||
  (sys.nframe() == 0L && "--load-only" %in% explore_gc_args)
if (!explore_gc_load_only) {
  selector <- grep("^--products=", explore_gc_args, value = TRUE)
  if (length(selector) > 1L) stop("Use at most one --products= selector.", call. = FALSE)
  products <- if (length(selector)) strsplit(sub("^--products=", "", selector), ",", fixed = TRUE)[[1]] else
    names(explore_gc_writers())
  products <- trimws(products); products <- products[nzchar(products)]
  write_explore_gc_selected(products, getwd())
  cat("GC exploratory outputs PASS:", length(products), "PNG/CSV pair(s):", paste(products, collapse = ", "), "\n")
}
