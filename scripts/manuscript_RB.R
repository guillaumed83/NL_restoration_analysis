# Restoration Spec 07: lean Rose Blanche manuscript-output pilot
#
# Run all resolved RB manuscript products from the project root with either:
#   source("scripts/manuscript_RB.R")
#   Rscript --vanilla scripts/manuscript_RB.R
#
# Targeted editing/regeneration in an already loaded R session:
#   1. Edit the labelled product block below.
#   2. Run that block's write_*() call, for example write_figure_4().
# A non-interactive load-only example is documented in README.md. This script
# reads accepted CSV summaries only; it never loads fits or recomputes science.

# ---- Paths and display constants ---------------------------------------------

PROJECT_ROOT <- normalizePath(".", winslash = "/", mustWork = TRUE)
RB_INPUT_DIR <- file.path(PROJECT_ROOT, "outputs", "RB")
RB_MAIN_FIG_DIR <- file.path(PROJECT_ROOT, "outputs", "manuscript", "RB", "main", "figures")
RB_MAIN_TAB_DIR <- file.path(PROJECT_ROOT, "outputs", "manuscript", "RB", "main", "tables")
RB_SUPP_FIG_DIR <- file.path(PROJECT_ROOT, "outputs", "manuscript", "RB", "supplementary", "figures")
RB_SUPP_TAB_DIR <- file.path(PROJECT_ROOT, "outputs", "manuscript", "RB", "supplementary", "tables")

FIGURE_DPI <- 300
COLOUR_CONTROL <- "#0072B2"
COLOUR_TREATMENT <- "#D55E00"
SPECIES_FILL <- c("AS-0+" = "#56B4E9", "AS-1+" = "#0072B2",
                  "BT-0+" = "#E69F00", "BT-1+" = "#D55E00")
SPECIES_ORDER <- c("ASYOY", "AS", "BTYOY", "BT")
TABLE_SPECIES_ORDER <- c("AS", "ASYOY", "BT", "BTYOY")
SPECIES_LABELS <- c("ASYOY" = "AS-0+", "AS" = "AS-1+",
                    "BTYOY" = "BT-0+", "BT" = "BT-1+")
SURVEY_YEARS <- c(2000L, 2001L, 2002L, 2015L)
EARLY_YEARS <- SURVEY_YEARS[1:3]
LATE_YEAR <- SURVEY_YEARS[4]
BIOMASS_DIVISOR_G100M2_TO_GM2 <- 100
REPLACEMENT_THRESHOLD_G_100M2 <- 239.4
REPLACEMENT_THRESHOLD_G_M2 <- 2.394
DESTROYED_HABITAT_UNITS_100M2 <- 570
DESTROYED_TOTAL_BIOMASS_G <- 23940
COMPENSATORY_HABITAT_UNITS_100M2 <- 100

for (path in c(RB_MAIN_FIG_DIR, RB_MAIN_TAB_DIR, RB_SUPP_FIG_DIR, RB_SUPP_TAB_DIR)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

required_packages <- c("ggplot2", "patchwork", "ggrepel", "cowplot")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing required package(s): ", paste(missing_packages, collapse = ", "))
}

# ---- Shared accepted inputs and small helpers --------------------------------

read_rb_csv <- function(filename) {
  path <- file.path(RB_INPUT_DIR, filename)
  if (!file.exists(path)) stop("Missing accepted RB input: ", path)
  utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

rb_density <- read_rb_csv("density_treatment_year.csv")
rb_biomass <- read_rb_csv("biomass_treatment_year.csv")
rb_effects <- read_rb_csv("treatment_effects_year.csv")
rb_total_group <- read_rb_csv("total_biomass_treatment_year.csv")
rb_biomass_station <- read_rb_csv("biomass_station_year.csv")
rb_total_station <- read_rb_csv("total_biomass_station_year.csv")
rb_replacement <- read_rb_csv("replacement_capacity.csv")

stopifnot(
  identical(sort(unique(rb_density$year)), SURVEY_YEARS),
  identical(sort(unique(rb_biomass$year)), SURVEY_YEARS),
  identical(sort(unique(rb_effects$year)), SURVEY_YEARS),
  all(rb_density$model == "m13c"),
  all(rb_biomass$model == "m13c"),
  all(rb_effects$model == "m13c"),
  all(rb_effects$contrast == "Treatment - Control"),
  all(rb_density$units == "fish/m2"),
  all(rb_biomass$units == "g/100m2"),
  all(rb_total_group$units == "g/100m2"),
  all(rb_replacement$replacement_threshold_g_100m2 == REPLACEMENT_THRESHOLD_G_100M2)
)

add_display_fields <- function(data) {
  if ("species" %in% names(data)) {
    data$species_label <- unname(SPECIES_LABELS[data$species])
    data$species_label <- factor(data$species_label, levels = unname(SPECIES_LABELS[SPECIES_ORDER]))
  }
  if ("group_label" %in% names(data)) {
    observed_groups <- unique(as.character(data$group_label))
    group_levels <- if (all(observed_groups %in% c("Control", "Treatment"))) {
      c("Control", "Treatment")
    } else {
      observed_groups
    }
    data$group_label <- factor(data$group_label, levels = group_levels)
  }
  data
}

convert_biomass_for_manuscript <- function(data) {
  fields <- intersect(c("q2.5", "q25", "q50", "q75", "q97.5"), names(data))
  data[fields] <- lapply(data[fields], function(x) x / BIOMASS_DIVISOR_G100M2_TO_GM2)
  data$units <- "g/m2"
  data
}

ci_layers <- function(dodge_width = 0.38) {
  list(
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = q2.5, ymax = q97.5),
      linewidth = 0.45, position = ggplot2::position_dodge(width = dodge_width)
    ),
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = q25, ymax = q75),
      linewidth = 1.5, position = ggplot2::position_dodge(width = dodge_width)
    ),
    ggplot2::geom_point(size = 2.2, position = ggplot2::position_dodge(width = dodge_width))
  )
}

theme_manuscript <- function(base_size = 10) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
      legend.title = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = "grey50")
    )
}

expanded_limits <- function(lo, hi, include = NULL) {
  values <- c(lo, hi, include)
  values <- values[is.finite(values)]
  span <- diff(range(values))
  if (!is.finite(span) || span == 0) span <- max(abs(values), 1)
  c(min(values) - 0.08 * span, max(values) + 0.16 * span)
}

save_figure_png <- function(plot, stem, width, height) {
  png_path <- paste0(stem, ".png")
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height,
                  units = "in", dpi = FIGURE_DPI, bg = "white")
  invisible(png_path)
}

make_gap_plot <- function(data, y_label, limits, probability_labels = FALSE,
                          threshold = NULL, effect_zero = FALSE,
                          show_legend = TRUE, panel_title = NULL,
                          large_text = FALSE, probability_size = 2.6,
                          axis_title_size = 18) {
  data$year_factor <- factor(data$year, levels = SURVEY_YEARS)
  early <- data[data$year %in% EARLY_YEARS, , drop = FALSE]
  late <- data[data$year == LATE_YEAR, , drop = FALSE]
  early$year_factor <- factor(early$year, levels = EARLY_YEARS)
  late$year_factor <- factor(late$year, levels = LATE_YEAR)

  build_panel <- function(part, x_label, y_text, legend, title_text = NULL) {
    p <- ggplot2::ggplot(
      part,
      ggplot2::aes(x = year_factor, y = q50, colour = group_label, group = group_label)
    ) +
      ci_layers() +
      ggplot2::scale_colour_manual(values = c("Control" = COLOUR_CONTROL,
                                               "Treatment" = COLOUR_TREATMENT,
                                               "Treatment - Control" = COLOUR_TREATMENT), drop = FALSE) +
      ggplot2::coord_cartesian(ylim = limits, clip = "off") +
      ggplot2::labs(x = x_label, y = y_text, title = title_text) +
      theme_manuscript() +
      ggplot2::theme(legend.position = if (legend) c(0.02, 0.98) else "none",
                     legend.justification = c(0, 1))
    if (large_text) {
      p <- p + ggplot2::theme(
        axis.text = ggplot2::element_text(size = 16),
        axis.title = ggplot2::element_text(size = axis_title_size),
        plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0),
        legend.text = ggplot2::element_text(size = 15)
      )
    }
    if (!is.null(threshold)) {
      p <- p + ggplot2::geom_hline(yintercept = threshold, colour = "#B2182B", linewidth = 0.55)
    }
    if (effect_zero) {
      p <- p + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey25")
    }
    if (probability_labels) {
      label_field <- if ("p_above" %in% names(part)) "p_above" else "posterior_probability_positive"
      part$probability_display <- formatC(part[[label_field]], digits = 2, format = "f")
      p <- p + ggplot2::geom_text(
        data = part,
        ggplot2::aes(y = q97.5, label = probability_display),
        position = ggplot2::position_dodge(width = 0.38), vjust = -0.45,
        size = probability_size, colour = "black", show.legend = FALSE
      )
    }
    p
  }

  patchwork::wrap_plots(
    build_panel(early, "Year", y_label, show_legend, panel_title),
    build_panel(late, "Year", NULL, FALSE, NULL) +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank()),
    widths = c(4, 1)
  )
}

make_species_grid <- function(data, y_label, probability_labels = FALSE,
                              effect_zero = FALSE, show_legend = TRUE,
                              large_text = FALSE, probability_size = 2.6,
                              axis_title_size = 18) {
  data <- add_display_fields(data)
  plots <- lapply(seq_along(SPECIES_ORDER), function(index) {
    species_code <- SPECIES_ORDER[index]
    part <- data[data$species == species_code, , drop = FALSE]
    limits <- expanded_limits(part$q2.5, part$q97.5, if (effect_zero) 0 else NULL)
    plot <- make_gap_plot(
      part, y_label = NULL, limits = limits,
      probability_labels = probability_labels, effect_zero = effect_zero,
      show_legend = show_legend && index == 1,
      panel_title = unname(SPECIES_LABELS[species_code]),
      large_text = large_text, probability_size = probability_size,
      axis_title_size = axis_title_size
    )
    plot & ggplot2::theme(axis.title = ggplot2::element_blank())
  })

  # Retain the authoritative manuscript-figure structure: the shared y title
  # occupies its own column and the shared x title occupies its own row.
  # Component panels therefore never duplicate or lose their axis titles.
  panel_grid <- cowplot::plot_grid(
    plotlist = plots, ncol = 2, align = "hv", axis = "tblr"
  )
  y_title_grob <- cowplot::ggdraw() +
    cowplot::draw_label(
      y_label, x = 0.5, y = 0.5, angle = 90,
      fontface = "bold", size = axis_title_size
    )
  body <- cowplot::plot_grid(
    y_title_grob, panel_grid, nrow = 1, rel_widths = c(0.065, 1)
  )
  x_title_grob <- cowplot::ggdraw() +
    cowplot::draw_label(
      "Year", x = 0.5, y = 0.5, fontface = "bold",
      size = if (large_text) 18 else 14
    )
  combined <- cowplot::plot_grid(
    body, x_title_grob, ncol = 1, rel_heights = c(1, 0.06)
  )
  attr(combined, "spec08_component_plots") <- plots
  combined
}

# ---- Main Figure 2: total replacement and station biomass --------------------
# Pure plotting logic adapted from the retained figures_RB_final.R generator.
# Scientific totals, uncertainty and P(total > threshold) are read directly from
# accepted draw-wise summaries; stacked species medians are composition segments.

make_figure_2 <- function() {
  total_group <- convert_biomass_for_manuscript(rb_total_group)
  total_group$group_label <- factor(total_group$group_label,
                                    levels = c("Control", "Treatment"))
  total_limits <- expanded_limits(total_group$q2.5, total_group$q97.5,
                                  REPLACEMENT_THRESHOLD_G_M2)
  panel_a <- make_gap_plot(
    total_group, y_label = expression(Total~biomass~density~(g/m^2)), limits = total_limits,
    probability_labels = TRUE, threshold = REPLACEMENT_THRESHOLD_G_M2,
    panel_title = NULL, large_text = TRUE, probability_size = 5.2
  )

  station_stage <- convert_biomass_for_manuscript(rb_biomass_station)
  station_stage <- add_display_fields(station_stage)
  station_stage$station <- factor(station_stage$station, levels = 1:10)
  total_station <- convert_biomass_for_manuscript(rb_total_station)
  total_station$group_label <- factor(total_station$group_label,
                                      levels = c("Control", "Treatment"))
  total_station$station <- factor(total_station$station, levels = 1:10)
  total_station$probability_display <- formatC(total_station$p_above, digits = 2, format = "f")

  panel_b <- ggplot2::ggplot(
    station_stage,
    ggplot2::aes(x = station, y = q50, fill = species_label)
  ) +
    ggplot2::geom_col(width = 0.72, colour = "grey25", linewidth = 0.15) +
    ggplot2::geom_errorbar(
      data = total_station,
      ggplot2::aes(x = station, ymin = q2.5, ymax = q97.5),
      inherit.aes = FALSE, width = 0.2, linewidth = 0.4
    ) +
    ggrepel::geom_text_repel(
      data = total_station,
      ggplot2::aes(x = station, y = q97.5, label = probability_display),
      inherit.aes = FALSE, angle = 0, direction = "y", nudge_y = 0.12,
      box.padding = 0.18, point.padding = 0.08, segment.colour = NA,
      max.overlaps = Inf, seed = 1602, size = 4.6
    ) +
    ggplot2::geom_hline(yintercept = REPLACEMENT_THRESHOLD_G_M2,
                        linetype = "dashed", linewidth = 0.55) +
    ggplot2::facet_grid(rows = ggplot2::vars(group_label), cols = ggplot2::vars(year)) +
    ggplot2::scale_fill_manual(values = SPECIES_FILL, drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.18))) +
    ggplot2::labs(
      x = "Station", y = expression(Total~biomass~density~(g/m^2)),
      fill = "Species life-stage"
    ) +
    theme_manuscript(9) +
    ggplot2::theme(
      legend.position = "bottom",
      axis.text = ggplot2::element_text(size = 16),
      axis.title = ggplot2::element_text(size = 18),
      strip.text = ggplot2::element_text(size = 16),
      legend.text = ggplot2::element_text(size = 15)
    )

  panel_a / panel_b + patchwork::plot_layout(heights = c(1, 1.7))
}

write_figure_2 <- function() {
  save_figure_png(
    make_figure_2(),
    file.path(RB_MAIN_FIG_DIR, "Figure_2_RB_total_replacement_biomass"),
    width = 12, height = 12
  )
}

# ---- Main Figure 3: density and biomass by treatment -------------------------

make_figure_3 <- function() {
  density_grid <- make_species_grid(
    rb_density, expression(Density~(fish/m^2)), large_text = TRUE
  )
  biomass_grid <- make_species_grid(
    convert_biomass_for_manuscript(rb_biomass), expression(Biomass~density~(g/m^2)),
    large_text = TRUE
  )
  density_grid / biomass_grid + patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

write_figure_3 <- function() {
  save_figure_png(
    make_figure_3(),
    file.path(RB_MAIN_FIG_DIR, "Figure_3_RB_density_biomass_by_treatment"),
    width = 13, height = 16
  )
}

# ---- Main Figure 4: Treatment minus Control effects --------------------------

make_figure_4 <- function() {
  effects <- rb_effects
  effects$group_label <- factor("Treatment - Control", levels = "Treatment - Control")
  grid <- make_species_grid(
    effects, "Treatment effect (log-density scale)",
    probability_labels = TRUE, effect_zero = TRUE, show_legend = FALSE,
    large_text = TRUE, probability_size = 5.2, axis_title_size = 12
  )
  grid
}

write_figure_4 <- function() {
  save_figure_png(
    make_figure_4(),
    file.path(RB_MAIN_FIG_DIR, "Figure_4_RB_treatment_effects"),
    width = 12, height = 8
  )
}

# ---- Main Table 4: total salmonid biomass ------------------------------------
# The destroyed-habitat row is a retained manuscript/Scruton et al. (2005)
# constant. Compensation rows use accepted treatment-group median biomass
# density multiplied by the stated 100 habitat units; no marginal stages are
# summed. The corrected 2001 accepted value intentionally differs from v17.

make_table_4_numeric <- function() {
  treatment <- rb_replacement[rb_replacement$group_label == "Treatment", , drop = FALSE]
  treatment <- treatment[order(treatment$year), , drop = FALSE]
  data.frame(
    habitat = c("Destroyed", paste("Compensatory", treatment$year)),
    year = c(NA_integer_, treatment$year),
    quantity_100m2_units = c(DESTROYED_HABITAT_UNITS_100M2,
                             rep(COMPENSATORY_HABITAT_UNITS_100M2, nrow(treatment))),
    total_salmonid_biomass_g = c(DESTROYED_TOTAL_BIOMASS_G,
                                 treatment$q50 * COMPENSATORY_HABITAT_UNITS_100M2),
    numerical_source = c("manuscript/Scruton et al. (2005) retained constant",
                         rep("outputs/RB/replacement_capacity.csv:q50", nrow(treatment))),
    stringsAsFactors = FALSE
  )
}

write_table_4 <- function() {
  numeric <- make_table_4_numeric()
  csv_path <- file.path(RB_MAIN_TAB_DIR, "Table_4_RB_total_salmonid_biomass.csv")
  utils::write.csv(numeric, csv_path, row.names = FALSE, na = "")
  invisible(csv_path)
}

# ---- Supplementary Table D1: RB density --------------------------------------

write_table_d1 <- function() {
  numeric <- add_display_fields(rb_density)
  numeric$species_label <- as.character(numeric$species_label)
  numeric <- numeric[c("year", "species", "species_label", "treat", "group_label",
                       "model", "units", "q2.5", "q25", "q50", "q75", "q97.5",
                       "posterior_probability_positive")]
  csv_path <- file.path(RB_SUPP_TAB_DIR, "Table_D1_RB_density.csv")
  utils::write.csv(numeric, csv_path, row.names = FALSE)
  invisible(csv_path)
}

# ---- Supplementary Table D2: RB biomass -------------------------------------

write_table_d2 <- function() {
  numeric <- convert_biomass_for_manuscript(rb_biomass)
  numeric <- add_display_fields(numeric)
  numeric$species_label <- as.character(numeric$species_label)
  numeric <- numeric[c("year", "species", "species_label", "treat", "group_label",
                       "model", "units", "q2.5", "q25", "q50", "q75", "q97.5",
                       "posterior_probability_positive")]
  csv_path <- file.path(RB_SUPP_TAB_DIR, "Table_D2_RB_biomass.csv")
  utils::write.csv(numeric, csv_path, row.names = FALSE)
  invisible(csv_path)
}

# ---- Ordinary full pilot run -------------------------------------------------

run_all_rb_manuscript_products <- function() {
  outputs <- c(
    write_figure_2(),
    write_figure_3(),
    write_figure_4(),
    write_table_4(),
    write_table_d1(),
    write_table_d2()
  )
  cat("Generated ", length(outputs), " RB manuscript files.\n", sep = "")
  invisible(outputs)
}

if (!identical(getOption("restoration.manuscript_rb.autorun", TRUE), FALSE)) {
  run_all_rb_manuscript_products()
}

