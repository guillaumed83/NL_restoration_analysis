# Restoration Spec 08: lean Granite Canal manuscript products
#
# Full run from the project root:
#   source("scripts/manuscript_GC.R")
#   Rscript --vanilla scripts/manuscript_GC.R
# Load definitions without generating products by temporarily setting
# RESTORATION_MANUSCRIPT_GC_LOAD_ONLY=1. Targeted calls after loading include
# write_gc_figure_6(), write_gc_figure_7(), write_gc_table_d3(), and
# write_gc_table_d4(). Accepted compact CSV summaries are the only inputs.

GC_MANUSCRIPT <- local({
  root <- normalizePath(".", winslash = "/", mustWork = TRUE)
  input_dir <- file.path(root, "outputs", "GC")
  main_fig_dir <- file.path(root, "outputs", "manuscript", "GC", "main", "figures")
  supp_tab_dir <- file.path(root, "outputs", "manuscript", "GC", "supplementary", "tables")
  invisible(lapply(c(main_fig_dir, supp_tab_dir), dir.create, recursive = TRUE, showWarnings = FALSE))
  packages <- c("ggplot2", "patchwork", "cowplot")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required package(s): ", paste(missing, collapse = ", "))

  years <- c(2004L, 2005L, 2007L, 2009L, 2016L)
  early_years <- years[1:4]; late_year <- years[5]
  species_order <- c("ASYOY", "AS", "BTYOY", "BT")
  table_species_order <- c("AS", "ASYOY", "BT", "BTYOY")
  species_labels <- c(ASYOY = "AS-0+", AS = "AS-1+", BTYOY = "BT-0+", BT = "BT-1+")
  habitats <- c("MC-Run", "MC-Riffle", "SC-Run")
  habitat_colours <- c("MC-Run" = "#0072B2", "MC-Riffle" = "#D55E00", "SC-Run" = "#009E73")
  contrast_colours <- c("MC-Riffle vs MC-Run" = "#D55E00", "SC-Run vs MC-Run" = "#009E73")
  biomass_divisor <- 100; fig_dpi <- 300

  read_input <- function(filename, fields) {
    path <- file.path(input_dir, filename)
    if (!file.exists(path)) stop("Missing accepted GC input: ", path)
    x <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
    absent <- setdiff(fields, names(x))
    if (length(absent)) stop(filename, " is missing fields: ", paste(absent, collapse = ", "))
    x
  }
  summary_fields <- c("year", "hab_type", "species", "q2.5", "q25", "q50", "q75", "q97.5", "units")
  density <- read_input("density_habitat_year.csv", summary_fields)
  biomass <- read_input("biomass_habitat_year.csv", summary_fields)
  effects <- read_input("habitat_effects_year.csv",
                        c("year", "habitat_contrast", "species", "model", "effect_scope",
                          "q2.5", "q25", "q50", "q75", "q97.5", "posterior_probability_positive"))
  unique_check <- function(x, fields, label) {
    key <- do.call(paste, c(x[fields], sep = "\r"))
    if (anyDuplicated(key)) stop(label, " contains duplicated scientific keys")
  }
  unique_check(density, c("year", "hab_type", "species"), "GC density")
  unique_check(biomass, c("year", "hab_type", "species"), "GC biomass")
  unique_check(effects, c("year", "habitat_contrast", "species"), "GC effects")
  if (nrow(density) != 60L || nrow(biomass) != 60L || nrow(effects) != 40L) {
    stop("Unexpected GC accepted-summary membership")
  }
  if (!setequal(as.integer(density$year), years) || any(density$year == 2006L) ||
      !setequal(density$hab_type, habitats)) stop("Unexpected GC year/habitat association")
  if (any(tolower(effects$model) != "m13c") || any(effects$effect_scope != "year_specific") ||
      !setequal(effects$habitat_contrast, names(contrast_colours))) {
    stop("Unexpected GC M13c annual-effect association")
  }
  if (any(density$units != "fish/m2") || any(biomass$units != "g/100m2")) stop("Unexpected GC units")

  label_species <- function(x) {
    x$species_label <- unname(species_labels[x$species]); x
  }
  density <- label_species(density); biomass <- label_species(biomass); effects <- label_species(effects)
  density$hab_type <- factor(density$hab_type, levels = habitats)
  biomass$hab_type <- factor(biomass$hab_type, levels = habitats)
  effects$habitat_contrast <- factor(
    effects$habitat_contrast, levels = names(contrast_colours)
  )
  convert_biomass <- function(x) {
    fields <- c("q2.5", "q25", "q50", "q75", "q97.5")
    x[fields] <- lapply(x[fields], function(v) v / biomass_divisor)
    x$units <- "g/m2"; x
  }
  # Direct lean adaptation of figures_GC_final.R/functionsKL.R from the
  # authoritative corrected workflow. Accepted CSVs replace its fit adapter.
  dodge_width <- 0.5
  interval_layers <- function() list(
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.6,
      position = ggplot2::position_dodge2(width = dodge_width), show.legend = FALSE),
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = q25, ymax = q75), linewidth = 1.6,
      position = ggplot2::position_dodge2(width = dodge_width), show.legend = FALSE),
    ggplot2::geom_point(size = 2.25,
      position = ggplot2::position_dodge2(width = dodge_width)))
  option_f_panel <- function(x, y_label, title, effect = FALSE, show_legend = FALSE,
                             large_text = FALSE, probability_size = 2,
                             y_axis_label = NULL) {
    final_year <- max(x$year)
    x$.option_F_period <- factor(ifelse(x$year == final_year, "final", "historical"),
                                 levels = c("historical", "final"))
    x$year_factor <- factor(x$year, levels = sort(unique(x$year)))
    group_field <- if (effect) "habitat_contrast" else "hab_type"
    plot <- ggplot2::ggplot(
      x, ggplot2::aes(x = year_factor, y = q50, colour = .data[[group_field]],
                      shape = .data[[group_field]], group = .data[[group_field]])) +
      interval_layers()
    if (effect) {
      x$probability_display <- as.character(round(x$posterior_probability_positive, 2))
      plot <- plot +
        ggplot2::scale_colour_manual(values = contrast_colours,
          breaks = names(contrast_colours), labels = c("MC-Riffle", "SC-Run")) +
        ggplot2::scale_shape_manual(values = c(16, 17),
          breaks = names(contrast_colours), labels = c("MC-Riffle", "SC-Run")) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "gray30") +
        ggplot2::geom_text(data = x,
          ggplot2::aes(y = q97.5, label = probability_display, group = habitat_contrast),
          position = ggplot2::position_dodge2(width = dodge_width),
          vjust = -0.5, size = probability_size, colour = "black", show.legend = FALSE)
    } else {
      plot <- plot +
        ggplot2::scale_colour_manual(values = habitat_colours,
          breaks = habitats, labels = habitats, drop = FALSE) +
        ggplot2::scale_shape_manual(values = c("MC-Run" = 17, "MC-Riffle" = 16, "SC-Run" = 17),
          breaks = habitats, labels = habitats, drop = FALSE)
    }
    plot <- plot +
      ggplot2::facet_grid(cols = ggplot2::vars(.option_F_period),
                          scales = "free_x", space = "free_x") +
      ggplot2::scale_x_discrete(drop = TRUE, expand = ggplot2::expansion(add = 0.5)) +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::labs(x = NULL, y = NULL, title = title) +
      ggplot2::theme(
        strip.text.x = ggplot2::element_blank(), strip.background.x = ggplot2::element_blank(),
        panel.spacing.x = grid::unit(0.25, "in"),
        plot.title.position = "panel", plot.title = ggplot2::element_text(face = "bold", hjust = 0),
        legend.position = if (show_legend) "inside" else "none",
        legend.position.inside = if (effect) c(0.02, 0.05) else c(0.02, 0.98),
        legend.justification = if (effect) c(0, 0) else c(0, 1),
        legend.background = ggplot2::element_rect(fill = "transparent", colour = NA),
        legend.title = ggplot2::element_blank())
    if (large_text) {
      plot <- plot +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.25))) +
        ggplot2::theme(
        axis.text = ggplot2::element_text(size = 16),
        axis.title = ggplot2::element_text(size = 18),
        plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0),
        legend.text = ggplot2::element_text(size = 15)
        )
    }
    plot
  }
  species_grid <- function(x, y_label, effect = FALSE, large_text = FALSE,
                           probability_size = 2, use_y_axis_labels = FALSE) {
    panels <- lapply(seq_along(species_order), function(i) {
      code <- species_order[i]
      option_f_panel(x[x$species == code, , drop = FALSE], y_label, species_labels[code], effect,
                     show_legend = if (effect) code == "ASYOY" else code == "BT",
                     large_text = large_text, probability_size = probability_size,
                     y_axis_label = NULL)
    })

    # Use the original manuscript layout: a dedicated shared-y column and a
    # dedicated shared-x row, rather than automatic title collection/captions.
    panel_grid <- cowplot::plot_grid(
      plotlist = panels, ncol = 2, align = "hv", axis = "tblr"
    )
    title_size <- if (large_text) 18 else 14
    y_title_grob <- cowplot::ggdraw() +
      cowplot::draw_label(
        y_label, x = 0.5, y = 0.5, angle = 90,
        fontface = "bold", size = title_size
      )
    body <- cowplot::plot_grid(
      y_title_grob, panel_grid, nrow = 1, rel_widths = c(0.065, 1)
    )
    x_title_grob <- cowplot::ggdraw() +
      cowplot::draw_label(
        "Year", x = 0.5, y = 0.5, fontface = "bold", size = title_size
      )
    combined <- cowplot::plot_grid(
      body, x_title_grob, ncol = 1, rel_heights = c(1, 0.06)
    )
    attr(combined, "spec08_component_plots") <- panels
    combined
  }
  save_png <- function(plot, stem, width, height) {
    png <- paste0(stem, ".png")
    ggplot2::ggsave(png, plot, width = width, height = height, units = "in", dpi = fig_dpi, bg = "white")
    invisible(png)
  }
  make_figure_6 <- function() {
    den <- species_grid(
      density, expression(Density~(fish/m^2)), large_text = TRUE,
      use_y_axis_labels = TRUE
    )
    den_components <- attr(den, "spec08_component_plots")
    bio <- species_grid(
      convert_biomass(biomass), expression(Biomass~density~(g/m^2)),
      large_text = TRUE, use_y_axis_labels = TRUE
    )
    bio_components <- attr(bio, "spec08_component_plots")
    combined <- den / bio +
      patchwork::plot_layout(heights = c(1, 1), guides = "collect") &
      ggplot2::theme(legend.position = "bottom")
    attr(combined, "spec08_component_plots") <- c(
      den_components, bio_components
    )
    combined
  }
  write_figure_6 <- function() save_png(
    make_figure_6(), file.path(main_fig_dir, "Figure_6_GC_density_biomass_by_habitat"), 13, 16)
  make_figure_7 <- function() species_grid(
    effects, "Habitat effect (log-density scale)", TRUE,
    large_text = TRUE, probability_size = 5.2)
  write_figure_7 <- function() save_png(
    make_figure_7(), file.path(main_fig_dir, "Figure_7_GC_annual_habitat_effects"), 12, 8)

  write_table_d3 <- function() {
    numeric <- density[c("year", "species", "species_label", "hab_type", "units",
                         "q2.5", "q25", "q50", "q75", "q97.5")]
    csv <- file.path(supp_tab_dir, "Table_D3_GC_density.csv")
    utils::write.csv(numeric, csv, row.names = FALSE)
    invisible(csv)
  }
  write_table_d4 <- function() {
    numeric <- convert_biomass(biomass)
    numeric <- numeric[c("year", "species", "species_label", "hab_type", "units",
                         "q2.5", "q25", "q50", "q75", "q97.5")]
    csv <- file.path(supp_tab_dir, "Table_D4_GC_biomass.csv")
    utils::write.csv(numeric, csv, row.names = FALSE)
    invisible(csv)
  }
  run_all <- function() {
    paths <- c(write_figure_6(), write_figure_7(), write_table_d3(), write_table_d4())
    cat("Generated ", length(paths), " GC manuscript files.\n", sep = "")
    invisible(paths)
  }
  list(write_figure_6 = write_figure_6, write_figure_7 = write_figure_7,
       write_table_d3 = write_table_d3, write_table_d4 = write_table_d4,
       run_all = run_all, make_figure_6 = make_figure_6, make_figure_7 = make_figure_7,
       inputs = list(density = density, biomass = biomass, effects = effects),
       constants = list(model = "m13c", years = years, habitats = habitats,
                        biomass_divisor = biomass_divisor))
})

write_gc_figure_6 <- GC_MANUSCRIPT$write_figure_6
write_gc_figure_7 <- GC_MANUSCRIPT$write_figure_7
write_gc_table_d3 <- GC_MANUSCRIPT$write_table_d3
write_gc_table_d4 <- GC_MANUSCRIPT$write_table_d4
run_all_gc_manuscript_products <- GC_MANUSCRIPT$run_all

if (!identical(Sys.getenv("RESTORATION_MANUSCRIPT_GC_LOAD_ONLY"), "1")) {
  run_all_gc_manuscript_products()
}
