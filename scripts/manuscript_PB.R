# Restoration Spec 08: lean Pamehac Brook manuscript products
#
# Full run from the project root:
#   source("scripts/manuscript_PB.R")
#   Rscript --vanilla scripts/manuscript_PB.R
# Load definitions without generating products:
#   Sys.setenv(RESTORATION_MANUSCRIPT_PB_LOAD_ONLY = "1")
#   source("scripts/manuscript_PB.R")
#   Sys.unsetenv("RESTORATION_MANUSCRIPT_PB_LOAD_ONLY")
# Targeted regeneration examples after loading:
#   write_pb_figure_8()
#   write_pb_table_5()
#
# The script reads accepted compact CSV summaries only. It does not load fits,
# rerun preparation, or recalculate posterior quantities.

PB_MANUSCRIPT <- local({
  root <- normalizePath(".", winslash = "/", mustWork = TRUE)
  input_dir <- file.path(root, "outputs", "PB")
  main_fig_dir <- file.path(root, "outputs", "manuscript", "PB", "main", "figures")
  main_tab_dir <- file.path(root, "outputs", "manuscript", "PB", "main", "tables")
  supp_tab_dir <- file.path(root, "outputs", "manuscript", "PB", "supplementary", "tables")
  invisible(lapply(c(main_fig_dir, main_tab_dir, supp_tab_dir), dir.create,
                   recursive = TRUE, showWarnings = FALSE))

  required_packages <- c("ggplot2", "patchwork", "cowplot")
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop("Missing required package(s): ", paste(missing_packages, collapse = ", "))
  }

  model_id <- "M12_did_restoration"
  years <- c(1990L, 1991L, 1992L, 1996L, 2016L)
  early_years <- years[1:4]
  late_year <- years[5]
  species_order <- c("ASYOY", "AS", "BTYOY", "BT")
  table_species_order <- c("AS", "ASYOY", "BT", "BTYOY")
  species_labels <- c(ASYOY = "AS-0+", AS = "AS-1+", BTYOY = "BT-0+", BT = "BT-1+")
  trt_labels <- c(Control = "Above", Treatment = "Below")
  group_colours <- c(Above = "#0072B2", Below = "#D55E00")
  biomass_divisor <- 100
  fig_dpi <- 300

  read_input <- function(filename, required) {
    path <- file.path(input_dir, filename)
    if (!file.exists(path)) stop("Missing accepted PB input: ", path)
    x <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
    absent <- setdiff(required, names(x))
    if (length(absent)) stop(filename, " is missing fields: ", paste(absent, collapse = ", "))
    x
  }

  summary_fields <- c("model", "year", "species", "trt", "q2.5", "q25", "q50", "q75", "q97.5")
  density <- read_input("density_group.csv", c(summary_fields, "quantity"))
  biomass <- read_input("biomass_group.csv", c(summary_fields, "quantity"))
  effects <- read_input("did_contrasts.csv",
                        c("model", "response", "year", "contrast", "q2.5", "q25", "q50",
                          "q75", "q97.5", "prob_pos"))
  total_group <- read_input("biomass_total_group.csv",
                            c("model", "year", "trt", "q2.5", "q25", "q50", "q75", "q97.5"))
  production <- read_input("potential_production.csv",
                           c("model", "year", "above_units", "below_units", "total_units",
                             "average_biomass_q2.5", "average_biomass_q50", "average_biomass_q97.5",
                             "potential_kg_q2.5", "potential_kg_q50", "potential_kg_q97.5",
                             "fold_vs_1990_q2.5", "fold_vs_1990_q50", "fold_vs_1990_q97.5"))

  density <- density[density$model == model_id, , drop = FALSE]
  biomass <- biomass[biomass$model == model_id, , drop = FALSE]
  effects <- effects[effects$model == model_id, , drop = FALSE]
  total_group <- total_group[total_group$model == model_id, , drop = FALSE]
  production <- production[production$model == model_id, , drop = FALSE]

  check_unique <- function(x, fields, label) {
    key <- do.call(paste, c(x[fields], sep = "\r"))
    if (anyDuplicated(key)) stop(label, " contains duplicated scientific keys")
  }
  check_unique(density, c("year", "species", "trt"), "PB density")
  check_unique(biomass, c("year", "species", "trt"), "PB biomass")
  check_unique(total_group, c("year", "trt"), "PB total biomass")
  check_unique(production, "year", "PB productive capacity")
  if (nrow(density) != 38L || nrow(biomass) != 38L || nrow(total_group) != 10L ||
      nrow(production) != 5L) stop("Unexpected PB accepted-summary membership")
  if (!setequal(as.integer(density$year), years) ||
      !setequal(as.character(density$trt), names(trt_labels))) {
    stop("Unexpected PB year or Control/Treatment association")
  }
  annual_effects <- effects[
    effects$contrast == "DiD contrast relative to 1990" & !is.na(effects$year), , drop = FALSE
  ]
  if (nrow(effects) != 19L || nrow(annual_effects) != 15L || any(annual_effects$year == 1990L)) {
    stop("PB DiD source must contain 15 annual rows and four non-annual mean rows")
  }
  if (any(density$quantity != "density_fish_per_m2") ||
      any(biomass$quantity != "biomass_g_per_100m2")) stop("Unexpected PB quantity units")
  if (!identical(sort(unique(as.integer(production$year))), years)) stop("Unexpected PB production years")
  if (production$above_units[production$year == 1990] != 175L ||
      production$below_units[production$year == 1990] != 542L ||
      any(production$below_units[production$year != 1990] != 991L)) {
    stop("Unexpected PB habitat-unit association")
  }

  label_groups <- function(x, species_field = "species") {
    x$species <- x[[species_field]]
    x$species_label <- unname(species_labels[x$species])
    if ("trt" %in% names(x)) x$group_label <- unname(trt_labels[x$trt])
    x
  }
  density <- label_groups(density)
  biomass <- label_groups(biomass)
  annual_effects <- label_groups(annual_effects, "response")
  annual_effects$group_label <- "Restoration effect"

  convert_biomass <- function(x) {
    fields <- intersect(c("q2.5", "q25", "q50", "q75", "q97.5"), names(x))
    x[fields] <- lapply(x[fields], function(value) value / biomass_divisor)
    x$display_units <- "g/m2"
    x
  }

  add_structural_na <- function(x, effect = FALSE) {
    if (effect) {
      placeholder <- x[0, , drop = FALSE]
      placeholder[1, ] <- NA
      placeholder$model <- model_id
      placeholder$response <- "ASYOY"
      placeholder$year <- 1992L
      placeholder$contrast <- "DiD contrast relative to 1990"
      placeholder$species <- "ASYOY"
      placeholder$species_label <- "AS-0+"
      placeholder$group_label <- "Restoration effect"
      return(rbind(x, placeholder))
    }
    placeholders <- x[0, , drop = FALSE]
    for (trt in c("Control", "Treatment")) {
      z <- x[0, , drop = FALSE]
      z[1, ] <- NA
      z$model <- model_id
      z$year <- 1992L
      z$species <- "ASYOY"
      z$trt <- trt
      z$species_label <- "AS-0+"
      z$group_label <- unname(trt_labels[trt])
      placeholders <- rbind(placeholders, z)
    }
    rbind(x, placeholders)
  }

  # Plot construction is directly adapted from the authoritative corrected
  # figures_PB_final.R and functionsKL.R in
  # C:/Users/DAUPHINGU/Desktop/Restoration/Manuscript_figs_tab_corrected.
  # Only the input adapter and output composition are lean replacements.
  dodge_width <- 0.5
  interval_layers <- function(single_effect = FALSE) {
    inherit_or_grey <- function(geom, arguments) {
      if (single_effect) arguments$colour <- unname(group_colours["Below"])
      do.call(geom, arguments)
    }
    list(
      inherit_or_grey(ggplot2::geom_linerange, list(
        mapping = ggplot2::aes(ymin = q2.5, ymax = q97.5), linewidth = 0.6,
        position = ggplot2::position_dodge2(width = dodge_width),
        show.legend = FALSE, na.rm = TRUE)),
      inherit_or_grey(ggplot2::geom_linerange, list(
        mapping = ggplot2::aes(ymin = q25, ymax = q75), linewidth = 1.6,
        position = ggplot2::position_dodge2(width = dodge_width),
        show.legend = FALSE, na.rm = TRUE)),
      inherit_or_grey(ggplot2::geom_point, list(
        size = 2.25, position = ggplot2::position_dodge2(width = dodge_width),
        na.rm = TRUE))
    )
  }
  option_f_panel <- function(x, y_label, title, effect = FALSE, show_legend = FALSE,
                             large_text = FALSE, probability_size = 2,
                             y_axis_label = NULL) {
    final_year <- max(x$year)
    x$.option_F_period <- factor(ifelse(x$year == final_year, "final", "historical"),
                                 levels = c("historical", "final"))
    x$year_factor <- factor(x$year, levels = sort(unique(x$year)))
    if (effect) {
      x$probability_display <- ifelse(is.na(x$prob_pos), NA,
                                      as.character(round(x$prob_pos, 2)))
      plot <- ggplot2::ggplot(x, ggplot2::aes(x = year_factor, y = q50)) +
        interval_layers(TRUE) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "gray30") +
        ggplot2::geom_text(ggplot2::aes(y = q97.5, label = probability_display),
                           vjust = -0.5, size = probability_size, colour = "black", na.rm = TRUE)
    } else {
      plot <- ggplot2::ggplot(
        x, ggplot2::aes(x = year_factor, y = q50, colour = group_label, group = group_label)) +
        interval_layers(FALSE) +
        ggplot2::scale_colour_manual(values = group_colours, breaks = c("Above", "Below"),
                                     labels = c("Above", "Below"), drop = FALSE) +
        ggplot2::geom_vline(
          data = data.frame(.option_F_period = factor("historical",
            levels = c("historical", "final"))),
          xintercept = 1.5, linetype = "dashed", colour = "black")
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
        legend.position = if (show_legend && !effect) "inside" else "none",
        legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1),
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
      option_f_panel(x[x$species == code, , drop = FALSE], y_label, species_labels[code],
                     effect = effect, show_legend = !effect && code == "BT",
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

  make_figure_8 <- function() {
    den <- species_grid(
      add_structural_na(density), expression(Density~(fish/m^2)),
      large_text = TRUE, use_y_axis_labels = TRUE
    )
    den_components <- attr(den, "spec08_component_plots")
    bio <- species_grid(
      add_structural_na(convert_biomass(biomass)), expression(Biomass~density~(g/m^2)),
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
  write_figure_8 <- function() save_png(
    make_figure_8(), file.path(main_fig_dir, "Figure_8_PB_density_biomass_above_below"), 13, 16
  )
  make_figure_9 <- function() species_grid(
    add_structural_na(annual_effects, TRUE),
    "Restoration effect (log-density scale)", TRUE,
    large_text = TRUE, probability_size = 5.2)
  write_figure_9 <- function() save_png(
    make_figure_9(), file.path(main_fig_dir, "Figure_9_PB_annual_restoration_DiD_effects"), 12, 8
  )

  make_table_5_numeric <- function() {
    pre <- total_group[total_group$year == 1990, , drop = FALSE]
    pre <- pre[match(c("Control", "Treatment"), pre$trt), , drop = FALSE]
    units <- c(175, 542)
    component <- data.frame(
      period = "Pre-project 1990", row_label = c("Above", "Below"), habitat_units_100m2 = units,
      biomass_q2.5_g_per_100m2 = pre$q2.5, biomass_q50_g_per_100m2 = pre$q50,
      biomass_q97.5_g_per_100m2 = pre$q97.5,
      potential_q2.5_kg = pre$q2.5 * units / 1000,
      potential_q50_kg = pre$q50 * units / 1000,
      potential_q97.5_kg = pre$q97.5 * units / 1000,
      fold_q2.5 = NA_real_, fold_q50 = NA_real_, fold_q97.5 = NA_real_,
      source_rule = "stored group-total biomass quantiles x fixed units / 1000",
      stringsAsFactors = FALSE)
    p <- production[order(production$year), , drop = FALSE]
    totals <- data.frame(
      period = ifelse(p$year == 1990, "Pre-project 1990", "Post-project"),
      row_label = ifelse(p$year == 1990, "Total", as.character(p$year)),
      habitat_units_100m2 = p$total_units,
      biomass_q2.5_g_per_100m2 = p$average_biomass_q2.5,
      biomass_q50_g_per_100m2 = p$average_biomass_q50,
      biomass_q97.5_g_per_100m2 = p$average_biomass_q97.5,
      potential_q2.5_kg = p$potential_kg_q2.5, potential_q50_kg = p$potential_kg_q50,
      potential_q97.5_kg = p$potential_kg_q97.5,
      fold_q2.5 = p$fold_vs_1990_q2.5, fold_q50 = p$fold_vs_1990_q50,
      fold_q97.5 = p$fold_vs_1990_q97.5,
      source_rule = "stored draw-wise productive-capacity and fold summaries",
      stringsAsFactors = FALSE)
    rbind(component, totals[1, ], totals[-1, ])
  }
  write_table_5 <- function() {
    numeric <- make_table_5_numeric()
    csv <- file.path(main_tab_dir, "Table_5_PB_productive_capacity.csv")
    utils::write.csv(numeric, csv, row.names = FALSE, na = "")
    invisible(csv)
  }
  write_table_d5 <- function() {
    numeric <- density[c("model", "year", "species", "species_label", "trt", "group_label",
                         "n_stations", "quantity", "q2.5", "q25", "q50", "q75", "q97.5")]
    csv <- file.path(supp_tab_dir, "Table_D5_PB_density.csv")
    utils::write.csv(numeric, csv, row.names = FALSE)
    invisible(csv)
  }
  write_table_d6 <- function() {
    numeric <- convert_biomass(biomass)
    numeric <- numeric[c("model", "year", "species", "species_label", "trt", "group_label",
                         "n_stations", "display_units", "q2.5", "q25", "q50", "q75", "q97.5")]
    csv <- file.path(supp_tab_dir, "Table_D6_PB_biomass.csv")
    utils::write.csv(numeric, csv, row.names = FALSE)
    invisible(csv)
  }
  run_all <- function() {
    paths <- c(write_figure_8(), write_figure_9(), write_table_5(), write_table_d5(), write_table_d6())
    cat("Generated ", length(paths), " PB manuscript files.\n", sep = "")
    invisible(paths)
  }
  list(write_figure_8 = write_figure_8, write_figure_9 = write_figure_9,
       write_table_5 = write_table_5, write_table_d5 = write_table_d5,
       write_table_d6 = write_table_d6, run_all = run_all,
       make_figure_8 = make_figure_8, make_figure_9 = make_figure_9,
       inputs = list(density = density, biomass = biomass, annual_effects = annual_effects,
                     total_group = total_group, production = production),
       constants = list(model = model_id, years = years, biomass_divisor = biomass_divisor,
                        trt_labels = trt_labels))
})

write_pb_figure_8 <- PB_MANUSCRIPT$write_figure_8
write_pb_figure_9 <- PB_MANUSCRIPT$write_figure_9
write_pb_table_5 <- PB_MANUSCRIPT$write_table_5
write_pb_table_d5 <- PB_MANUSCRIPT$write_table_d5
write_pb_table_d6 <- PB_MANUSCRIPT$write_table_d6
run_all_pb_manuscript_products <- PB_MANUSCRIPT$run_all

if (!identical(Sys.getenv("RESTORATION_MANUSCRIPT_PB_LOAD_ONLY"), "1")) {
  run_all_pb_manuscript_products()
}
