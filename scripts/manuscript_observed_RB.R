# Restoration Spec 10: Rose Blanche observed-data manuscript Figure 5
#
# Run from the project root with either:
#   source("scripts/manuscript_observed_RB.R")
#   Rscript --vanilla scripts/manuscript_observed_RB.R
#
# This script reads the accepted corrected individual observed-data CSV. It
# does not load fits, reassign ages, apply length thresholds, or calculate
# posterior summaries. The 10-mm bins are a newly documented lean presentation
# because the historical generator/bin settings were not recovered.

RB_OBS_PROJECT_ROOT <- normalizePath(".", winslash = "/", mustWork = TRUE)
RB_OBS_INPUT <- file.path(
  RB_OBS_PROJECT_ROOT, "data", "corrected", "RB", "RB_individual_LF.csv"
)
RB_OBS_OUTPUT <- file.path(
  RB_OBS_PROJECT_ROOT, "outputs", "manuscript", "RB", "main", "figures",
  "Figure_5_RB_fork_lengths.png"
)

RB_OBS_YEARS <- c(2000L, 2001L, 2002L, 2015L)
RB_OBS_SPECIES <- c("AS", "BT")
RB_OBS_SPECIES_LABELS <- c("AS" = "AS-1+", "BT" = "BT-1+")
RB_OBS_GROUPS <- c("Control", "Treatment")
RB_OBS_CONTROL_STATIONS <- 8:10
RB_OBS_TREATMENT_STATIONS <- 1:7
RB_OBS_BIN_WIDTH_MM <- 10
RB_OBS_BIN_BOUNDARY_MM <- 150
RB_OBS_REFERENCE_MM <- 150
RB_OBS_DPI <- 300
RB_OBS_COLOURS <- c("Control" = "#0072B2", "Treatment" = "#D55E00")

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Missing required package: ggplot2")
}

rb_observed_read_input <- function() {
  if (!file.exists(RB_OBS_INPUT)) stop("Missing corrected RB input: ", RB_OBS_INPUT)
  data <- utils::read.csv(
    RB_OBS_INPUT,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
  required <- c("Species_LF", "Fish.ID", "Sweep", "Length.mm", "Year", "Station")
  missing <- setdiff(required, names(data))
  if (length(missing)) stop("Corrected RB input is missing: ", paste(missing, collapse = ", "))
  data$.source_row <- seq_len(nrow(data))
  data
}

rb_observed_station_group <- function(station) {
  ifelse(
    station %in% RB_OBS_CONTROL_STATIONS,
    "Control",
    ifelse(station %in% RB_OBS_TREATMENT_STATIONS, "Treatment", NA_character_)
  )
}

rb_observed_figure5_cohort <- function(data = rb_observed_read_input()) {
  keep <- data$Species_LF %in% RB_OBS_SPECIES &
    data$Year %in% RB_OBS_YEARS &
    data$Station %in% c(RB_OBS_TREATMENT_STATIONS, RB_OBS_CONTROL_STATIONS)
  cohort <- data[keep, , drop = FALSE]
  cohort$group_label <- rb_observed_station_group(cohort$Station)

  if (!nrow(cohort)) stop("The accepted input contains no eligible Figure 5 records")
  if (anyNA(cohort$Length.mm)) stop("Eligible Figure 5 records contain missing fork lengths")
  if (any(!is.finite(cohort$Length.mm))) stop("Eligible fork lengths must be finite")
  if (anyNA(cohort$group_label)) stop("An eligible station has no verified group mapping")
  if (!identical(sort(unique(cohort$Year)), RB_OBS_YEARS)) {
    stop("Eligible records do not contain exactly the four expected years")
  }
  if (!identical(sort(unique(cohort$Station)), 1:10)) {
    stop("Eligible records do not contain all monitored stations 1-10")
  }
  if (!identical(sort(unique(cohort$Species_LF)), sort(RB_OBS_SPECIES))) {
    stop("Eligible records do not contain both accepted age-1+ labels")
  }
  if (anyDuplicated(cohort$.source_row)) stop("An input row was retained more than once")

  cohort$year_label <- factor(cohort$Year, levels = RB_OBS_YEARS)
  cohort$species_label <- factor(
    unname(RB_OBS_SPECIES_LABELS[cohort$Species_LF]),
    levels = unname(RB_OBS_SPECIES_LABELS[RB_OBS_SPECIES])
  )
  cohort$group_label <- factor(cohort$group_label, levels = RB_OBS_GROUPS)
  cohort
}

rb_observed_common_breaks <- function(length_mm) {
  lower_steps <- floor((min(length_mm) - RB_OBS_BIN_BOUNDARY_MM) / RB_OBS_BIN_WIDTH_MM)
  upper_steps <- ceiling((max(length_mm) - RB_OBS_BIN_BOUNDARY_MM) / RB_OBS_BIN_WIDTH_MM)
  breaks <- RB_OBS_BIN_BOUNDARY_MM +
    seq.int(lower_steps, upper_steps) * RB_OBS_BIN_WIDTH_MM
  if (min(length_mm) <= min(breaks)) {
    breaks <- c(min(breaks) - RB_OBS_BIN_WIDTH_MM, breaks)
  }
  if (max(length_mm) > max(breaks)) {
    breaks <- c(breaks, max(breaks) + RB_OBS_BIN_WIDTH_MM)
  }
  stopifnot(RB_OBS_BIN_BOUNDARY_MM %in% breaks)
  breaks
}

rb_observed_bin_counts <- function(cohort, breaks) {
  cohort$bin_id <- as.integer(cut(
    cohort$Length.mm,
    breaks = breaks,
    right = TRUE,
    include.lowest = TRUE,
    labels = FALSE
  ))
  if (anyNA(cohort$bin_id)) stop("At least one eligible fish falls outside common bins")

  observed <- stats::aggregate(
    rep.int(1L, nrow(cohort)),
    by = list(
      species_label = as.character(cohort$species_label),
      year = cohort$Year,
      group_label = as.character(cohort$group_label),
      bin_id = cohort$bin_id
    ),
    FUN = sum
  )
  names(observed)[names(observed) == "x"] <- "count"

  complete <- expand.grid(
    species_label = unname(RB_OBS_SPECIES_LABELS[RB_OBS_SPECIES]),
    year = RB_OBS_YEARS,
    group_label = RB_OBS_GROUPS,
    bin_id = seq_len(length(breaks) - 1L),
    stringsAsFactors = FALSE
  )
  counts <- merge(
    complete,
    observed,
    by = c("species_label", "year", "group_label", "bin_id"),
    all.x = TRUE,
    sort = FALSE
  )
  counts$count[is.na(counts$count)] <- 0L
  counts$bin_lower_mm <- breaks[counts$bin_id]
  counts$bin_upper_mm <- breaks[counts$bin_id + 1L]
  counts$bin_midpoint_mm <- (counts$bin_lower_mm + counts$bin_upper_mm) / 2
  counts$bin_closure <- ifelse(
    counts$bin_id == 1L,
    "[lower,upper] for first bin; otherwise (lower,upper]",
    "(lower,upper]"
  )
  counts$species_label <- factor(
    counts$species_label,
    levels = unname(RB_OBS_SPECIES_LABELS[RB_OBS_SPECIES])
  )
  counts$year_label <- factor(counts$year, levels = RB_OBS_YEARS)
  counts$group_label <- factor(counts$group_label, levels = RB_OBS_GROUPS)
  counts <- counts[order(
    counts$species_label, counts$year_label, counts$group_label, counts$bin_id
  ), , drop = FALSE]
  rownames(counts) <- NULL
  counts
}

rb_observed_build_figure5 <- function() {
  cohort <- rb_observed_figure5_cohort()
  breaks <- rb_observed_common_breaks(cohort$Length.mm)
  counts <- rb_observed_bin_counts(cohort, breaks)

  plot <- ggplot2::ggplot(
    counts,
    ggplot2::aes(
      x = bin_midpoint_mm,
      y = count,
      fill = group_label,
      colour = group_label,
      group = group_label
    )
  ) +
    ggplot2::geom_col(
      width = RB_OBS_BIN_WIDTH_MM * 0.94,
      position = "identity",
      alpha = 0.55,
      linewidth = 0.25
    ) +
    ggplot2::geom_vline(
      xintercept = RB_OBS_REFERENCE_MM,
      linetype = "dashed",
      linewidth = 0.55,
      colour = "black"
    ) +
    ggplot2::facet_grid(species_label ~ year_label) +
    ggplot2::scale_fill_manual(values = RB_OBS_COLOURS, drop = FALSE) +
    ggplot2::scale_colour_manual(values = RB_OBS_COLOURS, drop = FALSE) +
    ggplot2::scale_x_continuous(
      breaks = seq(min(breaks), max(breaks), by = 20),
      limits = range(breaks),
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::scale_y_continuous(
      breaks = scales::breaks_pretty(n = 5),
      expand = ggplot2::expansion(mult = c(0, 0.06))
    ) +
    ggplot2::labs(
      x = "Fork length (mm)",
      y = "Count",
      fill = NULL,
      colour = NULL
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = "grey50"),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank()
    )

  list(plot = plot, cohort = cohort, bin_counts = counts, breaks = breaks)
}

write_rb_figure_5 <- function() {
  built <- rb_observed_build_figure5()
  dir.create(dirname(RB_OBS_OUTPUT), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    filename = RB_OBS_OUTPUT,
    plot = built$plot,
    width = 10.0,
    height = 5.9,
    units = "in",
    dpi = RB_OBS_DPI,
    bg = "white"
  )
  cat("Generated Figure 5 from ", nrow(built$cohort), " eligible fish: ",
      RB_OBS_OUTPUT, "\n", sep = "")
  invisible(RB_OBS_OUTPUT)
}

if (!identical(getOption("restoration.manuscript_observed_rb.autorun", TRUE), FALSE)) {
  write_rb_figure_5()
}
