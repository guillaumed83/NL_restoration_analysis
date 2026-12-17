# Lean Granite Canal summary workflow
#
# Run from the project root with source("scripts/summarise_GC.R") or
# Rscript --vanilla scripts/summarise_GC.R. The primary fit's retained,
# unbalanced frame supplies the station/habitat mapping.

# Inputs, output, and scientific constants -----------------------------------

individual_path <- "data/corrected/GC/GC_individual_LF.csv"
primary_fit_path <- "fits/GC/fit_M13c.rds"
psl_fit_path <- "fits/GC/fit_m13c_psl.rds"
zip_fit_path <- "fits/GC/fit_m13c_zip.rds"
zip_habitat_fit_path <- "fits/GC/fit_m13c_zip_hab_psi.rds"
output_directory <- "outputs/GC"

years <- c(2004L, 2005L, 2007L, 2009L, 2016L)
life_stages <- c("AS", "ASYOY", "BT", "BTYOY")
habitats <- c("MC-Run", "MC-Riffle", "SC-Run")
primary_fit_id <- "M13c"
fit_ids <- c("M13c", "m13c_psl", "m13c_zip", "m13c_zip_hab_psi")
output_labels <- c(
  M13c = "m13c", m13c_psl = "m13c_psl", m13c_zip = "m13c_zip",
  m13c_zip_hab_psi = "m13c_zip_hab_psi"
)
product_files <- c(
  "density_habitat_year.csv",
  "density_station_year.csv",
  "habitat_effects_year.csv",
  "life_stage_weights_corrected.csv",
  "biomass_habitat_year.csv",
  "biomass_habitat_contrasts.csv",
  "zero_capture_by_stage_habitat_year.csv",
  "retained_sensitivity_habitat_effects.csv",
  "retained_sensitivity_other_parameters.csv"
)

# Spec 15 explicit candidate/output injection. Accepted defaults and ordinary
# source/Rscript execution remain unchanged when the option is absent.
summary_config <- getOption("restoration.spec15.summary_config", NULL)
if (!is.null(summary_config)) {
  if (!is.list(summary_config) || !identical(summary_config$study, "GC") ||
      !isTRUE(summary_config$boundary_validated) ||
      is.null(summary_config$fit_map) ||
      !identical(sort(names(summary_config$fit_map)), sort(fit_ids)) ||
      anyDuplicated(names(summary_config$fit_map)) ||
      length(summary_config$output_directory) != 1L ||
      !nzchar(summary_config$output_directory)) {
    stop("Invalid explicit GC summary configuration.", call. = FALSE)
  }
  candidate_paths <- vapply(
    summary_config$fit_map, normalizePath, character(1L),
    winslash = "/", mustWork = TRUE
  )
  if (anyDuplicated(candidate_paths)) {
    stop("GC candidate paths must be unique.", call. = FALSE)
  }
  candidate_root <- normalizePath(
    summary_config$candidate_root, winslash = "/", mustWork = TRUE
  )
  if (!all(startsWith(tolower(candidate_paths),
                      paste0(tolower(candidate_root), "/")))) {
    stop("GC candidates are outside the validated smoke-candidate root.",
         call. = FALSE)
  }
  output_directory <- normalizePath(
    summary_config$output_directory, winslash = "/", mustWork = FALSE
  )
  expected_output <- normalizePath(file.path(
    summary_config$summary_root, summary_config$batch,
    summary_config$summary_attempt, "GC"
  ), winslash = "/", mustWork = FALSE)
  expected_products <- normalizePath(
    file.path(expected_output, product_files), winslash = "/", mustWork = FALSE
  )
  if (!identical(tolower(output_directory), tolower(expected_output)) ||
      !setequal(tolower(summary_config$planned_products),
                tolower(expected_products))) {
    stop("GC output/product plan is not the validated isolated boundary.",
         call. = FALSE)
  }
  if (file.exists(output_directory) || dir.exists(output_directory)) {
    stop("Explicit GC output directory must be unused.", call. = FALSE)
  }
  primary_fit_path <- candidate_paths[["M13c"]]
  psl_fit_path <- candidate_paths[["m13c_psl"]]
  zip_fit_path <- candidate_paths[["m13c_zip"]]
  zip_habitat_fit_path <- candidate_paths[["m13c_zip_hab_psi"]]
}

read_summary_fit <- function(path) {
  normalized <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (!is.null(summary_config) && !normalized %in% candidate_paths) {
    stop("GC summary fit read is outside the explicit candidate map.",
         call. = FALSE)
  }
  fit <- readRDS(normalized)
  if (!is.null(summary_config) && is.function(summary_config$read_receipt)) {
    summary_config$read_receipt(normalized)
  }
  fit
}

if (!requireNamespace("coda", quietly = TRUE)) {
  stop("The coda package is required to read accepted posterior chains.",
       call. = FALSE)
}

# Scientific helpers ---------------------------------------------------------

density_nodes <- function(n_rows) paste0("d[", seq_len(n_rows), "]")

bind_selected_draws <- function(samples, nodes, model) {
  if (!length(nodes) || any(!vapply(
    samples,
    function(chain) all(nodes %in% colnames(as.matrix(chain))),
    logical(1L)
  ))) {
    stop("Required posterior nodes are missing from ", model, ".", call. = FALSE)
  }
  do.call(rbind, lapply(samples, function(chain) {
    as.matrix(chain)[, nodes, drop = FALSE]
  }))
}

check_fit <- function(fit, expected_model) {
  if (!is.list(fit) || !isTRUE(fit$completed) || fit$study != "GC" ||
      !identical(fit$model_id, expected_model) ||
      !inherits(fit$samples, "mcmc.list") ||
      !is.data.frame(fit$frame) || nrow(fit$frame) != 232L) {
    stop("Accepted GC fit identity or structure is wrong for ",
         expected_model, ".", call. = FALSE)
  }
  invisible(fit)
}

posterior_quantiles <- function(draws) {
  if (!length(draws) || any(!is.finite(draws))) {
    stop("A posterior vector is empty or non-finite.", call. = FALSE)
  }
  values <- unname(stats::quantile(
    draws, c(.025, .25, .5, .75, .975), names = FALSE
  ))
  data.frame(
    q2.5 = values[[1L]], q25 = values[[2L]], q50 = values[[3L]],
    q75 = values[[4L]], q97.5 = values[[5L]],
    stringsAsFactors = FALSE
  )
}

posterior_summary <- function(draws) {
  output <- posterior_quantiles(draws)
  output$posterior_probability_positive <- mean(draws > 0)
  output
}

summarise_columns <- function(draws, nodes, metadata = NULL) {
  output <- do.call(rbind, lapply(nodes, function(node) {
    posterior_summary(draws[, node])
  }))
  rownames(output) <- NULL
  if (is.null(metadata)) {
    data.frame(node = nodes, output, check.names = FALSE)
  } else {
    cbind(metadata, output)
  }
}

node_index <- function(node, position) {
  inside <- sub("^[^[]+\\[", "", sub("\\]$", "", node))
  as.integer(vapply(
    strsplit(inside, ",", fixed = TRUE), `[[`, character(1L), position
  ))
}

# Effects are alternative habitat minus MC-Run. Overall nodes intentionally
# have missing year fields; annual nodes map only to the five inferential years.
effect_tables <- function(draws, model_label) {
  overall_nodes <- grep(
    "^mu_beta_hab\\[[23],", colnames(draws), value = TRUE
  )
  overall <- summarise_columns(draws, overall_nodes)
  overall$hab_idx <- node_index(overall$node, 1L)
  overall$sl <- node_index(overall$node, 2L)
  overall$year_idx <- NA_integer_
  overall$habitat_contrast <-
    paste0(habitats[overall$hab_idx], " vs MC-Run")
  overall$species <- life_stages[overall$sl]
  overall$model <- model_label
  overall$year <- NA_integer_
  overall$effect_scope <- "overall_hierarchical"

  annual_nodes <- grep(
    "^beta_hab_year\\[[0-9]+,[23],", colnames(draws), value = TRUE
  )
  annual <- summarise_columns(draws, annual_nodes)
  annual$year_idx <- node_index(annual$node, 1L)
  annual$hab_idx <- node_index(annual$node, 2L)
  annual$sl <- node_index(annual$node, 3L)
  annual$year <- years[annual$year_idx]
  annual$habitat_contrast <- paste0(habitats[annual$hab_idx], " vs MC-Run")
  annual$species <- life_stages[annual$sl]
  annual$model <- model_label
  annual$effect_scope <- "year_specific"
  list(overall = overall, annual = annual)
}

other_parameter_table <- function(draws, model_label) {
  output <- summarise_columns(draws, colnames(draws))
  output$model <- model_label
  output
}

# Build fallback pools from the full eligible corrected-individual dataset
# before joining the five-year inferential frame. Eligible 2006 fish therefore
# remain available to the year-stage and stage means.
life_stage_weights <- function(frame, individual_data) {
  keep <- as.integer(individual_data$Sweep) %in% 1:3 &
    is.finite(as.numeric(individual_data$Weight.g)) &
    as.numeric(individual_data$Weight.g) > 0
  fish <- individual_data[keep, , drop = FALSE]

  station <- aggregate(
    as.numeric(fish$Weight.g),
    list(
      year = as.integer(fish$Year),
      station = as.character(fish$Station),
      species = fish$Species_LF
    ),
    mean
  )
  names(station)[[4L]] <- "w_bar"
  deviations <- aggregate(
    as.numeric(fish$Weight.g),
    list(
      year = as.integer(fish$Year),
      station = as.character(fish$Station),
      species = fish$Species_LF
    ),
    stats::sd
  )
  names(deviations)[[4L]] <- "w_sd"
  support <- aggregate(
    as.numeric(fish$Weight.g),
    list(
      year = as.integer(fish$Year),
      station = as.character(fish$Station),
      species = fish$Species_LF
    ),
    length
  )
  names(support)[[4L]] <- "n_fish"
  station <- merge(
    merge(
      station, deviations, by = c("year", "station", "species"),
      all = TRUE
    ),
    support, by = c("year", "station", "species"), all = TRUE
  )

  keys <- frame[c("year", "station", "species")]
  keys$unit_idx <- seq_len(nrow(keys))
  output <- merge(
    keys, station, by = c("year", "station", "species"),
    all.x = TRUE, sort = FALSE
  )
  output <- output[order(output$unit_idx), ]

  year_stage <- aggregate(
    as.numeric(fish$Weight.g),
    list(year = as.integer(fish$Year), species = fish$Species_LF),
    mean
  )
  names(year_stage)[[3L]] <- "year_species_mean"
  stage <- aggregate(
    as.numeric(fish$Weight.g), list(species = fish$Species_LF), mean
  )
  names(stage)[[2L]] <- "species_mean"
  output <- merge(
    output, year_stage, by = c("year", "species"),
    all.x = TRUE, sort = FALSE
  )
  output <- merge(output, stage, by = "species", all.x = TRUE, sort = FALSE)

  output$weight_source <- ifelse(
    !is.na(output$w_bar),
    "station-year-stage first-three-pass mean",
    ifelse(
      !is.na(output$year_species_mean),
      "year-stage first-three-pass fallback",
      "stage first-three-pass fallback"
    )
  )
  output$w_bar <- ifelse(
    !is.na(output$w_bar), output$w_bar,
    ifelse(
      !is.na(output$year_species_mean),
      output$year_species_mean, output$species_mean
    )
  )
  output$n_fish[is.na(output$n_fish)] <- 0L
  output <- output[order(output$unit_idx), ]
  rownames(output) <- NULL
  if (any(!is.finite(output$w_bar))) {
    stop("A GC frame row has no supported corrected weight.", call. = FALSE)
  }
  output
}

# Keep only combinations observed in the unbalanced retained frame.
group_keys <- function(frame) {
  keys <- unique(frame[c("year", "hab_type", "species")])
  keys[
    order(
      keys$year, match(keys$hab_type, habitats),
      match(keys$species, life_stages)
    ),
    , drop = FALSE
  ]
}

group_draws <- function(draws, frame, keys) {
  sapply(seq_len(nrow(keys)), function(i) {
    selected <- frame$year == keys$year[[i]] &
      frame$hab_type == keys$hab_type[[i]] &
      frame$species == keys$species[[i]]
    rowMeans(draws[, selected, drop = FALSE])
  })
}

quantile_table <- function(draws, keys, units) {
  do.call(rbind, lapply(seq_len(ncol(draws)), function(i) {
    cbind(
      keys[i, , drop = FALSE], posterior_quantiles(draws[, i]),
      rhat = NA_real_, ess = NA_real_, units = units
    )
  }))
}

# Preserve draw-wise alternative-minus-MC-Run differences and percentages.
# The warning is strictly median(reference) < 0.1; missing combinations skip.
biomass_contrasts <- function(biomass_group_draws, keys) {
  rows <- list()
  for (year in years) {
    for (species in life_stages) {
      for (habitat in c("MC-Riffle", "SC-Run")) {
        reference <- which(
          keys$year == year & keys$species == species &
            keys$hab_type == "MC-Run"
        )
        alternative <- which(
          keys$year == year & keys$species == species &
            keys$hab_type == habitat
        )
        if (!length(reference) || !length(alternative)) next
        difference <- biomass_group_draws[, alternative] -
          biomass_group_draws[, reference]
        percentage <- 100 * difference / biomass_group_draws[, reference]
        rows[[length(rows) + 1L]] <- cbind(
          data.frame(
            year = year, species = species,
            habitat_contrast = paste0(habitat, " vs MC-Run")
          ),
          posterior_summary(difference),
          percentage_median = median(percentage),
          denominator_median = median(biomass_group_draws[, reference]),
          small_denominator_warning =
            median(biomass_group_draws[, reference]) < 0.1
        )
      }
    }
  }
  do.call(rbind, rows)
}

write_summary_csv <- function(table, path) {
  if (!is.null(summary_config)) {
    target <- normalizePath(path, winslash = "/", mustWork = FALSE)
    approved <- normalizePath(
      file.path(output_directory, product_files),
      winslash = "/", mustWork = FALSE
    )
    if (!target %in% approved) {
      stop("GC summary write is outside the explicit product plan.",
           call. = FALSE)
    }
  }
  old_digits <- getOption("digits")
  on.exit(options(digits = old_digits), add = TRUE)
  options(digits = 17)
  utils::write.csv(table, path, row.names = FALSE, na = "NA", quote = TRUE)
  if (!is.null(summary_config) && is.function(summary_config$write_receipt)) {
    summary_config$write_receipt(
      normalizePath(path, winslash = "/", mustWork = TRUE)
    )
  }
  invisible(path)
}

# Read accepted data and the primary fit -------------------------------------

individual_data <- utils::read.csv(
  individual_path, stringsAsFactors = FALSE, check.names = FALSE
)
required_weight_columns <- c("Sweep", "Weight.g", "Year", "Station",
                             "Species_LF")
if (length(setdiff(required_weight_columns, names(individual_data)))) {
  stop("Corrected GC data lack required weight columns.", call. = FALSE)
}

primary_fit <- read_summary_fit(primary_fit_path)
check_fit(primary_fit, primary_fit_id)
frame <- primary_fit$frame
required_frame_columns <- c(
  "year", "station", "station_label", "species", "hab_type", "area",
  "ntot", "prior_driven"
)
if (length(setdiff(required_frame_columns, names(frame))) ||
    !identical(sort(unique(as.integer(frame$year))), years) ||
    !identical(unique(as.character(frame$species)), life_stages) ||
    any(frame$year == 2006L)) {
  stop("The primary fit does not retain the reviewed GC frame/order.",
       call. = FALSE)
}

primary_names <- colnames(as.matrix(primary_fit$samples[[1L]]))
primary_effect_nodes <- primary_names[
  grepl("^(mu_beta_hab\\[[23],|beta_hab_year\\[[0-9]+,[23],)",
        primary_names)
]
primary_other_nodes <- primary_names[
  grepl("^(p_mean|mu_p|sigma_p|psi|psi_diff)(\\[|$)", primary_names)
]
primary_density_draws <- bind_selected_draws(
  primary_fit$samples, density_nodes(nrow(frame)), primary_fit_id
)
primary_effect_draws <- bind_selected_draws(
  primary_fit$samples, primary_effect_nodes, primary_fit_id
)
primary_other_draws <- bind_selected_draws(
  primary_fit$samples, primary_other_nodes, primary_fit_id
)
rm(primary_fit)

# Calculate primary density, weights, biomass, and contrasts -----------------

station_metadata <- frame[c(
  "year", "station", "station_label", "species", "hab_type", "area",
  "ntot", "prior_driven"
)]
station_metadata$unit_idx <- seq_len(nrow(frame))
station_metadata <- station_metadata[
  c("unit_idx", setdiff(names(station_metadata), "unit_idx"))
]
density_station <- summarise_columns(
  primary_density_draws, density_nodes(nrow(frame)), station_metadata
)
density_station$rhat <- NA_real_
density_station$ess <- NA_real_

keys <- group_keys(frame)
density_group_draws <- group_draws(primary_density_draws, frame, keys)
density_group <- quantile_table(density_group_draws, keys, "fish/m2")
primary_effects <- effect_tables(primary_effect_draws, "m13c")

weights <- life_stage_weights(frame, individual_data)
# fish/m2 * g/fish * 100 gives g/100m2 before observed-station averaging.
biomass_draws <- sweep(
  primary_density_draws, 2L, weights$w_bar * 100, "*"
)
biomass_group_draws <- group_draws(biomass_draws, frame, keys)
biomass_group <- quantile_table(biomass_group_draws, keys, "g/100m2")
contrasts <- biomass_contrasts(biomass_group_draws, keys)

zero_capture <- aggregate(
  frame$ntot == 0, frame[c("year", "hab_type", "species")],
  function(x) c(n_units = length(x), n_zero = sum(x), pct_zero = 100 * mean(x))
)
zero_capture <- cbind(zero_capture[1:3], as.data.frame(zero_capture$x))
names(zero_capture)[4:6] <- c("n_units", "n_zero", "pct_zero")

# Calculate accepted sensitivity effects/parameters sequentially -------------

sensitivity_effects <- list(rbind(
  primary_effects$overall, primary_effects$annual
))
sensitivity_other <- list(other_parameter_table(primary_other_draws, "m13c"))

for (sensitivity in list(
  list(id = "m13c_psl", path = psl_fit_path),
  list(id = "m13c_zip", path = zip_fit_path),
  list(id = "m13c_zip_hab_psi", path = zip_habitat_fit_path)
)) {
  fit <- read_summary_fit(sensitivity$path)
  check_fit(fit, sensitivity$id)
  if (!isTRUE(all.equal(fit$frame, frame, check.attributes = FALSE))) {
    stop("The retained GC frame/order differs for ", sensitivity$id, ".",
         call. = FALSE)
  }
  saved_names <- colnames(as.matrix(fit$samples[[1L]]))
  effect_nodes <- saved_names[
    grepl("^(mu_beta_hab\\[[23],|beta_hab_year\\[[0-9]+,[23],)",
          saved_names)
  ]
  other_nodes <- saved_names[
    grepl("^(p_mean|mu_p|sigma_p|psi|psi_diff)(\\[|$)", saved_names)
  ]
  effect_draws <- bind_selected_draws(
    fit$samples, effect_nodes, sensitivity$id
  )
  other_draws <- bind_selected_draws(
    fit$samples, other_nodes, sensitivity$id
  )
  label <- output_labels[[sensitivity$id]]
  tables <- effect_tables(effect_draws, label)
  sensitivity_effects[[length(sensitivity_effects) + 1L]] <-
    rbind(tables$overall, tables$annual)
  sensitivity_other[[length(sensitivity_other) + 1L]] <-
    other_parameter_table(other_draws, label)
  rm(fit, effect_draws, other_draws, tables)
  gc(verbose = FALSE)
}

results <- list(
  "density_habitat_year.csv" = density_group,
  "density_station_year.csv" = density_station,
  "habitat_effects_year.csv" = primary_effects$annual,
  "life_stage_weights_corrected.csv" = weights,
  "biomass_habitat_year.csv" = biomass_group,
  "biomass_habitat_contrasts.csv" = contrasts,
  "zero_capture_by_stage_habitat_year.csv" = zero_capture,
  "retained_sensitivity_habitat_effects.csv" =
    do.call(rbind, sensitivity_effects),
  "retained_sensitivity_other_parameters.csv" =
    do.call(rbind, sensitivity_other)
)

# Write only the nine known GC outputs ---------------------------------------

if (!dir.exists(output_directory) &&
    !dir.create(output_directory, recursive = TRUE)) {
  stop("Could not create the GC output directory.", call. = FALSE)
}
for (filename in product_files) {
  write_summary_csv(results[[filename]], file.path(output_directory, filename))
}

message("Lean GC workflow wrote 9 tables to ", output_directory, ".")
invisible(results)
