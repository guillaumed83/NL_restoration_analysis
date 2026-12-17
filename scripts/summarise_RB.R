# Lean Rose Blanche summary pilot
#
# Run from the restoration-analysis project root with either:
#   source("scripts/summarise_RB.R")
#   Rscript --vanilla scripts/summarise_RB.R
#
# The script reads the accepted data and fits, performs the scientific
# calculation in a visible sequence, and writes only its 13 named CSV products.

# Inputs, outputs, packages, and scientific constants ------------------------

individual_path <- "data/corrected/RB/RB_individual_LF.csv"
primary_fit_path <- "fits/RB/fit_M13c.rds"
zip_fit_path <- "fits/RB/fit_m13c_zip.rds"
zip_treatment_fit_path <- "fits/RB/fit_m13c_zip_trt_psi.rds"
output_directory <- "outputs/RB"

years <- c(2000L, 2001L, 2002L, 2015L)
life_stages <- c("AS", "ASYOY", "BT", "BTYOY")
fit_ids <- c("M13c", "m13c_zip", "m13c_zip_trt_psi")
output_labels <- c(
  M13c = "m13c",
  m13c_zip = "m13c_zip",
  m13c_zip_trt_psi = "m13c_zip_trt_psi"
)
replacement_threshold_g_100m2 <- 239.4

product_files <- c(
  "density_treatment_year.csv",
  "density_station_year.csv",
  "treatment_effects_year.csv",
  "life_stage_weights_corrected.csv",
  "biomass_treatment_year.csv",
  "biomass_treatment_contrasts.csv",
  "total_biomass_treatment_year.csv",
  "biomass_station_year.csv",
  "total_biomass_station_year.csv",
  "replacement_capacity.csv",
  "zero_capture_station_years.csv",
  "retained_sensitivity_treatment_effects.csv",
  "retained_sensitivity_other_parameters.csv"
)

# Spec 15 explicit candidate/output injection. Accepted defaults and ordinary
# source/Rscript execution remain unchanged when the option is absent.
summary_config <- getOption("restoration.spec15.summary_config", NULL)
summary_fit_ids <- c("M13c", "m13c_zip", "m13c_zip_trt_psi")
if (!is.null(summary_config)) {
  if (!is.list(summary_config) || !identical(summary_config$study, "RB") ||
      !isTRUE(summary_config$boundary_validated) ||
      is.null(summary_config$fit_map) ||
      !identical(sort(names(summary_config$fit_map)), sort(summary_fit_ids)) ||
      anyDuplicated(names(summary_config$fit_map)) ||
      length(summary_config$output_directory) != 1L ||
      !nzchar(summary_config$output_directory)) {
    stop("Invalid explicit RB summary configuration.", call. = FALSE)
  }
  candidate_paths <- vapply(
    summary_config$fit_map, normalizePath, character(1L),
    winslash = "/", mustWork = TRUE
  )
  if (anyDuplicated(candidate_paths)) {
    stop("RB candidate paths must be unique.", call. = FALSE)
  }
  candidate_root <- normalizePath(
    summary_config$candidate_root, winslash = "/", mustWork = TRUE
  )
  if (!all(startsWith(tolower(candidate_paths),
                      paste0(tolower(candidate_root), "/")))) {
    stop("RB candidates are outside the validated smoke-candidate root.",
         call. = FALSE)
  }
  output_directory <- normalizePath(
    summary_config$output_directory, winslash = "/", mustWork = FALSE
  )
  expected_output <- normalizePath(file.path(
    summary_config$summary_root, summary_config$batch,
    summary_config$summary_attempt, "RB"
  ), winslash = "/", mustWork = FALSE)
  expected_products <- normalizePath(
    file.path(expected_output, product_files), winslash = "/", mustWork = FALSE
  )
  if (!identical(tolower(output_directory), tolower(expected_output)) ||
      !setequal(tolower(summary_config$planned_products),
                tolower(expected_products))) {
    stop("RB output/product plan is not the validated isolated boundary.",
         call. = FALSE)
  }
  if (file.exists(output_directory) || dir.exists(output_directory)) {
    stop("Explicit RB output directory must be unused.", call. = FALSE)
  }
  primary_fit_path <- candidate_paths[["M13c"]]
  zip_fit_path <- candidate_paths[["m13c_zip"]]
  zip_treatment_fit_path <- candidate_paths[["m13c_zip_trt_psi"]]
}

read_summary_fit <- function(path) {
  normalized <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (!is.null(summary_config) && !normalized %in% candidate_paths) {
    stop("RB summary fit read is outside the explicit candidate map.",
         call. = FALSE)
  }
  fit <- readRDS(normalized)
  if (!is.null(summary_config) && is.function(summary_config$read_receipt)) {
    summary_config$read_receipt(normalized)
  }
  fit
}

if (!requireNamespace("coda", quietly = TRUE)) {
  stop("The coda package is required to read the accepted posterior chains.",
       call. = FALSE)
}

# Small scientific helpers ---------------------------------------------------

density_nodes <- function(n_rows) paste0("d[", seq_len(n_rows), "]")

treatment_nodes <- function() {
  metadata <- expand.grid(
    year = years, species = life_stages,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  paste0(
    "beta_year[", match(metadata$year, years), ",",
    match(metadata$species, life_stages), "]"
  )
}

# Retain chain order and within-chain draw order. Missing nodes would silently
# break the mapping between model quantities and rows, so they are fatal.
bind_selected_draws <- function(samples, nodes, model) {
  chain_names <- lapply(samples, function(chain) colnames(as.matrix(chain)))
  if (any(!vapply(chain_names, function(x) all(nodes %in% x), logical(1L)))) {
    stop("Required posterior nodes are missing from ", model, ".", call. = FALSE)
  }
  do.call(rbind, lapply(samples, function(chain) {
    as.matrix(chain)[, nodes, drop = FALSE]
  }))
}

# This short check protects model identity and the retained 160-row mapping.
# It does not repeat authority-register or hash verification.
check_fit <- function(fit, expected_model) {
  if (!is.list(fit) || !isTRUE(fit$completed) ||
      !identical(fit$study, "RB") ||
      !identical(fit$model_id, expected_model) ||
      !inherits(fit$samples, "mcmc.list") ||
      !is.data.frame(fit$frame) || nrow(fit$frame) != 160L) {
    stop("Accepted fit identity or structure is wrong for ", expected_model,
         ".", call. = FALSE)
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

posterior_summary <- function(draws,
                              probability_name =
                                "posterior_probability_positive") {
  output <- posterior_quantiles(draws)
  output[[probability_name]] <- mean(draws > 0)
  output
}

summarise_columns <- function(draws, nodes, metadata = NULL,
                              probability_name =
                                "posterior_probability_positive") {
  output <- do.call(rbind, lapply(nodes, function(node) {
    posterior_summary(draws[, node], probability_name)
  }))
  rownames(output) <- NULL
  if (is.null(metadata)) {
    data.frame(param = nodes, output, check.names = FALSE)
  } else {
    cbind(metadata, output)
  }
}

# Corrected weights use finite positive fish from sweeps 1-3. A missing mean
# becomes zero only in a retained zero-catch cell; otherwise it is an error.
life_stage_weights <- function(frame, individual_data) {
  fish <- individual_data[
    as.integer(individual_data$Sweep) %in% 1:3 &
      is.finite(as.numeric(individual_data$Weight.g)) &
      as.numeric(individual_data$Weight.g) > 0,
    , drop = FALSE
  ]
  means <- aggregate(
    as.numeric(fish$Weight.g),
    list(
      year = as.integer(fish$Year),
      station = as.character(fish$Station),
      species = fish$Species_LF
    ),
    mean
  )
  names(means)[[4L]] <- "w_bar"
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
  counts <- aggregate(
    as.numeric(fish$Weight.g),
    list(
      year = as.integer(fish$Year),
      station = as.character(fish$Station),
      species = fish$Species_LF
    ),
    length
  )
  names(counts)[[4L]] <- "n_fish"
  weights <- merge(
    merge(means, deviations, by = c("year", "station", "species"),
          all = TRUE),
    counts, by = c("year", "station", "species"), all = TRUE
  )
  keys <- frame[c("year", "station", "species")]
  keys$unit_idx <- seq_len(nrow(keys))
  output <- merge(
    keys, weights, by = c("year", "station", "species"),
    all.x = TRUE, sort = FALSE
  )
  output <- output[order(output$unit_idx), , drop = FALSE]
  output$weight_source <- ifelse(
    !is.na(output$w_bar),
    "corrected station-year-stage first-three-pass mean",
    "zero catch: biomass fixed to zero"
  )
  output$w_bar[is.na(output$w_bar) & frame$ntot == 0] <- 0
  output$n_fish[is.na(output$n_fish)] <- 0L
  output <- output[order(output$unit_idx), , drop = FALSE]
  rownames(output) <- NULL
  if (any(!is.finite(output$w_bar))) {
    stop("A nonzero-catch frame row has no corrected weight.", call. = FALSE)
  }
  output
}

group_keys <- function(frame) {
  keys <- unique(frame[c("year", "species", "treat", "group_label")])
  keys[order(keys$year, match(keys$species, life_stages), keys$treat), ,
       drop = FALSE]
}

# Station values are averaged within year, life stage, and treatment on every
# draw. Posterior summaries are deliberately calculated afterwards.
group_mean_draws <- function(draws, frame, keys) {
  output <- sapply(seq_len(nrow(keys)), function(i) {
    selected <- frame$year == keys$year[[i]] &
      frame$species == keys$species[[i]] &
      frame$treat == keys$treat[[i]]
    rowMeans(draws[, selected, drop = FALSE])
  })
  colnames(output) <- NULL
  output
}

group_table <- function(draws, keys, units) {
  do.call(rbind, lapply(seq_len(ncol(draws)), function(i) {
    cbind(
      keys[i, , drop = FALSE], model = "m13c", units = units,
      posterior_summary(draws[, i])
    )
  }))
}

treatment_effect_table <- function(draws, model_label) {
  metadata <- expand.grid(
    year = years, species = life_stages,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  nodes <- treatment_nodes()
  metadata$model <- model_label
  metadata$contrast <- "Treatment - Control"
  metadata$scale <- "log_density"
  metadata$units <- "log ratio"
  summarise_columns(draws, nodes, metadata)
}

other_parameter_table <- function(draws, model_label) {
  nodes <- colnames(draws)
  output <- summarise_columns(draws, nodes)
  output$model <- model_label
  output$response <- "other direct parameter"
  output$species <- NA_character_
  output$group <- NA_character_
  output$contrast <- NA_character_
  psi_diff <- startsWith(output$param, "psi_diff[")
  if (any(psi_diff)) {
    indexes <- as.integer(sub(
      "^psi_diff\\[([0-9]+)\\]$", "\\1", output$param[psi_diff]
    ))
    output$response[psi_diff] <- "occupancy treatment difference"
    output$species[psi_diff] <- life_stages[indexes]
    output$contrast[psi_diff] <- "Treatment - Control"
  }
  psi <- startsWith(output$param, "psi[")
  output$response[psi] <- "occupancy probability"
  output
}

# The four life stages are summed within each station and draw before stations
# are averaged within treatment groups.
total_station_draws <- function(biomass_draws, frame) {
  keys <- unique(frame[c("year", "station", "treat", "group_label")])
  keys <- keys[order(keys$year, as.integer(keys$station)), , drop = FALSE]
  draws <- sapply(seq_len(nrow(keys)), function(i) {
    selected <- frame$year == keys$year[[i]] &
      frame$station == keys$station[[i]]
    rowSums(biomass_draws[, selected, drop = FALSE])
  })
  list(keys = keys, draws = draws)
}

total_group_draws <- function(station_totals) {
  keys <- unique(station_totals$keys[c("year", "treat", "group_label")])
  keys <- keys[order(keys$year, keys$treat), , drop = FALSE]
  draws <- sapply(seq_len(nrow(keys)), function(i) {
    selected <- station_totals$keys$year == keys$year[[i]] &
      station_totals$keys$treat == keys$treat[[i]]
    rowMeans(station_totals$draws[, selected, drop = FALSE])
  })
  list(keys = keys, draws = draws)
}

total_table <- function(draws, keys) {
  do.call(rbind, lapply(seq_len(ncol(draws)), function(i) {
    cbind(
      keys[i, , drop = FALSE], posterior_summary(draws[, i]),
      units = "g/100m2",
      p_above = mean(draws[, i] > replacement_threshold_g_100m2)
    )
  }))
}

zero_capture_table <- function(frame) {
  zero <- aggregate(
    frame$ntot == 0,
    list(
      year = frame$year, species = frame$species,
      group_label = frame$group_label
    ),
    function(x) c(
      n_units = length(x), n_zero = sum(x), percent_zero = 100 * mean(x)
    )
  )
  output <- cbind(zero[1:3], as.data.frame(zero$x))
  names(output)[4:6] <- c("n_units", "n_zero", "percent_zero")
  output
}

# Scope the precision option to one ordinary CSV write and restore it even if
# writing fails. Only the 13 named pilot files are ever replaced.
write_summary_csv <- function(table, path) {
  if (!is.null(summary_config)) {
    target <- normalizePath(path, winslash = "/", mustWork = FALSE)
    approved <- normalizePath(
      file.path(output_directory, product_files),
      winslash = "/", mustWork = FALSE
    )
    if (!target %in% approved) {
      stop("RB summary write is outside the explicit product plan.",
           call. = FALSE)
    }
  }
  old_digits <- getOption("digits")
  on.exit(options(digits = old_digits), add = TRUE)
  options(digits = 17)
  utils::write.csv(
    table, path, row.names = FALSE, na = "NA", quote = TRUE
  )
  if (!is.null(summary_config) && is.function(summary_config$write_receipt)) {
    summary_config$write_receipt(
      normalizePath(path, winslash = "/", mustWork = TRUE)
    )
  }
  invisible(path)
}

# Read the accepted data and fits --------------------------------------------

individual_data <- utils::read.csv(
  individual_path, stringsAsFactors = FALSE, check.names = FALSE
)
required_weight_columns <- c("Sweep", "Weight.g", "Year", "Station",
                             "Species_LF")
if (length(setdiff(required_weight_columns, names(individual_data)))) {
  stop("The corrected individual file lacks required weight columns.",
       call. = FALSE)
}

primary_fit <- read_summary_fit(primary_fit_path)
check_fit(primary_fit, "M13c")
frame <- primary_fit$frame
required_frame_columns <- c(
  "station", "year", "species", "group_label", "treat", "ntot",
  "prior_driven"
)
if (length(setdiff(required_frame_columns, names(frame))) ||
    !identical(sort(unique(as.integer(frame$year))), years) ||
    !identical(unique(as.character(frame$species)), life_stages) ||
    !identical(sort(unique(as.integer(frame$treat))), 0:1)) {
  stop("The primary fit does not retain the reviewed RB frame/order.",
       call. = FALSE)
}

primary_density_draws <- bind_selected_draws(
  primary_fit$samples, density_nodes(nrow(frame)), "M13c"
)
primary_treatment_draws <- bind_selected_draws(
  primary_fit$samples, treatment_nodes(), "M13c"
)
primary_names <- colnames(as.matrix(primary_fit$samples[[1L]]))
primary_other_nodes <- primary_names[
  grepl("^(p_mean|mu_p|sigma_p|psi|psi_diff)(\\[|$)", primary_names)
]
primary_other_draws <- bind_selected_draws(
  primary_fit$samples, primary_other_nodes, "M13c"
)
rm(primary_fit)

# Calculate primary density, corrected weights, and biomass ------------------

station_metadata <- frame[
  c("station", "year", "species", "group_label", "treat", "ntot",
    "prior_driven")
]
station_metadata$unit_idx <- seq_len(nrow(frame))
station_metadata$model <- "m13c"
station_metadata$units <- "fish/m2"
density_station <- summarise_columns(
  primary_density_draws, density_nodes(nrow(frame)), station_metadata
)

keys <- group_keys(frame)
density_group_draws <- group_mean_draws(primary_density_draws, frame, keys)
density_group <- group_table(density_group_draws, keys, "fish/m2")
primary_effects <- treatment_effect_table(primary_treatment_draws, "m13c")

weights <- life_stage_weights(frame, individual_data)

# Density is fish/m2. Multiplying each draw by g/fish and 100 gives g/100m2.
biomass_draws <- sweep(
  primary_density_draws, 2L, weights$w_bar * 100, "*"
)
biomass_station_metadata <- cbind(
  frame[c("station", "year", "species", "group_label", "treat")],
  weights[c("w_bar", "w_sd", "n_fish", "weight_source")]
)
biomass_station_metadata$units <- "g/100m2"
biomass_station <- summarise_columns(
  biomass_draws, colnames(biomass_draws), biomass_station_metadata
)
biomass_group_draws <- group_mean_draws(biomass_draws, frame, keys)
biomass_group <- group_table(biomass_group_draws, keys, "g/100m2")

# Treatment-minus-Control contrasts are formed draw by draw.
contrast_keys <- unique(keys[c("year", "species")])
contrast_draws <- sapply(seq_len(nrow(contrast_keys)), function(i) {
  biomass_group_draws[
    , keys$year == contrast_keys$year[[i]] &
      keys$species == contrast_keys$species[[i]] & keys$treat == 1L
  ] -
    biomass_group_draws[
      , keys$year == contrast_keys$year[[i]] &
        keys$species == contrast_keys$species[[i]] & keys$treat == 0L
    ]
})
biomass_contrasts <- do.call(rbind, lapply(
  seq_len(ncol(contrast_draws)), function(i) {
    cbind(
      contrast_keys[i, , drop = FALSE],
      contrast = "Treatment - Control", units = "g/100m2",
      posterior_summary(contrast_draws[, i])
    )
  }
))

station_totals <- total_station_draws(biomass_draws, frame)
total_station <- total_table(station_totals$draws, station_totals$keys)
group_totals <- total_group_draws(station_totals)
total_group <- total_table(group_totals$draws, group_totals$keys)

# Replacement capacity is the Treatment total only. Exceedance is strict and
# the ratio is the retained posterior median divided by 239.4 g/100m2.
replacement_capacity <- total_group[
  total_group$treat == 1L,
  c("year", "group_label", "q2.5", "q25", "q50", "q75", "q97.5",
    "p_above"),
  drop = FALSE
]
replacement_capacity$replacement_threshold_g_100m2 <-
  replacement_threshold_g_100m2
replacement_capacity$capacity_ratio_median <-
  replacement_capacity$q50 / replacement_threshold_g_100m2
rownames(replacement_capacity) <- NULL

zero_capture <- zero_capture_table(frame)

# Calculate accepted sensitivity summaries sequentially ----------------------

sensitivity_effects <- list(
  treatment_effect_table(primary_treatment_draws, output_labels[["M13c"]])
)
sensitivity_other <- list(
  other_parameter_table(primary_other_draws, output_labels[["M13c"]])
)

for (sensitivity in list(
  list(id = "m13c_zip", path = zip_fit_path),
  list(id = "m13c_zip_trt_psi", path = zip_treatment_fit_path)
)) {
  fit <- read_summary_fit(sensitivity$path)
  check_fit(fit, sensitivity$id)
  if (!isTRUE(all.equal(fit$frame, frame, check.attributes = FALSE))) {
    stop("The retained frame/order differs for ", sensitivity$id, ".",
         call. = FALSE)
  }
  effect_draws <- bind_selected_draws(
    fit$samples, treatment_nodes(), sensitivity$id
  )
  saved_names <- colnames(as.matrix(fit$samples[[1L]]))
  other_nodes <- saved_names[
    grepl("^(p_mean|mu_p|sigma_p|psi|psi_diff)(\\[|$)", saved_names)
  ]
  other_draws <- bind_selected_draws(fit$samples, other_nodes, sensitivity$id)
  label <- output_labels[[sensitivity$id]]
  sensitivity_effects[[length(sensitivity_effects) + 1L]] <-
    treatment_effect_table(effect_draws, label)
  sensitivity_other[[length(sensitivity_other) + 1L]] <-
    other_parameter_table(other_draws, label)
  rm(fit, effect_draws, other_draws)
  gc(verbose = FALSE)
}

results <- list(
  "density_treatment_year.csv" = density_group,
  "density_station_year.csv" = density_station,
  "treatment_effects_year.csv" = primary_effects,
  "life_stage_weights_corrected.csv" = weights,
  "biomass_treatment_year.csv" = biomass_group,
  "biomass_treatment_contrasts.csv" = biomass_contrasts,
  "total_biomass_treatment_year.csv" = total_group,
  "biomass_station_year.csv" = biomass_station,
  "total_biomass_station_year.csv" = total_station,
  "replacement_capacity.csv" = replacement_capacity,
  "zero_capture_station_years.csv" = zero_capture,
  "retained_sensitivity_treatment_effects.csv" =
    do.call(rbind, sensitivity_effects),
  "retained_sensitivity_other_parameters.csv" =
    do.call(rbind, sensitivity_other)
)

# Write the 13 pilot tables ---------------------------------------------------

if (!dir.exists(output_directory) &&
    !dir.create(output_directory, recursive = TRUE)) {
  stop("Could not create the RB pilot output directory.", call. = FALSE)
}
for (filename in product_files) {
  write_summary_csv(results[[filename]], file.path(output_directory, filename))
}

message("Lean RB pilot wrote 13 tables to ", output_directory, ".")
invisible(results)
