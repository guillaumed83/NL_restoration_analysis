# Lean Pamehac Brook summary workflow
#
# Run from the project root with source("scripts/summarise_PB.R") or
# Rscript --vanilla scripts/summarise_PB.R. The primary fit's retained frame
# supplies the scientific row/index mapping; no model frame is rebuilt.

# Inputs, output, and scientific constants -----------------------------------

individual_path <- "data/corrected/PB/PB_individual_LF.csv"
primary_fit_path <- "fits/PB/fit_M12_did_restoration.rds"
psl_fit_path <- "fits/PB/fit_M12_psl_did_restoration.rds"
zip_fit_path <- "fits/PB/fit_M12_zip_did_restoration.rds"
zip_treatment_fit_path <-
  "fits/PB/fit_M12_zip_trt_psi_did_restoration.rds"
output_directory <- "outputs/PB"

years <- c(1990L, 1991L, 1992L, 1996L, 2016L)
life_stages <- c("AS", "ASYOY", "BT", "BTYOY")
primary_model <- "M12_did_restoration"
models <- c(
  primary_model,
  "M12_psl_did_restoration",
  "M12_zip_did_restoration",
  "M12_zip_trt_psi_did_restoration"
)
product_files <- c(
  "density_group.csv",
  "density_station.csv",
  "did_contrasts.csv",
  "biomass_group.csv",
  "biomass_total_group.csv",
  "potential_production.csv",
  "zero_capture_station_years.csv",
  "retained_sensitivity_effects.csv"
)

# Spec 15 may supply an explicit, fully validated candidate map and an unused
# isolated output directory. With no option set, ordinary source/Rscript
# behavior and every accepted default above are unchanged.
summary_config <- getOption("restoration.spec15.summary_config", NULL)
if (!is.null(summary_config)) {
  if (!is.list(summary_config) || !identical(summary_config$study, "PB") ||
      !isTRUE(summary_config$boundary_validated) ||
      is.null(summary_config$fit_map) ||
      !identical(sort(names(summary_config$fit_map)), sort(models)) ||
      anyDuplicated(names(summary_config$fit_map)) ||
      length(summary_config$output_directory) != 1L ||
      !nzchar(summary_config$output_directory)) {
    stop("Invalid explicit PB summary configuration.", call. = FALSE)
  }
  candidate_paths <- vapply(
    summary_config$fit_map, normalizePath, character(1L),
    winslash = "/", mustWork = TRUE
  )
  if (anyDuplicated(candidate_paths)) {
    stop("PB candidate paths must be unique.", call. = FALSE)
  }
  candidate_root <- normalizePath(
    summary_config$candidate_root, winslash = "/", mustWork = TRUE
  )
  if (!all(startsWith(tolower(candidate_paths),
                      paste0(tolower(candidate_root), "/")))) {
    stop("PB candidates are outside the validated smoke-candidate root.",
         call. = FALSE)
  }
  output_directory <- normalizePath(
    summary_config$output_directory, winslash = "/", mustWork = FALSE
  )
  expected_output <- normalizePath(file.path(
    summary_config$summary_root, summary_config$batch,
    summary_config$summary_attempt, "PB"
  ), winslash = "/", mustWork = FALSE)
  expected_products <- normalizePath(
    file.path(expected_output, product_files), winslash = "/", mustWork = FALSE
  )
  if (!identical(tolower(output_directory), tolower(expected_output)) ||
      !setequal(tolower(summary_config$planned_products),
                tolower(expected_products))) {
    stop("PB output/product plan is not the validated isolated boundary.",
         call. = FALSE)
  }
  if (file.exists(output_directory) || dir.exists(output_directory)) {
    stop("Explicit PB output directory must be unused.", call. = FALSE)
  }
  primary_fit_path <- candidate_paths[["M12_did_restoration"]]
  psl_fit_path <- candidate_paths[["M12_psl_did_restoration"]]
  zip_fit_path <- candidate_paths[["M12_zip_did_restoration"]]
  zip_treatment_fit_path <-
    candidate_paths[["M12_zip_trt_psi_did_restoration"]]
}

read_summary_fit <- function(path) {
  normalized <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (!is.null(summary_config) && !normalized %in% candidate_paths) {
    stop("PB summary fit read is outside the explicit candidate map.",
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

required_did_nodes <- function() {
  nodes <- character()
  post_years <- years[-1L]
  for (species_index in seq_along(life_stages)) {
    for (post_index in seq_along(post_years)) {
      year <- post_years[[post_index]]
      if (species_index == 2L && year == 1992L) next
      year_index <- match(year, years)
      nodes <- c(
        nodes,
        sprintf("delta_year[%d,%d]", post_index, species_index),
        sprintf("alpha_year[%d,%d]", year_index, species_index),
        sprintf("alpha_year[1,%d]", species_index)
      )
    }
  }
  unique(nodes)
}

# Preserve chain order and within-chain draw order. Missing nodes would break
# the model-to-estimand mapping and therefore stop execution.
bind_selected_draws <- function(samples, nodes, model) {
  chain_names <- lapply(samples, function(chain) colnames(as.matrix(chain)))
  if (any(!vapply(chain_names, function(x) all(nodes %in% x), logical(1L)))) {
    stop("Required posterior nodes are missing from ", model, ".", call. = FALSE)
  }
  do.call(rbind, lapply(samples, function(chain) {
    as.matrix(chain)[, nodes, drop = FALSE]
  }))
}

check_fit <- function(fit, expected_model) {
  if (!is.list(fit) || !isTRUE(fit$completed) || fit$study != "PB" ||
      !identical(fit$model_id, expected_model) ||
      !inherits(fit$samples, "mcmc.list") ||
      !is.data.frame(fit$frame) || nrow(fit$frame) != 160L) {
    stop("Accepted PB fit identity or structure is wrong for ",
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

posterior_summary <- function(draws, probability_name = "prob_pos") {
  cbind(
    posterior_quantiles(draws),
    data.frame(
      mean = mean(draws), sd = stats::sd(draws),
      setNames(list(mean(draws > 0)), probability_name),
      check.names = FALSE
    )
  )
}

# PB weights are finite, positive fish from sweeps 1-3. ASYOY in 1992 is
# excluded. Only retained zero-catch rows may receive a zero missing weight.
mean_individual_weights <- function(frame, individual_data) {
  required <- c("Sweep", "Species_LF", "Year", "Station", "Weight.g")
  if (length(setdiff(required, names(individual_data)))) {
    stop("Corrected PB data lack required weight fields.", call. = FALSE)
  }
  keep <- as.integer(individual_data$Sweep) %in% 1:3 &
    !(individual_data$Species_LF == "ASYOY" &
        as.integer(individual_data$Year) == 1992L) &
    is.finite(as.numeric(individual_data$Weight.g)) &
    as.numeric(individual_data$Weight.g) > 0
  fish <- individual_data[keep, , drop = FALSE]
  weights <- aggregate(
    as.numeric(fish$Weight.g),
    list(
      year = as.integer(fish$Year),
      station = as.character(fish$Station),
      species = fish$Species_LF
    ),
    mean
  )
  names(weights)[[4L]] <- "w_bar"
  frame_key <- paste(frame$year, frame$station, frame$species, sep = "\r")
  weight_key <- paste(
    weights$year, weights$station, weights$species, sep = "\r"
  )
  result <- weights$w_bar[match(frame_key, weight_key)]
  result[frame$ntot == 0 & is.na(result)] <- 0
  if (anyNA(result)) {
    stop("A nonzero-catch PB frame row has no corrected weight.",
         call. = FALSE)
  }
  result
}

group_keys <- function(frame) {
  keys <- unique(frame[c("year", "species", "trt")])
  keys[order(keys$year, match(keys$species, life_stages), keys$trt), ,
       drop = FALSE]
}

# Equal-weight station means are calculated draw by draw before summaries.
group_mean_draws <- function(draws, frame, keys) {
  output <- matrix(NA_real_, nrow(draws), nrow(keys))
  for (i in seq_len(nrow(keys))) {
    selected <- frame$year == keys$year[[i]] &
      frame$species == keys$species[[i]] &
      frame$trt == keys$trt[[i]]
    output[, i] <- rowMeans(draws[, selected, drop = FALSE])
  }
  output
}

group_summary <- function(draws, keys, frame, quantity) {
  rows <- lapply(seq_len(ncol(draws)), function(i) {
    key <- keys[i, , drop = FALSE]
    selected <- frame$year == key$year & frame$species == key$species &
      frame$trt == key$trt
    cbind(
      key, n_stations = sum(selected),
      posterior_summary(draws[, i], "prob_pos"), quantity = quantity
    )
  })
  cbind(model = primary_model, do.call(rbind, rows))
}

density_station_table <- function(draws, frame) {
  summaries <- as.data.frame(t(apply(draws, 2, function(x) {
    unlist(c(
      posterior_quantiles(x), mean = mean(x), sd = stats::sd(x)
    ))
  })))
  names(summaries) <- c(
    "q2.5", "q25", "q50", "q75", "q97.5", "mean", "sd"
  )
  metadata <- frame
  metadata$trt <- metadata$treatment
  metadata$unit_idx <- seq_len(nrow(metadata))
  cbind(
    data.frame(
      model = primary_model, param = colnames(draws),
      stringsAsFactors = FALSE
    ),
    summaries,
    metadata[c(
      "year", "species", "station", "n1", "n2", "n3", "bio1", "bio2",
      "bio3", "name", "area", "ntot", "group", "prior_driven", "trt",
      "unit_idx"
    )]
  )
}

# Sum life stages within station/year on each draw before treatment-group means.
station_total_draws <- function(biomass_draws, frame) {
  keys <- unique(frame[c("year", "station", "trt")])
  keys <- keys[order(keys$year, keys$station), , drop = FALSE]
  draws <- sapply(seq_len(nrow(keys)), function(i) {
    selected <- frame$year == keys$year[[i]] &
      frame$station == keys$station[[i]]
    rowSums(biomass_draws[, selected, drop = FALSE])
  })
  list(keys = keys, draws = draws)
}

total_group_draws <- function(station_totals) {
  station_keys <- station_totals$keys
  keys <- unique(station_keys[c("year", "trt")])
  keys <- keys[order(keys$year, keys$trt), , drop = FALSE]
  draws <- sapply(seq_len(nrow(keys)), function(i) {
    selected <- station_keys$year == keys$year[[i]] &
      station_keys$trt == keys$trt[[i]]
    rowMeans(station_totals$draws[, selected, drop = FALSE])
  })
  list(keys = keys, draws = draws, station_keys = station_keys)
}

total_group_table <- function(total_groups) {
  rows <- lapply(seq_len(ncol(total_groups$draws)), function(i) {
    key <- total_groups$keys[i, , drop = FALSE]
    selected <- total_groups$station_keys$year == key$year &
      total_groups$station_keys$trt == key$trt
    cbind(
      key, n_stations = sum(selected),
      posterior_quantiles(total_groups$draws[, i]),
      mean = mean(total_groups$draws[, i]),
      sd = stats::sd(total_groups$draws[, i])
    )
  })
  cbind(model = primary_model, do.call(rbind, rows))
}

# Apply 175 above-restoration units and 542 below in 1990, 991 afterwards.
# Convert potential production to kg and form folds draw by draw versus 1990.
productive_capacity_table <- function(total_groups) {
  annual <- lapply(years, function(year) {
    above <- total_groups$draws[
      , total_groups$keys$year == year & total_groups$keys$trt == "Control"
    ]
    below <- total_groups$draws[
      , total_groups$keys$year == year & total_groups$keys$trt == "Treatment"
    ]
    below_units <- if (year == 1990L) 542 else 991
    list(
      year = year, above_units = 175, below_units = below_units,
      total_units = 175 + below_units,
      average = (above * 175 + below * below_units) / (175 + below_units),
      potential = (above * 175 + below * below_units) / 1000
    )
  })
  baseline <- annual[[1L]]$potential
  do.call(rbind, lapply(annual, function(item) {
    fold <- item$potential / baseline
    data.frame(
      model = primary_model, year = item$year,
      above_units = item$above_units, below_units = item$below_units,
      total_units = item$total_units,
      setNames(
        posterior_quantiles(item$average),
        paste0("average_biomass_", names(posterior_quantiles(item$average)))
      ),
      setNames(
        posterior_quantiles(item$potential),
        paste0("potential_kg_", names(posterior_quantiles(item$potential)))
      ),
      setNames(
        posterior_quantiles(fold),
        paste0("fold_vs_1990_", names(posterior_quantiles(fold)))
      ),
      prob_exceeds_1990 = mean(item$potential > baseline),
      check.names = FALSE
    )
  }))
}

# Annual DiD is delta_year - post-year alpha_year + 1990 alpha_year.
did_contrast_draws <- function(draws, species_index, year) {
  post_years <- years[-1L]
  post_index <- match(year, post_years)
  year_index <- match(year, years)
  if (is.na(post_index) || is.na(year_index) ||
      (species_index == 2L && year == 1992L)) {
    stop("Ineligible PB DiD life-stage/year combination.", call. = FALSE)
  }
  nodes <- c(
    sprintf("delta_year[%d,%d]", post_index, species_index),
    sprintf("alpha_year[%d,%d]", year_index, species_index),
    sprintf("alpha_year[1,%d]", species_index)
  )
  draws[, nodes[[1L]]] - draws[, nodes[[2L]]] + draws[, nodes[[3L]]]
}

mean_did_draws <- function(draws, species_index) {
  eligible_years <- years[-1L]
  if (species_index == 2L) {
    eligible_years <- eligible_years[eligible_years != 1992L]
  }
  annual <- lapply(eligible_years, function(year) {
    did_contrast_draws(draws, species_index, year)
  })
  rowMeans(do.call(cbind, annual))
}

did_table <- function(draws, model) {
  rows <- list()
  for (species_index in seq_along(life_stages)) {
    for (year in years[-1L]) {
      if (species_index == 2L && year == 1992L) next
      effect <- did_contrast_draws(draws, species_index, year)
      rows[[length(rows) + 1L]] <- cbind(
        data.frame(
          model = model, response = life_stages[[species_index]], year = year,
          contrast = "DiD contrast relative to 1990",
          stringsAsFactors = FALSE
        ),
        posterior_summary(effect, "prob_pos"),
        data.frame(n_eff = NA_real_, r_hat = NA_real_)
      )
    }
    mean_effect <- mean_did_draws(draws, species_index)
    rows[[length(rows) + 1L]] <- cbind(
      data.frame(
        model = model, response = life_stages[[species_index]],
        year = NA_integer_, contrast = "Mean DiD contrast relative to 1990",
        stringsAsFactors = FALSE
      ),
      posterior_summary(mean_effect, "prob_pos"),
      data.frame(n_eff = NA_real_, r_hat = NA_real_)
    )
  }
  do.call(rbind, rows)
}

zero_capture_table <- function(frame) {
  zero <- aggregate(
    frame$ntot == 0, frame[c("species", "trt", "year")],
    function(x) c(
      n_station_years = length(x), n_zero = sum(x),
      pct_zero = 100 * mean(x)
    )
  )
  output <- cbind(zero[1:3], as.data.frame(zero$x))
  names(output)[4:6] <- c("n_station_years", "n_zero", "pct_zero")
  output
}

write_summary_csv <- function(table, path) {
  if (!is.null(summary_config)) {
    target <- normalizePath(path, winslash = "/", mustWork = FALSE)
    approved <- normalizePath(
      file.path(output_directory, product_files),
      winslash = "/", mustWork = FALSE
    )
    if (!target %in% approved) {
      stop("PB summary write is outside the explicit product plan.",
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
primary_fit <- read_summary_fit(primary_fit_path)
check_fit(primary_fit, primary_model)
fit_frame <- primary_fit$frame
if (!identical(sort(unique(as.integer(fit_frame$year))), years) ||
    !identical(unique(as.character(fit_frame$species)), life_stages) ||
    any(fit_frame$year == 1992L & fit_frame$species == "ASYOY") ||
    length(setdiff(c("treatment", "ntot"), names(fit_frame)))) {
  stop("The primary fit does not retain the reviewed PB frame/order.",
       call. = FALSE)
}
frame <- fit_frame
frame$trt <- frame$treatment

primary_density_draws <- bind_selected_draws(
  primary_fit$samples, density_nodes(nrow(frame)), primary_model
)
primary_did_draws <- bind_selected_draws(
  primary_fit$samples, required_did_nodes(), primary_model
)
rm(primary_fit)

# Calculate primary density, biomass, productive capacity, and DiD -----------

density_station <- density_station_table(primary_density_draws, frame)
keys <- group_keys(frame)
density_group_draws <- group_mean_draws(primary_density_draws, frame, keys)
density_group <- group_summary(
  density_group_draws, keys, frame, "density_fish_per_m2"
)

mean_weights <- mean_individual_weights(frame, individual_data)
# fish/m2 * g/fish * 100 gives g/100m2 on every draw.
biomass_draws <- sweep(primary_density_draws, 2L, mean_weights * 100, "*")
biomass_group_draws <- group_mean_draws(biomass_draws, frame, keys)
biomass_group <- group_summary(
  biomass_group_draws, keys, frame, "biomass_g_per_100m2"
)
station_totals <- station_total_draws(biomass_draws, frame)
total_groups <- total_group_draws(station_totals)
biomass_total_group <- total_group_table(total_groups)
potential_production <- productive_capacity_table(total_groups)
zero_capture <- zero_capture_table(frame)
primary_did <- did_table(primary_did_draws, primary_model)

# Calculate accepted sensitivity DiD tables sequentially ---------------------

sensitivity_tables <- list(primary_did)
for (sensitivity in list(
  list(id = "M12_psl_did_restoration", path = psl_fit_path),
  list(id = "M12_zip_did_restoration", path = zip_fit_path),
  list(id = "M12_zip_trt_psi_did_restoration", path = zip_treatment_fit_path)
)) {
  fit <- read_summary_fit(sensitivity$path)
  check_fit(fit, sensitivity$id)
  if (!isTRUE(all.equal(fit$frame, fit_frame, check.attributes = FALSE))) {
    stop("The retained PB frame/order differs for ", sensitivity$id, ".",
         call. = FALSE)
  }
  draws <- bind_selected_draws(
    fit$samples, required_did_nodes(), sensitivity$id
  )
  sensitivity_tables[[length(sensitivity_tables) + 1L]] <-
    did_table(draws, sensitivity$id)
  rm(fit, draws)
  gc(verbose = FALSE)
}

results <- list(
  "density_group.csv" = density_group,
  "density_station.csv" = density_station,
  "did_contrasts.csv" = primary_did,
  "biomass_group.csv" = biomass_group,
  "biomass_total_group.csv" = biomass_total_group,
  "potential_production.csv" = potential_production,
  "zero_capture_station_years.csv" = zero_capture,
  "retained_sensitivity_effects.csv" = do.call(rbind, sensitivity_tables)
)

# Write only the eight known PB outputs --------------------------------------

if (!dir.exists(output_directory) &&
    !dir.create(output_directory, recursive = TRUE)) {
  stop("Could not create the PB output directory.", call. = FALSE)
}
for (filename in product_files) {
  write_summary_csv(results[[filename]], file.path(output_directory, filename))
}

message("Lean PB workflow wrote 8 tables to ", output_directory, ".")
invisible(results)
