# ============================================================
# models/m12_zip_did_restoration_d.R
# Model 12 ZIP: Zero-Inflated Poisson extension of M12
#
# Extends M12 by adding a Bernoulli occupancy indicator z[i]:
#   z[i] ~ dbern(psi[sp_idx[i]])
#   lambda[i] <- z[i] * d[i] * area[i] + 1e-6
#
# psi[sl] ~ dbeta(1, 1) — flat prior on occupancy per sl group.
# When z[i] = 0, lambda ~ 1e-6 so N[i] = 0 almost surely and
# the removal likelihood is trivially satisfied.
# log_d[i] is always drawn from the hierarchy regardless of z[i];
# data (catch > 0) pins z = 1 for occupied units.
#
# Everything else inherits from M12 unchanged: priors, linear
# predictor, removal likelihood, log_lik, log_d_rep, p_mean.
#
# Called from Scripts/run_all_d.R after m12_did_restoration_d.R.
# ============================================================

jags_m12_zip <- "
model {

  # -----------------------------------------------------------
  # Hyperpriors: capture probability (global, same as M12)
  # -----------------------------------------------------------
  mu_p    ~ dnorm(0, 0.001)
  sigma_p ~ dunif(0, 10)
  tau_p   <- 1 / (sigma_p * sigma_p)

  # -----------------------------------------------------------
  # Hyperpriors: control-site year RE variance (per sl)
  # -----------------------------------------------------------
  for (sl in 1:4) {
    sigma_year[sl] ~ dunif(0, 10)
    tau_year[sl]   <- 1 / (sigma_year[sl] * sigma_year[sl])
  }

  # -----------------------------------------------------------
  # Hyperpriors: treatment deviation variance (per sl)
  # -----------------------------------------------------------
  for (sl in 1:4) {
    sigma_delta[sl] ~ dunif(0, 10)
    tau_delta[sl]   <- 1 / (sigma_delta[sl] * sigma_delta[sl])
  }

  # -----------------------------------------------------------
  # Year random effects — control baseline
  # -----------------------------------------------------------
  for (y in 1:n_years) {
    for (sl in 1:4) {
      alpha_year[y, sl] ~ dnorm(0, tau_year[sl])
    }
  }

  # -----------------------------------------------------------
  # Treatment deviations — post-restoration years only
  # -----------------------------------------------------------
  for (t in 1:n_post_years) {
    for (sl in 1:4) {
      delta_year[t, sl] ~ dnorm(0, tau_delta[sl])
    }
  }

  # -----------------------------------------------------------
  # Log-density hyperpriors (per species x lifestage)
  # -----------------------------------------------------------
  for (sl in 1:4) {
    log_mu_d[sl] ~ dnorm(-2.3, 0.001)
    sigma_d[sl]  ~ dunif(0, 10)
    tau_d[sl]    <- 1 / (sigma_d[sl] * sigma_d[sl])
  }

  # -----------------------------------------------------------
  # Occupancy probability per species x lifestage
  # -----------------------------------------------------------
  for (sl in 1:4) {
    psi[sl] ~ dbeta(1, 1)
  }

  # -----------------------------------------------------------
  # Observation model
  # -----------------------------------------------------------
  for (i in 1:n_units) {

    # Capture probability (global hierarchical)
    logit_p[i] ~ dnorm(mu_p, tau_p)
    p[i]       <- ilogit(logit_p[i])

    # Occupancy indicator
    z[i] ~ dbern(psi[sp_idx[i]])

    # Log-density linear predictor (same as M12)
    log_d[i] ~ dnorm(
      log_mu_d[sp_idx[i]]
      + alpha_year[year_idx[i], sp_idx[i]] * ctrl[i]
      + delta_year[post_year_idx[i], sp_idx[i]] * treat[i] * post[i],
      tau_d[sp_idx[i]]
    )

    d[i]      <- exp(log_d[i])
    lambda[i] <- z[i] * d[i] * area[i] + 1e-6
    N[i]      ~ dpois(lambda[i])

    # Successive binomial removal likelihood
    C[i,1] ~ dbin(p[i], N[i])
    N_rem[i,2] <- N[i] - C[i,1]
    C[i,2] ~ dbin(p[i], N_rem[i,2])
    N_rem[i,3] <- N[i] - C[i,1] - C[i,2]
    C[i,3] ~ dbin(p[i], N_rem[i,3])

    log_lik[i] <- logdensity.bin(C[i,1], p[i], N[i]) +
                  logdensity.bin(C[i,2], p[i], N_rem[i,2]) +
                  logdensity.bin(C[i,3], p[i], N_rem[i,3])

    # Posterior predictive replicate
    log_d_rep[i] ~ dnorm(
      log_mu_d[sp_idx[i]]
      + alpha_year[year_idx[i], sp_idx[i]] * ctrl[i]
      + delta_year[post_year_idx[i], sp_idx[i]] * treat[i] * post[i],
      tau_d[sp_idx[i]]
    )
  }

  p_mean <- ilogit(mu_p)
}
"

# ---- Inits ----
# Copy M12 inits per chain; add z (data-anchored) and psi (neutral start).
# Zero-catch units start at z=0 and N=0 (lambda~1e-6 requires N~0).
inits_m12_zip <- lapply(1:n_chains, function(ch) {
  base     <- inits_m12[[ch]]
  z_init   <- as.integer(rowSums(dat_m12$C) > 0)
  base$z   <- z_init
  base$psi <- rep(0.5, 4)
  base$N[z_init == 0L] <- 0L
  base
})

# ---- Fit ----
cat("\nFitting M12_zip (ZIP + DiD restoration: psi[sl] ~ Beta(1,1))...\n")

m12_zip_jags <- jags.model(
  textConnection(jags_m12_zip),
  data     = dat_m12,
  inits    = inits_m12_zip,
  n.chains = n_chains,
  n.adapt  = n_adapt,
  quiet    = FALSE
)
update(m12_zip_jags, n.iter = n_burn)

m12_zip_samples <- coda.samples(
  m12_zip_jags,
  variable.names = c(
    "N", "p", "d",
    "mu_p", "sigma_p", "p_mean",
    "log_mu_d", "sigma_d",
    "alpha_year", "sigma_year",
    "delta_year", "sigma_delta",
    "log_lik", "log_d_rep",
    "z", "psi"
  ),
  n.iter = n_iter,
  thin   = n_thin
)

# ---- Posterior summaries ----
sl_labels <- c("AS 1+", "ASYOY 0+", "BT 1+", "BTYOY 0+")
year_lookup_m12 <- tibble(year_idx = seq_along(year_levels), year = year_levels)
post_year_lookup <- tibble(post_year_idx = seq_along(post_year_levels), year = post_year_levels)

# Abundance
m12_zip_N <- extract_cri(m12_zip_samples, "^N\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, ntot, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_zip_did_restoration",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Density
m12_zip_d <- extract_cri(m12_zip_samples, "^d\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, ntot, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_zip_did_restoration",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Capture probability
m12_zip_p <- extract_cri(m12_zip_samples, "^p\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_zip_did_restoration",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Global p
m12_zip_global_p <- bind_rows(
  extract_cri(m12_zip_samples, "^mu_p$"),
  extract_cri(m12_zip_samples, "^sigma_p$"),
  extract_cri(m12_zip_samples, "^p_mean$")
) |> mutate(model = "M12_zip_did_restoration")

# Log-density hyperparameters
m12_zip_hyper <- extract_cri(m12_zip_samples, "^log_mu_d\\[|^sigma_d\\[") |>
  mutate(
    model   = "M12_zip_did_restoration",
    sp_idx  = as.integer(str_extract(param, "\\d+")),
    species = sp_levels[sp_idx]
  )

# Control baseline year RE
m12_zip_year_re <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_zip_samples, paste0("^alpha_year\\[.*,", sl, "\\]")) |>
    mutate(
      year_idx = as.integer(str_extract(param, "(?<=\\[)\\d+")),
      label    = sl_labels[sl],
      species  = sp_levels[sl]
    ) |>
    left_join(year_lookup_m12, by = "year_idx")
}) |> mutate(model = "M12_zip_did_restoration")
m12_zip_year_re <- m12_zip_year_re |> filter_excluded_year_sl()

m12_zip_sigma_year <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_zip_samples, paste0("^sigma_year\\[", sl, "\\]")) |>
    mutate(label = sl_labels[sl], species = sp_levels[sl])
}) |> mutate(model = "M12_zip_did_restoration")

# Treatment deviations: delta_year[t, sl]
m12_zip_delta <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_zip_samples, paste0("^delta_year\\[.*,", sl, "\\]")) |>
    mutate(
      post_year_idx = as.integer(str_extract(param, "(?<=\\[)\\d+")),
      label         = sl_labels[sl],
      species       = sp_levels[sl]
    ) |>
    left_join(post_year_lookup, by = "post_year_idx")
}) |>
  mutate(
    model          = "M12_zip_did_restoration",
    prob_pos       = NA_real_,
    interpretation = NA_character_
  )
m12_zip_delta <- m12_zip_delta |> filter_excluded_year_sl()

# P(delta > 0) from raw MCMC draws
chains_m12_zip <- do.call(rbind, m12_zip_samples)

m12_zip_delta_contrast <- purrr::map_dfr(1:4, function(sl_idx) {
  purrr::map_dfr(seq_along(post_year_levels), function(t_idx) {
    col   <- paste0("delta_year[", t_idx, ",", sl_idx, "]")
    draws <- chains_m12_zip[, col]
    diag  <- param_diag(m12_zip_samples, col, chains_m12_zip)
    tibble(
      label    = sl_labels[sl_idx],
      species  = sp_levels[sl_idx],
      year     = post_year_levels[t_idx],
      q2.5     = quantile(draws, 0.025),
      q25      = quantile(draws, 0.25),
      q50      = quantile(draws, 0.5),
      q75      = quantile(draws, 0.75),
      q97.5    = quantile(draws, 0.975),
      prob_pos = mean(draws > 0),
      n_eff    = diag$n_eff,
      r_hat    = diag$r_hat
    )
  })
}) |>
  mutate(
    model = "M12_zip_did_restoration",
    interpretation = case_when(
      prob_pos > 0.95 ~ "Strong evidence of restoration increase",
      prob_pos > 0.75 ~ "Moderate evidence of restoration increase",
      prob_pos < 0.05 ~ "Strong evidence of restoration decrease",
      prob_pos < 0.25 ~ "Moderate evidence of restoration decrease",
      TRUE            ~ "No clear directional effect"
    )
  )
m12_zip_delta_contrast <- m12_zip_delta_contrast |> filter_excluded_year_sl()

m12_zip_sigma_delta <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_zip_samples, paste0("^sigma_delta\\[", sl, "\\]")) |>
    mutate(label = sl_labels[sl], species = sp_levels[sl])
}) |> mutate(model = "M12_zip_did_restoration")

m12_zip_mu_delta <- purrr::map_dfr(1:4, function(sl_idx) {
  informed_t <- seq_along(post_year_levels)
  if (exists("excluded_year_sl") && nrow(excluded_year_sl) > 0) {
    excl_years <- excluded_year_sl$year[excluded_year_sl$sl_idx == sl_idx]
    informed_t <- informed_t[!post_year_levels[informed_t] %in% excl_years]
  }
  if (length(informed_t) == 0) return(NULL)

  cols  <- paste0("delta_year[", informed_t, ",", sl_idx, "]")
  draws <- if (length(cols) == 1) chains_m12_zip[, cols]
           else rowMeans(chains_m12_zip[, cols, drop = FALSE])
  diag  <- derived_diag(m12_zip_samples,
                        function(ch) {
                          if (length(cols) == 1) ch[, cols]
                          else rowMeans(ch[, cols, drop = FALSE])
                        },
                        chains_m12_zip)
  tibble(
    param              = paste0("mu_delta[", sl_idx, "]"),
    q2.5               = quantile(draws, 0.025),
    q25                = quantile(draws, 0.25),
    q50                = quantile(draws, 0.5),
    q75                = quantile(draws, 0.75),
    q97.5              = quantile(draws, 0.975),
    n_eff              = diag$n_eff,
    r_hat              = diag$r_hat,
    label              = sl_labels[sl_idx],
    species            = sp_levels[sl_idx],
    model              = "M12_zip_did_restoration",
    n_post_years_used  = length(informed_t)
  )
})

# Occupancy posteriors
m12_zip_psi <- extract_cri(m12_zip_samples, "^psi\\[") |>
  mutate(
    sl_idx  = as.integer(str_extract(param, "\\d+")),
    label   = sl_labels[sl_idx],
    species = sp_levels[sl_idx],
    model   = "M12_zip_did_restoration"
  )

# Unit-level occupancy probability (posterior mean of binary z)
z_cols <- grep("^z\\[", colnames(chains_m12_zip), value = TRUE)
z_cols <- z_cols[order(as.integer(str_extract(z_cols, "\\d+")))]
z_prob <- colMeans(chains_m12_zip[, z_cols])

m12_zip_occ <- tibble(
  unit_idx   = seq_along(z_prob),
  p_occupied = round(z_prob, 4)
) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, ntot, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_zip_did_restoration")

# ---- Console summaries ----
cat("\n--- M12_zip control baseline year RE (log-density scale) ---\n")
print(m12_zip_year_re |>
        select(label, year, q2.5, q25, q50, q75, q97.5) |>
        arrange(label, year))

cat("\n--- M12_zip sigma_year (control baseline) ---\n")
print(m12_zip_sigma_year |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M12_zip treatment deviations delta_year (log-density scale) ---\n")
print(m12_zip_delta_contrast |>
        select(label, year, q2.5, q25, q50, q75, q97.5,
               prob_pos, interpretation) |>
        arrange(label, year))

cat("\n--- M12_zip sigma_delta (treatment deviation SD) ---\n")
print(m12_zip_sigma_delta |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M12_zip mu_delta (overall DiD treatment effect) ---\n")
print(m12_zip_mu_delta |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M12_zip occupancy psi[sl] ---\n")
print(m12_zip_psi |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M12_zip occupancy summary by species x lifestage ---\n")
m12_zip_occ |>
  group_by(species) |>
  summarise(
    n_units    = n(),
    n_zero     = sum(ntot == 0),
    mean_p_occ = round(mean(p_occupied), 3),
    min_p_occ  = round(min(p_occupied), 3),
    .groups    = "drop"
  ) |>
  print()

cat("M12_zip done.\n")
