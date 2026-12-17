# ============================================================
# models/m12_psl_d.R
# Sensitivity analysis: M12 with capture probability
# hyperparameters (mu_p, sigma_p, tau_p) indexed by
# species x lifestage (sl) instead of shared globally.
#
# Due-diligence check: the identical exercise at Rose Blanche
# showed no posterior separation (p_mean 0.35-0.38 across
# groups), DWAIC = +26, and worsened residuals. This script
# produces site-specific confirmation for Pamehac.
#
# The ONLY change from m12_did_restoration_d.R is the capture
# probability block. All DiD structure, density hierarchy,
# treatment deviations, and likelihood are identical.
#
# Index conventions (same as M12):
#   sl  : 1=AS 1+, 2=ASYOY 0+, 3=BT 1+, 4=BTYOY 0+
#   sp_idx[i]: species x lifestage index per unit
#
# Called standalone or sourced after data_prep_d.R.
# ============================================================

jags_m12_psl <- "
model {

  # -----------------------------------------------------------
  # Hyperpriors: capture probability (per species x lifestage)
  # -----------------------------------------------------------
  for (sl in 1:4) {
    mu_p[sl]    ~ dnorm(0, 0.001)
    sigma_p[sl] ~ dunif(0, 10)
    tau_p[sl]   <- 1 / (sigma_p[sl] * sigma_p[sl])
  }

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
  # Estimated from control-site observations only (via ctrl[i]
  # multiplier in the linear predictor below).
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
  # Observation model
  # -----------------------------------------------------------
  for (i in 1:n_units) {

    # Capture probability — hierarchical per species x lifestage
    logit_p[i] ~ dnorm(mu_p[sp_idx[i]], tau_p[sp_idx[i]])
    p[i]       <- ilogit(logit_p[i])

    log_d[i] ~ dnorm(
      log_mu_d[sp_idx[i]]
      + alpha_year[year_idx[i], sp_idx[i]] * ctrl[i]
      + delta_year[post_year_idx[i], sp_idx[i]] * treat[i] * post[i],
      tau_d[sp_idx[i]]
    )

    d[i]      <- exp(log_d[i])
    lambda[i] <- d[i] * area[i]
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

    log_d_rep[i] ~ dnorm(
      log_mu_d[sp_idx[i]]
      + alpha_year[year_idx[i], sp_idx[i]] * ctrl[i]
      + delta_year[post_year_idx[i], sp_idx[i]] * treat[i] * post[i],
      tau_d[sp_idx[i]]
    )
  }

  # Derived: mean capture probability per sl (probability scale)
  for (sl in 1:4) {
    p_mean[sl] <- ilogit(mu_p[sl])
  }
}
"

# ---- Verify sp_idx is in dat_m12 ----
if (!"sp_idx" %in% names(dat_m12)) {
  stop("sp_idx missing from dat_m12 — check data_prep_d.R")
}

# ---- Inits (overdispersed chains; mu_p and sigma_p are length-4 vectors) ----
inits_m12_psl <- list(
  list(mu_p        = rep(-0.5, 4), sigma_p = rep(0.3, 4),
       sigma_year  = rep(0.3, 4),
       sigma_delta = rep(0.3, 4),
       alpha_year  = matrix(rnorm(n_years      * 4, 0, 0.1), nrow = n_years,      ncol = 4),
       delta_year  = matrix(rnorm(n_post_years * 4, 0, 0.1), nrow = n_post_years, ncol = 4),
       logit_p     = rep(0, nrow(ef_m3)),
       log_d       = log_d_init_m3 - log(2),
       log_mu_d    = rep(-3.0, 4),
       sigma_d     = rep(1.5,  4),
       N           = ef_m3$ntot + 10L,
       .RNG.name   = "base::Wichmann-Hill",        .RNG.seed = 1),
  list(mu_p        = rep( 0.0, 4), sigma_p = rep(0.7, 4),
       sigma_year  = rep(0.7, 4),
       sigma_delta = rep(0.7, 4),
       alpha_year  = matrix(0, nrow = n_years,      ncol = 4),
       delta_year  = matrix(0, nrow = n_post_years, ncol = 4),
       logit_p     = rep(0, nrow(ef_m3)),
       log_d       = log_d_init_m3,
       log_mu_d    = rep(-2.3, 4),
       sigma_d     = rep(1.0,  4),
       N           = ef_m3$ntot + 10L,
       .RNG.name   = "base::Marsaglia-Multicarry",  .RNG.seed = 2),
  list(mu_p        = rep(+0.5, 4), sigma_p = rep(1.5, 4),
       sigma_year  = rep(1.5, 4),
       sigma_delta = rep(1.5, 4),
       alpha_year  = matrix(rnorm(n_years      * 4, 0, 0.1), nrow = n_years,      ncol = 4),
       delta_year  = matrix(rnorm(n_post_years * 4, 0, 0.1), nrow = n_post_years, ncol = 4),
       logit_p     = rep(0, nrow(ef_m3)),
       log_d       = log_d_init_m3 + log(2),
       log_mu_d    = rep(-1.6, 4),
       sigma_d     = rep(0.7,  4),
       N           = ef_m3$ntot + 10L,
       .RNG.name   = "base::Super-Duper",           .RNG.seed = 3)
)

# ---- Fit ----
cat("\nFitting M12_psl (DiD restoration: sl-indexed capture probability)...\n")

m12_psl_jags <- jags.model(
  textConnection(jags_m12_psl),
  data     = dat_m12,
  inits    = inits_m12_psl,
  n.chains = n_chains,
  n.adapt  = n_adapt,
  quiet    = FALSE
)
update(m12_psl_jags, n.iter = n_burn)

m12_psl_samples <- coda.samples(
  m12_psl_jags,
  variable.names = c(
    "N", "p", "d",
    "mu_p", "sigma_p", "p_mean",
    "log_mu_d", "sigma_d",
    "alpha_year", "sigma_year",
    "delta_year", "sigma_delta",
    "log_lik", "log_d_rep"
  ),
  n.iter = n_iter,
  thin   = n_thin
)

# ---- Labels ----
sl_labels <- c("AS 1+", "ASYOY 0+", "BT 1+", "BTYOY 0+")

# ---- Posterior summaries ----

# Abundance
m12_psl_N <- extract_cri(m12_psl_samples, "^N\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, ntot, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_psl_did_restoration",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Density
m12_psl_d <- extract_cri(m12_psl_samples, "^d\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, ntot, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_psl_did_restoration",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Capture probability — species/group populated (not NA, unlike baseline M12)
m12_psl_p <- extract_cri(m12_psl_samples, "^p\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_psl_did_restoration",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Global p — per sl extraction (mu_p, sigma_p, p_mean are now vectors)
m12_psl_global_p <- purrr::map_dfr(1:4, function(sl) {
  bind_rows(
    extract_cri(m12_psl_samples, paste0("^mu_p\\[",    sl, "\\]")),
    extract_cri(m12_psl_samples, paste0("^sigma_p\\[", sl, "\\]")),
    extract_cri(m12_psl_samples, paste0("^p_mean\\[",  sl, "\\]"))
  ) |> mutate(label = sl_labels[sl], species = sp_levels[sl])
}) |> mutate(model = "M12_psl_did_restoration")

# Log-density hyperparameters
m12_psl_hyper <- extract_cri(m12_psl_samples, "^log_mu_d\\[|^sigma_d\\[") |>
  mutate(
    model   = "M12_psl_did_restoration",
    sp_idx  = as.integer(str_extract(param, "\\d+")),
    species = sp_levels[sp_idx]
  )

# Capture probability hyperparameters per sl group
m12_psl_p_hyper <- purrr::map_dfr(1:4, function(sl) {
  bind_rows(
    extract_cri(m12_psl_samples, paste0("^mu_p\\[", sl, "\\]")),
    extract_cri(m12_psl_samples, paste0("^sigma_p\\[", sl, "\\]")),
    extract_cri(m12_psl_samples, paste0("^p_mean\\[", sl, "\\]"))
  ) |> mutate(species = sp_levels[sl], group = sl_labels[sl])
})

m12_psl_hyper <- bind_rows(m12_psl_hyper, m12_psl_p_hyper) |>
  mutate(model = "M12_psl_did_restoration")

# Control baseline year RE
year_lookup_m12_psl <- tibble(year_idx = seq_along(year_levels),
                               year     = year_levels)

m12_psl_year_re <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_psl_samples, paste0("^alpha_year\\[.*,", sl, "\\]")) |>
    mutate(
      year_idx = as.integer(str_extract(param, "(?<=\\[)\\d+")),
      label    = sl_labels[sl],
      species  = sp_levels[sl]
    ) |>
    left_join(year_lookup_m12_psl, by = "year_idx")
}) |> mutate(model = "M12_psl_did_restoration")
m12_psl_year_re <- m12_psl_year_re |> filter_excluded_year_sl()

m12_psl_sigma_year <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_psl_samples, paste0("^sigma_year\\[", sl, "\\]")) |>
    mutate(label = sl_labels[sl], species = sp_levels[sl])
}) |> mutate(model = "M12_psl_did_restoration")

# Treatment deviations: delta_year[t, sl]
post_year_lookup_psl <- tibble(
  post_year_idx = seq_along(post_year_levels),
  year          = post_year_levels
)

m12_psl_delta <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_psl_samples, paste0("^delta_year\\[.*,", sl, "\\]")) |>
    mutate(
      post_year_idx = as.integer(str_extract(param, "(?<=\\[)\\d+")),
      label         = sl_labels[sl],
      species       = sp_levels[sl]
    ) |>
    left_join(post_year_lookup_psl, by = "post_year_idx")
}) |>
  mutate(
    model           = "M12_psl_did_restoration",
    prob_pos        = NA_real_,
    interpretation  = NA_character_
  )
m12_psl_delta <- m12_psl_delta |> filter_excluded_year_sl()

# P(delta > 0) from raw MCMC draws
chains_m12_psl <- do.call(rbind, m12_psl_samples)

m12_psl_delta_contrast <- purrr::map_dfr(1:4, function(sl_idx) {
  purrr::map_dfr(seq_along(post_year_levels), function(t_idx) {
    col   <- paste0("delta_year[", t_idx, ",", sl_idx, "]")
    draws <- chains_m12_psl[, col]
    diag  <- param_diag(m12_psl_samples, col, chains_m12_psl)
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
    model = "M12_psl_did_restoration",
    interpretation = case_when(
      prob_pos > 0.95 ~ "Strong evidence of restoration increase",
      prob_pos > 0.75 ~ "Moderate evidence of restoration increase",
      prob_pos < 0.05 ~ "Strong evidence of restoration decrease",
      prob_pos < 0.25 ~ "Moderate evidence of restoration decrease",
      TRUE            ~ "No clear directional effect"
    )
  )
m12_psl_delta_contrast <- m12_psl_delta_contrast |> filter_excluded_year_sl()

m12_psl_sigma_delta <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_psl_samples, paste0("^sigma_delta\\[", sl, "\\]")) |>
    mutate(label = sl_labels[sl], species = sp_levels[sl])
}) |> mutate(model = "M12_psl_did_restoration")

m12_psl_mu_delta <- purrr::map_dfr(1:4, function(sl_idx) {
  informed_t <- seq_along(post_year_levels)
  if (exists("excluded_year_sl") && nrow(excluded_year_sl) > 0) {
    excl_years <- excluded_year_sl$year[excluded_year_sl$sl_idx == sl_idx]
    informed_t <- informed_t[!post_year_levels[informed_t] %in% excl_years]
  }
  if (length(informed_t) == 0) return(NULL)

  cols  <- paste0("delta_year[", informed_t, ",", sl_idx, "]")
  draws <- if (length(cols) == 1) chains_m12_psl[, cols]
           else rowMeans(chains_m12_psl[, cols, drop = FALSE])
  diag  <- derived_diag(m12_psl_samples,
                        function(ch) {
                          if (length(cols) == 1) ch[, cols]
                          else rowMeans(ch[, cols, drop = FALSE])
                        },
                        chains_m12_psl)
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
    model              = "M12_psl_did_restoration",
    n_post_years_used  = length(informed_t)
  )
})

# ---- Console summaries ----
cat("\n--- M12_psl control baseline year RE (log-density scale) ---\n")
print(m12_psl_year_re |>
        select(label, year, q2.5, q25, q50, q75, q97.5) |>
        arrange(label, year))

cat("\n--- M12_psl sigma_year (control baseline) ---\n")
print(m12_psl_sigma_year |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M12_psl treatment deviations delta_year (log-density scale) ---\n")
print(m12_psl_delta_contrast |>
        select(label, year, q2.5, q25, q50, q75, q97.5,
               prob_pos, interpretation) |>
        arrange(label, year))

cat("\n--- M12_psl sigma_delta (treatment deviation SD) ---\n")
print(m12_psl_sigma_delta |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M12_psl mu_delta (overall DiD treatment effect) ---\n")
print(m12_psl_mu_delta |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M12_psl: capture probability hyperparameters by species x lifestage ---\n")
m12_psl_hyper |>
  filter(grepl("mu_p|sigma_p|p_mean", param)) |>
  select(species, group, param, q2.5, q25, q50, q75, q97.5) |>
  arrange(species, param) |>
  print()

cat("M12_psl done.\n")

# Figures for M12_psl are produced in Scripts/figures_d.R (sourced from
# run_all_d.R after posthoc_did_effect_d.R, so did_effect CSV is available).
