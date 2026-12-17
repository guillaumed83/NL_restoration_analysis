# ============================================================
# models/m12_did_restoration_d.R
# Model 12: difference-in-differences restoration model
#
# Extends M11 by separating the year random effect into:
#   (1) alpha_year[y, sl]  — shared temporal trend, estimated
#       from control sites only (sites 6 and 7)
#   (2) delta_year[t, sl]  — treatment deviation above the
#       control baseline, post-restoration years only
#       (1991, 1992, 1996, 2016)
#
# Linear predictor:
#   mu[i] = log_mu_d[sl]
#         + alpha_year[year_idx[i], sl] * ctrl[i]
#         + delta_year[post_year_idx[i], sl] * treat[i] * post[i]
#
# delta_year is the primary inferential target: the restoration
# effect on log-density by year and species x lifestage, net of
# background temporal variation.
#
# Index conventions (inherited from M11 / data_prep_d.R):
#   sl  : 1=AS 1+, 2=ASYOY 0+, 3=BT 1+, 4=BTYOY 0+
#   y   : 1:n_years  (all years: 1990–2016)
#   t   : 1:n_post_years (post years only: 1991, 1992, 1996, 2016)
#
# p structure: global hierarchical mean (same as M7/M10/M11)
#
# Called from Scripts/run_all_d.R — expects objects from
# Scripts/data_prep_d.R including M12 additions.
# ============================================================

jags_m12 <- "
model {

  # -----------------------------------------------------------
  # Hyperpriors: capture probability (global, same as M11)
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
  # Estimated from control-site observations only (via ctrl[i]
  # multiplier in the linear predictor below).
  # Defined over all years so the pre-restoration baseline year
  # (1990) is included.
  # -----------------------------------------------------------
  for (y in 1:n_years) {
    for (sl in 1:4) {
      alpha_year[y, sl] ~ dnorm(0, tau_year[sl])
    }
  }

  # -----------------------------------------------------------
  # Treatment deviations — post-restoration years only
  # delta_year[t, sl]: additional log-density shift for
  # treatment sites in post-restoration year t.
  # Prior centred on 0 — no a priori directional expectation.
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

    # Capture probability (global hierarchical)
    logit_p[i] ~ dnorm(mu_p, tau_p)
    p[i]       <- ilogit(logit_p[i])

    # Log-density linear predictor:
    #   control sites contribute alpha_year (background trend)
    #   treatment sites in post years add delta_year on top
    #   treatment sites in pre years: neither term active
    #   (post[i]=0 zeros out delta_year contribution)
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

    # --- Posterior predictive replicate (stochastic, same likelihood as log_d) ---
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

# ---- Fit ----
cat("\nFitting M12 (DiD restoration: control baseline + treatment deviation)...\n")

m12_jags <- jags.model(
  textConnection(jags_m12),
  data     = dat_m12,
  inits    = inits_m12,
  n.chains = n_chains,
  n.adapt  = n_adapt,
  quiet    = FALSE
)
update(m12_jags, n.iter = n_burn)

m12_samples <- coda.samples(
  m12_jags,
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

# ---- Labels (inherited from M11) ----
sl_labels <- c("AS 1+", "ASYOY 0+", "BT 1+", "BTYOY 0+")

# ---- Posterior summaries ----

# Abundance
m12_N <- extract_cri(m12_samples, "^N\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, ntot, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_did_restoration",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Density
m12_d <- extract_cri(m12_samples, "^d\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, ntot, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_did_restoration",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Capture probability
m12_p <- extract_cri(m12_samples, "^p\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_m3 |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "M12_did_restoration",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Global p
m12_global_p <- bind_rows(
  extract_cri(m12_samples, "^mu_p$"),
  extract_cri(m12_samples, "^sigma_p$"),
  extract_cri(m12_samples, "^p_mean$")
) |> mutate(model = "M12_did_restoration")

# Log-density hyperparameters
m12_hyper <- extract_cri(m12_samples, "^log_mu_d\\[|^sigma_d\\[") |>
  mutate(
    model   = "M12_did_restoration",
    sp_idx  = as.integer(str_extract(param, "\\d+")),
    species = sp_levels[sp_idx]
  )

# Control baseline year RE
year_lookup_m12 <- tibble(year_idx = seq_along(year_levels),
                           year     = year_levels)

m12_year_re <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_samples, paste0("^alpha_year\\[.*,", sl, "\\]")) |>
    mutate(
      year_idx = as.integer(str_extract(param, "(?<=\\[)\\d+")),
      label    = sl_labels[sl],
      species  = sp_levels[sl]
    ) |>
    left_join(year_lookup_m12, by = "year_idx")
}) |> mutate(model = "M12_did_restoration")
m12_year_re <- m12_year_re |> filter_excluded_year_sl()

m12_sigma_year <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_samples, paste0("^sigma_year\\[", sl, "\\]")) |>
    mutate(label = sl_labels[sl], species = sp_levels[sl])
}) |> mutate(model = "M12_did_restoration")

# -----------------------------------------------------------
# Treatment deviations: delta_year[t, sl]
# Primary inferential target - restoration effect by post-year
# and species x lifestage, on the log-density scale.
# -----------------------------------------------------------
post_year_lookup <- tibble(
  post_year_idx = seq_along(post_year_levels),
  year          = post_year_levels
)

m12_delta <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_samples, paste0("^delta_year\\[.*,", sl, "\\]")) |>
    mutate(
      post_year_idx = as.integer(str_extract(param, "(?<=\\[)\\d+")),
      label         = sl_labels[sl],
      species       = sp_levels[sl]
    ) |>
    left_join(post_year_lookup, by = "post_year_idx")
}) |>
  mutate(
    model        = "M12_did_restoration",
    prob_pos     = NA_real_,   # filled below from raw draws
    interpretation = NA_character_
  )
m12_delta <- m12_delta |> filter_excluded_year_sl()

# ---- Compute P(delta > 0) from raw MCMC draws ----
chains_m12 <- do.call(rbind, m12_samples)

m12_delta_contrast <- purrr::map_dfr(1:4, function(sl_idx) {
  purrr::map_dfr(seq_along(post_year_levels), function(t_idx) {
    col   <- paste0("delta_year[", t_idx, ",", sl_idx, "]")
    draws <- chains_m12[, col]
    diag  <- param_diag(m12_samples, col, chains_m12)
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
    model = "M12_did_restoration",
    interpretation = case_when(
      prob_pos > 0.95 ~ "Strong evidence of restoration increase",
      prob_pos > 0.75 ~ "Moderate evidence of restoration increase",
      prob_pos < 0.05 ~ "Strong evidence of restoration decrease",
      prob_pos < 0.25 ~ "Moderate evidence of restoration decrease",
      TRUE            ~ "No clear directional effect"
    )
  )
m12_delta_contrast <- m12_delta_contrast |> filter_excluded_year_sl()

m12_sigma_delta <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m12_samples, paste0("^sigma_delta\\[", sl, "\\]")) |>
    mutate(label = sl_labels[sl], species = sp_levels[sl])
}) |> mutate(model = "M12_did_restoration")

# mu_delta: derived quantity — posterior mean of delta_year across post-restoration years.
# Not estimated inside the model; zero-centering reflects the null hypothesis of no effect.
m12_mu_delta <- purrr::map_dfr(1:4, function(sl_idx) {
  informed_t <- seq_along(post_year_levels)
  if (exists("excluded_year_sl") && nrow(excluded_year_sl) > 0) {
    excl_years <- excluded_year_sl$year[excluded_year_sl$sl_idx == sl_idx]
    informed_t <- informed_t[!post_year_levels[informed_t] %in% excl_years]
  }
  if (length(informed_t) == 0) return(NULL)

  cols  <- paste0("delta_year[", informed_t, ",", sl_idx, "]")
  draws <- if (length(cols) == 1) chains_m12[, cols]
           else rowMeans(chains_m12[, cols, drop = FALSE])
  diag  <- derived_diag(m12_samples,
                        function(ch) {
                          if (length(cols) == 1) ch[, cols]
                          else rowMeans(ch[, cols, drop = FALSE])
                        },
                        chains_m12)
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
    model              = "M12_did_restoration",
    n_post_years_used  = length(informed_t)
  )
})

# ---- Console summaries ----
cat("\n--- M12 control baseline year RE (log-density scale) ---\n")
print(m12_year_re |>
        select(label, year, q2.5, q25, q50, q75, q97.5) |>
        arrange(label, year))

cat("\n--- M12 sigma_year (control baseline) ---\n")
print(m12_sigma_year |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M12 treatment deviations delta_year (log-density scale) ---\n")
print(m12_delta_contrast |>
        select(label, year, q2.5, q25, q50, q75, q97.5,
               prob_pos, interpretation) |>
        arrange(label, year))

cat("\n--- M12 sigma_delta (treatment deviation SD) ---\n")
print(m12_sigma_delta |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M12 mu_delta (overall DiD treatment effect) ---\n")
print(m12_mu_delta |> select(label, q2.5, q25, q50, q75, q97.5))

cat("M12 done.\n")
