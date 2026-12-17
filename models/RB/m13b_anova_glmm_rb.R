# ============================================================
# models/m13b_anova_glmm_d.R
# Model 13b: Control–Impact with year-specific treatment
#             effect (flat priors, no hierarchical shrinkage).
#
# Frequentist equivalent:
#   log(d) ~ sl + treat:year + (1|year:sl)
#
# Formal model (single species, for clarity):
#   D_yt = beta_0 + beta_Ty * T_t + b_0y + eps_yt
#   b_0y ~ N(0, sigma_year^2)
#
# JAGS parameterisation:
#   log_d[i] = log_mu_d[sl]                             (beta_0)
#            + alpha_year[y, sl]                         (b_0y)
#            + beta_year[y, sl] * treat[i]               (beta_Ty)
#
#   where beta_year[y, sl] ~ N(0, 0.001)  [flat prior]
#
# Unlike M13c, there is NO hierarchical shrinkage on beta_year:
# each year x species treatment effect is estimated independently.
# This gives maximum flexibility but no borrowing of information
# across years. Compare with:
#   M13  — constant beta_sp[sl] (no year variation)
#   M13c — beta_year ~ N(mu_beta[sl], tau_beta[sl]) (shrinkage)
#
# alpha_year is estimated from ALL sites (control + treatment).
# This is appropriate for the Rose Blanche CI design (no
# before/after period). Note: with 7 treatment vs 3 control
# sites, alpha_year is weighted toward treatment-site dynamics.
#
# Index conventions (from data_prep_RB_d.R):
#   sl  : 1=AS 1+, 2=ASYOY 0+, 3=BT 1+, 4=BTYOY 0+
#   y   : 1:n_years  (2000, 2001, 2002, 2015)
#
# p structure: global hierarchical mean (same as M7/M10/M11)
#
# Called from Scripts/run_all_d.R — expects objects from
# Scripts/data_prep_RB_d.R (dat_m13, ef_raw, log_d_init, etc.)
# ============================================================

jags_m13b <- "
model {

  # -----------------------------------------------------------
  # Hyperpriors: capture probability (global hierarchical)
  # -----------------------------------------------------------
  mu_p    ~ dnorm(0, 0.001)
  sigma_p ~ dunif(0, 10)
  tau_p   <- 1 / (sigma_p * sigma_p)

  # -----------------------------------------------------------
  # Hyperpriors: year RE variance (per sl)
  # -----------------------------------------------------------
  for (sl in 1:4) {
    sigma_year[sl] ~ dunif(0, 10)
    tau_year[sl]   <- 1 / (sigma_year[sl] * sigma_year[sl])
  }

  # -----------------------------------------------------------
  # Treatment effect: year-specific, flat priors
  #   beta_year[y, sl] = year-specific log-density shift
  #                      for treatment sites (no shrinkage)
  # -----------------------------------------------------------
  for (y in 1:n_years) {
    for (sl in 1:4) {
      beta_year[y, sl] ~ dnorm(0, 0.001)
    }
  }

  # -----------------------------------------------------------
  # Year random effects (all sites — random intercept b_0y)
  # -----------------------------------------------------------
  for (y in 1:n_years) {
    for (sl in 1:4) {
      alpha_year[y, sl] ~ dnorm(0, tau_year[sl])
    }
  }

  # -----------------------------------------------------------
  # Log-density hyperpriors (per species x lifestage)
  # -----------------------------------------------------------
  for (sl in 1:4) {
    log_mu_d[sl] ~ dnorm(-2.3, 0.001)   # weakly informative ~ 0.1 fish/m2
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

    # Log-density linear predictor
    #   alpha_year : year random intercept (all sites)
    #   beta_year  : year-specific treatment shift (treatment sites only)
    log_d[i] ~ dnorm(
      log_mu_d[sl_idx[i]] +
        alpha_year[year_idx[i], sl_idx[i]] +
        beta_year[year_idx[i], sl_idx[i]] * treat[i],
      tau_d[sl_idx[i]]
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

    # Posterior predictive replicate (same linear predictor as log_d)
    log_d_rep[i] ~ dnorm(
      log_mu_d[sl_idx[i]] +
        alpha_year[year_idx[i], sl_idx[i]] +
        beta_year[year_idx[i], sl_idx[i]] * treat[i],
      tau_d[sl_idx[i]]
    )
  }

  p_mean <- ilogit(mu_p)
}
"

# ---- Inits ----
# Overdispersed across 3 chains:
#   Chain 1: low variance, half density
#   Chain 2: mid variance, nominal density
#   Chain 3: high variance, double density
# log_d_init and ef_raw are created by data_prep_RB_d.R
inits_m13b <- list(
  list(mu_p        = -0.5,
       sigma_p     = 0.3,
       sigma_year  = rep(0.3, 4),
       sigma_d     = rep(1.41, 4),
       alpha_year  = matrix(rnorm(n_years * 4, 0, 0.1), nrow = n_years, ncol = 4),
       beta_year   = matrix(rnorm(n_years * 4, 0, 0.1), nrow = n_years, ncol = 4),
       logit_p     = rep(0, nrow(ef_raw)),
       log_d       = log_d_init - log(2),
       log_mu_d    = rep(-3.0, 4),
       N           = ef_raw$ntot + 10L,
       .RNG.name   = "base::Wichmann-Hill",       .RNG.seed = 1),
  list(mu_p        =  0.0,
       sigma_p     = 0.7,
       sigma_year  = rep(0.7, 4),
       sigma_d     = rep(1.0,  4),
       alpha_year  = matrix(0, nrow = n_years, ncol = 4),
       beta_year   = matrix(0, nrow = n_years, ncol = 4),
       logit_p     = rep(0, nrow(ef_raw)),
       log_d       = log_d_init,
       log_mu_d    = rep(-2.3, 4),
       N           = ef_raw$ntot + 10L,
       .RNG.name   = "base::Marsaglia-Multicarry", .RNG.seed = 2),
  list(mu_p        = +0.5,
       sigma_p     = 1.5,
       sigma_year  = rep(1.5, 4),
       sigma_d     = rep(0.71, 4),
       alpha_year  = matrix(rnorm(n_years * 4, 0, 0.1), nrow = n_years, ncol = 4),
       beta_year   = matrix(rnorm(n_years * 4, 0, 0.1), nrow = n_years, ncol = 4),
       logit_p     = rep(0, nrow(ef_raw)),
       log_d       = log_d_init + log(2),
       log_mu_d    = rep(-1.6, 4),
       N           = ef_raw$ntot + 10L,
       .RNG.name   = "base::Super-Duper",          .RNG.seed = 3)
)

# ---- Fit ----
cat("\nFitting M13b (CI year-specific treatment, flat priors)...\n")

m13b_jags <- jags.model(
  textConnection(jags_m13b),
  data     = dat_m13,
  inits    = inits_m13b,
  n.chains = n_chains,
  n.adapt  = n_adapt,
  quiet    = FALSE
)
update(m13b_jags, n.iter = n_burn)

m13b_samples <- coda.samples(
  m13b_jags,
  variable.names = c(
    "N", "p", "d",
    "mu_p", "sigma_p", "p_mean",
    "log_mu_d", "sigma_d",
    "alpha_year", "sigma_year",
    "beta_year",
    "log_lik", "log_d_rep"
  ),
  n.iter = n_iter,
  thin   = n_thin
)

# ---- Labels ----
sl_labels <- c("AS 1+", "ASYOY 0+", "BT 1+", "BTYOY 0+")

year_lookup_m13b <- tibble(year_idx = seq_along(year_levels),
                           year     = year_levels)

# ============================================================
# Derived quantities (post-hoc from MCMC chains)
#
# Computed in R rather than inside JAGS to keep the model lean
# and allow flexible summaries (e.g., proper group-mean CrIs).
# ============================================================

chains_m13b <- as.matrix(m13b_samples)

# --- Control and treatment predicted log-density per year x sl ---
#     mu_control[y, sl]   = log_mu_d[sl] + alpha_year[y, sl]
#     mu_treatment[y, sl] = log_mu_d[sl] + alpha_year[y, sl] + beta_year[y, sl]
#     diff[y, sl]         = beta_year[y, sl]  (varies by year)

m13b_derived <- purrr::map_dfr(1:n_years, function(y) {
  purrr::map_dfr(1:4, function(sl) {
    
    log_mu_d_chain <- chains_m13b[, paste0("log_mu_d[", sl, "]")]
    alpha_chain    <- chains_m13b[, paste0("alpha_year[", y, ",", sl, "]")]
    beta_chain     <- chains_m13b[, paste0("beta_year[", y, ",", sl, "]")]
    
    mu_ctrl <- log_mu_d_chain + alpha_chain
    mu_trt  <- log_mu_d_chain + alpha_chain + beta_chain
    diff    <- beta_chain
    
    # Back-transform to density scale (fish/m^2)
    d_ctrl <- exp(mu_ctrl)
    d_trt  <- exp(mu_trt)
    
    qs <- function(x) {
      q <- unname(quantile(x, probs = c(0.025, 0.25, 0.5, 0.75, 0.975)))
      tibble(q2.5 = q[1], q25 = q[2], q50 = q[3], q75 = q[4], q97.5 = q[5])
    }
    
    bind_rows(
      qs(mu_ctrl)  |> mutate(quantity = "mu_control_log"),
      qs(mu_trt)   |> mutate(quantity = "mu_treatment_log"),
      qs(diff)     |> mutate(quantity = "diff_log"),
      qs(d_ctrl)   |> mutate(quantity = "mu_control_density"),
      qs(d_trt)    |> mutate(quantity = "mu_treatment_density"),
      qs(d_trt - d_ctrl) |> mutate(quantity = "diff_density")
    ) |>
      mutate(
        year_idx = y,
        sl       = sl,
        label    = sl_labels[sl],
        species  = sp_levels[sl],
        p_pos    = mean(diff > 0)   # P(treatment > control)
      )
  })
}) |>
  left_join(year_lookup_m13b, by = "year_idx") |>
  mutate(model = "m13b_CI_year_trt")

# --- Group-mean density with proper CrIs ---
#     Average d[i] across sites within each year x species x trt
#     at the MCMC iteration level, then take quantiles.

m13b_group_density <- purrr::map_dfr(year_levels, function(yr) {
  purrr::map_dfr(sp_levels, function(sp) {
    purrr::map_dfr(c(0L, 1L), function(t) {
      
      idx <- which(ef_raw$year == yr & ef_raw$species == sp & dat_m13$treat == t)
      if (length(idx) == 0) return(NULL)
      
      # Extract d[i] chains for all units in this group
      d_chains <- sapply(idx, function(i) chains_m13b[, paste0("d[", i, "]")])
      
      # Handle single-site groups (sapply returns vector, not matrix)
      group_mean <- if (is.matrix(d_chains)) rowMeans(d_chains) else d_chains
      q <- unname(quantile(group_mean, probs = c(0.025, 0.25, 0.5, 0.75, 0.975)))
      
      tibble(
        year    = yr,
        species = sp,
        trt     = t,
        n_sites = length(idx),
        q2.5 = q[1], q25 = q[2], q50 = q[3], q75 = q[4], q97.5 = q[5]
      )
    })
  })
})

# ---- Posterior summaries ----

# Treatment effect by year (beta_year — flat priors, no shrinkage)
m13b_beta <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m13b_samples, paste0("^beta_year\\[.*,", sl, "\\]")) |>
    mutate(
      year_idx = as.integer(str_extract(param, "(?<=\\[)\\d+")),
      label    = sl_labels[sl],
      species  = sp_levels[sl]
    ) |>
    left_join(year_lookup_m13b, by = "year_idx")
}) |> mutate(model = "m13b_CI_year_trt")

# Abundance
m13b_N <- extract_cri(m13b_samples, "^N\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_raw |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, ntot, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "m13b_CI_year_trt",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Density
df <- data.frame(
  unit_idx = seq_along(dat_m13$treat),
  trt      = dat_m13$treat
)

m13b_d <- extract_cri(m13b_samples, "^d\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_raw |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, ntot, prior_driven),
    by = "unit_idx"
  ) |>
  left_join(df, by = "unit_idx") |>
  mutate(model = "m13b_CI_year_trt",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Capture probability
m13b_p <- extract_cri(m13b_samples, "^p\\[") |>
  mutate(unit_idx = as.integer(str_extract(param, "\\d+"))) |>
  left_join(
    ef_raw |> mutate(unit_idx = row_number()) |>
      select(unit_idx, station, year, species, group, prior_driven),
    by = "unit_idx"
  ) |>
  mutate(model = "m13b_CI_year_trt",
         note  = ifelse(prior_driven, "prior-driven (zero catch)", "ok"))

# Global p
m13b_global_p <- bind_rows(
  extract_cri(m13b_samples, "^mu_p$"),
  extract_cri(m13b_samples, "^sigma_p$"),
  extract_cri(m13b_samples, "^p_mean$")
) |> mutate(model = "m13b_CI_year_trt")

# Log-density hyperparameters
m13b_hyper <- extract_cri(m13b_samples, "^log_mu_d\\[|^sigma_d\\[") |>
  mutate(
    model   = "m13b_CI_year_trt",
    sp_idx  = as.integer(str_extract(param, "\\d+")),
    species = sp_levels[sp_idx]
  )

# Year RE
m13b_year_re <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m13b_samples, paste0("^alpha_year\\[.*,", sl, "\\]")) |>
    mutate(
      year_idx = as.integer(str_extract(param, "(?<=\\[)\\d+")),
      label    = sl_labels[sl],
      species  = sp_levels[sl]
    ) |>
    left_join(year_lookup_m13b, by = "year_idx")
}) |> mutate(model = "m13b_CI_year_trt")

m13b_sigma_year <- purrr::map_dfr(1:4, function(sl) {
  extract_cri(m13b_samples, paste0("^sigma_year\\[", sl, "\\]")) |>
    mutate(label = sl_labels[sl], species = sp_levels[sl])
}) |> mutate(model = "m13b_CI_year_trt")

# ---- Console summaries ----
cat("\n--- M13b: year-specific treatment effect beta_year (log-density scale) ---\n")
print(m13b_beta |>
        select(year, label, q2.5, q25, q50, q75, q97.5) |>
        arrange(label, year))

cat("\n--- M13b: year RE alpha_year (log-density scale) ---\n")
print(m13b_year_re |>
        select(label, year, q2.5, q25, q50, q75, q97.5) |>
        arrange(label, year))

cat("\n--- M13b: sigma_year ---\n")
print(m13b_sigma_year |> select(label, q2.5, q25, q50, q75, q97.5))

cat("\n--- M13b: derived treatment contrasts (log scale) ---\n")
print(m13b_derived |>
        filter(quantity == "diff_log") |>
        select(year, label, q2.5, q50, q97.5, p_pos) |>
        arrange(label, year))

cat("\nM13b done.\n")

# ---- Figures ----
fig_dir <- "Figures"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

## Year random effects (alpha_year)
p <- ggplot2::ggplot(m13b_year_re, aes(x = year, y = q50)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(ymin = q2.5, ymax = q97.5),
                 linewidth = 0.5, alpha = 0.6) +
  geom_linerange(aes(ymin = q25, ymax = q75),
                 linewidth = 1.5) +
  geom_point(size = 3) +
  facet_wrap(~ label) +
  labs(title = "M13b: Year random effects (alpha_year)",
       y = "log-density deviation", x = "Year")
ggsave(file.path(fig_dir, "m13b_alpha_year.png"), p, width = 8, height = 5, dpi = 150)

## Year-specific treatment effect (beta_year) — key plot
p <- ggplot2::ggplot(m13b_beta, aes(x = year, y = q50)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(ymin = q2.5, ymax = q97.5),
                 linewidth = 0.5, alpha = 0.6) +
  geom_linerange(aes(ymin = q25, ymax = q75),
                 linewidth = 1.5) +
  geom_point(size = 3) +
  facet_wrap(~ label) +
  labs(title = "M13b: Year-specific treatment effect (beta_year, flat priors)",
       subtitle = "Positive = treatment density > control density",
       y = "Treatment effect (log-density scale)", x = "Year")
ggsave(file.path(fig_dir, "m13b_beta_year.png"), p, width = 8, height = 5, dpi = 150)

## Group-mean density (proper CrIs computed at iteration level)
cat(sprintf("m13b_group_density: %d rows\n", nrow(m13b_group_density)))

p <- ggplot2::ggplot(m13b_group_density, aes(x = factor(year), y = q50,
                                             group = factor(trt),
                                             colour = factor(trt))) +
  geom_linerange(aes(ymin = q2.5, ymax = q97.5),
                 linewidth = 0.5, alpha = 0.6,
                 position = position_dodge(width = 0.5)) +
  geom_linerange(aes(ymin = q25, ymax = q75),
                 linewidth = 1.5,
                 position = position_dodge(width = 0.5)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c("0" = "steelblue", "1" = "tomato"),
                      labels = c("Control", "Treatment")) +
  facet_wrap(~ species) +
  labs(title = "M13b: Group-mean density by treatment (median +/- CrI)",
       y = "Density (fish/m^2)", x = "Year", colour = "Group")
ggsave(file.path(fig_dir, "m13b_group_density.png"), p, width = 8, height = 6, dpi = 150)

## Density vs raw density
m13b_d_fig <- m13b_d |>
  mutate(area = dat_m13$area, den = ntot / area)

p <- ggplot2::ggplot(m13b_d_fig, aes(x = station, y = q50)) +
  geom_linerange(aes(ymin = q2.5, ymax = q97.5),
                 linewidth = 0.5, alpha = 0.6) +
  geom_linerange(aes(ymin = q25, ymax = q75),
                 linewidth = 1.5) +
  geom_point(size = 2) +
  geom_point(aes(y = den), colour = "red", size = 2) +
  facet_grid(species ~ year) +
  labs(title = "M13b: Posterior density vs raw density (red)",
       y = "Density (fish/m^2)", x = "Station")
ggsave(file.path(fig_dir, "m13b_density_vs_raw.png"), p, width = 10, height = 8, dpi = 150)

## N vs raw total catch
p <- ggplot2::ggplot(m13b_N, aes(x = station, y = q50)) +
  geom_linerange(aes(ymin = q2.5, ymax = q97.5),
                 linewidth = 0.5, alpha = 0.6) +
  geom_linerange(aes(ymin = q25, ymax = q75),
                 linewidth = 1.5) +
  geom_point(size = 2) +
  geom_point(aes(y = ntot), colour = "red", size = 2) +
  facet_grid(species ~ year) +
  labs(title = "M13b: Posterior N vs total catch (red)",
       y = "Abundance", x = "Station")
ggsave(file.path(fig_dir, "m13b_N_vs_raw.png"), p, width = 10, height = 8, dpi = 150)

# ---- CSV export ----
write.csv(m13b_beta, outputs_path("results_beta_year_m13b.csv"), row.names = FALSE)
cat("M13b: beta_year saved to Outputs/results_beta_year_m13b.csv\n")