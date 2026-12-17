# ============================================================
# models/m13b_anova_glmm_gc.R
# Model 13b: Habitat comparison with year-specific habitat
#             effect (flat priors, no hierarchical shrinkage).
#
# Frequentist equivalent:
#   log(d) ~ sl + habitat_type:year + (1|year:sl)
#
# Formal model (single species, for clarity):
#   D_ikt = beta_0 + beta_hab_kt + b_0t + eps_ikt
#   b_0t ~ N(0, sigma_year^2)
#
# JAGS parameterisation (factor-indexed):
#   log_d[i] = log_mu_d[sl]                             (beta_0)
#            + alpha_year[y, sl]                         (b_0t)
#            + beta_hab_year[y, hab_idx[i], sl]          (beta_hab_kt)
#
#   where beta_hab_year[y, 1, sl] <- 0  (MC-Run = reference)
#         beta_hab_year[y, k, sl] ~ dnorm(0, 0.001) for k=2,3
#
# Unlike M13c, there is NO hierarchical shrinkage on the year-
# specific habitat effects: each year x habitat x species
# coefficient is estimated independently. Maximum flexibility
# but no borrowing of information across years.
#
# Compare with:
#   M13  -- constant beta_hab[k, sl] (no year variation)
#   M13c -- beta_hab_year ~ N(mu_beta_hab, tau_beta) (shrinkage)
#
# alpha_year is estimated from ALL stations.
#
# Index conventions (from data_prep_GC_d.R):
#   sl      : 1=AS 1+, 2=ASYOY 0+, 3=BT 1+, 4=BTYOY 0+
#   y       : 1:n_years
#   hab_idx : 1=MC-Run, 2=MC-Riffle, 3=SC-Run
#
# Called from Scripts/run_all_gc.R -- expects objects from
# Scripts/data_prep_GC_d.R (dat_m13, ef_raw, log_d_init, etc.)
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
  # Habitat effect: year-specific, flat priors
  #   beta_hab_year[y, 1, sl] = 0 (MC-Run = reference)
  #   beta_hab_year[y, 2, sl] = MC-Riffle vs MC-Run in year y
  #   beta_hab_year[y, 3, sl] = SC-Run vs MC-Run in year y
  # -----------------------------------------------------------
  for (y in 1:n_years) {
    for (sl in 1:4) {
      beta_hab_year[y, 1, sl] <- 0
      for (k in 2:n_hab) {
        beta_hab_year[y, k, sl] ~ dnorm(0, 0.001)
      }
    }
  }

  # -----------------------------------------------------------
  # Year random effects (all sites -- random intercept b_0t)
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
    log_d[i] ~ dnorm(
      log_mu_d[sl_idx[i]] +
        alpha_year[year_idx[i], sl_idx[i]] +
        beta_hab_year[year_idx[i], hab_idx[i], sl_idx[i]],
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

    # Posterior predictive replicate
    log_d_rep[i] ~ dnorm(
      log_mu_d[sl_idx[i]] +
        alpha_year[year_idx[i], sl_idx[i]] +
        beta_hab_year[year_idx[i], hab_idx[i], sl_idx[i]],
      tau_d[sl_idx[i]]
    )
  }

  p_mean <- ilogit(mu_p)
}
"

# ---- Inits ----
# beta_hab_year: 3D array [n_years, n_hab, 4]. Slice [,1,] = NA (deterministic).
# make_beta_hab_year_init is defined in Scripts/data_prep_GC_d.R.

inits_m13b <- list(
  list(mu_p           = -0.5,
       sigma_p        = 0.3,
       sigma_year     = rep(0.3, 4),
       sigma_d        = rep(1.41, 4),
       alpha_year     = matrix(rnorm(n_years * 4, 0, 0.1), nrow = n_years, ncol = 4),
       beta_hab_year  = make_beta_hab_year_init(0.1),
       logit_p        = rep(0, nrow(ef_raw)),
       log_d          = log_d_init - log(2),
       log_mu_d       = rep(-3.0, 4),
       N              = ef_raw$ntot + 10L,
       .RNG.name      = "base::Wichmann-Hill",       .RNG.seed = 1),
  list(mu_p           =  0.0,
       sigma_p        = 0.7,
       sigma_year     = rep(0.7, 4),
       sigma_d        = rep(1.0,  4),
       alpha_year     = matrix(0, nrow = n_years, ncol = 4),
       beta_hab_year  = make_beta_hab_year_init(0),
       logit_p        = rep(0, nrow(ef_raw)),
       log_d          = log_d_init,
       log_mu_d       = rep(-2.3, 4),
       N              = ef_raw$ntot + 10L,
       .RNG.name      = "base::Marsaglia-Multicarry", .RNG.seed = 2),
  list(mu_p           = +0.5,
       sigma_p        = 1.5,
       sigma_year     = rep(1.5, 4),
       sigma_d        = rep(0.71, 4),
       alpha_year     = matrix(rnorm(n_years * 4, 0, 0.1), nrow = n_years, ncol = 4),
       beta_hab_year  = make_beta_hab_year_init(0.1),
       logit_p        = rep(0, nrow(ef_raw)),
       log_d          = log_d_init + log(2),
       log_mu_d       = rep(-1.6, 4),
       N              = ef_raw$ntot + 10L,
       .RNG.name      = "base::Super-Duper",          .RNG.seed = 3)
)

# ---- Fit ----
cat("\nFitting M13b (year-specific habitat effect, flat priors)...\n")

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
    "beta_hab_year",
    "log_lik", "log_d_rep"
  ),
  n.iter = n_iter,
  thin   = n_thin
)

# ---- Labels ----
sl_labels <- c("AS 1+", "ASYOY 0+", "BT 1+", "BTYOY 0+")

year_lookup_m13b <- tibble(year_idx = seq_along(year_levels),
                           year     = year_levels)

cat("M13b fitting done.\n")
