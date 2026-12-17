# ============================================================
# models/m13_anova_glmm_gc.R
# Model 13: Habitat comparison with constant (year-invariant)
#            habitat effect per species x lifestage.
#
# Frequentist equivalent:
#   log(d) ~ sl + habitat_type + (1|year:sl)
#
# Formal model (single species, for clarity):
#   D_ikt = beta_0 + beta_hab_k + b_0t + eps_ikt
#   b_0t ~ N(0, sigma_year^2)
#
# JAGS parameterisation (factor-indexed):
#   log_d[i] = log_mu_d[sl]                             (beta_0)
#            + alpha_year[y, sl]                         (b_0t)
#            + beta_hab[hab_idx[i], sl]                  (beta_hab_k)
#
#   where beta_hab[1, sl] <- 0  (MC-Run = reference)
#         beta_hab[2, sl] ~ dnorm(0, 0.001)  MC-Riffle vs MC-Run
#         beta_hab[3, sl] ~ dnorm(0, 0.001)  SC-Run vs MC-Run
#
# alpha_year is estimated from ALL stations.
# This is appropriate for Granite Canal — no before/after period,
# no adequate control. The objective is to compare three created
# habitat types.
#
# Two unconfounded contrasts (MC-Run = reference):
#   beta_hab[2, sl] = mesohabitat effect (riffle vs run, main channel)
#   beta_hab[3, sl] = channel effect (side vs main, run habitat)
#   MC-Riffle vs SC-Run confounds channel x mesohabitat — derived only.
#
# Index conventions (from data_prep_GC_d.R):
#   sl      : 1=AS 1+, 2=ASYOY 0+, 3=BT 1+, 4=BTYOY 0+
#   y       : 1:n_years
#   hab_idx : 1=MC-Run, 2=MC-Riffle, 3=SC-Run
#
# p structure: global hierarchical mean
#
# Called from Scripts/run_all_gc.R — expects objects from
# Scripts/data_prep_GC_d.R (dat_m13, ef_raw, log_d_init, etc.)
# ============================================================

jags_m13 <- "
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
  # Habitat effect: constant per habitat type x species
  #   beta_hab[1, sl] = 0 (MC-Run = reference)
  #   beta_hab[2, sl] = MC-Riffle deviation from MC-Run
  #   beta_hab[3, sl] = SC-Run deviation from MC-Run
  # -----------------------------------------------------------
  for (sl in 1:4) {
    beta_hab[1, sl] <- 0
    for (k in 2:n_hab) {
      beta_hab[k, sl] ~ dnorm(0, 0.001)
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
        beta_hab[hab_idx[i], sl_idx[i]],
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
        beta_hab[hab_idx[i], sl_idx[i]],
      tau_d[sl_idx[i]]
    )
  }

  p_mean <- ilogit(mu_p)
}
"

# ---- Inits ----
# Overdispersed across 3 chains.
# beta_hab row 1 = NA (deterministic node, JAGS ignores)
beta_hab_init_lo  <- matrix(NA, nrow = n_hab, ncol = 4)
beta_hab_init_lo[2:3, ] <- matrix(rnorm(2 * 4, 0, 0.1), nrow = 2, ncol = 4)

beta_hab_init_mid <- matrix(NA, nrow = n_hab, ncol = 4)
beta_hab_init_mid[2:3, ] <- 0

beta_hab_init_hi  <- matrix(NA, nrow = n_hab, ncol = 4)
beta_hab_init_hi[2:3, ] <- matrix(rnorm(2 * 4, 0, 0.1), nrow = 2, ncol = 4)

inits_m13 <- list(
  list(mu_p        = -0.5,
       sigma_p     = 0.3,
       beta_hab    = beta_hab_init_lo,
       sigma_year  = rep(0.3, 4),
       sigma_d     = rep(1.41, 4),
       alpha_year  = matrix(rnorm(n_years * 4, 0, 0.1), nrow = n_years, ncol = 4),
       logit_p     = rep(0, nrow(ef_raw)),
       log_d       = log_d_init - log(2),
       log_mu_d    = rep(-3.0, 4),
       N           = ef_raw$ntot + 10L,
       .RNG.name   = "base::Wichmann-Hill",       .RNG.seed = 1),
  list(mu_p        =  0.0,
       sigma_p     = 0.7,
       beta_hab    = beta_hab_init_mid,
       sigma_year  = rep(0.7, 4),
       sigma_d     = rep(1.0,  4),
       alpha_year  = matrix(0, nrow = n_years, ncol = 4),
       logit_p     = rep(0, nrow(ef_raw)),
       log_d       = log_d_init,
       log_mu_d    = rep(-2.3, 4),
       N           = ef_raw$ntot + 10L,
       .RNG.name   = "base::Marsaglia-Multicarry", .RNG.seed = 2),
  list(mu_p        = +0.5,
       sigma_p     = 1.5,
       beta_hab    = beta_hab_init_hi,
       sigma_year  = rep(1.5, 4),
       sigma_d     = rep(0.71, 4),
       alpha_year  = matrix(rnorm(n_years * 4, 0, 0.1), nrow = n_years, ncol = 4),
       logit_p     = rep(0, nrow(ef_raw)),
       log_d       = log_d_init + log(2),
       log_mu_d    = rep(-1.6, 4),
       N           = ef_raw$ntot + 10L,
       .RNG.name   = "base::Super-Duper",          .RNG.seed = 3)
)

# ---- Fit ----
cat("\nFitting M13 (constant habitat effect)...\n")

m13_jags <- jags.model(
  textConnection(jags_m13),
  data     = dat_m13,
  inits    = inits_m13,
  n.chains = n_chains,
  n.adapt  = n_adapt,
  quiet    = FALSE
)
update(m13_jags, n.iter = n_burn)

m13_samples <- coda.samples(
  m13_jags,
  variable.names = c(
    "N", "p", "d",
    "mu_p", "sigma_p", "p_mean",
    "log_mu_d", "sigma_d",
    "alpha_year", "sigma_year",
    "beta_hab",
    "log_lik", "log_d_rep"
  ),
  n.iter = n_iter,
  thin   = n_thin
)

# ---- Labels ----
sl_labels <- c("AS 1+", "ASYOY 0+", "BT 1+", "BTYOY 0+")

year_lookup_m13 <- tibble(year_idx = seq_along(year_levels),
                          year     = year_levels)

cat("M13 fitting done.\n")
