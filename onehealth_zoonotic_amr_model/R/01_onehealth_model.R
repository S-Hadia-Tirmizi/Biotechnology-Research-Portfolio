# ==============================================================================
# 01_onehealth_model.R
# Multi-Host One Health Zoonotic Spillover & Climate-Driven AMR Model
#
# Coupled Human (SEIR-D) - Livestock Reservoir (SIV) - Environment (W)
# two-strain compartmental framework:
#   - Drug-sensitive strain (suffix _s)
#   - Drug-resistant strain (suffix _r) with fitness cost, reduced clearance,
#     higher human case fatality, and antimicrobial-driven selection pressure.
#
# Implements:
#   1. Parameter specification & validation (validate_oh_params)
#   2. Analytical Next-Generation Matrix R0 computation (compute_ngm_r0)
#   3. Deterministic RK4 ODE solver with simultaneous flow integration
#   4. Discrete-time stochastic multinomial simulator (exact integer accounting)
#   5. Ensemble summarization utilities (summarize_stochastic_ensemble)
#
# Dependencies: Base R only (stats, utils).
# Note: Default parameters are biologically plausible illustrative values
#       calibrated for synthetic scenario modeling and educational research.
# ==============================================================================

#' Default parameter set for the One Health SEIR-AMR-Environment model
#'
#' @param overrides Optional named list of parameter overrides.
#' @return Validated named list of model parameters.
default_oh_params <- function(overrides = NULL) {
  params <- list(
    # Simulation horizon (days)
    t_max = 730L,
    substeps_ode = 4L,

    # Initial population sizes (illustrative peri-urban agricultural catchment)
    N_H0 = 100000,
    N_A0 = 40000,
    I_H_s0 = 12,
    I_H_r0 = 2,
    E_H_s0 = 6,
    E_H_r0 = 1,
    I_A_s0 = 320,
    I_A_r0 = 40,
    V_A0 = 0,
    W_s0 = 200,
    W_r0 = 25,

    # Human demographics (daily rates; ~75-year baseline life expectancy)
    mu_H = 1 / (75 * 365),

    # Livestock demographics (daily replacement/turnover; ~2.5-year cycle)
    mu_A = 1 / (2.5 * 365),

    # Human-to-human transmission rates (subcritical R0_HH < 1: spillover-driven)
    beta_HH_s = 0.060,
    # Livestock-to-human direct zoonotic spillover rate
    beta_AH_s = 0.0028,
    # Environment-to-human indirect exposure rate (saturating dose-response)
    beta_WH_s = 0.0020,

    # Animal-to-animal transmission rate (endemic livestock reservoir)
    beta_AA_s = 0.068,
    # Environment-to-animal exposure rate
    beta_WA_s = 0.0065,

    # Relative fitness cost of resistance on transmissibility (0 to 1)
    fitness_cost_r = 0.16,

    # Half-saturation constant for environmental dose-response (Holling type II)
    K_W = 12000,

    # Human disease progression, recovery, mortality, and immunity waning
    sigma_H = 1 / 4.0,     # Latent-to-infectious rate (4-day incubation)
    gamma_H_s = 1 / 7.0,   # Sensitive recovery rate (7 days infectious)
    gamma_H_r = 1 / 11.5,  # Resistant recovery rate (treatment failure extends illness)
    phi_H_s = 0.0005,      # Sensitive disease-induced mortality (~0.35% CFR)
    phi_H_r = 0.0018,      # Resistant disease-induced mortality (~2.0% CFR)
    omega_H = 1 / 365,     # Waning of human immunity (~1 year)

    # Animal recovery & vaccination waning
    gamma_A_s = 1 / 18.0,
    gamma_A_r = 1 / 21.0,
    omega_A = 1 / 270,     # Waning of livestock vaccine immunity (~9 months)

    # Antimicrobial selection pressure & de novo resistance transition
    abx_use_animal = 0.65,   # Relative antimicrobial usage intensity in livestock [0, 1]
    theta_A_base = 0.0065,   # Max daily s -> r selection rate under full abx use in animals
    theta_H = 0.0014,        # Daily s -> r treatment-selection rate in humans
    abx_clear_bonus = 0.018, # Extra daily clearance of sensitive carriage in treated animals

    # Environmental shedding & baseline decay (water/soil/effluent persistence)
    psi_A_s = 0.055,
    psi_A_r = 0.048,
    psi_H_s = 0.008,
    psi_H_r = 0.008,
    delta_W_s = 1 / 14.0,   # ~14-day mean persistence (sensitive)
    delta_W_r = 1 / 17.0,   # ~17-day mean persistence (resistant/biofilm resilience)

    # Climate forcing: seasonal oscillation + warming scenario (deg C)
    season_amp = 0.28,
    season_phase_day = 120,
    delta_temp_c = 0.0,
    warming_sensitivity = 0.14, # Fractional amplification per +1 deg C

    # One Health policy / intervention levers (0 = none)
    nu_A = 0.0,          # Livestock vaccination rate (daily per susceptible)
    vac_efficacy = 0.80, # Protection against animal infection (leakiness = 1 - efficacy)
    eta_W = 0.0,         # Environmental water/effluent decontamination rate (daily)
    iso_H = 0.0,         # Human rapid-diagnostics + isolation reduction in beta_HH [0, 1]
    abx_stewardship = 0.0, # Fractional reduction in livestock antimicrobial usage [0, 1]
    intervention_start = 90L
  )

  if (!is.null(overrides)) {
    unknown <- setdiff(names(overrides), names(params))
    if (length(unknown) > 0L) {
      stop("Unknown parameter(s): ", paste(unknown, collapse = ", "))
    }
    for (nm in names(overrides)) {
      params[[nm]] <- overrides[[nm]]
    }
  }

  validate_oh_params(params)
  params
}

#' Validate parameter bounds and biological consistency
#'
#' @param params Parameter list.
#' @return Invisible TRUE if valid; otherwise throws descriptive error.
validate_oh_params <- function(params) {
  non_neg <- c(
    "N_H0", "N_A0", "I_H_s0", "I_H_r0", "E_H_s0", "E_H_r0",
    "I_A_s0", "I_A_r0", "V_A0", "W_s0", "W_r0",
    "mu_H", "mu_A", "beta_HH_s", "beta_AH_s", "beta_WH_s",
    "beta_AA_s", "beta_WA_s", "sigma_H", "gamma_H_s", "gamma_H_r",
    "phi_H_s", "phi_H_r", "omega_H", "gamma_A_s", "gamma_A_r", "omega_A",
    "theta_A_base", "theta_H", "abx_clear_bonus",
    "psi_A_s", "psi_A_r", "psi_H_s", "psi_H_r",
    "delta_W_s", "delta_W_r", "warming_sensitivity", "nu_A", "eta_W"
  )
  for (nm in non_neg) {
    if (!is.numeric(params[[nm]]) || length(params[[nm]]) != 1L || is.na(params[[nm]]) || params[[nm]] < 0) {
      stop("Parameter '", nm, "' must be a single non-negative number.")
    }
  }
  unit_bounds <- c("fitness_cost_r", "abx_use_animal", "vac_efficacy", "iso_H", "abx_stewardship", "season_amp")
  for (nm in unit_bounds) {
    val <- params[[nm]]
    if (!is.numeric(val) || length(val) != 1L || is.na(val) || val < 0 || val > 1) {
      stop("Parameter '", nm, "' must lie in [0, 1].")
    }
  }
  if (params$K_W <= 0) stop("Parameter 'K_W' must be strictly positive.")
  if (params$N_H0 < (params$E_H_s0 + params$E_H_r0 + params$I_H_s0 + params$I_H_r0)) {
    stop("Initial exposed/infectious humans exceed N_H0.")
  }
  if (params$N_A0 < (params$I_A_s0 + params$I_A_r0 + params$V_A0)) {
    stop("Initial infected/vaccinated animals exceed N_A0.")
  }
  invisible(TRUE)
}

#' Climate forcing multiplier combining seasonality and warming scenario
#'
#' @param t Time in days.
#' @param params Model parameter list.
#' @return Positive numeric multiplier.
climate_forcing <- function(t, params) {
  seasonal <- 1 + params$season_amp * sin(2 * pi * (t - params$season_phase_day) / 365)
  warming <- 1 + params$warming_sensitivity * params$delta_temp_c
  pmax(0.2, seasonal * warming)
}

#' Active intervention values at time t
#'
#' @param t Time in days.
#' @param params Model parameter list.
#' @return List with active levers at time t.
active_interventions <- function(t, params) {
  active <- (t >= params$intervention_start)
  eff_abx <- params$abx_use_animal * if (active) (1 - params$abx_stewardship) else 1
  list(
    nu_A = if (active) params$nu_A else 0,
    eta_W = if (active) params$eta_W else 0,
    iso_H = if (active) params$iso_H else 0,
    abx_eff = eff_abx,
    theta_A = params$theta_A_base * eff_abx,
    abx_clear = params$abx_clear_bonus * eff_abx
  )
}

#' Strain-specific transmission rates incorporating fitness cost of resistance
#'
#' @param params Model parameter list.
#' @return List of sensitive and resistant beta values.
derived_betas <- function(params) {
  rf <- 1 - params$fitness_cost_r
  list(
    HH_s = params$beta_HH_s,
    HH_r = params$beta_HH_s * rf,
    AH_s = params$beta_AH_s,
    AH_r = params$beta_AH_s * rf,
    WH_s = params$beta_WH_s,
    WH_r = params$beta_WH_s * rf,
    AA_s = params$beta_AA_s,
    AA_r = params$beta_AA_s * rf,
    WA_s = params$beta_WA_s,
    WA_r = params$beta_WA_s * rf
  )
}

#' Analytical Next-Generation Matrix (NGM) basic reproduction number R0
#'
#' Computes spectral radius rho(F %*% solve(V)) across the 8-state infected
#' subsystem ordered as:
#'   (E_H_s, I_H_s, I_A_s, W_s, E_H_r, I_H_r, I_A_r, W_r)
#' linearized at the disease-free equilibrium (S_H = N_H0, S_A = N_A0).
#'
#' @param params Model parameter list.
#' @param t_ref Reference day for climate forcing (NULL uses warming-only mean).
#' @param use_interventions Logical; evaluate under active intervention levers.
#' @return Named list with R0_total, R0_sensitive, R0_resistant, dominant_strain,
#'         F matrix, V matrix, and next-generation matrix K.
compute_ngm_r0 <- function(params, t_ref = NULL, use_interventions = FALSE) {
  f_clim <- if (is.null(t_ref)) {
    1 + params$warming_sensitivity * params$delta_temp_c
  } else {
    climate_forcing(t_ref, params)
  }

  iv <- if (use_interventions) {
    active_interventions(params$intervention_start, params)
  } else {
    list(nu_A = 0, eta_W = 0, iso_H = 0, abx_eff = params$abx_use_animal,
         theta_A = params$theta_A_base * params$abx_use_animal,
         abx_clear = params$abx_clear_bonus * params$abx_use_animal)
  }

  b <- derived_betas(params)
  N_H0 <- params$N_H0
  N_A0 <- params$N_A0
  K_W <- params$K_W

  # Fraction susceptible at animal DFE under constant vaccination (if active)
  s_A_dfe <- if (iv$nu_A > 0) {
    (params$mu_A + params$omega_A) / (params$mu_A + params$omega_A + iv$nu_A)
  } else {
    1
  }
  v_A_dfe <- 1 - s_A_dfe
  susc_factor_A <- s_A_dfe + (1 - params$vac_efficacy) * v_A_dfe

  # 8x8 new-infection matrix F
  F_mat <- matrix(0, nrow = 8, ncol = 8)
  # Sensitive block: rows/cols 1:4 = (E_Hs, I_Hs, I_As, W_s)
  F_mat[1, 2] <- b$HH_s * (1 - iv$iso_H)
  F_mat[1, 3] <- b$AH_s * f_clim * (N_H0 / N_A0)
  F_mat[1, 4] <- b$WH_s * f_clim * (N_H0 / K_W)
  F_mat[3, 3] <- b$AA_s * susc_factor_A
  F_mat[3, 4] <- b$WA_s * f_clim * (N_A0 / K_W) * susc_factor_A

  # Resistant block: rows/cols 5:8 = (E_Hr, I_Hr, I_Ar, W_r)
  F_mat[5, 6] <- b$HH_r * (1 - iv$iso_H)
  F_mat[5, 7] <- b$AH_r * f_clim * (N_H0 / N_A0)
  F_mat[5, 8] <- b$WH_r * f_clim * (N_H0 / K_W)
  F_mat[7, 7] <- b$AA_r * susc_factor_A
  F_mat[7, 8] <- b$WA_r * f_clim * (N_A0 / K_W) * susc_factor_A

  # 8x8 transition / clearance matrix V (outflows positive, internal flows negative)
  V_mat <- matrix(0, nrow = 8, ncol = 8)
  # Sensitive
  V_mat[1, 1] <- params$sigma_H + params$mu_H
  V_mat[2, 1] <- -params$sigma_H
  V_mat[2, 2] <- params$gamma_H_s + params$phi_H_s + params$mu_H + params$theta_H
  V_mat[3, 3] <- params$gamma_A_s + iv$abx_clear + iv$theta_A + params$mu_A
  V_mat[4, 2] <- -params$psi_H_s
  V_mat[4, 3] <- -params$psi_A_s
  V_mat[4, 4] <- params$delta_W_s + iv$eta_W

  # Cross-block selection coupling (s -> r)
  V_mat[6, 2] <- -params$theta_H
  V_mat[7, 3] <- -iv$theta_A

  # Resistant
  V_mat[5, 5] <- params$sigma_H + params$mu_H
  V_mat[6, 5] <- -params$sigma_H
  V_mat[6, 6] <- params$gamma_H_r + params$phi_H_r + params$mu_H
  V_mat[7, 7] <- params$gamma_A_r + params$mu_A
  V_mat[8, 6] <- -params$psi_H_r
  V_mat[8, 7] <- -params$psi_A_r
  V_mat[8, 8] <- params$delta_W_r + iv$eta_W

  K_mat <- F_mat %*% solve(V_mat)
  R0_s <- max(Re(eigen(K_mat[1:4, 1:4], only.values = TRUE)$values))
  R0_r <- max(Re(eigen(K_mat[5:8, 5:8], only.values = TRUE)$values))
  R0_tot <- max(Re(eigen(K_mat, only.values = TRUE)$values))

  list(
    R0_total = R0_tot,
    R0_sensitive = R0_s,
    R0_resistant = R0_r,
    dominant_strain = if (R0_r >= R0_s) "resistant" else "sensitive",
    F_matrix = F_mat,
    V_matrix = V_mat,
    K_matrix = K_mat
  )
}

#' Compute instantaneous derivatives for states and cumulative flow trackers
#'
#' State vector y has length 12 (compartments) + 27 (cumulative flows) = 39.
#' Integrating flows alongside states guarantees exact RK4 mass-balance closure.
#'
#' @param t Current time (days).
#' @param y Named numeric state + flow vector.
#' @param params Parameter list.
#' @return Numeric vector dy/dt.
oh_ode_rhs <- function(t, y, params) {
  # Compartments (1..12)
  S_H   <- y[1];  E_H_s <- y[2];  E_H_r <- y[3]
  I_H_s <- y[4];  I_H_r <- y[5];  R_H   <- y[6];  D_H <- y[7]
  S_A   <- y[8];  I_A_s <- y[9];  I_A_r <- y[10]; V_A <- y[11]
  W_s   <- y[12]; W_r   <- y[13]

  N_H <- max(1e-9, S_H + E_H_s + E_H_r + I_H_s + I_H_r + R_H)
  N_A <- max(1e-9, S_A + I_A_s + I_A_r + V_A)

  f_clim <- climate_forcing(t, params)
  iv <- active_interventions(t, params)
  b <- derived_betas(params)

  # Forces of infection
  lam_H_s <- b$HH_s * (1 - iv$iso_H) * (I_H_s / N_H) +
    b$AH_s * f_clim * (I_A_s / N_A) +
    b$WH_s * f_clim * (W_s / (params$K_W + W_s))
  lam_H_r <- b$HH_r * (1 - iv$iso_H) * (I_H_r / N_H) +
    b$AH_r * f_clim * (I_A_r / N_A) +
    b$WH_r * f_clim * (W_r / (params$K_W + W_r))

  lam_A_s <- b$AA_s * (I_A_s / N_A) +
    b$WA_s * f_clim * (W_s / (params$K_W + W_s))
  lam_A_r <- b$AA_r * (I_A_r / N_A) +
    b$WA_r * f_clim * (W_r / (params$K_W + W_r))

  # Human instantaneous flows
  h_birth <- params$mu_H * params$N_H0
  h_exp_s <- lam_H_s * S_H
  h_exp_r <- lam_H_r * S_H
  h_inc_s <- params$sigma_H * E_H_s
  h_inc_r <- params$sigma_H * E_H_r
  h_rec_s <- params$gamma_H_s * I_H_s
  h_rec_r <- params$gamma_H_r * I_H_r
  h_dth_s <- params$phi_H_s * I_H_s
  h_dth_r <- params$phi_H_r * I_H_r
  h_sel_sr <- params$theta_H * I_H_s
  h_wane <- params$omega_H * R_H

  h_nat_SH  <- params$mu_H * S_H
  h_nat_EHs <- params$mu_H * E_H_s
  h_nat_EHr <- params$mu_H * E_H_r
  h_nat_IHs <- params$mu_H * I_H_s
  h_nat_IHr <- params$mu_H * I_H_r
  h_nat_RH  <- params$mu_H * R_H

  # Track spillover share of human new exposures (for policy analytics)
  spill_share_s <- if (lam_H_s > 0) (lam_H_s - b$HH_s * (1 - iv$iso_H) * (I_H_s / N_H)) / lam_H_s else 0
  spill_share_r <- if (lam_H_r > 0) (lam_H_r - b$HH_r * (1 - iv$iso_H) * (I_H_r / N_H)) / lam_H_r else 0
  h_spill_s <- h_exp_s * spill_share_s
  h_spill_r <- h_exp_r * spill_share_r

  # Animal instantaneous flows
  a_birth <- params$mu_A * params$N_A0
  a_inf_s <- lam_A_s * S_A
  a_inf_r <- lam_A_r * S_A
  a_vac   <- iv$nu_A * S_A
  a_wane  <- params$omega_A * V_A
  a_vinf_s <- (1 - params$vac_efficacy) * lam_A_s * V_A
  a_vinf_r <- (1 - params$vac_efficacy) * lam_A_r * V_A
  a_rec_s <- (params$gamma_A_s + iv$abx_clear) * I_A_s
  a_rec_r <- params$gamma_A_r * I_A_r
  a_sel_sr <- iv$theta_A * I_A_s

  a_nat_SA  <- params$mu_A * S_A
  a_nat_IAs <- params$mu_A * I_A_s
  a_nat_IAr <- params$mu_A * I_A_r
  a_nat_VA  <- params$mu_A * V_A

  # Environmental instantaneous flows
  w_shed_s <- params$psi_A_s * I_A_s + params$psi_H_s * I_H_s
  w_shed_r <- params$psi_A_r * I_A_r + params$psi_H_r * I_H_r
  w_dec_s  <- (params$delta_W_s + iv$eta_W) * W_s
  w_dec_r  <- (params$delta_W_r + iv$eta_W) * W_r

  # Compartment derivatives
  dS_H   <- h_birth - h_exp_s - h_exp_r + h_wane - h_nat_SH
  dE_H_s <- h_exp_s - h_inc_s - h_nat_EHs
  dE_H_r <- h_exp_r - h_inc_r - h_nat_EHr
  dI_H_s <- h_inc_s - h_rec_s - h_dth_s - h_sel_sr - h_nat_IHs
  dI_H_r <- h_inc_r + h_sel_sr - h_rec_r - h_dth_r - h_nat_IHr
  dR_H   <- h_rec_s + h_rec_r - h_wane - h_nat_RH
  dD_H   <- h_dth_s + h_dth_r

  dS_A   <- a_birth - a_inf_s - a_inf_r - a_vac + a_rec_s + a_rec_r + a_wane - a_nat_SA
  dI_A_s <- a_inf_s + a_vinf_s - a_rec_s - a_sel_sr - a_nat_IAs
  dI_A_r <- a_inf_r + a_vinf_r + a_sel_sr - a_rec_r - a_nat_IAr
  dV_A   <- a_vac - a_wane - a_vinf_s - a_vinf_r - a_nat_VA

  dW_s   <- w_shed_s - w_dec_s
  dW_r   <- w_shed_r - w_dec_r

  c(
    # States (1..13)
    dS_H, dE_H_s, dE_H_r, dI_H_s, dI_H_r, dR_H, dD_H,
    dS_A, dI_A_s, dI_A_r, dV_A,
    dW_s, dW_r,
    # Cumulative Human flows (14..30)
    h_birth, h_exp_s, h_exp_r, h_inc_s, h_inc_r,
    h_rec_s, h_rec_r, h_dth_s, h_dth_r, h_sel_sr, h_wane,
    h_nat_SH, h_nat_EHs, h_nat_EHr, h_nat_IHs, h_nat_IHr, h_nat_RH,
    # Cumulative Animal flows (31..44)
    a_birth, a_inf_s, a_inf_r, a_vac, a_wane,
    a_vinf_s, a_vinf_r, a_rec_s, a_rec_r, a_sel_sr,
    a_nat_SA, a_nat_IAs, a_nat_IAr, a_nat_VA,
    # Cumulative Environmental flows (45..48)
    w_shed_s, w_shed_r, w_dec_s, w_dec_r,
    # Spillover attribution trackers (49..50)
    h_spill_s, h_spill_r
  )
}

#' Deterministic RK4 solver for the One Health SEIR-AMR-Environment model
#'
#' @param params Model parameter list from default_oh_params().
#' @return Object of class `oh_sim` with trajectories, step flows, and R0 diagnostics.
simulate_onehealth_ode <- function(params = default_oh_params()) {
  validate_oh_params(params)
  t_max <- as.integer(params$t_max)
  sub <- as.integer(params$substeps_ode)
  h <- 1 / sub

  S_H0 <- params$N_H0 - params$E_H_s0 - params$E_H_r0 - params$I_H_s0 - params$I_H_r0
  S_A0 <- params$N_A0 - params$I_A_s0 - params$I_A_r0 - params$V_A0

  state_names <- c(
    "S_H", "E_H_s", "E_H_r", "I_H_s", "I_H_r", "R_H", "D_H",
    "S_A", "I_A_s", "I_A_r", "V_A",
    "W_s", "W_r"
  )
  flow_names <- c(
    "f_h_birth", "f_h_exp_s", "f_h_exp_r", "f_h_inc_s", "f_h_inc_r",
    "f_h_rec_s", "f_h_rec_r", "f_h_dth_s", "f_h_dth_r", "f_h_sel_sr", "f_h_wane",
    "f_h_nat_SH", "f_h_nat_EHs", "f_h_nat_EHr", "f_h_nat_IHs", "f_h_nat_IHr", "f_h_nat_RH",
    "f_a_birth", "f_a_inf_s", "f_a_inf_r", "f_a_vac", "f_a_wane",
    "f_a_vinf_s", "f_a_vinf_r", "f_a_rec_s", "f_a_rec_r", "f_a_sel_sr",
    "f_a_nat_SA", "f_a_nat_IAs", "f_a_nat_IAr", "f_a_nat_VA",
    "f_w_shed_s", "f_w_shed_r", "f_w_dec_s", "f_w_dec_r",
    "f_h_spill_s", "f_h_spill_r"
  )

  y <- numeric(length(state_names) + length(flow_names))
  y[1:13] <- c(
    S_H0, params$E_H_s0, params$E_H_r0, params$I_H_s0, params$I_H_r0, 0, 0,
    S_A0, params$I_A_s0, params$I_A_r0, params$V_A0,
    params$W_s0, params$W_r0
  )

  n_days <- t_max + 1L
  mat <- matrix(0, nrow = n_days, ncol = length(y))
  mat[1, ] <- y

  for (day in seq_len(t_max)) {
    t_curr <- day - 1
    for (k in seq_len(sub)) {
      tk <- t_curr + (k - 1) * h
      k1 <- oh_ode_rhs(tk, y, params)
      k2 <- oh_ode_rhs(tk + 0.5 * h, y + 0.5 * h * k1, params)
      k3 <- oh_ode_rhs(tk + 0.5 * h, y + 0.5 * h * k2, params)
      k4 <- oh_ode_rhs(tk + h, y + h * k3, params)
      y <- y + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    }
    mat[day + 1L, ] <- y
  }

  # Convert cumulative flows into per-day step flows (row 1 = 0)
  cum_flows <- mat[, 14:ncol(mat), drop = FALSE]
  step_flows <- rbind(rep(0, ncol(cum_flows)), diff(cum_flows))

  df <- data.frame(
    time = 0:t_max,
    mat[, 1:13, drop = FALSE],
    step_flows
  )
  colnames(df) <- c("time", state_names, flow_names)

  # Derived epidemiological indicators
  df$N_H <- df$S_H + df$E_H_s + df$E_H_r + df$I_H_s + df$I_H_r + df$R_H
  df$N_A <- df$S_A + df$I_A_s + df$I_A_r + df$V_A
  df$I_H_total <- df$I_H_s + df$I_H_r
  df$I_A_total <- df$I_A_s + df$I_A_r
  df$W_total <- df$W_s + df$W_r
  df$cum_inc_s <- cumsum(df$f_h_inc_s)
  df$cum_inc_r <- cumsum(df$f_h_inc_r)
  df$cum_inc_total <- df$cum_inc_s + df$cum_inc_r
  df$cum_spillover <- cumsum(df$f_h_spill_s + df$f_h_spill_r)
  df$amr_share_human <- ifelse(df$I_H_total > 0, df$I_H_r / df$I_H_total, 0)
  df$amr_share_animal <- ifelse(df$I_A_total > 0, df$I_A_r / df$I_A_total, 0)
  df$amr_share_env <- ifelse(df$W_total > 0, df$W_r / df$W_total, 0)
  df$climate_mult <- climate_forcing(df$time, params)

  # Effective reproduction proxy over time: R0(t) * weighted susceptible fractions
  ngm <- compute_ngm_r0(params, t_ref = NULL, use_interventions = FALSE)
  df$R_eff_proxy <- vapply(df$time, function(tt) {
    ngm_t <- compute_ngm_r0(params, t_ref = tt, use_interventions = (tt >= params$intervention_start))
    idx <- tt + 1L
    s_frac <- 0.5 * (df$S_H[idx] / max(1, df$N_H[idx])) +
      0.5 * (df$S_A[idx] / max(1, df$N_A[idx]))
    ngm_t$R0_total * (0.25 + 0.75 * s_frac)
  }, numeric(1))

  structure(
    list(
      mode = "deterministic_ode",
      params = params,
      data = df,
      ngm = ngm
    ),
    class = "oh_sim"
  )
}

#' Helper: exact competing-risks multinomial draw for integer compartment exits
#'
#' @param n Integer count in compartment.
#' @param rates Numeric vector of positive exit hazard rates (per day).
#' @return Integer vector of length (length(rates) + 1); last element is stayers.
draw_competing_exits <- function(n, rates) {
  n <- as.integer(n)
  m <- length(rates)
  if (n <= 0L) return(integer(m + 1L))
  total_rate <- sum(rates)
  if (total_rate <= 0) {
    out <- integer(m + 1L)
    out[m + 1L] <- n
    return(out)
  }
  p_leave <- 1 - exp(-total_rate)
  probs <- c((rates / total_rate) * p_leave, 1 - p_leave)
  probs <- pmax(0, probs)
  probs <- probs / sum(probs)
  as.integer(stats::rmultinom(1L, size = n, prob = probs)[, 1L])
}

#' Discrete-time stochastic multinomial One Health simulator
#'
#' Guarantees non-negative integer host counts and exact conservation across
#' every compartment and time step for every Monte Carlo replicate.
#'
#' @param params Model parameter list.
#' @param n_reps Number of stochastic replicates.
#' @param seed Integer random seed for reproducibility.
#' @return Object of class `oh_stochastic_sim`.
simulate_onehealth_stochastic <- function(params = default_oh_params(), n_reps = 30L, seed = 2027L) {
  validate_oh_params(params)
  n_reps <- as.integer(n_reps)
  if (n_reps < 1L) stop("n_reps must be >= 1.")
  set.seed(seed)

  t_max <- as.integer(params$t_max)
  b <- derived_betas(params)
  col_names <- c(
    "sim", "time",
    "S_H", "E_H_s", "E_H_r", "I_H_s", "I_H_r", "R_H", "D_H",
    "S_A", "I_A_s", "I_A_r", "V_A",
    "W_s", "W_r",
    "f_h_birth", "f_h_exp_s", "f_h_exp_r", "f_h_inc_s", "f_h_inc_r",
    "f_h_rec_s", "f_h_rec_r", "f_h_dth_s", "f_h_dth_r", "f_h_sel_sr", "f_h_wane",
    "f_h_nat_SH", "f_h_nat_EHs", "f_h_nat_EHr", "f_h_nat_IHs", "f_h_nat_IHr", "f_h_nat_RH",
    "f_a_birth", "f_a_inf_s", "f_a_inf_r", "f_a_vac", "f_a_wane",
    "f_a_vinf_s", "f_a_vinf_r", "f_a_rec_s", "f_a_rec_r", "f_a_sel_sr",
    "f_a_nat_SA", "f_a_nat_IAs", "f_a_nat_IAr", "f_a_nat_VA",
    "f_w_shed_s", "f_w_shed_r", "f_w_dec_s", "f_w_dec_r",
    "f_h_spill_s", "f_h_spill_r"
  )

  all_sims <- vector("list", n_reps)

  for (r in seq_len(n_reps)) {
    mat <- matrix(0, nrow = t_max + 1L, ncol = length(col_names))
    colnames(mat) <- col_names

    # Integer initial compartments
    E_H_s <- as.integer(round(params$E_H_s0))
    E_H_r <- as.integer(round(params$E_H_r0))
    I_H_s <- as.integer(round(params$I_H_s0))
    I_H_r <- as.integer(round(params$I_H_r0))
    R_H   <- 0L
    D_H   <- 0L
    S_H   <- as.integer(round(params$N_H0)) - E_H_s - E_H_r - I_H_s - I_H_r

    I_A_s <- as.integer(round(params$I_A_s0))
    I_A_r <- as.integer(round(params$I_A_r0))
    V_A   <- as.integer(round(params$V_A0))
    S_A   <- as.integer(round(params$N_A0)) - I_A_s - I_A_r - V_A

    W_s <- params$W_s0
    W_r <- params$W_r0

    mat[1L, 1:15] <- c(r, 0L, S_H, E_H_s, E_H_r, I_H_s, I_H_r, R_H, D_H,
                       S_A, I_A_s, I_A_r, V_A, W_s, W_r)

    for (day in seq_len(t_max)) {
      t_prev <- day - 1
      f_clim <- climate_forcing(t_prev, params)
      iv <- active_interventions(t_prev, params)

      N_H <- max(1L, S_H + E_H_s + E_H_r + I_H_s + I_H_r + R_H)
      N_A <- max(1L, S_A + I_A_s + I_A_r + V_A)

      # Forces of infection
      lam_H_s <- b$HH_s * (1 - iv$iso_H) * (I_H_s / N_H) +
        b$AH_s * f_clim * (I_A_s / N_A) +
        b$WH_s * f_clim * (W_s / (params$K_W + W_s))
      lam_H_r <- b$HH_r * (1 - iv$iso_H) * (I_H_r / N_H) +
        b$AH_r * f_clim * (I_A_r / N_A) +
        b$WH_r * f_clim * (W_r / (params$K_W + W_r))
      lam_A_s <- b$AA_s * (I_A_s / N_A) +
        b$WA_s * f_clim * (W_s / (params$K_W + W_s))
      lam_A_r <- b$AA_r * (I_A_r / N_A) +
        b$WA_r * f_clim * (W_r / (params$K_W + W_r))

      # --- Human transitions ---
      h_birth <- stats::rpois(1L, params$mu_H * params$N_H0)
      ex_SH   <- draw_competing_exits(S_H, c(lam_H_s, lam_H_r, params$mu_H))
      h_exp_s <- ex_SH[1L]; h_exp_r <- ex_SH[2L]; h_nat_SH <- ex_SH[3L]

      ex_EHs  <- draw_competing_exits(E_H_s, c(params$sigma_H, params$mu_H))
      h_inc_s <- ex_EHs[1L]; h_nat_EHs <- ex_EHs[2L]

      ex_EHr  <- draw_competing_exits(E_H_r, c(params$sigma_H, params$mu_H))
      h_inc_r <- ex_EHr[1L]; h_nat_EHr <- ex_EHr[2L]

      ex_IHs  <- draw_competing_exits(I_H_s, c(params$gamma_H_s, params$phi_H_s, params$theta_H, params$mu_H))
      h_rec_s <- ex_IHs[1L]; h_dth_s <- ex_IHs[2L]; h_sel_sr <- ex_IHs[3L]; h_nat_IHs <- ex_IHs[4L]

      ex_IHr  <- draw_competing_exits(I_H_r, c(params$gamma_H_r, params$phi_H_r, params$mu_H))
      h_rec_r <- ex_IHr[1L]; h_dth_r <- ex_IHr[2L]; h_nat_IHr <- ex_IHr[3L]

      ex_RH   <- draw_competing_exits(R_H, c(params$omega_H, params$mu_H))
      h_wane  <- ex_RH[1L]; h_nat_RH <- ex_RH[2L]

      # Spillover attribution (binomial split of new exposures)
      spill_p_s <- if (lam_H_s > 0) max(0, min(1, (lam_H_s - b$HH_s * (1 - iv$iso_H) * (I_H_s / N_H)) / lam_H_s)) else 0
      spill_p_r <- if (lam_H_r > 0) max(0, min(1, (lam_H_r - b$HH_r * (1 - iv$iso_H) * (I_H_r / N_H)) / lam_H_r)) else 0
      h_spill_s <- stats::rbinom(1L, h_exp_s, spill_p_s)
      h_spill_r <- stats::rbinom(1L, h_exp_r, spill_p_r)

      # --- Animal transitions ---
      a_birth <- stats::rpois(1L, params$mu_A * params$N_A0)
      ex_SA   <- draw_competing_exits(S_A, c(lam_A_s, lam_A_r, iv$nu_A, params$mu_A))
      a_inf_s <- ex_SA[1L]; a_inf_r <- ex_SA[2L]; a_vac <- ex_SA[3L]; a_nat_SA <- ex_SA[4L]

      ex_IAs  <- draw_competing_exits(I_A_s, c(params$gamma_A_s + iv$abx_clear, iv$theta_A, params$mu_A))
      a_rec_s <- ex_IAs[1L]; a_sel_sr <- ex_IAs[2L]; a_nat_IAs <- ex_IAs[3L]

      ex_IAr  <- draw_competing_exits(I_A_r, c(params$gamma_A_r, params$mu_A))
      a_rec_r <- ex_IAr[1L]; a_nat_IAr <- ex_IAr[2L]

      ex_VA   <- draw_competing_exits(V_A, c(params$omega_A,
                                             (1 - params$vac_efficacy) * lam_A_s,
                                             (1 - params$vac_efficacy) * lam_A_r,
                                             params$mu_A))
      a_wane <- ex_VA[1L]; a_vinf_s <- ex_VA[2L]; a_vinf_r <- ex_VA[3L]; a_nat_VA <- ex_VA[4L]

      # --- Environmental shedding & decay (exact flux balance) ---
      w_shed_s <- stats::rpois(1L, max(0, params$psi_A_s * I_A_s + params$psi_H_s * I_H_s))
      w_shed_r <- stats::rpois(1L, max(0, params$psi_A_r * I_A_r + params$psi_H_r * I_H_r))
      w_dec_s  <- min(W_s, (1 - exp(-(params$delta_W_s + iv$eta_W))) * W_s)
      w_dec_r  <- min(W_r, (1 - exp(-(params$delta_W_r + iv$eta_W))) * W_r)

      # --- Exact state updates ---
      S_H   <- S_H + h_birth - h_exp_s - h_exp_r + h_wane - h_nat_SH
      E_H_s <- E_H_s + h_exp_s - h_inc_s - h_nat_EHs
      E_H_r <- E_H_r + h_exp_r - h_inc_r - h_nat_EHr
      I_H_s <- I_H_s + h_inc_s - h_rec_s - h_dth_s - h_sel_sr - h_nat_IHs
      I_H_r <- I_H_r + h_inc_r + h_sel_sr - h_rec_r - h_dth_r - h_nat_IHr
      R_H   <- R_H + h_rec_s + h_rec_r - h_wane - h_nat_RH
      D_H   <- D_H + h_dth_s + h_dth_r

      S_A   <- S_A + a_birth - a_inf_s - a_inf_r - a_vac + a_rec_s + a_rec_r + a_wane - a_nat_SA
      I_A_s <- I_A_s + a_inf_s + a_vinf_s - a_rec_s - a_sel_sr - a_nat_IAs
      I_A_r <- I_A_r + a_inf_r + a_vinf_r + a_sel_sr - a_rec_r - a_nat_IAr
      V_A   <- V_A + a_vac - a_wane - a_vinf_s - a_vinf_r - a_nat_VA

      W_s <- W_s + w_shed_s - w_dec_s
      W_r <- W_r + w_shed_r - w_dec_r

      mat[day + 1L, ] <- c(
        r, day,
        S_H, E_H_s, E_H_r, I_H_s, I_H_r, R_H, D_H,
        S_A, I_A_s, I_A_r, V_A,
        W_s, W_r,
        h_birth, h_exp_s, h_exp_r, h_inc_s, h_inc_r,
        h_rec_s, h_rec_r, h_dth_s, h_dth_r, h_sel_sr, h_wane,
        h_nat_SH, h_nat_EHs, h_nat_EHr, h_nat_IHs, h_nat_IHr, h_nat_RH,
        a_birth, a_inf_s, a_inf_r, a_vac, a_wane,
        a_vinf_s, a_vinf_r, a_rec_s, a_rec_r, a_sel_sr,
        a_nat_SA, a_nat_IAs, a_nat_IAr, a_nat_VA,
        w_shed_s, w_shed_r, w_dec_s, w_dec_r,
        h_spill_s, h_spill_r
      )
    }

    df_r <- as.data.frame(mat)
    df_r$N_H <- df_r$S_H + df_r$E_H_s + df_r$E_H_r + df_r$I_H_s + df_r$I_H_r + df_r$R_H
    df_r$N_A <- df_r$S_A + df_r$I_A_s + df_r$I_A_r + df_r$V_A
    df_r$I_H_total <- df_r$I_H_s + df_r$I_H_r
    df_r$I_A_total <- df_r$I_A_s + df_r$I_A_r
    df_r$W_total <- df_r$W_s + df_r$W_r
    df_r$cum_inc_s <- cumsum(df_r$f_h_inc_s)
    df_r$cum_inc_r <- cumsum(df_r$f_h_inc_r)
    df_r$cum_inc_total <- df_r$cum_inc_s + df_r$cum_inc_r
    df_r$cum_spillover <- cumsum(df_r$f_h_spill_s + df_r$f_h_spill_r)
    df_r$amr_share_human <- ifelse(df_r$I_H_total > 0, df_r$I_H_r / df_r$I_H_total, 0)
    df_r$amr_share_animal <- ifelse(df_r$I_A_total > 0, df_r$I_A_r / df_r$I_A_total, 0)
    df_r$amr_share_env <- ifelse(df_r$W_total > 0, df_r$W_r / df_r$W_total, 0)
    all_sims[[r]] <- df_r
  }

  structure(
    list(
      mode = "stochastic_multinomial",
      params = params,
      n_reps = n_reps,
      seed = seed,
      replicates = all_sims,
      ngm = compute_ngm_r0(params, t_ref = NULL, use_interventions = FALSE)
    ),
    class = "oh_stochastic_sim"
  )
}

#' Summarize stochastic ensemble into mean, median, IQR, and 95% ribbons
#'
#' @param stoch_sim Object of class `oh_stochastic_sim`.
#' @param metrics Character vector of column names to summarize.
#' @return Data frame with time-indexed summary statistics.
summarize_stochastic_ensemble <- function(
  stoch_sim,
  metrics = c("I_H_s", "I_H_r", "I_H_total", "D_H",
              "I_A_s", "I_A_r", "I_A_total", "V_A",
              "W_s", "W_r", "W_total",
              "cum_inc_total", "cum_inc_r", "amr_share_human")
) {
  reps <- stoch_sim$replicates
  n_t <- nrow(reps[[1L]])
  n_r <- length(reps)
  times <- reps[[1L]]$time

  out <- data.frame(time = times)
  for (m in metrics) {
    mat <- matrix(0, nrow = n_t, ncol = n_r)
    for (r in seq_len(n_r)) {
      mat[, r] <- reps[[r]][[m]]
    }
    out[[paste0(m, "_mean")]] <- rowMeans(mat)
    out[[paste0(m, "_q025")]] <- apply(mat, 1L, stats::quantile, probs = 0.025, names = FALSE)
    out[[paste0(m, "_q25")]]  <- apply(mat, 1L, stats::quantile, probs = 0.25,  names = FALSE)
    out[[paste0(m, "_med")]]  <- apply(mat, 1L, stats::quantile, probs = 0.50,  names = FALSE)
    out[[paste0(m, "_q75")]]  <- apply(mat, 1L, stats::quantile, probs = 0.75,  names = FALSE)
    out[[paste0(m, "_q975")]] <- apply(mat, 1L, stats::quantile, probs = 0.975, names = FALSE)
  }
  out
}

#' Extract concise scalar endpoint KPIs from any simulation dataframe
#'
#' @param df Single simulation trajectory data frame.
#' @return One-row data frame of key epidemiological indicators.
extract_endpoint_kpis <- function(df) {
  last <- nrow(df)
  cum_s <- df$cum_inc_s[last]
  cum_r <- df$cum_inc_r[last]
  cum_tot <- cum_s + cum_r
  data.frame(
    total_human_cases = cum_tot,
    sensitive_human_cases = cum_s,
    resistant_human_cases = cum_r,
    resistant_case_share = if (cum_tot > 0) cum_r / cum_tot else 0,
    total_spillover_events = df$cum_spillover[last],
    human_deaths = df$D_H[last],
    peak_I_H = max(df$I_H_total),
    peak_I_H_day = df$time[which.max(df$I_H_total)],
    peak_I_H_r = max(df$I_H_r),
    peak_W_total = max(df$W_total),
    final_animal_amr_share = df$amr_share_animal[last],
    final_env_amr_share = df$amr_share_env[last],
    stringsAsFactors = FALSE
  )
}
