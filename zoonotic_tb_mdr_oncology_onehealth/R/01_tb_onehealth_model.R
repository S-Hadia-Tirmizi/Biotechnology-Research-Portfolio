# ==============================================================================
# 01_tb_onehealth_model.R
# Multi-Host One Health Zoonotic Tuberculosis (M. bovis / MTBC) Framework:
#   - Drug-Sensitive (DS-TB, _s) & Multidrug-Resistant (MDR-TB, _r) dynamics
#   - Human General Population (_G) vs. Cancer / Immunosuppressed Stratum (_C)
#   - Livestock Reservoir with Latent "Residual Infection" (L_A) & Active bTB
#   - Unpasteurized Dairy / Environmental Mycobacterial Matrix (W_s, W_r)
#   - Secondary Post-TB Chronic Inflammation -> Lung-Cancer Risk Proxy
#
# Implements:
#   1. default_tb_params() & validate_tb_params()
#   2. compute_tb_ngm_r0()   (14x14 exact Next-Generation Matrix rho(F %*% V^-1))
#   3. simulate_tb_ode()     (RK4 with simultaneous cumulative flow integration)
#   4. simulate_tb_stochastic() (exact discrete-time competing-risk multinomial)
#   5. summarize_tb_ensemble() & extract_tb_kpis()
#
# Dependencies: Base R only (stats, utils).
# Disclaimer: Default parameters are literature-informed illustrative values
#             for methodological demonstration, not empirical surveillance data.
# ==============================================================================

#' Default parameter set for the Zoonotic TB / MDR-TB / Oncology One Health model
default_tb_params <- function(overrides = NULL) {
  params <- list(
    # 5-year simulation horizon (days) suitable for slow mycobacterial dynamics
    t_max = 1825L,
    substeps_ode = 2L,  # 0.5-day RK4 step (very accurate for slow TB timescales)

    # Catchment populations (illustrative agro-urban interface)
    N_G0 = 95000,   # General immunocompetent population (95%)
    N_C0 = 5000,    # Cancer / immunosuppressed high-risk stratum (5%)
    N_A0 = 40000,   # Domestic livestock herd (cattle / goats)

    # Initial TB burdens (endemic low-to-moderate bTB + human latent pool)
    L_G_s0 = 9500,  L_G_r0 = 480,
    I_G_s0 = 42,    I_G_r0 = 6,
    L_C_s0 = 620,   L_C_r0 = 40,
    I_C_s0 = 14,    I_C_r0 = 3,
    L_A0   = 1800,  # Subclinical/latent livestock "residual infection"
    I_A_s0 = 260,   I_A_r0 = 22,
    V_A0   = 0,
    W_s0   = 320,   W_r0   = 35,

    # Demographics (daily rates)
    mu_G = 1 / (75 * 365),
    mu_C = 1 / (12 * 365),  # Higher background mortality in oncology/immunosuppressed cohort
    mu_A = 1 / (4.0 * 365), # ~4-year cattle/goat herd turnover

    # --- Transmission rates (per day; DS baseline) ---
    # Human-to-human airborne transmission (slow TB infectiousness)
    beta_HH_s = 0.0110,
    # Direct cattle/livestock-to-human occupational/aerosol spillover (M. bovis)
    beta_AH_s = 0.00052,
    # Indirect unpasteurized dairy & environmental exposure (saturating Holling II)
    beta_WH_s = 0.00048,
    # Livestock-to-livestock respiratory/herd transmission (calibrated for bTB R0 ~ 1.6-2.0)
    beta_AA_s = 0.0072,
    # Environment/soil/pasture-to-livestock transmission
    beta_WA_s = 0.00075,
    # Half-saturation constant for environmental/dairy mycobacterial matrix
    K_W = 8000,

    # Resistance fitness cost on transmissibility (classic rpoB/katG cost)
    fitness_cost_r = 0.14,

    # --- Mycobacterial natural history: latency & reactivation ---
    # Primary fast progression probability (upon new infection)
    p_fast_G = 0.08,   # Immunocompetent adults (~5-10%)
    p_fast_C = 0.28,   # Cancer / immunosuppressed (~3.5x higher fast progression)
    # Slow endogenous reactivation rate from dormancy (per day)
    nu_react_G = 0.00009, # ~3.2% per year (illustrative moderate-high risk setting)
    nu_react_C = 0.00058, # ~6.4x higher reactivation in oncology/immunosuppressed hosts
    # Relative susceptibility of recovered hosts to reinfection
    reinf_factor = 0.35,

    # --- Livestock "residual infection" dynamics (IRTA-CReSA focus) ---
    p_fast_A = 0.12,
    nu_react_A = 0.00065, # Slow progression from subclinical L_A to shedding I_A
    frac_r_LA = 0.10,     # Fraction of reactivating L_A progressing as resistant M. bovis

    # --- Treatment / recovery, mortality & MDR-TB acquisition ---
    gamma_G_s = 1 / 180,  # ~6 months untreated/standard infectious duration (DS-TB)
    gamma_G_r = 1 / 310,  # ~10 months prolonged duration (MDR-TB)
    gamma_C_s = 1 / 210,
    gamma_C_r = 1 / 360,

    # Disease-induced mortality hazards (per day)
    phi_G_s = 0.00038,    # ~6.4% untreated/delayed CFR (DS-TB, general)
    phi_G_r = 0.00125,    # ~28% severe CFR (MDR-TB, general)
    phi_C_s = 0.00115,    # ~3x higher hazard in cancer/immunosuppressed patients
    phi_C_r = 0.00310,    # Severe compounding mortality (MDR-TB + malignancy/immunosuppression)

    # De novo resistance acquisition during sub-optimal therapy (DS -> MDR)
    theta_H = 0.00075,    # Human treatment-failure resistance rate (daily)
    theta_A = 0.00030,    # Livestock antimicrobial selection rate (daily)

    # Animal natural clearance / culling turnover of active shedders
    gamma_A_s = 1 / 320,
    gamma_A_r = 1 / 420,
    omega_A = 1 / (2.0 * 365), # Livestock vaccine protection waning (~2 years)

    # Environmental / unpasteurized dairy shedding & mycolic-acid persistence
    psi_A_s = 0.032,
    psi_A_r = 0.030,
    psi_H_s = 0.004,
    psi_H_r = 0.004,
    delta_W_s = 1 / 35.0,  # ~35-day cool/moist soil & dairy matrix persistence
    delta_W_r = 1 / 42.0,

    # Climate / seasonal indoor-crowding & humidity forcing
    season_amp = 0.18,
    season_phase_day = 60,
    delta_temp_c = 0.0,
    warming_sensitivity = 0.08, # Mild climate-driven exposure/persistence shift

    # --- One Health TB Control Policy Levers (0 = status quo) ---
    intervention_start = 180L,
    # 1. Dairy pasteurization & environmental biosafety
    eta_milk = 0.0,        # Extra environmental decay/inactivation (daily)
    milk_block = 0.0,      # Fractional block of dairy/env -> human exposure beta_WH [0, 1]
    # 2. Livestock bTB vaccination + residual-infection test-and-cull
    nu_A = 0.0,            # Daily livestock vaccination rate
    vac_efficacy = 0.72,   # Partial BCG-like livestock protection
    cull_LA = 0.0,         # Extra detection & removal rate of latent L_A shedders
    cull_IA = 0.0,         # Extra removal rate of active bTB livestock
    # 3. GeneXpert molecular rapid Dx + MDR-TB regimen scale-up
    dx_speedup = 0.0,      # Fractional acceleration in human cure/clearance [0, 1+]
    mdr_stop_frac = 0.0,   # Fractional cut in de novo resistance acquisition theta_H [0, 1]
    # 4. Oncology-targeted latent TB screening & preventive therapy (TPT)
    tpt_C = 0.0,           # Daily clearance of latent TB (L_C -> R_C) in cancer/IS stratum

    # Secondary chronic TB inflammation -> lung cancer risk surveillance proxy
    # (Literature-informed illustrative relative-risk excess: ~1.7x-2.0x; expressed
    #  here as illustrative expected excess pulmonary malignancy events per 1,000
    #  active TB person-years for post-TB oncology surveillance planning.)
    excess_lc_per_1000_py = 2.4
  )

  if (!is.null(overrides)) {
    unknown <- setdiff(names(overrides), names(params))
    if (length(unknown) > 0L) {
      stop("Unknown parameter(s): ", paste(unknown, collapse = ", "))
    }
    for (nm in names(overrides)) params[[nm]] <- overrides[[nm]]
  }
  validate_tb_params(params)
  params
}

#' Validate TB One Health parameter bounds and biological consistency
validate_tb_params <- function(params) {
  non_neg <- c(
    "N_G0", "N_C0", "N_A0", "L_G_s0", "L_G_r0", "I_G_s0", "I_G_r0",
    "L_C_s0", "L_C_r0", "I_C_s0", "I_C_r0", "L_A0", "I_A_s0", "I_A_r0", "V_A0",
    "W_s0", "W_r0", "mu_G", "mu_C", "mu_A",
    "beta_HH_s", "beta_AH_s", "beta_WH_s", "beta_AA_s", "beta_WA_s",
    "nu_react_G", "nu_react_C", "nu_react_A",
    "gamma_G_s", "gamma_G_r", "gamma_C_s", "gamma_C_r",
    "phi_G_s", "phi_G_r", "phi_C_s", "phi_C_r",
    "theta_H", "theta_A", "gamma_A_s", "gamma_A_r", "omega_A",
    "psi_A_s", "psi_A_r", "psi_H_s", "psi_H_r", "delta_W_s", "delta_W_r",
    "eta_milk", "nu_A", "cull_LA", "cull_IA", "dx_speedup", "tpt_C",
    "warming_sensitivity", "excess_lc_per_1000_py"
  )
  for (nm in non_neg) {
    v <- params[[nm]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 0) {
      stop("Parameter '", nm, "' must be a single non-negative numeric value.")
    }
  }
  unit_bounds <- c("fitness_cost_r", "p_fast_G", "p_fast_C", "p_fast_A",
                   "reinf_factor", "frac_r_LA", "season_amp", "milk_block",
                   "vac_efficacy", "mdr_stop_frac")
  for (nm in unit_bounds) {
    v <- params[[nm]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 0 || v > 1) {
      stop("Parameter '", nm, "' must lie in [0, 1].")
    }
  }
  if (params$K_W <= 0) stop("Parameter 'K_W' must be strictly positive.")
  if (params$N_G0 < (params$L_G_s0 + params$L_G_r0 + params$I_G_s0 + params$I_G_r0)) {
    stop("Initial general-population TB counts exceed N_G0.")
  }
  if (params$N_C0 < (params$L_C_s0 + params$L_C_r0 + params$I_C_s0 + params$I_C_r0)) {
    stop("Initial cancer/immunosuppressed TB counts exceed N_C0.")
  }
  if (params$N_A0 < (params$L_A0 + params$I_A_s0 + params$I_A_r0 + params$V_A0)) {
    stop("Initial livestock TB/vaccinated counts exceed N_A0.")
  }
  invisible(TRUE)
}

tb_climate_mult <- function(t, params) {
  seas <- 1 + params$season_amp * sin(2 * pi * (t - params$season_phase_day) / 365)
  warm <- 1 + params$warming_sensitivity * params$delta_temp_c
  pmax(0.25, seas * warm)
}

tb_active_levers <- function(t, params) {
  on <- (t >= params$intervention_start)
  list(
    eta_milk      = if (on) params$eta_milk else 0,
    milk_block    = if (on) params$milk_block else 0,
    nu_A          = if (on) params$nu_A else 0,
    cull_LA       = if (on) params$cull_LA else 0,
    cull_IA       = if (on) params$cull_IA else 0,
    dx_speedup    = if (on) params$dx_speedup else 0,
    mdr_stop_frac = if (on) params$mdr_stop_frac else 0,
    tpt_C         = if (on) params$tpt_C else 0
  )
}

tb_betas <- function(params) {
  rf <- 1 - params$fitness_cost_r
  list(
    HH_s = params$beta_HH_s, HH_r = params$beta_HH_s * rf,
    AH_s = params$beta_AH_s, AH_r = params$beta_AH_s * rf,
    WH_s = params$beta_WH_s, WH_r = params$beta_WH_s * rf,
    AA_s = params$beta_AA_s, AA_r = params$beta_AA_s * rf,
    WA_s = params$beta_WA_s, WA_r = params$beta_WA_s * rf
  )
}

#' Analytical 14x14 Next-Generation Matrix (NGM) basic reproduction number R0
#'
#' Infected subsystem ordered as:
#'   1:L_Gs, 2:I_Gs, 3:L_Cs, 4:I_Cs, 5:L_A, 6:I_As, 7:W_s,
#'   8:L_Gr, 9:I_Gr, 10:L_Cr, 11:I_Cr, 12:I_Ar, 13:W_r
#' (13x13 linearized around DFE: S_G=N_G0, S_C=N_C0, S_A/V_A at vaccine DFE).
compute_tb_ngm_r0 <- function(params, t_ref = NULL, use_interventions = FALSE) {
  f_clim <- if (is.null(t_ref)) {
    1 + params$warming_sensitivity * params$delta_temp_c
  } else {
    tb_climate_mult(t_ref, params)
  }
  lv <- if (use_interventions) {
    tb_active_levers(params$intervention_start, params)
  } else {
    list(eta_milk = 0, milk_block = 0, nu_A = 0, cull_LA = 0, cull_IA = 0,
         dx_speedup = 0, mdr_stop_frac = 0, tpt_C = 0)
  }

  b <- tb_betas(params)
  N_H0 <- params$N_G0 + params$N_C0
  wG <- params$N_G0 / N_H0
  wC <- params$N_C0 / N_H0
  N_A0 <- params$N_A0
  K_W <- params$K_W

  # Livestock susceptible factor at vaccination DFE
  s_A_dfe <- if (lv$nu_A > 0) (params$mu_A + params$omega_A) / (params$mu_A + params$omega_A + lv$nu_A) else 1
  susc_A <- s_A_dfe + (1 - params$vac_efficacy) * (1 - s_A_dfe)

  # Effective clearance rates under interventions
  g_Gs <- params$gamma_G_s * (1 + lv$dx_speedup)
  g_Gr <- params$gamma_G_r * (1 + lv$dx_speedup)
  g_Cs <- params$gamma_C_s * (1 + lv$dx_speedup)
  g_Cr <- params$gamma_C_r * (1 + lv$dx_speedup)
  th_H <- params$theta_H * (1 - lv$mdr_stop_frac)
  wh_eff <- 1 - lv$milk_block

  F_mat <- matrix(0, 13, 13)
  V_mat <- matrix(0, 13, 13)

  # Helper to fill new human infection rows for strain block
  fill_h_F <- function(idx_L, idx_I, bHH, bAH, bWH, w_grp, p_fast, idx_IH_cols, idx_IA, idx_W) {
    for (ic in idx_IH_cols) {
      F_mat[idx_L, ic] <<- (1 - p_fast) * bHH * w_grp
      F_mat[idx_I, ic] <<- p_fast * bHH * w_grp
    }
    F_mat[idx_L, idx_IA] <<- (1 - p_fast) * bAH * f_clim * (w_grp * N_H0 / N_A0)
    F_mat[idx_I, idx_IA] <<- p_fast * bAH * f_clim * (w_grp * N_H0 / N_A0)
    F_mat[idx_L, idx_W]  <<- (1 - p_fast) * bWH * f_clim * wh_eff * (w_grp * N_H0 / K_W)
    F_mat[idx_I, idx_W]  <<- p_fast * bWH * f_clim * wh_eff * (w_grp * N_H0 / K_W)
  }

  # Sensitive human rows (1:4)
  fill_h_F(1, 2, b$HH_s, b$AH_s, b$WH_s, wG, params$p_fast_G, c(2, 4), 6, 7)
  fill_h_F(3, 4, b$HH_s, b$AH_s, b$WH_s, wC, params$p_fast_C, c(2, 4), 6, 7)
  # Resistant human rows (8:11)
  fill_h_F(8, 9,  b$HH_r, b$AH_r, b$WH_r, wG, params$p_fast_G, c(9, 11), 12, 13)
  fill_h_F(10, 11, b$HH_r, b$AH_r, b$WH_r, wC, params$p_fast_C, c(9, 11), 12, 13)

  # Animal new infections (5:L_A, 6:I_As, 12:I_Ar)
  F_mat[5, 6]  <- (1 - params$p_fast_A) * b$AA_s * susc_A
  F_mat[6, 6]  <- params$p_fast_A * b$AA_s * susc_A
  F_mat[5, 7]  <- (1 - params$p_fast_A) * b$WA_s * f_clim * (N_A0 / K_W) * susc_A
  F_mat[6, 7]  <- params$p_fast_A * b$WA_s * f_clim * (N_A0 / K_W) * susc_A

  F_mat[5, 12] <- (1 - params$p_fast_A) * b$AA_r * susc_A
  F_mat[12, 12] <- params$p_fast_A * b$AA_r * susc_A
  F_mat[5, 13] <- (1 - params$p_fast_A) * b$WA_r * f_clim * (N_A0 / K_W) * susc_A
  F_mat[12, 13] <- params$p_fast_A * b$WA_r * f_clim * (N_A0 / K_W) * susc_A

  # Transition matrix V
  # Sensitive human
  V_mat[1, 1] <- params$nu_react_G + params$mu_G
  V_mat[2, 1] <- -params$nu_react_G
  V_mat[2, 2] <- g_Gs + params$phi_G_s + th_H + params$mu_G
  V_mat[3, 3] <- params$nu_react_C + lv$tpt_C + params$mu_C
  V_mat[4, 3] <- -params$nu_react_C
  V_mat[4, 4] <- g_Cs + params$phi_C_s + th_H + params$mu_C
  # Animal L_A and I_As
  V_mat[5, 5] <- params$nu_react_A + lv$cull_LA + params$mu_A
  V_mat[6, 5] <- -(1 - params$frac_r_LA) * params$nu_react_A
  V_mat[6, 6] <- params$gamma_A_s + lv$cull_IA + params$theta_A + params$mu_A
  # Env W_s
  V_mat[7, 2] <- -params$psi_H_s
  V_mat[7, 4] <- -params$psi_H_s
  V_mat[7, 6] <- -params$psi_A_s
  V_mat[7, 7] <- params$delta_W_s + lv$eta_milk

  # Cross-strain selection coupling (DS -> MDR)
  V_mat[9, 2]  <- -th_H
  V_mat[11, 4] <- -th_H
  V_mat[12, 5] <- -params$frac_r_LA * params$nu_react_A
  V_mat[12, 6] <- -params$theta_A

  # Resistant human
  V_mat[8, 8]   <- params$nu_react_G + params$mu_G
  V_mat[9, 8]   <- -params$nu_react_G
  V_mat[9, 9]   <- g_Gr + params$phi_G_r + params$mu_G
  V_mat[10, 10] <- params$nu_react_C + lv$tpt_C + params$mu_C
  V_mat[11, 10] <- -params$nu_react_C
  V_mat[11, 11] <- g_Cr + params$phi_C_r + params$mu_C
  # Animal I_Ar
  V_mat[12, 12] <- params$gamma_A_r + lv$cull_IA + params$mu_A
  # Env W_r
  V_mat[13, 9]  <- -params$psi_H_r
  V_mat[13, 11] <- -params$psi_H_r
  V_mat[13, 12] <- -params$psi_A_r
  V_mat[13, 13] <- params$delta_W_r + lv$eta_milk

  K_mat <- F_mat %*% solve(V_mat)
  R0_tot <- max(Re(eigen(K_mat, only.values = TRUE)$values))
  R0_s <- max(Re(eigen(K_mat[1:7, 1:7], only.values = TRUE)$values))
  R0_r <- max(Re(eigen(K_mat[8:13, 8:13], only.values = TRUE)$values))

  list(
    R0_total = R0_tot,
    R0_DS = R0_s,
    R0_MDR = R0_r,
    dominant_strain = if (R0_r >= R0_s) "MDR-TB" else "DS-TB",
    F_matrix = F_mat,
    V_matrix = V_mat,
    K_matrix = K_mat
  )
}

#' State & flow definitions for exact RK4 flow integration
tb_state_names <- c(
  "S_G", "L_G_s", "L_G_r", "I_G_s", "I_G_r", "R_G", "D_G",
  "S_C", "L_C_s", "L_C_r", "I_C_s", "I_C_r", "R_C", "D_C",
  "S_A", "L_A", "I_A_s", "I_A_r", "V_A",
  "W_s", "W_r"
)

tb_flow_names <- c(
  # General human flows (22..46)
  "f_g_birth", "f_g_infL_s", "f_g_infI_s", "f_g_infL_r", "f_g_infI_r",
  "f_g_reinfL_s", "f_g_reinfI_s", "f_g_reinfL_r", "f_g_reinfI_r",
  "f_g_react_s", "f_g_react_r", "f_g_rec_s", "f_g_rec_r",
  "f_g_dth_s", "f_g_dth_r", "f_g_sel_sr",
  "f_g_nat_S", "f_g_nat_Ls", "f_g_nat_Lr", "f_g_nat_Is", "f_g_nat_Ir", "f_g_nat_R",
  "f_g_spill_s", "f_g_spill_r",
  # Cancer/immunosuppressed human flows
  "f_c_birth", "f_c_infL_s", "f_c_infI_s", "f_c_infL_r", "f_c_infI_r",
  "f_c_reinfL_s", "f_c_reinfI_s", "f_c_reinfL_r", "f_c_reinfI_r",
  "f_c_react_s", "f_c_react_r", "f_c_tpt_s", "f_c_tpt_r",
  "f_c_rec_s", "f_c_rec_r", "f_c_dth_s", "f_c_dth_r", "f_c_sel_sr",
  "f_c_nat_S", "f_c_nat_Ls", "f_c_nat_Lr", "f_c_nat_Is", "f_c_nat_Ir", "f_c_nat_R",
  "f_c_spill_s", "f_c_spill_r",
  # Livestock flows
  "f_a_birth", "f_a_infL_s", "f_a_infI_s", "f_a_infL_r", "f_a_infI_r",
  "f_a_vac", "f_a_wane", "f_a_vinfL_s", "f_a_vinfI_s", "f_a_vinfL_r", "f_a_vinfI_r",
  "f_a_react_s", "f_a_react_r", "f_a_cull_LA", "f_a_rec_s", "f_a_rec_r", "f_a_sel_sr",
  "f_a_nat_S", "f_a_nat_LA", "f_a_nat_Is", "f_a_nat_Ir", "f_a_nat_V",
  # Environment flows
  "f_w_shed_s", "f_w_shed_r", "f_w_dec_s", "f_w_dec_r"
)

tb_ode_rhs <- function(t, y, params) {
  S_G <- y[1]; L_G_s <- y[2]; L_G_r <- y[3]; I_G_s <- y[4]; I_G_r <- y[5]; R_G <- y[6]; D_G <- y[7]
  S_C <- y[8]; L_C_s <- y[9]; L_C_r <- y[10]; I_C_s <- y[11]; I_C_r <- y[12]; R_C <- y[13]; D_C <- y[14]
  S_A <- y[15]; L_A <- y[16]; I_A_s <- y[17]; I_A_r <- y[18]; V_A <- y[19]
  W_s <- y[20]; W_r <- y[21]

  N_G <- max(1e-9, S_G + L_G_s + L_G_r + I_G_s + I_G_r + R_G)
  N_C <- max(1e-9, S_C + L_C_s + L_C_r + I_C_s + I_C_r + R_C)
  N_H <- N_G + N_C
  N_A <- max(1e-9, S_A + L_A + I_A_s + I_A_r + V_A)

  f_clim <- tb_climate_mult(t, params)
  lv <- tb_active_levers(t, params)
  b <- tb_betas(params)

  I_H_s <- I_G_s + I_C_s
  I_H_r <- I_G_r + I_C_r

  wh_eff <- 1 - lv$milk_block
  lam_H_hh_s <- b$HH_s * (I_H_s / N_H)
  lam_H_sp_s <- b$AH_s * f_clim * (I_A_s / N_A) + b$WH_s * f_clim * wh_eff * (W_s / (params$K_W + W_s))
  lam_H_s <- lam_H_hh_s + lam_H_sp_s

  lam_H_hh_r <- b$HH_r * (I_H_r / N_H)
  lam_H_sp_r <- b$AH_r * f_clim * (I_A_r / N_A) + b$WH_r * f_clim * wh_eff * (W_r / (params$K_W + W_r))
  lam_H_r <- lam_H_hh_r + lam_H_sp_r

  lam_A_s <- b$AA_s * (I_A_s / N_A) + b$WA_s * f_clim * (W_s / (params$K_W + W_s))
  lam_A_r <- b$AA_r * (I_A_r / N_A) + b$WA_r * f_clim * (W_r / (params$K_W + W_r))

  g_Gs <- params$gamma_G_s * (1 + lv$dx_speedup)
  g_Gr <- params$gamma_G_r * (1 + lv$dx_speedup)
  g_Cs <- params$gamma_C_s * (1 + lv$dx_speedup)
  g_Cr <- params$gamma_C_r * (1 + lv$dx_speedup)
  th_H <- params$theta_H * (1 - lv$mdr_stop_frac)

  # --- General human stratum ---
  g_birth <- params$mu_G * params$N_G0
  g_infL_s <- (1 - params$p_fast_G) * lam_H_s * S_G
  g_infI_s <- params$p_fast_G * lam_H_s * S_G
  g_infL_r <- (1 - params$p_fast_G) * lam_H_r * S_G
  g_infI_r <- params$p_fast_G * lam_H_r * S_G
  g_reinfL_s <- params$reinf_factor * (1 - params$p_fast_G) * lam_H_s * R_G
  g_reinfI_s <- params$reinf_factor * params$p_fast_G * lam_H_s * R_G
  g_reinfL_r <- params$reinf_factor * (1 - params$p_fast_G) * lam_H_r * R_G
  g_reinfI_r <- params$reinf_factor * params$p_fast_G * lam_H_r * R_G
  g_react_s <- params$nu_react_G * L_G_s
  g_react_r <- params$nu_react_G * L_G_r
  g_rec_s <- g_Gs * I_G_s
  g_rec_r <- g_Gr * I_G_r
  g_dth_s <- params$phi_G_s * I_G_s
  g_dth_r <- params$phi_G_r * I_G_r
  g_sel_sr <- th_H * I_G_s
  g_nat_S <- params$mu_G * S_G; g_nat_Ls <- params$mu_G * L_G_s; g_nat_Lr <- params$mu_G * L_G_r
  g_nat_Is <- params$mu_G * I_G_s; g_nat_Ir <- params$mu_G * I_G_r; g_nat_R <- params$mu_G * R_G
  g_spill_s <- lam_H_sp_s * (S_G + params$reinf_factor * R_G)
  g_spill_r <- lam_H_sp_r * (S_G + params$reinf_factor * R_G)

  # --- Cancer / Immunosuppressed human stratum ---
  c_birth <- params$mu_C * params$N_C0
  c_infL_s <- (1 - params$p_fast_C) * lam_H_s * S_C
  c_infI_s <- params$p_fast_C * lam_H_s * S_C
  c_infL_r <- (1 - params$p_fast_C) * lam_H_r * S_C
  c_infI_r <- params$p_fast_C * lam_H_r * S_C
  c_reinfL_s <- params$reinf_factor * (1 - params$p_fast_C) * lam_H_s * R_C
  c_reinfI_s <- params$reinf_factor * params$p_fast_C * lam_H_s * R_C
  c_reinfL_r <- params$reinf_factor * (1 - params$p_fast_C) * lam_H_r * R_C
  c_reinfI_r <- params$reinf_factor * params$p_fast_C * lam_H_r * R_C
  c_react_s <- params$nu_react_C * L_C_s
  c_react_r <- params$nu_react_C * L_C_r
  c_tpt_s <- lv$tpt_C * L_C_s
  c_tpt_r <- lv$tpt_C * L_C_r
  c_rec_s <- g_Cs * I_C_s
  c_rec_r <- g_Cr * I_C_r
  c_dth_s <- params$phi_C_s * I_C_s
  c_dth_r <- params$phi_C_r * I_C_r
  c_sel_sr <- th_H * I_C_s
  c_nat_S <- params$mu_C * S_C; c_nat_Ls <- params$mu_C * L_C_s; c_nat_Lr <- params$mu_C * L_C_r
  c_nat_Is <- params$mu_C * I_C_s; c_nat_Ir <- params$mu_C * I_C_r; c_nat_R <- params$mu_C * R_C
  c_spill_s <- lam_H_sp_s * (S_C + params$reinf_factor * R_C)
  c_spill_r <- lam_H_sp_r * (S_C + params$reinf_factor * R_C)

  # --- Livestock M. bovis reservoir ---
  a_birth <- params$mu_A * params$N_A0
  a_infL_s <- (1 - params$p_fast_A) * lam_A_s * S_A
  a_infI_s <- params$p_fast_A * lam_A_s * S_A
  a_infL_r <- (1 - params$p_fast_A) * lam_A_r * S_A
  a_infI_r <- params$p_fast_A * lam_A_r * S_A
  a_vac <- lv$nu_A * S_A
  a_wane <- params$omega_A * V_A
  vl <- 1 - params$vac_efficacy
  a_vinfL_s <- vl * (1 - params$p_fast_A) * lam_A_s * V_A
  a_vinfI_s <- vl * params$p_fast_A * lam_A_s * V_A
  a_vinfL_r <- vl * (1 - params$p_fast_A) * lam_A_r * V_A
  a_vinfI_r <- vl * params$p_fast_A * lam_A_r * V_A
  a_react_s <- (1 - params$frac_r_LA) * params$nu_react_A * L_A
  a_react_r <- params$frac_r_LA * params$nu_react_A * L_A
  a_cull_LA <- lv$cull_LA * L_A
  a_rec_s <- (params$gamma_A_s + lv$cull_IA) * I_A_s
  a_rec_r <- (params$gamma_A_r + lv$cull_IA) * I_A_r
  a_sel_sr <- params$theta_A * I_A_s
  a_nat_S <- params$mu_A * S_A; a_nat_LA <- params$mu_A * L_A
  a_nat_Is <- params$mu_A * I_A_s; a_nat_Ir <- params$mu_A * I_A_r; a_nat_V <- params$mu_A * V_A

  # --- Environment / Unpasteurized Dairy Matrix ---
  w_shed_s <- params$psi_A_s * I_A_s + params$psi_H_s * I_H_s
  w_shed_r <- params$psi_A_r * I_A_r + params$psi_H_r * I_H_r
  w_dec_s <- (params$delta_W_s + lv$eta_milk) * W_s
  w_dec_r <- (params$delta_W_r + lv$eta_milk) * W_r

  # --- State derivatives ---
  dS_G   <- g_birth - g_infL_s - g_infI_s - g_infL_r - g_infI_r - g_nat_S
  dL_G_s <- g_infL_s + g_reinfL_s - g_react_s - g_nat_Ls
  dL_G_r <- g_infL_r + g_reinfL_r - g_react_r - g_nat_Lr
  dI_G_s <- g_infI_s + g_reinfI_s + g_react_s - g_rec_s - g_dth_s - g_sel_sr - g_nat_Is
  dI_G_r <- g_infI_r + g_reinfI_r + g_react_r + g_sel_sr - g_rec_r - g_dth_r - g_nat_Ir
  dR_G   <- g_rec_s + g_rec_r - g_reinfL_s - g_reinfI_s - g_reinfL_r - g_reinfI_r - g_nat_R
  dD_G   <- g_dth_s + g_dth_r

  dS_C   <- c_birth - c_infL_s - c_infI_s - c_infL_r - c_infI_r - c_nat_S
  dL_C_s <- c_infL_s + c_reinfL_s - c_react_s - c_tpt_s - c_nat_Ls
  dL_C_r <- c_infL_r + c_reinfL_r - c_react_r - c_tpt_r - c_nat_Lr
  dI_C_s <- c_infI_s + c_reinfI_s + c_react_s - c_rec_s - c_dth_s - c_sel_sr - c_nat_Is
  dI_C_r <- c_infI_r + c_reinfI_r + c_react_r + c_sel_sr - c_rec_r - c_dth_r - c_nat_Ir
  dR_C   <- c_rec_s + c_rec_r + c_tpt_s + c_tpt_r - c_reinfL_s - c_reinfI_s - c_reinfL_r - c_reinfI_r - c_nat_R
  dD_C   <- c_dth_s + c_dth_r

  dS_A   <- a_birth - a_infL_s - a_infI_s - a_infL_r - a_infI_r - a_vac + a_wane + a_cull_LA + a_rec_s + a_rec_r - a_nat_S
  dL_A   <- a_infL_s + a_infL_r + a_vinfL_s + a_vinfL_r - a_react_s - a_react_r - a_cull_LA - a_nat_LA
  dI_A_s <- a_infI_s + a_vinfI_s + a_react_s - a_rec_s - a_sel_sr - a_nat_Is
  dI_A_r <- a_infI_r + a_vinfI_r + a_react_r + a_sel_sr - a_rec_r - a_nat_Ir
  dV_A   <- a_vac - a_wane - a_vinfL_s - a_vinfI_s - a_vinfL_r - a_vinfI_r - a_nat_V

  dW_s <- w_shed_s - w_dec_s
  dW_r <- w_shed_r - w_dec_r

  c(
    dS_G, dL_G_s, dL_G_r, dI_G_s, dI_G_r, dR_G, dD_G,
    dS_C, dL_C_s, dL_C_r, dI_C_s, dI_C_r, dR_C, dD_C,
    dS_A, dL_A, dI_A_s, dI_A_r, dV_A,
    dW_s, dW_r,
    g_birth, g_infL_s, g_infI_s, g_infL_r, g_infI_r,
    g_reinfL_s, g_reinfI_s, g_reinfL_r, g_reinfI_r,
    g_react_s, g_react_r, g_rec_s, g_rec_r, g_dth_s, g_dth_r, g_sel_sr,
    g_nat_S, g_nat_Ls, g_nat_Lr, g_nat_Is, g_nat_Ir, g_nat_R, g_spill_s, g_spill_r,
    c_birth, c_infL_s, c_infI_s, c_infL_r, c_infI_r,
    c_reinfL_s, c_reinfI_s, c_reinfL_r, c_reinfI_r,
    c_react_s, c_react_r, c_tpt_s, c_tpt_r, c_rec_s, c_rec_r, c_dth_s, c_dth_r, c_sel_sr,
    c_nat_S, c_nat_Ls, c_nat_Lr, c_nat_Is, c_nat_Ir, c_nat_R, c_spill_s, c_spill_r,
    a_birth, a_infL_s, a_infI_s, a_infL_r, a_infI_r,
    a_vac, a_wane, a_vinfL_s, a_vinfI_s, a_vinfL_r, a_vinfI_r,
    a_react_s, a_react_r, a_cull_LA, a_rec_s, a_rec_r, a_sel_sr,
    a_nat_S, a_nat_LA, a_nat_Is, a_nat_Ir, a_nat_V,
    w_shed_s, w_shed_r, w_dec_s, w_dec_r
  )
}

add_tb_derived_cols <- function(df, params) {
  df$N_G <- df$S_G + df$L_G_s + df$L_G_r + df$I_G_s + df$I_G_r + df$R_G
  df$N_C <- df$S_C + df$L_C_s + df$L_C_r + df$I_C_s + df$I_C_r + df$R_C
  df$N_H <- df$N_G + df$N_C
  df$N_A <- df$S_A + df$L_A + df$I_A_s + df$I_A_r + df$V_A
  df$D_H <- df$D_G + df$D_C

  df$I_G_tot <- df$I_G_s + df$I_G_r
  df$I_C_tot <- df$I_C_s + df$I_C_r
  df$I_H_s <- df$I_G_s + df$I_C_s
  df$I_H_r <- df$I_G_r + df$I_C_r
  df$I_H_tot <- df$I_H_s + df$I_H_r
  df$I_A_tot <- df$I_A_s + df$I_A_r
  df$W_tot <- df$W_s + df$W_r

  inc_g_s <- df$f_g_infI_s + df$f_g_reinfI_s + df$f_g_react_s
  inc_g_r <- df$f_g_infI_r + df$f_g_reinfI_r + df$f_g_react_r
  inc_c_s <- df$f_c_infI_s + df$f_c_reinfI_s + df$f_c_react_s
  inc_c_r <- df$f_c_infI_r + df$f_c_reinfI_r + df$f_c_react_r

  df$cum_inc_G <- cumsum(inc_g_s + inc_g_r)
  df$cum_inc_C <- cumsum(inc_c_s + inc_c_r)
  df$cum_inc_DS <- cumsum(inc_g_s + inc_c_s)
  df$cum_inc_MDR <- cumsum(inc_g_r + inc_c_r)
  df$cum_inc_total <- df$cum_inc_DS + df$cum_inc_MDR
  df$cum_spillover <- cumsum(df$f_g_spill_s + df$f_g_spill_r + df$f_c_spill_s + df$f_c_spill_r)
  df$mdr_share_human <- ifelse(df$I_H_tot > 0, df$I_H_r / df$I_H_tot, 0)
  df$mdr_share_animal <- ifelse(df$I_A_tot > 0, df$I_A_r / df$I_A_tot, 0)
  df$mdr_share_env <- ifelse(df$W_tot > 0, df$W_r / df$W_tot, 0)

  # Post-TB chronic inflammation -> excess pulmonary malignancy surveillance proxy
  df$cum_tb_person_years <- cumsum(df$I_H_tot) / 365
  df$cum_excess_lc_risk <- (df$cum_tb_person_years / 1000) * params$excess_lc_per_1000_py
  df
}

#' Deterministic RK4 ODE solver for the Zoonotic TB-MDR-Oncology model
simulate_tb_ode <- function(params = default_tb_params()) {
  validate_tb_params(params)
  t_max <- as.integer(params$t_max)
  sub <- as.integer(params$substeps_ode)
  h <- 1 / sub

  S_G0 <- params$N_G0 - params$L_G_s0 - params$L_G_r0 - params$I_G_s0 - params$I_G_r0
  S_C0 <- params$N_C0 - params$L_C_s0 - params$L_C_r0 - params$I_C_s0 - params$I_C_r0
  S_A0 <- params$N_A0 - params$L_A0 - params$I_A_s0 - params$I_A_r0 - params$V_A0

  y <- numeric(length(tb_state_names) + length(tb_flow_names))
  y[1:21] <- c(
    S_G0, params$L_G_s0, params$L_G_r0, params$I_G_s0, params$I_G_r0, 0, 0,
    S_C0, params$L_C_s0, params$L_C_r0, params$I_C_s0, params$I_C_r0, 0, 0,
    S_A0, params$L_A0, params$I_A_s0, params$I_A_r0, params$V_A0,
    params$W_s0, params$W_r0
  )

  mat <- matrix(0, nrow = t_max + 1L, ncol = length(y))
  mat[1L, ] <- y
  for (day in seq_len(t_max)) {
    tc <- day - 1
    for (k in seq_len(sub)) {
      tk <- tc + (k - 1) * h
      k1 <- tb_ode_rhs(tk, y, params)
      k2 <- tb_ode_rhs(tk + 0.5 * h, y + 0.5 * h * k1, params)
      k3 <- tb_ode_rhs(tk + 0.5 * h, y + 0.5 * h * k2, params)
      k4 <- tb_ode_rhs(tk + h, y + h * k3, params)
      y <- y + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    }
    mat[day + 1L, ] <- y
  }

  cum_f <- mat[, 22:ncol(mat), drop = FALSE]
  step_f <- rbind(rep(0, ncol(cum_f)), diff(cum_f))
  df <- data.frame(time = 0:t_max, mat[, 1:21, drop = FALSE], step_f)
  colnames(df) <- c("time", tb_state_names, tb_flow_names)
  df <- add_tb_derived_cols(df, params)

  ngm <- compute_tb_ngm_r0(params, t_ref = NULL, use_interventions = FALSE)
  structure(list(mode = "deterministic_ode", params = params, data = df, ngm = ngm),
            class = "tb_oh_sim")
}

draw_multinom_exits <- function(n, rates) {
  n <- as.integer(n)
  m <- length(rates)
  if (n <= 0L) return(integer(m + 1L))
  tot <- sum(rates)
  if (tot <= 0) {
    out <- integer(m + 1L); out[m + 1L] <- n; return(out)
  }
  p_leave <- 1 - exp(-tot)
  probs <- pmax(0, c((rates / tot) * p_leave, 1 - p_leave))
  probs <- probs / sum(probs)
  as.integer(stats::rmultinom(1L, size = n, prob = probs)[, 1L])
}

#' Discrete-time stochastic multinomial simulator (exact integer host conservation)
simulate_tb_stochastic <- function(params = default_tb_params(), n_reps = 20L, seed = 2027L) {
  validate_tb_params(params)
  n_reps <- as.integer(n_reps)
  set.seed(seed)
  t_max <- as.integer(params$t_max)
  b <- tb_betas(params)
  all_cols <- c("sim", "time", tb_state_names, tb_flow_names)

  reps <- vector("list", n_reps)
  for (r in seq_len(n_reps)) {
    mat <- matrix(0, nrow = t_max + 1L, ncol = length(all_cols))
    colnames(mat) <- all_cols

    L_G_s <- as.integer(round(params$L_G_s0)); L_G_r <- as.integer(round(params$L_G_r0))
    I_G_s <- as.integer(round(params$I_G_s0)); I_G_r <- as.integer(round(params$I_G_r0))
    R_G <- 0L; D_G <- 0L
    S_G <- as.integer(round(params$N_G0)) - L_G_s - L_G_r - I_G_s - I_G_r

    L_C_s <- as.integer(round(params$L_C_s0)); L_C_r <- as.integer(round(params$L_C_r0))
    I_C_s <- as.integer(round(params$I_C_s0)); I_C_r <- as.integer(round(params$I_C_r0))
    R_C <- 0L; D_C <- 0L
    S_C <- as.integer(round(params$N_C0)) - L_C_s - L_C_r - I_C_s - I_C_r

    L_A <- as.integer(round(params$L_A0))
    I_A_s <- as.integer(round(params$I_A_s0)); I_A_r <- as.integer(round(params$I_A_r0))
    V_A <- as.integer(round(params$V_A0))
    S_A <- as.integer(round(params$N_A0)) - L_A - I_A_s - I_A_r - V_A

    W_s <- params$W_s0; W_r <- params$W_r0
    mat[1L, 1:23] <- c(r, 0L, S_G, L_G_s, L_G_r, I_G_s, I_G_r, R_G, D_G,
                       S_C, L_C_s, L_C_r, I_C_s, I_C_r, R_C, D_C,
                       S_A, L_A, I_A_s, I_A_r, V_A, W_s, W_r)

    for (day in seq_len(t_max)) {
      tp <- day - 1
      f_clim <- tb_climate_mult(tp, params)
      lv <- tb_active_levers(tp, params)
      N_G <- max(1L, S_G + L_G_s + L_G_r + I_G_s + I_G_r + R_G)
      N_C <- max(1L, S_C + L_C_s + L_C_r + I_C_s + I_C_r + R_C)
      N_H <- N_G + N_C
      N_A <- max(1L, S_A + L_A + I_A_s + I_A_r + V_A)

      I_H_s <- I_G_s + I_C_s; I_H_r <- I_G_r + I_C_r
      wh_eff <- 1 - lv$milk_block
      lam_H_sp_s <- b$AH_s * f_clim * (I_A_s / N_A) + b$WH_s * f_clim * wh_eff * (W_s / (params$K_W + W_s))
      lam_H_s <- b$HH_s * (I_H_s / N_H) + lam_H_sp_s
      lam_H_sp_r <- b$AH_r * f_clim * (I_A_r / N_A) + b$WH_r * f_clim * wh_eff * (W_r / (params$K_W + W_r))
      lam_H_r <- b$HH_r * (I_H_r / N_H) + lam_H_sp_r
      lam_A_s <- b$AA_s * (I_A_s / N_A) + b$WA_s * f_clim * (W_s / (params$K_W + W_s))
      lam_A_r <- b$AA_r * (I_A_r / N_A) + b$WA_r * f_clim * (W_r / (params$K_W + W_r))

      g_Gs <- params$gamma_G_s * (1 + lv$dx_speedup); g_Gr <- params$gamma_G_r * (1 + lv$dx_speedup)
      g_Cs <- params$gamma_C_s * (1 + lv$dx_speedup); g_Cr <- params$gamma_C_r * (1 + lv$dx_speedup)
      th_H <- params$theta_H * (1 - lv$mdr_stop_frac)

      # General human
      g_birth <- stats::rpois(1L, params$mu_G * params$N_G0)
      e <- draw_multinom_exits(S_G, c((1 - params$p_fast_G)*lam_H_s, params$p_fast_G*lam_H_s,
                                      (1 - params$p_fast_G)*lam_H_r, params$p_fast_G*lam_H_r, params$mu_G))
      g_infL_s <- e[1]; g_infI_s <- e[2]; g_infL_r <- e[3]; g_infI_r <- e[4]; g_nat_S <- e[5]
      e <- draw_multinom_exits(L_G_s, c(params$nu_react_G, params$mu_G)); g_react_s <- e[1]; g_nat_Ls <- e[2]
      e <- draw_multinom_exits(L_G_r, c(params$nu_react_G, params$mu_G)); g_react_r <- e[1]; g_nat_Lr <- e[2]
      e <- draw_multinom_exits(I_G_s, c(g_Gs, params$phi_G_s, th_H, params$mu_G))
      g_rec_s <- e[1]; g_dth_s <- e[2]; g_sel_sr <- e[3]; g_nat_Is <- e[4]
      e <- draw_multinom_exits(I_G_r, c(g_Gr, params$phi_G_r, params$mu_G))
      g_rec_r <- e[1]; g_dth_r <- e[2]; g_nat_Ir <- e[3]
      e <- draw_multinom_exits(R_G, c(params$reinf_factor*(1 - params$p_fast_G)*lam_H_s,
                                      params$reinf_factor*params$p_fast_G*lam_H_s,
                                      params$reinf_factor*(1 - params$p_fast_G)*lam_H_r,
                                      params$reinf_factor*params$p_fast_G*lam_H_r, params$mu_G))
      g_reinfL_s <- e[1]; g_reinfI_s <- e[2]; g_reinfL_r <- e[3]; g_reinfI_r <- e[4]; g_nat_R <- e[5]
      sp_p_s <- if (lam_H_s > 0) min(1, max(0, lam_H_sp_s / lam_H_s)) else 0
      sp_p_r <- if (lam_H_r > 0) min(1, max(0, lam_H_sp_r / lam_H_r)) else 0
      g_spill_s <- stats::rbinom(1L, g_infL_s + g_infI_s + g_reinfL_s + g_reinfI_s, sp_p_s)
      g_spill_r <- stats::rbinom(1L, g_infL_r + g_infI_r + g_reinfL_r + g_reinfI_r, sp_p_r)

      # Cancer/immunosuppressed human
      c_birth <- stats::rpois(1L, params$mu_C * params$N_C0)
      e <- draw_multinom_exits(S_C, c((1 - params$p_fast_C)*lam_H_s, params$p_fast_C*lam_H_s,
                                      (1 - params$p_fast_C)*lam_H_r, params$p_fast_C*lam_H_r, params$mu_C))
      c_infL_s <- e[1]; c_infI_s <- e[2]; c_infL_r <- e[3]; c_infI_r <- e[4]; c_nat_S <- e[5]
      e <- draw_multinom_exits(L_C_s, c(params$nu_react_C, lv$tpt_C, params$mu_C))
      c_react_s <- e[1]; c_tpt_s <- e[2]; c_nat_Ls <- e[3]
      e <- draw_multinom_exits(L_C_r, c(params$nu_react_C, lv$tpt_C, params$mu_C))
      c_react_r <- e[1]; c_tpt_r <- e[2]; c_nat_Lr <- e[3]
      e <- draw_multinom_exits(I_C_s, c(g_Cs, params$phi_C_s, th_H, params$mu_C))
      c_rec_s <- e[1]; c_dth_s <- e[2]; c_sel_sr <- e[3]; c_nat_Is <- e[4]
      e <- draw_multinom_exits(I_C_r, c(g_Cr, params$phi_C_r, params$mu_C))
      c_rec_r <- e[1]; c_dth_r <- e[2]; c_nat_Ir <- e[3]
      e <- draw_multinom_exits(R_C, c(params$reinf_factor*(1 - params$p_fast_C)*lam_H_s,
                                      params$reinf_factor*params$p_fast_C*lam_H_s,
                                      params$reinf_factor*(1 - params$p_fast_C)*lam_H_r,
                                      params$reinf_factor*params$p_fast_C*lam_H_r, params$mu_C))
      c_reinfL_s <- e[1]; c_reinfI_s <- e[2]; c_reinfL_r <- e[3]; c_reinfI_r <- e[4]; c_nat_R <- e[5]
      c_spill_s <- stats::rbinom(1L, c_infL_s + c_infI_s + c_reinfL_s + c_reinfI_s, sp_p_s)
      c_spill_r <- stats::rbinom(1L, c_infL_r + c_infI_r + c_reinfL_r + c_reinfI_r, sp_p_r)

      # Livestock
      a_birth <- stats::rpois(1L, params$mu_A * params$N_A0)
      e <- draw_multinom_exits(S_A, c((1 - params$p_fast_A)*lam_A_s, params$p_fast_A*lam_A_s,
                                      (1 - params$p_fast_A)*lam_A_r, params$p_fast_A*lam_A_r,
                                      lv$nu_A, params$mu_A))
      a_infL_s <- e[1]; a_infI_s <- e[2]; a_infL_r <- e[3]; a_infI_r <- e[4]; a_vac <- e[5]; a_nat_S <- e[6]
      e <- draw_multinom_exits(L_A, c((1 - params$frac_r_LA)*params$nu_react_A,
                                      params$frac_r_LA*params$nu_react_A, lv$cull_LA, params$mu_A))
      a_react_s <- e[1]; a_react_r <- e[2]; a_cull_LA <- e[3]; a_nat_LA <- e[4]
      e <- draw_multinom_exits(I_A_s, c(params$gamma_A_s + lv$cull_IA, params$theta_A, params$mu_A))
      a_rec_s <- e[1]; a_sel_sr <- e[2]; a_nat_Is <- e[3]
      e <- draw_multinom_exits(I_A_r, c(params$gamma_A_r + lv$cull_IA, params$mu_A))
      a_rec_r <- e[1]; a_nat_Ir <- e[2]
      vl <- 1 - params$vac_efficacy
      e <- draw_multinom_exits(V_A, c(params$omega_A,
                                      vl*(1 - params$p_fast_A)*lam_A_s, vl*params$p_fast_A*lam_A_s,
                                      vl*(1 - params$p_fast_A)*lam_A_r, vl*params$p_fast_A*lam_A_r,
                                      params$mu_A))
      a_wane <- e[1]; a_vinfL_s <- e[2]; a_vinfI_s <- e[3]; a_vinfL_r <- e[4]; a_vinfI_r <- e[5]; a_nat_V <- e[6]

      # Environment
      w_shed_s <- stats::rpois(1L, max(0, params$psi_A_s * I_A_s + params$psi_H_s * I_H_s))
      w_shed_r <- stats::rpois(1L, max(0, params$psi_A_r * I_A_r + params$psi_H_r * I_H_r))
      w_dec_s <- min(W_s, (1 - exp(-(params$delta_W_s + lv$eta_milk))) * W_s)
      w_dec_r <- min(W_r, (1 - exp(-(params$delta_W_r + lv$eta_milk))) * W_r)

      # Exact state updates
      S_G   <- S_G + g_birth - g_infL_s - g_infI_s - g_infL_r - g_infI_r - g_nat_S
      L_G_s <- L_G_s + g_infL_s + g_reinfL_s - g_react_s - g_nat_Ls
      L_G_r <- L_G_r + g_infL_r + g_reinfL_r - g_react_r - g_nat_Lr
      I_G_s <- I_G_s + g_infI_s + g_reinfI_s + g_react_s - g_rec_s - g_dth_s - g_sel_sr - g_nat_Is
      I_G_r <- I_G_r + g_infI_r + g_reinfI_r + g_react_r + g_sel_sr - g_rec_r - g_dth_r - g_nat_Ir
      R_G   <- R_G + g_rec_s + g_rec_r - g_reinfL_s - g_reinfI_s - g_reinfL_r - g_reinfI_r - g_nat_R
      D_G   <- D_G + g_dth_s + g_dth_r

      S_C   <- S_C + c_birth - c_infL_s - c_infI_s - c_infL_r - c_infI_r - c_nat_S
      L_C_s <- L_C_s + c_infL_s + c_reinfL_s - c_react_s - c_tpt_s - c_nat_Ls
      L_C_r <- L_C_r + c_infL_r + c_reinfL_r - c_react_r - c_tpt_r - c_nat_Lr
      I_C_s <- I_C_s + c_infI_s + c_reinfI_s + c_react_s - c_rec_s - c_dth_s - c_sel_sr - c_nat_Is
      I_C_r <- I_C_r + c_infI_r + c_reinfI_r + c_react_r + c_sel_sr - c_rec_r - c_dth_r - c_nat_Ir
      R_C   <- R_C + c_rec_s + c_rec_r + c_tpt_s + c_tpt_r - c_reinfL_s - c_reinfI_s - c_reinfL_r - c_reinfI_r - c_nat_R
      D_C   <- D_C + c_dth_s + c_dth_r

      S_A   <- S_A + a_birth - a_infL_s - a_infI_s - a_infL_r - a_infI_r - a_vac + a_wane + a_cull_LA + a_rec_s + a_rec_r - a_nat_S
      L_A   <- L_A + a_infL_s + a_infL_r + a_vinfL_s + a_vinfL_r - a_react_s - a_react_r - a_cull_LA - a_nat_LA
      I_A_s <- I_A_s + a_infI_s + a_vinfI_s + a_react_s - a_rec_s - a_sel_sr - a_nat_Is
      I_A_r <- I_A_r + a_infI_r + a_vinfI_r + a_react_r + a_sel_sr - a_rec_r - a_nat_Ir
      V_A   <- V_A + a_vac - a_wane - a_vinfL_s - a_vinfI_s - a_vinfL_r - a_vinfI_r - a_nat_V

      W_s <- W_s + w_shed_s - w_dec_s
      W_r <- W_r + w_shed_r - w_dec_r

      mat[day + 1L, ] <- c(
        r, day,
        S_G, L_G_s, L_G_r, I_G_s, I_G_r, R_G, D_G,
        S_C, L_C_s, L_C_r, I_C_s, I_C_r, R_C, D_C,
        S_A, L_A, I_A_s, I_A_r, V_A, W_s, W_r,
        g_birth, g_infL_s, g_infI_s, g_infL_r, g_infI_r,
        g_reinfL_s, g_reinfI_s, g_reinfL_r, g_reinfI_r,
        g_react_s, g_react_r, g_rec_s, g_rec_r, g_dth_s, g_dth_r, g_sel_sr,
        g_nat_S, g_nat_Ls, g_nat_Lr, g_nat_Is, g_nat_Ir, g_nat_R, g_spill_s, g_spill_r,
        c_birth, c_infL_s, c_infI_s, c_infL_r, c_infI_r,
        c_reinfL_s, c_reinfI_s, c_reinfL_r, c_reinfI_r,
        c_react_s, c_react_r, c_tpt_s, c_tpt_r, c_rec_s, c_rec_r, c_dth_s, c_dth_r, c_sel_sr,
        c_nat_S, c_nat_Ls, c_nat_Lr, c_nat_Is, c_nat_Ir, c_nat_R, c_spill_s, c_spill_r,
        a_birth, a_infL_s, a_infI_s, a_infL_r, a_infI_r,
        a_vac, a_wane, a_vinfL_s, a_vinfI_s, a_vinfL_r, a_vinfI_r,
        a_react_s, a_react_r, a_cull_LA, a_rec_s, a_rec_r, a_sel_sr,
        a_nat_S, a_nat_LA, a_nat_Is, a_nat_Ir, a_nat_V,
        w_shed_s, w_shed_r, w_dec_s, w_dec_r
      )
    }
    reps[[r]] <- add_tb_derived_cols(as.data.frame(mat), params)
  }

  structure(
    list(mode = "stochastic_multinomial", params = params, n_reps = n_reps,
         seed = seed, replicates = reps,
         ngm = compute_tb_ngm_r0(params, t_ref = NULL, use_interventions = FALSE)),
    class = "tb_oh_stoch"
  )
}

summarize_tb_ensemble <- function(
  stoch_obj,
  metrics = c("I_H_s", "I_H_r", "I_H_tot", "I_C_tot", "I_A_tot", "L_A",
              "W_s", "W_r", "cum_inc_total", "cum_inc_MDR", "D_H", "D_C")
) {
  reps <- stoch_obj$replicates
  n_t <- nrow(reps[[1L]])
  n_r <- length(reps)
  out <- data.frame(time = reps[[1L]]$time)
  for (m in metrics) {
    mat <- vapply(reps, function(d) d[[m]], numeric(n_t))
    out[[paste0(m, "_mean")]] <- rowMeans(mat)
    out[[paste0(m, "_q025")]] <- apply(mat, 1L, stats::quantile, probs = 0.025, names = FALSE)
    out[[paste0(m, "_med")]]  <- apply(mat, 1L, stats::quantile, probs = 0.50,  names = FALSE)
    out[[paste0(m, "_q975")]] <- apply(mat, 1L, stats::quantile, probs = 0.975, names = FALSE)
  }
  out
}

extract_tb_kpis <- function(df) {
  last <- nrow(df)
  tot <- df$cum_inc_total[last]
  mdr <- df$cum_inc_MDR[last]
  data.frame(
    total_cases = tot,
    ds_cases = df$cum_inc_DS[last],
    mdr_cases = mdr,
    mdr_share_cases = if (tot > 0) mdr / tot else 0,
    cases_general = df$cum_inc_G[last],
    cases_cancer_is = df$cum_inc_C[last],
    inc_per_100k_general = 100000 * df$cum_inc_G[last] / max(1, df$N_G[1]),
    inc_per_100k_cancer_is = 100000 * df$cum_inc_C[last] / max(1, df$N_C[1]),
    spillover_events = df$cum_spillover[last],
    deaths_total = df$D_H[last],
    deaths_general = df$D_G[last],
    deaths_cancer_is = df$D_C[last],
    excess_lc_surveillance_proxy = df$cum_excess_lc_risk[last],
    final_LA_residual = df$L_A[last],
    final_animal_mdr_share = df$mdr_share_animal[last],
    final_env_mdr_share = df$mdr_share_env[last],
    stringsAsFactors = FALSE
  )
}
